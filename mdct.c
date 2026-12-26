// SPDX-License-Identifier: GPL-3.0-or-later
// Finds codecs that quantise a plain MDCT. It does the transform again at each block alignment. At the alignment and with
// the window of the encoder, the lines that the encoder rounded to zero are again almost zero, beside active lines.
#include <fftw3.h>
#include <math.h>
#include <pthread.h>
#include <stdlib.h>
#include <string.h>
#include "codectrace.h"

enum { SINE, KBD4, VORBIS };
// top: highest line used, as a share of the hop. step: Vorbis moves its grid by multiples of 128 at each
// block-size change, so only the alignment modulo 128 is constant over a track. Opus always runs at 48 kHz.
// HE-AAC is searched at half the rate, where its core coder runs; what lies above ~5 kHz may be synthetic.
typedef struct {
  const char *codec;
  int hop, overlap, window;
  float pre;
  int step;
  float top;
} Shape;

static const Shape SHAPES[] = {{"AAC", 1024, 1024, SINE, 0, 1024, .93},     {"AAC", 1024, 1024, KBD4, 0, 1024, .93},
                               {"Vorbis", 1024, 1024, VORBIS, 0, 128, .93}, {"Opus", 960, 120, VORBIS, .85f, 960, .8125},
                               {"HE-AAC", 1024, 1024, SINE, 0, 1024, .45},  {"HE-AAC", 1024, 1024, KBD4, 0, 1024, .45}};

static double kbd(int i, int n) { return bessel(M_PI * 4 * sqrt(fmax(0, 1 - pow(2. * i / n - 1, 2)))); }
static void make_window(const Shape *s, float *w) {
  int N = s->hop, o = s->overlap, flat = (N - o) / 2;
  double sum = 0, c = 0;
  if (s->window == KBD4)
    for (int i = 0; i <= o; i++) sum += kbd(i, o);
  for (int i = 0; i < N; i++) {
    double v;
    int j = i - flat;
    if (j < 0) v = 0;
    else if (j >= o) v = 1;
    else if (s->window == KBD4) {
      c += kbd(j, o);
      v = sqrt(c / sum);
    } else {
      v = sin(M_PI / 2 * (j + .5) / o);
      if (s->window == VORBIS) v = sin(M_PI / 2 * v * v);
    }
    w[i] = w[2 * N - 1 - i] = v;
  }
}

pthread_mutex_t plan_lock = PTHREAD_MUTEX_INITIALIZER; // FFTW planning is not thread-safe

int second_best(const double *r, int n, int at) {
  int b = -1;
  for (int i = 0; i < n; i++) {
    int d = abs(i - at);
    if (d > 16 && n - d > 16 && (b < 0 || r[i] > r[b])) b = i;
  }
  return b;
}

void trimmed_sum(const double *e, int parts, int stride, int count, int drop, double *out) {
  for (int c = 0; c < count; c++) {
    double top[16] = {0}, s = 0; // the `drop` largest positive parts, descending
    for (int p = 0; p < parts; p++) {
      double v = e[(long)p * stride + c];
      s += v;
      for (int i = 0; i < drop; i++)
        if (v > top[i]) {
          double t = top[i];
          top[i] = v;
          v = t;
        }
    }
    for (int i = 0; i < drop; i++) s -= top[i];
    out[c] = s;
  }
}

enum { Q = 7 }; // near-zero thresholds 1, 2 .. 64 LSB: with added noise, the zeros are larger
typedef struct {
  const Shape *s;
  const Source *src;
  float *w, *pcm, *in, *x[2], *o[4]; // x: left, right. o: left, right, mid, side
  float (*z)[2], (*spectrum)[2], *cosine, *sine;
  fftwf_plan plan;
  int *zeros, *total;
  double *share, *q;
  double weight[Q];
} Ctx;

static void ctx_open(Ctx *c, const Source *src, int shape) {
  const Shape *s = &SHAPES[shape];
  int N = s->hop;
  memset(c, 0, sizeof *c);
  c->s = s;
  c->src = src;
  c->w = malloc(8 * N);
  c->pcm = malloc(8 * (3 * N + 1));
  c->in = malloc(4 * N);
  for (int i = 0; i < 2; i++) c->x[i] = malloc(12 * N);
  for (int i = 0; i < 4; i++) c->o[i] = malloc(4 * N);
  c->z = fftwf_malloc(4 * N);
  c->spectrum = fftwf_malloc(4 * N);
  c->cosine = malloc(2 * N);
  c->sine = malloc(2 * N);
  c->zeros = malloc(4 * Q * N);
  c->total = malloc(4 * Q * N);
  c->share = malloc(8 * Q * s->step);
  c->q = malloc(8 * N);
  make_window(s, c->w);
  for (int i = 0; i < N / 2; i++) { // applied before and after the FFT; the scale keeps white noise at its level
    double angle = -M_PI * (8 * i + 1) / (8 * N), scale = pow(2. / N, .25);
    c->cosine[i] = scale * cos(angle);
    c->sine[i] = scale * sin(angle);
  }
  pthread_mutex_lock(&plan_lock);
  c->plan = fftwf_plan_dft_1d(N / 2, c->z, c->spectrum, FFTW_FORWARD, FFTW_ESTIMATE);
  pthread_mutex_unlock(&plan_lock);
}

static void ctx_close(Ctx *c) {
  pthread_mutex_lock(&plan_lock);
  fftwf_destroy_plan(c->plan);
  pthread_mutex_unlock(&plan_lock);
  fftwf_free(c->z);
  fftwf_free(c->spectrum);
  free(c->w);
  free(c->pcm);
  free(c->in);
  for (int i = 0; i < 2; i++) free(c->x[i]);
  for (int i = 0; i < 4; i++) free(c->o[i]);
  free(c->cosine);
  free(c->sine);
  free(c->zeros);
  free(c->total);
  free(c->share);
  free(c->q);
}

// The transform of one block (a DCT-IV) by a complex FFT of half the length, which FFTW does much faster than its own
// DCT-IV. Only the first `lines` lines are written. The loops are kept simple, so that the compiler can vectorise them.
static void transform(Ctx *c, const float *restrict u, float *restrict out, int lines) {
  int N = c->s->hop, h = N / 2;
  const float *restrict w = c->w, *restrict co = c->cosine, *restrict si = c->sine;
  float *restrict in = c->in, (*restrict z)[2] = c->z, (*restrict y)[2] = c->spectrum;
  for (int i = 0; i < h; i++) // fold two hops into one
    in[i] = -u[3 * h - 1 - i] * w[3 * h - 1 - i] - u[3 * h + i] * w[3 * h + i];
  for (int i = 0; i < h; i++) in[h + i] = u[i] * w[i] - u[N - 1 - i] * w[N - 1 - i];
  for (int i = 0; i < h; i++) {
    float a = in[2 * i], b = in[N - 1 - 2 * i];
    z[i][0] = a * co[i] - b * si[i];
    z[i][1] = a * si[i] + b * co[i];
  }
  fftwf_execute(c->plan);
  for (int i = 0; i < (lines + 1) / 2; i++) {
    int j = h - 1 - i;
    out[2 * i] = y[i][0] * co[i] - y[i][1] * si[i];
    out[2 * i + 1] = -y[j][0] * si[j] - y[j][1] * co[j];
  }
}

// All limits are powers of two, so the exponents of the floats are enough to compare.
void count_near_zeros(const float *o, const float *beside, int from, int to, int *candidates, int *near_zeros) {
  signed char energy[1152], value[1152];
  for (int i = from; i < to; i++) {
    union {
      float f;
      int bits;
    } e = {beside[i]}, a = {o[i]};
    energy[i] = (e.bits >> 23) - 127;
    value[i] = (a.bits >> 23 & 255) - 127;
  }
  for (int i = to; i < to + 128; i++) energy[i] = -127; // the last group may be a partial one
  for (int k = 0; k < 7; k++) {
    signed char limit = 9 + 2 * k, T = k;
    int n = 0, m = 0;
    for (int at = from; at < to; at += 128) { // totals in bytes: 32 lines at a time
      unsigned char bn = 0, bm = 0;
      for (int i = at; i < at + 128; i++) {
        bn += energy[i] >= limit;
        bm += (energy[i] >= limit) & (value[i] < T);
      }
      n += bn;
      m += bm;
    }
    if (!n) break;
    candidates[k] = n;
    near_zeros[k] = m;
  }
}

// Counts the candidates and the near-zeros among them, for each threshold. A candidate has active neighbours on both sides
// (8 below, 8 above). If one side were enough, the edge of a steep low-pass would look like rounding.
static void count(const float *o, int top, int *near_zeros, int *candidates, int stride) {
  float pair[1024], four[1024], sum[1024], e[1024];
  int n[Q] = {0}, m[Q] = {0};
  // The energy of 8 lines from i, by doubling. A running sum is not accurate enough after loud bass.
  for (int i = 12; i < top + 7; i++) pair[i] = o[i] * o[i] + o[i + 1] * o[i + 1];
  for (int i = 12; i < top + 5; i++) four[i] = pair[i] + pair[i + 2];
  for (int i = 12; i < top + 1; i++) sum[i] = four[i] + four[i + 4];
  for (int i = 20; i < top; i++) e[i] = sum[i - 8] < sum[i + 1] ? sum[i - 8] : sum[i + 1];
  count_near_zeros(o, e, 20, top, n, m);
  for (int k = 0; k < Q && n[k]; k++) {
    candidates[k * stride] += n[k];
    near_zeros[k * stride] += m[k];
  }
}

// One block at every alignment. share[k][c]: near-zero share of alignment c at threshold k (best grid jump, if the grid can
// jump). weight[k]: candidates behind it; 0 if too few.
static void frame(Ctx *c, long st) {
  const Shape *s = c->s;
  int N = s->hop, step = s->step, reps = N / step, top = N * s->top, *z = c->zeros, *t = c->total;
  source_read(c->src, st - 1, 3 * N + 1, c->pcm);
  memset(z, 0, 4 * Q * N);
  memset(t, 0, 4 * Q * N);
  for (int ch = 0; ch < 2; ch++)
    for (int i = 0; i < 3 * N; i++) c->x[ch][i] = c->pcm[2 * i + 2 + ch] - s->pre * c->pcm[2 * i + ch];
  for (int d = 0; d < N; d++) {
    float *l = c->o[0], *r = c->o[1], *mid = c->o[2], *side = c->o[3];
    int off = (st + d) % N;
    transform(c, c->x[0] + d, l, top + 8);
    transform(c, c->x[1] + d, r, top + 8);
    for (int i = 0; i < top + 8; i++) { // the transform is linear, so mid and side need none of their own
      mid[i] = (l[i] + r[i]) * (float)M_SQRT1_2;
      side[i] = (l[i] - r[i]) * (float)M_SQRT1_2;
    }
    for (int ch = 0; ch < 4; ch++) count(c->o[ch], top, z + off, t + off, N);
  }
  for (int k = 0; k < Q; k++) {
    double all = 0;
    for (int i = 0; i < N; i++) all += t[k * N + i];
    all /= N;
    c->weight[k] = all < 60 ? 0 : all;
    if (all < 60) continue;
    for (int a = 0; a < step; a++) {
      double b = 0;
      for (int j = 0; j < reps; j++) {
        int i = a + j * step;
        double v = z[k * N + i] / (t[k * N + i] > all / 2 ? t[k * N + i] : all / 2);
        if (v > b) b = v;
      }
      c->share[k * step + a] = b;
    }
  }
}

// Partial sort: puts the value at q[k] that a full sort would put there, with no larger one before it
// and no smaller one after it.
static void select_place(double *q, int lo, int hi, int k) {
  while (lo < hi) {
    double p = q[(lo + hi) / 2];
    int i = lo, j = hi;
    while (i <= j) {
      while (q[i] < p) i++;
      while (q[j] > p) j--;
      if (i <= j) {
        double t = q[i];
        q[i++] = q[j];
        q[j--] = t;
      }
    }
    if (k <= j) hi = j;
    else if (k >= i) lo = i;
    else return;
  }
}

static double strongest(const double *r, double *q, int step, int *at) { // (peak - median) / spread
  int b = 0;
  for (int c = 0; c < step; c++) {
    q[c] = r[c];
    if (r[c] > r[b]) b = c;
  }
  *at = b;
  int low = step * .159, mid = step / 2, high = step * .841;
  select_place(q, 0, step - 1, mid);
  select_place(q, 0, mid, low);
  select_place(q, mid, step - 1, high);
  return (r[b] - q[mid]) / ((q[high] - q[low]) / 2 + 1e-9);
}

static double frame_vote(Ctx *c, int *off) {
  double best = 0;
  *off = -1;
  for (int k = 0; k < Q; k++)
    if (c->weight[k] > 0) {
      int b;
      double v = strongest(c->share + k * c->s->step, c->q, c->s->step, &b);
      if (v > best) {
        best = v;
        *off = b;
      }
    }
  return best;
}

long mdct_part_length(int shape) { return 3 * SHAPES[shape].hop + 2; }
const char *mdct_codec(int shape) { return SHAPES[shape].codec; }
int mdct_votes(const Source *src, int shape, const long *starts, int n, Vote *out) {
  Ctx c;
  ctx_open(&c, src, shape);
  for (int i = 0; i < n; i++) {
    long st = starts[i] < 1 ? 1 : starts[i];
    frame(&c, st);
    out[i].at = (double)st / src->rate;
    out[i].strength = frame_vote(&c, &out[i].offset);
  }
  ctx_close(&c);
  return SHAPES[shape].step;
}

LossyHit mdct_search(const Source *src, int shape) {
  enum { FRAMES = 48 };
  Ctx c;
  ctx_open(&c, src, shape);
  int N = c.s->hop, step = c.s->step, used[Q] = {0}, f;
  LossyHit hit = {c.s->codec, 0, 0, 1, 0, 0};
  double *acc = calloc(Q * step, 8), *ex = calloc((long)FRAMES * Q * step, 8), *r = malloc(8 * N), *q = malloc(8 * N);
  for (f = 0; f < FRAMES; f++) {
    frame(&c, source_place(src, (f * 29 % FRAMES + .5) / FRAMES, 3 * N + 1026) + 1 + spread_start(f));
    for (int k = 0; k < Q; k++) { // weighted by evidence: the share is not reliable in blocks with few candidates
      double all = c.weight[k], mean = 0;
      if (all <= 0) continue;
      used[k]++;
      for (int a = 0; a < step; a++) {
        r[a] = all * c.share[k * step + a];
        acc[k * step + a] += r[a];
        mean += r[a] / step;
      }
      for (int a = 0; a < step; a++) ex[((long)f * Q + k) * step + a] = r[a] - mean;
    }
    if (f % 16 != 15) continue;
    hit.score = 0;
    for (int k = 0; k < Q; k++) {
      if (used[k] < 5) continue;
      int b;
      // FAAC shows its grid in few blocks only, thus drop no more than two.
      trimmed_sum(ex + (long)k * step, f + 1, Q * step, step, f < 40 ? 1 : 2, r);
      double v = strongest(r, q, step, &b);
      if (v <= hit.score) continue;
      for (int a = 0; a < step; a++) q[a] = acc[k * step + a];
      select_place(q, 0, step - 1, step / 2);
      hit.score = v;
      hit.ratio = acc[k * step + b] / (q[step / 2] + 1e-9);
      hit.offset = b;
      hit.threshold = 1 << k;
    }
    // Votes. A weak grid is not visible in one block, thus groups of 2, 4 and 8 blocks also vote. These are four tries.
    hit.log10p = 0;
    for (int g = 1; g <= 8; g *= 2) {
      int off[FRAMES], n = 0;
      for (int i = 0; i + g <= f + 1; i += g) {
        double best = 0;
        for (int k = 0; k < Q; k++) {
          int b, any = 0;
          memset(r, 0, 8 * step);
          for (int j = i; j < i + g; j++)
            for (int a = 0; a < step; a++) {
              double e = ex[((long)j * Q + k) * step + a];
              r[a] += e;
              any |= e != 0;
            }
          if (!any) continue;
          double v = strongest(r, q, step, &b);
          if (v > best) {
            best = v;
            off[n] = b;
          }
        }
        n += best > 0;
      }
      if (g == 1) hit.parts = n;
      double p = votes_log10p(votes_agree(off, n, step), n, step, 4. * step);
      if (p < hit.log10p) hit.log10p = p;
    }
    if (hit.score > 40 && hit.log10p < -11) break;
  }
  int seen = f < FRAMES ? f + 1 : FRAMES;
  for (int k = 0; k < Q; k++) {
    int b;
    if (used[k] < 5) continue;
    trimmed_sum(ex + (long)k * step, seen, Q * step, step, seen < 41 ? 1 : 2, r);
    int other = second_best(r, step, hit.offset);
    double top = r[other], v = strongest(r, q, step, &b), above = r[b] - q[step / 2];
    v *= (top - q[step / 2]) / (above + 1e-9); // the same median and spread
    if (v <= hit.second) continue;
    hit.second = v;
    hit.second_offset = other;
  }
  ctx_close(&c);
  free(acc);
  free(ex);
  free(r);
  free(q);
  return hit;
}
