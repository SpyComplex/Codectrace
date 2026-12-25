// SPDX-License-Identifier: GPL-3.0-or-later
// Codecs that quantise a plain MDCT. Redo the transform at every block alignment: at the encoder's own
// alignment and window shape, coefficients it rounded to zero reappear as near-zeros beside active ones.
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
static int cmp(const void *a, const void *b) {
  double d = *(double *)a - *(double *)b;
  return d < 0 ? -1 : d > 0;
}
pthread_mutex_t plan_lock = PTHREAD_MUTEX_INITIALIZER; // FFTW planning is not thread-safe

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
enum { Q = 7 }; // near-zero thresholds 1, 2 .. 64 LSB: added noise lifts the zeros
typedef struct {
  const Shape *s;
  const Source *src;
  float *w, *pcm, *in, *x[2], *o[4], (*z)[2], (*twiddle)[2]; // x: left, right. o: left, right, mid, side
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
  c->twiddle = malloc(4 * N);
  c->zeros = malloc(4 * Q * N);
  c->total = malloc(4 * Q * N);
  c->share = malloc(8 * Q * s->step);
  c->q = malloc(8 * N);
  make_window(s, c->w);
  for (int i = 0; i < N / 2; i++) { // applied before and after the FFT; the scale keeps white noise at its level
    double angle = -M_PI * (8 * i + 1) / (8 * N), scale = pow(2. / N, .25);
    c->twiddle[i][0] = scale * cos(angle);
    c->twiddle[i][1] = scale * sin(angle);
  }
  pthread_mutex_lock(&plan_lock);
  c->plan = fftwf_plan_dft_1d(N / 2, c->z, c->z, FFTW_FORWARD, FFTW_ESTIMATE);
  pthread_mutex_unlock(&plan_lock);
}
static void ctx_close(Ctx *c) {
  pthread_mutex_lock(&plan_lock);
  fftwf_destroy_plan(c->plan);
  pthread_mutex_unlock(&plan_lock);
  fftwf_free(c->z);
  free(c->w);
  free(c->pcm);
  free(c->in);
  for (int i = 0; i < 2; i++) free(c->x[i]);
  for (int i = 0; i < 4; i++) free(c->o[i]);
  free(c->twiddle);
  free(c->zeros);
  free(c->total);
  free(c->share);
  free(c->q);
}
// The transform of one block (a DCT-IV) by a complex FFT of half the length, which FFTW does much faster than its own
// DCT-IV.
static void transform(Ctx *c, const float *u, float *out) {
  int N = c->s->hop, h = N / 2;
  const float *w = c->w;
  float *in = c->in, (*z)[2] = c->z, (*tw)[2] = c->twiddle;
  for (int i = 0; i < h; i++) { // fold two hops into one
    in[i] = -u[3 * h - 1 - i] * w[3 * h - 1 - i] - u[3 * h + i] * w[3 * h + i];
    in[h + i] = u[i] * w[i] - u[N - 1 - i] * w[N - 1 - i];
  }
  for (int i = 0; i < h; i++) {
    float a = in[2 * i], b = in[N - 1 - 2 * i];
    z[i][0] = a * tw[i][0] - b * tw[i][1];
    z[i][1] = a * tw[i][1] + b * tw[i][0];
  }
  fftwf_execute(c->plan);
  for (int i = 0; i < h; i++) {
    out[2 * i] = z[i][0] * tw[i][0] - z[i][1] * tw[i][1];
    out[N - 1 - 2 * i] = -z[i][0] * tw[i][1] - z[i][1] * tw[i][0];
  }
}
// Counts the candidates and the near-zeros among them, for each threshold. A candidate has active neighbours on both sides
// (8 below, 8 above). With one side enough, the edge of a steep low-pass looks like rounding.
static void count(const float *o, int top, int *near_zeros, int *candidates, int stride) {
  float sum[1024], e[1024], a[1024];
  for (int i = 12; i < top + 1; i++) { // 8 lines from i. No running sum: it keeps residue from loud bass
    float s = 0;
    for (int j = 0; j < 8; j++) s += o[i + j] * o[i + j];
    sum[i] = s;
  }
  for (int i = 20; i < top; i++) {
    e[i] = sum[i - 8] < sum[i + 1] ? sum[i - 8] : sum[i + 1];
    a[i] = fabsf(o[i]);
  }
  for (int k = 0; k < Q; k++) {
    float T = 1 << k, limit = 8 * 64 * T * T;
    int n = 0, m = 0;
    for (int i = 20; i < top; i++) {
      n += e[i] >= limit;
      m += (e[i] >= limit) & (a[i] < T);
    }
    if (!n) break;
    candidates[k * stride] += n;
    near_zeros[k * stride] += m;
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
    transform(c, c->x[0] + d, l);
    transform(c, c->x[1] + d, r);
    for (int i = 0; i < N; i++) { // the transform is linear, so mid and side need none of their own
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
static double strongest(const double *r, double *q, int step, int *at) { // (peak - median) / spread
  int b = 0;
  for (int c = 0; c < step; c++) {
    q[c] = r[c];
    if (r[c] > r[b]) b = c;
  }
  *at = b;
  qsort(q, step, 8, cmp);
  return (r[b] - q[step / 2]) / ((q[(int)(step * .841)] - q[(int)(step * .159)]) / 2 + 1e-9);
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
  int N = c.s->hop, step = c.s->step, used[Q] = {0};
  LossyHit hit = {c.s->codec, 0, 0, 1, 0, 0};
  double *acc = calloc(Q * step, 8), *ex = calloc((long)FRAMES * Q * step, 8), *r = malloc(8 * N), *q = malloc(8 * N);
  for (int f = 0; f < FRAMES; f++) {
    frame(&c, source_place(src, (f * 29 % FRAMES + .5) / FRAMES, 3 * N + 1026) + 1 + spread_start(f));
    for (int k = 0; k < Q; k++) { // weighted by evidence: sparse frames give wild shares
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
      // FAAC shows its grid in few blocks, so drop no more than two.
      trimmed_sum(ex + (long)k * step, f + 1, Q * step, step, f < 40 ? 1 : 2, r);
      double v = strongest(r, q, step, &b);
      if (v <= hit.score) continue;
      for (int a = 0; a < step; a++) q[a] = acc[k * step + a];
      qsort(q, step, 8, cmp);
      hit.score = v;
      hit.ratio = acc[k * step + b] / (q[step / 2] + 1e-9);
      hit.offset = b;
      hit.threshold = 1 << k;
    }
    // Votes. A faint grid does not show in one block, so groups of 2, 4 and 8 blocks also vote as one. That makes four
    // tries.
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
  ctx_close(&c);
  free(acc);
  free(ex);
  free(r);
  free(q);
  return hit;
}
