// SPDX-License-Identifier: GPL-3.0-or-later
// The statistics. Music has no preferred block alignment: shift a clean recording by a few samples and everything about it
// is the same. So without a grid, each stretch's favourite alignment is a uniform draw from N, and the chance that `agree`
// of n stretches land within +-1 of one given alignment is a binomial tail with p = 3/N. Multiplying by the number of
// alignments, drifts, ranges and codecs tried gives an upper limit for finding such agreement anywhere by luck.
// It assumes that the stretches are independent. It is NOT the probability that the file is lossless.
#include <math.h>
#include <pthread.h>
#include <stdlib.h>
#include <string.h>
#include "codectrace.h"
// Stretches must not all start at the same place within a block: a stretch slightly prefers the ends of its own search
// range, and if the step is a multiple of the block length those preferences add up to a false grid.
long spread_start(long i) { return (long)(fmod(i * .6180339887, 1) * 1024); }
// The largest number of offsets within one sample of one of them.
int votes_agree(const int *off, int n, int N) {
  int best = 0;
  for (int i = 0; i < n; i++) {
    int c = 0;
    for (int j = 0; j < n; j++) {
      int d = abs(off[i] - off[j]);
      c += d <= 1 || d == N - 1;
    }
    if (c > best) best = c;
  }
  return best;
}
double votes_log10p(int agree, int n, int N, double tries) {
  double p = 3. / N, s = 0;
  if (agree < 2) return 0;
  double top = lgamma(n + 1.) - lgamma(agree + 1.) - lgamma(n - agree + 1.) + agree * log(p) +
               (n - agree) * log1p(-p); // log of the first term
  for (int k = agree; k <= n; k++) {
    double t = lgamma(n + 1.) - lgamma(k + 1.) - lgamma(n - k + 1.) + k * log(p) + (n - k) * log1p(-p);
    s += exp(t - top);
    if (t < top - 40) break;
  }
  double r = (top + log(s) + log(tries)) / M_LN10;
  return r < 0 ? r : 0;
}
double votes_sigma(double log10p) { // the same chance as a distance on the normal curve (one-sided)
  double lo = 0, hi = 40, t = log10p * M_LN10;
  if (log10p > -.302) return 0;
  for (int i = 0; i < 60; i++) {
    double z = (lo + hi) / 2, q = z < 30 ? log(.5 * erfc(z / M_SQRT2)) : -z * z / 2 - log(z * 2.5066283);
    if (q > t) lo = z;
    else hi = z;
  }
  return lo;
}
static const struct {
  int shape, rate;
  double step;
} SCANS[] = {// seconds between stretches; MP3 stretches are 0.4 s, others one block
             {MP3, 44100, 1},        {AAC_SINE, 44100, .5},    {AAC_KBD, 44100, .5},   {VORBIS_LONG, 44100, .5},
             {OPUS_CELT, 48000, .5}, {HE_AAC_SINE, 22050, .5}, {HE_AAC_KBD, 22050, .5}};
enum { NSCAN = sizeof SCANS / sizeof *SCANS, CHUNK = 8 };
typedef struct {
  const float *pcm;
  long n;
  int rate, rates[NSCAN], count[NSCAN], align[NSCAN], scan, at;
  Source src[NSCAN];
  Vote *v[NSCAN];
  pthread_mutex_t mu;
} Work;
static void *run(void *a) {
  Work *w = a;
  for (;;) {
    pthread_mutex_lock(&w->mu);
    while (w->scan < NSCAN && w->at >= w->count[w->scan]) {
      w->scan++;
      w->at = 0;
    }
    int s = w->scan, i = w->at;
    w->at += CHUNK;
    pthread_mutex_unlock(&w->mu);
    if (s >= NSCAN) return 0;
    int m = w->count[s] - i;
    if (m > CHUNK) m = CHUNK;
    long st[CHUNK];
    for (int j = 0; j < m; j++) st[j] = (long)((i + j) * SCANS[s].step * w->rates[s]) + spread_start(i + j);
    int N = SCANS[s].shape == MP3 ? mp3_votes(&w->src[s], st, m, w->v[s] + i)
                                  : mdct_votes(&w->src[s], SCANS[s].shape, st, m, w->v[s] + i);
    w->align[s] = N;
  }
}
// Best straight line (alignment against time) through votes a..b: a constant offset, or a drift of up to 50 ppm.
static Section line(const Vote *v, int a, int b, int N, int rate, double extra) {
  Section best = {0};
  double T = v[b - 1].at - v[a].at, max = 50e-6 * rate;
  int nv = 0, S = ceil(max * T);
  int *h = calloc(N + 2, sizeof *h);
  for (int i = a; i < b; i++) nv += v[i].offset >= 0;
  for (int j = 0; j <= 2 * S; j++) { // no drift first, so that a tie goes to the simplest answer
    int s = j & 1 ? -(j + 1) / 2 : j / 2;
    double d = S ? s * max / S : 0;
    memset(h, 0, (N + 2) * sizeof *h);
    for (int i = a; i < b; i++)
      if (v[i].offset >= 0) h[(int)floor(fmod(v[i].offset - d * (v[i].at - v[a].at) + .5 + 1000. * N, N))]++;
    for (int c = 0; c < N; c++) {
      int k = h[c] + h[(c + 1) % N] + h[(c + N - 1) % N];
      if (k > best.agree) {
        best.agree = k;
        best.offset = c;
        best.drift = d;
      }
    }
  }
  free(h);
  best.votes = nv;
  best.from = v[a].at;
  best.to = v[b - 1].at;
  best.log10p = votes_log10p(best.agree, nv, N, (double)N * (2 * S + 1) * extra);
  return best;
}
int lossy_scan(const float *pcm, long n, int rate, int threads, Section *out, int max) {
  if (rate < 44100 || n < rate * 10L) return -1;
  Work w = {pcm, n, rate};
  pthread_mutex_init(&w.mu, 0);
  int found = 0;
  for (int s = 0; s < NSCAN; s++) {
    w.rates[s] = SCANS[s].rate;
    if (rate % 48000 == 0 && w.rates[s] % 44100 == 0)
      w.rates[s] = 48000; // the codec most likely ran at the rate of the file
    if (rate % 48000 == 0 && w.rates[s] == 22050) w.rates[s] = 24000;
    source_open(&w.src[s], pcm, n, rate, w.rates[s], 0);
    long len = SCANS[s].shape == MP3 ? mp3_part_length() : mdct_part_length(SCANS[s].shape);
    w.count[s] = (w.src[s].frames - len - 1024) / (SCANS[s].step * w.rates[s]);
    w.v[s] = calloc(w.count[s] + 1, sizeof(Vote));
  }
  pthread_t th[64];
  if (threads > 64) threads = 64;
  for (int i = 1; i < threads; i++) pthread_create(&th[i], 0, run, &w);
  run(&w);
  for (int i = 1; i < threads; i++) pthread_join(th[i], 0);
  for (int s = 0; s < NSCAN; s++) {
    Vote *v = w.v[s];
    int m = w.count[s], N = w.align[s];
    // whole track, halves, quarters .. down to 16 stretches, each also shifted by half its length; repeat for more sections
    int ranges = 0;
    for (int L = m; L >= 16; L /= 2) ranges += 2 * (m / L);
    for (int round = 0; round < 8 && found < max; round++) {
      Section b = {0};
      for (int L = m; L >= 16; L /= 2)
        for (int a = 0; a + L <= m; a += L > 1 ? L / 2 : 1) {
          Section c = line(v, a, a + L, N, w.rates[s], (double)ranges * NSCAN);
          if (c.log10p < b.log10p) b = c;
        }
      if (b.log10p > -6) break;
      b.codec = SCANS[s].shape == MP3 ? "MP3" : mdct_codec(SCANS[s].shape);
      b.rate = w.rates[s];
      double lo = 1e9, hi = 0;
      for (int i = 0; i < m; i++) { // votes on the line: they set the section's limits, and are used up
        if (v[i].offset < 0 || v[i].at < b.from || v[i].at > b.to) continue;
        double e = fmod(v[i].offset - b.offset - b.drift * (v[i].at - b.from) + 1000.5 * N, N) - .5 * N;
        if (fabs(e) < 2) {
          if (v[i].at < lo) lo = v[i].at;
          if (v[i].at > hi) hi = v[i].at;
          v[i].offset = -1;
        }
      }
      b.from = lo;
      b.to = hi;
      out[found++] = b;
    }
    free(v);
    source_close(&w.src[s]);
  }
  for (int i = 1; i < found; i++)
    for (int j = i; j > 0 && out[j].log10p < out[j - 1].log10p; j--) {
      Section t = out[j];
      out[j] = out[j - 1];
      out[j - 1] = t;
    }
  int kept = 0;
  for (int i = 0; i < found; i++) { // related codecs light up on each other's files: keep the best of what overlaps
    int echo = 0;
    for (int j = 0; j < kept; j++) {
      double lo = fmax(out[i].from, out[j].from), hi = fmin(out[i].to, out[j].to);
      echo |= hi - lo >= .5 * (out[i].to - out[i].from);
    }
    if (!echo) out[kept++] = out[i];
  }
  return kept;
}
