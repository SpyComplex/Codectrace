// SPDX-License-Identifier: GPL-3.0-or-later
// Finds a turntable. It adds rumble below 20 Hz that repeats with each turn of the record. Thus the spectrum of the rumble
// is a comb at 33 1/3, 45 or 78 rpm. No digital device or tape machine turns at these speeds. But music can repeat at this
// rate: one bar at 133 1/3 bpm is as long as one turn. Thus the same comb in the loudness of the music makes the result
// unclear.
#include <fftw3.h>
#include <math.h>
#include <pthread.h>
#include <stdlib.h>
#include <string.h>
#include "codectrace.h"

extern pthread_mutex_t plan_lock;
static int cf(const void *a, const void *b) {
  float d = *(float *)a - *(float *)b;
  return d < 0 ? -1 : d > 0;
}

enum { Z = 1 << 19 };
// Average log power, whitened by the median within +-0.25 Hz, over stretches of 100 s (55 turns): short enough for a
// turntable with a small change of speed.
static void spectrum(const float *x, int n, double fs, int top, float *l) {
  int len = 100 * fs, parts;
  if (len > n) len = n;
  parts = n > len ? (int)ceil(2. * (n - len) / len) + 1 : 1;
  float *in = fftwf_malloc(4 * (Z + 2));
  fftwf_complex *o = fftwf_malloc(8 * (Z / 2 + 1));
  int hw = .25 * Z / fs;
  float *w = malloc(4 * (2 * hw + 1)), med = 1;
  pthread_mutex_lock(&plan_lock);
  fftwf_plan p = fftwf_plan_dft_r2c_1d(Z, in, o, FFTW_ESTIMATE);
  pthread_mutex_unlock(&plan_lock);
  memset(l, 0, 4 * (top + 1));
  for (int s = 0; s < parts; s++) {
    const float *y = x + (parts > 1 ? (long)s * (n - len) / (parts - 1) : 0);
    double m = 0;
    for (int i = 0; i < len; i++) m += y[i];
    m /= len;
    memset(in, 0, 4 * (Z + 2));
    for (int i = 0; i < len; i++) in[i] = (y[i] - m) * (.5 - .5 * cos(2 * M_PI * (i + .5) / len));
    fftwf_execute(p);
#define PW(i) (o[i][0] * o[i][0] + o[i][1] * o[i][1])
    for (int i = 0; i <= top; i++) {
      if (i % (hw / 8) == 0) {
        int c = 0;
        for (int j = i - hw < 1 ? 1 : i - hw; j < i + hw; j += 4) w[c++] = PW(j);
        qsort(w, c, 4, cf);
        med = w[c / 2] * 1.44 + 1e-9;
      }
      l[i] += log1pf(PW(i) / med) / parts;
    }
  }
  pthread_mutex_lock(&plan_lock);
  fftwf_destroy_plan(p);
  pthread_mutex_unlock(&plan_lock);
  fftwf_free(in);
  fftwf_free(o);
  free(w);
}

// Mean over the harmonics up to 13 Hz, each with an upper limit, so that a few strong ones (a beat) do not look like a comb.
static double comb(const float *l, double f, double fs) {
  int H = 13 / f;
  double s = 0;
  if (H > 24) H = 24;
  for (int h = 1; h <= H; h++) {
    double v = l[(int)lrint(f * h * Z / fs)];
    s += v < 3 ? v : 3;
  }
  return s / H;
}

static double judge(const float *l, double fs, double hz,
                    double *at) { // (comb at this speed - typical) / spread over other speeds
  float oth[8000];
  int n = 0;
  double best = 0;
  for (double f = .36; f < 1.5; f *= 1.0004) {
    int near = 0;
    static const double S[3] = {100 / 180., .75, 78.26 / 60};
    for (int i = 0; i < 3; i++) near |= fabs(f / S[i] - 1) < .008;
    double c = comb(l, f, fs);
    if (fabs(f / hz - 1) < .005 && c > best) {
      best = c;
      *at = f;
    }
    if (!near) oth[n++] = c;
  }
  qsort(oth, n, 4, cf);
  return (best - oth[n / 2]) / (oth[(int)(n * .84)] - oth[n / 2] + 1e-9);
}

int vinyl_analyze(const float *pcm, long n, int rate, VinylReport *out) { // any sample rate
  memset(out, 0, sizeof *out);
  int D = lrint(rate / 689.);
  double fs = (double)rate / D;
  int m = n / D, top = 14 * Z / fs;
  if (n < rate * 20L) return -1;
  float *sg[3], *l = malloc(4 * (top + 1));
  for (int k = 0; k < 3; k++) sg[k] = malloc(4 * m);
  double lm = 0;
  for (int i = 0; i < m; i++) {
    double M = 0, S = 0, a = 0;
    for (int j = 0; j < D; j++) {
      const float *p = pcm + 2 * ((long)i * D + j);
      double v = (p[0] + p[1]) * 32768;
      M += v;
      S += (p[0] - p[1]) * 32768;
      a += fabs(v - lm);
      lm = v;
    }
    sg[0][i] = S / D / 2;
    sg[1][i] = M / D / 2;
    sg[2][i] = log(a / D + 4);
  }
  static const double HZ[3] = {100 / 180., .75, 78.26 / 60}, RPM[3] = {100 / 3., 45, 78.26};
  double sc[3][3], at[3][3];
  for (int k = 0; k < 3; k++) {
    spectrum(sg[k], m, fs, top, l);
    for (int r = 0; r < 3; r++) sc[k][r] = judge(l, fs, HZ[r], &at[k][r]);
  }
  for (int r = 0; r < 3; r++)
    for (int k = 0; k < 2; k++)
      if (sc[k][r] > out->score) {
        out->score = sc[k][r];
        out->music = sc[2][r];
        out->rpm = at[k][r] * 60;
        out->nominal = RPM[r];
      }
  // rumble level: side channel, 2..20 Hz
  {
    double a = 0, b = 0, s2 = 0, ka = 1 - exp(-2 * M_PI * 20 / fs), kb = 1 - exp(-2 * M_PI * 2 / fs), lp = 0;
    for (int i = 0; i < m; i++) {
      a += ka * (sg[0][i] - a);
      lp += ka * (a - lp);
      b += kb * (lp - b);
      s2 += (lp - b) * (lp - b);
    }
    out->rumble_db = 10 * log10(s2 / m / 32768 / 32768 + 1e-12);
  }
  out->vinyl = out->score < VINYL_THRESHOLD ? 0 : out->music > out->score / 2 ? 2 : 1;
  for (int k = 0; k < 3; k++) free(sg[k]);
  free(l);
  return 0;
}
