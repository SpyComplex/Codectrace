// SPDX-License-Identifier: GPL-3.0-or-later
// Reads a stretch of the track at another sample rate, optionally starting between two samples. Windowed sinc,
// zero delay: without a shift, output sample 0 is input sample 0. Nothing is converted until it is asked for. The output is
// in units of the 16-bit step, because all limits in the searches are.
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include "codectrace.h"

double bessel(double x) {
  double s = 1, t = 1;
  for (int k = 1; k < 60; k++) {
    t *= x / 2 / k;
    s += t * t;
  }
  return s;
}

void source_open(Source *s, const float *pcm, long n, int from, int to, double shift) {
  memset(s, 0, sizeof *s);
  s->pcm = pcm;
  s->in = s->frames = n;
  s->rate = to;
  if (from == to && shift == 0) return;
  int a = from, b = to;
  while (b) {
    int t = a % b;
    a = b;
    b = t;
  }
  int L = s->up = to / a, M = s->down = from / a;
  s->frames = n * L / M - 2;
  int H = s->reach = 48 * (int)ceil(from / 2. / to); // samples to each side; more for a high-resolution input
  double fc = (to < from ? (double)to / from : 1) * .975;
  s->filter = malloc(sizeof(float) * L * 2 * H);
  for (int ph = 0; ph < L; ph++) {
    double sum = 0, v[2 * H];
    for (int i = 0; i < 2 * H; i++) {
      double d = i - H + 1 - (double)ph / L - shift * M / L, x = d / H;
      sum += v[i] =
          fabs(x) >= 1 ? 0 : (fabs(d) < 1e-9 ? fc : sin(M_PI * fc * d) / (M_PI * d)) * bessel(10 * sqrt(1 - x * x));
    }
    for (int i = 0; i < 2 * H; i++) s->filter[ph * 2 * H + i] = v[i] / sum * 32768;
  }
}

void source_close(Source *s) {
  free(s->filter);
  s->filter = 0;
}

void source_read(const Source *s, long at, long count, float *lr) {
  int H = s->reach;
  for (long k = 0; k < count; k++, at++) {
    if (at < 0 || at >= s->frames) {
      lr[2 * k] = lr[2 * k + 1] = 0;
      continue;
    }
    if (!s->filter) {
      lr[2 * k] = s->pcm[2 * at] * 32768;
      lr[2 * k + 1] = s->pcm[2 * at + 1] * 32768;
      continue;
    }
    long pos = at * s->down / s->up - H + 1;
    const float *c = s->filter + (at * s->down % s->up) * 2 * H;
    float l = 0, r = 0;
    int i0 = pos < 0 ? -pos : 0, i1 = pos + 2 * H > s->in ? s->in - pos : 2 * H;
    for (int i = i0; i < i1; i++) {
      l += c[i] * s->pcm[2 * (pos + i)];
      r += c[i] * s->pcm[2 * (pos + i) + 1];
    }
    lr[2 * k] = l;
    lr[2 * k + 1] = r;
  }
}

long source_place(const Source *s, double share, long length) {
  long last = s->frames - length;
  if (!s->loud) return share * last;
  double x = share * s->nloud;
  int i = x < s->nloud ? x : s->nloud - 1;
  long at = (s->loud[i] + x - i) * .5 * s->rate;
  return at < last ? at : last;
}
