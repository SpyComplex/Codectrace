// SPDX-License-Identifier: GPL-3.0-or-later
// MP3: a search over its hybrid transform (32-band filterbank, then an MDCT per band), and estimates of what the encoder
// did. The filterbank window, band tables and block types come from the MPEG-1 Audio Layer III standard (ISO 11172-3).
#include <math.h>
#include <pthread.h>
#include <stdlib.h>
#include <string.h>
#include "codectrace.h"

static const int ENWIN[257] = {
    0,      -1,     -1,     -1,     -1,     -1,     -1,     -2,     -2,     -2,     -2,     -3,     -3,     -4,     -4,
    -5,     -5,     -6,     -7,     -7,     -8,     -9,     -10,    -11,    -13,    -14,    -16,    -17,    -19,    -21,
    -24,    -26,    -29,    -31,    -35,    -38,    -41,    -45,    -49,    -53,    -58,    -63,    -68,    -73,    -79,
    -85,    -91,    -97,    -104,   -111,   -117,   -125,   -132,   -139,   -147,   -154,   -161,   -169,   -176,   -183,
    -190,   -196,   -202,   -208,   213,    218,    222,    225,    227,    228,    228,    227,    224,    221,    215,
    208,    200,    189,    177,    163,    146,    127,    106,    83,     57,     29,     -2,     -36,    -72,    -111,
    -153,   -197,   -244,   -294,   -347,   -401,   -459,   -519,   -581,   -645,   -711,   -779,   -848,   -919,   -991,
    -1064,  -1137,  -1210,  -1283,  -1356,  -1428,  -1498,  -1567,  -1634,  -1698,  -1759,  -1817,  -1870,  -1919,  -1962,
    -2001,  -2032,  -2057,  -2075,  -2085,  -2087,  -2080,  -2063,  2037,   2000,   1952,   1893,   1822,   1739,   1644,
    1535,   1414,   1280,   1131,   970,    794,    605,    402,    185,    -45,    -288,   -545,   -814,   -1095,  -1388,
    -1692,  -2006,  -2330,  -2663,  -3004,  -3351,  -3705,  -4063,  -4425,  -4788,  -5153,  -5517,  -5879,  -6237,  -6589,
    -6935,  -7271,  -7597,  -7910,  -8209,  -8491,  -8755,  -8998,  -9219,  -9416,  -9585,  -9727,  -9838,  -9916,  -9959,
    -9966,  -9935,  -9863,  -9750,  -9592,  -9389,  -9139,  -8840,  -8492,  -8092,  -7640,  -7134,  6574,   5959,   5288,
    4561,   3776,   2935,   2037,   1082,   70,     -998,   -2122,  -3300,  -4533,  -5818,  -7154,  -8540,  -9975,  -11455,
    -12980, -14548, -16155, -17799, -19478, -21189, -22929, -24694, -26482, -28289, -30112, -31947, -33791, -35640, -37489,
    -39336, -41176, -43006, -44821, -46617, -48390, -50137, -51853, -53534, -55178, -56778, -58333, -59838, -61289, -62684,
    -64019, -65290, -66494, -67629, -68692, -69679, -70590, -71420, -72169, -72835, -73415, -73908, -74313, -74630, -74856,
    -74992, 75038};

enum {
  LINES = 576,                 // spectral lines, samples and alignments per granule (block)
  GRANULES = 30,               // granules in one stretch, 0.4 s
  SLOTS = (GRANULES + 3) * 18, // filterbank steps in one stretch
  LEVELS = 7,                  // near-zero limits 1, 2 .. 64 LSB: with added noise, the zeros are larger
  GROUPS = 10,                 // a stretch is split into this many groups in time
  STRETCHES = 10,              // stretches in the normal check
  STRETCH_SAMPLES = SLOTS * 32 + 544
};

enum { LONG, START, SHORT, STOP, UNKNOWN };

static float window[512], bank[32][64], fold[36][32], dct[18][18], alias_s[8], alias_a[8];
static float slope[4][36], long_cos[18][36], short_mdct[6][12];
static double scale;
static pthread_once_t once = PTHREAD_ONCE_INIT;

static void setup(void) {
  static const double c[8] = {-0.6, -0.535, -0.33, -0.185, -0.095, -0.041, -0.0142, -0.0037};
  for (int i = 1; i < 257; i++) {
    double v = ENWIN[i] / 65536.0 / 32;
    window[i] = v;
    window[512 - i] = i & 63 ? -v : v;
  }
  for (int k = 0; k < 32; k++)
    for (int i = 0; i < 64; i++) bank[k][i] = cos((2 * k + 1) * (i - 16) * M_PI / 64);
  for (int i = 0; i < 18; i++)
    for (int t = 0; t < 36; t++) long_cos[i][t] = cos(M_PI / 72 * (2 * t + 19) * (2 * i + 1));
  for (int i = 0; i < 6; i++)
    for (int t = 0; t < 12; t++) short_mdct[i][t] = sin(M_PI / 12 * (t + .5)) * cos(M_PI / 24 * (2 * t + 7) * (2 * i + 1));
  for (int t = 0; t < 36; t++) {
    double s = sin(M_PI / 36 * (t + .5));
    slope[LONG][t] = s;
    slope[START][t] = t < 18 ? s : t < 24 ? 1 : t < 30 ? sin(M_PI / 12 * (t - 18 + .5)) : 0;
    slope[STOP][t] = t < 6 ? 0 : t < 12 ? sin(M_PI / 12 * (t - 6 + .5)) : t < 18 ? 1 : s;
  }
  for (int i = 0; i < 8; i++) {
    alias_s[i] = 1 / sqrt(1 + c[i] * c[i]);
    alias_a[i] = c[i] / sqrt(1 + c[i] * c[i]);
  }
  // This scale keeps white noise at its level, so limits can be given in units of the 16-bit input.
  scale = sqrt(64. / 18);
  for (int t = 0; t < 36; t++) // window, scale, and the inversion of the odd bands
    for (int k = 0; k < 32; k++) fold[t][k] = (k & t & 1 ? -scale : scale) * sin(M_PI / 36 * (t + .5));
  for (int i = 0; i < 18; i++)
    for (int t = 0; t < 18; t++) dct[i][t] = cos(M_PI / 72 * (2 * i + 1) * (2 * t + 1));
}

static int compare(const void *a, const void *b) {
  double d = *(const double *)a - *(const double *)b;
  return d < 0 ? -1 : d > 0;
}

// Channel 0 left, 1 right, 2 mid, 3 side.
static void pick_channel(const float *stereo, long n, int ch, float *x) {
  for (long i = 0; i < n; i++) {
    const float *q = stereo + 2 * i;
    x[i] = ch == 0 ? q[0] : ch == 1 ? q[1] : (q[0] + (ch == 2 ? q[1] : -q[1])) * (float)M_SQRT1_2;
  }
}

static void filterbank(const float *x, float *out) { // 512 samples, oldest first, to 32 bands
  float y[64] = {0};
  for (int j = 0; j < 8; j++)
    for (int i = 0; i < 64; i++) y[i] += window[i + 64 * j] * x[511 - i - 64 * j];
  for (int k = 0; k < 32; k++) {
    float s = 0;
    for (int i = 0; i < 64; i++) s += bank[k][i] * y[i];
    out[k] = s;
  }
}

static void reduce_alias(float *o) {
  for (int k = 1; k < 32; k++)
    for (int i = 0; i < 8; i++) {
      float a = o[k * 18 - 1 - i], b = o[k * 18 + i];
      o[k * 18 - 1 - i] = a * alias_s[i] + b * alias_a[i];
      o[k * 18 + i] = b * alias_s[i] - a * alias_a[i];
    }
}

static void band_input(float (*slots)[32], int k, float *z) { // 36 steps of one band, odd bands frequency-inverted
  for (int t = 0; t < 36; t++) z[t] = k & t & 1 ? -slots[t][k] : slots[t][k];
}

typedef float Eight __attribute__((vector_size(32), aligned(4), may_alias)); // eight bands

// The usual block type, written for speed: eight bands at the same time, and 36 steps folded into 18 before the transform.
static void long_block(float (*slots)[32], float *restrict o) {
  float v[18][32];
  for (int k = 0; k < 32; k += 8) {
    Eight in[18];
#define AT(t) (*(const Eight *)&slots[t][k] * *(const Eight *)&fold[t][k])
    for (int i = 0; i < 9; i++) {
      in[i] = -AT(26 - i) - AT(27 + i);
      in[9 + i] = AT(i) - AT(17 - i);
    }
#undef AT
    for (int i = 0; i < 18; i += 6) { // six lines at the same time use both multipliers of the processor
      Eight s[6] = {0};
      for (int t = 0; t < 18; t++)
        for (int j = 0; j < 6; j++) s[j] += in[t] * dct[i + j][t];
      for (int j = 0; j < 6; j++) *(Eight *)&v[i + j][k] = s[j];
    }
  }
  for (int k = 0; k < 32; k++)
    for (int i = 0; i < 18; i++) o[k * 18 + i] = v[i][k];
  reduce_alias(o);
}

static void any_block(float (*slots)[32], int type, float *o) {
  for (int k = 0; k < 32; k++) {
    float z[36];
    band_input(slots, k, z);
    if (type == SHORT) {
      for (int w = 0; w < 3; w++)
        for (int i = 0; i < 6; i++) {
          float s = 0;
          for (int t = 0; t < 12; t++) s += z[6 + 6 * w + t] * short_mdct[i][t];
          o[(k * 6 + i) * 3 + w] = s * scale * (float)1.7320508;
        }
    } else {
      for (int i = 0; i < 18; i++) {
        float s = 0;
        for (int t = 0; t < 36; t++) s += z[t] * slope[type][t] * long_cos[i][t];
        o[k * 18 + i] = s * scale;
      }
    }
  }
  if (type != SHORT) reduce_alias(o);
}

// ---- Search ----

typedef double Counts[LEVELS][LINES]; // per near-zero limit and alignment

// Counts the candidates (lines beside active ones) and the near-zeros among them, for each limit.
static void count(const float *o, int off, Counts zeros, Counts candidates, Counts group) {
  float two[LINES], four[LINES], eight[LINES], near[LINES];
  int n[LEVELS] = {0}, m[LEVELS] = {0};
  // The energy of the 17 lines around i, by doubling. A running sum is not accurate enough after loud bass.
  for (int i = 12; i < 567; i++) two[i] = o[i] * o[i] + o[i + 1] * o[i + 1];
  for (int i = 12; i < 565; i++) four[i] = two[i] + two[i + 2];
  for (int i = 12; i < 561; i++) eight[i] = four[i] + four[i + 4];
  // Active: at least 17 * 64 * limit * limit.
  for (int i = 20; i < 560; i++) near[i] = (eight[i - 8] + eight[i] + o[i + 8] * o[i + 8]) * (8 / 17.f);
  count_near_zeros(o, near, 20, 560, n, m);
  for (int k = 0; k < LEVELS && n[k]; k++) {
    candidates[k][off] += n[k];
    zeros[k][off] += m[k];
    group[k][off] += m[k];
  }
}

// Transforms one stretch at all 576 alignments. `grouped` holds the near-zeros separately for each group in time.
static void stretch(const Source *src, long start, Counts zeros, Counts candidates, Counts grouped[GROUPS]) {
  static _Thread_local float slots[2][SLOTS][32], x[SLOTS * 32 + 512], o[4][LINES], pcm[2 * STRETCH_SAMPLES];
  source_read(src, start, STRETCH_SAMPLES, pcm);
  memset(zeros, 0, sizeof(Counts));
  memset(candidates, 0, sizeof(Counts));
  memset(grouped, 0, GROUPS * sizeof(Counts));
  for (int phase = 0; phase < 32; phase++) {
    for (int ch = 0; ch < 2; ch++) {
      pick_channel(pcm + 2 * phase, SLOTS * 32 + 512, ch, x);
      for (int s = 0; s < SLOTS; s++) filterbank(x + s * 32, slots[ch][s]);
    }
    for (int a = 0; a < 18; a++)
      for (int g = 0; g < GRANULES; g++) {
        for (int ch = 0; ch < 2; ch++) long_block(slots[ch] + a + g * 18, o[ch]);
        for (int i = 0; i < LINES; i++) { // the transform is linear, so mid and side need none of their own
          o[2][i] = (o[0][i] + o[1][i]) * (float)M_SQRT1_2;
          o[3][i] = (o[0][i] - o[1][i]) * (float)M_SQRT1_2;
        }
        for (int ch = 0; ch < 4; ch++)
          count(o[ch], (start + phase + a * 32) % LINES, zeros, candidates, grouped[g * GROUPS / GRANULES]);
      }
  }
}

static void middle(const double *r, double *median, double *spread) {
  double q[LINES];
  memcpy(q, r, sizeof q);
  qsort(q, LINES, sizeof *q, compare);
  *median = q[288];
  *spread = (q[484] - q[91]) / 2 + 1e-9;
}

// (peak - median) / spread over the alignments
static double strongest(const double *r, int *at) {
  double median, spread;
  int b = 0;
  for (int i = 0; i < LINES; i++)
    if (r[i] > r[b]) b = i;
  middle(r, &median, &spread);
  *at = b;
  return (r[b] - median) / spread;
}

static double fewest(const double *r) {
  double lo = r[0];
  for (int i = 1; i < LINES; i++)
    if (r[i] < lo) lo = r[i];
  return lo;
}

// The favourite alignment of one stretch. A click looks like a grid for about 3 granules, but MP3 audio shows its grid all
// the time. Thus each alignment loses its best 9 of 30 granules.
static double vote(Counts candidates, Counts grouped[GROUPS], int *offset) {
  double best = 0;
  for (int k = 0; k < LEVELS; k++) {
    double r[LINES];
    int at;
    if (fewest(candidates[k]) < 1500) continue;
    for (int g = 0; g < GROUPS; g++) {
      double mean = 0;
      for (int i = 0; i < LINES; i++) mean += grouped[g][k][i] / LINES;
      for (int i = 0; i < LINES; i++) grouped[g][k][i] -= mean;
    }
    trimmed_sum(grouped[0][k], GROUPS, LEVELS * LINES, LINES, 3, r);
    double v = strongest(r, &at);
    if (v > best) {
      best = v;
      *offset = at;
    }
  }
  return best;
}

long mp3_part_length(void) { return STRETCH_SAMPLES; }

int mp3_votes(const Source *src, const long *starts, int n, Vote *out) {
  static _Thread_local Counts zeros, candidates, grouped[GROUPS];
  pthread_once(&once, setup);
  for (int i = 0; i < n; i++) {
    stretch(src, starts[i], zeros, candidates, grouped);
    out[i].at = (double)starts[i] / src->rate;
    out[i].offset = -1;
    out[i].strength = vote(candidates, grouped, &out[i].offset);
  }
  return LINES;
}

LossyHit mp3_search(const Source *src) {
  static const int ORDER[STRETCHES] = {2, 5, 8, 0, 1, 3, 4, 6, 7, 9};
  static _Thread_local Counts zeros, candidates, z, c, excess[STRETCHES], grouped[GROUPS];
  LossyHit hit = {"MP3", 0, 0, 1, 0, 1};
  int offsets[STRETCHES], votes = 0, s;
  pthread_once(&once, setup);
  memset(zeros, 0, sizeof zeros);
  memset(candidates, 0, sizeof candidates);
  for (s = 0; s < STRETCHES; s++) {
    stretch(src, source_place(src, (ORDER[s] + .5) / STRETCHES, SLOTS * 32 + 2048) + spread_start(s), z, c, grouped);
    for (int k = 0; k < LEVELS; k++) {
      double a = 0, b = 0;
      for (int i = 0; i < LINES; i++) {
        a += z[k][i];
        b += c[k][i];
        zeros[k][i] += z[k][i];
        candidates[k][i] += c[k][i];
      }
      for (int i = 0; i < LINES; i++) excess[s][k][i] = z[k][i] - a / (b + 1e-9) * c[k][i];
    }
    double v = vote(c, grouped, &offsets[votes]);
    if (v > 0) votes++;
    if (v > hit.part_score) hit.part_score = v;
    if (s < 2) continue;
    hit.score = 0;
    hit.ratio = 1;
    for (int k = 0; k < LEVELS; k++) {
      double r[LINES], q[LINES];
      int at;
      if (fewest(candidates[k]) < 3000) continue;
      trimmed_sum(excess[0][k], s + 1, LEVELS * LINES, LINES, (s + 3) / 4, r); // drops 1 of 3 stretches, 3 of 10
      for (int i = 0; i < LINES; i++) r[i] /= candidates[k][i] + 1;
      v = strongest(r, &at);
      if (v <= hit.score) continue;
      for (int i = 0; i < LINES; i++) q[i] = zeros[k][i] / (candidates[k][i] + 1);
      double top = q[at];
      qsort(q, LINES, sizeof *q, compare);
      hit.score = v;
      hit.ratio = top / (q[288] + 1e-9);
      hit.offset = at;
      hit.threshold = 1 << k;
    }
    if (hit.score > 40 && s >= 5) break; // clear already; six stretches give enough votes
  }
  int seen = s < STRETCHES ? s + 1 : STRETCHES;
  for (int k = 0; k < LEVELS; k++) {
    double r[LINES], median, spread;
    if (fewest(candidates[k]) < 3000) continue;
    trimmed_sum(excess[0][k], seen, LEVELS * LINES, LINES, (seen + 2) / 4, r);
    for (int i = 0; i < LINES; i++) r[i] /= candidates[k][i] + 1;
    middle(r, &median, &spread);
    int at = second_best(r, LINES, hit.offset);
    if ((r[at] - median) / spread <= hit.second) continue;
    hit.second = (r[at] - median) / spread;
    hit.second_offset = at;
  }
  hit.parts = votes;
  hit.log10p = votes_log10p(votes_agree(offsets, votes, LINES), votes, LINES, LINES);
  return hit;
}

// ---- What the encoder did (44.1 kHz only: the band tables and rates assume it) ----

static const int BAND[23] = {0,  4,  8,   12,  16,  20,  24,  30,  36,  44,  52, 62,
                             74, 90, 110, 134, 162, 196, 238, 288, 342, 418, 576};
static const int SHORT_BAND[14] = {0, 4, 8, 12, 16, 22, 30, 40, 52, 66, 84, 106, 136, 192};
static const double LONG_STEP = 1.0606601717798212; // 3 / (2 sqrt 2): the decoder's steps are LONG_STEP * 2^(k/4)
static const double SHORT_STEP = 1.0298838;

// The largest quantiser step that explains `width` lines, x[0], x[stride] ..; 0 if none does, -1 if all lines are zero.
// mean: average quantised value.
static double fit_step(const float *x, int stride, int width, double unit, double *mean) {
  float peak = 0;
  for (int i = 0; i < width; i++) peak = fmaxf(peak, fabsf(x[i * stride]));
  *mean = 0;
  if (peak < 1.5) return -1;
  double limit = width * (.16 + 1e-7 * peak * peak);
  for (int k = floor(4 * log2(peak * 1.05 / unit));; k--) {
    double step = unit * exp2(k / 4.), error = 0, sum = 0;
    if (step < 2.5) return 0;
    for (int i = 0; i < width && error <= limit; i++) {
      double a = fabs(x[i * stride]), n = floor(pow(a / step, .75) + .5);
      double d = a - pow(n, 4 / 3.) * step, d2 = a - pow(n + 1, 4 / 3.) * step;
      if (fabs(d2) < fabs(d)) {
        d = d2;
        n++;
      }
      error += d * d;
      sum += n;
    }
    if (error <= limit) {
      *mean = sum / width;
      return step;
    }
  }
}

// Finds the block type that puts this granule on the quantiser's steps, and checks that the order of the types is legal.
typedef struct {
  int count[5], previous;
} Types;

static void block_type(float (*slots[4])[32], int g, Types *y, Mp3Detail *d) {
  static const int NEXT[4][4] = {{1, 1, 0, 0}, {0, 0, 1, 0}, {0, 0, 1, 1}, {1, 1, 0, 0}};
  double best = 0, mean;
  int type = UNKNOWN, any = 0;
  for (int t = 0; t < 4; t++) {
    int fits[2] = {0}, tests[2] = {0}; // left/right, mid/side
    for (int ch = 0; ch < 4; ch++) {
      float o[LINES];
      any_block(slots[ch] + g * 18, t, o);
      int from = t == SHORT ? 8 : 12, to = t == SHORT ? 12 : 20, windows = t == SHORT ? 3 : 1;
      for (int w = 0; w < windows; w++)
        for (int b = from; b < to; b++) {
          double s = t == SHORT
                         ? fit_step(o + SHORT_BAND[b] * 3 + w, 3, SHORT_BAND[b + 1] - SHORT_BAND[b], SHORT_STEP, &mean)
                         : fit_step(o + BAND[b], 1, BAND[b + 1] - BAND[b], LONG_STEP, &mean);
          if (s < 0) continue;
          tests[ch / 2]++;
          fits[ch / 2] += s > 0;
        }
    }
    for (int pair = 0; pair < 2; pair++) {
      if (tests[pair] < 6) continue;
      any = 1;
      double share = fits[pair] / (double)tests[pair];
      if (share > best) {
        best = share;
        if (share >= .6) type = t;
      }
    }
  }
  if (!any) {
    y->previous = -1;
    return;
  }
  y->count[type]++;
  if (type != UNKNOWN && y->previous >= 0 && y->previous != UNKNOWN && (type || y->previous)) {
    if (NEXT[y->previous][type]) d->order_legal++;
    else d->order_illegal++;
  }
  y->previous = type;
}

static void block_shares(const int *count, Mp3Detail *d) {
  double percent = (count[0] + count[1] + count[2] + count[3] + count[4] + 1e-9) / 100;
  d->long_pct = count[LONG] / percent;
  d->start_pct = count[START] / percent;
  d->short_pct = count[SHORT] / percent;
  d->stop_pct = count[STOP] / percent;
  d->unexplained_pct = count[UNKNOWN] / percent;
}

static int highest_line(const float *o) {
  int top = LINES - 1;
  while (top > 0 && fabsf(o[top]) < 1.5) top--;
  return top;
}

static double band_energy(const float *o, int b) {
  double e = 0;
  for (int i = BAND[b]; i < BAND[b + 1]; i++) e += o[i] * o[i];
  return e / (BAND[b + 1] - BAND[b]);
}

// Bits needed for the bands of one channel: entropy of values with the given mean. Counts the bands on the quantiser's
// steps.
static double channel_bits(const float *o, int *fits, int *tests) {
  int top = highest_line(o);
  double bits = 60;
  for (int b = 0; b < 22 && BAND[b] <= top; b++) {
    int width = BAND[b + 1] - BAND[b];
    double mean, step = fit_step(o + BAND[b], 1, width, LONG_STEP, &mean);
    if (step < 0) continue;
    ++*tests;
    if (step > 0) ++*fits;
    else {
      double sum = 0;
      for (int i = BAND[b]; i < BAND[b + 1]; i++) sum += pow(fabs(o[i]) / 1.8, .75);
      mean = sum / width;
    }
    if (mean > 0) bits += width * (log2(1 + mean) + mean * log2(1 + 1 / mean) + mean / (1 + mean));
  }
  return bits;
}

// Spread of the estimated bitrate over windows of 2 s, relative to its mean; -1 if there are too few windows.
static double bitrate_spread(const double *bits, int granules) {
  enum { WINDOW = 152 };
  int windows = 0;
  double sum = 0, squares = 0;
  for (int g = 0; g + WINDOW < granules; g += WINDOW) {
    double a = 0;
    int c = 0;
    for (int j = g; j < g + WINDOW; j++)
      if (bits[j] > 0) {
        a += bits[j];
        c++;
      }
    if (c <= WINDOW / 2) continue;
    a /= c;
    sum += a;
    squares += a * a;
    windows++;
  }
  if (windows < 4) return -1;
  sum /= windows;
  return sqrt(fmax(0, squares / windows - sum * sum)) / sum;
}

static void guess_mode(Mp3Detail *d, double kbps, double spread) {
  static const int RATE[10] = {64, 80, 96, 112, 128, 160, 192, 224, 256, 320};
  double cbr = kbps * 1.07; // the factors were measured on LAME files
  int r = 0;
  for (int i = 0; i < 10; i++)
    if (fabs(log(cbr / RATE[i])) < fabs(log(cbr / RATE[r]))) r = i;
  d->spread_kbps = spread * kbps * 1.09;
  // Below about 215k, CBR drops whole bands when it runs out of bits and LAME VBR does not. Above that only the spread is
  // left, and VBR rarely averages more than 290k.
  if (cbr < 215) d->mode = d->holes_pct >= (cbr < 150 ? .2 : .02) ? MP3_MODE_CBR : MP3_MODE_VBR;
  else if (d->spread_kbps < 4.6 || cbr > 290) d->mode = MP3_MODE_CBR;
  else d->mode = d->spread_kbps > 6.2 ? MP3_MODE_VBR : MP3_MODE_UNKNOWN;
  d->kbps = d->mode == MP3_MODE_CBR ? RATE[r] : lrint(kbps * (d->mode == MP3_MODE_VBR ? 1.115 : 1.09));
  d->bitrate_known = 1;
}

// Works through the track in pieces, because the values of all granules need five times more memory than the audio.
void mp3_detail(const Source *src, int offset, Mp3Detail *d) {
  enum { PIECE = 64, PIECE_SAMPLES = (PIECE + 2) * LINES + 512, TYPE_GRANULES = 3441 }; // block types: 45 s are enough
  long n = src->frames - offset, tops[LINES + 1] = {0}, top_count = 0, active = 0, good = 0, mid_side = 0, bands = 0,
       holes = 0;
  int granules = (n - 512) / LINES - 3;
  double total = 0;
  memset(d, 0, sizeof *d);
  if (granules < 1) return;
  pthread_once(&once, setup);
  float *pcm = malloc(PIECE_SAMPLES * 2 * sizeof *pcm), *x = malloc(PIECE_SAMPLES * sizeof *x), (*slots[4])[32];
  double *bits = calloc(granules, sizeof *bits);
  Types types = {.previous = -1};
  for (int ch = 0; ch < 4; ch++) slots[ch] = malloc((PIECE + 2) * 18 * sizeof **slots);
  for (int g = 0; g < granules; g++) {
    int at = g % PIECE; // in this piece
    if (at == 0) {
      source_read(src, offset + (long)g * LINES, PIECE_SAMPLES, pcm); // silence after the end
      for (int ch = 0; ch < 4; ch++) {
        pick_channel(pcm, PIECE_SAMPLES, ch, x);
        for (int s = 0; s < (PIECE + 2) * 18; s++) filterbank(x + s * 32, slots[ch][s]);
      }
    }
    if (g < TYPE_GRANULES) block_type(slots, at, &types, d);
    float lines[4][LINES];
    for (int ch = 0; ch < 4; ch++) long_block(slots[ch] + at * 18, lines[ch]);
    double need[2] = {0};
    int fits[2] = {0}, tests[2] = {0};
    for (int ch = 0; ch < 4; ch++) need[ch / 2] += channel_bits(lines[ch], &fits[ch / 2], &tests[ch / 2]);
    if (tests[0] + tests[1] == 0) continue;
    double share[2] = {tests[0] ? fits[0] / (double)tests[0] : 0, tests[1] ? fits[1] / (double)tests[1] : 0};
    int pair = share[1] > share[0]; // was the granule stored as left/right or as mid/side?
    active++;
    if (share[pair] > .7 && tests[pair] >= 16) {
      good++;
      mid_side += pair;
      bits[g] = need[pair];
      total += need[pair];
    }
    for (int ch = pair * 2; ch < pair * 2 + 2; ch++) {
      const float *o = lines[ch];
      int top = highest_line(o);
      double energy = 0;
      for (int i = 0; i < LINES; i++) energy += o[i] * o[i];
      if (energy / LINES < 100) continue;
      tops[top + 1]++;
      top_count++;
      for (int b = 6; b < 21 && BAND[b + 1] <= top; b++) { // holes: silent bands beside active ones
        float peak = 0;
        for (int i = BAND[b]; i < BAND[b + 1]; i++) peak = fmaxf(peak, fabsf(o[i]));
        bands++;
        holes += peak < 1.5 && (band_energy(o, b - 1) > 16 || band_energy(o, b + 1) > 16);
      }
    }
  }
  block_shares(types.count, d);
  double on_grid = good / (double)(active ? active : 1), seen = 0;
  d->on_grid_pct = 100 * on_grid;
  d->mid_side_pct = good ? 100. * mid_side / good : 0;
  d->holes_pct = bands ? 100. * holes / bands : 0;
  for (int i = 0; i <= LINES; i++) { // 95% of the granules end below this
    seen += tops[i];
    if (seen >= .95 * top_count) {
      d->cutoff_khz = i * .03828;
      break;
    }
  }
  double spread = bitrate_spread(bits, granules);
  // If the level was changed after decoding, the grid is still there but the quantiser's steps are not.
  if (on_grid >= .4 && spread >= 0) guess_mode(d, total / good * 2 * 44.1 / 1152 + 36 * 8 * 44.1 / 1152, spread);
  free(pcm);
  free(x);
  free(bits);
  for (int ch = 0; ch < 4; ch++) free(slots[ch]);
}
