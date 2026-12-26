// SPDX-License-Identifier: GPL-3.0-or-later
// Runs every search that applies, at 44.1 and 48 kHz, and ranks the hits.
#include <math.h>
#include <pthread.h>
#include <stdlib.h>
#include <string.h>
#include "codectrace.h"

typedef struct {
  int shape, rate;
  double shift;
} Job;

// Pass 1: the usual codecs of a 44.1 kHz file. Pass 2: audio with a changed sample rate, and Opus files that were cut at
// 44.1 kHz. Then the first sample is between two samples of the 48 kHz that Opus uses. The core of HE-AAC uses half the
// sample rate, thus a cut can also be between two of its samples.
static const Job PASS1[] = {{MP3, 44100},       {AAC_SINE, 44100},    {AAC_KBD, 44100},   {VORBIS_LONG, 44100},
                            {OPUS_CELT, 48000}, {HE_AAC_SINE, 22050}, {HE_AAC_KBD, 22050}};
static const Job PASS2[] = {{MP3, 48000},
                            {AAC_SINE, 48000},
                            {AAC_KBD, 48000},
                            {VORBIS_LONG, 48000},
                            {OPUS_CELT, 48000, .25},
                            {OPUS_CELT, 48000, .5},
                            {OPUS_CELT, 48000, .75},
                            {HE_AAC_SINE, 22050, .5},
                            {HE_AAC_KBD, 22050, .5},
                            {HE_AAC_SINE, 24000},
                            {HE_AAC_KBD, 24000}};
typedef struct {
  const float *pcm;
  long n;
  int rate, next, njobs, *loud, nloud;
  Job jobs[LOSSY_MAX_HITS];
  LossyReport *out;
  pthread_mutex_t mu;
} Work;

enum { SEARCHES = sizeof PASS1 / sizeof *PASS1 + sizeof PASS2 / sizeof *PASS2 };
static void *run(void *a) {
  Work *w = a;
  for (;;) {
    pthread_mutex_lock(&w->mu);
    int i = w->next++;
    pthread_mutex_unlock(&w->mu);
    if (i >= w->njobs) return 0;
    Job j = w->jobs[i];
    Source s;
    source_open(&s, w->pcm, w->n, w->rate, j.rate, j.shift);
    s.loud = w->loud;
    s.nloud = w->nloud;
    LossyHit h = j.shape == MP3 ? mp3_search(&s) : mdct_search(&s, j.shape);
    h.rate = j.rate;
    source_close(&s);
    h.log10p += log10(SEARCHES); // each search is one more chance for an accidental result
    if (h.log10p > 0) h.log10p = 0;
    pthread_mutex_lock(&w->mu);
    w->out->hits[w->out->nhits++] = h;
    pthread_mutex_unlock(&w->mu);
  }
}

int lossy_hit(const LossyHit *h) { return h->score >= LOSSY_THRESHOLD && votes_sigma(h->log10p) >= LOSSY_MIN_SIGMA; }
// Lossy hits come first, the highest ratio at the top. A file also gives hits for related codecs, but the correct window has
// the highest ratio. Scores of different searches do not have the same scale. The other hits are in the order of the score.
static int rank(const void *a, const void *b) {
  const LossyHit *x = a, *y = b;
  int p = lossy_hit(x), q = lossy_hit(y);
  double d = p != q ? q - p : p ? y->ratio - x->ratio : y->score - x->score;
  return d < 0 ? -1 : d > 0;
}

const char *lossy_strength(double score) { return score < 16 ? "weak" : score < 40 ? "clear" : "very clear"; }
// The half seconds that contain sound (more than -78 dB). Returns 0 if that is all of them, or none.
static int *find_loud(const float *pcm, long n, int rate, int *count) {
  int size = rate / 2, total = n / size, *loud = malloc((total + 1) * sizeof *loud);
  *count = 0;
  for (int i = 0; i < total; i++) {
    double e = 0;
    for (long j = 2L * i * size; j < 2L * (i + 1) * size; j++) e += pcm[j] * pcm[j];
    if (e / (2. * size) > 1.5e-8) loud[(*count)++] = i;
  }
  if (*count > 0 && *count < total) return loud;
  free(loud);
  return 0;
}

static int analyze(const float *pcm, long n, int rate, int threads, int all, LossyReport *out) {
  memset(out, 0, sizeof *out);
  if (rate < 44100 || n < rate * 10L) return -1;
  Work w = {pcm, n, rate, .out = out};
  pthread_mutex_init(&w.mu, 0);
  w.loud = find_loud(pcm, n, rate, &w.nloud);
  for (int pass = 0; pass < 2; pass++) {
    w.next = 0;
    w.njobs = pass ? sizeof PASS2 / sizeof *PASS2 : sizeof PASS1 / sizeof *PASS1;
    memcpy(w.jobs, pass ? PASS2 : PASS1, w.njobs * sizeof(Job));
    int m = threads > w.njobs ? w.njobs : threads < 1 ? 1 : threads;
    pthread_t th[LOSSY_MAX_HITS];
    for (int i = 1; i < m; i++) pthread_create(&th[i], 0, run, &w);
    run(&w);
    for (int i = 1; i < m; i++) pthread_join(th[i], 0);
    double top = 0;
    for (int i = 0; i < out->nhits; i++)
      if (lossy_hit(&out->hits[i]) && out->hits[i].score > top) top = out->hits[i].score;
    if (top >= 2 * LOSSY_THRESHOLD && !all) break; // clear already
  }
  qsort(out->hits, out->nhits, sizeof *out->hits, rank);
  LossyHit *b = out->hits;
  out->lossy = lossy_hit(b);
  for (int i = 0; i < out->nhits; i++)
    if (!out->lossy && out->hits[i].part_score >= LOSSY_PART_THRESHOLD) out->partial = 1;
  for (int i = 0; i < out->nhits; i++) // MP3 judges stretches, the others judge single blocks
    if (!out->lossy && !out->partial && out->hits[i].parts < (strcmp(out->hits[i].codec, "MP3") ? 5 : 3)) out->unclear = 1;
  // A high score without agreement: a few accidental zeros in an almost empty spectrum.
  if (!out->lossy && !out->partial && b->score >= LOSSY_THRESHOLD) out->unclear = 1;
  free(w.loud);
  if (!all && out->lossy && !strcmp(b->codec, "MP3") && b->rate == 44100) {
    Source s;
    source_open(&s, pcm, n, rate, 44100, 0);
    out->has_mp3 = 1;
    mp3_detail(&s, b->offset, &out->mp3);
    source_close(&s);
  }
  return 0;
}

int lossy_analyze(const float *pcm, long n, int rate, int threads, LossyReport *out) {
  return analyze(pcm, n, rate, threads, 0, out);
}

int lossy_analyze_all(const float *pcm, long n, int rate, int threads, LossyReport *out) {
  return analyze(pcm, n, rate, threads, 1, out);
}
