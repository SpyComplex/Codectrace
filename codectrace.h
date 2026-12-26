// SPDX-License-Identifier: GPL-3.0-or-later
// codectrace: finds out whether audio was in a lossy format before. The functions do no input or output.
// All input is interleaved stereo, full scale is +-1.0; `frames` counts sample pairs. Any bit depth will do: 16-bit input
// loses nothing, and more bits are used if they are there.
#ifndef CODECTRACE_H
#define CODECTRACE_H

// ---- Normal check ----

#define LOSSY_THRESHOLD 8.0       // from this score on, the track is lossy; clean music stays below 6
#define LOSSY_MIN_SIGMA 3.0       // and the parts must agree this well; a few pure tones reach the score, but do not agree
#define LOSSY_PART_THRESHOLD 12.0 // the same for one 0.4 s stretch on its own
#define LOSSY_MAX_HITS 24

typedef struct {
  const char *codec;
  int rate;          // sample rate at which the codec ran
  double score;      // evidence for one grid throughout the track
  double ratio;      // near-zeros at the grid compared with other alignments; the highest one names the codec
  int offset;        // alignment of the grid in samples
  int threshold;     // largest value that counted as near-zero
  int parts;         // stretches (MP3) or blocks (others) with enough sound to judge
  double part_score; // MP3 only: the strongest stretch on its own
  double log10p;     // log10 of the chance that clean audio agrees on one alignment this well; 0 = no evidence
  double second;     // score of the best other alignment, more than 16 samples away: an earlier encode with the same codec
  int second_offset;
} LossyHit;

enum { MP3_MODE_UNKNOWN, MP3_MODE_CBR, MP3_MODE_VBR };

typedef struct {
  double long_pct, start_pct, short_pct, stop_pct, unexplained_pct; // block types
  int order_legal, order_illegal;                                   // changes between block types
  double on_grid_pct;                                               // granules on the quantiser's steps
  double mid_side_pct, cutoff_khz, holes_pct, spread_kbps;
  int bitrate_known, mode, kbps; // CBR: rounded to a standard bitrate, otherwise the average
} Mp3Detail;

typedef struct {
  int lossy;   // one grid throughout the track
  int partial; // not lossy, but at least one stretch contains a clear MP3 grid
  int unclear; // too little to judge: near silence, or a signal with very few frequencies
  int nhits;
  LossyHit hits[LOSSY_MAX_HITS]; // best first
  int has_mp3;                   // the best hit is an MP3 at 44.1 kHz, `mp3` is filled
  Mp3Detail mp3;
} LossyReport;

// At least 10 s, any sample rate from 44100 Hz. Returns 0, or -1 for unusable input.
int lossy_analyze(const float *pcm, long frames, int rate, int threads, LossyReport *out);
// The same, but it does all searches, also after a clear hit, and does not fill `mp3`. For audio that is known to be lossy:
// the other hits then show an earlier codec.
int lossy_analyze_all(const float *pcm, long frames, int rate, int threads, LossyReport *out);
int lossy_hit(const LossyHit *h);         // is this evidence enough on its own?
const char *lossy_strength(double score); // "weak", "clear" or "very clear"

// ---- Full scan ----

typedef struct {
  const char *codec;
  int rate, offset;
  int votes, agree; // stretches in the section, and how many of them agree
  double from, to;  // seconds
  double drift;     // samples per second
  double log10p;    // as above
} Section;

// Finds the sections of the track that share one grid, which may drift slowly. Input as for lossy_analyze.
// Returns the number of sections, best evidence first, or -1.
int lossy_scan(const float *pcm, long frames, int rate, int threads, Section *out, int max);

// ---- Vinyl ----

#define VINYL_THRESHOLD 8.0

typedef struct {
  int vinyl;      // 0 no turntable found, 1 vinyl, 2 unclear: the music itself repeats at that speed
  double score;   // evidence for a pattern that repeats once per turn
  double music;   // the same for the loudness of the music
  double rpm;     // measured speed
  double nominal; // 33.3, 45 or 78.26
  double rumble_db;
} VinylReport;

// At least 20 s, any sample rate. Returns 0 or -1.
int vinyl_analyze(const float *pcm, long frames, int rate, VinylReport *out);

// ---- Internal ----

typedef struct { // the track at some sample rate, converted when it is read
  const float *pcm;
  float *filter;
  long in, frames;
  int rate, up, down, reach;
  const int *loud; // half seconds of the track that contain sound, or 0 for all
  int nloud;
} Source;
void source_open(Source *s, const float *pcm, long frames, int from, int to, double shift); // shift in output samples
void source_read(const Source *s, long at, long count, float *stereo);
long source_place(const Source *s, double share, long length); // position for a stretch: 0 = start, 1 = end of the sound
void source_close(Source *s);
double bessel(double x); // I0, for Kaiser windows

enum { MP3 = -1, AAC_SINE, AAC_KBD, VORBIS_LONG, OPUS_CELT, HE_AAC_SINE, HE_AAC_KBD };
LossyHit mdct_search(const Source *s, int shape);
LossyHit mp3_search(const Source *s);
void mp3_detail(const Source *s, int offset, Mp3Detail *out);

typedef struct { // the alignment that one stretch of the track likes best
  double at;     // seconds
  int offset;    // -1: too quiet to tell
  float strength;
} Vote;
int mdct_votes(const Source *s, int shape, const long *starts, int n, Vote *out); // return the number of alignments
int mp3_votes(const Source *s, const long *starts, int n, Vote *out);
long mdct_part_length(int shape);
long mp3_part_length(void);
const char *mdct_codec(int shape);

long spread_start(long i); // 0..1023, evenly spread
int votes_agree(const int *offsets, int n, int alignments);
double votes_log10p(int agree, int n, int alignments, double tries);
double votes_sigma(double log10p); // the same chance in standard deviations, one-sided

// The highest of n scores that is more than 16 places from `at`, in a circle: a grid leaks up to 12
// samples to both sides. Returns its position.
int second_best(const double *r, int n, int at);
// Adds up parts for each alignment c: e[part * stride + c]. Each alignment loses its `drop` best parts, so that one odd
// moment (a click, for example) cannot decide the result.
void trimmed_sum(const double *e, int parts, int stride, int count, int drop, double *out);
// Counts lines from..to-1 with an energy of at least 512 * T * T beside them, and those among them with a value below T, for
// T = 1, 2 .. 64. At most 1024 lines. Entries after the first empty one are not written.
void count_near_zeros(const float *o, const float *beside, int from, int to, int *candidates, int *near_zeros);

#endif
