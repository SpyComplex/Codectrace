// SPDX-License-Identifier: GPL-3.0-or-later
// Command line for the library: reads audio files with FFmpeg, or a WAV stream, and prints text or JSON.
#define _GNU_SOURCE // nftw
#include <fcntl.h>
#include <ftw.h>
#include <pthread.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <strings.h>
#include <sys/stat.h>
#include <sys/wait.h>
#include <unistd.h>
#include "codectrace.h"

static const char USAGE[] =
    "usage: codectrace [--scan | --vinyl] [--json | --verbose] [-t THREADS] FILE|FOLDER ...\n"
    "       FILE can be any audio file that FFmpeg reads, or - for a WAV stream on standard input\n";

typedef struct {
  float *pcm; // stereo, full scale +-1.0
  long frames;
  int rate;
} Audio;

static uint32_t le(const unsigned char *p, int bytes) {
  uint32_t v = 0;
  for (int i = bytes - 1; i >= 0; i--) v = v << 8 | p[i];
  return v;
}

static int skip(FILE *f, uint32_t bytes) {
  while (bytes > 0 && fgetc(f) != EOF) bytes--;
  return bytes == 0;
}

// Reads the header up to the samples. A stream does not know its length, so the length in the header is not used.
static int wav_header(FILE *f, int *format, int *channels, int *rate, int *bits) {
  unsigned char h[40];
  *format = 0;
  if (fread(h, 1, 12, f) != 12 || memcmp(h, "RIFF", 4) || memcmp(h + 8, "WAVE", 4)) return 0;
  while (fread(h, 1, 8, f) == 8) {
    uint32_t size = le(h + 4, 4);
    if (!memcmp(h, "data", 4)) return *format != 0;
    if (memcmp(h, "fmt ", 4)) {
      if (!skip(f, size + (size & 1))) return 0;
      continue;
    }
    if (size < 16 || size > sizeof h || fread(h, 1, size, f) != size) return 0;
    *format = le(h, 2);
    *channels = le(h + 2, 2);
    *rate = le(h + 4, 4);
    *bits = le(h + 14, 2);
    if (*format == 0xFFFE && size >= 26) *format = le(h + 24, 2); // extensible: the real format follows
  }
  return 0;
}

static float sample(const unsigned char *p, int format, int bits) {
  uint32_t v = le(p, bits / 8) << (32 - bits);
  float x;
  if (format != 3) return (int32_t)v / 2147483648.f;
  memcpy(&x, &v, 4);
  return x;
}

static const char *read_wav(FILE *f, Audio *a) { // returns an error message, or 0
  int format, channels = 0, bits = 0;
  if (!wav_header(f, &format, &channels, &a->rate, &bits)) return "cannot read the audio";
  if (!((format == 1 && (bits == 16 || bits == 24 || bits == 32)) || (format == 3 && bits == 32)) || channels < 1)
    return "unsupported WAV format";
  int width = bits / 8, frame = width * channels, right = channels > 1 ? width : 0; // mono: twice the same channel
  long capacity = 1 << 20;
  unsigned char *block = malloc(4096L * frame);
  a->pcm = malloc(capacity * 2 * sizeof *a->pcm);
  for (size_t got; block && a->pcm && (got = fread(block, frame, 4096, f)) > 0;) {
    if (a->frames + (long)got > capacity) {
      float *more = realloc(a->pcm, (capacity *= 2) * 2 * sizeof *a->pcm);
      if (!more) free(a->pcm);
      a->pcm = more;
      if (!more) break;
    }
    for (size_t i = 0; i < got; i++) {
      a->pcm[2 * a->frames] = sample(block + i * frame, format, bits);
      a->pcm[2 * a->frames++ + 1] = sample(block + i * frame + right, format, bits);
    }
  }
  int ok = block && a->pcm;
  free(block);
  return ok ? 0 : "out of memory";
}

static const char *read_file(const char *name, int quiet, Audio *a) {
  static pthread_mutex_t lock = PTHREAD_MUTEX_INITIALIZER;
  int fd[2], status = 0;
  pid_t child = -1;
  char *url = malloc(strlen(name) + 6);
  if (!url) return "out of memory";
  sprintf(url, "file:%s", name); // so that no name is taken for an option or a protocol
  // One at a time, so that no other FFmpeg inherits this pipe and keeps it open.
  pthread_mutex_lock(&lock);
  int piped = !pipe(fd);
  if (piped) {
    fcntl(fd[0], F_SETFD, FD_CLOEXEC);
    fcntl(fd[1], F_SETFD, FD_CLOEXEC);
    child = fork();
  }
  if (child == 0) {
    dup2(fd[1], 1);
    execlp("ffmpeg", "ffmpeg", "-v", quiet ? "quiet" : "error", "-nostdin", "-i", url, "-map", "0:a:0", "-c:a", "pcm_f32le",
           "-f", "wav", "-", (char *)0);
    perror("ffmpeg");
    _exit(127);
  }
  pthread_mutex_unlock(&lock);
  free(url);
  if (piped) close(fd[1]);
  if (piped && child < 0) close(fd[0]);
  if (child < 0) return "cannot start FFmpeg";
  FILE *f = fdopen(fd[0], "rb");
  const char *error = read_wav(f, a);
  fclose(f);
  waitpid(child, &status, 0);
  if (WIFEXITED(status) && WEXITSTATUS(status) == 127) return "cannot start FFmpeg";
  return error ? error : status ? "FFmpeg could not decode the file" : 0;
}

static const char *run_vinyl(FILE *out, const Audio *a, int json, int verbose) {
  static const char *TEXT[] = {"no turntable found", "VINYL", "UNCLEAR: the music repeats at the speed of a record"};
  VinylReport r;
  if (vinyl_analyze(a->pcm, a->frames, a->rate, &r)) return "--vinyl needs at least 20 s of audio";
  if (json)
    fprintf(out, "{\"vinyl\":%d,\"score\":%.1f,\"music\":%.1f,\"rpm\":%.2f,\"rumble_db\":%.0f}\n", r.vinyl, r.score, r.music,
            r.rpm, r.rumble_db);
  else if (r.vinyl == 1) fprintf(out, "%s, %.2f rpm\n", TEXT[1], r.rpm);
  else fprintf(out, "%s\n", TEXT[r.vinyl]);
  if (verbose)
    fprintf(out, "  score %.1f at %.2f rpm, score of the music at this speed %.1f, rumble %.0f dB\n", r.score, r.rpm,
            r.music, r.rumble_db);
  return 0;
}

static const char *run_scan(FILE *out, const Audio *a, int threads, int json) {
  Section s[16];
  int count = lossy_scan(a->pcm, a->frames, a->rate, threads, s, 16);
  if (count < 0) return "--scan needs at least 10 s of audio at 44.1 kHz or more";
  if (json) fprintf(out, "{\"sections\":[");
  else if (!count) fprintf(out, "%s\n", "no lossy section found");
  for (int i = 0; i < count; i++) {
    double sigma = votes_sigma(s[i].log10p);
    if (json)
      fprintf(
          out,
          "%s{\"codec\":\"%s\",\"from\":%.1f,\"to\":%.1f,\"agree\":%d,\"votes\":%d,\"drift\":%.3f,\"chance_sigma\":%.1f}",
          i ? "," : "", s[i].codec, s[i].from, s[i].to, s[i].agree, s[i].votes, s[i].drift, sigma);
    else {
      fprintf(out, "%s from %.0f s to %.0f s: %d of %d parts agree, %s%.1f sigma against chance", s[i].codec, s[i].from,
              s[i].to, s[i].agree, s[i].votes, sigma > 6 ? "> " : "", sigma > 6 ? 6 : sigma);
      if (s[i].drift) fprintf(out, ", drift %.2f samples/s", s[i].drift);
      fprintf(out, "\n");
    }
  }
  if (json) fprintf(out, "%s\n", "]}");
  return 0;
}

static void print_json(FILE *out, const LossyReport *r) {
  static const char *MODE[] = {"unknown", "CBR", "VBR"};
  fprintf(out, "{\"lossy\":%s,\"partial\":%s,\"unclear\":%s,\"codec\":", r->lossy ? "true" : "false",
          r->partial ? "true" : "false", r->unclear ? "true" : "false");
  if (r->lossy) fprintf(out, "\"%s\",\"strength\":\"%s\"", r->hits[0].codec, lossy_strength(r->hits[0].score));
  else fprintf(out, "null,\"strength\":null");
  fprintf(out, ",\"score\":%.1f,\"hits\":[", r->hits[0].score);
  for (int i = 0; i < r->nhits; i++) {
    const LossyHit *h = &r->hits[i];
    fprintf(out,
            "%s{\"codec\":\"%s\",\"rate\":%d,\"score\":%.1f,\"ratio\":%.2f,\"offset\":%d,\"threshold\":%d,"
            "\"parts\":%d,\"part_score\":%.1f,\"chance_sigma\":%.1f,\"second_score\":%.1f,\"second_offset\":%d}",
            i ? "," : "", h->codec, h->rate, h->score, h->ratio, h->offset, h->threshold, h->parts, h->part_score,
            votes_sigma(h->log10p), h->second, h->second_offset);
  }
  fprintf(out, "]");
  if (r->has_mp3) {
    const Mp3Detail *m = &r->mp3;
    fprintf(out, ",\"mp3\":{\"mode\":\"%s\",\"kbps\":", MODE[m->mode]);
    if (m->bitrate_known) fprintf(out, "%d", m->kbps);
    else fprintf(out, "null");
    fprintf(out,
            ",\"holes_pct\":%.3f,\"cutoff_khz\":%.1f,\"mid_side_pct\":%.0f,\"unexplained_pct\":%.1f,\"order_illegal\":%d}",
            m->holes_pct, m->cutoff_khz, m->mid_side_pct, m->unexplained_pct, m->order_illegal);
  }
  fprintf(out, "%s\n", "}");
}

// The lines start with spaces, so that the list of many files stays readable.
static void print_details(FILE *out, const LossyReport *r) {
  const LossyHit *b = &r->hits[0];
  if (r->lossy && b->second >= LOSSY_THRESHOLD)
    fprintf(out, "  second %s grid at position %d (score %.0f): the audio was in this format at least two times\n", b->codec,
            b->second_offset, b->second);
  if (r->has_mp3) {
    const Mp3Detail *m = &r->mp3;
    fprintf(out, "  frequencies up to %.1f kHz, %.0f%% mid/side, %.2f%% holes, %.0f%% of the blocks on quantiser steps\n",
            m->cutoff_khz, m->mid_side_pct, m->holes_pct, m->on_grid_pct);
    fprintf(out, "  blocks: %.1f%% long, %.1f%% start, %.1f%% short, %.1f%% stop, %.1f%% unknown\n", m->long_pct,
            m->start_pct, m->short_pct, m->stop_pct, m->unexplained_pct);
  }
  fprintf(out, "  %-7s %6s %6s %6s %6s %9s %7s %9s\n", "codec", "rate", "score", "sigma", "ratio", "position", "second",
          "position");
  for (int i = 0; i < r->nhits; i++) {
    const LossyHit *h = &r->hits[i];
    fprintf(out, "  %-7s %6d %6.1f %6.1f %6.2f %9d %7.1f %9d\n", h->codec, h->rate, h->score, votes_sigma(h->log10p),
            h->ratio, h->offset, h->second, h->second_offset);
  }
}

static void print_text(FILE *out, const LossyReport *r) {
  if (r->partial) fprintf(out, "%s\n", "PARTIAL: a part of the track contains MP3 audio");
  if (r->partial) return;
  if (!r->lossy) fprintf(out, "%s\n", r->unclear ? "UNCLEAR: too little sound to judge" : "no lossy trace found");
  if (!r->lossy) return;
  fprintf(out, "LOSSY: %s, %s evidence (score %.0f)", r->hits[0].codec, lossy_strength(r->hits[0].score), r->hits[0].score);
  if (r->has_mp3 && r->mp3.bitrate_known) {
    fprintf(out, ", about %d kbit/s", r->mp3.kbps);
    if (r->mp3.mode != MP3_MODE_UNKNOWN) fprintf(out, " %s", r->mp3.mode == MP3_MODE_CBR ? "CBR" : "VBR");
  }
  fprintf(out, "\n");
}

static const char *run_check(FILE *out, const Audio *a, int threads, int json, int verbose) {
  LossyReport r;
  if (lossy_analyze(a->pcm, a->frames, a->rate, threads, &r))
    return "the check needs at least 10 s of audio at 44.1 kHz or more";
  if (json) print_json(out, &r);
  else print_text(out, &r);
  if (verbose) print_details(out, &r);
  return 0;
}

// ---- Files and folders ----

typedef struct {
  char *path, *text; // text: the result, 0 until it is there
  int failed;
} Item;

static struct {
  Item *items;
  int count, capacity, next, printed, failed;
  int threads, json, verbose, scan, vinyl, many; // many: more than one file, so show the names
  pthread_mutex_t lock;
} job = {.lock = PTHREAD_MUTEX_INITIALIZER};

static int add_file(const char *path) {
  if (job.count == job.capacity) {
    Item *more = realloc(job.items, (job.capacity = job.capacity * 2 + 64) * sizeof *more);
    if (!more) return -1;
    job.items = more;
  }
  job.items[job.count] = (Item){strdup(path)};
  return job.items[job.count++].path ? 0 : -1;
}

// Folders: only formats that can be lossless. m4a can be ALAC or AAC.
static int visit(const char *path, const struct stat *st, int type, struct FTW *at) {
  static const char *TYPES[] = {".flac", ".wav", ".aif", ".aiff", ".m4a", ".ape", ".wv", ".tta"};
  const char *name = path + at->base, *dot = strrchr(name, '.');
  if (type == FTW_DNR) fprintf(stderr, "error: cannot read the folder %s\n", path);
  if (type == FTW_DNR) job.failed = 1;
  if (type != FTW_F || !S_ISREG(st->st_mode) || !dot || name[0] == '.') return 0;
  for (size_t i = 0; i < sizeof TYPES / sizeof *TYPES; i++)
    if (!strcasecmp(dot, TYPES[i])) return add_file(path);
  return 0;
}

static int by_path(const void *a, const void *b) { return strcmp(((const Item *)a)->path, ((const Item *)b)->path); }

static void json_string(FILE *out, const char *s) {
  fputc('"', out);
  for (; *s; s++) {
    unsigned char c = *s;
    if (c < 32) fprintf(out, "\\u%04x", c);
    else fprintf(out, c == '"' || c == '\\' ? "\\%c" : "%c", c);
  }
  fputc('"', out);
}

static void check_file(Item *item, int threads) {
  Audio a = {0};
  size_t size;
  FILE *out = open_memstream(&item->text, &size);
  if (!out) {
    perror("codectrace");
    exit(1);
  }
  const char *error = strcmp(item->path, "-") ? read_file(item->path, job.many, &a) : read_wav(stdin, &a);
  if (!error)
    error = job.vinyl  ? run_vinyl(out, &a, job.json, job.verbose)
            : job.scan ? run_scan(out, &a, threads, job.json)
                       : run_check(out, &a, threads, job.json, job.verbose);
  if (!error && job.verbose)
    fprintf(out, "  input: %d Hz, %ld:%02ld\n", a.rate, a.frames / a.rate / 60, a.frames / a.rate % 60);
  free(a.pcm);
  if (error && job.json) fprintf(out, "{\"error\":\"%s\"}\n", error);
  else if (error) fprintf(out, "error: %s\n", error);
  item->failed = error != 0;
  fclose(out);
}

static void print_item(const Item *item) {
  if (!job.many) fputs(item->text, item->failed && !job.json ? stderr : stdout);
  else if (job.json) { // the name becomes the first member of the object
    printf("{\"file\":");
    json_string(stdout, item->path);
    printf(",%s", item->text + 1);
  } else
    for (char *line = item->text, *end; (end = strchr(line, '\n')); line = end + 1)
      printf(*line == ' ' ? "%s%.*s\n" : "%s: %.*s\n", *line == ' ' ? "" : item->path, (int)(end - line), line);
  fflush(stdout);
}

static void *work(void *arg) {
  int threads = *(int *)arg;
  pthread_mutex_lock(&job.lock);
  while (job.next < job.count) {
    Item *item = &job.items[job.next++], result = *item;
    pthread_mutex_unlock(&job.lock);
    check_file(&result, threads);
    pthread_mutex_lock(&job.lock);
    *item = result;
    for (; job.printed < job.count && job.items[job.printed].text; job.printed++) { // in the order of the names
      Item *ready = &job.items[job.printed];
      print_item(ready);
      job.failed |= ready->failed;
      free(ready->text);
      free(ready->path);
    }
  }
  pthread_mutex_unlock(&job.lock);
  return 0;
}

int main(int argc, char **argv) {
  int from_stdin = 0, bad = 0, options = 1;
  job.threads = sysconf(_SC_NPROCESSORS_ONLN);
  for (int i = 1; i < argc; i++) {
    struct stat st;
    if (options && !strcmp(argv[i], "--")) options = 0;
    else if (options && !strcmp(argv[i], "-t") && i + 1 < argc) job.threads = atoi(argv[++i]);
    else if (options && !strcmp(argv[i], "--json")) job.json = 1;
    else if (options && !strcmp(argv[i], "--verbose")) job.verbose = 1;
    else if (options && !strcmp(argv[i], "--scan")) job.scan = 1;
    else if (options && !strcmp(argv[i], "--vinyl")) job.vinyl = 1;
    else if (options && argv[i][0] == '-' && argv[i][1]) bad = 1;
    else if (strcmp(argv[i], "-") && !stat(argv[i], &st) && S_ISDIR(st.st_mode)) {
      int first = job.count;
      job.many = 1;
      if (nftw(argv[i], visit, 32, 0)) {
        fprintf(stderr, "error: cannot read the folder %s\n", argv[i]);
        return 1;
      }
      if (job.count > first) qsort(job.items + first, job.count - first, sizeof *job.items, by_path);
    } else {
      from_stdin |= !strcmp(argv[i], "-");
      if (add_file(argv[i])) return 1;
    }
  }
  if (bad || (!job.count && !job.many) || (from_stdin && (job.many || job.count > 1)) || (job.scan && job.vinyl) ||
      (job.json && job.verbose)) {
    fputs(USAGE, stderr);
    return 2;
  }
  if (!job.count) {
    fputs("error: no audio files found\n", stderr);
    return 1;
  }
  job.many |= job.count > 1;
  // Many files at once with one thread each is faster than one file at a time with many threads.
  if (job.threads < 1) job.threads = 1;
  int workers = job.count < job.threads ? job.count : job.threads, each = job.threads / workers, started = 0;
  pthread_t *th = malloc(workers * sizeof *th);
  while (th && started < workers - 1 && !pthread_create(&th[started], 0, work, &each)) started++;
  work(&each);
  for (int i = 0; i < started; i++) pthread_join(th[i], 0);
  free(th);
  free(job.items);
  return job.failed;
}
