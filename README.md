# codectrace

This tool examines an audio track and answers two questions:

- Was the audio in a lossy format before? The tool finds MP3, AAC, HE-AAC, Vorbis and Opus.
- Is the audio a recording of a vinyl record?

It is a C library with a small command-line tool.

## Build

You must have a Unix system, a C compiler, FFmpeg and the FFTW library (single precision). We did tests on Linux only.

    make

The compiler makes the program for your processor. To make a program for other computers, use `make CFLAGS=-O3`.

To do a test, use a lossless track:

    make test FILE=track.flac

## Use

    ./codectrace track.flac
    ./codectrace Music

The tool reads all audio files that FFmpeg can read. It gets the sample rate and the bit depth from the file. To send audio
from a different program, use the file name `-` and send a WAV stream to the standard input.

| Option | Function |
|---|---|
| (none) | Does the normal check. |
| `--scan` | Examines the full track and shows the sections that contain lossy audio. |
| `--vinyl` | Looks for a turntable. |
| `--verbose` | Also shows the data behind the result. |
| `--json` | Writes the result as JSON, with all data. |
| `-t THREADS` | Sets the number of threads. The default is the number of processor threads. |

For the normal check and `--scan`, the sample rate must be 44.1 kHz or more. The normal check also finds lossy audio that was
converted to a higher sample rate or bit depth. If the file has more than two channels, the tool uses the first two.

### Many files

Give the tool a folder, or more than one file or folder:

    ./codectrace Music

The tool examines the folder and all folders in it. It finds files with these extensions: flac, wav, aif, aiff, m4a, ape, wv
and tta. It does a check of many files at the same time, and shows the results in the order of the file names:

    Music/Album/01 First.flac: no lossy trace found
    Music/Album/02 Second.flac: LOSSY: MP3, very clear evidence (score 101), about 263 kbit/s VBR

To see only the lossy files, use `./codectrace Music | grep LOSSY`. With `--json`, each file gives one line with its name in
`file`. If the tool cannot examine a file, it shows an error for that file and continues. Then the exit status is 1.

The normal check examines a fixed number of positions. Thus its time does not change with the length of the track. On a
processor with 6 cores and 12 threads (Ryzen 5 5600X), it takes approximately 0.7 seconds for each clean track in a folder,
thus 12 minutes for 1000 tracks. Lossy tracks are faster. `--scan` examines the full track. It takes approximately 1 second
for each minute of audio.

## How the normal check operates

1. A lossy encoder divides the audio into blocks.
2. It transforms each block and rounds the values. Many small values become zero.
3. The tool does the same transform again, at each possible block position.
4. At the correct position, the zeros come back. At all other positions, they do not.

This pattern of block positions is the "grid". Each codec has its own block length and block shape. Thus the grid also
identifies the codec.

## Results of the normal check

| Result | Meaning |
|---|---|
| `LOSSY` | The same grid is in the full track. The score is 8 or more, and the evidence against chance is 3 sigma or more. |
| `PARTIAL` | A part of the track contains a clear MP3 grid, but the full track does not have one constant grid. |
| `UNCLEAR` | There is too little sound to give a result. The track is almost silent, or it has very few frequencies, for example a test tone. |
| `no lossy trace found` | The tool did not find a grid. This is not proof that the audio is lossless. |

A `PARTIAL` result usually tells you about the production of the music. For example, one sound in the mix came from an MP3.

For a `LOSSY` result, the tool shows how strong the evidence is:

| Evidence | Score |
|---|---|
| weak | 8 to 16 |
| clear | 16 to 40 |
| very clear | more than 40 |

A clean result has no such value. If the tool does not find a grid, the score contains only noise. A lower score does not
make it more probable that the audio is lossless.

The normal check examines only some parts of the track. It ignores silent parts. Use `--scan` to find lossy audio in all
parts. The scan is better for lossy audio in a part of the track. The normal check is better for a weak grid in the full
track.

## More data

`--verbose` shows these values below the result:

| Value | Meaning |
|---|---|
| score, sigma, ratio | The evidence for each codec. The ratio compares the number of zeros at the grid with other positions. |
| position | The position of the grid in samples. |
| second | The score of the best other position, and that position. |
| frequencies, mid/side, holes, blocks | What the MP3 encoder did (only for MP3 at 44.1 kHz). |
| input | The sample rate and the length of the file. |

If the second score is 8 or more, the audio was in the same format two times or more. A low second score does not show the
opposite. If the two grids are at the same position, or less than 17 samples apart, the tool finds only one grid. This is
frequent, because many decoders remove the delay that the encoder added.

## Evidence against chance

`--scan` and `--json` also show a value in sigma. It answers this question: how difficult is it to get this result from
clean audio by chance?

1. The tool examines many parts of the track. Each part selects the block position that agrees best with a grid.
2. In clean audio, each part selects a random position. In lossy audio, many parts select the same position.
3. The tool calculates the probability that random positions agree this well. It includes the number of positions, drifts,
   sections and codecs that it tried.

| Sigma | Probability |
|---|---|
| 2 | 1 in 44 |
| 3 | 1 in 740 |
| 4 | 1 in 32 000 |
| 5 | 1 in 3.5 million |
| 6 | 1 in 1 billion |

The value is not the probability that the file is lossy. A low value does not show that the file is lossless.

The calculation is not correct for music that repeats at an exact multiple of the block length.

## Vinyl

A turntable causes a very low noise. The noise repeats one time for each turn of the record. The tool looks for this noise
at 33 1/3, 45 and 78 rpm. The input must be 20 seconds or longer.

Some music repeats at the same rate as a record. Then the result is `UNCLEAR`.

The tool does not find a record if:

- a steep filter removed the frequencies below 30 Hz
- the turntable speed was more than 0.5% incorrect.

## Test results

For the blind tests, a script selected the tracks, positions, encoders and changes at random. The changes included volume,
equalizer, limiter, sample rate and speed.

| Test | Result |
|---|---|
| Two blind tests, 132 lossy files | 124 found. 7 of the 8 missed files had a changed speed. |
| The same blind tests, 132 clean files | None called lossy. |
| 27 MP3 files from a public library | All found. |
| 12 AAC files from iTunes (Apple encoder, 277 kbit/s) | All found. |
| `--vinyl`, 27 recordings of 33 1/3 rpm records | 26 found. The other record turned 8% too fast. |
| 71 album tracks (CD and 24-bit releases) | None called lossy. One is `PARTIAL`: it contains a real MP3 grid. |
| `--vinyl`, 83 tracks that are not known to be from vinyl | None called vinyl. |

The assumption in "Evidence against chance" is that clean audio selects random positions. In 47 clean tracks, pairs of
parts more than 10 seconds apart agreed 0.99 to 1.02 times as frequently as random positions do.

## Limits

- The tool does not find lossy audio if its speed or pitch changed after the decoder.
- The tool is for music. A computer-generated signal that repeats at an exact multiple of the block length, such as a 1 kHz
  test tone, can cause an incorrect `LOSSY` result.
- The score is low for some quiet music in AAC at 256 kbit/s or more.
- The tool does not find xHE-AAC, AC-3, WMA or ATRAC.
- The bitrate and mode (CBR or VBR) are estimates. They are available only for MP3 at 44.1 kHz.
- `--scan` does not find MP3, AAC or Vorbis audio that was converted from 44.1 kHz to a multiple of 48 kHz, or from 48 kHz to
  a multiple of 44.1 kHz. The normal check finds it.
- The tool keeps the full track in memory. One hour of audio at 192 kHz uses 5.5 GB or more.

## Files

| File | Function |
|---|---|
| `codectrace.h` | The library interface. The functions do not read or write files. |
| `lossy.c` | Starts the searches and sorts the results. |
| `mdct.c` | Finds AAC, HE-AAC, Vorbis and Opus. |
| `mp3.c` | Finds MP3 and estimates the bitrate and the mode. |
| `votes.c` | Does the full scan and calculates the evidence against chance. |
| `vinyl.c` | Finds a turntable. |
| `resample.c` | Changes the sample rate and selects the positions. |
| `main.c` | The command-line tool. Finds the files and reads the audio. |
| `test.sh` | The test. |

## License

GPL-3.0-or-later. See `LICENSE`. The program uses [FFTW](https://www.fftw.org), which has the GPL (version 2 or later).
