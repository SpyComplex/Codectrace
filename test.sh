#!/bin/bash
# Encodes 60 s of a lossless track with FFmpeg and checks each result. Usage: test.sh track.flac
set -u
[ -f "${1:-}" ] || { echo "usage: $0 lossless-track.flac"; exit 2; }
dir=$(mktemp -d); trap 'rm -rf "$dir"' EXIT
here=$(dirname "$0"); failed=0

check() { # expected codec (or "none"), file
  local got
  got=$("$here/codectrace" --json "$2" | sed -E 's/.*"codec":("([^"]*)"|null),"strength".*/\2/')
  if [ "${got:-none}" = "$1" ]; then echo "ok    $(basename "$2")"; else echo "FAIL  $(basename "$2"): expected $1, got ${got:-none}"; failed=1; fi
}

ffmpeg -v error -i "$1" -map 0:a -map_metadata -1 -ac 2 -ar 44100 -c:a pcm_s16le -t 60 "$dir/original.wav" || exit 2
encode() { ffmpeg -v error -i "$dir/original.wav" "${@:2}" "$dir/$1"; }
encode mp3-v0.mp3 -c:a libmp3lame -q:a 0
encode mp3-320.mp3 -c:a libmp3lame -b:a 320k
encode aac-192.m4a -c:a aac -b:a 192k
encode vorbis-q5.ogg -c:a libvorbis -q:a 5
encode opus-160.opus -c:a libopus -b:a 160k

check none "$dir/original.wav"
check MP3 "$dir/mp3-v0.mp3"
check MP3 "$dir/mp3-320.mp3"
check AAC "$dir/aac-192.m4a"
check Vorbis "$dir/vorbis-q5.ogg"
check Opus "$dir/opus-160.opus"
exit $failed
