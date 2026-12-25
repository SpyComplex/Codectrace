CFLAGS ?= -O3 -march=native
override CFLAGS += -std=gnu11 -ffast-math -Wall
SRC = main.c lossy.c mdct.c mp3.c votes.c vinyl.c resample.c

codectrace: $(SRC) codectrace.h
	$(CC) $(CFLAGS) -o $@ $(SRC) -lfftw3f -lpthread -lm

# make test FILE=some-lossless-track.flac
test: codectrace
	./test.sh "$(FILE)"

clean:
	rm -f codectrace

.PHONY: test clean
