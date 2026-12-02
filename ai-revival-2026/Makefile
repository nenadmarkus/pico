CC       ?= gcc
CFLAGS   ?= -std=c11 -O3 -Wall -Wextra
PICO_INC ?= core
PICO_SRC ?= core/picornt.c

.PHONY: all bench bench-fddb trainer recalib clean

all: bench bench-fddb trainer

bench: bench/bench_pico

bench/bench_pico: bench/bench_pico.c $(PICO_SRC) $(PICO_INC)/picornt.h
	$(CC) $(CFLAGS) -I$(PICO_INC) bench/bench_pico.c $(PICO_SRC) -ljpeg -lm -o $@

bench-fddb: bench/bench_fddb

bench/bench_fddb: bench/bench_fddb.c $(PICO_SRC) $(PICO_INC)/picornt.h
	$(CC) $(CFLAGS) -I$(PICO_INC) bench/bench_fddb.c $(PICO_SRC) -ljpeg -lm -o $@

trainer: trainer/picolrn_fast trainer/make_rid

trainer/picolrn_fast: trainer/picolrn_fast.c
	$(CC) $(CFLAGS) -fopenmp trainer/picolrn_fast.c -ljpeg -lm -o $@

trainer/make_rid: trainer/make_rid.c
	$(CC) $(CFLAGS) trainer/make_rid.c -ljpeg -lm -o $@

recalib: exp/recalib_collect exp/recalib_fit

exp/recalib_collect: exp/recalib_collect.c
	$(CC) $(CFLAGS) -fopenmp exp/recalib_collect.c -ljpeg -lm -o $@

exp/recalib_fit: exp/recalib_fit.c
	$(CC) $(CFLAGS) -fopenmp exp/recalib_fit.c -lm -o $@

clean:
	rm -f bench/bench_pico bench/bench_fddb trainer/picolrn_fast trainer/make_rid exp/recalib_collect exp/recalib_fit
