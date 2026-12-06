CC       ?= gcc
CFLAGS   ?= -std=c11 -O3 -Wall -Wextra
STRICT   ?= -std=c11 -O2 -Wall -Wextra -Wpedantic -Werror
PICO_INC ?= core
PICO_SRC ?= core/picornt.c
CNN_INC  ?= tools/cnn

.PHONY: all bench bench-fddb bench-wider picolrn picorefit picoreg-train pico-detect test html wasm test-wasm serve-wasm splits bench-fast bench-full run-fddb run-fddb-paper clean

all: bench bench-fddb picolrn picorefit picoreg-train pico-detect

bench: bench/bench_pico

bench/bench_pico: bench/bench_pico.c $(PICO_SRC) $(PICO_INC)/picornt.h
	$(CC) $(CFLAGS) -I$(PICO_INC) bench/bench_pico.c $(PICO_SRC) -ljpeg -lm -o $@

bench-fddb: bench/bench_fddb

bench/bench_fddb: bench/bench_fddb.c $(PICO_SRC) $(PICO_INC)/picornt.h
	$(CC) $(CFLAGS) -I$(PICO_INC) bench/bench_fddb.c $(PICO_SRC) -ljpeg -lm -o $@

bench-wider: bench/eval_wider_val

bench/eval_wider_val: bench/eval_wider_val.c $(PICO_SRC) $(PICO_INC)/picornt.h tools/picoreg.h $(CNN_INC)/picocnn.h $(CNN_INC)/picopipe.h
	$(CC) $(CFLAGS) -fopenmp -I$(PICO_INC) -Itools -I$(CNN_INC) bench/eval_wider_val.c $(PICO_SRC) -ljpeg -lm -o $@

picolrn: core/picolrn

core/picolrn: core/picolrn.c
	$(CC) $(CFLAGS) -fopenmp core/picolrn.c -ljpeg -lm -o $@

picorefit: tools/picorefit

tools/picorefit: tools/picorefit.c
	$(CC) $(CFLAGS) -fopenmp tools/picorefit.c -ljpeg -lm -o $@

picoreg-train: tools/picoreg_train

tools/picoreg_train: tools/picoreg_train.c $(PICO_SRC) $(PICO_INC)/picornt.h tools/picoreg.h
	$(CC) $(CFLAGS) -fopenmp -I$(PICO_INC) -Itools tools/picoreg_train.c $(PICO_SRC) -ljpeg -lm -o $@

pico-detect: tools/pico_detect

tools/pico_detect: tools/pico_detect.c $(PICO_SRC) $(PICO_INC)/picornt.h tools/picoreg.h $(CNN_INC)/picocnn.h $(CNN_INC)/picopipe.h
	$(CC) $(CFLAGS) -I$(PICO_INC) -Itools -I$(CNN_INC) tools/pico_detect.c $(PICO_SRC) -ljpeg -lm -o $@

test: pico-detect
	@echo "=== 1. Strict C11 Scalar (-DPICOCNN_NO_SIMD=1) ==="
	$(CC) $(STRICT) -DPICOCNN_NO_SIMD=1 -I$(PICO_INC) -Itools -I$(CNN_INC) bench/test_suite.c $(PICO_SRC) -ljpeg -lm -o /tmp/pico_test_scalar
	/tmp/pico_test_scalar --dump-parity /tmp/pico_parity.bin
	@echo "=== 2. Strict C11 SIMD + Scalar Parity ==="
	$(CC) $(STRICT) -I$(PICO_INC) -Itools -I$(CNN_INC) bench/test_suite.c $(PICO_SRC) -ljpeg -lm -o /tmp/pico_test_simd
	/tmp/pico_test_simd --check-parity /tmp/pico_parity.bin
	@echo "=== 3. ASan + UBSan Sanitizer Pass ==="
	$(CC) $(STRICT) -fsanitize=address,undefined -I$(PICO_INC) -Itools -I$(CNN_INC) bench/test_suite.c $(PICO_SRC) -ljpeg -lm -o /tmp/pico_test_asan
	/tmp/pico_test_asan --check-parity /tmp/pico_parity.bin
	@echo "=== 4. tools/pico_detect CLI Smoke Test ==="
	@SAMPLE=""; \
	if [ -f datasets/caltechfaces/pic00001.jpg ]; then SAMPLE=datasets/caltechfaces/pic00001.jpg; \
	elif [ -f ../datasets/caltechfaces/pic00001.jpg ]; then SAMPLE=../datasets/caltechfaces/pic00001.jpg; fi; \
	if [ -n "$$SAMPLE" ]; then \
		./tools/pico_detect --mode core --reg tools/facefinder.reg "$$SAMPLE" && \
		./tools/pico_detect --mode fast "$$SAMPLE" && \
		./tools/pico_detect --mode balanced "$$SAMPLE" && \
		./tools/pico_detect --mode accurate "$$SAMPLE"; \
	fi
	@rm -f /tmp/pico_test_scalar /tmp/pico_test_simd /tmp/pico_test_asan /tmp/pico_parity.bin

html:
	python3 bench/build_benchmarks_html.py

wasm:
	bash samples/wasm/build.sh

test-wasm:
	node samples/wasm/test_wasm.mjs

serve-wasm:
	@echo "Open http://localhost:8080/samples/wasm/ in your browser"
	python3 -m http.server 8080

splits:
	python3 tools/make_splits.py

bench-fast: bench
	./bench/bench_pico --split bench/splits/caltech_val_500.txt --minsize 24 --scalefactor 1.1 --stridefactor 0.1
	@echo ""
	./bench/bench_pico --split bench/splits/caltech_speed_100.txt --resize 640x480 --minsize 100 --scalefactor 1.2 --stridefactor 0.1 --repeats 5
	@echo ""
	./bench/bench_pico --split bench/splits/caltech_speed_100.txt --resize 640x480 --minsize 100 --scalefactor 1.2 --stridefactor 0.1 --angles 8 --repeats 2

bench-full: bench
	./bench/bench_pico --split bench/splits/caltech_all_7092.txt --minsize 24 --scalefactor 1.1 --stridefactor 0.1

run-fddb: bench-fddb
	./bench/bench_fddb --minsize 24 --scalefactor 1.1 --stridefactor 0.1 --det-shape rect

run-fddb-paper: bench-fddb
	./bench/bench_fddb --minsize 24 --scalefactor 1.2 --stridefactor 0.1 --det-shape rect

clean:
	rm -f bench/bench_pico bench/bench_fddb bench/eval_wider_val core/picolrn tools/picorefit tools/picoreg_train tools/pico_detect
