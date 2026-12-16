# Wave renderer - Phase 1 numerical foundation.
# Usage:  make          build libwr.a and the tests
#         make test     build and run all tests
#         make clean
# Never add -ffast-math: compensated summation needs strict IEEE evaluation.
CC      ?= gcc
CFLAGS  ?= -std=c17 -O2 -Wall -Wextra -Wpedantic -fopenmp
CPPFLAGS += -Iinclude
LDLIBS  += -lm
ifeq ($(shell uname -s),Linux)
LDLIBS += -ldl
endif

LIB_SRC := $(wildcard src/*.c)
LIB_OBJ := $(LIB_SRC:src/%.c=build/%.o)
HEADERS := $(wildcard include/*.h)
TESTS   := $(patsubst tests/%.c,build/%,$(wildcard tests/test_*.c))

all: build/libwr.a $(TESTS) build/wr_render

build:
	mkdir -p build

build/%.o: src/%.c $(HEADERS) | build
	$(CC) $(CPPFLAGS) $(CFLAGS) -c $< -o $@

build/libwr.a: $(LIB_OBJ)
	ar rcs $@ $^

build/test_%: tests/test_%.c build/libwr.a tests/wr_test.h | build
	$(CC) $(CPPFLAGS) -Itests $(CFLAGS) $< build/libwr.a $(LDLIBS) -o $@

build/wr_render: apps/render.c build/libwr.a | build
	$(CC) $(CPPFLAGS) $(CFLAGS) $< build/libwr.a $(LDLIBS) -o $@

test: all
	@fail=0; for t in $(TESTS); do ./$$t || fail=1; done; \
	if [ $$fail -eq 0 ]; then echo "ALL TESTS PASSED"; else echo "TESTS FAILED"; exit 1; fi

clean:
	rm -rf build

.PHONY: all test clean

# Optional regular-grid GRMHD interchange reader: make clean && make HDF5=1
ifeq ($(HDF5),1)
CPPFLAGS += -DWR_HAVE_HDF5 $(shell pkg-config --cflags hdf5)
LDLIBS += $(shell pkg-config --libs hdf5)
endif

# Optional strict floating-point optimization profiles. Clean before switching.
ifeq ($(PERF),1)
CFLAGS += -O3 -flto
endif
ifeq ($(NATIVE),1)
CFLAGS += -march=native
endif

# Phase 13 standalone coherent gravitational lens demonstration.
all: build/wr_grwave
build/wr_grwave: apps/grwave.c build/libwr.a | build
	$(CC) $(CPPFLAGS) $(CFLAGS) $< build/libwr.a $(LDLIBS) -o $@

# Compile the OpenCL math as C for numerical comparison, independent of GPU availability.
build/test_gpu_kernel_host: tests/test_gpu_kernel_host.c tests/gpu_kernel_host.c kernels/kerr_thermal.cl src/kerr_gpu_params.h build/libwr.a | build
	$(CC) $(CPPFLAGS) $(CFLAGS) tests/test_gpu_kernel_host.c tests/gpu_kernel_host.c build/libwr.a $(LDLIBS) -o $@
build/gpu.o: src/kerr_gpu_params.h

PREFIX ?= /usr/local
DESTDIR ?=
CHECK_NAMES := blackhole phase9 phase10 grscience phase11 phase122 phase13 phase132 gpu gpu_kernel_host
CHECK_TESTS := $(addprefix build/test_,$(CHECK_NAMES))
.PHONY: check install
check: $(CHECK_TESTS) build/wr_render build/wr_grwave
	@set -e; for t in $(CHECK_TESTS); do OMP_NUM_THREADS=4 ./$$t; done
install: build/wr_render build/wr_grwave
	PREFIX="$(PREFIX)" DESTDIR="$(DESTDIR)" sh packaging/install.sh
