# Word-generic (GPU-oriented) RNS reference, tests, and the CUDA program.
#   make [GMP_PREFIX=/path/to/gmp]      builds grns_test (C99 + GMP, no SIMD)
#   ./grns_test [iters] [seed]          tests against GMP
#   ./grns_test consts                  Yao constant widths / MAC counts
#   make gpu SM=86 [GMP_PREFIX=...]     builds grns_gpu with nvcc for sm_86
#                                       (75 Turing, 86 Ampere, 89 Ada, 120 Blackwell)
#     This compiles every CIOS word count through 2048 bits (L = 4..64, both
#     final-subtraction modes), each taking its rows per trip and products in
#     flight from the per-L table in gmont.h.  If nvcc runs out of memory or
#     takes too long, drop the widest sizes you do not need:
#       NVXFLAGS="-DGMONT_L_64=0 -DGMONT_L_48=0 -DGMONT_L_40=0"   (<= 1024 bits)
#     An N larger than the widest compiled size falls back to the RNS kernels.
#   ./grns_gpu [all|test|bench|micro]   see grns_gpu.cu
#   make gpu_prof SM=86                 grns_gpu_prof: the same with phase timers
#   NVXFLAGS="-Xptxas -v"               extra nvcc flags for both (prof_run.sh)
# With no GMP_PREFIX the system GMP is used.  Windows: build_gpu.bat.

CC ?= gcc
NVCC ?= nvcc
SM ?= 86
CFLAGS ?= -O2 -g -Wall -Wextra -Wno-unused-function
ifdef GMP_PREFIX
CPPFLAGS += -I$(GMP_PREFIX)/include
LDLIBS = $(GMP_PREFIX)/lib/libgmp.a -lm
else
LDLIBS = -lgmp -lm
endif

# The device build lowers the Yao words-per-channel limit (it sizes the
# per-thread local scratch); every file of the GPU program must agree.
GPU_DEFS = -DGRNS_Y_MAXS=40

HDRS = grns.h grns_core.h grns_eng.h grns_edw.h grns_edw_ops.h grns_edw_ops_c.h grns_edw_drv.h \
	gmont.h gmont_ops_c.h gpu_limb52.h

all: grns_test grns_edw_test grns_edwc_test gmont_test

gpu: grns_gpu

grns_test: grns_test.o grns_setup.o
	$(CC) $(CFLAGS) -o $@ $^ $(LDLIBS)

grns_edw_test: grns_edw_test.o grns_setup.o grns_edw.o
	$(CXX) $(CFLAGS) -o $@ $^ $(LDLIBS)

grns_edw_test.o: grns_edw_test.cpp $(HDRS)
	$(CXX) $(CPPFLAGS) $(CFLAGS) -c -o $@ $<

# host test of the option-C (warp = 32 curves) point ops against option A
grns_edwc_test: grns_edwc_test.o grns_setup.o grns_edw.o
	$(CXX) $(CFLAGS) -o $@ $^ $(LDLIBS)

grns_edwc_test.o: grns_edwc_test.cpp $(HDRS)
	$(CXX) $(CPPFLAGS) $(CFLAGS) -c -o $@ $<

# CIOS Montgomery arithmetic (gmont.h, gmont_ops_c.h) against GMP
gmont_test: gmont_test.cpp grns_setup.o $(HDRS)
	$(CXX) $(CPPFLAGS) $(CFLAGS) -o $@ gmont_test.cpp grns_setup.o $(LDLIBS)

grns_gpu: grns_gpu.cu grns_setup_gpu.o grns_edw_gpu.o $(HDRS)
	$(NVCC) -O3 -arch=sm_$(SM) -lineinfo $(NVXFLAGS) $(GPU_DEFS) $(CPPFLAGS) -o $@ grns_gpu.cu grns_setup_gpu.o grns_edw_gpu.o $(LDLIBS)

# the same program with the option-C phase timers (grns_edw_ops_c.h, GRNS_PROF)
gpu_prof: grns_gpu_prof

grns_gpu_prof: grns_gpu.cu grns_setup_gpu.o grns_edw_gpu.o $(HDRS)
	$(NVCC) -O3 -arch=sm_$(SM) -lineinfo -DGRNS_PROF=1 $(NVXFLAGS) $(GPU_DEFS) $(CPPFLAGS) -o $@ grns_gpu.cu grns_setup_gpu.o grns_edw_gpu.o $(LDLIBS)

grns_edw_gpu.o: grns_edw.c $(HDRS)
	$(CC) $(CPPFLAGS) $(GPU_DEFS) -O2 -c -o $@ $<

grns_setup_gpu.o: grns_setup.c $(HDRS)
	$(CC) $(CPPFLAGS) $(GPU_DEFS) -O2 -c -o $@ $<

%.o: %.c $(HDRS)
	$(CC) $(CPPFLAGS) $(CFLAGS) -c -o $@ $<

clean:
	rm -f *.o grns_test grns_edw_test grns_edwc_test gmont_test grns_gpu grns_gpu_prof

.PHONY: all gpu gpu_prof clean
