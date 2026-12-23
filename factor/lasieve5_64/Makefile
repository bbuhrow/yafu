# Copyright (C) 2001,2002 Jens Franke
# This file is part of gnfs4linux, distributed under the terms of the
# GNU General Public Licence and WITHOUT ANY WARRANTY.
#
# You should have received a copy of the GNU General Public License along
# with this program; see the file COPYING.  If not, write to the Free
# Software Foundation, Inc., 59 Temple Place - Suite 330, Boston, MA
# 02111-1307, USA.
#
# -----------------------------------------------------------------------------
# factor/lasieve5_64/Makefile
#
# Builds the NFS sieve executables:
#   gnfs-lasieve4I{11..16}e   (alle)
#   gnfs-lasieve4I{11..16}f   (allf)
#   gnfs-lasieve4I{11..16}g   (allg)
#
# Assembly libraries (liblasieve.a, liblasieveI%.a) are built in the asm/
# subdirectory and pulled in automatically via the asm/%: force delegation.
#
# Variables accepted from the top-level yafu Makefile (all have sensible
# defaults so this file can also be used standalone):
#
#   CC            Compiler: gcc, clang, or icc (default: gcc)
#   GMP_INCDIR    Path to gmp.h               (default: /usr/include)
#   GMP_LIBDIR    Path to libgmp.a            (default: /usr/lib)
#   DETECTED_OS   Windows or Linux            (auto-detected if absent)
#   DEBUG         Set to 1 for a debug build
#
# Target CPU (also forwarded to asm/):
#   ARCH          -march value                (default: native; empty for
#                 none, e.g. arm64 macOS, where clang's default is the M1)
#   TUNE          -mtune value                (default: none)
#                 For distributable binaries use e.g. ARCH=x86-64 TUNE=generic,
#                 or ARCH=x86-64-v4 TUNE=generic AVX512_ALL=1.
#   TARGET_FLAGS  Extra flags for every compile and link, e.g. on macOS
#                 "-arch x86_64 -mmacosx-version-min=10.13" (default: none)
#
# BOINC build (main() then talks to the BOINC client):
#   BOINC=1       Define HAVE_BOINC, link libboinc_api/libboinc with $(CXX)
#   BOINC_INC_DIR Path to boinc_api.h          (default: /usr/local/include/boinc)
#   BOINC_LIB_DIR Path to libboinc*.a          (default: /usr/local/lib)
#   BOINC_LDFLAGS Extra link flags             (default: -static on Windows)
#
# AVX-512 feature flags (set individually or use AVX512_ALL=1 for all):
#   AVX512_ALL        Enable all AVX-512 sieve paths
#   AVX512_ECM        AVX-512 ECM
#   AVX512_LASETUP    AVX-512 lasieve setup (not in AVX512_ALL since the
#                     AVX2 setup is faster; opt-in)
#   AVX512_LASCHED    AVX-512 scheduler  (also forwarded to asm/)
#   AVX512_TD         AVX-512 trial division  (ICC only)
#   AVX512_TDSCHED    AVX-512 TD bucket re-scan (opt-in, not in AVX512_ALL)
#   AVX512_SIEVE1     AVX-512 sieve pass 1
#   AVX512_TDS0       AVX-512 TDS0
#   AVX512_SIEVE_SEARCH  AVX-512 sieve search
#
# AVX2 feature flags (set individually or use AVX2_ALL=1 for all; need
# ARCH=x86-64-v3):
#   AVX2_ALL          Enable all AVX2 paths
#   AVX2_LASCHED      AVX2 scheduler (lasched + medsched, 8 lanes; also
#                     forwarded to asm/)
#   AVX2_LASETUP      AVX2 lattice setup (root transform + recurrence, 16 lanes)
#   LASTATS           Gather statistics
#   L1_BITS           log2 of the sieve block (default 15 = 32 KB; try 16)
#   SCHED_SHIFT       shift applied to schedule_sizebits (default per platform)
#   MPQS              Enable MPQS
#
# Standalone usage examples:
#   make alle
#   make alle AVX512_ALL=1
#   make alle GMP_INCDIR=/path/to/include GMP_LIBDIR=/path/to/lib
#   make gnfs-lasieve4I14e ARCH=x86-64 TUNE=generic BOINC=1 \
#        BOINC_INC_DIR=/path/to/include/boinc BOINC_LIB_DIR=/path/to/lib
#   make clean
# -----------------------------------------------------------------------------


# --- Standalone fallbacks (overridden when called from top-level) ------------
CC         ?= gcc
GMP_INCDIR ?= /usr/include
GMP_LIBDIR ?= /usr/lib
ARCH       ?= native
TUNE       ?=

TARGET_FLAGS ?=

ARCH_FLAGS := $(if $(ARCH),-march=$(ARCH)) $(if $(TUNE),-mtune=$(TUNE))

ifndef DETECTED_OS
    ifeq ($(OS),Windows_NT)
        DETECTED_OS := Windows
    else
        DETECTED_OS := $(shell uname -s)
        # an MSYS2 MinGW shell (MINGW64, UCRT64, ...) doesn't always export OS
        ifneq ($(filter MINGW%,$(DETECTED_OS)),)
            DETECTED_OS := Windows
        endif
    endif
endif

# Compiler family — mirrors the top-level detection so ifeq ($(CC),icc) checks
# work correctly even when CC is a full path or versioned name.
CC_BASENAME := $(notdir $(CC))
ifneq (,$(findstring icx,$(CC_BASENAME)))
    COMPILER_FAMILY := icc
else ifneq (,$(findstring icc,$(CC_BASENAME)))
    COMPILER_FAMILY := icc
else ifneq (,$(findstring clang,$(CC_BASENAME)))
    COMPILER_FAMILY := clang
else
    COMPILER_FAMILY := gcc
endif


# --- GMP static library ------------------------------------------------------
# Lasieve links statically against GMP so the sieve binaries are self-contained.
GMP_LIB := $(GMP_LIBDIR)/libgmp.a


# --- CFLAGS: platform and compiler selection ---------------------------------
#
# All three variants share a common base; platform and compiler add extras.
#
# gcc linux  : base flags only
# clang linux: base + -ffp-model=precise (required for reproducible FP results)
# mingw win  : base + -I. + -DULL_NO_UL -DBITS_PER_GMP_ULONG=32
#              (GMP's ./configure sets ulong=32-bit on Windows, but lasieve
#              assumes 64-bit; the defines reconcile this without changing
#              siever-config.h or the montgomery asm code)
#
CFLAGS_BASE := \
    -Wall -Wno-unused-variable -Wno-unused-function \
    -Ofast -fomit-frame-pointer $(TARGET_FLAGS) $(ARCH_FLAGS) -funroll-loops \
    -I$(GMP_INCDIR) -L$(GMP_LIBDIR) -I../../include -fcommon

ifeq ($(DETECTED_OS),Windows)
    CFLAGS = -I. $(CFLAGS_BASE) -DULL_NO_UL -DBITS_PER_GMP_ULONG=32
else ifeq ($(COMPILER_FAMILY),clang)
    CFLAGS = $(CFLAGS_BASE) -ffp-model=precise
else
    CFLAGS = $(CFLAGS_BASE)
endif

ifeq ($(DEBUG),1)
    CFLAGS := $(filter-out -Ofast -fomit-frame-pointer $(ARCH_FLAGS) -funroll-loops,$(CFLAGS))
    CFLAGS += -O0 -g
endif


# --- BOINC -------------------------------------------------------------------
# The BOINC API is C++, so BOINC builds link with $(CXX).  On Windows the
# binary is linked fully static so it needs no MinGW runtime DLLs on the host.
LINK        = $(CC)
BOINC_LIBS  =
ifeq ($(BOINC),1)
    BOINC_INC_DIR ?= /usr/local/include/boinc
    BOINC_LIB_DIR ?= /usr/local/lib
    CFLAGS  += -DHAVE_BOINC -I$(BOINC_INC_DIR)
    LINK     = $(CXX)
    ifeq ($(DETECTED_OS),Windows)
        BOINC_LDFLAGS ?= -static
        BOINC_LIBS = $(BOINC_LDFLAGS) -L$(BOINC_LIB_DIR) -lboinc_api -lboinc -lpsapi
    else
        BOINC_LIBS = $(BOINC_LDFLAGS) -L$(BOINC_LIB_DIR) -lboinc_api -lboinc -lpthread
    endif
endif


# --- ASM_FLAGS: variables forwarded to the asm/ sub-make --------------------
# Always forward the compiler, GMP path, OS and target CPU so the asm Makefile
# doesn't need its own hardcoded values.  AVX512 flags are appended below.
ASM_FLAGS := CC=$(CC) GMP_INCDIR=$(GMP_INCDIR) DETECTED_OS=$(DETECTED_OS) \
             ARCH=$(ARCH) $(if $(TUNE),TUNE=$(TUNE)) \
             $(if $(TARGET_FLAGS),TARGET_FLAGS="$(TARGET_FLAGS)") \
             $(if $(DEBUG),DEBUG=$(DEBUG))


# --- AVX-512 feature flags ---------------------------------------------------
# Individual flags can be set on the command line or in config.mk (via yafu's
# top-level Makefile which passes AVX512_ALL=1 when USE_AVX512=1 is set).
# AVX512_TD is ICC-only: that compiler generates faster AVX-512 TD code.

ifeq ($(AVX512_ECM),1)
    CFLAGS += -DAVX512_ECM
endif

ifeq ($(AVX512_LASETUP),1)
    CFLAGS += -DAVX512_LASIEVE_SETUP
endif

ifeq ($(AVX512_LASCHED),1)
    CFLAGS += -DAVX512_LASCHED
    ASM_FLAGS += AVX512_LASCHED=1
endif

# LASCHED_SKIP3 (default 1): the vector bucket fills drop the entries of
# cells with 3 | gcd(i,j), 1/9 of all, which can never give a relation
# (asm/lasched.h).  About 2 % of wall time on x86-64, output identical.
# LASCHED_SKIP3=0 builds without it; LASIEVE_NOSKIP3=1 in the environment
# turns it off at run time.
LASCHED_SKIP3 ?= 1
ifeq ($(LASCHED_SKIP3),1)
    CFLAGS += -DLASCHED_SKIP3
    ASM_FLAGS += LASCHED_SKIP3=1
endif

ifeq ($(AVX512_TD),1)
    ifeq ($(COMPILER_FAMILY),icc)
        CFLAGS    += -DAVX512_TD
        ASM_FLAGS += AVX512_TD=1
    endif
endif

# --- AVX2 feature flags (the x86-64-v3 flavour) -----------------------------
# Need a compiler target with AVX2 and BMI1 (ARCH=x86-64-v3).  AVX2_ALL=1
# turns on every AVX2 path; the individual flags are for experiments.
ifeq ($(AVX2_LASCHED),1)
    CFLAGS    += -DAVX2_LASCHED
    ASM_FLAGS += AVX2_LASCHED=1
endif
ifeq ($(AVX2_LASETUP),1)
    CFLAGS    += -DAVX2_LASIEVE_SETUP
endif
ifeq ($(AVX2_ALL),1)
    CFLAGS    += -DAVX2_LASCHED -DAVX2_LASIEVE_SETUP
    ASM_FLAGS += AVX2_LASCHED=1
endif
# SETUP_AVX2=selftest: check every AVX2 lattice-setup result against the
# scalar code at run time (abort on a difference).
ifeq ($(SETUP_AVX2),selftest)
    CFLAGS += -DAVX2_SETUP_SELFTEST
endif
# EXTRA_CFLAGS: anything else for experiments, e.g. -DSETUP_AVX2_NV=2
CFLAGS += $(EXTRA_CFLAGS)

# Opt-in; see the note above AVX512_ALL.
ifeq ($(AVX512_TDSCHED),1)
    CFLAGS += -DAVX512_TDSCHED
endif

ifeq ($(AVX512_SIEVE1),1)
    CFLAGS += -DAVX512_SIEVE1
endif

ifeq ($(AVX512_TDS0),1)
    CFLAGS += -DAVX512_TDS0
endif

ifeq ($(AVX512_SIEVE_SEARCH),1)
    CFLAGS += -DAVX512_SIEVE_SEARCH
endif

ifeq ($(LASTATS),1)
    CFLAGS += -DGATHER_STAT
endif

# SCHED_SHIFT=n: add n to every entry of schedule_sizebits (the number of
# strips each schedule covers before its buckets are emptied; see the table
# in asm/siever-config.c).  Negative values are allowed.  Unset means the
# per-platform default in siever-config.c (0 on x86-64, 1-2 on arm64).
SCHED_SHIFT ?=
ifneq ($(SCHED_SHIFT),)
    CFLAGS += -DSCHED_SIZEBITS_SHIFT=$(SCHED_SHIFT)
endif

# SETUP_REDC=0: classical root transform in lasieve_setup instead of the
# Montgomery one (lasieve-prepn.c), for A/B measurements.
ifeq ($(SETUP_REDC),0)
    CFLAGS += -DLASIEVE_SETUP_NO_REDC
endif
ifeq ($(SETUP_REDC),selftest)
    CFLAGS += -DSETUP_REDC_SELFTEST
endif

# RI_ASM=1: las-style inline-asm lattice reduction in get_recurrence_info
# (recurrence6.c, x86-64 only; faster only on CPUs with a slow integer
# divider such as Cascade Lake, slower on Zen 4). RI_ASM=selftest builds
# it and checks every result against the plain loop.
ifeq ($(RI_ASM),1)
    CFLAGS += -DUSE_RI_ASM
endif
ifeq ($(RI_ASM),selftest)
    CFLAGS += -DUSE_RI_ASM -DRI_SELFTEST
endif

# L1_BITS=16: 64 KB sieve block instead of 32 KB (asm/siever-config.h and
# asm/ls-defs.asm default to 15).  Forwarded to asm/ so the m4-generated
# line sievers and schedulers use the same block size as the C code.
L1_BITS ?=
ifneq ($(L1_BITS),)
    CFLAGS    += -DL1_BITS=$(L1_BITS)
    ASM_FLAGS += L1_BITS=$(L1_BITS)
endif

ifeq ($(MPQS),1)
    CFLAGS += -DGGNFS_MPQS
endif

# AVX512_TDSCHED is not part of AVX512_ALL: the gather-based trial-division
# bucket re-scan measured slower than the scalar one on every CPU tested
# (Cascade Lake, Skylake-SP, Zen 4: TD 13-18% slower, output identical).
# Pass AVX512_TDSCHED=1 explicitly to try it on a new CPU.

# The lattice setup is the AVX2 one (AVX2_LASIEVE_SETUP) in this flavour
# too: it is faster than the AVX-512 setup on every CPU measured (Zen 4
# I14 Sieve-Change 2120 -> 1112 ms, wall -8%; OPTIMIZATION_PLAN.md 3.2b).
# AVX512_LASETUP=1 still selects the AVX-512 setup on its own.
ifeq ($(AVX512_ALL),1)
    ifeq ($(COMPILER_FAMILY),icc)
        CFLAGS    += -DUSE_AVX512F -DAVX2_LASIEVE_SETUP -DAVX512_LASCHED \
                     -DAVX512_TD -DAVX512_ECM -DAVX512_SIEVE1 \
                     -DAVX512_SIEVE_SEARCH -DAVX512_TDS0
        ASM_FLAGS += AVX512_TD=1
    else
        # gcc / clang: all AVX-512 paths except TD (which requires ICC codegen)
        CFLAGS    += -DAVX2_LASIEVE_SETUP -DAVX512_ECM -DAVX512_LASCHED \
                     -DAVX512_SIEVE1 -DAVX512_SIEVE_SEARCH \
                     -DAVX512_TDS0
    endif
    ASM_FLAGS += AVX512_LASCHED=1
endif


# --- Build rules -------------------------------------------------------------

.SUFFIXES:
.SECONDARY: *.c *.o *.a

ASMDIRS = asm

list_asm_files = \
    $(foreach file,$(shell $(MAKE) -s -C $(asm_dir) bup),$(asm_dir)/$(file))

ASMFILES = $(foreach asm_dir,$(ASMDIRS),$(list_asm_files))

# Delegate any asm/* target to the asm sub-make, forwarding ASM_FLAGS.
asm/%: force
	$(MAKE) $(ASM_FLAGS) -C asm $*

# Generic compile rules
%.o: %.c if.h asm/siever-config.h
	$(CC) $(CFLAGS) -c -o $@ $<

%.o: %.s
	$(CC) $(CFLAGS) -c $^

.PHONY: force alle allf allg clean


# --- Targets -----------------------------------------------------------------

alle: gnfs-lasieve4I11e gnfs-lasieve4I12e gnfs-lasieve4I13e \
      gnfs-lasieve4I14e gnfs-lasieve4I15e gnfs-lasieve4I16e

allf: gnfs-lasieve4I11f gnfs-lasieve4I12f gnfs-lasieve4I13f \
      gnfs-lasieve4I14f gnfs-lasieve4I15f gnfs-lasieve4I16f

allg: gnfs-lasieve4I11g gnfs-lasieve4I12g gnfs-lasieve4I13g \
      gnfs-lasieve4I14g gnfs-lasieve4I15g gnfs-lasieve4I16g


# --- Explicit header dependencies --------------------------------------------

input-poly.o: input-poly.h
input-poly-orig.o: input-poly-orig.h
fbgen.o: gmp-aux.h
fbgen.o lasieve-prepn.o: asm/32bit.h
redu2.o: redu2.h
primgen32.o fbgen.o: primgen32.h
gnfs-lasieve4e.c: la-cs.c
lasieve-prepn.o: lasieve-prepn.h recurrence6.h asm/setup-avx2.h
mpqs3.o: asm/mpqs-config.h


# --- Per-I-value compile rules -----------------------------------------------

recurrence6I%.o: recurrence6.c recurrence6.h if.h asm/siever-config.h asm/setup-avx2.h
	$(CC) $(CFLAGS) -c -DI_bits=$* -o $@ $<

gnfs-lasieve4eI%.o: gnfs-lasieve4e.c if.h primgen32.h asm/32bit.h redu2.h \
	recurrence6.h fbgen.h real-poly-aux.h gmp-aux.h asm/medsched.h \
	asm/siever-config.h lasieve-prepn.h input-poly.h asm/lasched.h \
	strategy.h lasieve-sym.h
	$(CC) $(CFLAGS) -c -DI_bits=$* -o $@ $<

gnfs-lasieve4fI%.o: gnfs-lasieve4f.c if.h primgen32.h asm/32bit.h redu2.h \
	recurrence6.h fbgen.h real-poly-aux.h gmp-aux.h asm/medsched.h \
	asm/siever-config.h lasieve-prepn.h input-poly.h asm/lasched.h \
	strategy.h
	$(CC) $(CFLAGS) -c -DI_bits=$* -o $@ $<

gnfs-lasieve4gI%.o: gnfs-lasieve4g.c if.h primgen32.h asm/32bit.h redu2.h \
	recurrence6.h fbgen.h real-poly-aux.h gmp-aux.h asm/medsched.h \
	asm/siever-config.h lasieve-prepn.h input-poly.h asm/lasched.h \
	strategy.h
	$(CC) $(CFLAGS) -c -DI_bits=$* -o $@ $<


# --- Library rules -----------------------------------------------------------

libgmp-aux.a: gmp-aux.o mpz-ull.o
	$(AR) rcs $@ $^

mpqs.o: mpqs.c asm/mpqs-config.h asm/siever-config.h
	$(CC) $(CFLAGS) -c -o $@ $<

mpqs3.o: mpqs3.c asm/mpqs-config.h asm/siever-config.h
	$(CC) $(CFLAGS) -c -o $@ $<


# --- Executable link rules ---------------------------------------------------

# The % in this list is the I value: the variable is expanded where the
# pattern rules below are read, so it acts as their stem.
LASIEVE_E_PREREQS = gnfs-lasieve4eI%.o if.o input-poly.o libgmp-aux.a redu2.o \
	recurrence6I%.o fbgen.o fbgen64.o real-poly-aux.o mpqs.o \
	primgen32.o lasieve-prepn.o pprime_p.o \
	strategy.o ecm.o mpqs3.o pm1.o microecm.o micropm1.o tinyecm.o \
	asm/liblasieve.a asm/liblasieveI%.a

gnfs-lasieve4I%e: $(LASIEVE_E_PREREQS)
	$(LINK) $(CFLAGS) -o $@ $^ $(GMP_LIB) $(BOINC_LIBS) -lm

# Everything gnfs-lasieve4I%e links except GMP, BOINC and the C runtime, as a
# single relocatable object.  build_boinc_windows.sh and build_boinc_linux.sh
# rename the symbols of one flavour's .ro and link two flavours into one
# executable that picks the AVX-512 or generic code path at startup
# (cpu_dispatch.c).
gnfs-lasieve4I%e.ro: $(LASIEVE_E_PREREQS)
	$(CC) $(TARGET_FLAGS) -nostdlib -r -o $@ $^

gnfs-lasieve4I%f: gnfs-lasieve4fI%.o if.o input-poly-orig.o libgmp-aux.a redu2.o \
	recurrence6.o fbgen.o fbgen64.o real-poly-aux.o mpqs.o \
	primgen32.o lasieve-prepn.o pprime_p.o \
	strategy.o ecm.o mpqs3.o pm1.o \
	asm/liblasieve.a asm/liblasieveI%.a
	$(CC) $(CFLAGS) -o $@ $^ $(GMP_LIB) -lm

gnfs-lasieve4I%g: gnfs-lasieve4gI%.o if.o input-poly-orig.o libgmp-aux.a redu2.o \
	recurrence6.o fbgen.o fbgen64.o real-poly-aux.o mpqs.o \
	primgen32.o primgen64.o lasieve-prepn.o pprime_p.o \
	strategy.o ecm.o mpqs3.o pm1.o td.o \
	asm/liblasieve.a asm/liblasieveI%.a
	$(CC) $(CFLAGS) -o $@ $^ $(GMP_LIB) -lm


# --- Test / stat targets -----------------------------------------------------

mpqsz.o: mpqs.c asm/mpqs-config.h
	$(CC) $(CFLAGS) -O2 -DMPQS_STAT -DMPQS_ZEIT -c -o $@ $<

mpqstest: mpqstest.o mpqsz.o if.o mpz-ull.o asm/liblasieve.a
	$(CC) $(CFLAGS) -o $@ $^ $(GMP_LIB) -lm

mpqst: mpqst.o mpqsz.o if.o asm/liblasieve.a
	$(CC) $(CFLAGS) -o $@ $^ $(GMP_LIB) -lm

mpqszt.o: mpqs.c asm/mpqs-config.h
	$(CC) $(CFLAGS) -O2 -DTOTAL_STAT -DMPQS_ZEIT -c -o $@ $<

tmpqs: mpqst.o mpqszt.o if.o asm/liblasieve.a
	$(CC) $(CFLAGS) -o $@ $^ $(GMP_LIB) -lm

mpqs3z.o: mpqs3.c asm/mpqs-config.h
	$(CC) $(CFLAGS) -O2 -DMPQS3_STAT -DMPQS3_ZEIT -c -o $@ $<

mpqs3test: mpqs3test.o mpqs3z.o if.o libgmp-aux.a asm/liblasieve.a
	$(CC) $(CFLAGS) -o $@ $^ $(GMP_LIB) -lm

mpqs3z2.o: mpqs3.c asm/mpqs-config2.h
	$(CC) $(CFLAGS) -O2 -DMPQS3_STAT -DMPQS3_ZEIT -DVARIANT2 -c -o $@ $<

mpqs3test2: mpqs3test.o mpqs3z2.o if.o libgmp-aux.a asm/liblasieve.a
	$(CC) $(CFLAGS) -o $@ $^ $(GMP_LIB) -lm

mpqsstat: mpqsstat.o mpqs.o mpqs3.o if.o mpz-ull.o libgmp-aux.a asm/liblasieve.a
	$(CC) $(CFLAGS) -o $@ $^ $(GMP_LIB) -lm

ecmz.o: ecm.c asm/siever-config.h
	$(CC) $(CFLAGS) -DECM_STAT -DECM_ZEIT -c -o $@ $<

ecmtest: ecmtest.o ecmz.o if.o asm/liblasieve.a
	$(CC) $(CFLAGS) -o $@ $^ $(GMP_LIB) -lm

ecmstat: ecmstat.o ecmz.o if.o asm/liblasieve.a
	$(CC) $(CFLAGS) -o $@ $^ $(GMP_LIB) -lm

pm1z.o: pm1.c asm/siever-config.h
	$(CC) $(CFLAGS) -DPM1_STAT -DPM1_ZEIT -c -o $@ $<

pm1test: pm1test.o pm1z.o if.o asm/liblasieve.a
	$(CC) $(CFLAGS) -o $@ $^ $(GMP_LIB) -lm

pm1stat: pm1stat.o pm1z.o if.o asm/liblasieve.a
	$(CC) $(CFLAGS) -o $@ $^ $(GMP_LIB) -lm


# --- Clean -------------------------------------------------------------------

clean:
	-rm -f *.o *.a asm/*.o asm/*.a asm/*.s asm/*.S gnfs-lasieve4I1*
