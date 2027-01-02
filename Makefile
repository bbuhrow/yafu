# =============================================================================
# yafu — Unified Makefile
# Author of original Makefiles: Ben Buhrow
#
# Platforms  : Linux, Windows (MSYS2/MinGW-w64)
# Compilers  : gcc, clang, icc/icx   — select with  make CC=gcc|clang|icc
# Build type : release (default)     — debug with    make DEBUG=1
#
# Quick-start
# -----------
#   cp config.mk.example config.mk   # first time only; edit paths as needed
#   Add to .gitignore: config.mk  .deps/
#   make yafu                        # build yafu (default compiler: gcc)
#   make msieve                      # build msieve static library + demo
#   make siqs                        # build siqs_demo standalone binary
#   make ecm                         # build ecm_demo standalone binary
#   make all                         # build all four above targets
#   make lasieve                     # build lasieve5_64 binaries
#   make CC=clang yafu               # use clang
#   make CC=icc yafu                 # use Intel compiler
#   make DEBUG=1 yafu                # debug build
#   make info                        # show fully resolved configuration
#   make help                        # show feature-flag reference
#   make clean                       # remove all build artefacts
#
# Feature flags (pass on command line or set in config.mk):
#   OMP=1          OpenMP threading
#   ECM=1          Link GMP-ECM, enable ECM factorisation
#   BATCH_CUDA=1   GPU cofactorisation for NFS/SIQS  (requires CUDA; falls
#                  back to OpenCL if no CUDA toolkit is found)
#   WITH_OPENCL=1  GPU cofactorisation via OpenCL, no CUDA needed
#                  (mutually exclusive with BATCH_CUDA / CUDA_POLY)
#   CUDA_POLY=1    GPU NFS polynomial selection       (requires CUDA)
#   MPI=1          MPI parallel processing
#   NO_ZLIB=1      Disable zlib
#   VBITS=N        Linear algebra vector width: 64 (default), 128, 256
#   USE_SSE41=1      SSE 4.1
#   USE_AVX2=1       AVX2  (implies SSE 4.1)
#   USE_BMI2=1       BMI / BMI2
#   USE_AVX512=1     AVX-512 F/BW  (implies AVX2, BMI2; works on Skylake-X,
#                    Ice Lake, Zen 4, and any other AVX-512-capable CPU)
#   USE_AVX512IFMA=1 AVX-512 IFMA  (implies USE_AVX512; for Ice Lake and later)
#   USE_AVX512PF=1   AVX-512 PF    (implies USE_AVX512; for Xeon Phi / KNL)
#   USE_NATIVE=1     Auto-detect ISA from the build CPU and add -march=native.
#                    Works with gcc, clang, and icc.  Not suitable for
#                    cross-compilation or CI where reproducibility matters.
#                    Not supported on Windows/MinGW — use explicit ISA flags.
#   SMALLINT=1     Small SIQS intervals
#   PROFILE=1      gprof profiling
#   OPT_DEBUG=1    Optimisation debug output
#   TIMING=1       QS timing instrumentation
#   FORCE_GENERIC=1  Disable all SIMD paths
#   STATIC=1       Static link (experimental, Linux)
#   STATIC_WIN=1   Fully static Windows binary (runs in PowerShell/cmd without DLLs)
#   MINGW=1        Building under MinGW (skip -ldl)
# =============================================================================


# -----------------------------------------------------------------------------
# 1. LOAD USER CONFIG  (silently skipped if config.mk is absent)
# -----------------------------------------------------------------------------
-include config.mk


# -----------------------------------------------------------------------------
# 2. OS DETECTION
# -----------------------------------------------------------------------------
ifeq ($(OS),Windows_NT)
    DETECTED_OS := Windows
    EXE_EXT     := .exe
else
    DETECTED_OS := $(shell uname -s)
    EXE_EXT     :=
endif

DETECTED_ARCH := $(shell $(or $(CC),gcc) -dumpmachine 2>/dev/null)
ifneq (,$(filter aarch64% arm64% arm%,$(DETECTED_ARCH)))
    IS_ARM := 1
endif

MKDIR  := mkdir -p
RM_RF  := rm -rf


# -----------------------------------------------------------------------------
# 3. COMPILER FAMILY DETECTION
# -----------------------------------------------------------------------------
CC ?= gcc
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

# MPI overrides the compiler wrapper
ifeq ($(MPI),1)
    CC = mpicc
endif


# -----------------------------------------------------------------------------
# 4. DEPENDENCY DISCOVERY
#
#    Helper: search a list of candidate directories for a filename.
#    Returns the first directory where the file is found, or empty.
# -----------------------------------------------------------------------------
define find_dir
$(firstword $(foreach d,$(2),$(if $(wildcard $(d)/$(1)),$(d))))
endef

ifeq ($(DETECTED_OS),Windows)
    # MSYS2 sets MINGW_PREFIX to the active environment (/ucrt64, /mingw64, ...).
    # Search it first so we never mix libraries from another installed one.
    SYS_INC_PATHS := $(addsuffix /include,$(MINGW_PREFIX) /ucrt64 /mingw64 /mingw32 /usr)
    SYS_LIB_PATHS := $(addsuffix /lib,$(MINGW_PREFIX) /ucrt64 /mingw64 /mingw32 /usr)
else
    MULTIARCH := $(shell $(CC) -print-multiarch 2>/dev/null)
    SYS_INC_PATHS := /usr/include /usr/local/include /opt/local/include
    SYS_LIB_PATHS := /usr/lib /usr/lib64 /usr/local/lib \
                     /usr/lib/x86_64-linux-gnu
    ifneq ($(strip $(MULTIARCH)),)
        SYS_INC_PATHS += /usr/include/$(MULTIARCH)
        SYS_LIB_PATHS += /usr/lib/$(MULTIARCH)
    endif
endif

# ---- 4a. GMP  (required) ---------------------------------------------------
ifdef GMP_PREFIX
    GMP_INCDIR ?= $(GMP_PREFIX)/include
    GMP_LIBDIR ?= $(GMP_PREFIX)/lib
endif
GMP_INCDIR ?= $(call find_dir,gmp.h,$(SYS_INC_PATHS))
GMP_LIBDIR ?= $(call find_dir,libgmp.a,$(SYS_LIB_PATHS))

ifeq (,$(wildcard $(GMP_INCDIR)/gmp.h))
    $(error GMP is required but gmp.h was not found. \
Set GMP_PREFIX or GMP_INCDIR in config.mk or on the command line.)
endif

# Normalise to absolute paths so sub-makes at deeper directory levels
# (factor/lasieve5_64/ and factor/lasieve5_64/asm/) receive correct paths
# even when config.mk used a relative value like ../gmp-install/mingw.
GMP_INCDIR := $(abspath $(GMP_INCDIR))
GMP_LIBDIR := $(abspath $(GMP_LIBDIR))

# -isystem: keep warnings from inline code in gmp.h/ecm.h out of our builds
GMP_INC   := -isystem $(GMP_INCDIR)
GMP_LPATH := $(if $(GMP_LIBDIR),-L$(GMP_LIBDIR))


# ---- 4b. GMP-ECM  (optional) -----------------------------------------------
ifdef ECM_PREFIX
    ECM_INCDIR ?= $(ECM_PREFIX)/include
    ECM_LIBDIR ?= $(ECM_PREFIX)/lib
endif
ECM_INCDIR ?= $(call find_dir,ecm.h,$(SYS_INC_PATHS))
 
# Normalise to absolute paths before the header check — same reason as GMP:
# relative paths in config.mk must not propagate into linker flags or
# sub-makes.  Applied unconditionally so the wildcard check below uses
# unambiguous absolute paths.
ifneq (,$(ECM_INCDIR))
    ECM_INCDIR := $(abspath $(ECM_INCDIR))
endif
ifneq (,$(ECM_LIBDIR))
    ECM_LIBDIR := $(abspath $(ECM_LIBDIR))
endif
 
ifneq (,$(wildcard $(ECM_INCDIR)/ecm.h))
    HAVE_ECM_LIB := 1
    ECM_INC      := -isystem $(ECM_INCDIR)
    ECM_LPATH    := $(if $(ECM_LIBDIR),-L$(ECM_LIBDIR))
else
    HAVE_ECM_LIB :=
    ECM_INC      :=
    ECM_LPATH    :=
endif


# ---- 4c. CUDA Toolkit  (optional) ------------------------------------------
# Discovery precedence (first match wins):
#   1. CUDA_PREFIX set in config.mk or on the command line
#   2. CUDA_ROOT environment variable  (set by the NVIDIA installer on Linux)
#   3. CUDA_PATH environment variable  (set by the NVIDIA installer on Windows)
#   4. nvcc found on PATH  (derive root from its location)
#   5. Well-known filesystem locations  (/usr/local/cuda, /usr/local/cuda-12 …)
#
# Steps 2-5 are skipped entirely when CUDA_PREFIX is already defined,
# so config.mk / command-line always wins without any ambiguity.
ifndef CUDA_PREFIX
    # 2. CUDA_ROOT (Linux installer standard)
    ifneq (,$(CUDA_ROOT))
        CUDA_PREFIX := $(CUDA_ROOT)
    # 3. CUDA_PATH (Windows installer standard)
    else ifneq (,$(CUDA_PATH))
        CUDA_PREFIX := $(CUDA_PATH)
    # 4. nvcc on PATH
    else
        _NVCC_ON_PATH := $(shell which nvcc 2>/dev/null)
        ifneq (,$(_NVCC_ON_PATH))
            CUDA_PREFIX := $(shell dirname $(_NVCC_ON_PATH))/..
        # 5. Common filesystem locations
        else
            CUDA_PREFIX := $(firstword $(wildcard \
                /usr/local/cuda \
                /usr/local/cuda-12 \
                /usr/local/cuda-11))
        endif
    endif
endif

ifdef CUDA_PREFIX
    CUDA_INCDIR ?= $(CUDA_PREFIX)/include
    ifeq ($(DETECTED_OS),Windows)
        CUDA_LIBDIR ?= $(CUDA_PREFIX)/lib/x64
    else
        CUDA_LIBDIR ?= $(CUDA_PREFIX)/lib64
    endif
    NVCC        ?= $(CUDA_PREFIX)/bin/nvcc
endif

ifneq (,$(wildcard $(CUDA_INCDIR)/cuda.h))
    HAVE_CUDA_TOOLKIT := 1
    CUDA_INC          := -I$(CUDA_INCDIR)
    CUDA_LPATH        := $(if $(CUDA_LIBDIR),-L$(CUDA_LIBDIR))
else
    HAVE_CUDA_TOOLKIT :=
    CUDA_INC          :=
    CUDA_LPATH        :=
    NVCC              :=
    # If user requested CUDA features but toolkit not found, warn and disable
    # (BATCH_CUDA is the generic "GPU batch cofactorisation" switch: when no
    # CUDA toolkit is present it falls back to OpenCL, see section 4d.)
    ifdef BATCH_CUDA
        _BATCH_CUDA_NO_TOOLKIT := 1
        override BATCH_CUDA :=
    endif
    ifdef CUDA_POLY
        $(warning CUDA toolkit not found — disabling CUDA_POLY)
        override CUDA_POLY :=
    endif
    ifdef CUDA_LA
        $(warning CUDA toolkit not found — disabling CUDA_LA)
        override CUDA_LA :=
    endif
endif


# ---- 4d. OpenCL  (optional, independent of CUDA) ---------------------------
# OpenCL is an alternative to CUDA for GPU cofactorisation on AMD and other
# non-NVIDIA hardware.  It is enabled with WITH_OPENCL=1 and needs no CUDA
# toolkit.  For compatibility, BATCH_CUDA=1 on a machine without a CUDA
# toolkit also falls back to OpenCL.  The CUDA and OpenCL backends define the
# same gpu_* / device_* symbols, so they are mutually exclusive.
# (BATCH_CUDA / CUDA_POLY were already cleared in 4c if there is no toolkit,
# so these only fire when CUDA is really going to be used.)
ifdef WITH_OPENCL
    ifdef BATCH_CUDA
        $(error WITH_OPENCL and BATCH_CUDA are mutually exclusive)
    endif
    ifdef CUDA_POLY
        $(error WITH_OPENCL and CUDA_POLY cannot be combined: both define the same gpu_* symbols)
    endif
endif
ifdef _BATCH_CUDA_NO_TOOLKIT
    ifndef WITH_OPENCL
        WITH_OPENCL := 1
        _OCL_FALLBACK := 1
    endif
endif

ifdef WITH_OPENCL
ifdef OCL_PREFIX
    OCL_INCDIR ?= $(OCL_PREFIX)/include
    OCL_LIBDIR ?= $(OCL_PREFIX)/lib
endif
OCL_INCDIR ?= $(call find_dir,CL/cl.h,$(SYS_INC_PATHS))

# Check for the library as well as the header — on some systems (e.g. MinGW)
# the headers are installed without a matching ICD loader library.
ifeq ($(DETECTED_OS),Windows)
    _OCL_LIBNAMES := libOpenCL.a libOpenCL.dll.a OpenCL.lib
else
    _OCL_LIBNAMES := libOpenCL.so libOpenCL.a
endif

OCL_LIBDIR ?= $(firstword $(foreach l,$(_OCL_LIBNAMES),\
                  $(call find_dir,$(l),$(SYS_LIB_PATHS))))

_OCL_HEADER_FOUND := $(wildcard $(OCL_INCDIR)/CL/cl.h)
_OCL_LIB_FOUND    := $(if $(OCL_LIBDIR),$(firstword $(foreach l,$(_OCL_LIBNAMES),\
                         $(wildcard $(OCL_LIBDIR)/$(l)))))

ifneq (,$(_OCL_HEADER_FOUND))
ifneq (,$(_OCL_LIB_FOUND))
    HAVE_OPENCL := 1
    OCL_INC     := -I$(OCL_INCDIR)
    OCL_LPATH   := -L$(OCL_LIBDIR)
    OCL_LIBS    := -lOpenCL
else
    HAVE_OPENCL :=
    OCL_INC     :=
    OCL_LPATH   :=
    OCL_LIBS    :=
    $(info OpenCL: header found ($(OCL_INCDIR)) but no library — disabling. \
        Set OCL_PREFIX in config.mk if you have it installed.)
endif
else
    HAVE_OPENCL :=
    OCL_INC     :=
    OCL_LPATH   :=
    OCL_LIBS    :=
endif

# Requested but unusable: warn and turn the feature off.
ifeq (,$(HAVE_OPENCL))
    ifdef _OCL_FALLBACK
        $(warning neither a CUDA toolkit nor OpenCL found — disabling BATCH_CUDA)
    else
        $(warning OpenCL (CL/cl.h and libOpenCL) not found — disabling WITH_OPENCL. \
            Set OCL_PREFIX in config.mk if you have it installed.)
    endif
    override WITH_OPENCL :=
else
    ifdef _OCL_FALLBACK
        $(info BATCH_CUDA: no CUDA toolkit found, using the OpenCL backend)
    endif
endif
else
    # WITH_OPENCL not set — skip OpenCL entirely
    HAVE_OPENCL :=
    OCL_INC     :=
    OCL_LPATH   :=
    OCL_LIBS    :=
endif


# -----------------------------------------------------------------------------
# 5. CUDA SM (streaming multiprocessor / compute capability) version
#
#    SM controls the -arch sm_$(SM) flag passed to nvcc for .ptx compilation.
#
#    Precedence (first match wins — auto-detect is skipped if SM is already set):
#      1. SM=XY on the command line or in config.mk
#      2. A numeric value passed via BATCH_CUDA or CUDA_POLY (legacy behaviour)
#      3. Auto-detected from nvidia-smi (lowest capability across all cards,
#         so the .ptx runs correctly on every GPU in a multi-card system)
#      4. Hardcoded fallback of 80 (Ampere) with a warning
#
#    To override: set SM := 89 in config.mk, or  make SM=89
# -----------------------------------------------------------------------------

# Legacy: BATCH_CUDA=XY or CUDA_POLY=XY used to encode the SM value directly.
# Honour that for backward compatibility, but only if SM isn't already set.
ifndef SM
    ifdef BATCH_CUDA
        ifneq ($(BATCH_CUDA),1)
            SM         := $(BATCH_CUDA)
            BATCH_CUDA := 1
        endif
    endif
endif

ifndef SM
    ifdef CUDA_POLY
        ifneq ($(CUDA_POLY),1)
            SM        := $(CUDA_POLY)
            CUDA_POLY := 1
        endif
    endif
endif

# Normalize BATCH_CUDA / CUDA_POLY to plain 1 if they held a numeric SM value
# (which has already been captured into SM above).
ifneq (,$(BATCH_CUDA))
    BATCH_CUDA := 1
endif
ifneq (,$(CUDA_POLY))
    CUDA_POLY := 1
endif

# Auto-detect SM from nvidia-smi when CUDA is present and SM is still unset.
ifndef SM
    ifdef HAVE_CUDA_TOOLKIT
        # Query compute capability for every GPU, strip the dot (8.0 → 80),
        # sort numerically, and take the lowest value so the .ptx is
        # compatible with every card in the system.
_SMS_RAW := $(shell \
    if caps=$$(nvidia-smi --query-gpu=compute_cap \
        --format=csv,noheader 2>/dev/null); then \
        printf '%s\n' "$$caps" | \
        awk '/^[[:space:]]*[0-9]+\.[0-9]+[[:space:]]*$$/ { gsub(/[.[:space:]]/, ""); print }' | \
        sort -n; \
    fi)
		ifneq (,$(_SMS_RAW))
            SM := $(firstword $(_SMS_RAW))
            $(info CUDA: auto-detected SM=$(SM) \
                (lowest capability across $(words $(_SMS_RAW)) GPU(s): $(_SMS_RAW)))
        else
            SM := 80
            $(warning CUDA: nvidia-smi found no GPUs — falling back to SM=$(SM). \
                Set SM in config.mk if this is wrong.)
        endif
    else
        # CUDA toolkit not present; SM won't be used, but give it a value
        # so any $(SM) references in non-CUDA rules don't expand to empty.
        SM := 80
    endif
endif


# -----------------------------------------------------------------------------
# 6. BASE CFLAGS
# -----------------------------------------------------------------------------
# GCC 12+ strict aliasing is more aggressive than GCC 11 and triggers
# violations in the AVX2 sieve buffer casting code. 
CFLAGS := \
    -fno-common \
    -m64 \
	-g \
    -std=gnu11 \
    -fPIE \
    -DUSE_NFS \
    -D_FILE_OFFSET_BITS=64 \
    -D_LARGEFILE64_SOURCE \
	-DHAVE_CPU_HASHTABLE \
    -Wall \
    -Wconversion \
    -fno-strict-aliasing

# Todo: audit __m256i casts throughout siqs when using avx2 only.
ifeq ($(OS),Windows_NT)
    CFLAGS += -DULL_NO_UL -DBITS_PER_GMP_ULONG=32
endif

ifeq ($(IS_ARM),1)
    # -m64 is x86-only.  Plain char is unsigned on ARM Linux, but SIQS
    # (e.g. the gray-code sign arrays) and msieve assume signed char.
    CFLAGS := $(filter-out -m64,$(CFLAGS)) -fsigned-char
endif

VBITS ?= 64
CFLAGS += -DVBITS=$(VBITS)

# Include paths — project-internal
CFLAGS += \
    -I. \
    -Iinclude \
    -Iarith/limb \
    -Ims_include \
    -Itop/aprcl \
    -Itop/cmdParser \
    -Itop \
    -Ifactor/gmp-ecm \
    -Iytools \
    -Iysieve \
    -Iaprcl \
    -Ignfs \
    -Ignfs/poly \
    -Ignfs/poly/stage1 \
    -Ifactor/avx-ecm \
    -Ifactor/kmpqs \
    -Ifactor

# External dependency includes
CFLAGS += $(GMP_INC) $(ECM_INC) $(CUDA_INC) $(OCL_INC)


# -----------------------------------------------------------------------------
# 7. DEBUG / RELEASE FLAGS
# -----------------------------------------------------------------------------
ifeq ($(DEBUG),1)
    CFLAGS += -O0 -g -DDEBUG
else
    CFLAGS += -O2 -DNDEBUG -D_FILE_OFFSET_BITS=64 -fomit-frame-pointer
endif


# -----------------------------------------------------------------------------
# 8. PER-COMPILER FLAGS
# -----------------------------------------------------------------------------
ifeq ($(COMPILER_FAMILY),icc)
    CFLAGS += -qopt-report=5
    # ICC uses -L path for its own runtime headers (legacy icc on RHEL)
    CFLAGS += -L/usr/lib/gcc/x86_64-redhat-linux/4.4.4

else ifeq ($(COMPILER_FAMILY),clang)
    CFLAGS += \
        -Wno-unused-parameter \
        -Wno-padded \
        -Wno-declaration-after-statement
    ifeq ($(DEBUG),1)
        CFLAGS        += -fsanitize=address,undefined -fno-omit-frame-pointer
        LDFLAGS_EXTRA += -fsanitize=address,undefined
# don't use link time optimizations
#    else
#        CFLAGS        += -flto
#        LDFLAGS_EXTRA += -flto
    endif

else
    # GCC
	# newer gcc versions with -O2 turn on auto-vectorization features that 
	# interfere with and greatly slow down the hand-optimized vectorization
	# in yafu's SIQS.  Turn them off here.
    CFLAGS += -Wshadow -Wstrict-prototypes -fno-tree-loop-vectorize -fno-tree-slp-vectorize
    ifeq ($(DEBUG),1)
        # nothing extra
# don't use link time optimizations
#    else
#        CFLAGS        += -flto
#        LDFLAGS_EXTRA += -flto
    endif
    ifeq ($(DETECTED_OS),Windows)
        ifdef STATIC_WIN
            # Fully static binary — runs in PowerShell/cmd.exe with no DLLs needed.
            # Requires that GMP, ECM, zlib etc. were installed as static (.a) libs
            # (pacman -S mingw-w64-x86_64-gmp etc. includes both static and shared).
            LDFLAGS_EXTRA += -static -static-libgcc
            # MSYS2's gmp.h (6.3.0-3 and later) declares GMP functions dllimport
            # unless this is defined, which breaks linking against libgmp.a.
            CFLAGS        += -DGMP_STATICLIB
        else
            LDFLAGS_EXTRA += -static-libgcc
        endif
    endif
endif


# -----------------------------------------------------------------------------
# 9. ISA / MICRO-ARCHITECTURE FLAGS
#    Enabling a higher level automatically enables the levels below it.
# -----------------------------------------------------------------------------

# --- USE_NATIVE: auto-detect ISA from the build CPU --------------------------
#
# Queries the compiler for the preprocessor macros it defines when targeting
# the native CPU (-march=native -dM -E).  This approach works identically
# with gcc, clang, and icc — all three support -dM -E and emit the same
# __SSE4_1__, __AVX2__, __AVX512F__ etc. macro names.
#
# Individual USE_* flags already set by the user are NOT overridden, so
# explicit overrides like USE_AVX512=0 are still respected even with
# USE_NATIVE=1.
#
# -march=native is added to CFLAGS here.  The specific -march=<arch> flags
# in the individual ISA blocks below (e.g. -march=skylake-avx512) are skipped
# when USE_NATIVE is set to avoid overriding or conflicting with the native
# target — -march=native already covers everything they would enable.
# The feature-enablement flags (-mavx2, -msse4.1 etc.) are safe alongside
# -march=native and are kept.
# -----------------------------------------------------------------------------
ifdef USE_NATIVE
    ifeq ($(DETECTED_OS),Windows)
        $(error USE_NATIVE is not supported on Windows/MinGW builds. \
            -march=native does not reliably enable the expected ISA instructions \
            under MinGW, resulting in a binary that compiles but runs slowly or \
            incorrectly. Use explicit ISA flags instead — for example: \
            USE_AVX2=1 USE_BMI2=1, or USE_AVX512=1. \
            See 'make help' for the full list.)
    endif
    # Dump all preprocessor macros the compiler defines for the native CPU.
    # The 'echo |' idiom feeds an empty C source — portable across platforms.
    _NATIVE_DEFS := $(shell echo | $(CC) -march=native -dM -E -x c - 2>/dev/null)

    ifndef USE_SSE41
        ifneq (,$(findstring __SSE4_1__,$(_NATIVE_DEFS)))
            USE_SSE41 := 1
        endif
    endif
    ifndef USE_AVX2
        ifneq (,$(findstring __AVX2__,$(_NATIVE_DEFS)))
            USE_AVX2 := 1
        endif
    endif
    ifndef USE_BMI2
        ifneq (,$(findstring __BMI2__,$(_NATIVE_DEFS)))
            USE_BMI2 := 1
        endif
    endif
    ifndef USE_AVX512
        ifneq (,$(findstring __AVX512F__,$(_NATIVE_DEFS)))
            USE_AVX512 := 1
        endif
    endif
    ifndef USE_AVX512IFMA
        ifneq (,$(findstring __AVX512IFMA__,$(_NATIVE_DEFS)))
            USE_AVX512IFMA := 1
        endif
    endif
    ifndef USE_AVX512PF
        ifneq (,$(findstring __AVX512PF__,$(_NATIVE_DEFS)))
            USE_AVX512PF := 1
        endif
    endif

    $(info USE_NATIVE: SSE41=$(USE_SSE41) AVX2=$(USE_AVX2) BMI2=$(USE_BMI2) AVX512=$(USE_AVX512) AVX512IFMA=$(USE_AVX512IFMA) AVX512PF=$(USE_AVX512PF))

    CFLAGS += -march=native
endif


# --- Implication chain -------------------------------------------------------
#
#   USE_AVX512IFMA  →  USE_AVX512
#   USE_AVX512PF    →  USE_AVX512
#   USE_AVX512      →  USE_AVX2  →  USE_SSE41
#   USE_AVX512      →  USE_BMI2
#
# Backward-compatibility aliases: the old microarchitecture names still work
# but map to the new feature flags and print a deprecation notice.
# -----------------------------------------------------------------------------
ifdef ICELAKE
    $(info NOTE: ICELAKE is deprecated — use USE_AVX512IFMA=1 instead)
    USE_AVX512IFMA := 1
endif
ifdef SKYLAKEX
    $(info NOTE: SKYLAKEX is deprecated — use USE_AVX512=1 instead)
    USE_AVX512 := 1
endif
ifdef KNL
    $(info NOTE: KNL is deprecated — use USE_AVX512PF=1 (and SMALLINT=1 if needed) instead)
    USE_AVX512PF := 1
endif

# Propagate implications top-down
ifeq ($(USE_AVX512IFMA),1)
    USE_AVX512 := 1
endif
ifeq ($(USE_AVX512PF),1)
    USE_AVX512 := 1
endif
ifeq ($(USE_AVX512),1)
    USE_AVX2   := 1
    USE_BMI2   := 1
endif
ifeq ($(USE_BMI2),1)
    USE_AVX2   := 1
endif
ifeq ($(USE_AVX2),1)
    USE_SSE41  := 1
endif

# --- SSE 4.1 -----------------------------------------------------------------
ifeq ($(USE_SSE41),1)
    CFLAGS += -msse4.1 -DUSE_SSE41
endif

# --- AVX2 --------------------------------------------------------------------
ifeq ($(USE_AVX2),1)
    CFLAGS += -DUSE_AVX2
    ifeq ($(COMPILER_FAMILY),icc)
        ifndef USE_NATIVE
            CFLAGS += -march=core-avx2
        endif
    else
        CFLAGS += -mavx2
    endif
endif

# --- BMI / BMI2 --------------------------------------------------------------
ifeq ($(USE_BMI2),1)
    CFLAGS += -mbmi -mbmi2 -DUSE_BMI2
endif

# --- AVX-512 base (F + BW) ---------------------------------------------------
# Works on: Skylake-X, Cascade Lake, Ice Lake, Tiger Lake, Zen 4, and others.
# Use this flag for any CPU with AVX-512F/BW — not just Intel server parts.
ifeq ($(USE_AVX512),1)
    # New-style defines
    CFLAGS += -DUSE_AVX512F -DUSE_AVX512BW
    # Legacy defines retained for source compatibility during transition
    CFLAGS += -DSKYLAKEX
    ifndef USE_NATIVE
        # Skip -march=<arch> when USE_NATIVE is set: -march=native already
        # covers this and the specific arch could conflict with native target.
        ifeq ($(COMPILER_FAMILY),icc)
            CFLAGS += -march=core-avx512
        else
            CFLAGS += -march=skylake-avx512
        endif
    endif
endif

# --- AVX-512 IFMA (Ice Lake and later) ---------------------------------------
ifeq ($(USE_AVX512IFMA),1)
    # New-style define
    CFLAGS += -DUSE_AVX512IFMA
    # Legacy define retained for source compatibility during transition
    CFLAGS += -DIFMA
    ifndef USE_NATIVE
        CFLAGS += -march=icelake-client
    endif
endif

# --- AVX-512 PF (Xeon Phi / Knights Landing) ---------------------------------
ifeq ($(USE_AVX512PF),1)
    # New-style define
    CFLAGS += -DUSE_AVX512PF -DTARGET_KNL
    ifndef USE_NATIVE
        ifeq ($(COMPILER_FAMILY),icc)
            CFLAGS += -xMIC-AVX512
        else
            CFLAGS += -march=knl
        endif
    endif
endif


# -----------------------------------------------------------------------------
# 10. OPTIONAL FEATURE FLAGS
# -----------------------------------------------------------------------------
ifeq ($(OMP),1)
    CFLAGS += -fopenmp -DHAVE_OMP
endif

ifeq ($(ECM),1)
    CFLAGS += -DHAVE_GMP_ECM
endif

ifdef BATCH_CUDA
    CFLAGS += -DHAVE_CUDA_BATCH_FACTOR -DTOOLKIT_VERSION=$(TOOLKIT_VERSION)
    TOOLKIT_VERSION ?= 12
    CFLAGS += -DTOOLKIT_VERSION=$(TOOLKIT_VERSION)
endif

ifdef WITH_OPENCL
    CFLAGS += -DHAVE_OCL_BATCH_FACTOR
endif

ifdef CUDA_POLY
    CFLAGS += -DHAVE_CUDA_POLY -DTOOLKIT_VERSION=$(TOOLKIT_VERSION) -Icub
	CUDA_PTX_ARCH ?= compute_$(SM)
	CUB_ENGINE_ARCH ?= -gencode arch=compute_$(SM),code=sm_$(SM)
    ifeq ($(DETECTED_OS),Windows)
        CUDA_POLY_LIBS := "$(CUDA_LIBDIR)/cuda.lib"
    else
        CUDA_POLY_LIBS := -lcuda 
#-lcudart
# -L/usr/local/cuda-12.8/targets/x86_64-linux/lib/ -lcuda -lcudart_static
    endif
endif

ifdef CUDA_LA
    CFLAGS += -DHAVE_CUDA_LA
    CUB_ENGINE_ARCH ?= -gencode arch=compute_$(SM),code=sm_$(SM)
endif

ifeq ($(MPI),1)
    CFLAGS += -DHAVE_MPI
endif

ifeq ($(BOINC),1)
    BOINC_INC_DIR ?= .
    BOINC_LIB_DIR ?= .
    CFLAGS += -I$(BOINC_INC_DIR) -DHAVE_BOINC
endif

ifeq ($(CUDAAWARE),1)
    CFLAGS += -DHAVE_CUDAAWARE_MPI
endif

ifeq ($(SMALLINT),1)
    CFLAGS += -DSMALL_SIQS_INTERVALS
endif

ifeq ($(PROFILE),1)
    CFLAGS  += -pg -DPROFILING
    BINNAME := ${BINNAME:%=%_prof}
endif

ifeq ($(OPT_DEBUG),1)
    CFLAGS += -DOPT_DEBUG
endif

ifeq ($(TIMING),1)
    CFLAGS += -DQS_TIMING
endif

ifeq ($(FORCE_GENERIC),1)
    CFLAGS += -DFORCE_GENERIC
endif

ifeq ($(STATIC),1)
    CFLAGS += -static-intel -static
endif

# Append any user overrides from config.mk
CFLAGS += $(USER_CFLAGS)


# -----------------------------------------------------------------------------
# 11. LINKER FLAG ASSEMBLY
#
#    LIBS       — libraries linked into yafu and the demo binaries
#    MSIEVE_LIBS — libraries linked into msieve (slightly different set)
# -----------------------------------------------------------------------------

# Base library search paths
LIBS        := -L. $(GMP_LPATH) $(ECM_LPATH) $(CUDA_LPATH) $(OCL_LPATH)
MSIEVE_LIBS := -L. $(GMP_LPATH) $(ECM_LPATH)

# ECM
ifeq ($(ECM),1)
    ifneq (,$(HAVE_ECM_LIB))
        LIBS        += -lecm
        MSIEVE_LIBS += -lecm
    else
        $(warning ECM=1 set but libecm not found — linking without -lecm)
    endif
endif

# CUDA (batch cofactorisation)
ifdef BATCH_CUDA
    LIBS        += $(CUDA_LPATH) -lcuda -lcudart
    MSIEVE_LIBS += $(CUDA_LPATH) -lcuda -lcudart
endif

# CUDA (polynomial selection)
ifdef CUDA_POLY
	LIBS        += $(CUDA_LPATH) $(CUDA_POLY_LIBS)
    MSIEVE_LIBS += $(CUDA_POLY_LIBS)
endif

# OpenCL
ifneq (,$(HAVE_OPENCL))
    LIBS        += $(OCL_LPATH) $(OCL_LIBS)
    MSIEVE_LIBS += $(OCL_LPATH) $(OCL_LIBS)
endif

# MPI / BOINC / zlib
ifeq ($(BOINC),1)
    MSIEVE_LIBS += -L$(BOINC_LIB_DIR) -lboinc_api -lboinc
endif

ifeq ($(NO_ZLIB),1)
    CFLAGS += -DNO_ZLIB
else
    MSIEVE_LIBS += -lz
endif

# GMP, math, threading
LIBS        += -lgmp -lpthread -lm
MSIEVE_LIBS += -lgmp -lm -lpthread

# Static Windows build needs extra libs that are normally pulled in implicitly
# by the shared runtime, plus winpthread for the static pthreads implementation.
ifeq ($(DETECTED_OS),Windows)
    ifdef STATIC_WIN
        LIBS        += -lwinpthread -lws2_32 -lssp
        MSIEVE_LIBS += -lwinpthread -lws2_32 -lssp
    endif
endif

# dl (not needed on MinGW or Windows)
ifneq ($(MINGW),1)
    ifneq ($(DETECTED_OS),Windows)
        LIBS        += -ldl
        MSIEVE_LIBS += -ldl
    endif
endif

# Static extras
ifeq ($(STATIC),1)
    LIBS += -L/usr/lib/x86_64-redhat-linux6E/lib64/ -lpthread -lm
endif

# ICC: SVML
ifeq ($(COMPILER_FAMILY),icc)
    LIBS        += -lsvml
    MSIEVE_LIBS += -lsvml
endif

LIBS        += $(USER_LDFLAGS) $(LDFLAGS_EXTRA)
MSIEVE_LIBS += $(LDFLAGS_EXTRA)


# =============================================================================
# SOURCE FILE LISTS
# =============================================================================

OBJ_EXT := .o

# -----------------------------------------------------------------------------
# 12. MSIEVE / YAFU shared sources
# -----------------------------------------------------------------------------
MSIEVE_YAFU_SRCS = \
    factor/qs/msieve/sqrt.c \
    factor/qs/msieve/gf2.c

MSIEVE_YAFU_OBJS = $(MSIEVE_YAFU_SRCS:.c=$(OBJ_EXT))


# -----------------------------------------------------------------------------
# 13. YAFU top-level sources
# -----------------------------------------------------------------------------
YAFU_SRCS = \
    top/driver.c \
    top/sigill.c \
    top/test.c \
    factor/tune.c \
    factor/autofactor.c \
    factor/bayes_sim.c \
	factor/brilliant.c \
    top/cmdParser/cmdOptions.c \
    top/cmdParser/calc.c


# -----------------------------------------------------------------------------
# 14. COMMON (shared across yafu targets)
# -----------------------------------------------------------------------------
COMMON_SRCS = \
    factor/batch_factor.c \
    factor/gmp-ecm/ecm_prob.c \
    factor/ecm_bayes.c \
    factor/factor_common.c \
    factor/rho.c \
    factor/vecrho.c \
    arith/vecmont/vecarith52_tmpl.c \
    factor/squfof.c \
    factor/trialdiv.c \
    arith/arith.c \
    arith/monty.c \
    arith/limb/limb1.c \
    arith/limb/limb2.c \
    arith/fftmul.c \
    top/aprcl/tinyprp.c \
    factor/gmp-ecm/tinyecm.c \
    factor/gmp-ecm/micropm1.c \
    factor/gmp-ecm/microecm.c \
    factor/gmp-ecm/microecm_edw.c \
    factor/gmp-ecm/microecm_edw_x4.c \
    factor/gmp-ecm/tinyecm_edw.c \
    factor/gmp-ecm/tinyrho.c \
    ytools/threadpool.c \
    ytools/ytools.c \
    ysieve/presieve.c \
    ysieve/count.c \
    ysieve/offsets.c \
    ysieve/primes.c \
    ysieve/roots.c \
    ysieve/linesieve.c \
    ysieve/soe.c \
    ysieve/tiny.c \
    ysieve/worker.c \
    ysieve/soe_util.c \
    ysieve/wrapper.c \
    top/aprcl/mpz_aprcl.c \
    factor/gpu_cofactorization.c \
    factor/kmpqs/kmpqs.c \
    factor/kmpqs/kmpqs1.c \
    factor/kmpqs/kmpqs3.c \
	common/vec_bitonic_sort.c

COMMON_BATCH_GPU_SRCS = \
    factor/cuda_tinyecm.cu \
    factor/cuda_intrinsics.h

# OpenCL batch cofactorisation backend.  Its kernels (factor/opencl_*.cl) are
# compiled by the OpenCL runtime at run time, so only host code is built here.
ifdef WITH_OPENCL
COMMON_SRCS += \
    factor/gpu_cofactorization_cl.c \
    common/ocl_xface.c
endif


# -----------------------------------------------------------------------------
# 15. ECM sources
# -----------------------------------------------------------------------------
ECM_SRCS = \
    factor/gmp-ecm/ecm.c \
    factor/gmp-ecm/pp1.c \
    factor/gmp-ecm/pm1.c \
    factor/avx-ecm/avxecm.c \
    factor/avx-ecm/avxppm1.c \
    factor/avx-ecm/avx_ecm_main.c \
    factor/avx-ecm/vec_common.c \
    factor/avx-ecm/vecarith.c \
    factor/avx-ecm/vecarith52.c \
    factor/avx-ecm/vecarith52_special.c \
    factor/avx-ecm/vecarith52_common.c \
    factor/avx-ecm/avxecm_rns.c \
    factor/avx-ecm/vecarith52_avx2.c \
    arith/rns/rns_ref.c \
    arith/rns/rns_avx512.c \
    arith/rns/rns_yao_ref.c \
    arith/rns/rns_yao_avx512.c \
    arith/rns/rns_yaob_avx512.c \
    arith/rns/rns_yaob_avx2.c \
    arith/vecpoly/vp_setup.c \
    arith/vecpoly/vp_kern.c \
    arith/vecpoly/vp_poly.c \
    factor/avx-ecm/avxecm_stage2fft.c \
    factor/avx-ecm/avxppm1_stage2fft.c \
    factor/avx-ecm/avxecm_stage2eds.c \
    factor/avx-ecm/avxecm_edwards.c

# FP-emulated vector kernels: the AVX2 versions switch MXCSR to round toward
# zero around each call, so the compiler must keep the FP ops in order
# (-frounding-math), and they need FMA, which -mavx2 alone does not enable.
# Only these objects get -mfma: elsewhere it would let gcc contract other
# floating-point code and change its results.
FP_KERNEL_OBJS = arith/vecmont/vecarith52_tmpl$(OBJ_EXT) arith/rns/rns_yaob_avx2$(OBJ_EXT) \
    arith/vecpoly/vp_kern$(OBJ_EXT)
$(FP_KERNEL_OBJS): CFLAGS += -frounding-math
ifeq ($(USE_AVX2),1)
$(FP_KERNEL_OBJS): CFLAGS += -mfma
endif
# The Edwards micro/tinyecm AVX2 files use FMA with the default rounding
# (no MXCSR change), so they need -mfma only.
EDW_X4_OBJS = factor/gmp-ecm/microecm_edw_x4$(OBJ_EXT)
ifeq ($(USE_AVX2),1)
$(EDW_X4_OBJS): CFLAGS += -mfma
endif


# -----------------------------------------------------------------------------
# 16. SIQS sources  (base + ISA-specific additions)
# -----------------------------------------------------------------------------
YAFU_SIQS_SRCS = \
    factor/qs/filter.c \
    factor/qs/tdiv.c \
    factor/qs/tdiv_small.c \
    factor/qs/tdiv_large.c \
    factor/qs/tdiv_scan.c \
    factor/qs/direct_sieve.c \
    factor/qs/direct_sieve_avx2.c \
    factor/qs/direct_sieve_avx512.c \
    factor/qs/direct_sieve_sse41.c \
    factor/qs/direct_sieve_neon.c \
    factor/qs/med_sieve_32k_neon.c \
    factor/qs/update_poly_roots_32k_neon.c \
    factor/qs/large_sieve.c \
    factor/qs/new_poly.c \
    factor/qs/siqs_test.c \
    factor/qs/siqs_aux.c \
    factor/qs/siqs_params.c \
    factor/qs/smallmpqs.c \
    factor/qs/SIQS.c \
    factor/qs/hittmeir_siqs.c \
    factor/qs/med_sieve_32k.c \
    factor/qs/poly_roots_32k.c \
    factor/qs/cofactorize_siqs.c

ifeq ($(USE_SSE41),1)
    YAFU_SIQS_SRCS += \
        factor/qs/update_poly_roots_32k_sse4.1.c \
        factor/qs/med_sieve_32k_sse4.1.c
endif

ifeq ($(USE_AVX2),1)
    YAFU_SIQS_SRCS += \
        factor/qs/update_poly_roots_32k_avx2.c \
        factor/qs/med_sieve_32k_avx2.c \
        factor/qs/tdiv_resieve_32k_avx2.c \
        factor/qs/tdiv_med_32k_avx2.c
endif

ifeq ($(USE_AVX512),1)
    YAFU_SIQS_SRCS += factor/qs/update_poly_roots_32k_knl.c
endif

# Always-included generic SIQS files (appended after any ISA variants)
YAFU_SIQS_SRCS += \
    factor/qs/update_poly_roots_32k.c \
    factor/qs/tdiv_med_32k.c \
    factor/qs/tdiv_resieve_32k.c


# -----------------------------------------------------------------------------
# 17. Demo binary sources
# -----------------------------------------------------------------------------
SIQS_BIN_SRCS = \
    factor/qs/qs_demo/siqs_demo.c \
    factor/qs/qs_demo/cmdOptions.c \
    factor/qs/qs_demo/calc.c

ECM_BIN_SRCS = \
    factor/ecm_demo/ecm_demo.c \
    factor/ecm_demo/cmdOptions.c \
    factor/ecm_demo/calc.c


# -----------------------------------------------------------------------------
# 18. NFS sources
# -----------------------------------------------------------------------------
YAFU_NFS_SRCS = \
    arith/lll.c \
    factor/nfs/nfs_sieving.c \
    factor/nfs/nfs_poly.c \
    factor/nfs/nfs_postproc.c \
    factor/nfs/nfs_filemanip.c \
    factor/nfs/nfs_threading.c \
    factor/nfs/snfs.c \
    factor/nfs/snfs_aurif.c \
    factor/nfs/snfs_brent.c \
    factor/nfs/snfs_xyyxf.c \
    factor/nfs/snfs_fibluc.c \
    factor/nfs/snfs_direct.c \
    factor/nfs/nfs.c

ifdef BATCH_CUDA
    YAFU_NFS_SRCS += common/cuda_xface.c
endif

NFS_SRCS = \
    gnfs/poly/poly.c \
    gnfs/poly/poly_param.c \
    gnfs/poly/poly_skew.c \
	gnfs/poly/poly_stats.c \
    gnfs/poly/polyutil.c \
    gnfs/poly/root_score.c \
    gnfs/poly/size_score.c \
	gnfs/poly/stage1/stage1_sieve_cpu_hashtable.c \
	gnfs/poly/stage1/stage1_sieve_cpu.c \
	gnfs/poly/stage1/stage1_engine.c \
    gnfs/poly/stage1/stage1.c \
    gnfs/poly/stage1/stage1_roots.c \
    gnfs/poly/stage2/optimize.c \
    gnfs/poly/stage2/optimize_deg6.c \
    gnfs/poly/stage2/root_sieve.c \
    gnfs/poly/stage2/root_sieve_deg45_x.c \
    gnfs/poly/stage2/root_sieve_deg5_xy.c \
    gnfs/poly/stage2/root_sieve_deg6_x.c \
    gnfs/poly/stage2/root_sieve_deg6_xy.c \
    gnfs/poly/stage2/root_sieve_deg6_xyz.c \
    gnfs/poly/stage2/root_sieve_line.c \
    gnfs/poly/stage2/root_sieve_util.c \
    gnfs/poly/stage2/stage2.c \
    gnfs/filter/duplicate.c \
    gnfs/filter/filter.c \
    gnfs/filter/singleton.c \
    gnfs/sieve/sieve_line.c \
    gnfs/sieve/sieve_util.c \
    gnfs/sqrt/sqrt.c \
    gnfs/sqrt/sqrt_a.c \
    gnfs/fb.c \
    gnfs/ffpoly.c \
    gnfs/gf2.c \
    gnfs/gnfs.c \
    gnfs/relation.c

NFS_GPU_SRCS  = gnfs/poly/stage1/stage1_sieve_gpu.c
NFS_NOGPU_SRCS = 
#gnfs/poly/stage1/stage1_sieve_cpu.c

ifeq ($(CUDA_POLY),1)
    NFS_SRCS += $(NFS_GPU_SRCS)
else
    NFS_SRCS += $(NFS_NOGPU_SRCS)
endif


# -----------------------------------------------------------------------------
# 19. Msieve common sources
# -----------------------------------------------------------------------------
MSIEVE_COMMON_SRCS = \
    common/filter/clique.c \
    common/filter/filter.c \
    common/filter/merge.c \
    common/filter/merge_post.c \
    common/filter/merge_pre.c \
    common/filter/merge_util.c \
    common/filter/singleton.c \
    common/lanczos/lanczos.c \
    common/lanczos/lanczos_io.c \
    common/lanczos/lanczos_matmul.c \
    common/lanczos/lanczos_pre.c \
    common/lanczos/matmul_util.c \
    common/smallfact/gmp_ecm.c \
    common/smallfact/smallfact.c \
    common/smallfact/squfof.c \
    common/smallfact/tinyqs.c \
    common/cuda_xface.c \
    common/cuda_xface_la.c \
    common/dickman.c \
    common/driver.c \
    common/expr_eval.c \
    common/hashtable.c \
    common/integrate.c \
    common/minimize.c \
    common/minimize_global.c \
    common/mp.c \
    common/ms_batch_factor.c \
    common/polyroot.c \
    common/prime_delta.c \
    common/prime_sieve.c \
    common/savefile.c \
    common/strtoll.c \
    common/thread.c \
    common/util.c \
    aprcl/mpz_aprcl32.c
	
ifeq ($(OS),Windows_NT)
	MSIEVE_COMMON_SRCS += common/mpz-ull.c
endif

COMMON_GPU_SRCS = \
    common/lanczos/gpu/lanczos_matmul_gpu.c \
    common/lanczos/gpu/lanczos_vv.c

COMMON_NOGPU_SRCS = \
    common/lanczos/cpu/lanczos_matmul0.c \
    common/lanczos/cpu/lanczos_matmul1.c \
    common/lanczos/cpu/lanczos_matmul2.c \
    common/lanczos/cpu/lanczos_vv.c

ifdef CUDA_LA
    MSIEVE_COMMON_SRCS += $(COMMON_GPU_SRCS)
else
    MSIEVE_COMMON_SRCS += $(COMMON_NOGPU_SRCS)
endif


# -----------------------------------------------------------------------------
# 20. QS sources  (msieve's quadratic sieve)
# -----------------------------------------------------------------------------
QS_SRCS = \
    mpqs/gf2.c \
    mpqs/mpqs.c \
    mpqs/poly.c \
    mpqs/relation.c \
    mpqs/sieve.c \
    mpqs/sieve_core.c \
    mpqs/sqrt.c


# -----------------------------------------------------------------------------
# 21. OBJECT LISTS
# -----------------------------------------------------------------------------
YAFU_OBJS         = $(YAFU_SRCS:.c=$(OBJ_EXT))
YAFU_SIQS_OBJS    = $(YAFU_SIQS_SRCS:.c=$(OBJ_EXT))
YAFU_ECM_OBJS     = $(ECM_SRCS:.c=$(OBJ_EXT))
YAFU_COMMON_OBJS  = $(COMMON_SRCS:.c=$(OBJ_EXT))
YAFU_NFS_OBJS     = $(YAFU_NFS_SRCS:.c=$(OBJ_EXT))
SIQS_BIN_OBJS     = $(SIQS_BIN_SRCS:.c=$(OBJ_EXT))
ECM_BIN_OBJS      = $(ECM_BIN_SRCS:.c=$(OBJ_EXT))
MSIEVE_COMMON_OBJS = $(MSIEVE_COMMON_SRCS:.c=$(OBJ_EXT))
NFS_OBJS          = $(NFS_SRCS:.c=.no)
NFS_GPU_OBJS      = $(NFS_GPU_SRCS:.c=.no)
NFS_NOGPU_OBJS    = $(NFS_NOGPU_SRCS:.c=.no)
QS_OBJS = \
    mpqs/gf2.qo \
    mpqs/mpqs.qo \
    mpqs/poly.qo \
    mpqs/relation.qo \
    mpqs/sieve.qo \
    mpqs/sqrt.qo \
    mpqs/sieve_core_generic_32k.qo \
    mpqs/sieve_core_generic_64k.qo

DEPS_DIR      := .deps
ALL_OBJS      := $(YAFU_OBJS) $(YAFU_SIQS_OBJS) $(YAFU_ECM_OBJS) \
                 $(YAFU_COMMON_OBJS) $(YAFU_NFS_OBJS) \
                 $(MSIEVE_YAFU_OBJS) $(MSIEVE_COMMON_OBJS) \
                 $(SIQS_BIN_OBJS) $(ECM_BIN_OBJS)

# All compiled objects across all extensions — used to derive the full set
# of .deps subdirectories that need to exist before compilation starts.
ALL_COMPILED  := $(ALL_OBJS) $(QS_OBJS) $(NFS_OBJS)

# Mirror the source tree under .deps/ for every compiled object.
# .o → .deps/path/to/file.d
# .qo → .deps/path/to/file.d  (strip the q, keep the path)
# .no → .deps/path/to/file.d  (strip the n, keep the path)
ALL_DEPS      := $(patsubst %.o,$(DEPS_DIR)/%.d,\
                 $(patsubst %.qo,$(DEPS_DIR)/%.d,\
                 $(patsubst %.no,$(DEPS_DIR)/%.d,$(ALL_COMPILED))))
DEPS_SUBDIRS  := $(sort $(dir $(ALL_DEPS)))

# GPU / PTX objects
GPU_OBJS :=
ifdef CUDA_LA
    GPU_OBJS += lanczos_kernel.ptx cub/spmv_engine.so
endif
ifeq ($(CUDA_POLY),1)
    GPU_OBJS += stage1_core.ptx cub/built
endif
ifdef BATCH_CUDA
    BATCH_GPU_OBJS := cuda_ecm$(SM).ptx
else
    BATCH_GPU_OBJS :=
endif


# =============================================================================
# BUILD RULES
# =============================================================================

# -----------------------------------------------------------------------------
# 22. PHONY TARGETS
# -----------------------------------------------------------------------------
.PHONY: all yafu msieve siqs ecm ecmprob lasieve lasieve-clean clean info help _dep_status

# -----------------------------------------------------------------------------
# 23. DEFAULT GOAL
# -----------------------------------------------------------------------------
all: yafu msieve siqs ecm

# -----------------------------------------------------------------------------
# 24. DEPENDENCY STATUS  (printed at the start of every real build)
# -----------------------------------------------------------------------------
_dep_status:
	@echo "--- Dependency status -----------------------------------------------"
	@echo "  GMP     : found ($(GMP_INCDIR))"
	@echo "  GMP-ECM : $(if $(HAVE_ECM_LIB),found ($(ECM_INCDIR)),DISABLED — ecm.h not found; set ECM_PREFIX in config.mk)"
	@echo "  CUDA    : $(if $(HAVE_CUDA_TOOLKIT),found ($(CUDA_INCDIR)),DISABLED — cuda.h not found; set CUDA_PREFIX in config.mk)"
	@echo "  OpenCL  : $(if $(HAVE_OPENCL),found ($(OCL_INCDIR)),DISABLED — CL/cl.h not found; set OCL_PREFIX in config.mk)"
	@echo "---------------------------------------------------------------------"

# Create .deps subdirectory tree (order-only — never triggers a rebuild)
$(DEPS_SUBDIRS):
	$(MKDIR) $@


# -----------------------------------------------------------------------------
# 25. LINK TARGETS
# -----------------------------------------------------------------------------

# The link targets depend on the archive rules (section 25a) instead of
# re-archiving inline: with make -j, several targets rewriting the same .a at
# once raced and broke the ecm_demo / siqs_demo links.
yafu: _dep_status $(YAFU_OBJS) libysiqs.a libyecm.a libynfs.a libmsieve.a $(GPU_OBJS)
	$(CC) $(CFLAGS) $(YAFU_OBJS) -o yafu$(EXE_EXT) \
	    -lysiqs -lyecm -lynfs -lmsieve $(LIBS)

msieve: _dep_status libmsieve.a $(GPU_OBJS)
	$(CC) $(CFLAGS) demo.c -o msieve$(EXE_EXT) \
	    libmsieve.a $(MSIEVE_LIBS)

siqs: _dep_status $(SIQS_BIN_OBJS) libysiqs.a libmsieve.a
	$(CC) $(CFLAGS) $(SIQS_BIN_OBJS) -o siqs_demo$(EXE_EXT) -lysiqs -lmsieve $(LIBS)

ecm: _dep_status $(ECM_BIN_OBJS) libyecm.a
	$(CC) $(CFLAGS) $(ECM_BIN_OBJS) -o ecm_demo$(EXE_EXT) -lyecm $(LIBS)

# t-level / missed-factor calculator (tools/ecmprob.c).  Linked like ecm_demo
# so AVX-ECM's FFT stage 2 is planned by avxecm_s2fft_plan with this build's
# ISA cost model (ecm_prob.o is in libyecm.a too).  Without USE_AVX2 /
# USE_AVX512 the planner isn't built and ecmprob uses a fixed B2.
ecmprob: _dep_status tools/ecmprob.c include/ecm_prob.h libyecm.a
	$(CC) $(CFLAGS) tools/ecmprob.c -o ecmprob$(EXE_EXT) -lyecm $(LIBS)


# -----------------------------------------------------------------------------
# 25a. TEST SUITE  (testkit + layered module tests)
#
#   make test        build and link the test binary (yafu_test)
#   make test-run    build it, then run the full suite
#   make test-clean  remove test artefacts only
#
# The test objects compile with the same $(CFLAGS) as the library, so they
# resolve the same project headers (mp_platform.h, arith.h, monty.h, the aprcl
# headers, gmp.h); the extra -I$(TEST_DIR) lets the layer files find the
# framework headers testkit.h / test_data.h.
#
# Layer 1 exercises the arithmetic / number-theory kernels, which live in
# COMMON_SRCS (arith.c, monty.c, top/aprcl/{mpz_aprcl,tinyprp}.c, ysieve/*).
# We bundle YAFU_COMMON_OBJS into a static archive and let the linker pull only
# the members the tests actually reference, so the other COMMON objects
# (factor_common, microecm, gpu_cofactorization, ...) and their SIQS/NFS/CUDA
# dependencies are never dragged into the test binary.
#
# The one- and two-limb kernels (mulmod128, spModExp, ...) live in the
# standalone library arith/limb (limb1.c / limb2.c), which is part of
# COMMON_SRCS, so they resolve from the same archive.
# -----------------------------------------------------------------------------
.PHONY: test test-run test-clean

TEST_DIR  := test
TEST_SRCS := \
    $(TEST_DIR)/testkit.c \
    $(TEST_DIR)/test_data.c \
    $(TEST_DIR)/test_main.c \
    $(TEST_DIR)/layer0/test_mp_arith.c \
    $(TEST_DIR)/layer0/test_mp_bitscan.c \
    $(TEST_DIR)/layer0/test_limb_inline.c \
    $(TEST_DIR)/layer1/test_limb.c \
    $(TEST_DIR)/layer1/test_sp_arith.c \
    $(TEST_DIR)/layer1/test_modular.c \
    $(TEST_DIR)/layer1/test_primality.c \
    $(TEST_DIR)/layer1/test_sieve.c \
    $(TEST_DIR)/layer2/test_ecm.c
# OpenCL kernel tests: need the OpenCL backend (make WITH_OPENCL=1 test)
ifdef WITH_OPENCL
TEST_SRCS += $(TEST_DIR)/layer2/test_ocl_ecm.c
endif
TEST_OBJS := $(TEST_SRCS:.c=$(OBJ_EXT))
TEST_BIN  := yafu_test$(EXE_EXT)

# YAFU objects the layered tests link against (overridable).
TEST_KERNEL_OBJS ?= $(YAFU_COMMON_OBJS)

# Dedicated compile rule: more specific than the generic %.o rule, so it wins
# for test sources.  Adds -I$(TEST_DIR) and a coarse header dependency; stays
# out of the .deps/ machinery.
$(TEST_DIR)/%.o: $(TEST_DIR)/%.c $(TEST_DIR)/testkit.h $(TEST_DIR)/test_data.h \
                 arith/limb/mp_platform.h arith/limb/limb1.h arith/limb/limb2.h
	$(CC) $(CFLAGS) -I$(TEST_DIR) -c -o $@ $<

libyafu_common.a: $(TEST_KERNEL_OBJS)
	rm -f $@
	ar r  $@ $(TEST_KERNEL_OBJS)
	ranlib $@

test: _dep_status $(TEST_OBJS) libyafu_common.a
	$(CC) $(CFLAGS) $(TEST_OBJS) -o $(TEST_BIN) libyafu_common.a $(LIBS)
	@echo "built $(TEST_BIN) — run it:  ./$(TEST_BIN)   (try --list, --bench, --help)"

test-run: test
	./$(TEST_BIN)

test-clean:
	$(RM_RF) $(TEST_OBJS) libyafu_common.a $(TEST_BIN) 0TEST_FULL_BIN)


# -----------------------------------------------------------------------------
# 25b. TEST SUITE -- Layer 3 (individual big-int routines: SIQS, ...)
#
#   make test-full       build+link Layers 0-3 (adds the factoring archives)
#   make test-full-run   build and run it
#
# Unlike Layers 0-2, these call into the full factoring library (SIQS/ECM/NFS/
# msieve), so we link the same four archives yafu itself uses -- but with the
# test's own main(), so none of YAFU_OBJS (driver.o/calc.o) is needed. Test
# sources are compiled straight into the link with -DTK_WITH_LAYER3 (not the
# shared %.o objects), so the Layer-3 build never collides with the lean
# `make test` objects.
# -----------------------------------------------------------------------------
.PHONY: test-full test-full-run

TEST_L3_SRCS  := $(TEST_DIR)/layer3/test_siqs.c \
                 $(TEST_DIR)/layer3/test_snfs.c \
                 $(TEST_DIR)/layer2/test_vecfact.c
TEST_FULL_BIN := yafu_test_full$(EXE_EXT)
TEST_ARCHIVES := libysiqs.a libyecm.a libynfs.a libmsieve.a

# Archive rules, shared by the yafu / msieve / siqs / ecm link targets and
# test-full.
libysiqs.a: $(YAFU_SIQS_OBJS) $(YAFU_COMMON_OBJS) $(MSIEVE_YAFU_OBJS)
	rm -f $@
	ar r  $@ $(YAFU_SIQS_OBJS) $(YAFU_COMMON_OBJS) $(MSIEVE_YAFU_OBJS)
	ranlib $@
libyecm.a: $(YAFU_ECM_OBJS) $(YAFU_COMMON_OBJS)
	rm -f $@
	ar r  $@ $(YAFU_ECM_OBJS) $(YAFU_COMMON_OBJS)
	ranlib $@
libynfs.a: $(YAFU_NFS_OBJS) $(YAFU_COMMON_OBJS) $(BATCH_GPU_OBJS)
	rm -f $@
	ar r  $@ $(YAFU_NFS_OBJS) $(YAFU_COMMON_OBJS) $(BATCH_GPU_OBJS)
	ranlib $@
libmsieve.a: $(MSIEVE_COMMON_OBJS) $(QS_OBJS) $(NFS_OBJS)
	rm -f $@
	ar r  $@ $(MSIEVE_COMMON_OBJS) $(QS_OBJS) $(NFS_OBJS)
	ranlib $@

test-full: _dep_status $(TEST_ARCHIVES)
	$(CC) $(CFLAGS) -DTK_WITH_LAYER3 -I$(TEST_DIR) \
	    $(TEST_SRCS) $(TEST_L3_SRCS) -o $(TEST_FULL_BIN) \
	    $(TEST_ARCHIVES) $(LIBS)
	@echo "built $(TEST_FULL_BIN) -- Layers 0-3 (incl. SIQS integration)"

test-full-run: test-full
	./$(TEST_FULL_BIN)


# -----------------------------------------------------------------------------
# 25c. kmpqs bench -- benchmark/validation driver for factor/kmpqs
#
#   make kmpqs-bench     builds kmpqs_bench (plain) and kmpqs_bench_stat
#                        (with lasieve's counters, for tools/kmpqs_compare.sh)
# -----------------------------------------------------------------------------
.PHONY: kmpqs-bench

# lasieve's code mixes integer widths freely; keep -Wconversion noise out
KMPQS_WFLAGS := -Wno-conversion -Wno-sign-conversion -Wno-misleading-indentation \
                -Wno-unused-variable -Wno-unused-but-set-variable -Wno-shadow
factor/kmpqs/%.o: CFLAGS += $(KMPQS_WFLAGS)

KMPQS_SRCS       := factor/kmpqs/kmpqs.c factor/kmpqs/kmpqs1.c factor/kmpqs/kmpqs3.c
KMPQS_BENCH_DEPS := factor/kmpqs/kmpqs_bench.c top/aprcl/tinyprp.c arith/monty.c \
                    arith/limb/limb1.c arith/limb/limb2.c ytools/ytools.c

kmpqs-bench: _dep_status
	$(CC) $(CFLAGS) $(KMPQS_WFLAGS) $(KMPQS_SRCS) $(KMPQS_BENCH_DEPS) -o kmpqs_bench$(EXE_EXT) $(LIBS)
	$(CC) $(CFLAGS) $(KMPQS_WFLAGS) -DMPQS_STAT -DMPQS3_STAT $(KMPQS_SRCS) $(KMPQS_BENCH_DEPS) \
	    -o kmpqs_bench_stat$(EXE_EXT) $(LIBS)


# -----------------------------------------------------------------------------
# lasieve — NFS sieve binaries (factor/lasieve5_64)
#
# Built separately from the main yafu targets since the sieve programs are
# standalone binaries invoked at runtime, not linked into yafu.
#
# USE_AVX512=1 in config.mk or on the command line enables AVX-512 sieve
# paths automatically (maps to AVX512_ALL=1 in the sub-make).
#
# The built libraries land in factor/lasieve5_64/asm/ alongside the sources.
# yafu.ini's ggnfs_dir should point there (or to wherever you copy them).
# -----------------------------------------------------------------------------
LASIEVE_DIR  := factor/lasieve5_64
LASIEVE_VARS := \
    CC=$(CC) \
    GMP_INCDIR=$(GMP_INCDIR) \
    GMP_LIBDIR=$(GMP_LIBDIR) \
    DETECTED_OS=$(DETECTED_OS) \
    $(if $(DEBUG),DEBUG=$(DEBUG)) \
    $(if $(USE_AVX512),AVX512_ALL=1)

lasieve: _dep_status
	$(MAKE) -C $(LASIEVE_DIR) alle $(LASIEVE_VARS)

lasieve-clean:
	$(MAKE) -C $(LASIEVE_DIR) clean


# -----------------------------------------------------------------------------
# 26. COMPILE RULES
# -----------------------------------------------------------------------------

# Build the SIGILL handler for the x86-64 baseline even when the rest of YAFU
# is compiled with optional SIMD extensions enabled.
ifneq (,$(findstring x86_64,$(DETECTED_ARCH)))
top/sigill.o: top/sigill.c | $(DEPS_SUBDIRS)
ifeq ($(COMPILER_FAMILY),icc)
	$(CC) $(CFLAGS) -xSSE2 -MMD -MP -MF $(DEPS_DIR)/top/sigill.d -c -o $@ $<
else
	$(CC) $(CFLAGS) -march=x86-64 -mtune=generic \
	    -mno-sse3 -mno-ssse3 -mno-sse4.1 -mno-sse4.2 \
	    -mno-avx -mno-avx2 -mno-bmi -mno-bmi2 \
	    -mno-avx512f -mno-avx512bw \
	    -MMD -MP -MF $(DEPS_DIR)/top/sigill.d -c -o $@ $<
endif
endif

# Standard .c → .o
# -MF redirects the dependency file into .deps/, mirroring the source tree.
%.o: %.c | $(DEPS_SUBDIRS)
	$(CC) $(CFLAGS) -MMD -MP -MF $(DEPS_DIR)/$*.d -c -o $@ $<

# QS objects (.qo) — also get dependency files now
mpqs/sieve_core_generic_32k.qo: mpqs/sieve_core.c | $(DEPS_SUBDIRS)
	$(CC) $(CFLAGS) -DBLOCK_KB=32 -DHAS_SSE2 \
	    -DROUTINE_NAME=qs_core_sieve_generic_32k \
	    -MMD -MP -MF $(DEPS_DIR)/mpqs/sieve_core_generic_32k.d \
	    -c -o $@ $<

mpqs/sieve_core_generic_64k.qo: mpqs/sieve_core.c | $(DEPS_SUBDIRS)
	$(CC) $(CFLAGS) -DBLOCK_KB=64 -DHAS_SSE2 \
	    -DROUTINE_NAME=qs_core_sieve_generic_64k \
	    -MMD -MP -MF $(DEPS_DIR)/mpqs/sieve_core_generic_64k.d \
	    -c -o $@ $<

%.qo: %.c | $(DEPS_SUBDIRS)
	$(CC) $(CFLAGS) -MMD -MP -MF $(DEPS_DIR)/$*.d -c -o $@ $<

# NFS objects (.no) — add -Ignfs for NFS-internal includes
%.no: %.c | $(DEPS_SUBDIRS)
	$(CC) $(CFLAGS) -Ignfs -MMD -MP -MF $(DEPS_DIR)/$*.d -c -o $@ $<

# GPU / PTX rules
stage1_core.ptx: gnfs/poly/stage1/stage1_core_gpu/stage1_core.cu $(NFS_GPU_HDR)
	$(NVCC) -arch $(CUDA_PTX_ARCH) -ptx -I. -Icub -Ignfs -Ignfs/poly/stage1 -o $@ $<
	
#stage1_core.ptx: gnfs/poly/stage1/stage1_core_gpu/stage1_core.cu
#	$(NVCC) -arch sm_$(SM) -ptx -o $@ $<

lanczos_kernel.ptx: common/lanczos/gpu/lanczos_kernel.cu
	# Build a cubin (loaded via cuModuleLoad) for exact SM compatibility;
	# PTX emitted by newer toolkits may be rejected by older drivers.
	$(NVCC) -arch sm_$(SM) -cubin -DVBITS=$(VBITS) -o $@ $<

cuda_ecm$(SM).ptx: $(COMMON_BATCH_GPU_SRCS)
	$(NVCC) -arch sm_$(SM) -ptx -o $@ $<

# cub/built:
# 	cd cub && $(MAKE) WIN=$(WIN) WIN64=$(WIN64) VBITS=$(VBITS) sm=$(SM)0 && cd ..

cub/built: cub/sort_engine.cu cub/collision_engine.cu cub/collision_engine.h cub/collision_bucket.h
	$(NVCC) $(CUB_ENGINE_ARCH) --shared -Xcompiler -fPIC -o cub/sort_engine.so cub/sort_engine.cu
# The Gerbicz collision engine uses __match_any_sync, which requires
# compute capability 7.0 (Volta) or newer. For older GPUs, skip building it;
# the sort engine is the default and works on sm_60. (Do not pass
# collengine=gerbicz on such a build - see load_collision_engine().)
ifeq ($(shell [ -n "$(SM)" ] && [ "$(SM)" -ge 70 ] && echo yes),yes)
	$(NVCC) $(CUB_ENGINE_ARCH) --shared -Xcompiler -fPIC -I. -Icub -Ignfs -Ignfs/poly/stage1 -o cub/collision_engine.so cub/collision_engine.cu
else
	@echo "NOTE: SM=$(SM) < 70 (pre-Volta); skipping the Gerbicz collision engine (requires sm_70+). Building the sort engine only - do not pass collengine=gerbicz."
	@rm -f cub/collision_engine.so
endif
	touch cub/built

cub/spmv_engine.so: cub/spmv_engine.cu cub/spmv_engine.h cub/spmv_format.h
	$(NVCC) $(CUB_ENGINE_ARCH) --shared -Xcompiler -fPIC -I. -Iinclude -Ims_include -DVBITS=$(VBITS) -O3 -o $@ cub/spmv_engine.cu
	
# -----------------------------------------------------------------------------
# 27. AUTOMATIC DEPENDENCY INCLUSION  (.d files from .deps/)
# -----------------------------------------------------------------------------
ifeq (,$(filter %clean info help,$(MAKECMDGOALS)))
    -include $(ALL_DEPS)
endif
 

# -----------------------------------------------------------------------------
# 28. CLEAN
# -----------------------------------------------------------------------------
clean:
	$(RM_RF) \
	    $(MSIEVE_YAFU_OBJS) \
	    $(YAFU_OBJS) $(YAFU_NFS_OBJS) $(YAFU_SIQS_OBJS) \
	    $(YAFU_ECM_OBJS) $(YAFU_COMMON_OBJS) \
	    $(SIQS_BIN_OBJS) $(ECM_BIN_OBJS) \
	    $(MSIEVE_COMMON_OBJS) \
	    $(QS_OBJS) $(NFS_OBJS) $(NFS_GPU_OBJS) $(NFS_NOGPU_OBJS) \
	    $(DEPS_DIR) \
	    libmsieve.a libysiqs.a libyecm.a libynfs.a \
	    yafu$(EXE_EXT) msieve$(EXE_EXT) siqs_demo$(EXE_EXT) ecm_demo$(EXE_EXT) \
	    ecmprob$(EXE_EXT) *.ptx
	$(RM_RF) $(TEST_OBJS) libyafu_common.a $(TEST_BIN)
	@echo "Note: use 'make lasieve-clean' to also clean factor/lasieve5_64"


# -----------------------------------------------------------------------------
# 29. INFO
# -----------------------------------------------------------------------------
info:
	@echo "================================================================"
	@echo "  yafu build configuration"
	@echo "================================================================"
	@echo "  Detected OS      : $(DETECTED_OS)"
	@echo "  Compiler (CC)    : $(CC)"
	@echo "  Compiler family  : $(COMPILER_FAMILY)"
	@echo "  Debug build      : $(if $(filter 1,$(DEBUG)),yes,no)"
	@echo "  VBITS            : $(VBITS)"
	@echo "----------------------------------------------------------------"
	@echo "  ISA flags"
	@echo "    USE_NATIVE     : $(if $(USE_NATIVE),yes,no)"
	@echo "    USE_SSE41      : $(if $(USE_SSE41),yes,no)"
	@echo "    USE_AVX2       : $(if $(USE_AVX2),yes,no)"
	@echo "    USE_BMI2       : $(if $(USE_BMI2),yes,no)"
	@echo "    USE_AVX512     : $(if $(USE_AVX512),yes,no)"
	@echo "    USE_AVX512IFMA : $(if $(USE_AVX512IFMA),yes,no)"
	@echo "    USE_AVX512PF   : $(if $(USE_AVX512PF),yes,no)"
	@echo "----------------------------------------------------------------"
	@echo "  Dependencies"
	@echo "    GMP     inc    : $(GMP_INCDIR)"
	@echo "    GMP     lib    : $(GMP_LIBDIR)"
	@echo "    GMP-ECM        : $(if $(HAVE_ECM_LIB),enabled ($(ECM_INCDIR)),disabled)"
	@echo "    CUDA           : $(if $(HAVE_CUDA_TOOLKIT),enabled ($(CUDA_INCDIR)),disabled)"
	@echo "    CUDA root src  : $(if $(CUDA_ROOT),CUDA_ROOT env,$(if $(CUDA_PATH),CUDA_PATH env,$(if $(_NVCC_ON_PATH),nvcc on PATH,$(if $(CUDA_PREFIX),config.mk/cmdline,not found))))"
	@echo "    OpenCL         : $(if $(HAVE_OPENCL),enabled ($(OCL_INCDIR)),disabled)"
	@echo "    NVCC           : $(if $(NVCC),$(NVCC),n/a)"
	@echo "    SM target      : $(SM)$(if $(_SMS_RAW), (all cards: $(_SMS_RAW)))"
	@echo "----------------------------------------------------------------"
	@echo "  Optional features"
	@echo "    OMP            : $(if $(filter 1,$(OMP)),yes,no)"
	@echo "    ECM            : $(if $(filter 1,$(ECM)),yes,no)"
	@echo "    BATCH_CUDA     : $(if $(BATCH_CUDA),yes,no)"
	@echo "    WITH_OPENCL    : $(if $(WITH_OPENCL),yes,no)"
	@echo "    CUDA_POLY      : $(if $(CUDA_POLY),yes,no)"
	@echo "    MPI            : $(if $(filter 1,$(MPI)),yes,no)"
	@echo "    NO_ZLIB        : $(if $(filter 1,$(NO_ZLIB)),yes,no)"
	@echo "    STATIC_WIN     : $(if $(STATIC_WIN),yes,no)"
	@echo "----------------------------------------------------------------"
	@echo "  CFLAGS           : $(CFLAGS)"
	@echo "  LIBS             : $(LIBS)"
	@echo "  MSIEVE_LIBS      : $(MSIEVE_LIBS)"
	@echo "----------------------------------------------------------------"
	@echo "  lasieve (NFS sieve — separate target)"
	@echo "    Directory      : $(LASIEVE_DIR)"
	@echo "    AVX-512        : $(if $(USE_AVX512),enabled (AVX512_ALL=1),disabled)"
	@echo "================================================================"


# -----------------------------------------------------------------------------
# 30. HELP
# -----------------------------------------------------------------------------
help:
	@echo ""
	@echo "  Targets:"
	@echo "    make yafu            build the main yafu binary"
	@echo "    make msieve          build libmsieve.a + msieve demo"
	@echo "    make siqs            build siqs_demo standalone binary"
	@echo "    make ecm             build ecm_demo standalone binary"
	@echo "    make all             build all four targets above"
	@echo "    make ecmprob         build ecmprob (ECM t-level / missed-factor chances)"
	@echo "    make test            build the test suite (yafu_test)"
	@echo "    make test-run        build and run the test suite"
	@echo "    make test-clean      remove test build artefacts"
	@echo "    make test-full       build+run Layers 0-3 (SIQS integration)"
	@echo "    make test-full-run   build and run Layers 0-3"
	@echo "    make lasieve         build NFS sieve libraries (factor/lasieve5_64)"
	@echo "    make clean           remove yafu build artefacts (not lasieve)"
	@echo "    make lasieve-clean   remove lasieve build artefacts"
	@echo "    make info            show resolved flags and dependency paths"
	@echo ""
	@echo "  Compiler selection (default: gcc):"
	@echo "    make CC=gcc          GCC"
	@echo "    make CC=clang        Clang"
	@echo "    make CC=icc          Intel C Compiler"
	@echo ""
	@echo "  Build type:"
	@echo "    make DEBUG=1         debug build (-O0 -g)"
	@echo ""
	@echo "  ISA / micro-architecture (enabling a higher level implies lower ones):"
	@echo "    make USE_NATIVE=1       Auto-detect ISA from build CPU + -march=native"
	@echo "                            Works with gcc, clang, and icc on Linux."
	@echo "                            Not supported on Windows/MinGW."
	@echo "                            Not for cross-compilation or CI."
	@echo "    make USE_SSE41=1        SSE 4.1"
	@echo "    make USE_AVX2=1         AVX2  (implies SSE 4.1)"
	@echo "    make USE_BMI2=1         BMI / BMI2"
	@echo "    make USE_AVX512=1       AVX-512 F/BW  (implies AVX2, BMI2)"
	@echo "                            Also enables AVX512_ALL=1 for lasieve"
	@echo "                            Works on: Skylake-X, Ice Lake, Zen 4, etc."
	@echo "    make USE_AVX512IFMA=1   AVX-512 IFMA  (implies USE_AVX512)"
	@echo "                            Ice Lake and later"
	@echo "    make USE_AVX512PF=1     AVX-512 PF    (implies USE_AVX512)"
	@echo "                            Xeon Phi / Knights Landing only"
	@echo ""
	@echo "  Deprecated ISA aliases (still accepted, mapped to new flags):"
	@echo "    SKYLAKEX=1  →  USE_AVX512=1"
	@echo "    ICELAKE=1   →  USE_AVX512IFMA=1"
	@echo "    KNL=1       →  USE_AVX512PF=1"
	@echo ""
	@echo "  Optional features:"
	@echo "    make OMP=1           OpenMP threading"
	@echo "    make ECM=1           GMP-ECM support"
	@echo "    make BATCH_CUDA=1    GPU cofactorisation (NFS/SIQS)"
	@echo "    make WITH_OPENCL=1   GPU cofactorisation via OpenCL (no CUDA needed)"
	@echo "    make CUDA_POLY=1     GPU NFS polynomial selection"
	@echo "    make MPI=1           MPI parallel processing"
	@echo "    make NO_ZLIB=1       disable zlib"
	@echo "    make VBITS=128       linear algebra vector width (64/128/256)"
	@echo "    make SMALLINT=1      small SIQS intervals"
	@echo "    make PROFILE=1       gprof profiling"
	@echo "    make TIMING=1        QS timing instrumentation"
	@echo "    make FORCE_GENERIC=1 disable all SIMD paths"
	@echo "    make STATIC=1        static link (experimental, Linux)"
	@echo "    make STATIC_WIN=1    fully static Windows .exe (no DLLs needed)"
	@echo "    make MINGW=1         building under MinGW (skips -ldl)"
	@echo ""
	@echo "  Tip: set frequently-used flags in config.mk instead of typing"
	@echo "  them every time (copy config.mk.example to get started)."
	@echo ""
