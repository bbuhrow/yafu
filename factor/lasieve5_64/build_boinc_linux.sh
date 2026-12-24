#!/bin/sh
# Build the Linux x86_64 BOINC sievers gnfs-lasieve4I{14,15,16}e.
#
# Each siever is built in three flavours:
#   generic  -march=x86-64    -mtune=generic             (any x86_64 CPU)
#   avx2     -march=x86-64-v3 -mtune=generic AVX2_ALL=1   (AVX2, BMI1/2, FMA, ...)
#   avx512   -march=x86-64-v4 -mtune=generic AVX512_ALL=1 (AVX-512 F/BW/CD/DQ/VL)
# and the three are then linked into ONE executable that picks the best code
# path the CPU can run at startup (see cpu_dispatch.c;
# --cpu=auto|generic|avx2|avx512 overrides the choice).  That combined
# executable is the deliverable.
#
# Run on CentOS 7 (glibc 2.17) with GCC 11 from devtoolset-11, for example in
# the quay.io/pypa/manylinux2014_x86_64 container, so that the executables run
# on every Linux with glibc 2.17 or later.  See BOINC_LINUX.md for why 2.17
# and how to set up the container.  GMP_PREFIX must hold a static fat GMP and
# BOINC_PREFIX the BOINC libraries (include/boinc, lib/libboinc*.a), both
# built in the same container for -march=x86-64.
#
# Usage: GMP_PREFIX=... BOINC_PREFIX=... sh build_boinc_linux.sh [outdir]
#
# Output (all stripped):
#   <outdir>/gnfs-lasieve4I<n>e              combined, dispatching executables
#   <outdir>/{generic,avx2,avx512}/...       single-flavour builds, for testing
#
# Each flavour is built in its own copy of this directory under
# <outdir>/build/<flavour>, so the source tree (which carries prebuilt Linux
# binaries named gnfs-lasieve4I1*e) is never touched by make clean.
#
# Combining works as in build_boinc_windows.sh: the Makefile's
# gnfs-lasieve4I<n>e.ro target partially links each flavour (everything but
# GMP, BOINC and the C runtime) into one relocatable object.  The generic
# copy's main is renamed lasieve_main_generic; in the AVX2 and AVX-512 copies
# every global symbol they define is prefixed avx2_ / avx512_ (main becomes
# lasieve_main_avx2 / lasieve_main_avx512), so the copies share nothing but
# the libraries.
# GMP is one shared copy; it dispatches on the CPU by itself.  ELF keeps a
# common symbol's alignment in the symbol itself, so the MinGW .drectve fixup
# isn't needed here.
#
# libstdc++ and libgcc are linked statically; glibc (libc, libm, libpthread)
# stays dynamic.  The script fails if the result needs a glibc newer than
# GLIBC_MAX (default 2.17).
set -e

SRC=$(cd "$(dirname "$0")" && pwd)
OUT=${1:-$SRC/boinc-linux}
SIZES=${SIZES:-"14 15 16"}
JOBS=${JOBS:-$(nproc)}
GLIBC_MAX=${GLIBC_MAX:-2.17}
STATIC_RT="-static-libstdc++ -static-libgcc"

for v in GMP_PREFIX BOINC_PREFIX; do
    eval "[ -n \"\$$v\" ]" || { echo "set $v (see BOINC_LINUX.md)" >&2; exit 1; }
done
for f in "$BOINC_PREFIX/include/boinc/boinc_api.h" "$BOINC_PREFIX/lib/libboinc_api.a" \
         "$BOINC_PREFIX/lib/libboinc.a" "$GMP_PREFIX/include/gmp.h" "$GMP_PREFIX/lib/libgmp.a"; do
    [ -f "$f" ] || { echo "missing $f" >&2; exit 1; }
done
# -march=x86-64-v4 needs GCC 11 or later
gccmajor=$(gcc -dumpversion | cut -d. -f1)
if [ "$gccmajor" -lt 11 ]; then
    echo "gcc $(gcc -dumpversion) is too old; use GCC 11+ (source /opt/rh/devtoolset-11/enable)" >&2
    exit 1
fi

mkdir -p "$OUT"
OUT=$(cd "$OUT" && pwd)

build_flavour() {
    flavour=$1; shift
    bdir="$OUT/build/$flavour"
    echo "=== $flavour: $*"
    rm -rf "$bdir"
    mkdir -p "$bdir" "$OUT/$flavour"
    # Copy the sources, leaving out prebuilt binaries and any output tree.
    (cd "$SRC" && tar --exclude=./bin --exclude='./gnfs-lasieve4I1*' \
        --exclude='./boinc-*' --exclude="./$(basename "$OUT")" -cf - .) |
        (cd "$bdir" && tar -xf -)

    vars="GMP_INCDIR=$GMP_PREFIX/include GMP_LIBDIR=$GMP_PREFIX/lib BOINC=1 \
          BOINC_INC_DIR=$BOINC_PREFIX/include/boinc BOINC_LIB_DIR=$BOINC_PREFIX/lib $*"
    targets=""
    for s in $SIZES; do targets="$targets gnfs-lasieve4I${s}e gnfs-lasieve4I${s}e.ro"; done

    # The shared asm library first, so the per-I asm sub-makes that run in
    # parallel afterwards don't race on its generated files.
    (cd "$bdir" && make $vars BOINC_LDFLAGS="$STATIC_RT" asm/liblasieve.a > build.log 2>&1 &&
                   make -j"$JOBS" $vars BOINC_LDFLAGS="$STATIC_RT" $targets >> build.log 2>&1) || {
        echo "build failed, see $bdir/build.log" >&2
        grep -E "error" "$bdir/build.log" | head -20 >&2
        exit 1
    }
    for s in $SIZES; do
        strip -o "$OUT/$flavour/gnfs-lasieve4I${s}e" "$bdir/gnfs-lasieve4I${s}e"
    done
    echo "    $(grep -c 'warning:' "$bdir/build.log") compiler warnings"
}

# Rename every global symbol a flavour's relocatable object defines (nm
# types in upper case, except U = undefined) with the prefix <flavour>_,
# and its main to lasieve_main_<flavour>.
prefix_flavour() {
    f=$1; s=$2; c="$OUT/build/combined"
    nm -g "$OUT/build/$f/gnfs-lasieve4I${s}e.ro" |
        awk 'NF >= 3 && $(NF-1) ~ /^[A-TV-Z]$/ { print $NF }' | sort -u |
        awk -v f="$f" '$1 == "main" { print "main lasieve_main_" f; next }
             { print $1 " " f "_" $1 }' > "$c/${f}_I$s.map"
    objcopy --redefine-syms="$c/${f}_I$s.map" \
        "$OUT/build/$f/gnfs-lasieve4I${s}e.ro" "$c/${f}_I$s.ro"
    echo "    I$s: $(wc -l < "$c/${f}_I$s.map") $f symbols renamed"
}

combine() {
    s=$1
    c="$OUT/build/combined"
    g="$c/generic_I$s.ro"
    objcopy --redefine-sym main=lasieve_main_generic \
        "$OUT/build/generic/gnfs-lasieve4I${s}e.ro" "$g"
    prefix_flavour avx2 "$s"
    prefix_flavour avx512 "$s"
    g++ $STATIC_RT -o "$c/gnfs-lasieve4I${s}e" "$c/cpu_dispatch.o" "$g" \
        "$c/avx2_I$s.ro" "$c/avx512_I$s.ro" \
        "$GMP_PREFIX/lib/libgmp.a" -L"$BOINC_PREFIX/lib" -lboinc_api -lboinc -lpthread -lm
    strip -o "$OUT/gnfs-lasieve4I${s}e" "$c/gnfs-lasieve4I${s}e"
}

# EXTRA_MAKE: additional make variables for all flavours, for experiments,
# e.g. EXTRA_MAKE="AVX512_TDSCHED=1 LASTATS=1".  Pair it with an outdir
# argument so the experimental build doesn't overwrite boinc-linux/.
build_flavour generic ARCH=x86-64    TUNE=generic $EXTRA_MAKE
build_flavour avx2    ARCH=x86-64-v3 TUNE=generic AVX2_ALL=1 $EXTRA_MAKE
build_flavour avx512  ARCH=x86-64-v4 TUNE=generic AVX512_ALL=1 $EXTRA_MAKE

echo "=== combined"
rm -rf "$OUT/build/combined"; mkdir -p "$OUT/build/combined"
# baseline x86-64: the dispatcher runs before any copy is chosen
gcc -O2 -Wall -march=x86-64 -mtune=generic -c -o "$OUT/build/combined/cpu_dispatch.o" \
    "$SRC/cpu_dispatch.c"
for s in $SIZES; do combine "$s"; done

# What each executable needs from the system: the shared libraries, and the
# newest glibc symbol version.  Nothing but libc/libm/libpthread (and the
# dynamic loader) may be NEEDED, and no symbol may need a glibc newer than
# GLIBC_MAX.
echo "=== run-time requirements"
fail=0
for f in "$OUT"/gnfs-lasieve4I*e "$OUT"/generic/gnfs-lasieve4I*e "$OUT"/avx2/gnfs-lasieve4I*e "$OUT"/avx512/gnfs-lasieve4I*e; do
    needed=$(objdump -p "$f" | awk '/NEEDED/ { printf " %s", $2 }')
    newest=$(objdump -T "$f" | grep -o 'GLIBC_[0-9.]*' | sed 's/GLIBC_//' | sort -t. -k1,1n -k2,2n -k3,3n | tail -1)
    other=$(objdump -T "$f" | grep -oE '\((GLIBCXX|CXXABI|GCC)_[0-9.]*\)' | sort -u | tr '\n' ' ')
    printf '%s: glibc %s; needs%s\n' "${f#$OUT/}" "$newest" "$needed"
    top=$(printf '%s\n%s\n' "$newest" "$GLIBC_MAX" | sort -t. -k1,1n -k2,2n -k3,3n | tail -1)
    if [ "$top" != "$GLIBC_MAX" ]; then
        echo "    ERROR: needs glibc $newest, newer than $GLIBC_MAX" >&2; fail=1
    fi
    if [ -n "$other" ]; then
        echo "    ERROR: dynamic libstdc++/libgcc symbols: $other" >&2; fail=1
    fi
    for lib in $needed; do
        case $lib in
            libc.so.6|libm.so.6|libpthread.so.0|ld-linux-x86-64.so.2) ;;
            *) echo "    ERROR: unexpected shared library $lib" >&2; fail=1 ;;
        esac
    done
done
[ $fail -eq 0 ] || exit 1

ls -l "$OUT"/gnfs-lasieve4I*e "$OUT"/generic/gnfs-lasieve4I*e "$OUT"/avx2/gnfs-lasieve4I*e "$OUT"/avx512/gnfs-lasieve4I*e
