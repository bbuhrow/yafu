#!/bin/sh
# Build the Linux x86_64 BOINC sievers gnfs-lasieve4I{14,15,16}e.
#
# Each siever is built in two flavours:
#   generic  -march=x86-64    -mtune=generic             (any x86_64 CPU)
#   avx512   -march=x86-64-v4 -mtune=generic AVX512_ALL=1 (AVX-512 F/BW/CD/DQ/VL)
# and the two are then linked into ONE executable that picks the AVX-512 or
# generic code path at startup (see cpu_dispatch.c; --cpu=auto|generic|avx512
# overrides the choice).  That combined executable is the deliverable.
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
#   <outdir>/{generic,avx512}/...            single-flavour builds, for testing
#
# Each flavour is built in its own copy of this directory under
# <outdir>/build/<flavour>, so the source tree (which carries prebuilt Linux
# binaries named gnfs-lasieve4I1*e) is never touched by make clean.
#
# Combining works as in build_boinc_windows.sh: the Makefile's
# gnfs-lasieve4I<n>e.ro target partially links each flavour (everything but
# GMP, BOINC and the C runtime) into one relocatable object.  The generic
# copy's main is renamed lasieve_main_generic; in the AVX-512 copy every
# global symbol it defines is prefixed avx512_ (main becomes
# lasieve_main_avx512), so the two copies share nothing but the libraries.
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
        --exclude=./boinc-win --exclude=./boinc-mac --exclude=./boinc-linux \
        --exclude="./$(basename "$OUT")" -cf - .) |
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

combine() {
    s=$1
    c="$OUT/build/combined"
    g="$c/generic_I$s.ro"; a="$c/avx512_I$s.ro"
    objcopy --redefine-sym main=lasieve_main_generic \
        "$OUT/build/generic/gnfs-lasieve4I${s}e.ro" "$g"
    # every global symbol the AVX-512 copy defines (nm types in upper case,
    # except U = undefined)
    nm -g "$OUT/build/avx512/gnfs-lasieve4I${s}e.ro" |
        awk 'NF >= 3 && $(NF-1) ~ /^[A-TV-Z]$/ { print $NF }' | sort -u |
        awk '$1 == "main" { print "main lasieve_main_avx512"; next }
             { print $1 " avx512_" $1 }' > "$c/avx512_I$s.map"
    objcopy --redefine-syms="$c/avx512_I$s.map" \
        "$OUT/build/avx512/gnfs-lasieve4I${s}e.ro" "$a"
    g++ $STATIC_RT -o "$c/gnfs-lasieve4I${s}e" "$c/cpu_dispatch.o" "$g" "$a" \
        "$GMP_PREFIX/lib/libgmp.a" -L"$BOINC_PREFIX/lib" -lboinc_api -lboinc -lpthread -lm
    strip -o "$OUT/gnfs-lasieve4I${s}e" "$c/gnfs-lasieve4I${s}e"
    echo "    I$s: $(wc -l < "$c/avx512_I$s.map") AVX-512 symbols renamed"
}

# EXTRA_MAKE: additional make variables for both flavours, for experiments,
# e.g. EXTRA_MAKE="AVX512_TDSCHED=0 LASTATS=1".  Pair it with an outdir
# argument so the experimental build doesn't overwrite boinc-linux/.
build_flavour generic ARCH=x86-64 TUNE=generic $EXTRA_MAKE
build_flavour avx512  ARCH=x86-64-v4 TUNE=generic AVX512_ALL=1 $EXTRA_MAKE

echo "=== combined"
rm -rf "$OUT/build/combined"; mkdir -p "$OUT/build/combined"
# baseline x86-64: the dispatcher runs before either copy is chosen
gcc -O2 -Wall -march=x86-64 -mtune=generic -c -o "$OUT/build/combined/cpu_dispatch.o" \
    "$SRC/cpu_dispatch.c"
for s in $SIZES; do combine "$s"; done

# What each executable needs from the system: the shared libraries, and the
# newest glibc symbol version.  Nothing but libc/libm/libpthread (and the
# dynamic loader) may be NEEDED, and no symbol may need a glibc newer than
# GLIBC_MAX.
echo "=== run-time requirements"
fail=0
for f in "$OUT"/gnfs-lasieve4I*e "$OUT"/generic/gnfs-lasieve4I*e "$OUT"/avx512/gnfs-lasieve4I*e; do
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

ls -l "$OUT"/gnfs-lasieve4I*e "$OUT"/generic/gnfs-lasieve4I*e "$OUT"/avx512/gnfs-lasieve4I*e
