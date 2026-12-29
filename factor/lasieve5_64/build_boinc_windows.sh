#!/bin/sh
# Build the Windows x86_64 BOINC sievers gnfs-lasieve4I{14,15,16}e.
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
# Run from an MSYS2 UCRT64 shell (gcc, m4, make, binutils, static GMP in /ucrt64).
# BOINC_PREFIX must point at a MinGW build of the BOINC libraries, as made by
# BOINC's lib/Makefile.mingw "install" target (include/boinc and lib).
#
# Usage: BOINC_PREFIX=/path/to/boinc-install sh build_boinc_windows.sh [outdir]
#
# Output (all stripped):
#   <outdir>/gnfs-lasieve4I<n>e.exe          combined, dispatching executables
#   <outdir>/{generic,avx2,avx512}/...exe    single-flavour builds, for testing
#
# Each flavour is built in its own copy of this directory under
# <outdir>/build/<flavour>, so the source tree (which carries prebuilt Linux
# binaries named gnfs-lasieve4I1*e) is never touched by make clean.
#
# Combining: the Makefile's gnfs-lasieve4I<n>e.ro target partially links each
# flavour (everything but GMP, BOINC and the C runtime) into one relocatable
# object.  The generic copy's main is renamed lasieve_main_generic; in the
# AVX2 and AVX-512 copies every global symbol they define is prefixed avx2_ /
# avx512_ (main becomes lasieve_main_avx2 / lasieve_main_avx512), so the
# copies share nothing but the libraries.  GMP is one shared copy; it
# dispatches on the CPU by itself.
set -e

SRC=$(cd "$(dirname "$0")" && pwd)
OUT=${1:-$SRC/boinc-win}
SIZES="14 15 16"
GMP_PREFIX=${GMP_PREFIX:-/ucrt64}
JOBS=${JOBS:-16}

if [ -z "$BOINC_PREFIX" ]; then
    echo "set BOINC_PREFIX to the MinGW BOINC install (with include/boinc and lib)" >&2
    exit 1
fi
for f in "$BOINC_PREFIX/include/boinc/boinc_api.h" "$BOINC_PREFIX/lib/libboinc_api.a" \
         "$BOINC_PREFIX/lib/libboinc.a" "$GMP_PREFIX/lib/libgmp.a"; do
    [ -f "$f" ] || { echo "missing $f" >&2; exit 1; }
done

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
    (cd "$bdir" && make $vars asm/liblasieve.a > build.log 2>&1 &&
                   make -j"$JOBS" $vars $targets >> build.log 2>&1) || {
        echo "build failed, see $bdir/build.log" >&2
        grep -E "error" "$bdir/build.log" | head -20 >&2
        exit 1
    }
    for s in $SIZES; do
        strip -o "$OUT/$flavour/gnfs-lasieve4I${s}e.exe" "$bdir/gnfs-lasieve4I${s}e.exe"
    done
    echo "    $(grep -c 'warning:' "$bdir/build.log") compiler warnings"
}

# Rename every global symbol a flavour's relocatable object defines (nm
# types in upper case, except U = undefined) with the prefix <flavour>_,
# and its main to lasieve_main_<flavour>.
prefix_flavour() {
    f=$1; s=$2; c="$OUT/build/combined"; a="$c/${f}_I$s.ro"
    nm -g "$OUT/build/$f/gnfs-lasieve4I${s}e.ro" |
        awk 'NF >= 3 && $(NF-1) ~ /^[A-TV-Z]$/ { print $NF }' | sort -u |
        awk -v f="$f" '$1 == "main" { print "main lasieve_main_" f; next }
             { print $1 " " f "_" $1 }' > "$c/${f}_I$s.map"
    # MinGW reaches each global it addresses through a pointer in a COMDAT
    # section .rdata$.refptr.<sym> whose symbol is .refptr.<sym>.  The map
    # renames that symbol but not the section, and the linker folds COMDAT
    # sections of the same name across the copies, discarding the renamed
    # definitions with the dropped sections (329 undefined avx512_.refptr.*
    # with three copies).  Rename those sections with the same prefix, and
    # with them the section symbols that select the COMDAT groups, which
    # --rename-section leaves alone (binutils warns about the mismatch).
    renames=$(awk '$1 ~ /^\.refptr\./ { printf " --rename-section .rdata$%s=.rdata$%s --redefine-sym .rdata$%s=.rdata$%s", $1, $2, $1, $2 }' \
        "$c/${f}_I$s.map")
    objcopy --redefine-syms="$c/${f}_I$s.map" $renames \
        "$OUT/build/$f/gnfs-lasieve4I${s}e.ro" "$a"
    # MinGW records the alignment of each common symbol as a linker directive,
    # -aligncomm:"name",log2, in .drectve -- by name, so objcopy's renaming
    # does not reach it.  Rename those too, or the copy's commons lose their
    # alignment (a 32-byte-aligned jmp_buf ended up at ...eec and setjmp
    # faulted).  The compiler only emits these for commons the object
    # defines, all of which are in the map.
    objcopy -O binary --only-section=.drectve "$a" "$c/${f}_I$s.drectve"
    LC_ALL=C sed "s/-aligncomm:\"\([^\"]*\)\"/-aligncomm:\"${f}_\1\"/g" \
        "$c/${f}_I$s.drectve" > "$c/${f}_I$s.drectve.new"
    objcopy --update-section .drectve="$c/${f}_I$s.drectve.new" "$a"
    echo "    I$s: $(wc -l < "$c/${f}_I$s.map") $f symbols renamed, $(grep -c '^\.refptr\.' "$c/${f}_I$s.map") refptr sections"
}

combine() {
    s=$1
    c="$OUT/build/combined"
    g="$c/generic_I$s.ro"
    objcopy --redefine-sym main=lasieve_main_generic \
        "$OUT/build/generic/gnfs-lasieve4I${s}e.ro" "$g"
    prefix_flavour avx2 "$s"
    prefix_flavour avx512 "$s"
    g++ -static -o "$c/gnfs-lasieve4I${s}e.exe" "$c/cpu_dispatch.o" "$g" \
        "$c/avx2_I$s.ro" "$c/avx512_I$s.ro" \
        "$GMP_PREFIX/lib/libgmp.a" -L"$BOINC_PREFIX/lib" -lboinc_api -lboinc -lpsapi -lm
    strip -o "$OUT/gnfs-lasieve4I${s}e.exe" "$c/gnfs-lasieve4I${s}e.exe"
}

# EXTRA_MAKE: additional make variables for all flavours, for experiments,
# e.g. EXTRA_MAKE="AVX512_TDSCHED=1 LASTATS=1".  Pair it with an outdir
# argument so the experimental build doesn't overwrite boinc-win/.
build_flavour generic ARCH=x86-64    TUNE=generic $EXTRA_MAKE
build_flavour avx2    ARCH=x86-64-v3 TUNE=generic AVX2_ALL=1 $EXTRA_MAKE
build_flavour avx512  ARCH=x86-64-v4 TUNE=generic AVX512_ALL=1 $EXTRA_MAKE

echo "=== combined"
rm -rf "$OUT/build/combined"; mkdir -p "$OUT/build/combined"
# baseline x86-64: the dispatcher runs before any copy is chosen
gcc -O2 -Wall -march=x86-64 -mtune=generic -c -o "$OUT/build/combined/cpu_dispatch.o" \
    "$SRC/cpu_dispatch.c"
for s in $SIZES; do combine "$s"; done

ls -l "$OUT"/*.exe "$OUT"/generic/*.exe "$OUT"/avx2/*.exe "$OUT"/avx512/*.exe
