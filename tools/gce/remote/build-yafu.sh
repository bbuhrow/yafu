#!/bin/bash
# build-yafu.sh -- refresh ~/yafu and build it for this machine's CPU.
# Copied to the instance and run over ssh by gce-up.ps1 / gce-sync.ps1.
#
#   --source local     unpack ~/yafu-sync.tar.gz (made by gce-sync.ps1) into
#                      ~/yafu; only files whose content changed are touched,
#                      so make rebuilds only what changed
#   --source git       clone or update ~/yafu from --repo / --branch
#   --source none      build whatever is in ~/yafu
#   --make-b64 B64     extra make arguments (base64, so no quoting trouble)
#   --targets-b64 B64  make targets (default: yafu)
#   --no-build         refresh the source only
#   --verbose          stream the make output instead of logging it
#
# Without an explicit ISA flag (USE_*, FORCE_GENERIC) in the make arguments,
# USE_NATIVE=1 is added, so the build matches whatever CPU this VM landed on.
# When the make arguments change between builds, the tree is cleaned first.

set -euo pipefail

SOURCE=none REPO= BRANCH=master MAKE_ARGS= TARGETS=yafu BUILD=1 VERBOSE=0
while (( $# )); do
    case $1 in
        --source)      SOURCE=$2; shift 2 ;;
        --repo)        REPO=$2; shift 2 ;;
        --branch)      BRANCH=$2; shift 2 ;;
        --make-b64)    MAKE_ARGS=$(printf '%s' "$2" | base64 -d); shift 2 ;;
        --targets-b64) TARGETS=$(printf '%s' "$2" | base64 -d); shift 2 ;;
        --no-build)    BUILD=0; shift ;;
        --verbose)     VERBOSE=1; shift ;;
        *) echo "build-yafu.sh: unknown argument $1" >&2; exit 2 ;;
    esac
done

DIR=$HOME/yafu
STAGE=$HOME/.yafu-stage
MANIFEST=$HOME/.yafu-sync-manifest

case $SOURCE in
local)
    TARBALL=$HOME/yafu-sync.tar.gz
    [ -f "$TARBALL" ] || { echo "no $TARBALL to unpack" >&2; exit 1; }
    rm -rf "$STAGE"; mkdir -p "$STAGE" "$DIR"
    tar -xzf "$TARBALL" -C "$STAGE"
    (cd "$STAGE" && find . -type f | sort) > "$MANIFEST.new"
    # files that came from the previous sync but are gone now were deleted locally
    if [ -f "$MANIFEST" ]; then
        comm -23 "$MANIFEST" "$MANIFEST.new" | while IFS= read -r f; do
            rm -f "$DIR/$f"
        done
    fi
    # --checksum: copy only files whose content changed; they get a fresh mtime
    changed=$(rsync -rcp --out-format='%n' "$STAGE/" "$DIR/" | grep -vc '/$' || true)
    mv "$MANIFEST.new" "$MANIFEST"
    rm -rf "$STAGE" "$TARBALL"
    echo "source: local working tree, $changed file(s) changed"
    ;;
git)
    [ -n "$REPO" ] || { echo "--source git needs --repo" >&2; exit 2; }
    if [ -d "$DIR/.git" ]; then
        git -C "$DIR" fetch -q origin "$BRANCH"
        git -C "$DIR" checkout -q -B "$BRANCH" FETCH_HEAD
    elif [ -e "$DIR" ]; then
        echo "$DIR exists but is not a git checkout; move it aside first" >&2; exit 1
    else
        git clone -q --filter=blob:none -b "$BRANCH" "$REPO" "$DIR"
    fi
    echo "source: $REPO $BRANCH @ $(git -C "$DIR" log -1 --format='%h %s')"
    ;;
none) ;;
*) echo "unknown --source $SOURCE" >&2; exit 2 ;;
esac

(( BUILD )) || exit 0
cd "$DIR"

AUTO=
if ! grep -Eq '(^|[[:space:]])(USE_[A-Z0-9_]+|FORCE_GENERIC)=' <<< "$MAKE_ARGS"; then
    AUTO=USE_NATIVE=1
fi
ARGS="GMP_PREFIX=/usr/local ECM_PREFIX=/usr/local $AUTO $MAKE_ARGS"
STAMP=$DIR/.gce-build-args
if [ -f "$STAMP" ] && [ "$(cat "$STAMP")" != "$ARGS" ]; then
    echo "make arguments changed since the last build: make clean"
    make clean > /dev/null 2>&1 || true
fi
echo "$ARGS" > "$STAMP"

flags=" $(grep -m1 -E '^(flags|Features)' /proc/cpuinfo | cut -d: -f2) "
have=
for f in sse4_1 avx2 bmi2 avx512f avx512bw avx512ifma avx512vbmi2 amx_tile asimd sve sve2; do
    [[ $flags == *" $f "* ]] && have+="$f "
done
model=$(lscpu | sed -n 's/^Model name:[[:space:]]*//p' | head -n1)
echo "cpu:    ${model:-unknown}, $(nproc) vCPU"
echo "isa:    $have"
echo "make:   make -j$(nproc) $ARGS $TARGETS"

LOG=$HOME/yafu-build.log
start=$SECONDS
if (( VERBOSE )); then
    eval "make -j$(nproc) $ARGS $TARGETS" 2>&1 | tee "$LOG"
    rc=${PIPESTATUS[0]}
else
    set +e
    eval "make -j$(nproc) $ARGS $TARGETS" > "$LOG" 2>&1
    rc=$?
    set -e
    grep -m1 '^USE_NATIVE:' "$LOG" || true
    if (( rc != 0 )); then
        echo "---- errors ----"
        grep -nE 'error|Error [0-9]|undefined reference' "$LOG" | head -n 40 || true
        echo "---- end of log ----"
        tail -n 15 "$LOG"
    else
        echo "warnings: $(grep -c 'warning:' "$LOG" || true) (full log: $LOG)"
    fi
fi
if (( rc != 0 )); then
    echo "BUILD FAILED (exit $rc) after $((SECONDS - start)) s; full log: $LOG"
    exit "$rc"
fi
echo "built in $((SECONDS - start)) s:"
ls -l "$DIR"/yafu 2>/dev/null || true
