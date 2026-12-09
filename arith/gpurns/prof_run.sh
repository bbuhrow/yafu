#!/bin/bash
# Profiling package for the option-C (warp = 32 curves) ECM stage-1 kernels.
# One command on the GPU box; everything it learns goes into one tarball to
# send back.  Steps that are not possible there (no ncu, no profiling
# permission) are skipped and noted; the rest still runs.
#
#   ./prof_run.sh [SM] [GMP_PREFIX]          e.g. ./prof_run.sh 80 /opt/gmp
#
# Environment knobs:
#   BANDS="1024 2048"   bands to profile (default 512 1024 2048)
#   B1=50000            stage-1 bound for the profiled runs
#   NCU=ncu             Nsight Compute CLI (path if not on PATH); NCU=none skips it
#   NCU_SET=full        ncu section set (full | detailed | basic)
#   SKIP=6              k_edwc_chain launches skipped before the profiled one
#   DEV=0               CUDA device
#   JOBS=2              parallel builds (normal + timer build)

set -u
SM=${1:-80}
GMP=${2:-}
BANDS=${BANDS:-"512 1024 2048"}
B1=${B1:-50000}
NCU=${NCU:-ncu}
NCU_SET=${NCU_SET:-full}
SKIP=${SKIP:-6}
DEV=${DEV:-0}
JOBS=${JOBS:-2}

cd "$(dirname "$0")"
OUT=prof_out_$(hostname -s 2>/dev/null || echo host)_$(date +%Y%m%d_%H%M)
mkdir -p "$OUT"
LOG="$OUT/run_log.txt"
note() { echo "== $*" | tee -a "$LOG"; }

note "start $(date)  SM=$SM BANDS=$BANDS B1=$B1 DEV=$DEV"

# ---- environment ---------------------------------------------------------
{
    echo "### uname"; uname -a
    echo "### nvidia-smi"; nvidia-smi
    echo "### clocks"; nvidia-smi -q -d CLOCK,PERFORMANCE -i "$DEV"
    echo "### nvcc"; nvcc --version
    echo "### ncu"; if [ "$NCU" != none ] && command -v "$NCU" >/dev/null 2>&1; then "$NCU" --version; else echo "ncu not found ($NCU)"; fi
    echo "### profiling permission (Linux: 0 or absent = anyone may profile)"
    cat /proc/driver/nvidia/params 2>/dev/null | grep -i RmProfilingAdminOnly || echo "n/a"
} > "$OUT/env.txt" 2>&1

# ---- build: normal and phase-timer binaries, with ptxas resource reports --
MK="SM=$SM"
[ -n "$GMP" ] && MK="$MK GMP_PREFIX=$GMP"
note "building grns_gpu and grns_gpu_prof (this is slow: every band is instantiated)"
make clean >/dev/null 2>&1
# the two host objects first, so the parallel nvcc builds do not race on them
make $MK grns_setup_gpu.o grns_edw_gpu.o >> "$LOG" 2>&1
( make $MK NVXFLAGS="-Xptxas -v" grns_gpu > "$OUT/build_gpu.txt" 2>&1; echo "grns_gpu exit $?" >> "$LOG" ) &
P1=$!
if [ "$JOBS" -lt 2 ]; then wait $P1; fi
( make $MK NVXFLAGS="-Xptxas -v" grns_gpu_prof > "$OUT/build_gpu_prof.txt" 2>&1; echo "grns_gpu_prof exit $?" >> "$LOG" ) &
wait
if [ ! -x ./grns_gpu ]; then
    note "grns_gpu did not build; see $OUT/build_gpu.txt"
    tar czf "$OUT.tar.gz" "$OUT"; echo "send back: $OUT.tar.gz"; exit 1
fi

# ---- SASS of the option-C kernels (to count instructions per phase) -------
note "SASS dump"
cuobjdump -sass ./grns_gpu 2>/dev/null | gzip > "$OUT/grns_gpu.sass.gz"
cuobjdump -res-usage ./grns_gpu > "$OUT/res_usage.txt" 2>&1

# ---- timing (normal build) and phase timers (prof build) -----------------
for b in $BANDS; do
    note "timing prof $b"
    ./grns_gpu -d "$DEV" prof "$b" -b1 "$B1" > "$OUT/time_$b.txt" 2>&1
    if [ -x ./grns_gpu_prof ]; then
        note "phase timers prof $b"
        ./grns_gpu_prof -d "$DEV" prof "$b" -b1 "$B1" > "$OUT/phase_$b.txt" 2>&1
    fi
done

# ---- Nsight Compute ------------------------------------------------------
if [ "$NCU" = none ] || ! command -v "$NCU" >/dev/null 2>&1; then
    note "ncu not available: skipped (timing + phase timers + SASS are still in the package)"
else
    for b in $BANDS; do
        rep="$OUT/ncu_$b"
        note "ncu $b (set $NCU_SET, launch-skip $SKIP; kernel replay can take minutes)"
        "$NCU" -f --kernel-name regex:k_edwc_chain --launch-skip "$SKIP" --launch-count 1 \
            --set "$NCU_SET" --import-source yes -o "$rep" \
            ./grns_gpu -d "$DEV" prof "$b" -b1 "$B1" > "$rep.log" 2>&1
        if grep -q -E "ERR_NVGPUCTRPERM|permission" "$rep.log"; then
            note "ncu: no permission for GPU performance counters."
            note "  Fix: run this script with sudo, or set NVreg_RestrictProfilingToAdminUsers=0"
            note "  (https://developer.nvidia.com/ERR_NVGPUCTRPERM).  Skipping the remaining ncu runs."
            break
        fi
        if [ ! -f "$rep.ncu-rep" ]; then
            note "ncu produced no report for $b; see $rep.log"
            continue
        fi
        # text exports, readable without the GUI or a matching ncu version
        "$NCU" -i "$rep.ncu-rep" --page details --csv > "${rep}_details.csv" 2>>"$LOG"
        "$NCU" -i "$rep.ncu-rep" --page raw --csv > "${rep}_raw.csv" 2>>"$LOG"
        "$NCU" -i "$rep.ncu-rep" --page details > "${rep}_details.txt" 2>>"$LOG"
        # per-instruction stall samples (newer ncu only; harmless if it fails)
        "$NCU" -i "$rep.ncu-rep" --page source --csv --print-source sass > "${rep}_source_sass.csv" 2>>"$LOG" \
            || note "ncu: source page export not supported by this version"
    done
fi

note "done $(date)"
tar czf "$OUT.tar.gz" "$OUT"
echo
echo "send back: $(pwd)/$OUT.tar.gz"
