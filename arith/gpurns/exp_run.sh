#!/bin/bash
# Experiment package for the option-C (warp = 32 curves) kernels: builds every
# variant below (compile-time switches, docs/gpu_ecm_rns_plan.md §14), then for
# each variant and band runs the GPU correctness check (GPU vs host, word for
# word) and the timing, and packs everything into one tarball to send back.
#
#   ./exp_run.sh [SM] [GMP_PREFIX]           e.g. ./exp_run.sh 80 /opt/gmp
#
# Environment knobs:
#   JOBS=4          parallel variant builds (each nvcc needs ~2-4 GB RAM)
#   B1=50000        stage-1 bound of the timed runs (one wave of curves)
#   ONLY="a b"      build/run only these variants (names from the table below)
#   DEV=0           CUDA device
#   REPS=3          timed runs per variant and band (min and max reported)
# Variants that fail to build or fail the check are reported, not fatal.

set -u
SM=${1:-80}
GMP=${2:-}
JOBS=${JOBS:-4}
B1=${B1:-50000}
ONLY=${ONLY:-}
DEV=${DEV:-0}
REPS=${REPS:-3}
NVCC=${NVCC:-nvcc}

cd "$(dirname "$0")"

# name | bands | flags      (every variant is bit-identical to base by construction;
#                            the -check run verifies that on the GPU)
C3="-DGRNS_V_CWB=1 -DGRNS_V_FOLD=1 -DGRNS_V_ADDSUB=1"
VARIANTS=(
"base       |512 1024 2048|"
"c3         |512 1024 2048|$C3"
"glob       |512 1024 2048|-DGRNS_CONST_TABS=0"
"c3glob     |512 1024 2048|$C3 -DGRNS_CONST_TABS=0"
"c3lb2      |512 1024 2048|$C3 -DGRNS_LB_MINB=2"
"c3gllb2    |512 1024 2048|$C3 -DGRNS_CONST_TABS=0 -DGRNS_LB_MINB=2"
"c3cs       |512 1024 2048|$C3 -DGRNS_V_COLSCAN=1"
"c3sq       |512 1024 2048|$C3 -DGRNS_V_SQR=1"
"c3cssq     |512 1024 2048|$C3 -DGRNS_V_COLSCAN=1 -DGRNS_V_SQR=1"
"c3glcs     |512 1024 2048|$C3 -DGRNS_CONST_TABS=0 -DGRNS_V_COLSCAN=1"
"c3glcssq   |512 1024 2048|$C3 -DGRNS_CONST_TABS=0 -DGRNS_V_COLSCAN=1 -DGRNS_V_SQR=1"
"c3glcssqlb |512 1024 2048|$C3 -DGRNS_CONST_TABS=0 -DGRNS_V_COLSCAN=1 -DGRNS_V_SQR=1 -DGRNS_LB_MINB=2"
)

trim() { local x="$*"; x="${x#"${x%%[![:space:]]*}"}"; echo "${x%"${x##*[![:space:]]}"}"; }

OUT=exp_out_$(date +%Y%m%d_%H%M)
mkdir -p "$OUT" bin
LOG="$OUT/run_log.txt"
note() { echo "== $*" | tee -a "$LOG"; }
note "start $(date)  SM=$SM JOBS=$JOBS B1=$B1 DEV=$DEV ONLY=${ONLY:-all}"
{
    # card specs and the CUDA release only (no host name or system details)
    nvidia-smi -i "$DEV" --query-gpu=name,compute_cap,memory.total,clocks.max.sm,clocks.sm,power.limit --format=csv
    echo "CUDA toolkit $(nvcc --version | grep -o "release [0-9.]*")"
} > "$OUT/env.txt" 2>&1

if [ -n "$GMP" ]; then
    CPP="-I$GMP/include"; LIBS="$GMP/lib/libgmp.a -lm"; MK="GMP_PREFIX=$GMP"
else
    CPP=""; LIBS="-lgmp -lm"; MK=""
fi
make SM="$SM" $MK grns_setup_gpu.o grns_edw_gpu.o >> "$LOG" 2>&1 || { note "host objects failed"; }

want() { [ -z "$ONLY" ] && return 0; for o in $ONLY; do [ "$o" = "$1" ] && return 0; done; return 1; }

# ---- builds (parallel) ----------------------------------------------------
build_one() {
    local name="$1" bands="$2" flags="$3" bsel="-DGRNS_BANDSEL" b
    for b in $bands; do bsel="$bsel -DGRNS_BAND_$b=1"; done
    local t0=$(date +%s)
    $NVCC -O3 -arch=sm_$SM -lineinfo -Xptxas -v -DGRNS_Y_MAXS=40 $CPP $bsel $flags \
        -o "bin/grns_gpu_$name" grns_gpu.cu grns_setup_gpu.o grns_edw_gpu.o $LIBS \
        > "$OUT/build_$name.txt" 2>&1
    local rc=$?
    echo "build $name: exit $rc, $(( $(date +%s) - t0 )) s  [$flags]" >> "$LOG"
}
note "building variants ($JOBS at a time)"
running=0
for v in "${VARIANTS[@]}"; do
    IFS='|' read -r name bands flags <<< "$v"
    name=$(trim "$name"); want "$name" || continue
    build_one "$name" "$bands" "$(trim "$flags")" &
    running=$((running + 1))
    if [ "$running" -ge "$JOBS" ]; then wait -n; running=$((running - 1)); fi
done
wait
note "builds done $(date)"

# ---- runs (sequential: one GPU) --------------------------------------------
# Timings are only comparable on an otherwise idle GPU.  Recorded per run: the
# GPU's utilization and the number of other compute processes on it (counts
# only, nothing that identifies them).
gpu_busy() {
    local n u
    n=$(nvidia-smi -i "$DEV" --query-compute-apps=pid --format=csv,noheader 2>/dev/null | grep -c .)
    u=$(nvidia-smi -i "$DEV" --query-gpu=utilization.gpu --format=csv,noheader,nounits 2>/dev/null | tr -d ' ')
    echo "$n $u"
}
read -r nb ub <<< "$(gpu_busy)"
if [ "${nb:-0}" -gt 0 ] || [ "${ub:-0}" -gt 5 ]; then
    note "WARNING: GPU not idle before the runs ($nb other compute processes, ${ub}% utilization);"
    note "         timings will be inflated and noisy.  Best run when nothing else uses the GPU."
fi
chain_us() { sed -n 's/.*, \([0-9.]*\) us\/curve chain.*/\1/p' "$1"; }
SUM="$OUT/summary.txt"
printf "%-10s %5s  %-6s %5s %6s %4s %10s %10s  %s\n" variant band check regs stack blk "min us/c" "max us/c" "other procs/util% at start" > "$SUM"
for v in "${VARIANTS[@]}"; do
    IFS='|' read -r name bands flags <<< "$v"
    name=$(trim "$name"); want "$name" || continue
    exe="bin/grns_gpu_$name"
    if [ ! -x "$exe" ]; then
        printf "%-10s %5s  %s\n" "$name" "-" "BUILD FAILED (see build_$name.txt)" >> "$SUM"
        continue
    fi
    for b in $bands; do
        f="$OUT/run_${name}_$b.txt"
        note "run $name $b"
        read -r nb ub <<< "$(gpu_busy)"
        echo "gpu at start: $nb other compute processes, ${ub}% utilization" > "$f"
        timeout 1800 "$exe" -d "$DEV" prof "$b" -check -b1 "$B1" >> "$f" 2>&1
        for ((r = 2; r <= REPS; r++)); do
            timeout 1800 "$exe" -d "$DEV" prof "$b" -b1 "$B1" >> "$f" 2>&1
        done
        chk=$(grep -o "prof check [0-9]* bits: [A-Z]*" "$f" | awk '{print $NF}')
        kl=$(grep "threads/block): chain" "$f" | tail -1)
        regs=$(echo "$kl" | sed -n 's/.*chain \([0-9]*\) regs.*/\1/p')
        stk=$(echo "$kl" | sed -n 's/.*regs, \([0-9]*\) B stack.*/\1/p')
        blk=$(echo "$kl" | sed -n 's/.* \([0-9]*\) blocks\/SM.*/\1/p')
        mn=$(chain_us "$f" | sort -g | head -1); mx=$(chain_us "$f" | sort -g | tail -1)
        printf "%-10s %5s  %-6s %5s %6s %4s %10s %10s  %s\n" "$name" "$b" "${chk:-?}" "${regs:-?}" "${stk:-?}" \
            "${blk:-?}" "${mn:-?}" "${mx:-?}" "$nb/$ub" >> "$SUM"
    done
done

note "done $(date)"
cat "$SUM" | tee -a "$LOG"
tar czf "$OUT.tar.gz" "$OUT"
echo
echo "send back: $(pwd)/$OUT.tar.gz"
