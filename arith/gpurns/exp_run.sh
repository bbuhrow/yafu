#!/bin/bash
# Experiment package for the GPU Edwards stage 1: the CIOS Montgomery engine
# (gmont_ops_c.h, docs/gpu_ecm_cios_plan.md) in several variants, and the RNS
# kernels as the reference.  Builds every variant below, then for each variant
# and size runs the GPU correctness check (GPU vs host) and the
# timing, and packs everything into one tarball to send back.
#
#   ./exp_run.sh [--gpu N] [SM] [GMP_PREFIX]           e.g. ./exp_run.sh 80 /opt/gmp
#
# Environment knobs:
#   JOBS=4          parallel variant builds (each nvcc needs ~2-4 GB RAM)
#   B1=50000        stage-1 bound of the timed runs (one wave of curves)
#   ONLY="a b"      build/run only these variants (names from the table below)
#   DEV=0           CUDA device
#   REPS=3          timed runs per variant and size (min and max reported)
# Variants that fail to build or fail the check are reported, not fatal.

set -u
export LC_ALL=C
if [[ ${1:-} == --gpu ]]; then
    [[ ${2:-} =~ ^[0-9]+$ ]] || { echo "Usage: bash exp_run.sh [--gpu N] [SM] [GMP_PREFIX]" >&2; exit 2; }
    DEV=$2
    shift 2
fi
SM=${1:-80}
GMP=${2:-}
JOBS=${JOBS:-4}
B1=${B1:-50000}
ONLY=${ONLY:-}
DEV=${DEV:-0}
REPS=${REPS:-3}
NVCC=${NVCC:-nvcc}

cd "$(dirname "$0")" || exit 2

# name | kind | sizes (bits) | build flags | run flags | binary of
#   kind cios: built CIOS-only (-DGRNS_NO_RNS=1) with just the L words each
#              size needs (GMONT_LSEL); run as "prof <bits>" (exact size)
#   kind rns:  built RNS-only (-DGMONT_NONE=1) with just those bands; run with -rns
#   kind dpf:  the FP64 engine (52-bit limbs) only, with just the limb counts
#              the sizes need (-DGDPF_N_<n>=1); run with -dpf
#   run flags: extra grns_gpu arguments, e.g. -occ K (at most K chain blocks
#              per SM, by padding dynamic shared memory)
#   binary of: run another variant's binary instead of building one (that
#              variant must be built in the same run)
# CIOS sizes: 32 L - 2 bits uses the lazy (fs = 0) engine, 32 L bits the
# full-size (fs = 1) one, so 1022 vs 1024 compares the two at L = 32.
# Run 3. Use an identical unrolled baseline through L=28 and K=8 at L=32.
ALLC="126 254 382 510 638 766 894 1022 1024"
LAZY="250 378 506 762 1018"
STD="-DGMONT_LOOP_MINL=32 -DGMONT_LOOP_K=8"
ONE="-DGMONT_TPI_20=1 -DGMONT_TPI_24=1 -DGMONT_TPI_28=1"
ROLL="$ONE -DGMONT_LOOP_MINL=16 -DGMONT_INTERLEAVE=2 -DGMONT_DUAL_ROLL=1"
VARIANTS=(
"base|cios|$ALLC $LAZY 256 512 768|$STD||"
"rns|rns|256 512 768 1024|||"
"dpf|dpf|$ALLC|||"
"ilp1|cios|254 382 510 638 766|$STD -DGMONT_INTERLEAVE=1||"
"ilp2|cios|254 382 510 638 766 894 1022 1024|$STD -DGMONT_INTERLEAVE=2||"
"ilp3|cios|382 510 638 766|$STD -DGMONT_INTERLEAVE=3||"
"t1ilp1|cios|638 766 894|$STD $ONE -DGMONT_INTERLEAVE=1||"
"t1ilp2|cios|638 766 894|$STD $ONE -DGMONT_INTERLEAVE=2||"
"dual2|cios|510 638 766|$ROLL -DGMONT_LOOP_K=2||"
"dual4|cios|510 638 766|$ROLL -DGMONT_LOOP_K=4||"
"dual8|cios|510 766|$ROLL -DGMONT_LOOP_K=8||"
"k6|cios|766|-DGMONT_LOOP_K=6||"
"k7|cios|894|-DGMONT_LOOP_K=7||"
"k4|cios|1022 1024|-DGMONT_LOOP_K=4||"
"unr|cios|1022 1024|-DGMONT_LOOP_MINL=99||"
"lazy6|cios|$LAZY|$STD -DGMONT_LAZY6=1||"
"wpb16|cios|126 254|$STD -DGMONT_WPB=16 -DGRNS_LB_MINB=1||"
)

trim() { local x="$*"; x="${x#"${x%%[![:space:]]*}"}"; echo "${x%"${x##*[![:space:]]}"}"; }

die() { echo "$*" >&2; exit 2; }
[[ $# -le 2 && $DEV =~ ^(0|[1-9][0-9]*)$ && $SM =~ ^[1-9][0-9]*$ ]] || die "Expected [--gpu N] [SM] [GMP_PREFIX]"
for n in "$JOBS" "$B1" "$REPS"; do [[ $n =~ ^[1-9][0-9]*$ ]] || die "JOBS, B1 and REPS must be positive integers"; done
for o in $ONLY; do
    [[ " ${VARIANTS[*]%%|*} " == *" $o "* ]] || die "Unknown variant $o"
done
for tool in "$NVCC" make timeout tar; do command -v "$tool" >/dev/null || die "Missing $tool"; done
OUT=exp_out_$(date +%Y%m%d_%H%M%S)_gpu${DEV}_$$
BIN=bin/$OUT
mkdir "$OUT" && mkdir -p "$BIN" || die "Cannot create run directories"
LOG="$OUT/run_log.txt"
note() { echo "== $*" | tee -a "$LOG"; }
note "run 3 start $(date) SM=$SM JOBS=$JOBS B1=$B1 DEV=$DEV REPS=$REPS ONLY=${ONLY:-all}"
cp exp_run.sh "$OUT/" || die "Cannot save settings"
# Map the CUDA ordinal to a PCI address before querying nvidia-smi. Respect
# CUDA_VISIBLE_DEVICES, including remapped devices on scheduled nodes.
cat > "$BIN/probe.cu" <<'EOF'
#include <cuda_runtime.h>
#include <stdio.h>
#include <stdlib.h>
int main(int argc, char **argv) {
    char bus[32];
    int d = atoi(argv[1]);
    cudaError_t e = cudaDeviceGetPCIBusId(bus, sizeof bus, d);
    if (e == cudaSuccess) e = cudaSetDevice(d);
    if (e != cudaSuccess) { fprintf(stderr, "CUDA device %d: %s\n", d, cudaGetErrorString(e)); return 1; }
    puts(bus);
}
EOF
"$NVCC" -arch=sm_$SM "$BIN/probe.cu" -o "$BIN/probe" || die "CUDA preflight build failed"
BUS=$("$BIN/probe" "$DEV") || die "Check --gpu and CUDA_VISIBLE_DEVICES"
note "CUDA device $DEV, PCI $BUS"
{
    nvidia-smi -i "$BUS" --query-gpu=name,compute_cap,memory.total,clocks.max.sm,clocks.sm,power.limit --format=csv
    "$NVCC" --version
} > "$OUT/env.txt" 2>&1

if [ -n "$GMP" ]; then
    CPP=("-I$GMP/include"); LIBS=("$GMP/lib/libgmp.a" -lm); MK=("GMP_PREFIX=$GMP")
else
    CPP=(); LIBS=(-lgmp -lm); MK=()
fi
make -B SM="$SM" "${MK[@]}" grns_setup_gpu.o grns_edw_gpu.o >> "$LOG" 2>&1 || die "Host build failed, see $LOG"

want() { [ -z "$ONLY" ] && return 0; for o in $ONLY; do [ "$o" = "$1" ] && return 0; done; return 1; }

# ---- builds (parallel) ----------------------------------------------------
build_one() {
    local name="$1" kind="$2" sizes="$3" flags="$4" sel b
    if [ "$kind" = rns ]; then
        sel="-DGMONT_NONE=1 -DGRNS_BANDSEL"
        for b in $sizes; do sel="$sel -DGRNS_BAND_$b=1"; done
    elif [ "$kind" = dpf ]; then
        sel="-DGRNS_NO_RNS=1 -DGMONT_LSEL"
        for b in $sizes; do
            for n in 3 5 8 10 13 15 18 20; do
                if [ $((52 * n - 2)) -ge "$b" ]; then
                    case " $sel " in *" -DGDPF_N_$n=1 "*) ;; *) sel="$sel -DGDPF_N_$n=1";; esac
                    break
                fi
            done
        done
    else
        sel="-DGRNS_NO_RNS=1 -DGMONT_LSEL"
        for b in $sizes; do sel="$sel -DGMONT_L_$(( ((b + 31) / 32 + 3) / 4 * 4 ))=1"; done
    fi
    local t0=$(date +%s)
    "$NVCC" -O3 -arch=sm_$SM -lineinfo -Xptxas -v -DGRNS_Y_MAXS=40 "${CPP[@]}" $sel $flags \
        -o "$BIN/grns_gpu_$name" grns_gpu.cu grns_setup_gpu.o grns_edw_gpu.o "${LIBS[@]}" \
        > "$OUT/build_$name.txt" 2>&1
    local rc=$?
    if (( rc == 0 )); then touch "$BIN/$name.ok"; fi
    echo "build $name: exit $rc, $(( $(date +%s) - t0 )) s  [$sel $flags]" >> "$LOG"
}
note "building variants ($JOBS at a time)"
running=0
for v in "${VARIANTS[@]}"; do
    IFS='|' read -r name kind sizes flags rflags binof <<< "$v"
    name=$(trim "$name"); want "$name" || continue
    [ -n "$(trim "$binof")" ] && continue
    build_one "$name" "$(trim "$kind")" "$sizes" "$(trim "$flags")" &
    running=$((running + 1))
    if [ "$running" -ge "$JOBS" ]; then wait -n; running=$((running - 1)); fi
done
wait
note "builds done $(date)"
# Preserve the full ptxas logs and collect static spill bytes by kernel.
awk '/Function properties for .*k_edwc_chain/ { kernel=$NF; next }
     kernel && /bytes spill stores/ { print FILENAME, kernel, $0; kernel="" }' "$OUT"/build_*.txt > "$OUT/spills.txt"
failed=0

# ---- runs (sequential: one GPU) --------------------------------------------
# Timings are only comparable on an otherwise idle GPU.  Recorded per run: the
# GPU's utilization and the number of other compute processes on it (counts
# only, nothing that identifies them).
gpu_busy() {
    local n u
    n=$(nvidia-smi -i "$BUS" --query-compute-apps=pid --format=csv,noheader 2>/dev/null | grep -c .)
    u=$(nvidia-smi -i "$BUS" --query-gpu=utilization.gpu --format=csv,noheader,nounits 2>/dev/null | tr -d ' ')
    [[ $u =~ ^[0-9]+$ ]] || u=unknown
    echo "$n $u"
}
read -r nb ub <<< "$(gpu_busy)"
if [ "${nb:-0}" -gt 0 ] || [[ $ub != unknown && $ub -gt 5 ]]; then
    note "WARNING: GPU not idle before the runs ($nb other compute processes, ${ub}% utilization);"
    note "         timings will be inflated and noisy.  Best run when nothing else uses the GPU."
fi
chain_us() { sed -n 's/.*, \([0-9.]*\) us\/curve chain.*/\1/p' "$1"; }
SUM="$OUT/summary.txt"
printf "%-7s %5s  %-6s %-34s %5s %6s %4s %10s %10s  %s\n" variant bits check config regs stack blk "min us/c" "max us/c" "other procs/util% at start" > "$SUM"
for v in "${VARIANTS[@]}"; do
    IFS='|' read -r name kind sizes flags rflags binof <<< "$v"
    name=$(trim "$name"); kind=$(trim "$kind"); binof=$(trim "$binof"); want "$name" || continue
    exe="$BIN/grns_gpu_${binof:-$name}"
    if [[ ! -x "$exe" || ! -f "$BIN/${binof:-$name}.ok" ]]; then
        failed=1
        printf "%-7s %5s  %s\n" "$name" "-" "NO BINARY (see build_${binof:-$name}.txt)" >> "$SUM"
        continue
    fi
    rf="$(trim "$rflags")"; [ "$kind" = rns ] && rf="$rf -rns"; [ "$kind" = dpf ] && rf="$rf -dpf"
    for b in $sizes; do
        f="$OUT/run_${name}_$b.txt"
        note "run $name $b"
        read -r nb ub <<< "$(gpu_busy)"
        echo "gpu at start: $nb other compute processes, ${ub}% utilization" > "$f"
        case $kind in cios) engine=mont;; dpf) engine=dpf;; rns) engine=yao;; esac
        chk=PASSED
        for ((r = 1; r <= REPS; r++)); do
            check=""
            (( r == 1 )) && check="-check"
            rc=0
            timeout 1800 "$exe" -d "$DEV" $rf prof "$b" $check -b1 "$B1" >> "$f" 2>&1 || rc=$?
            if (( rc != 0 )) || ! grep -q "^prof check $b bits: PASSED" "$f" ||
               [[ $(grep -c "^device $DEV of " "$f") != "$r" ]] ||
               [[ $(grep -Ec "^prof $engine +([^ ]+ +)*$b bits .* T=" "$f") != "$r" ]] ||
               [[ $(chain_us "$f" | wc -l) -ne $r ]]; then
                echo "Invalid run $r (exit $rc): check GPU, engine, size, check result and timing" >> "$f"
                chk=FAILED
                failed=1
                break
            fi
        done
        cfg=$(grep "^prof " "$f" | grep -v "^prof check" | head -1 | sed -n 's/^prof \(.*\) T=.*/\1/p' | tr -s ' ' | cut -c1-34)
        kl=$(grep "threads/block): chain" "$f" | tail -1)
        regs=$(echo "$kl" | sed -n 's/.*chain \([0-9]*\) regs.*/\1/p')
        stk=$(echo "$kl" | sed -n 's/.*regs, \([0-9]*\) B stack.*/\1/p')
        blk=$(echo "$kl" | sed -n 's/.* \([0-9]*\) blocks\/SM.*/\1/p')
        mn=$(chain_us "$f" | sort -g | head -1); mx=$(chain_us "$f" | sort -g | tail -1)
        if [[ $chk != PASSED ]]; then mn=-; mx=-; fi
        printf "%-7s %5s  %-6s %-34s %5s %6s %4s %10s %10s  %s\n" "$name" "$b" "${chk:-?}" "${cfg:-?}" "${regs:-?}" "${stk:-?}" \
            "${blk:-?}" "${mn:-?}" "${mx:-?}" "$nb/$ub" >> "$SUM"
    done
done

# pipe microbenchmark (FP64 52-bit vs IMAD.WIDE 32-bit products, alone and
# mixed) and the older MAC / barrier micro numbers, from any built binary
for v in base dpf "${VARIANTS[@]%%|*}"; do
    v=$(trim "$v")
    if [[ -x "$BIN/grns_gpu_$v" && -f "$BIN/$v.ok" ]]; then
        note "micro ($BIN/grns_gpu_$v)"
        timeout 600 "$BIN/grns_gpu_$v" -d "$DEV" micro > "$OUT/micro.txt" 2>&1 || failed=1
        break
    fi
done

note "done $(date)"
cat "$SUM" | tee -a "$LOG"
tar czf "$OUT.tar.gz" "$OUT" || die "Archive failed; results remain in $OUT"
echo
echo "send back: $(pwd)/$OUT.tar.gz"
if (( failed )); then echo "Some tests failed. Please return the archive for diagnosis."; exit 1; fi
