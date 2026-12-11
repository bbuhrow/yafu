#!/bin/bash
# Experiment package for the GPU Edwards stage 1: the CIOS Montgomery engine
# (gmont_ops_c.h, docs/gpu_ecm_cios_plan.md) in several variants, and the RNS
# kernels as the reference.  Builds every variant below, then for each variant
# and size runs the GPU correctness check (GPU vs host, word for word) and the
# timing, and packs everything into one tarball to send back.
#
#   ./exp_run.sh [SM] [GMP_PREFIX]           e.g. ./exp_run.sh 80 /opt/gmp
#
# Environment knobs:
#   JOBS=4          parallel variant builds (each nvcc needs ~2-4 GB RAM)
#   B1=50000        stage-1 bound of the timed runs (one wave of curves)
#   ONLY="a b"      build/run only these variants (names from the table below)
#   DEV=0           CUDA device
#   REPS=3          timed runs per variant and size (min and max reported)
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
# Defaults since run 1: 8 warps/block, TPI 1 up to L = 16 (510 bits), 2 above;
# rolled multiplier loop (4 rows per trip) from L = 24 (766 bits) up.
ALLC="126 254 382 510 638 766 894 1022 1024"
MID="254 510 766 1022"
VARIANTS=(
"base   |cios|$ALLC|||"
"rns    |rns |256 512 768 1024|||"
"occ1   |cios|$MID||-occ 1|base"
"wpb4   |cios|$MID|-DGMONT_WPB=4||"
"wpb4o1 |cios|$MID||-occ 1|wpb4"
"wpb4o2 |cios|$MID||-occ 2|wpb4"
"wpb16  |cios|126 254 510|-DGMONT_WPB=16 -DGRNS_LB_MINB=1||"
"ni     |cios|$ALLC|-DGMONT_NOINLINE=1||"
"nio1   |cios|$MID||-occ 1|ni"
"ni4    |cios|$MID|-DGMONT_NOINLINE=1 -DGMONT_WPB=4||"
"ni1    |cios|638 766 894 1022|-DGMONT_NOINLINE=1 -DGMONT_TPI_20=1 -DGMONT_TPI_24=1 -DGMONT_TPI_28=1 -DGMONT_TPI_32=1||"
"unr    |cios|766 894 1022|-DGMONT_LOOP_MINL=99||"
"lpk2   |cios|766 1022|-DGMONT_LOOP_K=2||"
"lpk8   |cios|766 1022|-DGMONT_LOOP_K=8||"
"lp1    |cios|766 894 1022 1024|-DGMONT_TPI_24=1 -DGMONT_TPI_28=1 -DGMONT_TPI_32=1||"
"lp12   |cios|382 510 638|-DGMONT_LOOP_MINL=12||"
"dpf    |dpf |$ALLC|||"
"dpfo1  |dpf |$MID||-occ 1|dpf"
"dpf4   |dpf |$MID|-DGMONT_WPB=4||"
"dpfu   |dpf |638 766|-DGDPF_LOOP_MINN=99||"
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
    $NVCC -O3 -arch=sm_$SM -lineinfo -Xptxas -v -DGRNS_Y_MAXS=40 $CPP $sel $flags \
        -o "bin/grns_gpu_$name" grns_gpu.cu grns_setup_gpu.o grns_edw_gpu.o $LIBS \
        > "$OUT/build_$name.txt" 2>&1
    local rc=$?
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
printf "%-7s %5s  %-6s %-34s %5s %6s %4s %10s %10s  %s\n" variant bits check config regs stack blk "min us/c" "max us/c" "other procs/util% at start" > "$SUM"
for v in "${VARIANTS[@]}"; do
    IFS='|' read -r name kind sizes flags rflags binof <<< "$v"
    name=$(trim "$name"); kind=$(trim "$kind"); binof=$(trim "$binof"); want "$name" || continue
    exe="bin/grns_gpu_${binof:-$name}"
    if [ ! -x "$exe" ]; then
        printf "%-7s %5s  %s\n" "$name" "-" "NO BINARY (see build_${binof:-$name}.txt)" >> "$SUM"
        continue
    fi
    rf="$(trim "$rflags")"; [ "$kind" = rns ] && rf="$rf -rns"; [ "$kind" = dpf ] && rf="$rf -dpf"
    for b in $sizes; do
        f="$OUT/run_${name}_$b.txt"
        note "run $name $b"
        read -r nb ub <<< "$(gpu_busy)"
        echo "gpu at start: $nb other compute processes, ${ub}% utilization" > "$f"
        timeout 1800 "$exe" -d "$DEV" $rf prof "$b" -check -b1 "$B1" >> "$f" 2>&1
        for ((r = 2; r <= REPS; r++)); do
            timeout 1800 "$exe" -d "$DEV" $rf prof "$b" -b1 "$B1" >> "$f" 2>&1
        done
        chk=$(grep -o "prof check [0-9]* bits: [A-Z]*" "$f" | head -1 | awk '{print $NF}')
        cfg=$(grep "^prof " "$f" | grep -v "^prof check" | head -1 | sed -n 's/^prof \(.*\) T=.*/\1/p' | tr -s ' ' | cut -c1-34)
        kl=$(grep "threads/block): chain" "$f" | tail -1)
        regs=$(echo "$kl" | sed -n 's/.*chain \([0-9]*\) regs.*/\1/p')
        stk=$(echo "$kl" | sed -n 's/.*regs, \([0-9]*\) B stack.*/\1/p')
        blk=$(echo "$kl" | sed -n 's/.* \([0-9]*\) blocks\/SM.*/\1/p')
        mn=$(chain_us "$f" | sort -g | head -1); mx=$(chain_us "$f" | sort -g | tail -1)
        printf "%-7s %5s  %-6s %-34s %5s %6s %4s %10s %10s  %s\n" "$name" "$b" "${chk:-?}" "${cfg:-?}" "${regs:-?}" "${stk:-?}" \
            "${blk:-?}" "${mn:-?}" "${mx:-?}" "$nb/$ub" >> "$SUM"
    done
done

# pipe microbenchmark (FP64 52-bit vs IMAD.WIDE 32-bit products, alone and
# mixed) and the older MAC / barrier micro numbers, from any built binary
for v in base dpf "${VARIANTS[@]%%|*}"; do
    v=$(trim "$v")
    if [ -x "bin/grns_gpu_$v" ]; then
        note "micro (bin/grns_gpu_$v)"
        timeout 600 "bin/grns_gpu_$v" -d "$DEV" micro > "$OUT/micro.txt" 2>&1
        break
    fi
done

note "done $(date)"
cat "$SUM" | tee -a "$LOG"
tar czf "$OUT.tar.gz" "$OUT"
echo
echo "send back: $(pwd)/$OUT.tar.gz"
