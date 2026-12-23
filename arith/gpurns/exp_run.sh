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
#   OFFLINE=1       compile and link without opening a CUDA device
#   ONLY="a b"      build/run only these variants (names from the table below)
#   DEV=0           CUDA device
#   REPS=3          timed runs per variant and size (min/median/max reported)
# Variants that fail to build or fail the check are reported, not fatal.

set -u
export LC_ALL=C
if [[ ${1:-} == --gpu ]]; then
    [[ ${2:-} =~ ^[0-9]+$ ]] || { echo "Usage: bash exp_run.sh [--gpu N] [SM] [GMP_PREFIX]" >&2; exit 2; }
    DEV=$2
    shift 2
fi
SM=${1:-80}
GMP=${2:-${GMP_PREFIX:-}}
OFFLINE=${OFFLINE:-0}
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
# full-size (fs = 1) one, so 1022 vs 1024 compares the two at L = 32.  The
# lazy6 guard needs N < R/64, which is 32 L - 6 bits, hence 506 / 634 / ...
#
# Run 5 confirms the consolidated production build and settles what run 4 could
# not.  It is not another sweep: `prod` is the real artifact, built once with
# every L, each size taking its rows/trip and products in flight from the table
# in gmont.h.  Every other variant is a single-axis control against it at
# matched sizes.  Run 4's per-size winners, to beat or match (us/curve):
#   256 25.8 | 510 77.6 | 512 81.2 | 638 119.1 | 640 127.4 | 766 174.7
#   768 185.0 | 894 260.3 | 1022 308.3 | 1024 335.3 | 1280 563.0 | 1536 853.6
#   2048 1880 (TPI 2) / 1862 (RNS).  382 and 1018 have no run-4 CIOS case.
#
# Run this on an IDLE GPU with at least 8 GB free.  Run 4 shared the device
# with two other jobs at up to 83% utilization and 2.7 GB free, which is why
# none of its sub-10% comparisons could be used and why one case died in
# cudaMalloc.  The summary now records free memory per case.
ALL="256 382 506 510 512 634 638 640 762 766 768 890 894 896 1018 1022 1024"
VARIANTS=(
"prod|prod|$ALL 1280 1536 2048|||"
"k12|cios|762 766 768|-DGMONT_LOOP_K=12||"
"k4|cios|382 510 638|-DGMONT_LOOP_K=4||"
"il2|cios|894 896 1022 1024|-DGMONT_INTERLEAVE=2||"
"il1|cios|766 768|-DGMONT_INTERLEAVE=1||"
"lazy6|cios|506 634 762 890 1018|-DGMONT_LAZY6=1||"
"tpi64|cios|2048|-DGMONT_TPI_64=2||"
"wave2|prod|766 1022||-waves 2|prod"
"rns|rns|1536 2048|||"
)

trim() { local x="$*"; x="${x#"${x%%[![:space:]]*}"}"; echo "${x%"${x##*[![:space:]]}"}"; }

die() { echo "$*" >&2; exit 2; }
[[ $# -le 2 && $DEV =~ ^(0|[1-9][0-9]*)$ && $SM =~ ^[1-9][0-9]*$ ]] || die "Expected [--gpu N] [SM] [GMP_PREFIX]"
for n in "$JOBS" "$B1" "$REPS"; do [[ $n =~ ^[1-9][0-9]*$ ]] || die "JOBS, B1 and REPS must be positive integers"; done
for o in $ONLY; do
    [[ " ${VARIANTS[*]%%|*} " == *" $o "* ]] || die "Unknown variant $o"
done
[[ -z "$GMP" || ( -f "$GMP/include/gmp.h" && -f "$GMP/lib/libgmp.a" ) ]] || die "GMP prefix must contain include/gmp.h and lib/libgmp.a"
[[ $OFFLINE == 0 || $OFFLINE == 1 ]] || die "OFFLINE must be 0 or 1"
for tool in "$NVCC" make timeout tar; do command -v "$tool" >/dev/null || die "Missing $tool"; done
OUT=exp_out_$(date +%Y%m%d_%H%M%S)_gpu${DEV}_$$
BIN=bin/$OUT
mkdir "$OUT" && mkdir -p "$BIN" || die "Cannot create run directories"
LOG="$OUT/run_log.txt"
note() { echo "== $*" | tee -a "$LOG"; }
note "run 4 OFFLINE=$OFFLINE start $(date) SM=$SM JOBS=$JOBS B1=$B1 DEV=$DEV REPS=$REPS ONLY=${ONLY:-all}"
cp exp_run.sh EXP_README.md "$OUT/" || die "Cannot save settings"
if (( OFFLINE )); then
    "$NVCC" --version > "$OUT/env.txt"
else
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
fi

if [ -n "$GMP" ]; then
    CPP=("-I$GMP/include"); LIBS=("$GMP/lib/libgmp.a" -lm); MK=("GMP_PREFIX=$GMP")
else
    CPP=(); LIBS=(-lgmp -lm); MK=()
fi
make -B SM="$SM" "${MK[@]}" grns_setup_gpu.o grns_edw_gpu.o >> "$LOG" 2>&1 || die "Host build failed, see $LOG"

want() { [ -z "$ONLY" ] && return 0; for o in $ONLY; do [ "$o" = "$1" ] && return 0; done; return 1; }

# ---- builds (parallel) ----------------------------------------------------
build_one() {
    local name="$1" kind="$2" sizes="$3" flags="$4" sel b n
    if [ "$kind" = rns ]; then
        sel="-DGMONT_NONE=1 -DGRNS_BANDSEL"
        for b in $sizes; do sel="$sel -DGRNS_BAND_$b=1"; done
    elif [ "$kind" = dpf ]; then
        sel="-DGRNS_NO_RNS=1 -DGMONT_LSEL"
        for b in $sizes; do
            for n in 3 5 8 10 13 15 18 20 25 30 40; do
                if [ $((52 * n - 2)) -ge "$b" ]; then
                    case " $sel " in *" -DGDPF_N_$n=1 "*) ;; *) sel="$sel -DGDPF_N_$n=1";; esac
                    break
                fi
            done
        done
    elif [ "$kind" = prod ]; then
        # the production configuration: no GMONT_LSEL, so every compiled L is
        # emitted and each one picks its own rows/trip and products in flight
        # from the table in gmont.h.  The RNS kernels are left out to keep the
        # build within one nvcc; they are separate kernels, so excluding them
        # does not change a single instruction of the CIOS code being timed.
        sel="-DGRNS_NO_RNS=1"
    else
        sel="-DGRNS_NO_RNS=1 -DGMONT_LSEL"
        for b in $sizes; do
            local def="-DGMONT_L_$(( (b + 127) / 128 * 4 ))=1"
            [[ " $sel " == *" $def "* ]] || sel="$sel $def"
        done
    fi
    local t0=$(date +%s)
    "$NVCC" -O3 -arch=sm_$SM -lineinfo -Xptxas -v -DGRNS_Y_MAXS=40 "${CPP[@]}" $sel $flags \
        -o "$BIN/grns_gpu_$name" grns_gpu.cu grns_setup_gpu.o grns_edw_gpu.o "${LIBS[@]}" \
        > "$OUT/build_$name.txt" 2>&1
    local rc=$?
    if (( rc == 0 )) && [[ -x "$BIN/grns_gpu_$name" ]]; then touch "$BIN/$name.ok"; fi
    echo "build $name: exit $rc, $(( $(date +%s) - t0 )) s  [$sel $flags]" >> "$LOG"
}
note "building variants ($JOBS at a time)"
running=0
# Start the large builds early. Keep the timing order independent of scheduling.
BUILD_ORDER=()
for group in heavy regular; do
    for v in "${VARIANTS[@]}"; do
        case "${v%%|*}" in
            prod|tpi2|fpwide|rns|yfp|ycol|yboth) size=heavy;;
            *) size=regular;;
        esac
        [[ $size == "$group" ]] && BUILD_ORDER+=("$v")
    done
done
for v in "${BUILD_ORDER[@]}"; do
    IFS='|' read -r name kind sizes flags rflags binof <<< "$v"
    name=$(trim "$name")
    if ! want "$name"; then
        case "$name" in
            prod) want wave2 || continue;;    # wave2 reuses the prod binary
            *) continue;;
        esac
    fi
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
finish_run() {
    note "done $(date)"
    cat "$SUM" | tee -a "$LOG"
    tar czf "$OUT.tar.gz" "$OUT" || die "Archive failed; results remain in $OUT"
    echo "send back: $(pwd)/$OUT.tar.gz"
    if (( failed )); then echo "Some tests failed. Please return the archive for diagnosis."; exit 1; fi
    exit 0
}
SUM="$OUT/summary.txt"
if (( OFFLINE )); then
    : > "$SUM"
    for f in "$OUT"/build_*.txt; do
        build=${f##*/build_}; build=${build%.txt}
        if [[ -f "$BIN/$build.ok" ]]; then
            echo "$build BUILT" >> "$SUM"
        else
            echo "$build FAILED" >> "$SUM"
            failed=1
        fi
    done
    finish_run
fi

# ---- runs (sequential: one GPU) --------------------------------------------
# Timings are only comparable on an otherwise idle GPU.  Recorded per run: the
# GPU's utilization and the number of other compute processes on it (counts
# only, nothing that identifies them).
gpu_busy() {
    local n u m
    n=$(nvidia-smi -i "$BUS" --query-compute-apps=pid --format=csv,noheader 2>/dev/null | grep -c .)
    u=$(nvidia-smi -i "$BUS" --query-gpu=utilization.gpu --format=csv,noheader,nounits 2>/dev/null | tr -d ' ')
    m=$(nvidia-smi -i "$BUS" --query-gpu=memory.free --format=csv,noheader,nounits 2>/dev/null | tr -d ' ')
    [[ $u =~ ^[0-9]+$ ]] || u=unknown
    [[ $m =~ ^[0-9]+$ ]] || m=unknown
    echo "$n $u $m"
}
read -r nb ub mb <<< "$(gpu_busy)"
if [ "${nb:-0}" -gt 0 ] || [[ $ub != unknown && $ub -gt 5 ]]; then
    note "WARNING: GPU not idle before the runs ($nb other compute processes, ${ub}% utilization);"
    note "         timings will be inflated and noisy.  Best run when nothing else uses the GPU."
    note "         Run 4 was measured this way and its sub-10% comparisons could not be used."
fi
if [[ $mb != unknown && $mb -lt 8192 ]]; then
    note "WARNING: only ${mb} MB of device memory free.  The window table needs ~540 MB a wave at"
    note "         1024 bits and ~1.1 GB at 2048; the driver narrows the window to fit, which"
    note "         changes the work per curve and makes sizes incomparable."
fi
chain_us() { sed -n 's/.*, \([0-9.]*\) us\/curve chain.*/\1/p' "$1"; }
CSV="$OUT/chain_results.csv"
echo "variant,bits,check,min_us,median_us,max_us,chain_regs,chain_stack_bytes,table_regs,table_stack_bytes,blocks_per_sm,curves,wave_size,window,mixed" > "$CSV"
printf "%-7s %5s  %-6s %-34s %5s %6s %4s %10s %10s %10s  %s\n" variant bits check config regs stack blk "min us/c" "med us/c" "max us/c" "procs/util%/free MB at start" > "$SUM"
for v in "${VARIANTS[@]}"; do
    IFS='|' read -r name kind sizes flags rflags binof <<< "$v"
    name=$(trim "$name"); kind=$(trim "$kind"); binof=$(trim "$binof"); want "$name" || continue
    exe="$BIN/grns_gpu_${binof:-$name}"
    if [[ ! -x "$exe" || ! -f "$BIN/${binof:-$name}.ok" ]]; then
        failed=1
        for b in $sizes; do echo "$name,$b,BUILD_FAILED,,,,,,,,,,,," >> "$CSV"; done
        printf "%-7s %5s  %s\n" "$name" "-" "NO BINARY (see build_${binof:-$name}.txt)" >> "$SUM"
        continue
    fi
    rf="$(trim "$rflags")"; [ "$kind" = rns ] && rf="$rf -rns"; [ "$kind" = dpf ] && rf="$rf -dpf"
    for b in $sizes; do
        f="$OUT/run_${name}_$b.txt"
        note "run $name $b"
        read -r nb ub mb <<< "$(gpu_busy)"
        echo "gpu at start: $nb other compute processes, ${ub}% utilization, ${mb} MB free" > "$f"
        case $kind in cios|prod) engine=mont;; dpf) engine=dpf;; rns) engine=yao;; esac
        chk=PASSED
        for ((r = 1; r <= REPS; r++)); do
            check=""
            (( r == 1 )) && check="-check"
            rc=0
            # the run flags go AFTER the mode and its size: do_prof only scans
            # argv from the mode word on, so a -waves before `prof` became the
            # mode itself and the binary exited 0 without running anything
            # (run 4 lost wave2 and big2, four cases, exactly this way).  main()
            # strips -d / -rns / -dpf / -occ from any position, so those are
            # unaffected either way.
            timeout 1800 "$exe" -d "$DEV" prof "$b" $check -b1 "$B1" $rf >> "$f" 2>&1 || rc=$?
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
        stk=$(echo "$kl" | sed -n 's/.*chain [0-9]* regs, \([0-9]*\) B stack.*/\1/p')
        blk=$(echo "$kl" | sed -n 's/.* \([0-9]*\) blocks\/SM.*/\1/p')
        treg=$(echo "$kl" | sed -n 's/.*table \([0-9]*\) regs.*/\1/p')
        tstk=$(echo "$kl" | sed -n 's/.*table [0-9]* regs, \([0-9]*\) B stack.*/\1/p')
        shape=$(sed -n 's/^prof .* T=[0-9]*: \([0-9]*\) curves (wave \([0-9]*\) .*w<=\([0-9]*\), mixed=\([01]\).*/\1,\2,\3,\4/p' "$f" | sort -u)
        mn=; med=; mx=
        if [[ $chk == PASSED && $shape =~ ^[0-9]+,[0-9]+,[0-9]+,[01]$ && -n $stk && -n $regs && -n $blk ]]; then
            read -r mn med mx < <(chain_us "$f" | sort -g | awk '{v[NR]=$1} END {printf "%.2f %.3f %.2f\n", v[1], (v[int((NR+1)/2)]+v[int((NR+2)/2)])/2, v[NR]}')
        else
            failed=1; chk=FAILED; shape=,,,
        fi
        echo "$name,$b,$chk,$mn,$med,$mx,$regs,$stk,$treg,$tstk,$blk,$shape" >> "$CSV"
        printf "%-7s %5s  %-6s %-34s %5s %6s %4s %10s %10s %10s  %s\n" "$name" "$b" "${chk:-?}" "${cfg:-?}" "${regs:-?}" "${stk:-?}" \
            "${blk:-?}" "${mn:-?}" "${med:-?}" "${mx:-?}" "$nb/$ub/$mb" >> "$SUM"
    done
done

# pipe microbenchmark (FP64 52-bit vs IMAD.WIDE 32-bit products, alone and
# mixed) and the older MAC / barrier micro numbers, from any built binary
for v in prod "${VARIANTS[@]%%|*}"; do
    v=$(trim "$v")
    if [[ -x "$BIN/grns_gpu_$v" && -f "$BIN/$v.ok" ]]; then
        note "micro ($BIN/grns_gpu_$v)"
        timeout 600 "$BIN/grns_gpu_$v" -d "$DEV" micro > "$OUT/micro.txt" 2>&1 || failed=1
        break
    fi
done

finish_run
