#!/bin/bash
# Lane-for-lane comparison of the FFT and EDS stage 2 continuations with
# fixed sigmas.
# usage: cmp_eds.sh yafu_binary N B1 B2 nbatch [extra yafu args]
# For each batch (8 curves, sigma0 = 1000 + 8*b): runs the FFT continuation
# (-avxecm_stg2 1, no Brent-Suyama) and the EDS one (-avxecm_stg2 1
# -avxecm_eds), prints the stage-2 lanes found by each, and flags any FFT
# find the EDS run missed.  Each continuation rounds the requested B2 up, by
# different amounts: the EDS run is given the B2 the FFT run covered, so
# that it covers at least as much (an EDS-only find can then come from its
# small extra coverage, or from a failed inversion revealing the factor).
Y=$1; N=$2; B1=$3; B2=$4; NB=$5; shift 5
miss=0; extra=0; tot_f=0; tot_e=0
for ((b = 0; b < NB; b++)); do
    s=$((1000 + 8 * b))
    fo=$(timeout 600 $Y "ecm($N,8)" -B1ecm $B1 -B2ecm $B2 -sigma $s -v -v -threads 1 -avxecm_stg2 1 -avxecm_bs 0 -avxecm_fft "$@" 2>&1)
    f=$(echo "$fo" | grep -o "in stage 2 in thread [0-9]*, vec position [0-9]*" | awk '{print $NF}' | sort -n | tr '\n' ' ')
    B2c=$(echo "$fo" | grep -o "FFT stage 2: B2 = [0-9]*" | head -1 | awk '{print $NF}')
    [ -z "$B2c" ] && B2c=$B2
    e=$(timeout 600 $Y "ecm($N,8)" -B1ecm $B1 -B2ecm $B2c -sigma $s -v -v -threads 1 -avxecm_stg2 1 -avxecm_eds "$@" 2>&1 | \
        grep -o "in stage 2 in thread [0-9]*, vec position [0-9]*" | awk '{print $NF}' | sort -n | tr '\n' ' ')
    for l in $f; do
        tot_f=$((tot_f + 1))
        if ! echo " $e " | grep -q " $l "; then miss=$((miss + 1)); echo "  MISS: sigma0 $s lane $l (fft: $f / eds: $e)"; fi
    done
    for l in $e; do
        tot_e=$((tot_e + 1))
        if ! echo " $f " | grep -q " $l "; then extra=$((extra + 1)); echo "  EDS-only: sigma0 $s lane $l (fft: $f / eds: $e)"; fi
    done
done
echo "stage-2 finds: FFT $tot_f, EDS $tot_e; FFT finds missed by EDS: $miss; EDS-only finds: $extra"
