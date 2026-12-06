#!/bin/bash
# Build vecrho_bench per ISA: ifma (AVX-512 IFMA), f (AVX-512F, FP-emulated
# products), avx2 (AVX2 + FMA cores; the add/sub helpers are plain C).
#   build.sh [OUTDIR]       (default: arith/vecrho)
set -e
cd "$(dirname "$0")"
OUT=$(realpath -m "${1:-.}")
R=$(realpath ../..)
G=$(realpath $R/../gmp-install/wsl/6.2.1)
INC="-I$R/factor -I$R/arith/vecmont -I$G/include"
SRC="vecrho_bench.c $R/factor/vecrho.c $R/arith/vecmont/vecarith52_tmpl.c"
for isa in ifma f avx2; do
    case $isa in
        ifma) D="-O2 -march=native -DUSE_AVX2 -DUSE_BMI2 -DUSE_AVX512F -DIFMA";;
        f)    D="-O2 -march=native -DUSE_AVX2 -DUSE_BMI2 -DUSE_AVX512F";;
        avx2) D="-O2 -mavx2 -mfma -mbmi -mbmi2 -DUSE_AVX2 -DUSE_BMI2";;
    esac
    gcc $D -frounding-math -Wall $INC -o $OUT/vecrho_bench_$isa $SRC $G/lib/libgmp.a -lm
done
echo built in $OUT
