# GPU Edwards ECM, run 4

Extract into a fresh directory on the RHEL machine. For example, on the A100
with CUDA ordinal 0 and the GMP prefix used in run 3, run

    tar xzf grns_exp_pkg.tar.gz
    cd gpurns
    ./exp_run.sh --gpu 0 80 ../../../gmp-install/6.2.0-gcc/

The prefix is relative to the extracted gpurns directory. Omit it for system
GMP, or set GMP_PREFIX. For a prefix, include/gmp.h and lib/libgmp.a are
required. The Linux runner needs Bash 4.3+, nvcc, a compatible C/C++ toolchain,
Make, tar, GNU coreutils and awk. The GPU run needs an NVIDIA driver.
Use an idle GPU if available. Ordinals follow CUDA_VISIBLE_DEVICES.
The PCI bus ID connects the selected CUDA device to nvidia-smi monitoring.

The default runs 84 cases across 21 variants. It builds the selected binaries four at a time and benchmarks them
sequentially. The first invocation per case checks 1024 curves at B1=2000
against the host reference, affine oracle and planted factor. Each timed
invocation uses the same seed and B1=50000. This is GPU chain time only.
The check exercises the projective path by default. The timed workload uses
mixed additions. Keep GRNS_EDW_CHUNKED and GRNS_EDW_MIXED unset for comparability.

Send back the printed **exp_out_*.tar.gz**. The matching directory includes
summary.txt, chain_results.csv, raw case logs, build flags and ptxas logs,
spills.txt, device and toolkit information, and micro.txt. The CSV separates
chain and table resources and records the wave size, window cap and mixed flag.
Build failures, incorrect dispatches, failed checks and missing repetitions
do not produce valid timings. Exit 1 after packaging means a partial failure.
Return that archive too. Exit 2 indicates a setup or packaging failure.

## Options

* DEV=0, JOBS=4, REPS=3, B1=50000 and NVCC=nvcc are the defaults. --gpu
  overrides DEV. Reduce JOBS on memory-limited systems.
* Use `ONLY="large4 solo tpi2 dpf rns yfp" ./exp_run.sh --gpu 1 80 /opt/gmp`
  for a subset. ONLY names are space-separated. Dependent binaries build automatically.
* `OFFLINE=1 ONLY="k6 yfp" ./exp_run.sh 80 /opt/gmp` builds and links without
  a device. The archive reports build status and compiler resources only.
  The GPU run always rebuilds in a fresh bin subdirectory. Use separate
  extractions for concurrent runs because Make shares the host objects.

## Experiments

| Names | Comparison |
|---|---|
| dual4, large4, wide4 | TPI 1, two independent products, even/odd carry chains, four rows per trip. The first two split the build through 1024 bits. wide4 probes 1280. |
| solo, wide1 | One product at a time with the same four-row loop. Compare with dual4, large4 and wide4. |
| dual8, k6, k10, k12, k2 | Test loop lengths that exactly divide the number of words per thread. |
| lazy6 | Omit intermediate sum correction with six spare bits. Compare to dual4 or large4 at identical bit lengths. |
| wpb4 | Four-warps-per-block control for dual4 and large4. |
| wave2, big2 | Two resident waves with the identical dual4 or large4 binary. Compare window and mixed mode in the CSV. |
| tpi2 | Two threads per curve, single-accumulator CIOS and two products interleaved. The requested eight rows fall back to two at 1280 bits. |
| dpf, fpwide | FP64 Montgomery. Roll from five limbs, using the largest divisor at most four. fpwide uses 25, 30 and 40 limbs for 1280, 1536 and 2048 bits. |
| rns, yfp, ycol, yboth | Matched Yao baseline, FP64 channel products, independent integer dot products, and both changes together. |

## Arithmetic and interpretation

The Yao cases use the same basis, 32-bit storage, base extensions and folds.
GRNS_Y_FP52 packs each ordinary channel multiply into M = ceil(32 S / 52)
limbs. Each 52x52 product yields exact adjacent high/low halves using two
round-toward-zero FMAs and a subtraction. Each 64-bit column receives at most
2M halves. Even with M=25 the offset-corrected sum and carry fit in 58 bits.
Fixed offsets cancel modulo 2^64. One carry pass precedes conversion back to
32-bit words. GRNS_Y_COLUMNS computes each F1 or G1+G2 dot product independently
in 96 bits and merges the previous carry at the end. Table products and base
extension remain integer operations in all four variants.

GMONT_LAZY6 is specific to these Edwards formulas. For N < R/64, products
and point coordinates stay below 2N, cached sums below 4N and intermediate
sums below 6N. Each subtrahend is below 2N. Products below 36N^2 reduce below
2N. Compare retained values modulo N in this case and word-for-word elsewhere.

The accompanying offline_run4.csv is a preselection study on sm_80. Its
compiler spill sizes and static SASS counts are per generated function.
They do not measure dynamic traffic, achieved occupancy or throughput.
The WSL sweep used CUDA 13.1.115 and targeted the chain kernels via nvcc
PTX, ptxas and cuobjdump. The wide FP64 binary and the 1280-bit wide4
control also received full compile/link checks. The static counts include
alignment padding. CIOS labels dL_K_I_T_W encode words, requested loop
width, interleave limit, threads per curve and warps per block. The numeric
rows_per_trip field is the effective width. solo40 is wide1 at 1280 bits.
Yao yref is the runner's rns baseline.

Three-product interleaving and 16 warps per block were dropped after
the compiler reported 3780 and 12064 bytes of spill loads at 766 bits,
respectively. Single-product groups used 32 bytes at that size. The
1536-bit, two-product TPI 1 kernel also showed heavy spilling, so the
package retains a single-product TPI 1 probe there. Some rows cover both final-subtraction
modes from a single compile. Use the returned build logs for the binaries
actually timed. The earlier run 3 summary mixed the table stack with chain
registers. Use chain_results.csv for the separate values in run 4.
