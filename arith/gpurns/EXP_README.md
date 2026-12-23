# GPU Edwards ECM, run 5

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

The default runs 42 cases across 9 variants. It builds the selected binaries
four at a time and benchmarks them sequentially.

This run confirms a consolidated production build rather than searching. `prod`
is the artifact `make gpu` produces: one binary with every word count compiled,
each size taking its rows per trip and its products in flight from the per-L
table in `gmont.h`, which was filled from run 4's per-size winners. Every other
variant changes exactly one axis of that table and is timed at matched sizes.
What the run has to answer:

* Does `prod` match or beat run 4's best at each size? Those were, in us/curve:
  256 25.8, 510 77.6, 512 81.2, 638 119.1, 640 127.4, 766 174.7, 768 185.0,
  894 260.3, 1022 308.3, 1024 335.3, 1280 563.0, 1536 853.6, and at 2048 only
  1880 at TPI 2 or 1862 on RNS. 382 and 1018 bits have no run-4 CIOS case.
* `k12` against `prod` at L = 24. Run 4's K = 12 case timed 766 bits slower than
  768, which inverts the fs ordering every other variant shows, so it could not
  be used and K = 6 is the table's conservative entry.
* `tpi64` against `prod` at 2048 bits. Run 4 timed L = 64 only at TPI 2.
* `k4` and `il2` / `il1` against `prod`, to confirm on an idle GPU that the
  rows-per-trip and interleave crossovers in the table are real.
* `lazy6` against `prod` at the five sizes where its bound holds (32 L - 6
  bits). It is off in the table: run 4 measured it against a K = 4 build, so its
  gain is confounded with the loop width, and it lost at two of five sizes.

**Run this on an idle GPU with at least 8 GB free.** Run 4 shared the device
with two other jobs at up to 83% utilization and 2.7 GB free. That is why none
of its sub-10% comparisons could be used, and why one case passed its
correctness check and then died in cudaMalloc. The summary and each case log
now record free memory, and the runner warns before starting.

The first invocation per case checks 1024 curves at B1=2000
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
* Use `ONLY="prod k12 tpi64" ./exp_run.sh --gpu 1 80 /opt/gmp` for a subset.
  ONLY names are space-separated. Dependent binaries build automatically
  (`wave2` reuses the `prod` binary, so naming it builds `prod` too).
  `ONLY=prod` alone is the 20-case confirmation and is the run that matters.
* `OFFLINE=1 ONLY="prod k12" ./exp_run.sh 80 /opt/gmp` builds and links without
  a device. The archive reports build status and compiler resources only.
  The GPU run always rebuilds in a fresh bin subdirectory. Use separate
  extractions for concurrent runs because Make shares the host objects.

## Experiments

`prod` is the baseline for every row: the production build, no overrides. Each
control changes one entry of the per-L table for the whole build, and the runner
compiles it with only the word count its sizes need, so a control is a clean
single-axis comparison at matched bit lengths.

| Names | Comparison |
|---|---|
| prod | The production artifact: every L compiled, each taking its own rows per trip and products in flight from `gm_tune` in `gmont.h`. TPI 1 throughout. The 20 small sizes cover both final-subtraction modes at each word count; 1280, 1536 and 2048 cover the wide ones. |
| k12 | Twelve rows per trip at L = 24 against the table's six. Two trips instead of four, which is the pattern that won at L = 16 and L = 20. |
| k4 | Four rows per trip at L = 12, 16 and 20 against the table's six, eight and ten. The run-4 margin was 12% at L = 20; confirm it off a busy GPU. |
| il2 | Two products in flight at L = 28 and 32, where the table uses one. Run 4 put this 19% and 38% behind, from spill. |
| il1 | One product in flight at L = 24, where the table uses two: the other side of the same crossover. |
| lazy6 | Omit the intermediate sum correction. Only at 32 L - 6 bits, which is where its N < R/64 bound holds; anywhere else the guard fails and the engine takes the full-correction path regardless. |
| tpi64 | Two threads per curve at 2048 bits against the table's one. The only size where TPI 1 has never been timed. |
| wave2 | Two resident waves, same `prod` binary. Every configuration runs one block per SM and eight resident warps, so this asks whether more work in flight helps at all. Run 4 meant to measure it and never did: the runner put the flag before the mode word, and the binary took it as the mode and exited without running. |
| rns | The RNS Yao kernels at the two sizes where run 4 had them level with CIOS (849 vs 854 at 1536, 1862 vs 1880 at 2048). |

Dropped after run 4, with the reason:

* **FP64 (`dpf`, `fpwide`).** Lost at every size it was measured, from 13%
  behind at 256 bits to 36% at 1024, on an A100 at 1:2 FP64. The consumer
  targets are 1:32 or worse, so it cannot come back on those.
* **TPI 2 and above (`tpi2`).** Lost at 1022, 1024, 1280 and 1536 bits, and at
  1022 it carried no spill at all where TPI 1 spilled 400 bytes, so the
  shuffles cost more than the spill they remove. gchilders' gmp-ecm fork
  measures the same ordering across its whole range on this GPU: per curve-bit
  at 768 bits, TPI 1 0.00220, TPI 2 0.00264, TPI 4 0.00295, TPI 8 0.00368.
  `tpi64` keeps one case only because 2048 bits was never timed at TPI 1.
* **Yao channel variants (`yfp`, `ycol`, `yboth`).** FP64 channel products were
  20-45% behind; the independent integer dot products were level. Neither
  changed the standing of RNS against CIOS.
* **`wpb4`, `k2`, `dual4`/`large4`/`solo` as separate builds.** Superseded: the
  per-L table is what those sweeps were searching for.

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

The per-L table is a register-file result, so it does not transfer. One
product in flight wins from L = 28 because the second one no longer fits 255
registers and spills to local memory; on a part with a different register file
per SM, or a different maximum per thread, the crossover moves. Re-run this
package before trusting the table on anything but sm_80.

Memory is dominated by the window table, not the point state: EDW_NVAL(1 <<
(w - 2)) values of nw words for every curve in flight, which is 19 KB a curve
and 540 MB over a 27648-curve wave at 1024 bits. The driver now sizes the
window against what the device reports free and prints a line when it has to
narrow it. A narrowed window changes the work per curve, so two sizes whose
logs report different `w<=` are not comparable; check that line before reading
the timings.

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
