# GPU Edwards ECM stage 1, run 3

On Linux or WSL2 with CUDA nvcc, a compatible driver, Bash 4.3+, Make, a C/C++ toolchain,
GNU coreutils, tar and GMP development files, extract and run on e.g. CUDA device 2:

    tar xzf grns_exp_pkg.tar.gz
    cd gpurns
    bash exp_run.sh --gpu 2

Defaults are CUDA device 0, SM 80 (A100), system GMP, B1=50000, three repeats
and four concurrent builds. For a custom static GMP prefix use
`bash exp_run.sh --gpu 2 80 /opt/gmp`. The original `DEV=2 bash exp_run.sh 80`
also works. Use the CUDA ordinal visible to the process. If CUDA_VISIBLE_DEVICES
exposes only one card, select 0. The probe maps that ordinal to a PCI bus ID
for nvidia-smi. No GPU settings are changed. Prefer an idle card.

The script checks the selected GPU, builds variants in parallel and runs them
sequentially. Set JOBS=2 if compiler memory is limited. NVCC, B1 and REPS
are environment overrides. To run a subset use e.g.
`ONLY="base ilp2 dpf" JOBS=2 bash exp_run.sh --gpu 1`.
Run concurrent experiments in separate extractions to avoid sharing host objects.

Return the printed **exp_out_*.tar.gz**. The corresponding directory contains
summary.txt (min/max chain microseconds per curve), run_log.txt (build flags),
env.txt, spills.txt (static ptxas reports for chain kernels), full build logs,
per-case output, micro.txt and the runner. Per-case output includes the effective
rows per trip for Montgomery kernels. Stack and spill sizes are compiler data,
not measurements of memory traffic. Binaries stay under bin/ outside the archive.

Each case starts with a 1024-curve B1=2000 check against the host, affine oracle
and planted factor. The timed runs use a fixed seed and one resident wave with
the default mixed affine table at B1=50000. Chain timings exclude host setup.
The runner checks device, engine, size, exit status and timing count. A bad
case is marked FAILED without valid timings. Other cases continue. Exit 1 after
archiving means partial failure, please still return the archive. Exit 2 means
a setup or packaging failure.

## Matrix

| Variant | Experiment |
|---|---|
| base | 8 warps/block, TPI 1 through L=16 then 2, unrolled through L=28, K=8 at L=32. Includes exact 256/512/768/1024 and matched lazy6 controls. |
| rns | Yao RNS at those four exact sizes |
| dpf | FP64 52-bit products with corrected -dpf dispatch |
| ilp1, ilp2, ilp3 | Limit independent products per inline group. Base allows four. |
| t1ilp1, t1ilp2 | TPI 1 at 638/766/894 bits with one or two products per group |
| dual2, dual4, dual8 | TPI 1, two products per group, even/odd dual accumulators rolled by 2/4/8 rows. Compare to ilp2 at 510 and t1ilp2 above. |
| k6, k7 | TPI 2, six rows at 766 bits and seven at 894 |
| k4, unr | L=32 controls for base K=8 at 1022 and 1024 bits |
| lazy6 | Skip reduction after Edwards sums at 250/378/506/762/1018 bits. Compare with base at identical sizes. |
| wpb16 | 16 warps/block with launch bounds at 126/254 bits |

GMONT_LAZY6 is an Edwards experiment only. For N < R/64, point coordinates
and products are below 2N. Cached sums stay below 4N. In doubling C and H
are below 4N, G below 2N and F below 6N. In addition D is below 4N and
D+C below 6N. Every subtrahend is below 2N, so the existing borrow correction
suffices. Products below 36N^2 reduce below 2N. The check compares retained
values modulo N for this variant because redundant representatives may differ.
Other variants retain exact word comparisons.
