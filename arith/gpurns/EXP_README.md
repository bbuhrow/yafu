# GPU stage-1 experiment package (CIOS Montgomery vs RNS)

`exp_run.sh` builds every kernel variant listed in it, then for each variant and
size runs a GPU correctness check and timings, and packs everything into one
`exp_out_<date>.tar.gz` to send back. Linux / WSL2 only (bash, CUDA, GMP).

    chmod +x exp_run.sh
    ./exp_run.sh 80 /path/to/gmp        # SM (80 = A100), GMP_PREFIX (omit for system GMP)

Knobs (environment): `JOBS=4` parallel builds (each nvcc process needs a few GB
of RAM), `B1=50000`, `REPS=3` timed runs per variant and size (summary shows
min and max), `ONLY="base rns"` to run a subset, `DEV=0`.

**Run it with nothing else on the GPU.** The runner records, per run, the GPU
utilization and the number of other compute processes (counts only) and warns
if the GPU is busy.

## Current package: first CIOS measurements

The new engine `CMont<L, TPI, FS>` (arith/gpurns/gmont_ops_c.h, plan in
docs/gpu_ecm_cios_plan.md §9) runs the same Edwards stage 1 (curves, wNAF,
tables, formulas, checks) on word-serial Montgomery arithmetic. Configs every
128 bits up to 1024 (L = 4, 8, ..., 32 words). Sizes are given in bits:
`32 L - 2` uses the lazy engine (FS = 0: two spare bits, values < 2N, no final
subtraction), `32 L` the full-size one (FS = 1), so `1022` vs `1024` compares
the two at L = 32.

| variant | sizes | what it measures |
|---|---|---|
| `base` | 126 ... 1022, 1024 | defaults: TPI 1 (L 4, 8), 2 (L 12-20), 4 (L 24-32); dual accumulators at TPI 1; PTX rows |
| `rns` | 256 512 768 1024 | the RNS kernels (current defaults), same run, same GPU: the reference (A100 earlier: 512: 215, 1024: 481 µs/curve) |
| `tpi1` `tpi2` `tpi4` `tpi8` | per variant | threads per curve. With `base` this gives each L at 2-3 TPI values: pick the best per L |
| `dual0` | 126 254 382 | TPI 1 with the older single-accumulator rows (SASS showed one register move per multiply-add there) |
| `ptx0` | 126 ... 1022 | rows in portable 64-bit C instead of PTX carry chains |
| `sqr` | 126 254 382 | TPI 1 with a squaring product for the doubling's 4 squares |
| `wpb2` `wpb8` | 254 510 1022 | 64 / 256 threads per block instead of 128 |
| `unroll` | 382 ... 1022 | TPI > 1 with the outer CIOS loop unrolled too (more code, fewer loop overheads) |

What to look at first: the `base` vs `rns` lines at 256/512/768/1024 (the
answer to "is CIOS faster here"), then per L the fastest TPI, then the
switches. TPI 1 is fully unrolled, so its kernels grow as L^2: at L = 12-16
(in `tpi1`, `dual0`, `sqr`) builds are slow and the code may be
instruction-cache bound, which is part of what is measured. (A TPI 1 build at
L = 32 did not finish in 45 minutes here, so it is not in the package.)

Time: builds run `JOBS` at a time, each a few minutes up to ~30 min (TPI 1 at
the larger L). The GPU part is a few seconds per size and repeat.

`summary.txt` (also printed at the end) has one line per variant and size:
check result, the config (L, TPI, fs), registers, stack bytes, blocks/SM, and
the min and max chain µs/curve over the repeats. `run_<variant>_<bits>.txt` and
`build_<variant>.txt` (with the ptxas resource report) have the details.

## Correctness

`prof <bits> -check` runs the ecmc correctness pass for that size first:
1024 curves, N = p q, GPU state compared word for word with the host runner
(gmont.h reference arithmetic), oracle mod N, planted-factor test. **This is
the first time the CIOS PTX rows, shuffles and ballots run on a GPU**: the host
tests (gmont_test, grns_edwc_test) cover the algorithm exactly, but not the
device instructions. A `FAILED` check means the variant's timing is
meaningless; please send the package anyway.

## CIOS switches

| switch | default | what it does |
|---|---|---|
| `GMONT_TPI_<L>` | 1/2/4 (see above) | threads per curve for L words |
| `GMONT_WPB` | 4 | warps per block |
| `GMONT_V_DUAL` | 1 | TPI 1: dual (even/odd position) accumulators |
| `GMONT_V_PTX` | 1 | rows as PTX `mad.lo.cc / madc.hi.cc` chains (0: portable C) |
| `GMONT_V_SQR` | 0 | TPI 1: squaring product in the doubling |
| `GMONT_OUTER_UNROLL` | 0 | TPI > 1: unroll the loop over the y words' ranks |
| `GRNS_NO_RNS` | 0 | 1: build without the option-C RNS kernels |
| `GMONT_NONE` | 0 | 1: build without CIOS (RNS only) |

Run time: `grns_gpu run <N>` and `prof <bits>` use CIOS up to 1024 bits and
RNS above; `-rns` forces RNS.

## RNS switches (unchanged)

The RNS defaults are the winners of the earlier packages
(docs/gpu_ecm_rns_plan.md §14): `GRNS_V_CWB`, `GRNS_V_FOLD`, `GRNS_V_ADDSUB`,
`GRNS_V_COLSCAN` = 1, `GRNS_CT_MAXW` = 1024 (tables in the constant bank up to
the 1024-bit band), `GRNS_LB_MINB` = 0.
