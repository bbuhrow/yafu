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

## Current package: CIOS run 2 (occupancy and code size)

Run 1 (exp_out_20261210_0800, A100) showed CIOS 5.3x faster than RNS at 256
bits, 2.5x at 512, 1.7x at 768, and level at 1024 (448 vs 481 µs/curve). It
also showed two surprises:

- **Fewer resident warps per SM ran faster.** With 8 warps per block (one
  block/SM, 8 warps), 510 bits went from 172 to 120 µs/curve and 1022 bits
  from 655 to 452. With 2 warps per block (6 blocks of 2, 12 warps) the times
  matched 4 warps per block (3 blocks of 4) exactly. The count of resident
  warps decided it, not the block shape.
- **Fewer threads per curve was better at every size**: TPI 1 up to L = 16,
  TPI 2 above.

The suspected cause is the instruction cache. Every product of the doubling
and addition formulas is inlined, so the chain kernels are 140-350 KB of code,
more than the SM's instruction cache. Blocks drift to different places in the
code and evict each other's instructions. This package tests that directly.

New defaults: 8 warps per block, TPI 1 up to L = 16 (510 bits), 2 above, and
a rolled multiplier loop from L = 24 (766 bits) up. gmp-ecm's GPU code
(gchilders) has fully unrolled multipliers only up to L = 20 and loops above;
ours were fully unrolled at every L. The rolled loop does 4 rows of the CIOS
product per trip (`GMONT_LOOP_K`), so the kernel holds a few rows of code
per product instead of all of them; the price is a few register moves per
trip, and at TPI 1 the single-accumulator rows instead of the dual ones.

| variant | sizes | what it measures |
|---|---|---|
| `base` | 126 ... 1022, 1024 | the new defaults |
| `rns` | 256 512 768 1024 | the RNS kernels, same run, same GPU (the reference) |
| `occ1` | 254 510 766 1022 | `base` binary run with `-occ 1`: at most 1 block (8 warps) per SM |
| `wpb4` | 254 510 766 1022 | 4 warps per block, new TPIs, no cap |
| `wpb4o1` `wpb4o2` | 254 510 766 1022 | the `wpb4` binary capped at 1 / 2 blocks per SM: same code, 4 / 8 warps. The cleanest test of the instruction-cache theory |
| `wpb16` | 126 254 510 | 16 warps per block, registers capped by `__launch_bounds__` (may spill) |
| `ni` | 126 ... 1022, 1024 | `GMONT_NOINLINE=1`: one out-of-line product per config, called from every call site (about 10x less code; products no longer interleaved; argument copies per call) |
| `nio1` | 254 510 766 1022 | the `ni` binary with `-occ 1` |
| `ni4` | 254 510 766 1022 | `ni` with 4 warps per block |
| `ni1` | 638 766 894 1022 | `ni` with TPI 1 at L = 20-32 too (L 24-32 rolled; L = 20 unrolled and may spill) |
| `unr` | 766 894 1022 | fully unrolled at L 24-32 (the run-1 form, `GMONT_LOOP_MINL=99`): the comparison for the rolled loop |
| `lpk2` `lpk8` | 766 1022 | 2 / 8 rows per loop trip instead of 4 |
| `lp1` | 766 894 1022 1024 | TPI 1 at L 24-32 with the rolled loop (small code, no shuffles) |
| `lp12` | 382 510 638 | rolled loop from L = 12 (TPI 1 at L 12-16 then uses single-accumulator rows) |

`-occ K` (new `grns_gpu` argument) pads the dynamic shared memory until at
most K chain blocks fit on an SM. The padding is never used; it only limits
occupancy. The `blk` column shows the resulting blocks per SM.

How to read it, if the instruction-cache theory holds:
- `wpb4o1` / `wpb4o2` beat `wpb4` (fewer warps, same code, faster).
- `ni` gains most where the inlined code is largest, and `nio1` gains little
  over `ni` (small code leaves nothing to thrash).
If it does not hold, `wpb4o1` / `wpb4o2` are slower than `wpb4` and `ni` is
slower than `base`.

Time: builds run `JOBS` at a time. `base` and `wpb4` (TPI 1 at L = 16, all L)
take longest, about 20-30 min; the `ni` builds are quick. Variants that reuse
a binary are not built. The GPU part is a few seconds per size and repeat.

`summary.txt` (also printed at the end) has one line per variant and size:
check result, the config (L, TPI, fs; this column was `?` in run 1, now
fixed), registers, stack bytes, blocks/SM, and the min and max chain µs/curve
over the repeats. `run_<variant>_<bits>.txt` and `build_<variant>.txt` (with
the ptxas resource report) have the details.

## Correctness

`prof <bits> -check` runs the ecmc correctness pass for that size first:
1024 curves, N = p q, GPU state compared word for word with the host runner
(gmont.h reference arithmetic), oracle mod N, planted-factor test. All 49
checks passed in run 1. New in this run and only checkable on the GPU: the
out-of-line product (`ni*`) and the `-occ` padding. A `FAILED` check means the
variant's timing is meaningless; please send the package anyway.

## CIOS switches

| switch | default | what it does |
|---|---|---|
| `GMONT_TPI_<L>` | 1 (L <= 16), 2 (L >= 20) | threads per curve for L words |
| `GMONT_WPB` | 8 | warps per block |
| `GMONT_V_DUAL` | 1 | TPI 1: dual (even/odd position) accumulators |
| `GMONT_V_PTX` | 1 | rows as PTX `mad.lo.cc / madc.hi.cc` chains (0: portable C) |
| `GMONT_V_SQR` | 0 | TPI 1: squaring product in the doubling |
| `GMONT_OUTER_UNROLL` | 0 | TPI > 1: unroll the loop over the y words' ranks |
| `GMONT_NOINLINE` | 0 | 1: products out of line, one copy per config |
| `GMONT_LOOP_MINL` | 24 | L at and above which the multiplier is a rolled loop (99: never) |
| `GMONT_LOOP_K` | 4 | rows per trip of the rolled loop (2 or 1 if it does not divide the words per thread) |
| `GRNS_LB_MINB` | 0 | > 0: `__launch_bounds__(TPB, K)` on the Edwards kernels |
| `GRNS_NO_RNS` | 0 | 1: build without the option-C RNS kernels |
| `GMONT_NONE` | 0 | 1: build without CIOS (RNS only) |

Run time: `grns_gpu run <N>` and `prof <bits>` use CIOS up to 1024 bits and
RNS above; `-rns` forces RNS; `-occ K` caps the chain kernel at K blocks per SM.

## RNS switches (unchanged)

The RNS defaults are the winners of the earlier packages
(docs/gpu_ecm_rns_plan.md §14): `GRNS_V_CWB`, `GRNS_V_FOLD`, `GRNS_V_ADDSUB`,
`GRNS_V_COLSCAN` = 1, `GRNS_CT_MAXW` = 1024 (tables in the constant bank up to
the 1024-bit band), `GRNS_LB_MINB` = 0.
