# Option-C experiment package

`exp_run.sh` builds every kernel variant listed in it, then for each variant and
band runs a GPU correctness check and timings, and packs everything into one
`exp_out_<date>.tar.gz` to send back. Linux / WSL2 only (bash, CUDA, GMP).

    chmod +x exp_run.sh
    ./exp_run.sh 80 /path/to/gmp        # SM (80 = A100), GMP_PREFIX (omit for system GMP)

Knobs (environment): `JOBS=4` parallel builds (each nvcc process needs a few GB
of RAM), `B1=50000`, `REPS=3` timed runs per variant and band (summary shows
min and max), `ONLY="const"` to run a subset, `DEV=0`.

**Run it with nothing else on the GPU.** The runner records, per run, the GPU
utilization and the number of other compute processes (counts only) and warns
if the GPU is busy.

## Current package: table placement crossover

Two builds of the default kernels over all 10 bands (256 ... 2048 bits):
`const` puts every band's tables in the constant bank, `global` puts them in
global memory. The A100 results so far: the constant bank is 7% faster at 1024
bits (3.3 KB of tables) and 2.4x slower at 2048 bits (10 KB). This run finds
the crossover, which sets the default `GRNS_CT_MAXW`. Result: 1024 bits is
the largest band that is faster with the constant bank, so the default is now
1024 words (constant up to the 1024-bit band, global from 1280 bits).

Table words per band: 256: 162, 512: 366, 640: 441, 768: 570, 896: 696,
1024: 833, 1280: 1092, 1536: 1393, 1792: 2166, 2048: 2568.

Time: each build compiles all 10 bands, about as long as one normal `make gpu`.
The GPU part is a few seconds per band and repeat.

`summary.txt` (also printed at the end) has one line per variant and band:
check result, table placement, registers, stack bytes, blocks/SM, and the min
and max chain µs/curve over the repeats. `run_<variant>_<band>.txt` and
`build_<variant>.txt` (with the ptxas resource report) have the details.

## Correctness

`prof -check` runs the ecmc correctness pass for the band: 1024 lanes,
N = p q, GPU state compared word for word with the host runner, oracle mod N,
planted-factor test. Table placement does not change any integer computed.

## Switches

The defaults are the winners of the earlier packages (docs/gpu_ecm_rns_plan.md
§14). Setting one to 0 restores the old code for comparison.

| switch | default | what it does |
|---|---|---|
| `GRNS_V_CWB` | 1 | word size 32 and its mask as compile-time constants |
| `GRNS_V_FOLD` | 1 | reduction mod 2^(32s) - d as a fixed number of passes that shrink at compile time (no data-dependent loop) |
| `GRNS_V_ADDSUB` | 1 | channel add/sub as unsigned carry chains; the add folds from s + 1 words |
| `GRNS_V_COLSCAN` | 1 | base-extension sums scanned by column across all channels: one carry chain per output channel |
| `GRNS_CT_MAXW` | 1024 | a band's tables go to the constant bank if they total at most this many words, else to global memory |
| `GRNS_CONST_TABS` | 1 | 0: no band uses the constant bank |
| `GRNS_LB_MINB` | 0 | k > 0: `__launch_bounds__(32 T, k)` on the chain kernel |

Removed after measurement: per-warp specialization (instruction-cache
overflow, 4x slower), compile-time constant-table offsets (no gain), 2-product
rounds (barriers cost < 1%), squaring channel product (no measurable gain).
