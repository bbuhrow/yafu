# Option-C experiment package

`exp_run.sh` builds every kernel variant below, then for each variant and band
runs a GPU correctness check and a timing, and packs everything into one
`exp_out_<date>.tar.gz` to send back. Linux / WSL2 only (bash, CUDA, GMP).

    chmod +x exp_run.sh
    ./exp_run.sh 80 /path/to/gmp        # SM (80 = A100), GMP_PREFIX (omit for system GMP)

Knobs (environment): `JOBS=4` parallel builds (each nvcc process needs a few GB
of RAM), `B1=50000`, `REPS=3` timed runs per variant and band (summary shows min and max), `ONLY="base c3"` to run a subset, `DEV=0`.

**Run it with nothing else on the GPU.** The first package ran next to another job and every time came out ~2.1x too long. The runner now records, per run, the GPU utilization and the number of other compute processes (counts only) and warns if the GPU is busy.

Time: the 12 variant builds dominate. Each compiles only the bands it needs
(`-DGRNS_BANDSEL`); a variant with the 2048 band takes about as long as one
normal `make gpu`. The GSPEC variants are the slowest (one code copy per warp:
about 18 minutes for the 1024 band alone on the dev box), so they build only
512 and 1024. The GPU part is a few seconds per variant and band.

`summary.txt` (also printed at the end) has one line per variant and band:
check result, registers, stack bytes, blocks/SM, us/curve (chain + table) and
chain-only us/curve. `run_<variant>_<band>.txt` and `build_<variant>.txt`
(with the ptxas resource report) have the details.

## Correctness

Every variant computes the same integers as the baseline, so results must be
bit-identical. `prof -check` runs the ecmc correctness pass for the band:
1024 lanes, N = p q, GPU state compared word for word with the host runner,
oracle mod N, planted-factor test. All variants except `CTAB` and `GSPEC`
(device-only) already pass the host test (`grns_edwc_test`) bit-identical in
all 18 configurations.

## Switches (all default off = the baseline)

| switch | what it changes |
|---|---|
| `GRNS_V_CWB=1` | word size 32 and its mask as compile-time constants in the Yao kernel (they were read from the parameter block, so every shift and mask was a variable one) |
| `GRNS_V_FOLD=1` | the reduction mod 2^(32s) - d as a fixed number of passes that shrink at compile time, instead of a data-dependent loop of full-length passes (no divergence) |
| `GRNS_V_ADDSUB=1` | channel add/sub as unsigned carry chains; the add folds from s + 1 words |
| `GRNS_V_CTAB=1` | tables at compile-time offsets in the constant bank (no table pointers in registers) |
| `GRNS_V_GSPEC=1` | with CTAB: the chain kernel is specialized per warp, so each warp's channel is a compile-time constant and table entries become constant-bank operands. One code copy per warp, so only the 512 and 1024 bands are built |
| `GRNS_CONST_TABS=0` | (existing switch) tables in global memory, read through L1, instead of the constant bank: for the 2048 band, whose ~9 KB of per-channel tables thrash the constant cache (profile: phase 2 = 73% of the time) |
| `GRNS_V_RW=2` | at most 2 products per barrier round instead of 4: twice the barriers, half the gather buffers and live accumulators |
| `GRNS_V_COLSCAN=1` | base-extension sums (phases 2 and 3) scanned by column across all channels: one carry chain per output channel instead of one per input channel added into 64-bit columns |
| `GRNS_V_SQR=1` | the doubling's square round uses a squaring channel product: cross products once, then doubled with the diagonal added (S(S+1)/2 MACs instead of S^2; only the channel products benefit) |
| `GRNS_LB_MINB=k` | `__launch_bounds__(32 T, k)`: ask ptxas to fit k blocks per SM (it may spill) |

`C3` in the variant names = CWB + FOLD + ADDSUB (the pure instruction cleanups).

Local sm_80 compile of the 1024 band (registers of the chain kernel): base 254,
C3 247, C3 + CTAB 255, C3 + RW = 2 249, C3 + CTAB + GSPEC 143 (fits 2 blocks per
SM with no spill), C3 + launch bounds 2: 128 with ~3 KB of spill. See
docs/gpu_ecm_rns_plan.md §14.
