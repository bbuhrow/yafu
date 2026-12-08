# Task: register reduction for the large Yao option-C kernels (2 blocks/SM)

**Goal.** Cut the register footprint of the large-`s` Yao option-C stage-1 chain
kernels so the A100 can run **2 blocks/SM** instead of 1, roughly doubling
occupancy. This is the single biggest lever we have for the large sizes.

**Why.** Measured on the A100 (one wave, real B1): at 2048 bits our kernel is
~104 ms/curve vs ~44 ms/curve for gpu-ecm with CGBN — 2.4x slower. It is **not**
an arithmetic-volume problem: our Yao mulmod at 2048 is 4488 word-MACs vs CGBN's
~8200 (Montgomery CIOS, 64 words), and both do the same number of mulmods per
curve. The loss is occupancy. `k_edwc_chain<R>` for n=6 s=11 is pinned at the
255-register cap with a small spill, so it runs **1 block/SM = 6 warps/SM (~9%
occupancy)**, and 6 warps cannot hide the latency of the two per-mulmod base
extensions (each is a cross-warp shared-memory `xi` gather plus barriers). CGBN
runs at far higher occupancy and hides its larger arithmetic behind many warps.

**Target configs** (all in `GRNS_YAO_CONFIGS`, `grns_edw_drv.h`):
`CYao<6,11,1,1,1,12,1,0>` (2048), `CYao<6,10,1,1,1,11,1,0>` (1792),
`CYao<7,7,1,1,1,9,0,1>` (1536). The small configs (s <= 5: 640/768/896/1024) are
already register-clean and run well — do not regress them.

**Register budget (A100, 65536 regs/SM).** Block = `32*n` threads (GC=1), so:
- 2048/1792 (n=6, 192 thr/blk): 2 blocks need **<= 170 regs/thread** (now 255).
- 1536 (n=7, 224 thr/blk): 2 blocks need **<= 146 regs/thread**.
Shared memory is **not** the blocker: 2048 uses 67.6 KB/block, so 2 blocks =
135 KB < the A100's 164 KB opt-in cap. Registers are the sole limiter.

## Where the registers are (`arith/gpurns/grns_edw_ops_c.h`)

1. The fully-unrolled comba: `cw_chmul`, `cw_cmul_dig`, `cw_row_acc`, `cw_fold`.
   At s=11 the unrolled column/product scans keep many partial products live at
   once.
2. The fully-inlined round body: `CYao::mul<CNT>`, `edw_dbl_c`, `edw_add_cq`.
   The two rounds of a point op expand into one giant live range of `V`
   temporaries.

## Approach (must stay bit-identical)

The exactness rule (`grns_core.h`) must hold: results stay a function of the
exact integer sums, in the unique base-2^32 digit order. The `CAcc` 96-bit
accumulator and `ca_mac` / `ca_emit` / `ca_add` carry chain **do not change** —
only loop structure and inlining change, so every residue is identical.

1. **Roll the comba column loops.** Replace the full unroll in `cw_chmul`,
   `cw_cmul_dig`, `cw_row_acc`, `cw_fold` with real loops (or `#pragma unroll 1`,
   or a small bounded unroll factor) over output columns and over the product
   terms within a column. ptxas then reuses registers across iterations instead
   of holding every partial. The arithmetic performed is identical.
2. **De-inline the per-channel mulmod core.** Make the inner per-channel product
   (the body `CYao::mul` runs per channel group) a `__noinline__ __device__`
   helper so the two rounds don't both fully expand. Keep the round/barrier
   structure (2 rounds, 4 barriers per point op) exactly as is.
3. **Make rolling a compile-time choice.** Add a `ROLL` template parameter to
   `CYao` (or a per-config macro), default off, on for the s >= 7 configs via
   `GRNS_YAO_CONFIGS`. Small-s configs keep the full unroll where it already
   wins; only the large kernels pay the loop overhead in exchange for 2x
   occupancy. (If one global setting turns out fine for all sizes, that is
   simpler — measure both.)

## Verification (required)

1. **Bit-identical.** `make grns_edwc_test && ./grns_edwc_test` must still PASS
   (it compares option C to option A across all bands and runs the oracle), and
   again with `GRNS_EDW_MIXED=1 ./grns_edwc_test` (mixed-addition path). No lane
   may differ.
2. **Registers / occupancy.** Build `make gpu SM=80` with `-Xptxas -v` and record
   the chain-kernel register + spill counts for n=6 s=11, n=6 s=10, n=7 s=7,
   before and after. Confirm `cudaOccupancyMaxActiveBlocksPerMultiprocessor`
   returns 2 for the targeted configs (the `GpuCRunner` prologue already queries
   it and prints blocks/SM).
3. **Timing.** `./grns_gpu ecmc` on the A100: compare us/curve at 2048 / 1792 /
   1536 before vs after (expect a large step at 2048 if 2 blocks/SM lands), and
   confirm 640 / 1024 did not regress.

## Scope / notes

- Touch only `grns_edw_ops_c.h` (option-C device arithmetic) and, if a `ROLL`
  flag is added, its wiring in `grns_edw_drv.h` / `grns_gpu.cu`. Do **not** change
  the host engines, `grns_edw_ops.h` (option A), or the RNS setup.
- Separate, later lever (do not do here): re-tuning `n` for GPU time rather than
  MAC count. n=7 at 2048 is the only "free" neighbor (s=10, still cB/cC=1/1,
  +1.4% MACs); n >= 8 hits cB/cC=2/2 and the extension cost jumps. Register
  reduction composes with that — freeing registers may let a better occupancy
  point be chosen afterward.
- Deliverable: the modified header, bit-identical, with the before/after
  register + occupancy + us/curve table for the three large configs.
