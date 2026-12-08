# GPU ECM stage 1: throughput ideas (handoff)

Every lever I can see for making stage 1 faster, ranked and grounded in what
this project has already measured. Context: `docs/gpu_ecm_rns_plan.md` (plan,
with Phase 0 microbenchmarks in section 8/10, option-A results in 11a, the
option-C design in 12 and its A100 results in 12.8), the driver in section 13.

Everything here must keep the invariant that made the port safe: the option-C
GPU result is **bit-identical** to the option-A host runner (the exactness rule
in `grns_core.h` -- a residue is a function of the exact sums only, so MACs may
be regrouped but not the fold schedule). `grns_edwc_test` (WSL, no GPU) is the
gate: run it after every change; a speedup that changes a single word is a bug.

## 0. Where we are (the numbers to beat)

A100, 6912 curves, B1=3000, option C (section 12.8), us/curve:

| config          | T  | us/curve | vs option A | kernel (chain)                 |
|-----------------|----|---------:|------------:|--------------------------------|
| small 1024      | 11 |     90.0 |       6.1x  | 125 reg, 0 stack, 1 blk/SM     |
| Yao 1024 (n=7)  | 7  |     82.7 |      17.9x  | 168 reg, 0 stack, 1 blk/SM     |
| Yao 2048 (n=6)  | 6  |    229.3 |      13.7x  | 255 reg, 88 B stack, 1 blk/SM  |

Phase 0 MAC ceilings (A100, per SM at 1.41 GHz):

* W32 PTX 96-bit accumulator (`mad.lo.cc`/`madc.hi.cc`/`addc`): ~30 MAC/clk/SM.
* W32 portable C 96-bit accumulator (64-bit add + compare): **9.8 MAC/clk/SM**.
* Constant source spread is small: constant bank 30.0, shared 29.0, global
  `__ldg` uniform 27.4 MAC/clk/SM (~10%).
* `__syncthreads`: ~135 clocks (~95 ns) per barrier, flat across 4-32 warps.

Option C is still well under the MAC ceiling, so there is headroom. The two
facts that matter most: the Yao MAC path is **not** on the PTX accumulator yet
(that is the 3x gap above), and the Yao kernels run at 1 block/SM (6-7 warps),
so they lean on ILP, not occupancy.

## 1. Cost model: where the time goes

Per point op (dbl or add): 2 rounds x {channel products + 2 extensions}, i.e.
4 barriers and, per curve, O(K^2) (small) or O(n^2 s^2 + n s cB/cC) (Yao) MACs,
dominated by the two extensions (the K-term / n-term matrix MACs) and, for Yao,
the channel products (s x s each). A stage-1 chain is ~bits(E) doublings +
bits(E)/(w+1) additions; E = product of prime powers <= B1 (~1.44*B1 bits).

So throughput is set by: (a) MAC cost and rate, (b) barrier count x barrier
latency / how well it is hidden, (c) occupancy/ILP to hide memory and barrier
latency, (d) how many point ops the scalar needs, (e) per-launch and per-chunk
overhead. The ideas below attack each.

## 2. Ranked shortlist (do these first)

1. **PTX column chain for the Yao accumulator** (sec 3.1) -- the one ~3x lever,
   on the dominant Yao MAC path.
2. **Build the window table once per curve, not per chunk** (sec 6.1) -- removes
   O(nchunks) table rebuilds; the win grows with B1.
3. **Run the whole chain in one launch on compute (no-TDR) GPUs** (sec 5.1) --
   removes relaunch/upload overhead and makes idea 2 trivial.
4. **Raise occupancy to 2 blocks/SM** (sec 4) -- up to ~2x latency hiding, if
   registers and shared memory can both be brought down.
5. **Mixed (Z=1) addition with affine table points** (sec 7.1) -- saves ~1
   mulmod per addition.
6. **Constant tables in `__constant__`** (sec 3.4) -- ~5-10%, low risk.

Beyond these: tensor-core extensions (sec 8) is the high-ceiling research bet.

## 3. Inner-loop / arithmetic (the MAC path)

### 3.1 PTX column accumulator for Yao (biggest single win)

`grns_edw_ops_c.h`'s `cw_madd` does the Yao multi-word column add in portable C
(`c[pos] += p & mask; c[pos+1] += p >> wb;` -- two 64-bit adds per MAC). The
small regime already uses `GRNS_ACC` (the `mad.lo.cc`/`madc.hi.cc`/`addc` chain)
under `__CUDA_ARCH__`; Yao does not. Phase 0 measured exactly this gap: 30 vs
9.8 MAC/clk/SM, ~3x. The Yao extensions and channel products are almost entirely
`cw_madd`, so this is the dominant cost.

Plan: replace the column accumulator with a register array of (lo,hi) pairs
carried in a `mad.lo.cc/madc.hi.cc` chain, reducing to wb-bit digits once at the
end (as `grns_red96` does for small). The column sums are the same exact
integers, so `cw_norm`/`cw_fold` downstream are unchanged and the result stays
bit-identical. Expected: approach 3x on the Yao MAC work -> Yao 2048 from ~229
toward ~100-150 us/curve, Yao 1024 similarly. **Highest priority.** Validate
with `grns_edwc_test` (must stay bit-identical) and re-time `ecmc`.

### 3.2 Branchless, bounded fold

`grns_red96` / `grns_red64` and `cw_fold` loop until the high part is zero. The
bounds (section 12.7: mul inputs < 8 kN, outputs < kN) guarantee at most 1-2
fold iterations in practice. Specialize to a fixed, unrolled number of steps
(no `while`), chosen from the proven bound, to cut branches and let ptxas
schedule. Small, but it is on every reduction. Keep a debug assert that the
residual high part is zero.

### 3.3 Keep every product on IMAD.WIDE

Confirm (SASS, `cuobjdump -sass`) that the Yao products compile to `IMAD.WIDE`
and the carry chain to `IADD3`, with no spills in the accumulator array. If the
register array of columns is indexed dynamically anywhere it will spill; keep it
compile-time-indexed (fully unrolled, which it already is -- see sec 3.6 for the
code-size tension).

### 3.4 Constant tables in `__constant__` memory

The matrices (`BtoCN`, `CtoB`, `F1`, `G1`, `G2`, `Bt`, `Ct`, `negMC`, `Kb`,
`Eb`, `Ec`) are per-modulus (identical for all curves in a run) and small (a few
KB even at 2048 bits). Today they are read from global with warp-uniform
addresses. Phase 0 says the ceiling difference is only ~10% (constant 30.0 vs
global 27.4), so this is a modest, low-risk win that also frees L1/L2 bandwidth
for the state traffic. Upload once per run into `__constant__`; fall back to
global if a config's tables exceed the 64 KB constant bank.

### 3.5 W32 stays; do not revisit W30

Phase 0: W30 `IMAD.WIDE` 26 vs W32 PTX 30 MAC/clk/SM. W32 won and the code is
built on it. Noted so nobody re-opens it without a new measurement.

### 3.6 Code size vs unrolling (a constraint, not a win)

Full unrolling keeps the column arrays register-resident but makes the Yao-2048
chain kernel ~2.4 MB of SASS (section 12.7). It was **not** fetch-bound at 1
block/SM (section 12.8), but raising occupancy (sec 4) or the PTX chain (3.1)
could expose fetch. If so: roll the `for i in N` / `for j in N` extension loops
(runtime trip count, fixed accumulator set) or make the round body a
`__noinline__ __device__` function emitted once. This trades i-cache pressure
for call/operand overhead; measure both. It interacts with 3.1 and 4.

## 4. Occupancy and register pressure

The Yao kernels are at the 255-register cap and 1 block/SM (6-7 warps/SM of a
possible 64). The design hides latency with ILP (K/t independent accumulators),
but 2 blocks/SM would roughly double the latency hiding and the barrier overlap.

To reach 2 blocks/SM both limits must drop:

* **Registers** below ~128/thread: roll loops (sec 3.6), park the least-hot
  value in shared memory (the plan's section 12.6 fallback: the T coordinate, or
  the cached-table operand during additions), or shrink the per-thread slice by
  choosing a different T (more warps, fewer channels each -- but T is bounded by
  n for Yao).
* **Shared memory** below ~half: Yao-2048 uses 67.6 KB (two 4-wide gather
  buffers). Drop to **2-wide rounds** (8 barriers/point op instead of 4, ~33 KB)
  -- barriers are ~95 ns and well hidden; the smem halving may buy the second
  block. Make the round width a template parameter and pick it from the shared
  cap at launch (also fixes Turing's 64 KB limit, section 12.6).
* Try `__launch_bounds__(threads, 2)` and measure whether forced spills cost
  less than the occupancy gain.

Expected: up to ~2x where it lands; most promising for Yao 2048 (the worst
occupancy and the biggest absolute time).

## 5. Launch / scheduling overhead

### 5.1 One launch for the whole chain on no-TDR GPUs

The chain is split into ~200 ms launches only to dodge the Windows display
watchdog (TDR). On a compute card (A100, headless Linux) there is no TDR: run
the entire chain in one launch. That removes all relaunch latency and the
per-launch digit re-upload, and makes "table once" (sec 6.1) trivial because the
point never leaves registers. Keep the chunked path as a fallback for display
GPUs, selected by a flag or by querying `cudaDevAttrKernelExecTimeout`.

### 5.2 Overlap transfers with compute

Digit upload (H2D) and the final state download (D2H) are synchronous today.
Put them on a stream and overlap with the next batch's compute. Minor while
compute dominates, but free once multiple batches are pipelined.

### 5.3 Pipeline batches to fill the GPU

When a run has fewer curves than fill the device (L < SMs x blocks x 32), or
while one batch drains, launch the next batch's table build on a second stream.
Mostly relevant to the driver's small-curve-count runs.

## 6. Scalar multiplication / stage-1 structure

### 6.1 Build the table once per curve (not once per chunk)

Today each 65536-bit chunk calls `edw_table_c` on the running accumulator, so
the window table is rebuilt every chunk: O(nchunks) table builds, and nchunks
grows with B1 (B1=1e6 is ~22 chunks; B1=11e7 is thousands). The table is
~2^(w-2) cached points, each built with a dbl + add + cache.

Restructure to the standard windowed scalar multiply of the **fixed** starting
point R0: wNAF the entire stage-1 exponent E once, build the odd-multiple table
of R0 **once**, then run the full digit stream (still in launch-sized ranges for
TDR, sec 5.1) as one double-and-add chain reusing that table. R_final = [E] R0
directly, same total doublings/additions, minus (nchunks - 1) table builds. The
table already lives in global memory across launches (`edw_table_c` writes it,
`edw_chain_c` reads it), so only the host-side scalar handling changes: form E
(or its wNAF) as one stream instead of per-prime-power chunks. Validate against
the oracle ([E](x,y) affine) and `grns_edwc_test`.

### 6.2 Window width tuning on the GPU

`grns_edw_choose_w` uses a CPU cost model (table cost 1.1 additions/point) and
caps w at 7. On the GPU the real trade is table memory (2^(w-2) x 4 values per
curve x curve count) vs chain additions (bits/(w+1)). Sweep w per size at the
target curve count and set the GPU-specific optimum; larger w helps when memory
allows, which it does at moderate curve counts.

### 6.3 Decouple digit-upload chunking from everything else

The only hard reason to chunk is TDR (sec 5.1) and digit-array size. Keep chunk
boundaries purely a launch-duration knob, independent of the table (sec 6.1) and
of prime-power grouping. One digit stream per curve-batch, uploaded once.

## 7. Point formulas

### 7.1 Mixed addition with affine (Z=1) table points

The additions in the chain are R += (table point). If the table points are
normalized to Z=1 at build time (one batched inversion per table point,
amortized over the whole chain), each addition becomes a **mixed** addition
(one fewer mulmod: the Z*Z2 product drops). Additions are ~1/(w+1) of steps, so
this is a few percent, but it is exact and composes with everything else. The
inversion at table-build can be done with Montgomery's trick (one inversion for
all table points of a curve) or left projective if the inversion is not worth
it -- measure.

### 7.2 Confirm the dbl/add are minimal for a=-1

The port uses dbl-2008-hwcd and add-2008-hwcd-3 with T-skipping (T only when the
next op needs it), which is at or near the known minimum for extended a=-1
Edwards. Low expected room; noted so it is not re-litigated. If a future formula
(e.g. a cheaper dedicated doubling when T is not needed) saves a mult, it drops
straight into both the option-A and option-C ops behind the bit-identical test.

### 7.3 Reuse squared/shared subexpressions across the round

Within a round the four products are independent, but `(X+Y)^2` in dbl and the
E/H/F/G combinations reuse adds; these are already channel-local and cheap.
Little room, listed for completeness.

## 8. Tensor / matrix cores for the extensions (research, high ceiling)

Across a block the extension is a [K x K] x [K x 32*rounds] modular GEMM (plan
section 3D). With byte-sliced operands (4x4 INT8 sub-GEMMs, int32 accumulation,
exact for K < 2^15) it maps to INT8 tensor cores (Ampere+), ~16 GEMMs per
extension. First estimate: around the IMAD rate up to ~2x, while freeing the
integer pipes for the channel products. High effort (operand slicing, exactness
proof, the accumulate-then-fold still on integer units) and a different kernel
structure, but the highest ceiling on the extension half. Treat as a separate
research phase after sec 3.1 and 4 land.

## 9. Multiple GPUs and bigger runs

Curves are embarrassingly parallel: split the curve count across devices. The
driver already takes `-d`; a multi-GPU driver forks one host thread per device,
each running its own batch and writing its own resume lines (concatenate the
files). No arithmetic change. Also: stream successive batches so a single device
stays full when the curve count exceeds one batch.

## 10. Representation / regime choices

* **small vs Yao crossover** flipped under option C (Yao 1024 now beats small
  1024). Re-measure the crossover across sizes and pick the regime per bit-size
  in the driver's config table (section 13) from measured us/curve, not from the
  option-A intuition.
* **Fewer, wider channels**: at a given size, fewer Yao channels of more words
  (larger s, smaller n) vs more channels of fewer words changes the MAC/barrier
  balance and the constant width (cB/cC). The setup already picks n by a cost
  model; re-tune that model for the option-C kernel (barriers and registers, not
  just MAC count).

## 11. Measurement / methodology

* After **every** change: `make grns_edwc_test ... && ./grns_edwc_test` must
  stay bit-identical; then `./grns_gpu ecmc` for the regressioned timing against
  12.8, and `./grns_gpu run <N>` + `gmp-ecm -resume` for the end-to-end.
* Profile with Nsight Compute: check achieved occupancy, the stall reasons
  (is it barrier, MIO/LSU for the gather, or fetch?), and `smsp__inst_executed`
  to see how close the MAC path is to the Phase 0 ceiling. Let the dominant
  stall pick the next lever rather than guessing.
* Keep a results block per idea in section 12.8 style (config, T, us/curve, the
  delta) so the wins are auditable and regressions visible.

## 12. Rough expected stacking (speculative)

Starting from Yao 2048 at 229 us/curve: PTX chain (sec 3.1) toward ~100-150;
2 blocks/SM (sec 4) another ~1.3-2x where it lands; table-once + single launch
(sec 5.1/6.1) removes a few percent of overhead that grows with B1; mixed add
(7.1) a few percent. A plausible near-term target is **2-4x over current option
C** on the Yao sizes, i.e. Yao 2048 toward ~60-110 us/curve, before the
tensor-core research bet. These stack imperfectly and must be measured, not
assumed.
