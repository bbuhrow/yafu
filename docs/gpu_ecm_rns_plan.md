# GPU Edwards ECM stage 1 on RNS arithmetic (CUDA + HIP): analysis and plan

Status: planning (2026-12-05). Nothing implemented yet. Device rates below
are vendor peak figures from memory and must be confirmed in Phase 0.

Inputs this builds on:
* `docs/rns_design.md`: small-regime Bajard + Gandino RNS (`arith/rns/rns_ref.c`),
  the Yao regime (`rns_yao_ref.c`) and the batch kernel (`rns_yaob_kern.h`).
* `factor/avx-ecm/avxecm_edwards.c`: a = -1 extended Edwards, wNAF over
  chunked prime-power products, Hisil T-skipping, Montgomery image for stage 2.
* `docs/avxecm_edwards_plan.md` §E2: the RNS add/sub bounds hold on the Edwards
  chains (product inputs < 5kN against the 8kN limit).
* GKL family (iv) curve construction in `avxecm.c` (~line 3346), which runs on the host.

## 0z. Status update (2026-12-07): CUDA first, Phase 1 done

* **Change of order:** the RX 6700 is not reachable for now, so CUDA comes
  first. GPU testing happens on another NVIDIA machine after check-in. HIP
  follows later from the same source. The §0a notes on RDNA2 still apply when
  that happens.
* **Phase 1 is complete:** `arith/gpurns/` (§8 below).

## 0a. Decisions (2026-12-05)

* **Target: consumer NVIDIA.** The lead backend is W32/W30 integer (§2).
  F52 (FP64) moves to "later" because consumer FP64 runs at 1/64 rate.
* **First hardware: Radeon RX 6700 (RDNA2, gfx1031), via HIP.**
  Consequences:
  - Like NVIDIA, the native wave size is 32 (RDNA also runs wave64, but wave32
    is the default for compute). The option A/C layouts are therefore
    identical on both vendors, with lane = curve and 32 curves per warp/wave.
  - FP64 is 1/16 rate here too, so F52 is not a candidate on this card either.
  - Uniform constants: `s_load` into SGPRs, which VALU ops take as a direct
    operand. That is the AMD equivalent of NVIDIA's constant-bank operand,
    and the same code pattern (a warp-uniform index) should produce both.
  - Integer multiply rates differ from NVIDIA. On RDNA, `v_mul_lo/hi_u32`
    and `v_mad_u64_u32` are (I believe) quarter rate, while the 24-bit
    `v_mad_u32_u24` / `v_mul_hi_u32_u24` are full rate. Phase 0 on the 6700
    therefore measures W32, W30 and a W24 variant (24-bit channels: ~1.8x the
    MACs, every one full rate). Because NVIDIA rates differ, word-width tuning
    done on the 6700 must not be baked in; the word width stays a
    compile-time parameter of the word layer.
  - Resources per CU (RDNA2): 64 KB LDS (128 KB per WGP), and up to 256
    VGPRs per wave32 lane. Option C's register budget (~150 per thread at
    t = 16) fits.
  - Toolchain risk: gfx1031 is not on ROCm's official Linux support list.
    The common workaround is `HSA_OVERRIDE_GFX_VERSION=10.3.0` (run as
    gfx1030), or compiling for gfx1031 directly. Windows HIP SDK support for
    the 6700 needs checking. Settle this before writing kernels.
* **The NVIDIA side is not testable on this dev machine.** It has the CUDA
  11.1 toolkit (nvcc), so CUDA code can be compiled here, but the only GPU is
  Intel Iris Xe. NVIDIA runs need another box.
* **Code organization:** a single CUDA-dialect source compiled by nvcc or
  hipcc. Vendor-specific code lives only in `gpu_rns_word.h` (PTX `asm` on
  CUDA; plain `unsigned long long` arithmetic and `__builtin_amdgcn_*` on
  HIP), and warp size is a compile-time constant.

## 0. Short answer

**Do RNS's independent channels suit a GPU?** Yes, but not in the obvious
"one thread per channel" way, and not because they cut work.

1. **Channels give no saving in operation count.** In the small regime a
   mulmod is two K x K base extensions, about 2K^2 MACs. That equals CIOS
   (2W^2) and RNS gets no squaring discount. On the GPU the channel work is
   cheap. The extensions are all-to-all within a number, and they dominate.
2. **The win is about where the state lives.** A radix number cannot be
   split across threads without passing carries and the sequential Montgomery
   q digits between them (what CGBN's TPI does with shuffles). An RNS number
   splits cleanly by channel. The only coupling is two all-gathers of the xi
   vector per mulmod, plus the redundant-channel sum. A curve's whole Edwards
   state can therefore be spread over several warps and kept in registers for
   the entire stage 1.
3. **Lanes should be curves, not channels.** All curves share N, so the
   Gandino-folded extension matrices are the same for every curve. When the
   lanes of a warp are 32 different curves on the same channel, every
   matrix entry is warp-uniform: an operand straight from the constant bank
   (NVIDIA) or an SGPR (AMD), with no memory traffic. Taken over a batch of
   curves, the base extension is a GEMM with one shared matrix.
4. **ECM stage 1 never diverges.** Every curve runs the same scalar, the same
   wNAF digits and the same table index at the same step. The only per-curve
   difference is data.
5. **The large-size win comes from Yao.** At 32-bit words the Yao regime
   needs ~1.6-2x fewer MACs than CIOS at 2048 bits and ~2.5x fewer at 4096
   (§1). Below ~1.5k bits, RNS has no arithmetic advantage over a good radix
   GPU kernel. Its remaining advantages there are register residency and HIP
   portability (CGBN is CUDA-only).

Recommended mapping (§3, option C): **one block handles 32 curves (64 on AMD
wave64). Warp g of the block owns channel group g of those curves.** State
stays in registers, constants are uniform, and each round of independent
mulmods costs two block barriers.

## 1. Where the work is (MACs per mulmod, 32-bit words)

W = bits/32 words. Small regime: K = nB ~ nC ~ W + 1, extensions ~ 2K(K+1).
Yao regime: n channels of s words per base; 5n channel products of s x s
words (2 of them squarings for sqr), and 2 n^2 s x c extension MACs, where c is
the constant width in words. The Yao constants prod (dc_j - db_k) do not depend
on the word size: v ~ 40-44 bits at n = 8 (rns_design §0b). In 32-bit words
that means c = 2 for n >= ~7. With the trailing-zero shift, c = 1 may hold
at n <= 6 (to be measured).

| bits | CIOS 2W^2 | RNS small 2K^2 | Yao (n/s, c) | Yao MACs | Yao vs CIOS |
|---:|---:|---:|---|---:|---:|
| 1024 | 2 048 | ~2 380 | 6/6, c=1 | ~1 500 | 1.35x |
| 2048 | 8 192 | ~8 840 | 6/11 c=1 or 8/9 c=2 | ~4 400-5 500 | 1.5-1.85x |
| 4096 | 32 768 | ~34 000 | 10/13, c=2 | ~13 600 | 2.4x |

The O(K) channel mulreds, folds and redundant-channel work come on top
(~10-20%). The CPU measurements match this shape: Yao8 beats AE-tmpl from
~1.5k bits, by 1.2x at 2048 and 1.8x at 4096 (rns_design §0d).

**Consequence:** build the Yao regime as the main path. The small regime is
mainly a stepping stone, since it is the simplest kernel to validate the
mapping on.

## 2. GPU word arithmetic: three backends

The CPU code is built around 52-bit IFMA (or FP64 emulation of it). GPUs
offer no IFMA, so the channel word is a backend choice:

* **W32 (integer, every GPU).** Moduli 2^32 - d, with the redundant channel
  m_r = 2^32, which is free arithmetic. A 96-bit lazy accumulator per output
  (PTX `mad.lo.cc` / `madc.hi.cc` / `addc`) is ~3 integer instructions per
  MAC. NVIDIA IMAD rate: ~64/clk/SM, half the FP32 rate on Ampere/Ada.
* **W30 variant.** With moduli and constants < 2^30, products are < 2^60, so
  16 products accumulate in one 64-bit register (`IMAD.WIDE.U32` /
  `v_mad_u64_u32`) before a carry-out step. That is ~2 issue slots per MAC
  against 3, for (32/30)^2 = 1.14x more MACs. Phase 0 decides between W32 and W30.
* **F52 (FP64, datacenter GPUs only).** The same 52-bit channels, tables and
  algorithm as yafu's non-IFMA AVX-512 path (`rns_vec52.h`, `RNS_BATCH_FP`
  table formats). H100/A100 run FP64 at half the FP32 rate, and MI250/MI300
  at full rate. A 52x52 product is ~3 FP ops for 2.6x the bits of a 32x32 MAC.
  This is the natural choice on MI300/MI250. On CDNA, 32-bit integer multiply
  is (I believe) quarter rate, while FP64 FMA is full rate, so F52 should win
  by a large factor there. It reuses the CPU setup code almost unchanged.

Consumer cards (RTX 30/40/50: FP64 at 1/64; RDNA3: FP64 at 1/32) get W32/W30
only. On AMD consumer parts the 32-bit integer multiply rate needs measuring
(the 24-bit `v_mad_u32_u24` is full rate; 24-bit channels are a fallback idea).

The kernel is written once against a small word layer (`gpu_rns_word.h`):
mul-accumulate, fold by d, low-word extraction. It has a CUDA/PTX
implementation, a HIP/amdgcn one and an FP64 one.

## 3. Mapping options

Running example: 2048 bits, small regime W32, K = 65 per base, so a value is
2K + 1 = 131 words = 524 B, about 2x a radix value, since both bases are
stored. A doubling with T has ~10-12 live values.

### A. Lane = curve, whole mulmod per thread (a direct port of `rnsyb`)

Each thread runs the CPU batch kernel for its own curve. The matrices are
uniform constants. The xi vector (K words) sits in registers.
* Good: no inter-thread communication and no barriers. It is the simplest
  port, and the constants are free.
* Bad: a curve's values (524 B each) cannot live in registers, so every
  mulmod streams 2 operands in and 1 out through L1/L2/DRAM. That is ~17
  instructions/byte (small) or ~10 (Yao), at or below the DRAM balance point
  of an RTX 4090 (~20). Speed then depends on the L2 holding the working set:
  72 MB / ~7.5 KB per curve is ~10k curves.
* Large N (Yao, s > ~16 at 32 bits) spills the channel-product
  accumulators to local memory.

### B. One thread per channel (per curve)

Thread j holds channel j of a curve, and K threads (2-3 warps) make up one curve.
* Good: register footprint per value is 1 word.
* Bad: the matrix entry each thread needs differs by channel, so the
  constants are no longer uniform: one LDS per MAC from a K x K table in
  shared memory. The xi all-gather needs a block barrier, and 2-3 warps per
  curve need ~65-130 threads per curve. A GEMM-style register tile (thread =
  channels x curves) would fix the LDS ratio, at the cost of option C's
  complexity without its uniform constants.

### C. Recommended: warp = 32 curves x one channel group, block = all groups

A block has t warps and handles 32 curves (64 on wave64). Warp g owns
channel group g: K/t channels of B and of C in the small regime, or one
whole Yao channel per base (t = n). Lane l of every warp is curve l.
* **Constants are uniform.** Every lane of warp g reads the same matrix entry
  at the same time, which is the property that made the CPU batch kernel's
  `{1to8}` broadcasts work.
* **Extensions:** each warp writes its xi slice (K/t x 32) to shared memory,
  then one `__syncthreads`. Each thread reads all K xi of its own curve (K
  LDS, conflict-free since lane = curve) and does K x K/t MACs, so LDS per
  MAC = t/K. ur and the alpha' sum use the gathered vectors, so every warp
  recomputes them locally with no extra barrier. The cost is 2 barriers per
  mulmod.
* **Batching independent mulmods into rounds.** Doubling: round 1 is
  {X^2, Y^2, Z^2, (X+Y)^2}, then channel-local add/sub, then round 2 is
  {EF, GH, FG, [EH]}. Addition: round 1 is {A, B, C, D} and round 2 the same
  four. That makes 4 barriers per point operation. Shared memory for one
  round at 2048 bits is 4 x 66 x 32 x 4 B = 34 KB.
* **Registers:** per thread one value is (2K + 1)/t words: 17 at t = 8 and 9
  at t = 16. With ~10-12 live values plus accumulators, t = 16 fits in
  ~150 registers. The Edwards point stays in registers for the whole run. The
  only global traffic is reading a table entry on additions (~1/(w+1) of
  steps) and writing state at the end of each launch.
* **Curves in flight:** a block of t warps at ~128-200 registers per
  thread means 1-2 blocks per SM, so 32-64 curves per SM and ~4-8k curves on
  a 128-SM part. That matches realistic ECM curve counts, and larger runs go
  in successive batches. Occupancy is low (16 warps/SM), so latency hiding
  comes from ILP: K/t independent accumulators per thread.
* **Yao under C:** t = n warps, each owning channel g of both B and C (which
  balances the B and C steps, as noted for the CPU kernel). Per value: 2s + 1
  words (19 at n = 8, s = 9: tight). Prefer larger n and smaller s, which
  pushes c to 2 words (§1). Either way register pressure is the main tuning
  constraint. A fallback is to park the T coordinate or the cached table
  operand in shared memory.

Option A is worth prototyping first, as the correctness vehicle: it is a near
line-for-line port of `rnsyb` and gives a baseline. Option C is the target design.

### D. Later: tensor cores for the extensions

Across a block the extension is a [K x K] x [K x 32·rounds] modular GEMM.
With byte-sliced operands (4 x 4 INT8 GEMMs, int32 accumulation, exact for K
< 2^15), it could run on INT8 tensor or matrix cores (Ampere+, RDNA3 WMMA,
CDNA). That is 16 GEMMs per extension. A first estimate puts this at about
the IMAD-path rate or up to ~2x, while freeing the integer pipes for channel
work. It is a research item, not part of the first plan.

## 4. Stage 1 on the GPU

* **Scalar:** host-side, as now: prime powers up to B1 multiplied into chunks
  and wNAF-recoded. All curves share the digit stream, uploaded per launch
  (about bits/(w+1) nonzero digits, e.g. ~23M for B1 = 11e7 at w = 6).
  Alternatively, one wNAF over the whole scalar from the original point P
  means the table is built once instead of per chunk. Decide by measurement.
* **Window:** the CPU uses w <= 10, 256 points, 1.5 MB per thread. On the GPU
  a cached point is ~2.1 KB at 2048 bits (small regime), so a table costs
  2^(w-2) x 2.1 KB per curve. w = 6-8 means 35-140 KB per curve, which is
  0.3-1.1 GB at 8k curves. Lookups are coalesced and uniform (same index for
  every curve). Costs ~3-5% against w = 10 (plan §C2: 7.89 vs 7.76
  mulmod-equivalents per bit with sqr = mul).
* **Formulas:** exactly `edw_dbl` / `edw_add` / `edw_cache` with Hisil
  T-skipping, a = -1, and 2d folded into the cached table. The RNS bounds
  analysis already covers these chains (< 5kN). It must be re-derived for k
  at W32 (k = nB + 2 ~ 67), which changes the headroom, not the method.
* **Kernel granularity:** one persistent launch processes D digits for its
  32 curves with the point in registers, then writes state out. Keep each
  launch well under the Windows TDR (~2 s) on display GPUs. This also gives
  progress output and checkpoints.
* **End of stage 1:** download R and CRT each lane to an integer on the host
  (slow, but once). Then gcd on X, as `vec_ecm_stage1_gcdvec` does, and the
  Montgomery image (Z + Y : Z - Y) for stage 2 on the CPU (AVX-ECM stage 2,
  or a GMP-ECM-style save file).
* **Expected throughput (rough upper bound):** RTX 4090, ~2e13 integer
  lane-ops/s. A W32 Yao 2048-bit mulmod is ~5k MACs x 3 + overhead, about
  17k instructions, so ~1.2e9 mulmods/s at peak, maybe ~0.6e9 achieved.
  Rocket Lake Yao8 at 2048 bits does ~8.6e6/s/core, so that is ~70
  core-equivalents. Stage 1 at B1 = 11e7 is ~1.6e8 bits x ~8 mulmods, so
  ~1.3e9 mulmods per curve, and 8k curves take ~5 h. An F52 path on MI300X
  could plausibly be several times higher. These are sanity numbers only.

## 5. Host side and code reuse

* **Setup:** `rns_fixed_init` / `rns_ctx_init` and `rnsy_fixed_init_n` /
  `rnsy_ctx_init` hard-code 52-bit words (`RNS_WBITS`, ~50 and ~28
  occurrences). Generalize them to a word width w in {32, 30, 52}: FCFS
  moduli 2^(ws) - d, the constant width c, the trailing-zero shift and the
  fold constants. The scalar references then become the GPU's bit-exact
  oracles in each mode, and are testable on the CPU with GMP before any GPU
  code exists.
* **Curves:** keep GKL family (iv) generation on the host (GMP), convert to
  RNS Montgomery form, and upload in the channel-major curve layout.
* **Layout in global memory:** `v[(ch * s + word) * NCURVES + curve]`, the CPU
  batch layout with VL = curve count, coalesced across lanes.
* **Build:** the Makefile already has CUDA detection (lanczos GPU,
  `BATCH_CUDA`). Add `GPU_ECM=cuda|hip`. HIP compiles the same `.cu`-style
  source through hipcc. Per-vendor code is limited to the word layer, and
  warp size is a compile-time constant (32 or 64).

## 6. Phased plan

**Phase 0: microbenchmarks (go/no-go numbers).**
On the RX 6700 first (HIP), with the same source later on a consumer NVIDIA
card. Start by getting a trivial HIP kernel running on gfx1031 (see §0a,
toolchain risk). Then measure:
* W24 MAC throughput (`v_mad_u32_u24`) on the 6700.
* MAC throughput of the W32 3-instruction chain against W30 `IMAD.WIDE`
  accumulation, and against F52 FP64 products.
* A constant-bank operand against a uniform LDS broadcast in an extension loop.
* `__syncthreads` cost at t = 8 and t = 16 warps per block.

**Phase 1: word-generic scalar references (CPU only).**
Generalize the small and Yao setup and references to w in {32, 30}. Run
`rns_test` / `rns_yao_test` style checks against GMP, including worst-case
inputs and bounds at the new k. Measure the Yao constant widths v for n = 4-12 at
32-bit words.

**Phase 2: option A kernel (lane = curve), CUDA then HIP.**
Batch mulmod/sqr/add/sub and powm, bit-exact against the Phase 1
reference in every lane, plus a GPU powm benchmark against the CPU engines
and, as the external yardstick, GMP-ECM's CGBN GPU stage 1 at the same sizes.

**Phase 3: Edwards stage 1 on option A.**
Point ops, the wNAF table, the digit-stream driver, the end-of-stage
gcd and the Montgomery image. Validation: fixed curve parameters, so each
GPU lane's final point must equal `avxecm_edw_stage1`'s mod N (the residues
differ between W32 and 52-bit; the values mod N must not), plus known-factor
finds.

**Gate:** does A run near its compute bound, or is it L2/DRAM-bound as §3
predicts?

**Phase 4: option C (channel groups across warps, register-resident).**
Rounds of 4 batched mulmods and t tuning. Small regime first, then Yao.

**Phase 5: yafu integration.**
An `ecm -gpu` path: GPU stage 1, CPU stage 2 (AVX-ECM), curve batching,
progress and checkpoints. Then the F52 backend for datacenter GPUs.

**Later:** tensor-core extensions (§3D), and the large-N (s >> 16) mapping
where one Yao channel spans several threads.

## 7. Open questions

1. ~~Target hardware~~: decided in §0a (consumer NVIDIA target, RX 6700 first).
2. Size range: large-N ECM (1-4k+ bits, thousands of curves, one N) is the
   RNS sweet spot. NFS/SIQS cofactorization (< ~300 bits, many different N)
   is not. There the folded matrices are per-N, and thread-per-curve radix
   is simpler and better. Keep the two separate?
3. Stage 2: CPU only (as with GMP-ECM's GPU mode), or plan a GPU stage 2 later?
4. Is a GMP-ECM/CGBN comparison box available (NVIDIA + CUDA toolkit)?

## 8. Phase 1 results (2026-12-07): `arith/gpurns/`

A word-generic RNS reference for wb <= 32-bit words, written so the
arithmetic itself is the future option-A device code. It is separate from
`arith/rns/`; the 52-bit CPU code is unchanged.

* `grns_core.h`: the arithmetic: small-regime and Yao mulmod, addmod and
  submod. It uses only uint32/uint64 operations (no `__int128`, no GMP, no
  allocation) and runs as `__host__ __device__` under nvcc/hipcc.
  * Parameters come as a flat block (`grns_s_t` / `grns_y_t`: ints plus
    `const uint32_t *` tables), so they can be copied to the device as they are.
  * Strided layout: word i of a number sits at `v[i * st]`. `st = 1` is a
    single number; `st = L` is L lane-interleaved numbers (coalesced).
  * Every reduction is the iterated fold of the exact integer, so a residue
    depends only on the exact sums. Kernels may reorder or regroup
    accumulation and stay bit-identical to the reference.
  * The Yao extension constants may take several words (cB / cC words, up to
    `GRNS_Y_MAXC` = 4). The trailing-zero shift is used per output channel
    only when it saves a word.
* `grns_setup.c` / `grns.h`: host setup with GMP, plus conversions and
  `grns_*_check`, a representation validator (word range, C and r channel
  consistency, bound). The validator is also meant for checking GPU results
  later.
* `grns_test.c`: tests against GMP for wb = 32 and 30, small regime 64-8192
  bits, Yao 256-8192 bits at the cost-model n plus n = 4, 7, 12. Coverage:
  * mul, sqr (aliased), add, sub;
  * an Edwards-like lazy add/sub chain (product inputs up to 5kN);
  * the worst-case input h·k·N - 1;
  * squaring chains, alpha' range, and output bounds;
  * lane-interleaved results word-identical to single-number results;
  * self-tests showing that corrupted channels and constants are detected.

  All pass, including under ASan/UBSan. To run in WSL:
  `make GMP_PREFIX=../../../gmp-install/wsl/6.2.1 && ./grns_test [iters] [seed]`.
* Device compile check: a kernel calling `grns_y_mulmod` / `grns_s_mulmod`
  per lane compiles with nvcc 11.1 for sm_75. It uses 60-64 registers, with
  2 KB (small) and 9.5 KB (Yao) per-thread stack frames from the generic
  max-size local arrays. Phase 2 must specialize sizes at compile time
  (templates on n, s, cB, cC) to bring that down.

**Measured constant widths and per-mulmod MACs** (`grns_test consts`;
Yao = channel products + extensions, folds not counted; CIOS = 2W^2 at the
same word size):

| bits | wb | CIOS | small (K) | Yao best n: s, c | Yao MACs | CIOS / Yao |
|---:|---:|---:|---:|---|---:|---:|
| 512 | 32 | 512 | 680 (17) | 6: 3, 1/1 | 504 | 1.02 |
| 1024 | 32 | 2 048 | 2 376 (33) | 7: 5, 1/1 shifted | 1 400 | 1.46 |
| 1536 | 32 | 4 608 | 5 096 (49) | 7: 7, 1/1 shifted | 2 450 | 1.88 |
| 2048 | 32 | 8 192 | 8 840 (65) | 6: 11, 1/1 | 4 488 | 1.83 |
| 3072 | 32 | 18 432 | 19 400 (97) | 7: 14, 1/1 shifted | 8 330 | 2.21 |
| 4096 | 32 | 32 768 | 34 056 (129) | 12: 11, 2/2 | 13 728 | 2.39 |
| 8192 | 32 | 131 072 | 133 640 (257) | 13: 20, 2/2 | 39 780 | 3.29 |
| 2048 | 30 | 9 522 | 9 936 (69) | 7: 10, 1/1 shifted | 4 550 | 2.09 |
| 4096 | 30 | 37 538 | 38 637 (138) | 10: 14, 2/2 | 15 540 | 2.42 |

Findings:
* The Yao constant widths do not depend on the word size, as predicted:
  v ~ 29 bits at n = 6, ~35 at n = 7 (fits 32 with the shift), 45 at n = 8
  (2 words). With 32-bit words, n <= 7 keeps single-word constants.
* The §1 estimates hold: at 2048 bits Yao needs ~1.8x fewer MACs than CIOS,
  at 4096 ~2.4x. Near 512 bits there is no MAC advantage.
* The small regime is always slightly worse than CIOS. It remains useful
  only as the simplest kernel to validate the GPU mapping on.
* W30 costs 7-12% more MACs than W32 at equal bits. It wins only if its
  cheaper accumulation (16 products per 64-bit accumulator) is more than
  that much faster per MAC. Phase 0 still decides.

**Next (Phase 2, CUDA, option A):** wrap the core in batch kernels (one
lane per curve) with a host driver that uploads the parameter block. Run
GPU vs host-reference word-for-word comparisons, then powm benchmarks. The
code can be written and compiled here; running it needs the NVIDIA machine.

## 9. Phase 2 (2026-12-07): CUDA option-A program, awaiting a GPU run

`arith/gpurns/grns_gpu.cu` is one program covering Phase 2 and the Phase 0
microbenchmarks, so that a single run on the NVIDIA machine answers both.
* **`test`.** Batch kernels, one lane per number (lane-interleaved), call
  the `grns_core.h` functions directly. Each configuration runs a sequence
  of mul, sqr (aliased), add, sub and an aliased mul on 4096 lanes (1024
  above 4096 bits). The host then runs the same sequence through the same
  core and every word of every lane must match. alpha' is compared too, and
  a few lanes are checked for range and representation. Configurations:
  * small regime at wb = 32 (256, 1024, 2048 bits) and wb = 30 (1024);
  * Yao at wb = 32: 512-8192 bits at the cost-model n, plus n = 7 and 12 at 2048;
  * Yao at wb = 30: 2048 and 4096.
* **`bench`.** powm with the binary method and one exponent shared by all
  lanes, min(bits, 1024) bits by default. Each 8 exponent bits are one
  launch, short enough for a display watchdog. 4 lanes per configuration are
  checked against mpz_powm. Output: us/number, ns/mulmod/number and Gmulmod/s.
* **`micro`.** MAC throughput:
  * W32 PTX 96-bit accumulator, with the constant from `__constant__`
    (compile-time index, i.e. a bank operand), `__constant__` with a runtime
    uniform index, a shared-memory broadcast, and global `__ldg`;
  * the portable C 96-bit accumulator;
  * W30 64-bit `IMAD.WIDE` accumulation;
  * `__syncthreads` cost at 4-32 warps per block.

  It prints GMAC/s, MAC/clk/SM and barrier cycles.

Notes from compiling for sm_86 here (nvcc 11.1, not run):
* ptxas turns the PTX 96-bit multiply-add into ~1.5 instructions per MAC
  (`IMAD.WIDE.U32` + `IADD3`). The portable C form needs ~6 (`ISETP` and
  `IADD3` for the carry). `GRNS_ACC` therefore now uses PTX under
  `__CUDA_ARCH__`; it computes the same integer, so results stay bit-exact.
* The Yao multi-word helper `grns_mw_madd` still uses 64-bit column adds
  (about 5 instructions per MAC). That is the next instruction-level fix, in
  Phase 4, using 96-bit column accumulators.
* Option-A kernels use 40 registers with a 2 KB (small) / 6 KB (Yao,
  `GRNS_Y_MAXS` = 40) local stack frame. This kernel is the correctness
  baseline and is expected to be local-memory bound. The bench numbers
  measure that, not the final design.

**How to run it on the NVIDIA machine.** Linux or WSL2 with the CUDA
toolkit and GMP, from `arith/gpurns`:

    make gpu SM=86 GMP_PREFIX=/path/to/gmp      # or system GMP: make gpu SM=86
    ./grns_gpu all | tee grns_gpu_out.txt

Windows (x64 Native Tools prompt, MPIR as for yafu's own builds):

    build_gpu.bat 86 C:\deps\mpir\lib\x64\Release
    grns_gpu.exe all > grns_gpu_out.txt

Set SM to the card's compute capability: 75 Turing, 86 Ampere RTX 30, 89 Ada
RTX 40, 120 Blackwell RTX 50 (Blackwell needs CUDA 12.8+). Smaller runs:
`./grns_gpu test 1024`, `./grns_gpu bench 8192 512`, `./grns_gpu micro`.
Send back `grns_gpu_out.txt`.

**Pass criteria:**
* every `test` line says "ok, bit-identical";
* `bench` says "all results checked against mpz_powm";
* the `micro` numbers decide W32 vs W30 and the constant source for option C.

## 10. First GPU run (2026-12-07): A100 80GB PCIe (cc 8.0, 108 SMs, 1.41 GHz)

Full output: `arith/gpurns/grns_gpu_out.txt` (not committed).

**Correctness (Phase 2 gate): passed.**
* All 14 test configurations are bit-identical to the host reference in
  every word of every lane: small regime and Yao, wb = 32 and 30, 256-8192
  bits, odd and even n, 1- and 2-word constants.
* Every powm result matches mpz_powm.

**Microbenchmarks (Phase 0):**

| kernel | GMAC/s | MAC/clk/SM |
|---|---:|---:|
| W32 PTX 96-bit acc, constant = bank operand | 4569 | 30.0 |
| W32 PTX, `__constant__` runtime index | 4658 | 30.6 |
| W32 PTX, shared-memory broadcast | 4417 | 29.0 |
| W32 PTX, global `__ldg` uniform | 4169 | 27.4 |
| W32 portable C (64-bit add + compare) | 1488 | 9.8 |
| W30 64-bit `IMAD.WIDE`, carry-out every 16 | 3983 | 26.2 |

`__syncthreads` costs ~135 clocks per block, independent of block size
(4-32 warps).

Decisions from these numbers:
* **W32, not W30.** W30 is slower per MAC (26 vs 30) and needs 7-12% more
  MACs. The 30-bit path stays in the reference but is dropped as a kernel
  target.
* **The PTX accumulator is required.** It is 3.1x the portable form, so the
  `GRNS_ACC` change was right. The Yao `grns_mw_madd` (64-bit column adds)
  has the same problem and must get the same treatment.
* **The constant source does not matter.** Bank operand, uniform LDC, LDS
  broadcast and uniform LDG are all within 10% at one load per 8 MACs.
  Option C can keep its tables in shared or global memory; the 64 KB limit
  of constant memory is not a constraint.
* **Barriers are cheap enough for option C.** One Yao 2048-bit round (4
  mulmods x 32 curves) is ~19k MAC-clocks per SM against ~270 clocks for its
  two barriers, about 1.4%, and other blocks overlap it.
* The A100 ceiling is ~30 W32 MAC/clk/SM, so 4.6 TMAC/s.

**Option A throughput** (powm, binary method, 1024-bit exponent, 27 648 lanes):

| config | ns/mulmod/number | Gmulmod/s | MACs/mulmod | % of MAC peak |
|---|---:|---:|---:|---:|
| small 1024 | 3.7 | 0.271 | 2 376 | 14% |
| small 2048 | 16.7 | 0.060 | 8 840 | 11.5% |
| Yao 1024 (n=7) | 17.2 | 0.058 | 1 400 | 1.8% |
| Yao 2048 (n=6) | 39.2 | 0.025 | 4 488 | 2.5% |
| Yao 4096 (n=12) | 111.5 | 0.009 | 13 728 | 2.7% |

For scale: the CPU (Rocket Lake IFMA, Yao8) does a 2048-bit mulmod in
~119 ns per core (285 us per full-exponent powm). That makes option A worth
~7 cores (small) or ~3 cores (Yao) at 2048 bits.

**Gate result:** option A is neither MAC-bound nor at a bandwidth limit.
It is overhead-bound: local-memory scratch, the iterated fold loops, and
for Yao the 5-instruction `grns_mw_madd`. The small regime beats Yao here
only because its inner loop already uses the PTX accumulator with a single
local array. That matches the plan: option A is the correctness vehicle.
The MAC-bound ceiling for Yao 2048 on this card is ~1 Gmulmod/s (~40x
option A), so the performance work belongs in option C (Phase 4), with
register-resident state and PTX column accumulation.

Side note: the test GPU is an A100, a datacenter card with FP64 at half the
FP32 rate. The F52 backend (§2) would be competitive on it, but it does not
transfer to the consumer-NVIDIA target, so it stays deferred.

## 11. Phase 3 (2026-12-07): Edwards ECM stage 1 on the GPU, awaiting a GPU run

**What exists** (all in `arith/gpurns/`):

* `grns_edw.h/.c`: host GMP pieces (curves, scalar chunks, wNAF, oracle, save line).
* `grns_edw_ops.h`: `edw_dbl/add/cache/identity/table/chain` templates over the
  `SEng`/`YEng` engines; bounds are written in the comments (largest mul input
  5 kN, every subtrahend a mul output). The same code runs on host and device.
* `grns_edw_drv.h`: `EdwJob` (per-lane curve setup into the lane-interleaved
  buffer, the chunk loop templated on a runner, per-lane oracle / factor
  checks, save lines) and `HostRunner` (the reference).
* `grns_edw_test.cpp` (`make grns_edw_test`): host test, N = p q with p a
  25-bit prime: every lane matches the affine oracle mod N, `gcd(X, N)` is
  divisible by p exactly when the oracle mod p gives x = 0, and some lanes find
  p. Passes for small 512, Yao 1024 (n=7) and Yao 2048 (n=6).
* `grns_gpu.cu`, mode `ecm`: `k_edw_table` / `k_edw_chain` (one curve per
  thread). The chain is split into launches over digit ranges, adapted from
  event timings to about 100 ms each (display watchdogs). `make gpu` and
  `build_gpu.bat` now also build `grns_edw.c`.

**Run on the GPU box:**

```
make gpu SM=80 GMP_PREFIX=...        (or build_gpu.bat 80 <mpir_dir>)
./grns_gpu ecm [L] [B1]              L = timing lanes (default SMs*64), B1 default 3000
./grns_gpu all                       now includes ecm
```

`ecm` first checks correctness (1024 lanes, B1 = 2000, 512-bit chunks, N = p q)
for small 1024, Yao 1024 and Yao 2048: the first 8 lanes are compared word for
word (whole lane, including the table) with the host runner, 4 lanes against
the oracle mod N, and every lane with the factor test; it prints PASSED/FAILED.
It then times B1 (default 3000, chunk 65536 bits, window up to w = 7, less if
the value buffer would exceed 1.5 GB) for the same three configurations.

**Send back:** the whole output of `./grns_gpu ecm` (and `./grns_gpu ecm 4096 3000`
if the default L looks too small): the correctness lines with PASSED/FAILED,
and the curves/s and us/curve lines. Stage 1 here is option A (not tuned);
compare with the CPU Edwards stage 1 per curve.
