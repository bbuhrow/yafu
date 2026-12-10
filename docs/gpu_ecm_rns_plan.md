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
./grns_gpu -d 2 ecm                  -d N: run on CUDA device N (default 0)
```

On a machine with several GPUs, `-d N` (or `CUDA_VISIBLE_DEVICES=N`) picks the
device; with `CUDA_DEVICE_ORDER=PCI_BUS_ID` CUDA numbers devices as `nvidia-smi`
does. The first output line shows the device chosen and its free memory.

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

### 11a. Phase 3 results (A100 80GB PCIe, cc 8.0, 108 SMs, 1.41 GHz)

Correctness **PASSED, 0 failures** for small 1024, Yao 1024 (n=7) and Yao 2048
(n=6): the first 8 lanes bit-identical to the host runner (table included), the
oracle mod N agreeing where it has a verdict (2 ok / 2 no verdict per config),
and the factor test agreeing on every lane (648-724 lanes), with 361-422 of
1024 lanes finding the planted 25-bit p.

Timing, option A (one curve per thread, untuned), 6912 lanes, B1 = 3000, one
65536-bit chunk, window w <= 7:

| config         | curves/s | us/curve | wall  | chain launches |
|----------------|---------:|---------:|------:|---------------:|
| small 1024     |   1828.9 |    546.8 | 3.78s |             42 |
| Yao 1024 (n=7) |    674.0 |   1483.7 | 10.26s|            107 |
| Yao 2048 (n=6) |    317.8 |   3146.8 | 21.75s|            224 |

Reading these:

* This is a floor, not the target. Option A is overhead-bound (Phase 2:
  2.5-14% of MAC peak); option C (warp = 32 curves, register-resident) is where
  throughput comes from.
* Small beats Yao ~2.7x at 1024 bits, as in Phase 2: at this size the
  single-word regime moves fewer words per mulmod, and Yao's multi-word
  per-mulmod overhead dominates with only one curve per thread.
* The Yao runs are launch-bound (107 / 224 `edw_chain` slices, each held near
  the ~100 ms target). For a single ~4300-bit chunk that is expected overhead;
  the option-C kernel runs the whole chain in one launch and removes it.
* Ballpark CPU comparison: yafu AVX-ECM does a 1024-bit curve at order 1 ms per
  curve per core at B1=3000, so small-1024 at 547 us across 6912 concurrent
  curves is already competitive with one core; option C should pull ahead.

The Yao kernels reserve 12.5 KB/thread of stack (vs 2 KB small), because the
Yao mulmod is inlined into both dbl and add. That caps occupancy and is a
Phase 4 target (`__noinline__`, or the register-resident rewrite).

## 12. Phase 4: option C (warp = 32 curves, register-resident) -- done, 4-18x over option A

Goal: raise throughput from option A's overhead-bound floor toward the MAC
peak measured in Phase 0 (W32 PTX ~30 MAC/clk/SM). Plan below; subsections are
filled in as the work lands.

### 12.1 Mapping (recap of §3C, made concrete)

* A **block** handles 32 curves and has `t` warps. **Lane l (0..31) of every
  warp is curve l.** Warp g owns channel group g.
* **Small regime:** K = nB = nC channels per base. Warp g owns channels
  `[g*K/t, (g+1)*K/t)` of both B and C. Pick t | K.
* **Yao regime:** t = n warps; warp g owns Yao channel g of both B and C
  (s words each). This balances the B and C halves, as the CPU batch kernel's
  channel split does.
* **Per-thread register state** (words of one value): small `(2K+1)/t`
  rounded up; Yao `2s + 1`. The running Edwards point (X Y Z T), plus the
  scratch a round needs, stays in registers across the whole launch. Only
  table reads (on additions) and the final state write touch global memory.

### 12.2 One mulmod under option C

Each thread holds its group's slice of `x` and `y` (channel-local words).

1. **Channel products + first reduction** are entirely channel-local: thread
   computes `|x*y|` reduced in each of its own channels (the `grns_*_mulred`
   /`grns_y_chmul` path), giving its slice of the B-residues and the scaled
   C-residues. No communication.
2. **xi gather.** Each thread writes its `K/t` (small) or `s` (Yao) B-residue
   words of all 32 curves to shared memory: layout `xi[word][lane]`, so the
   read is conflict-free with lane = curve. One `__syncthreads`.
3. **First (inexact) extension** to base C via the folded `BtoCN` matrix: each
   thread, for each of its C channels, does a K-term (small) / n-term (Yao) MAC
   over the gathered xi, every matrix entry **warp-uniform** (constant bank or
   uniform LDS). It also forms `ur` and the `alpha'` correction locally from
   the same gathered vector -- no extra barrier.
4. **Second (exact) extension** back to base B through r = 2^wb: symmetric,
   gather the C-slice, one `__syncthreads`, uniform-matrix MAC.

Cost: **2 barriers per mulmod**, LDS/MAC = `t/K` (small) or `1/n`-ish (Yao),
all matrix operands uniform. Shared memory for the gather at 2048 bits is
`K x 32 x 4 B` per base ~ 8.4 KB; double-buffering B and C ~ 17 KB.

### 12.3 Rounds (batch independent mulmods to amortize barriers)

The point formulas have independent mulmods that share a barrier if issued
together (the gather for all of them is one `__syncthreads`):

* **dbl:** round 1 `{X^2, Y^2, Z^2, (X+Y)^2}`; channel-local add/sub to form
  E F G H; round 2 `{E*F, G*H, F*G, [E*H]}`.
* **add:** round 1 `{A, B, C, D}`; channel-local; round 2 `{E*F, G*H, F*G,
  [E*H]}`.

So **4 barriers per point op** (2 rounds x 2 extensions). At 32 curves,
batching 4 mulmods also lifts ILP (4 x K/t independent accumulators) to hide
latency at the low occupancy option C runs at (~16 warps/SM).

A round is a small fixed-size batch: the gather buffer becomes
`xi[which][word][lane]`, `which` in 0..3.

### 12.4 Files and interfaces

* **`grns_edw_ops_c.h`** (new): the round-structured point ops as
  `__device__` templates on a `WarpCtx` describing (t, g, this thread's channel
  slice, the shared gather buffer, the engine `P`). `edw_dbl_c`, `edw_add_c`,
  `edw_cache_c`; a `grns_round_mul<E>` doing steps 1-4 of 12.2 for a batch of
  up to 4 products. Host-compilable too (t = 1, 32 "lanes" sequential) so the
  WSL test can run it as a reference.
* **`grns_gpu.cu`**: kernels `k_edwc_table` / `k_edwc_chain` (block = 32
  curves, `t` warps), and an `ecmc` mode / `-c` flag reusing `EdwJob` for setup
  and the oracle/factor checks. `EdwJob` already owns the lane buffer and
  chunk loop; option C needs a different in/out state layout (channel-major per
  block) -- add `EdwJob::pack_c` / `unpack_c` next to the existing lane
  packing, leaving option A untouched.
* The host oracle, curve setup, wNAF, chunks and save lines are unchanged.

### 12.5 Correctness strategy

Same ladder as Phase 3: the option-C result must be **bit-identical** to the
option-A host runner for the first 8 curves (whole point, table included),
then oracle mod N and the planted-factor test on the full batch. Because the
RNS value of a residue is a function of the exact sums only (the exactness
rule, grns_core.h), regrouping the MACs across warps stays bit-exact -- the
same property Phase 2 relied on.

### 12.6 Risks / open tuning

* **Register pressure** is the binding constraint (§3C). Yao n=8 s=9 is ~19
  words/value, tight at ~150 regs with 10-12 live values; fallback is parking
  T or the cached table operand in shared memory.
* **t | K** for the small regime; K = nB varies with size, so t is chosen per
  config (and the kernel templated or switched on t).
* **Barrier count vs round width**: 4 barriers/point op assumes the 4-wide
  gather fits shared memory at the target size; if not, fall back to 2-wide
  rounds (8 barriers) -- still far below option A's per-mulmod launch overhead.
* Measure against option A (§11a) and the Phase 0 MAC peak; the win must show
  at Yao 2048, where option A is worst (3147 us/curve).

### 12.7 What landed (2026-12-07)

Files (option A and the `test`/`bench`/`micro`/`ecm` modes untouched):

* `grns_edw_ops_c.h`: `Cx<T>` thread context, `CV` (a value's per-thread slice),
  the regimes `CSmall<K,T>` and `CYao<N,S,GC,CB,CC,KW,CNEG,ZW>` (each with
  `add`/`sub` channel-local and `mul<CNT>` = one round of up to 4 products, 2
  barriers), and `edw_dbl_c`, `edw_add_cq`, `edw_cache_c`, `edw_identity_c`,
  `edw_table_c`, `edw_chain_c`. Same operations/bounds/T-skipping as
  `grns_edw_ops.h`; dbl/add are 2 rounds (4 barriers), the cached-table
  operand is loaded from global memory per add (swapped to YPX/YMX order for a
  negated digit, so no register array is ever selected by a runtime pointer).
* Partition: small: warp g owns channels `[g*K/T, (g+1)*K/T)` of both bases;
  Yao: GC channels per warp (GC = 1, T = n is the design point). r is kept
  redundantly by every warp (one word), so alpha' needs no extra barrier.
  Shared memory is two gather buffers (xi, then the new C words) of
  `MAXR(4) * K * 32` words each, i.e. dynamic smem: small 1024 33.8 KB, Yao
  1024 35.8 KB, Yao 2048 67.6 KB (opt-in above 48 KB, done with
  `cudaFuncSetAttribute`). Two buffers and two barriers per round are enough
  for hazard freedom (reads of buffer 1 end before barrier 2; writes of
  buffer 2 start after barrier 1 of the next round).
* Yao constants are compile-time (N, S, CB, CC, KW, CNEG, shift-word ZW);
  `match()` checks them against the runtime setup (wb = 32, shifts < 32 bits).
  Small needs only K and T. Instantiated for small K=33 (T=3, 11), Yao n=7 s=5
  and n=6 s=11 (T = n); add others to `ecmc_cfg()` / `grns_edwc_test.cpp`.
* Host path: off the device a "thread" is a slot `g*32 + lane`; the host walks
  all T*32 slots of a block in every phase and the barrier is a no-op, so the
  host test exercises the real t-warp partition, not only t = 1.
* `EdwJob::pack_c / unpack_c / cmap / nwt` (`grns_edw_drv.h`): block-major
  layout `c[(((b*nval + idx)*T + g)*NW + w)*32 + lane]`, coalesced per warp.
  `EdwJob::c_kept(idx)`: option C stores R, 2R, cached 2R, D2, ONE and the
  table, not the EDW_TMP temporaries, so those are excluded from comparisons.
* `grns_gpu.cu`: `k_edwc_table<R>` / `k_edwc_chain<R>` (grid = L/32 blocks,
  `32*T` threads, the whole point R in registers for a launch, the chain still
  split over digit ranges of ~200 ms), `GpuCRunner<R>`, mode `ecmc`
  (also part of `all`), and `-Xptxas`-independent kernel info printed at run time.

**Host test (WSL, no GPU): `make grns_edwc_test GMP_PREFIX=../../../gmp-install/wsl/6.2.1 && ./grns_edwc_test`**
PASSED: the full state (R, 2R, cached 2R, table, every lane, several chunks incl.
negated digits) is bit-identical to the option-A `HostRunner` for small 512
(K=17, T=1 and 17), small 1024 (K=33, T=3 and 11), Yao 1024 (n=7 s=5 shifted,
T=1 and 7), Yao 2048 (n=6 s=11, T=1 and 6); the factor test agrees on every
lane and p is found.

**nvcc compile check (sm_80, no GPU), `-Xptxas -v`, per kernel:**

| kernel (chain / table)        | threads | regs      | stack (chain / table) | spill st/ld (chain)  |
|-------------------------------|--------:|-----------|-----------------------|----------------------|
| small 1024 K=33 **T=11**      | 352     | 121 / 168 | 0 / 0 B               | 0 / 0                |
| small 1024 K=33 T=3           | 96      | 255 / 255 | 232 / 1152 B          | 1008 / 1488 B        |
| Yao 1024 n=7 s=5 **T=7**      | 224     | 255 / 255 | 8 / 80 B              | 8 / 8 B              |
| Yao 2048 n=6 s=11 **T=6**     | 192     | 255 / 255 | 64 / 880 B            | 156 / 144 B          |

Findings:

* Registers did what §3C predicted: stack falls from option A's 12.5 KB to 8-64
  B for the Yao chain kernels (the table kernels, which run once per chunk, spill
  more: 80-880 B). Small T=11 (7 words/value) fits in 121 regs with no spill and
  should be the small-1024 pick; small T=3 (23 words/value) is already at the
  255 cap. The Yao kernels sit at the 255-register cap (1 block/SM at 192-224
  threads; with the 67.6 KB smem the Yao-2048 block is also smem-limited to 2).
  Nothing was parked in shared memory (§12.6 fallback not needed at this point).
* **Code size is the new risk**: everything is fully unrolled so the register
  arrays are indexable at compile time. SASS (cuobjdump) is about 150k
  instructions (~2.4 MB) for the Yao 2048 chain kernel, ~55k (0.9 MB) for Yao
  1024, ~44k for small T=3 and ~12k for small T=11. Yao 2048 far exceeds the
  instruction cache, so instruction fetch from L2 may bind before MAC throughput.
  If `ecmc` shows that, the first remedy is to make the round body a non-inlined
  function over shared-memory-resident operands, or to roll the `i` (xi) loop of
  the extensions (runtime-trip-count loops with a fixed accumulator set).
* The channel-product / extension MACs are still the reference's 64-bit column
  accumulation (`cw_madd`: two 64-bit adds per MAC) and the per-channel
  constants (F1, G1, G2, Bt, Ct, the extension matrices) are read from global
  memory with warp-uniform addresses; a PTX `mad.lo.cc/madc.hi.cc` column
  chain and moving those tables to shared memory (loaded once per launch) are
  the obvious next speedups, not done here.

**GPU run:**

```
make gpu SM=80 GMP_PREFIX=...           (or build_gpu.bat 80 <mpir_dir>)
./grns_gpu ecmc [L] [B1]                L default SMs*64 (rounded up to 32), B1 default 3000
./grns_gpu all                          includes ecmc
```

`ecmc` prints, per configuration and per instantiation (T): the correctness
lines (first 8 lanes word for word vs the option-A host runner on the values
option C keeps, oracle mod N, factor test; `ecmc correctness: PASSED`), then
timing lines `... T=<t> <L> lanes B1=3000 w<=7: <curves/s> curves/s <us> us/curve`
followed by a line with regs / stack / smem / blocks-per-SM for that kernel.
Compare the `us/curve` with §11a (option A, same L, B1, chunk and window): small
1024 546.8, Yao 1024 1483.7, Yao 2048 3146.8 us/curve; the header line of the
timing section repeats these. Send back the whole output.

### 12.8 Phase 4 results (A100 80GB PCIe, cc 8.0, 108 SMs, 1.41 GHz)

`./grns_gpu ecmc` (full output in `arith/gpurns/phase4_output.txt`).

**Correctness PASSED, 0 failures**, and the full-batch lane counts are
*identical* to option A's Phase 3 run (p found 392 / 422 / 361, factor test
701 / 648 / 724 over 1024 lanes) -- so option C agrees with option A on every
lane, not only the 8 compared word for word. Verified at both T values for
small 1024.

Timing, 6912 lanes, B1 = 3000, one 65536-bit chunk, window w <= 7:

| config          | T  | us/curve | curves/s | vs option A (§11a) | kernel (chain)                  |
|-----------------|----|---------:|---------:|-------------------:|---------------------------------|
| small 1024 K=33 | 3  |    140.4 |   7121.1 |              3.9x  | 255 reg, 296 B stack, 2 blk/SM  |
| small 1024 K=33 | 11 |  **90.0**|  11114.4 |            **6.1x**| 125 reg, 0 stack, 1 blk/SM      |
| Yao 1024 n=7    | 7  |   **82.7**| 12090.9 |          **17.9x** | 168 reg, 0 stack, 1 blk/SM      |
| Yao 2048 n=6    | 6  |    229.3 |   4362.0 |             13.7x  | 255 reg, 88 B stack, 1 blk/SM   |

(option A, same run: small 1024 546.8, Yao 1024 1483.7, Yao 2048 3146.8 us/curve.)

Reading them:

* **4-18x over option A**, biggest where option A was worst (the Yao cases):
  register residency plus uniform-constant MACs remove option A's
  overhead-bound floor. Launches for Yao 2048 fell from 224 (option A) to 14,
  the point staying in registers across the whole chain within a launch.
* **The small/Yao ranking flipped.** Option A: small 1024 ~2.7x faster than
  Yao 1024. Option C: Yao 1024 (82.7) is the fastest config, just ahead of
  small (90.0) -- the n = 7 multi-word channels now run across 7 warps.
* **T = 11 beats T = 3 for small 1024** (90.0 vs 140.4): T = 11 is
  register-clean (125 reg, no spill); T = 3 is pinned at the 255 cap with a
  296 B stack spill, and the spill outweighs its 2 blocks/SM. Register-clean
  partition wins -- as §12.7 predicted. Use T = 11 for small 1024.
* **Code size did not bind.** The ~2.4 MB Yao-2048 chain kernel (the slow
  compile is this) runs at 229 us/curve, ~2.8x Yao 1024, which just tracks the
  word count (s = 11 vs 5); not fetch-bound. The §12.7 remedy (non-inlined
  round body / rolled loops) is optional tuning, not a needed fix.
* Occupancy is low by design (6-11 warps/SM, 1 block/SM except small T = 3),
  carried by ILP. Headroom likely remains if registers/code size are trimmed
  to fit 2 blocks/SM, but the win is already there with nothing in shared
  memory beyond the gather.

**Still open** (future work, not blocking): parking the constant tables in
shared memory (§12.7); HIP; and the 2-wide-round fallback for Turing's 64 KB
shared cap (Yao 2048 needs 67.6 KB, so sm_75 would need it). The option-C win
is established; these are further tuning.

### 12.9 PTX column chain (comba accumulation) -- measured

The Yao accumulation was moved from operand-scanning into 64-bit columns
(`cw_madd` -> `c[LEN]`, then `cw_norm`) to product-scanning (comba) with a
rolling 96-bit accumulator `CAcc{a0,a1,a2}` on the PTX carry chain
(`mad.lo.cc` / `madc.hi.cc` / `addc`), with an exactly-matching host fallback.
Bit-identical: every pass preserves the exact integer and the unique base-2^32
digits (wb = 32, gated by `CYao::match`); `a2` cannot overflow (<= 1 carry per
MAC, <= ~22 MACs per column). Register cost: Yao 1024 168 -> 198 (no spill);
Yao 2048 stays 255 with a tiny hot-loop spill (16 B store / 24 B load), stack
88 -> 8 B.

**Measured (A100, `run` mode, real B1, 3456 curves = one wave at T = 7):**
Yao 1024 **27 -> 15 ms/curve, 1.8x**. This is well short of the ~3x raw-MAC
ceiling (Phase 0: PTX ~30 vs portable ~9.8 MAC/clk/SM) by design -- a point op
is MACs *plus* the shared-memory xi gather, two uniform-matrix extensions, and
4 `__syncthreads` per op, none of which the chain touches. 1.8x says the inner
MAC was a bit over half the op. With the multiply now ~1.8x cheaper, the
barriers and extension-matrix work are a larger share of what remains, so the
next gains come from cutting *ops/barriers* (table-once-per-curve, mixed Z = 1
addition) rather than further MAC tuning. The 198-reg Yao 1024 kernel still ran
at one block/SM with time dropping, so the register growth did not cost
occupancy.

### 12.10 Chunk / constant / mixed-addition -- measured

Three more levers landed after the PTX chain:

* **Table-once (`once`, default).** Build R0's window table one time and run
  `[K] R0` as a single wNAF stream, instead of rebuilding the running point's
  table every ~65 Kbit chunk (~22 builds over a 1.4 Mbit K). `GRNS_EDW_CHUNKED`
  keeps the old per-chunk schedule. Same result; the saving is the table builds.
* **`__constant__` tables.** The per-modulus tables (identical for every curve)
  move from global memory to the constant bank; `up()` stages them into one
  blob, `commit()` uploads once, and the kernel prologue `ct_rebase` turns the
  stored offsets into constant-space addresses so ptxas emits `LDC`.
  `-DGRNS_CONST_TABS=0` restores global. Costs registers (Yao 1024 chain
  198 -> 250, still 1 block/SM, no spill; Yao 2048 255 -> 255).
* **Mixed Z = 1 addition** (B1 >= 20000, auto). Table odd multiples built on the
  host in affine form (Z = 1), so each chain addition drops one product
  (`D = Z * 2Z2` becomes `D = Z + Z`).

Together these took Yao 1024 from ~15 to **~12.7 ms/curve** at the real B1
(3456 curves, one wave), on top of the PTX chain's 27 -> 15. The one-launch mode
(`GRNS_TARGET_MS=1e6`, safe on the A100's no-watchdog GPU) was not used in that
run, so it is still on the table.

Mixed addition alone, measured per kernel: **~4% on 640-bit, ~1.5% on 2048-bit**
-- small and positive, as expected for a one-product-per-addition saving on the
~1/8 of chain ops that are additions. The smaller kernel gains a little more:
the big-`s` 2048 kernel spends a larger share in the extension matrices and
barriers, which mixed does not touch, so a single dropped product is diluted
more there. The gap is within config-specific op mix at these magnitudes.

A factor that turns up *before* the chain -- a failed curve build, or a failed
affine-table inversion in mixed mode -- is now captured and reported by `run`
(`EdwJob::set_setup_factor` / `lane_setup_factor`), where mixed mode previously
discarded it (and the projective path would only have caught it via the
end-of-chain gcd).

## 13. Driver: factor a given N, hand off to an FFT stage 2

`grns_gpu run <N>` runs option-C stage 1 on real curves against a supplied
modulus and writes a GMP-ECM resume line per surviving curve, so stage 2 can
continue on the CPU. Host-validated; awaiting a GPU run.

```
grns_gpu run <N> [-b1 B1] [-c curves] [-o file] [-m0 sigma0] [-q] [-d dev]
```

* `N`: an odd modulus, decimal or `0x...` hex, up to 2048 bits. The size is
  rounded up to a **256-bit band** (256 / 512 / 768 / 1024 / 1280 / 1536 /
  1792 / 2048) and the cost model picks the Yao basis for that band; larger
  needs a new band (see 13.1). If `N` shares a factor with the RNS moduli it is
  rejected (remove small factors first).
* `-b1` B1 (default 1e6), `-c` curve count, `-m0` first GKL family index
  (default 2), `-o` output file (default `gpu_save_b1.txt`), `-q` quiet, `-d`
  CUDA device.
* **Curve count defaults to one wave** and an explicit `-c` is rounded up to a
  whole wave, with a message. A wave = SMs x (resident blocks/SM) x 32 curves:
  it fills every SM. Below a wave most SMs sit idle; at or above a wave
  us/curve is flat, so whole waves are the efficient unit (A100: 1 block/SM, so
  3456 curves/wave; an explicit `-c 5000` runs 6912). The startup line already
  prints the card, SMs, memory and clock; the run prints the chosen config,
  blocks/SM and wave size.
* Each curve: after stage 1 the point is brought back to integers (CRT) and
  `gcd(X, N)` is taken. A lane with `1 < g < N` prints the stage-1 factor and
  its sigma; the rest get a resume line.

**Save line** (identical to avxecm's own Edwards `save_b1`, which the code at
`factor/avx-ecm/avxecm.c:2394` documents as GMP-ECM resume format):

```
METHOD=ECM; A=0x<4*a24 - 2 mod N>; B1=<b1>; N=0x<N>; X=0x<Z+Y>; Z=0x<Z-Y>; PROGRAM=grns_gpu;
```

`A` is the Montgomery image of the Edwards curve, `(X : Z)` its image point
`(Z+Y : Z-Y)`. GMP-ECM reads this with `A=` + `X=` and runs its (FFT) stage 2.

**Stage-2 handoff.** The resume file is consumed by `gmp-ecm -resume <file> B1 B2`
today (its stage 2 is FFT/NTT). avxecm's own FFT stage 2 (`avxecm_s2fft_run`,
section 12 note) runs in-memory and has no file-resume reader; feeding the GPU
results into *avxecm's* stage 2 specifically would need a small loader that
reads `(A, X, Z)` into avxecm's vector backend and calls `avxecm_s2fft_run`.
Deferred by choice; the save format already serves both.

**Host validation** (no GPU): the driver's post-stage-1 path (CRT-out, gcd
factor report, resume-line emission) was exercised with the host runner on
N = p*q (25-bit p): factors found on the expected lanes, survivors written as
well-formed resume lines. The GPU `run` path wraps exactly this around the
option-C kernels.

**To do on the GPU box:** `grns_gpu run <N> -b1 <B1> -c <curves>`, then
`gmp-ecm -resume gpu_save_b1.txt <B1> <B2>` for stage 2; confirm the round-trip
finds a known factor. Then: throughput optimization (section 12.7 levers).

### 13.1 Size bands (one config per 256 bits)

Within a single Yao config the per-curve cost is **flat for every N up to that
config's bit ceiling**: the RNS basis (n channels of s words) is sized for the
top of the band and used in full regardless of N, so a 400-bit and a 1000-bit N
both paid the 1024-bit kernel's cost. Runtime is a function of B1 (the scalar
length) and the basis, not of N. To stop small inputs paying the big-basis
cost, `run` and `ecmc` now carry a config per band (256-bit steps, with 640 and
896 filling in where the kernels are still cheap); the cost-model n and the
exact basis tuple per band (`grns_y_fixed_init_n`, wb = 32):

| band (bits) |  n |  s | cB/cC | kw | cneg | zw | T (=n) |
|------------:|---:|---:|:-----:|---:|:----:|:--:|-------:|
|         256 |  3 |  3 |  1/1  |  4 |  0   |  0 |  3 |
|         512 |  6 |  3 |  1/1  |  5 |  1   |  0 |  6 |
|         640 |  7 |  3 |  1/1  |  5 |  0   |  1 |  7 |
|         768 |  5 |  5 |  1/1  |  6 |  0   |  0 |  5 |
|         896 |  6 |  5 |  1/1  |  6 |  1   |  0 |  6 |
|        1024 |  7 |  5 |  1/1  |  7 |  0   |  1 |  7 |
|        1280 |  7 |  6 |  1/1  |  8 |  0   |  1 |  7 |
|        1536 |  7 |  7 |  1/1  |  9 |  0   |  1 |  7 |
|        1792 |  6 | 10 |  1/1  | 11 |  1   |  0 |  6 |
|        2048 |  6 | 11 |  1/1  | 12 |  1   |  0 |  6 |

The list lives once in `grns_edw_drv.h` as the `GRNS_YAO_CONFIGS(X)` X-macro;
`grns_gpu.cu` (run / ecmc dispatch) and `grns_edwc_test.cpp` (all-band host
check) both expand it, so a band is added or dropped in one place. `do_run`
rounds N's bit size up to a band (`bandtab`), lets the cost model pick n
(`c.n = 0`), and `match()` selects the single CYao instantiation for the basis
that produces.

**Compile time is the cost.** Each band is a distinct pair of device kernels
(chain + table), so this is the main price of the extra bands -- dominated by
the `s >= 7` configs (1536 s=7, 1792 s=10, 2048 s=11); the <= 896-bit bands
(s <= 5) are cheap, which is why 640 and 896 are worth having.
Binary size grows too, but 12.8 showed code size does not bind runtime. To trim
a slow build, comment out a band's line in `GRNS_YAO_CONFIGS`; `run` then
reports "no option-C instantiation matched" for inputs in that band.

**Host-verified (no GPU):** `grns_edwc_test` instantiates all eight bands
(compile-checking each on the host) and confirms every band is bit-identical to
option A, finding its planted factor -- all PASS. The GPU build + `ecmc` (which
now sweeps all bands) is the device-side check.

## 14. Closing the gap to gmp-ecm's GPU stage 1 (2026-12-08)

Comparison target: gchilders/gmp-ecm `gpu-stage1-dynamic` (CIOS Montgomery,
x-only ladder; a number over 1-32 lanes of a warp, solo up to ~892 bits;
128-thread blocks; even/odd aligned accumulators so each MAC is one
`IMAD.WIDE.U32.X`; run-time timing of the (TPI, L) shapes). It is ~4x faster
per curve than option C. Estimated all-in rates: ours ~8 MAC/clk/SM (Yao
1024, A100), theirs ~31 (their own T4 note, 768-bit arithmetic). The gap is
not the MAC instruction (comba 1.55 vs their form 1.25-1.36 SASS per MAC at
s = 8) but everything around it, and occupancy.

**Static SASS of the chain kernels (sm_80, CUDA 11.1):** 4.8 (1024) and 5.1
(2048) instructions per `IMAD.WIDE`, against ~1.3 ideal. Sources:
* constants: at s = 5 the warp's whole table set (F1, G1, G2, Bt, Ct, ...,
  ~100 words) is hoisted into registers (only 138 `LDC` in the kernel), so
  ~110 of the 254 registers hold constants; at s = 11 they do not fit and each
  use is an `LDC` with address arithmetic (8.6k `LDC` + 5.4k `IMAD.SHL`);
* `wb` / `mask` read from the parameter block: variable shifts and masks;
* `cw_fold`'s data-dependent loop: 230 divergent regions per kernel;
* comba accumulator shifts (`IMAD.MOV`, 0.6 per MAC at s = 5).

**Profiling package** (`prof_run.sh`, `PROF_README.md`): `grns_gpu prof
<bits>`, `-DGRNS_PROF=1` phase timers (per mul phase, per barrier, outside
mul), ncu if available.

**Experiment package** (`exp_run.sh`, `EXP_README.md`): compile-time variant
switches, all bit-identical to the baseline by construction (host test
`grns_edwc_test` passes for every host-visible combination; `prof -check`
verifies on the GPU), band-selectable builds (`-DGRNS_BANDSEL
-DGRNS_BAND_<bits>=1`). Local sm_80 compile, 1024 band:

| variant | regs | stack | instr / IMAD.WIDE |
|---|---:|---:|---:|
| base | 254 | 0 | 4.81 |
| C3 = CWB + FOLD + ADDSUB | 247 | 0 | 4.53 |
| C3 + CTAB | 255 | 0 | 4.45 |
| C3 + RW = 2 | 249 | 0 | 4.45 |
| C3 + CTAB + GSPEC | **143** | 0 | 4.61 |
| C3 + launch bounds (2 blk/SM) | 128 | 3 KB spill | |

GSPEC (one code copy per warp, channel group compile-time, constants as bank
operands) confirms the constants-in-registers diagnosis: 255 -> 143 registers,
which fits 2 blocks per SM. Its cost is code size (7 copies, ~165k
instructions) and build time (~18 min for one band here). Two pitfalls found
on the way: a pointer-walking round split and non-inlined helpers put point
values in local memory and turned `LDS` into generic `LD.E`; all option-C
functions are now `__forceinline__` and the gather buffer is named as
`extern __shared__` directly.

Not in the first package (low expected value next to the overheads above):
channel squaring (the doubling and diagonal pass cost about what the halved
products save; ~2% at s = 11) and even/odd row accumulators (~0.25
instructions per MAC).

### 14.1 Profile on the A100 (`prof_run.sh`, CUDA 13.1, no ncu permission)

One wave (3456 curves), B1 = 50000, phase timers (`-DGRNS_PROF=1`):

| band | us/curve | MAC/clk/SM | P1 chmul+F1 | S1 | P2 ext1+G | S2 | P3 ext2+alpha | outside mul |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 512 (n=6 s=3) | 363 | 5.1 | 28.2% | 0.5% | 31.1% | 0.5% | 27.4% | 12.4% |
| 1024 (n=7 s=5) | 617 | 8.0 | 27.9% | 0.3% | 35.1% | 0.3% | 26.2% | 10.1% |
| 2048 (n=6 s=11) | 5109 | 3.2 | 15.9% | 0.0% | 72.8% | 0.0% | 7.8% | 3.4% |

* **Barriers cost nothing measurable** (< 0.5%) even at one block per SM, so
  split arrive/wait barriers and narrower rounds have no barrier upside; RW = 2
  stays in the package only as a register experiment.
* The compute phases are latency-bound, not issue-bound: at 1024, 8 MAC/clk/SM
  x ~4.9 instructions per MAC is ~1.2 warp-instructions per clock of the 4 an SM
  can issue, with 7 warps per SM. More resident warps (GSPEC: 143 registers,
  2 blocks/SM) is the main lever there, with fewer instructions second.
* **2048 is pathological**: phase 2 alone takes 107k cycles per round. The 13.1
  build of that kernel has a 2.1 KB stack with 3137 LDL/STL (hot-loop spills)
  and 6830 LDC; its per-channel tables (F1/G1/G2, ~9 KB) exceed the constant
  cache. Added experiment variants with global tables (`GRNS_CONST_TABS=0`).
* CUDA 13.1 compiles differently from the local 11.1 (e.g. many SEL, 2048
  spills), so register counts measured here are only indicative; the experiment
  package records the box's own ptxas reports.

### 14.2 First experiment package (A100, shared GPU)

All 15 variants passed the GPU check (`prof -check`: word for word vs host,
oracle mod N, planted factor). The GPU was shared with another job during the
runs (4 GB more memory in use; baseline uniformly ~2.1x slower than in 14.1),
so only large within-run ratios are trusted (µs/curve, same run):

| variant | 512 | 1024 | 2048 |
|---|---:|---:|---:|
| base | 772 | 1341 | 10875 |
| C3 | 678 | 1192 | 8782 |
| global tables (`CONST_TABS=0`) | | 740 (?) | 4065 |
| C3 + global tables | 515 (2 blk/SM) | 1284 | **3953** |
| C3 + 2 blocks/SM | **494** | 1282 | 8496 |
| C3 + GSPEC | 1059 | 5265 | |

* Global tables: 2.7x at 2048 (the constant cache was thrashing). The 1024
  glob/c3glob pair disagrees (740 vs 1284) and needs a clean rerun.
* GSPEC is dropped: 7 code copies (~2.6 MB SASS) overflow the instruction
  cache; 4x slower despite 148 registers.
* RW = 2: no gain (barriers were already free, 14.1).

### 14.3 Column-scan base extension and squaring (added after 14.2)

* `GRNS_V_COLSCAN`: the base-extension sums of phases 2 and 3 scan by column
  across all N channels (one 96-bit accumulator, one carry chain per output
  channel), instead of one carry chain per input channel added into 64-bit
  columns and normalized. Static sm_80 count at 1024: 25200 -> 21080
  instructions in the chain kernel (4.46 -> 3.73 per IMAD.WIDE), registers
  unchanged.
* `GRNS_V_SQR`: the doubling's square round uses a squaring channel product
  (cross products once, then doubled with the diagonal added, as GMP's
  sqr_basecase + sqr_diag_addlsh1): S(S+1)/2 MACs instead of S^2 in the two
  channel products only. Expected gain is small (MACs: ~5% at 1024, ~7.5% at
  2048 before the doubling overhead).

Both are bit-identical (host test, all 18 configurations). Second package:
12 variants, 3 timed repeats each (min/max), GPU idle check.

### 14.4 Second experiment package (A100, idle GPU)

Baseline equals 14.1 (362 / 617 / 5085 µs/curve), repeat spread < 1%. All 36
variant/band runs passed the GPU check. µs/curve (min of 3):

| variant | 512 | 1024 | 2048 |
|---|---:|---:|---:|
| base | 362 | 617 | 5085 |
| C3 | 321 | 556 | 4231 |
| C3 + COLSCAN | **215** (2 blk/SM) | **481** | 3826 |
| C3 + COLSCAN + SQR | 218 | 485 | 3851 |
| C3 + SQR | 326 | 554 | 4022 |
| C3 + global tables | 246 | 594 | **1765** |
| C3 + global + COLSCAN | 230 | 513 | 1830 |
| C3 + 2 blk/SM | 233 | 619 | 4126 |
| C3 + global + 2 blk/SM | 252 | 585 | 2072 |

* Best per band: 512 and 1024 = C3 + COLSCAN with constant-bank tables
  (1.69x and 1.28x); 2048 = C3 + global tables (2.88x). Rates: ~8.5, ~10.3
  and ~9.3 MAC/clk/SM.
* Table placement must be per band: global tables lose at 1024 (594 vs 556)
  and win hugely at 2048 (constant-cache thrash).
* COLSCAN lowers 512 to 163 registers, so it gets 2 blocks/SM without forcing.
  Forcing 2 blocks/SM elsewhere does not pay (spills at 1024, worse at 2048).
* SQR: within noise or slightly worse; the doubling overhead eats the saved
  MACs. Not worth keeping.

### 14.5 Adopted defaults

* On by default: CWB, FOLD, ADDSUB, COLSCAN (each `GRNS_V_*=0` restores the
  old code). Removed: GSPEC, CTAB (compile-time constant offsets), RW (round
  width), SQR.
* Table placement per configuration: `CYao::CT = (table words <=
  GRNS_CT_MAXW)`, default 1024 words after the crossover package (14.6)
  (`const` vs `global` over all 10 bands) pins it. Host staging
  (`DevTabs::cmode`) and the kernel prologue (`ct_rebase`) follow `R::CT`;
  `grns_gpu prof` prints which placement a band uses.

### 14.6 Table placement crossover (A100)

The crossover package (default kernels, every band constant vs every band
global) put the crossover at 1024 bits: every band up to 1024 bits (at most 833
table words) is faster with the constant bank, every larger band (1280 bits and up, 1092+
words) with global memory. `GRNS_CT_MAXW` default is now 1024 words.
