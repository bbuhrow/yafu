# Handoff: GPU Edwards ECM stage 1 on RNS arithmetic

This file is for resuming the work on the machine with the Radeon RX 6700.
Written 2026-12-05 at the end of the planning session. The full design is in
[gpu_ecm_rns_plan.md](gpu_ecm_rns_plan.md); this summary gives the context,
the conclusions, the decisions and the exact next steps.

**Update 2026-12-07:** CUDA now comes first, because the RX 6700 is not
reachable. Phase 1 is done: `arith/gpurns/`, a word-generic RNS reference
whose core is also device code (see gpu_ecm_rns_plan.md §8). Phase 2 is
written and compile-checked: `arith/gpurns/grns_gpu.cu`, covering the GPU vs
reference test, the powm bench and the Phase 0 microbenchmarks. It is
waiting for a run on an NVIDIA machine; build and run steps are in
gpu_ecm_rns_plan.md §9. The original 2026-12-05 text follows.

**Status (2026-12-05):** planning only. No GPU code, no build changes and no measurements
yet. Every GPU throughput figure in the plan is an estimate from vendor peak
rates and must be checked in Phase 0.

## 1. Goal

Port yafu's Edwards-curve ECM to GPU (CUDA, plus HIP for AMD), starting
with stage 1, on top of yafu's RNS arithmetic. That is the Bajard two-base RNS
Montgomery with Gandino precomputation, and its Yao multi-word-channel regime.
The question asked: are the independent RNS channels well suited to a GPU?

## 2. Existing code this builds on

| What | Where | Notes |
|---|---|---|
| RNS design history and benchmarks | `docs/rns_design.md` | small regime, Yao regime, batch kernel, FP64 emulation, large-s/karatsuba |
| Small-regime RNS (Bajard + Gandino) | `arith/rns/rns.h`, `rns_ref.c`, `rns_avx512.c` | 52-bit channels 2^52 - d; redundant channel r = 2^52 (Shenoy-Kumaresan second extension); first extension inexact; Gandino-folded matrix `BtoCN` (per N); C residues pre-scaled by C_j^{-1} |
| Yao regime | `arith/rns/rns_yao.h`, `rns_yao_ref.c`, `rns_yaob_kern.h`, `rns_yao_vec.h` | n + n channels of s 52-bit words; single-word extension constants prod(dc_j - db_k), up to n ~ 9-11 with the trailing-zero shift; batch kernel `rnsyb_*` = 8 curves per vector, channels as the loop index, all constants broadcast |
| RNS backend inside AVX-ECM | `factor/avx-ecm/avxecm_rns.c` | uses the `rnsyb` batch layout, lane = curve, R = M_B |
| Edwards stage 1 (CPU) | `factor/avx-ecm/avxecm_edwards.c` | a = -1 extended coordinates, dbl-2008-hwcd / add-2008-hwcd-3, Hisil T-skipping, cached table with 2d folded in, wNAF with w <= 10, scalar in 64k-bit chunks of prime powers, ends with the Montgomery image (Z+Y : Z-Y) for stage 2 |
| Edwards design and bounds | `docs/avxecm_edwards_plan.md` | §C2 cost per bit (RNS, sqr = mul: ~7.8-8.1 mulmods per bit); §E2: the RNS chains stay < 5kN, against limits of mul inputs < 8kN and submod adding 2kN |
| Curve family | `factor/avx-ecm/avxecm.c` ~line 3346 | GKL family (iv), d = -e^4, 16 divides #E; host-side GMP |
| CUDA build plumbing | `Makefile` (§4c CUDA detection), `common/lanczos/gpu/*.cu` | no HIP support yet |

Key facts from the CPU work (`rns_design.md`):
* Small regime ~ CIOS in operation count: two extensions are ~2K^2 MACs, and
  squaring gets no discount. On the CPU it now loses to AVX-ECM's template
  cores at every size.
* Yao beats AVX-ECM from ~1.5k bits: 1.2x at 2048, 1.8x at 4096 bits. Above
  16k bits, large-s Yao with karatsuba channels gives 2.4-3.3x over the
  karatsuba REDC.

## 3. Conclusions of the analysis

1. **Channels do not cut the work.** The base extensions are all-to-all within
   one number and dominate the cost. The channel-wise products are a small
   part.
2. **What RNS buys on a GPU is state distribution.** A radix number cannot be
   split across threads without passing carries and the sequential
   Montgomery q digits between them (CGBN does this with shuffles). An RNS
   number splits by channel with only two all-gathers of the xi vector per
   mulmod. A curve's whole Edwards state can therefore be spread over a few
   warps and kept in registers for the entire stage 1.
3. **GPU lanes should be curves; channels are the split across warps.** All
   curves share N, so the Gandino-folded matrices are identical for every
   curve. With the 32 lanes of a warp = 32 curves on the same channel, every
   matrix entry is warp-uniform: a constant-bank operand on NVIDIA, an SGPR
   on AMD, at no memory cost. Over a batch of curves the extension is a GEMM
   with one shared matrix, so tensor cores are a later option.
4. **Stage 1 never diverges.** All curves run the same scalar, the same wNAF
   digits and the same table index.
5. **The arithmetic win comes only from the Yao regime.** At 32-bit words,
   multiply-adds per mulmod:

   | bits | CIOS | RNS small | Yao |
   |---:|---:|---:|---:|
   | 1024 | 2 048 | ~2 380 | ~1 500 |
   | 2048 | 8 192 | ~8 840 | ~4 400-5 500 |
   | 4096 | 32 768 | ~34 000 | ~13 600 |

   Below ~1.5k bits RNS has no arithmetic edge. Its remaining advantages there
   are register residency and HIP portability (CGBN is CUDA-only).
6. **The Yao constants do not depend on word size.** They are ~40-44 bits at
   n = 8, so in 32-bit words they take 2 words for n >= ~7. At n <= 6 they may
   fit in 1 word with the trailing-zero shift (to be measured).
7. **Sanity estimate:** RTX 4090, 2048-bit Yao is ~0.6-1.2e9 mulmods/s, about
   70 Rocket Lake cores of the CPU Yao8 kernel. B1 = 11e7 is ~1.3e9 mulmods
   per curve. Not a target.

### Mapping options (plan §3)
* **A. Lane = curve, the whole mulmod per thread** (a direct port of
  `rnsyb`). Simplest, no barriers, constants uniform. But values (~524 B
  each at 2048 bits) cannot sit in registers, so it streams through L1/L2 and
  is likely L2/DRAM-bound. Use it as the correctness baseline.
* **B. One thread per channel.** Constants become non-uniform (one LDS per
  MAC) and need 65-130 threads per curve. Rejected.
* **C. Target design.** A block handles 32 curves; warp g owns channel group g
  (K/t channels per base in the small regime, one whole channel per base in
  Yao with t = n). Extensions: write the xi slice to shared memory, one
  barrier, each thread reads all K xi of its curve. Independent mulmods are
  batched into rounds of 4: a doubling is {X^2, Y^2, Z^2, (X+Y)^2}, then
  {EF, GH, FG, [EH]}; an addition is {A, B, C, D}, then the same 4. That is
  2 barriers per round and 4 per point op. Point state stays register
  resident (~150 registers per thread at t = 16, 2048 bits). Result: 32-64
  curves per SM and ~4-8k curves in flight. Register pressure is the main
  tuning constraint, especially for Yao.
* **D. Later:** tensor-core extensions with byte-sliced INT8 GEMMs.

### Word backends (plan §2)
* **W32:** moduli 2^32 - d, redundant channel 2^32 (free), 96-bit
  accumulator, ~3 integer instructions per MAC.
* **W30:** moduli and constants < 2^30, so 16 products fit one 64-bit
  accumulator (`IMAD.WIDE` / `v_mad_u64_u32`), ~2 issue slots per MAC.
* **W24 (AMD idea):** 24-bit multiplies are full rate on RDNA, 32-bit
  probably quarter rate.
* **F52:** FP64-emulated 52-bit channels, reusing the CPU non-IFMA tables.
  Only for H100/MI300; set aside, since consumer FP64 is 1/16-1/64 rate.

### Stage 1 specifics (plan §4)
* The scalar and wNAF digit stream are built on the host and are shared by all
  curves. Options: per-chunk tables like the CPU, or one wNAF of the whole
  scalar from P with a single table.
* GPU window w = 6-8 (35-140 KB of table per curve at 2048 bits), ~3-5% more
  work than the CPU's w = 10.
* A persistent kernel processes D digits per launch: keep each launch under
  the Windows TDR (~2 s), and use launch boundaries for progress and
  checkpoints.
* End of stage: download, CRT on the host, gcd on X, Montgomery image (Z+Y :
  Z-Y), then CPU stage 2 (AVX-ECM) or a save file.
* The bounds must be re-derived for k = nB + 2 at 32-bit channels (k ~ 67 at
  2048 bits). The method is the same as `avxecm_edwards_plan.md` §E2.

## 4. Decisions made

* **Target: consumer NVIDIA**, so the integer word backends (W32/W30) lead.
* **First hardware: Radeon RX 6700 (RDNA2, gfx1031), through HIP.** Wave32
  is native, so the layouts are identical to NVIDIA warps.
* **One CUDA-dialect source compiled by nvcc or hipcc.** Vendor-specific code
  lives only in a word layer (`gpu_rns_word.h`: PTX `asm` for CUDA, plain
  64-bit C and `__builtin_amdgcn_*` for HIP). Warp size and word width are
  compile-time parameters. Word-width tuning on the 6700 must not be baked
  in, since NVIDIA's rates differ.
* The original dev machine (Windows, Intel Iris Xe, CUDA 11.1 nvcc, no HIP)
  cannot run GPU code.

## 5. Open questions (not yet answered)

1. Size range: large-N ECM (1-4k+ bits, one N, thousands of curves) is the
   RNS sweet spot. NFS/SIQS cofactorization (< ~300 bits, many N) should stay
   radix thread-per-curve. Confirm the scope.
2. Stage 2 stays on the CPU (like GMP-ECM's GPU mode) for now, or is a GPU
   stage 2 planned later?
3. Is an NVIDIA box with GMP-ECM's CGBN GPU stage 1 available as a yardstick?

## 6. Next steps on the RX 6700 machine

**Step 0: toolchain.** gfx1031 is not on ROCm's official Linux support list.
* Linux: install ROCm and try compiling with `--offload-arch=gfx1031`, or run
  as gfx1030 with `HSA_OVERRIDE_GFX_VERSION=10.3.0`.
* Windows: check whether AMD's HIP SDK supports the RX 6700 (unverified).
* Get a trivial HIP kernel running and reading back results.

**Phase 0: microbenchmarks.** Write a HIP microbenchmark of MAC throughput
for:
* the W32 3-instruction chain;
* W30 `v_mad_u64_u32` 64-bit accumulation;
* W24 `v_mad_u32_u24` / `v_mul_hi_u32_u24`;
* a uniform (SGPR) constant operand against an LDS broadcast;
* `__syncthreads` cost at 8 and 16 waves per block.

**Phase 1: word-generic references (CPU, can be done anywhere).** Generalize
`rns_fixed_init` / `rns_ctx_init` and `rnsy_fixed_init_n` / `rnsy_ctx_init`
(52-bit is hard-coded through `RNS_WBITS` / `RNS_MASK52`) to w in {32, 30,
24}. Test against GMP: random chains, worst-case inputs, and bounds at the
new k. Measure the Yao constant widths for n = 4-12.

**Phase 2: option A kernel (lane = curve).** Batch mul/sqr/add/sub/powm,
bit-exact against the Phase 1 reference in every lane, benchmarked against
the CPU engines.

**Phase 3: Edwards stage 1 on option A.** Validate with fixed curves: each
lane's final point must equal `avxecm_edw_stage1`'s mod N, plus known-factor
finds.

**Gate:** is option A compute-bound or memory-bound?

**Phase 4: option C** (register-resident channel groups, rounds of 4
mulmods), small regime then Yao.

**Phase 5: yafu integration.** `ecm -gpu` (GPU stage 1 + CPU stage 2), a
`GPU_ECM=cuda|hip` Makefile option, then the NVIDIA bring-up.

## 7. How to resume

Bring this file and `docs/gpu_ecm_rns_plan.md` to the other machine (commit
and pull, or copy both). Start a session in the yafu checkout there with
something like:

> Read docs/gpu_ecm_handoff.md and docs/gpu_ecm_rns_plan.md. We are resuming
> the GPU Edwards ECM / RNS port on the machine with the RX 6700. Start with
> Step 0 (HIP toolchain on gfx1031), then Phase 0.

Session memory on the old machine does not transfer. Everything needed is in
these two files.
