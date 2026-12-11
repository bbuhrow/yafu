# GPU Edwards ECM stage 1 on CIOS Montgomery arithmetic (N <= 2048 bits): plan

Status: P0-P5 implemented 2026-12-09 (host-verified; GPU measurements
pending, see §9). Decisions taken: own engine (no CGBN); CIOS configs every
128 bits up to 1024 bits for now (L = 4, 8, ..., 32); RNS/Yao serves > 1024
bits for now and stays in the tree, build-optional (`-DGRNS_NO_RNS=1`).
Originally written as a plan, 2026-12-09. Companion to docs/gpu_ecm_rns_plan.md, whose §14
measured the RNS/Yao kernels against gmp-ecm's CIOS GPU stage 1 and concluded
that the base extensions, constant tables and shared-memory gather cost more
than the ~2x MAC saving buys. This plan replaces the *arithmetic* under the
existing GPU Edwards stage 1 with word-serial Montgomery multiplication (CIOS)
for N up to 2048 bits. RNS/Yao stays in the tree for N > 2048 bits.

## 0. Summary

* **Keep everything above the arithmetic.** Curves (GKL family (iv), a = -1
  twisted Edwards, 16 | #E), the stage-1 scalar and wNAF, the host-built affine
  table and mixed addition, the extended-coordinate formulas with Hisil
  T-skipping, the round structure (up to 4 independent products per round),
  the oracle / planted-factor checks, the `run` driver and the GMP-ECM resume
  line are all reused as they are. They already see the arithmetic only through
  a small engine interface (`R` in grns_edw_ops_c.h).
* **New engine `CMont<L, TPI>`:** N in L 32-bit words in Montgomery form
  (R = 2^(32L)), each curve's numbers spread over TPI adjacent threads of one
  warp (TPI in {1, 2, 4, 8, 16, 32}), W = L / TPI words per thread. CIOS
  multiplication with the word broadcast and the one-word shift done by warp
  shuffles inside the curve's thread group: no shared memory, no barriers.
* **Why it should win:** per product 2L^2 + L MACs, but at ~1.3-1.5
  instructions per MAC instead of our 3.7, no tables (N and n' are shared by
  every curve, so they are warp-uniform constants), and W chosen so a thread
  needs ~100-160 registers instead of 240-255. With the Edwards formulas we
  need ~7.9 products per scalar bit (measured), so the same multiplier speed
  as gmp-ecm buys a cheaper curve step on top of the stronger curves.
* **Bit-size granularity improves for free:** the cost depends on L, so N can
  be served in 32-bit steps (or any coarser set we choose to instantiate)
  instead of the RNS 256-bit bands.

## 1. What the curve code needs from the arithmetic (the seam)

The option-C point code is templated on an engine type `R`
(arith/gpurns/grns_edw_ops_c.h):

| used by the point code | today (CYao / CSmall) | CMont |
|---|---|---|
| `typename R::V` | a thread's slice of one value (NW words) | the thread's W words of one value (+ nothing redundant) |
| `r.add(z, x, y)`, `r.sub(z, x, y)` | per-channel add / sub with folds | multi-word add / sub mod N (lazy, §3.4) |
| `r.mul<CNT>(op[])` | one round of CNT <= 4 products: 3 phases, 2 barriers | CNT independent CIOS products, interleaved for ILP; no barriers |
| `cm_load` / `cm_store` (free functions) | block-major, lane = curve, warp = channel group | must become engine members: lane group = curve |
| `R::T`, `R::NW`, `R::shwords()`, `Cx<T>` | 32 curves per block, T warps | 32 / TPI curves per warp, any warps per block, 0 shared words |
| `R::Par`, `R::Eng`, `R::match()`, `R::kind()` | RNS tables, host engine | {N, n', L} and a host CIOS engine |

`edw_dbl_c`, `edw_add_cq`, `edw_cache_c`, `edw_identity_c` use only `V`,
`add`, `sub` and `mul`, so they are reused unchanged. `edw_chain_c` and
`edw_table_c` additionally call `cm_load` / `cm_store`; moving those two into
the engine (as `r.load(v, blk, idx)` / `r.store(...)`) is the only change the
curve code needs. The kernels `k_edwc_table` / `k_edwc_chain` in grns_gpu.cu
hard-code "32 curves per block, 32 T threads" in their grid arithmetic; that
becomes `R::CURVES_PER_BLOCK` / `R::THREADS_PER_BLOCK`.

Host side, `EdwJob` (grns_edw_drv.h) touches the RNS setup only through
`S->nw`, `S->N()`, `S->to_monty`, `S->from_monty` and the option-C packing
(`nwt` / `cmap` / `pack_c` / `unpack_c`). Everything else in it (curve setup,
affine tables, chunking, wNAF, oracle, factor test, save line) is
representation-independent.

## 2. Thread mapping

* **A curve is TPI adjacent lanes of one warp;** a warp holds 32 / TPI curves.
  Thread k of a group holds words [kW, (k+1)W) of every value of its curve
  (little-endian across the group).
* **Block size** is independent of the arithmetic: e.g. 128 or 256 threads,
  chosen for occupancy. No shared memory is needed for the arithmetic.
* **W = L / TPI is the main knob.** The chain keeps ~12 values live (point,
  cached table point, the dbl/add temporaries), so registers ~ 12 W + the
  multiplier's accumulators (~2W + a few). W = 8 is ~120 registers (4 blocks
  of 128 threads per SM on A100), W = 16 is ~230. Rough starting points:

| bits | L | TPI candidates | W |
|---:|---:|---|---:|
| 256 | 8 | 1, 2 | 8, 4 |
| 512 | 16 | 1, 2, 4 | 16, 8, 4 |
| 1024 | 32 | 2, 4, 8 | 16, 8, 4 |
| 1536 | 48 | 4, 8 | 12, 6 |
| 2048 | 64 | 4, 8, 16 | 16, 8, 4 |

  Larger TPI means more shuffles per MAC (§3.2) but fewer registers and more
  curves resident; the best TPI per L is found by measurement (§6, P3), as
  gmp-ecm does by run-time timing.

## 3. The multiplier

### 3.1 CIOS, one thread per curve (TPI = 1)

The textbook word-serial loop, all in registers:

    for i in 0..L-1:
        t += a * b[i]                 (L MACs, carry chain)
        m  = t[0] * n'  mod 2^32
        t += m * N, then t >>= 32     (L MACs, carry chain)
    if t >= N (or a cheaper bound test, 3.4): t -= N

* N and n' are the same for every curve: N's words are **warp-uniform
  constant-bank operands** of the multiply-add (`IMAD r, r, c[bank][off], r`),
  so the reduction half costs no registers and no loads.
* Even/odd accumulators: accumulate the even and odd 64-bit columns in two
  separate rows so each multiply-add is one `IMAD.WIDE.U32(.X)` with its carry
  in the instruction (`mad.lo.cc` / `madc.hi.cc` chains in PTX), ~1.25-1.35
  SASS instructions per MAC; the rows are merged once per outer step.
* `mul<CNT>` issues the CNT (<= 4) independent products interleaved step by
  step, so each warp has 4 independent carry chains in flight. That is the ILP
  the round structure already gives us for free.

### 3.2 TPI > 1 (shuffles inside the curve's group)

Each thread owns W words of a, of the accumulator t and of N. Per outer step i:

1. `b[i]` is broadcast from its owner (`__shfl_sync` within the group).
2. Each thread adds its `a_slice * b[i]` into its t slice (W MACs).
3. The group's lowest thread computes `m = t[0] n'`; broadcast (one shuffle).
4. Each thread adds `m * N_slice` (W MACs; N words still constant-bank operands
   indexed by the thread's rank in its group).
5. Shift t down one word: each thread passes its lowest word to its neighbour
   (one shuffle); the carry out of a slice is kept in a spare word and
   resolved lazily (carry-save between slices), with one full carry
   propagation per product at the end.

So ~3 shuffles per outer step for 2W MACs. The overhead fraction is ~3 / (2W),
which is why W >= 8 is preferable and TPI is not simply "as large as fits".

### 3.3 Squaring

Edwards doubling is 4 squares + 3 products, so ~half of all products are
squares. A Montgomery square can skip half of the a*b partial products
(L(L+1)/2 instead of L^2) but not the reduction (still L^2 + L), so it saves
~25% of a square's MACs, ~12% of all MACs. Unlike the RNS case (where only
the channel products benefited and the gain vanished), this is worth a
measured variant. It needs separated product-then-reduce (SOS) instead of the
interleaved CIOS loop, so it is a later phase.

### 3.4 Range and lazy reduction

* Choose L with N < R / 4 (two spare bits) wherever possible, i.e.
  L = ceil((bits + 2) / 32). Then Montgomery products of inputs in [0, 2N)
  stay in [0, 2N) with **no final subtraction** (Walter's bound), and add can
  stay unreduced once before the next multiply. Only N within 2 bits of a
  multiple of 32 needs an extra word, or a branchless final subtraction.
* The bounds through `edw_dbl_c` / `edw_add_cq` (sums of up to 3-4 values into
  a product, the 2d factor in the table) must be re-derived for [0, k N) inputs,
  as was done for the RNS chain (< 5kN). This sets how often add/sub must
  reduce (one conditional subtract) and how many spare bits L must leave.
* Results only reach the host through `from_monty` + reduction mod N, so any
  representative is fine for the gcd and the resume line.

### 3.5 Implementation choice: own code vs CGBN

NVlabs' CGBN library implements exactly this (TPI-based Montgomery
arithmetic, tuned PTX) and is what gmp-ecm's GPU stage 1 builds on.
**Recommendation: write our own engine** in the existing framework, using
CGBN only as a reference. Reasons: it must plug into `R` and the round
structure (4 interleaved products), it should keep the host build and the
bit-exact host reference (§4), the HIP target in docs/gpu_ecm_rns_plan.md §0a
rules out a CUDA-only dependency, and the multiplier is a few hundred lines.
(Decision point: if the HIP goal is dropped, CGBN as a dependency is a
faster first version.)

## 4. Host side and correctness

* **`MontSetup`** next to the RNS `Setup`: N, L, n', R^2 mod N; `to_monty`,
  `from_monty`, `N()`, `nw = L`. `EdwJob` takes either setup through a small
  common interface (a template parameter or a struct of function pointers).
* **Host reference engine `MEng`:** the same CIOS loop in portable C on
  uint32 words (lane-strided, like `YEng`), compiled for host and device. The
  GPU result must be **bit-identical** to it, the same rule the RNS work
  relied on; that requires the host and device to make the same lazy-reduction
  decisions, which they do because the algorithm fixes them.
* **Checks reused unchanged:** word-for-word GPU vs host on the first lanes,
  the affine oracle mod N, the planted-factor test (N = p q), and `prof
  -check`. A new host test `gmont_test` checks `MEng` against GMP
  (`mpz_mul` + `mpz_mod` on converted values) for every instantiated L,
  including N at the top of each size and N with no spare bits.
* **Layout:** `buf[(idx * L + w) * Lcurves + curve]` stays the host layout;
  `pack` / `unpack` for CMont reorder it so a warp's loads are coalesced:
  word w of thread-rank k of curve c sits at
  `((block * nval + idx) * W + w) * THREADS_PER_BLOCK + thread`.

## 5. Code layout and build

(As built, the layout is simpler: `gmont.h` + `gmont_ops_c.h`, one translation
unit; see §9.)

* New files in arith/gpurns (they share the driver and the curve code):
  `gmont_core.h` (host/device CIOS, MEng), `gmont_ops.h` (`CMont<L, TPI>`),
  `gmont_setup.c` / `.h` (MontSetup), `gmont_test.c` (host checks). The kernels
  stay in grns_gpu.cu, instantiated for CMont configs as well.
* **Config list** as an X-macro like `GRNS_YAO_CONFIGS`: `GMONT_CONFIGS(X)`
  with (L, TPI) pairs. Every pair is a pair of device kernels, and compile time
  grows with L (the 2048 RNS band already takes minutes), so:
  instantiate a subset (e.g. L = 8, 10, 12, ..., 16, 20, 24, ..., 64), split
  the instantiations over several .cu translation units built in parallel,
  and keep `-DGRNS_BANDSEL`-style selection for experiment builds.
* **Dispatch in `run` / `ecmc` / `prof`:** N <= 2048 bits -> smallest
  instantiated L with two spare bits, best TPI from the config table;
  N > 2048 bits -> the Yao bands as now. An override flag forces RNS for
  comparison.

## 6. Phases

Each phase ends with a host test in WSL and, from P2 on, one GPU experiment
package (build + check + time + pack, as `exp_run.sh` does now).

**P0. Seams, no behaviour change.**
Move `cm_load` / `cm_store` into the engines, give the kernels
`CURVES_PER_BLOCK` / `THREADS_PER_BLOCK`, and put `EdwJob` behind a setup
interface. Done when the RNS host test is bit-identical and the A100 timings
are unchanged.

**P1. Host CIOS.**
`MontSetup`, `MEng` (CIOS on uint32), `gmont_test` vs GMP for all L in
8..64, and `CMont<L, 1>` running on the host through `HostRunner`: the
Edwards chain with Montgomery arithmetic must pass the oracle and planted-
factor tests on the host. Done when every L passes.

**P2. GPU, one thread per curve (TPI = 1), L <= 16.**
Device `CMont<L, 1>` with the constant-bank N operands and interleaved
products; kernels instantiated for L = 8, 12, 16. GPU check (`prof -check`)
and timing against the RNS 256 / 512-bit numbers (512: 215 µs/curve at
B1 = 50000, idle A100). First real answer to "how much faster is CIOS here".

**P3. TPI > 1 and the PTX multiplier.**
Shuffle CIOS (§3.2), even/odd accumulators in PTX, all L up to 64. Experiment
package: every (L, TPI) candidate from §2 at 512, 1024, 1536 and 2048 bits,
3 repeats, registers / blocks per SM recorded. Pick the TPI per L; compare
with RNS (1024: 481 µs/curve, 2048: ~1765).

**P4. Driver.**
`GMONT_CONFIGS` with the chosen (L, TPI), split translation units, dispatch
by size, `run` end to end: GPU stage 1, then `gmp-ecm -resume` stage 2 finds a
known factor. RNS remains the > 2048-bit path.

**P5. Tuning (measured, each a switch like the §14 variants).**
Squaring (§3.3); skipping final subtractions with spare bits (§3.4); block
size and launch bounds; the one-launch mode on GPUs without a watchdog;
`mul<CNT>` interleave depth.

## 7. Expected outcome (paper)

* MACs per product: 2L^2 + L (512: 528, 1024: 2080, 2048: 8256), about 1.0x,
  1.5x and 1.8x our Yao counts at those sizes.
* Instructions per MAC: ~1.3-1.5 all-in (vs 3.73 for Yao at 1024 and ~4.4 at
  2048), so instructions per product roughly 0.6x of Yao's at 1024 and 2048,
  and under 0.5x at 512 (where Yao's MAC advantage is gone and its overhead
  per MAC is highest).
* Occupancy: ~120-160 registers at W = 8 instead of 240-255, so 2-4x the
  resident warps, which on the §14.1 profile (latency-bound at 7 warps per SM)
  is worth more than the instruction count.
* Against gmp-ecm's GPU stage 1 with the same multiplier quality: ~7.9
  products per scalar bit (Edwards extended, mixed adds, w <= 7) instead of
  ~10 for an x-only Montgomery ladder, so ~20% less work per curve and bit,
  with stronger curves.

## 8. Decisions (2026-12-09)

1. Own engine, no CGBN (§3.5).
2. Size granularity for the first measurements: L = 4, 8, ..., 32 (every 128
   bits up to 1024). Compile time and comparisons stay small; finer steps or
   L > 32 (up to 2048 bits) come after the first package.
3. RNS: serves N > 1024 bits for now; the code stays. `-DGRNS_NO_RNS=1` builds
   without the option-C RNS kernels, `-DGMONT_NONE=1` without CIOS, and the
   run-time flag `-rns` forces RNS where both exist.

## 9. Implementation (2026-12-09)

Files (arith/gpurns):

* `gmont.h` — `gmont_par` (L, fs, n', N, M), the host/device reference
  `gmont_mul / add / sub` and `MEng` (the option-A engine), the GMP context
  (`gmont_ctx_new`, `to_monty`, `from_monty`), and the config list
  `GMONT_CONFIGS(X)` = X(L, TPI, FS) for L = 4..32 step 4, FS = 0 and 1, with
  per-L TPI defaults `GMONT_TPI_<L>` (4, 8: 1; 12-20: 2; 24-32: 4) and the
  experiment selector `-DGMONT_LSEL -DGMONT_L_<L>=1`. `gmont_choose(bits)`
  picks the smallest L with bits <= 32 L; FS = 0 if bits <= 32 L - 2.
* `gmont_ops_c.h` — `CMont<L, TPI, FS>`, the option-C engine:
  * block = `GMONT_WPB` warps (default 4, 128 threads), TPI adjacent lanes per
    curve, W = L / TPI words per lane; no shared memory, no barriers.
  * Range policy: FS = 0 ("lazy", N < R/4): values in [0, 2N), no final
    subtraction in mul, add / sub reduce by 2N. FS = 1 (full size): values in
    [0, N), conditional subtraction after every product.
  * `mul1` (any TPI): CIOS with the y word and m broadcast by `__shfl_sync`,
    the one-word shift by `__shfl_down_sync`, two overflow words per lane
    resolved at the end with one carry-lookahead over a ballot (no
    data-dependent loops). Rows in PTX `mad.lo.cc / madc.hi.cc`
    (`GMONT_V_PTX=1`, default) or portable 64-bit C (`=0`).
  * `mul1_dual` (TPI = 1, `GMONT_V_DUAL=1`, default): dual accumulators by
    absolute word position (E: pairs at even positions, O: at odd), so every
    product lands in an aligned register pair; the CIOS shift is renaming. The
    first SASS look at `mul1` showed about one `IMAD.MOV` per `IMAD.WIDE`
    (realigning pairs between the even and odd chains); this removes that.
    Each chain ends with a single `addc` into the word above its top (never
    yet a product target, so it cannot overflow). Static SASS of the L = 8
    chain kernel: 9208 instructions / 3006 IMAD.WIDE / 3039 moves (first
    version) -> 6048 / 3181 / 177 (dual, short tails), 134 registers;
    about 1.9 instructions per MAC all-in. TPI = 1 is fully unrolled, so code
    and compile time grow as L^2 (an L = 32 TPI = 1 build did not finish in
    45 min): TPI = 1 is for small L.
    Carry-flag primitives (`gm_madlo_cc` ...) are one PTX instruction each on
    the device and a bit-exact emulation on the host, so host tests check the
    device's instruction sequence.
  * `sqr` (`GMONT_V_SQR=1`, TPI = 1): SOS squaring (cross products once,
    doubled, plus diagonal, then a separate reduction), used for the
    first doubling round (X^2, Y^2, Z^2, (X+Y)^2). Off by default until
    measured.
  * One algorithm, two exchange policies: on the host all TPI ranks of a curve
    run in one call (`GmX<TPI>` reads the other ranks' arrays), so the host
    test runs the device's per-rank code.
* Seams (P0): the point code loads / stores state through the engine
  (`r.load / r.store`), which owns the layout; engines publish `TPB` (threads
  per block), `CPB` (curves per block), `blk_words(nval)`, `MONT`, `macs()`;
  `EdwJob::pack_r / unpack_r / words_r<R>` pick the layout; `Setup` has a
  Montgomery mode (`Cfg::mont`, `Setup::mctx`, `m_eng()`). The kernels launch
  `L / R::CPB` blocks of `R::TPB` threads. Squaring rounds call `r.sqr`
  (RNS engines forward to `mul`).
* Dispatch (P4): `run`, `prof` and `ecmc` use CIOS when `gmont_choose` finds a
  compiled config (N <= 1024 bits) and RNS otherwise; `prof <bits>` uses the
  exact size for CIOS (the RNS band otherwise); `-rns` forces RNS.

Verification so far (host, WSL g++):

* `gmont_test`: reference vs GMP and every `CMont` vs the reference, word for
  word, for mul / sqr / add / sub, random and edge operands (0, 1, N-1, M-1,
  all-ones words, values just below M), all L, both FS, TPI 1-16; seeds 7, 11
  and others; with `GMONT_V_SQR` and `GMONT_V_DUAL` on and off: PASSED.
* `grns_edwc_test`: the full Edwards table + chain on `CMont` (34 cases: every
  L, both FS, default and alternative TPI) bit-identical to option A on `MEng`,
  planted factor found, no factor-test disagreement; the 18 RNS cases
  unchanged: PASSED.
* sm_80 build (CUDA-only, `-DGRNS_NO_RNS=1`): clean, no spills in any CIOS
  kernel (54-208 registers; TPI = 2 at L = 20 is the largest).
* Harness fix found on the way: `check_oracle` now returns "no verdict" when
  Z = 0 mod the test prime (a degenerate point from an exceptional case of the
  addition law mod a 25-bit p). Seen once, in a CIOS run whose state was
  bit-identical to option A; it said nothing about the engine.
* Not yet run on a GPU: the PTX rows, shuffles and ballots are exercised only
  there. `prof <bits> -check` (GPU vs host word for word, oracle, planted
  factor) is the first thing the experiment package runs for every variant.

Next: the experiment package (`exp_run.sh`, `EXP_README.md`), then pick
TPI / variants per L from the numbers, then extend L past 32 toward 2048 bits.

## 10. A100 run 1 (exp_out_20261210_0800, 2026-12-10)

All 49 variant/size checks PASSED on the GPU (word for word vs the host,
oracle, planted factor): the PTX rows, shuffles and ballots are correct.
The GPU had 2 other compute processes resident (0-20% utilization); repeats
agreed within 0.5%.

Best chain µs/curve (B1 = 50000) vs RNS:

| bits | best CIOS | setting | RNS |
|---|---|---|---|
| 126 | 5.9 | TPI 1 | |
| 254 | 21.0 | TPI 1, 8 warps/block | 112 |
| 382 | 50.1 | TPI 1 | |
| 510 | 86.0 | TPI 1 (672 B stack) | 216 |
| 638 | 232 | TPI 4 | |
| 766 | 255 | TPI 2 | 429 |
| 894 | 354 | TPI 2 | |
| 1022 | 448 | TPI 2 | 481 |
| 1024 (fs = 1) | 715 | TPI 4 (old default) | 481 |

Findings:
* Fewer threads per curve is better at every size. The run-1 defaults (TPI 2
  for L 12-20, 4 for L 24-32) were wrong; new defaults TPI 1 up to L = 16, 2
  above.
* Fewer resident warps per SM ran faster: 8 warps/block (1 block, 8 warps)
  beat 4 warps/block (3 blocks, 12 warps) by 1.45x at 510 and 1022 bits, and
  2 warps/block (6 blocks, 12 warps) matched 4 warps/block exactly. Suspected
  cause: instruction-cache thrashing. The chain kernels are 140-350 KB of SASS
  because every product of the point formulas is inlined; blocks at different
  points of the code evict each other. This also fits L = 32 falling short of
  L^2 scaling from L = 8 (448 vs ~336 expected).
* Dual accumulators beat single at TPI 1 (382: 50.1 vs 66.5). PTX rows mostly
  beat C rows. The squaring product and outer unrolling were mixed or small.

Run 2 package (built 2026-12-10): new defaults (`GMONT_WPB` 8, TPI above);
`-occ K` caps chain blocks per SM by padding dynamic shared memory;
`GMONT_NOINLINE=1` makes each product a call to one out-of-line copy per
config (`gm_mul_ni`, operands and result by value, parameters from a
`__device__` copy uploaded before each launch; the 64 KB constant bank is
full). On sm_80 the out-of-line L = 8 chain kernel is 2360 instructions
(6048 inlined), 25 call sites, no stack. Rolled multiplier loop
(`GMONT_LOOP_MINL` 24, `GMONT_LOOP_K` 4) from L = 24, as gmp-ecm's GPU code
does above L = 20: the y words are copied and shifted down K words per trip so
the rows index statically; the accumulator shift between trips is register
moves. TPI 1 in loop mode uses the single-accumulator rows (the dual ones
index by absolute position). Host tests pass with the loop at every L and
K = 3 (falls back to 2/1), 4, 8. Variants and how to read them:
`arith/gpurns/EXP_README.md`.

### FP64 engine (added to the run 2 package, 2026-12-10)

`CDpf<n>` (gmont_ops_c.h): N in n 52-bit limbs, R = 2^(52 n), lazy, TPI 1.
Limb products on the FP64 units as in Emmart, Luo, Weems (ARITH 2018):
`h = fma_rz(a, b, 2^104)`, `s = (2^104 + 2^52) - h`, `l = fma_rz(a, b, s)`;
the doubles' bit patterns are the integer halves plus fixed offsets, added
directly into unnormalized 64-bit accumulators, offsets removed per row.
It derives from `CMont<ceil(52 n / 32), 1, 0>`: storage, load / store and
add / sub are shared (values < 2N in 32-bit words; add / sub do not depend on
R). `gmont_par` gained `n52`, `ninv52`, `N52[]`, `Nd[]`; `gmont_ctx_new_dpf`;
the host reference `gmont_mul_r52` (exact 52 x 52 products, portable);
Setup mode `mont = 2`; driver flag `-dpf`; configs `-DGDPF_N_<n>=1` (none by
default). Rows unrolled up to n = 10, rolled from n = 13 (`GDPF_LOOP_MINN`),
rows per trip the largest divisor of n up to 4.

Host tests: reference vs GMP and `CDpf` vs reference (gmont_test, all n,
3 N shapes, edge operands, rolled at every n with K = 3, 4, 5) and the full
Edwards stage 1 (grns_edwc_test, 16 FP64 cases) pass. sm_80: n = 5 no spills
(130 registers), n = 10 255 registers with 44 B spill; n = 10 chain kernel
6040 DFMA + 3380 DADD (vs 12780 IMAD.WIDE for 32-bit L = 16 at TPI 1).
Paper cost per 52-bit product: 3 FP64-pipe ops vs 2.64 IMAD.WIDE for the
same bits, so the outcome hinges on the A100's relative FP64 / IMAD.WIDE
rates and pipe overlap; `grns_gpu micro` now measures those (k_pipe).
