# Hittmeir Smooth Subsum Search (SSS) — implementation & optimization handoff

This document is a handoff for continuing optimization of yafu's standalone
Smooth Subsum Search factorizer. It assumes no prior context from the session
that wrote the code.

- **Paper:** M. Hittmeir, *Smooth Subsum Search — A heuristic for practical
  integer factorization*, arXiv:2301.10529v2 (2023). A copy sits in the repo
  root: `hittmeir_smooth_subsum_search_2301.10529v2.pdf`. Section 3 is the
  algorithm; Section 3.2 + the `search(k,R,P)` pseudocode are what the code
  mirrors.
- **Source:** `factor/qs/hittmeir_siqs.c` (one self-contained file).
- **CLI:** `hsss(N)` — function index 86 in `top/cmdParser/calc.c`; prototype
  `void hittmeir_siqs(fact_obj_t*)` in `include/qs.h`.
- **Status:** factors correctly (18/22/33/44/53/60-digit semiprimes verified). It
  is a faithful, *working* implementation meant to be benchmarked against
  yafu's SIQS, not yet a tuned competitor.
- **2026-12 update:** added a Knuth-Schroeppel multiplier, union-find cycle
  construction (replacing single-LP equality pairing), relation de-duplication,
  and an optional double-large-prime (2LP) path via microecm. See §4 and §8.
  Net result: the **multiplier is a clear win** (2.6x at 44 digits, neutral
  above); **2LP is net-negative at 44-60 digits** and is off by default. The
  runtime knobs `HSSS_DLP`, `HSSS_MULT`, `HSSS_SEED` (env vars) drive A/B tests.

The goal of SSS is the same as the Quadratic Sieve — find `x` with `f(x) =
(x+⌈√N⌉)² − N` smooth over a factor base — but it **replaces sieving with a
collision search** over affine transforms of the polynomial roots. That
collision search is the novel part and the main thing worth making fast.

---

## 1. Build, run, benchmark

The dev machine is Windows; the author builds under WSL (gcc) and MSVC
(`build.vc22`). In WSL:

```
cd /mnt/c/projects/factoring/yafu
make yafu          # build the yafu binary specifically
```

**Build gotchas (WSL sandbox):**
- Build the `yafu` **target explicitly** (`make yafu`). The default `make`
  also builds the `msieve` helper binary, which links `-lz`; if `zlib1g-dev`
  is absent the link fails. `yafu` itself does **not** need zlib.
- `config.mk` points GMP/ECM at `../gmp-install/wsl/...`. The headers used for
  quick syntax checks live at `/mnt/c/projects/factoring/gmp-install/include`.
- Syntax-only check of just this file:
  ```
  gcc -fsyntax-only -std=gnu11 -Wall -Wextra -DUSE_SSE2 \
    -I include -I ytools -I ysieve -I arith -I arith/limb -I common \
    -I ms_include -I /mnt/c/projects/factoring/gmp-install/include \
    factor/qs/hittmeir_siqs.c
  ```
  (The two `included from .../hittmeir_siqs.c:NN` lines that appear are context
  for a pre-existing warning inside a yafu header, not this file.)

**Run / benchmark:**
```
echo "hsss(<N>)" | ./yafu -v        # -v (VFLAG>0) enables progress + timing
```
`-v` prints a SIQS-style `\r` progress line during the gather and a per-phase
timing breakdown at the end. Use a true semiprime (two primes); if a small
factor-base prime divides `N`, the factor-base build short-circuits and prints
no timing. The RNG is seeded from `fobj->lcg_state` (system entropy), so
candidate counts and times vary run to run — average a few runs when comparing,
or add a fixed-seed path for reproducible A/B (see §6).

A handy WSL prime generator (Miller–Rabin) used during development:
```python
# nextprime helper — multiply two of these for a semiprime of chosen size
```
(there is none committed; generate test semiprimes however you like).

---

## 2. Current performance profile

Representative `-v` timing breakdowns (one run each; ±noise from the RNG):

| phase                | 44-digit (m=700) | 53-digit (m=2000) |
|----------------------|------------------|-------------------|
| factor-base build    | ~0.001 s         | ~0.01 s           |
| precompute (Γ/δ)     | ~0.000 s         | ~0.01 s           |
| **search (gather)**  | **0.157 s**      | **2.56 s**        |
| &nbsp;&nbsp; M⁻¹ inverses | 8.7%        | 9.2%              |
| &nbsp;&nbsp; build roots B | 7.7%       | 8.4%              |
| &nbsp;&nbsp; collide/cand  | 33.8%      | 32.3%             |
| &nbsp;&nbsp; smooth_batch  | 36.8%      | 32.5%             |
| cycle build          | ~0              | ~0                |
| linear algebra       | ~0.009 s        | ~0.1 s            |
| sqrt / gcd           | ~0.004 s        | ~0.02 s           |

**The gather dominates.** Within it, `collide/cand` and `smooth_batch` are the
two big, roughly-equal costs, with the per-search M⁻¹ inversions and root-list
build each ~8–9%. Linear algebra and sqrt are negligible at these sizes (but
LA will not stay negligible — see §5).

The timing instrumentation (the `hsss_prof_t` accumulators and the
`hsss_lap()` helper) is already in place; new work can add more counters the
same way.

---

## 3. Algorithm → code map

`f(x) = (x + H)² − N`, `H = ⌈√N⌉`; `(x+H)² ≡ f(x) (mod N)`.

- **F** = odd primes `p < B` with `(N|p)=1`, size `m`. **S** = first `n` of F
  (`n = m/5`). `μ = ∏ S`. Sizes `m,n` from paper Table 1 by digit count.
- Roots of `f` mod `p`: `s_{p,1}, s_{p,2} = (±√N − H) mod p` (Tonelli–Shanks).
- Precompute: `Γ_i = (μ/p_i)·((μ/p_i)⁻¹ mod p_i)` and
  `δ_i = Γ_i·(s_{i,2}−s_{i,1})` (switch a root choice by `x ± δ_i mod M`).

`search(k,R,P)` — one global search, in `hsss_search()`:
1. pick `k=6` random indices `I ⊂ {0..n-1}`;
2. `M = ∏_{i∈I} p_i`;
3. `μ_p = M⁻¹ mod p` for all `p ∈ F\S`  → profiled as **M⁻¹ inverses**;
4. `x = (Σ_{i∈I} Γ_i·s_{i,1}) mod M`;
5. for each `i∈I`: `x += δ_i (mod M)`; build list B of `r_k=(s_{p,k}−x)·μ_p mod p`
   for all `p∈F\S`  → profiled as **build roots B**;
6. for each prime `q|M` (`q≠p_i`): `κ_k = q·r_k mod p`, tally; a `κ` seen in
   `≥3` primes is a collision → candidate `x̃ = x + κ·(M/q)`, value
   `f(x̃)/(M/q)` → profiled as **collide/cand**;
7. candidates are appended to a batch; `smooth_batch` runs per flush →
   **smooth_batch**; cofactor 1 ⇒ full relation, cofactor `< 128·p_m` ⇒ partial.

Then: build cycles (fulls + single-large-prime-paired partials) → GF(2)
null-space → for each dependency `X=∏(x̃+H)`, `Y=√∏f`, test `gcd(X∓Y, N)`.

### Key functions (by name; line numbers drift)
- `hsss_build_fb` — F/S construction, roots. Uses `soe_*` + `ShanksTonelli_1`.
- `hsss_precompute` — `μ`, `Γ_i`, `δ_i`.
- `hsss_search` — the core (steps 1–7 above). Takes a `hsss_batch_t*`,
  `hsss_prof_t*`, `hsss_scratch_t*`.
- `hsss_smooth_batch` — Bernstein remainder tree: product tree of candidates,
  reduce `Fprod` once at the root, descend, then per-leaf square-and-gcd to get
  the smooth-free cofactor.
- `hsss_flush_batch` — run `smooth_batch` over the pending batch + classify.
- `hsss_factor_F` — fully factor one `f(x)` over F (for the LA exponent rows and
  the sqrt exponent sums).
- `hsss_try_dep` — turn one null-space dependency into a gcd split.
- `hittmeir_siqs` — entry point: param selection, gather loop, cycles, LA, sqrt.

### Data structures
- `hsss_fb_t` — F as SoA (`p[]`, `s1[]`, `s2[]`, `logp[]`), plus `μ`, `Γ[]`, `δ[]`.
- `hsss_scratch_t` — the **collision counter**: `cnt[2B+1]` tallied by
  `κ+B`, with a `touched[]` index list so only touched entries are re-zeroed
  per `(i,q)` pair (no full memset, no qsort). `kappa[]` collects the colliding
  values. Allocated once, reused across all searches.
- `hsss_batch_t` — pending candidates (`v[]` = value, `x[]` = argument, `g[]` =
  cofactor out), plus `bits` = running sum of candidate bit-lengths. Flushed
  when `bits ≥ fprod_bits` (see §4), at a memory cap, or every 64 searches.
- Relations: `hsss_rel_list_t` of `{mpz x; uint64 lp}` (lp=1 ⇒ full).

---

## 4. Optimizations already done (and why)

1. **Collision tally, not sort.** The first version built a `K` array of
   `4·|F\S|` κ-values per `(i,q)` and `qsort`ed it. Replaced by the
   direct-address counter in `hsss_scratch_t` (increment, record on reaching 3,
   clear via touched-list). **~12× on the collide phase.**
2. **Bernstein remainder tree for smooth_batch.** The first version did a huge
   `Fprod mod candidate` plus a gcd-strip loop per candidate. Replaced by a
   product tree + single root reduction + descent. Edge grows with `m`.
3. **Candidate batching with a bit budget.** Searches accumulate candidates;
   `smooth_batch` runs per flush. **Critical tuning:** flush on a *bit budget*
   (`batch.bits ≥ mpz_sizeinbase(Fprod,2)`), **not** a fixed count. A fixed
   large count builds a product tree far bigger than `Fprod` and makes
   smooth_batch *slower* at small `m`; sizing the batch product to ≈`Fprod`
   keeps the tree right-sized at every `m` (44-digit search 0.206→0.157 s).
4. **Knuth-Schroeppel multiplier (2026-12).** `hsss_choose_multiplier` is a
   faithful standalone copy of SIQS's `choose_multiplier_siqs` scoring (we do
   *not* call that function: it reads `siqs_primes`, a global lazily initialized
   only inside the SIQS driver, so calling it elsewhere segfaults). We factor
   `k·N` internally; multiplier primes become one-root primes of F (sqrt(0)=0,
   so **do not** call `ShanksTonelli_1` on them — it infinite-loops on `a==0`);
   the final gcd is reduced mod the original `N` to strip `k`. **Big win at the
   smaller end**: 44-digit 0.55→0.21 s; roughly neutral by 53-60 digits.
5. **Union-find cycles + de-duplication (2026-12).** Partials are combined into
   cycles via union-find over the large-prime graph (vertices = large primes +
   a "1" vertex; relations = edges; a loop-closing edge = one cycle). This
   replaced the old single-LP equality pairing and, crucially, keeps the GF(2)
   matrix at `(#cycles)×(|F|+1)` instead of exploding to include an LP column
   per distinct large prime. Relations are de-duplicated by `x̃` first
   (SSS regenerates the same collision; duplicate partials would pair with
   themselves into trivial `f²` cycles → trivial gcds). Gather now terminates on
   the *actual* union-find cycle count, not an `R−L` estimate (which badly
   undercounts).

---

## 5. Optimization opportunities (ranked, with specifics)

### A. Multithreading the gather — biggest win, not yet started
Each `search(k,R,P)` is independent (it only reads the shared factor base /
precompute and appends candidates). yafu already has a thread pool
(`ytools/threadpool.h`, used throughout `SIQS.c`). Give each worker its own
`hsss_scratch_t` and `hsss_batch_t` + RNG stream, run searches in parallel, and
merge relations under a lock (or per-thread relation lists merged at flush).
The gather is ~95% of runtime, so this is close to linear speedup in cores.

### B. M⁻¹ inverses (~9% of search) — easy win
`hsss_search` step 3 computes `M⁻¹ mod p` for every `p∈F\S` with `mpz_invert`
(a GMP call per prime). `M mod p` and the inverse both fit in 32/64-bit:
replace `mpz_invert` with yafu's `modinv_1(uint32,uint32)` (in
`arith/limb/limb1.h`) on `(uint32_t)mpz_fdiv_ui(M,p)` — removes the GMP call
overhead for `nlarge` inversions every search. Note that Montgomery batch
inversion does **not** apply here (the moduli `p` differ), so this is a
constant-factor win, not an asymptotic one. A larger structural idea: `M` is a
product of `k` S-primes, so `M⁻¹ mod p = ∏ q_j⁻¹ mod p`; precomputing
`q⁻¹ mod p` for `q∈S, p∈F\S` is feasible at small/mid `m` (table `n×nlarge`)
but blows up at `m=30000` — only worth it with a size guard.

### C. build roots B (~8%) — modest
Step 5 recomputes `x mod p` for all `p∈F\S` with `mpz_fdiv_ui` each inner
iteration. `x < M` and `M` is small (product of k≈6 primes ≲ 2^k·avg); the
reductions are cheap but numerous. Candidates: keep `x` in a form that updates
incrementally as `δ_i` is added; or vectorize the `(s−x)·μ_p mod p` loop.

### D. collide/cand (~33%) — the inner loop
- The counter key is `int64`; at small/mid `m` the whole `cnt` span (`2B+1`)
  fits in L2 and `uint32` counts are fine. Consider `uint16` counts (saves
  cache) with an overflow guard, and SoA-friendly access.
- We push 4 representatives (`κ`, `κ−p` for each of 2 roots) per prime. If a
  cheaper collision test suffices, fewer touches = less work.
- SIMD the `κ_k = q·r_k mod p` evaluation across primes (Montgomery/Barrett
  with per-prime precomputed magic numbers — the factor base is fixed).
- The candidate build does an `mpz` `f(x̃)` + `divisible_p` + `divexact` per
  collision; most collisions are genuine, but screening with the `logp` sum
  (already stored) before the full `mpz` work could cut wasted big-int ops.

### E. smooth_batch (~33%) — batch-gcd & large-prime yield (RESOLVED 2026-12)
**Finding:** the existing `hsss_smooth_batch` *is already* a Bernstein/Gerbicz
batch-gcd — the same core algorithm as `relation_batch`'s remainder tree. So
"batch-gcd via relation_batch" offers no smoothness-*detection* speedup; its only
real additions are product-tree node caching (~2× on the multiply portion, 64
MB/thread) and the ecm cofactor-splitting backend. We therefore kept the local
tree (which also extracts the exact smooth-*free* cofactor `g[i]` incl.
multiplicity — `relation_batch`'s single squarefree gcd does not, and feeding raw
values in would misclassify squared FB primes as large primes) and added only the
splitting backend: a `getfactor_uecm` call on each surviving cofactor in
`(lpmax, lpmax²]` to capture 2LP relations.

**Result: 2LP is net-negative at 44-60 digits and is off by default**
(`HSSS_USE_DLP 0`, env `HSSS_DLP=1` to re-enable). The 2LP path cut searches by
only ~5% (the extra large primes mostly appear once and never close a cycle),
while the per-candidate microecm splitting plus the far larger relation set
roughly *doubled* total time (60-digit: 15.1 s → 27.5 s). It would likely only
pay off at much larger `m`, where gather dominates overwhelmingly and large-prime
reuse is high. A 3LP path (tecm) was not pursued for the same reason.

- **Speed (still open):** if keeping the local tree, cache the top of the `Fprod`
  reduction across flushes, and tune the bit-budget multiple (currently
  1×`fprod_bits`; sweep 0.5–4× and measure).
- **De-dup/cycle overhead (minor, open):** the per-flush `hsss_dedup_rels` +
  `hsss_count_cycles` both sort the whole relation list; at large `m` this is a
  few percent of gather. Could be made incremental.

### F. Linear algebra — required before large `m`
LA is a bit-packed **Gaussian** null-space (`hittmeir_siqs`, the `E`/`Hm`
matrices). It is `O(ncyc²·ncols/64)` time and `O(ncyc·ncyc/64)` memory — fine
to a few thousand columns, but it will dominate and then explode past
`m≈5000`. Swap in **block Lanczos**. yafu already has it:
`qs_solve_linear_system` (`factor/qs/msieve/gf2.c`) driven via
`find_cycles3`/`yafu_find_factors`. Reusing that path means adapting SSS
relations into yafu's `siqs_r`/`qs_la_col_t` structures (non-trivial but
well-scoped), or porting the block-Lanczos kernel to operate on SSS's own
relation format.

### G. Parameter tuning
`m,n` come from Table 1; `k=6`, `HSSS_COLLIDE_MIN=3`, partial cutoff
`128·p_m`, and the batch bit-budget are all `#define`/literals near the top of
the file. None have been swept on this implementation. A small tuning harness
(fixed seed, grid over `k`, `n/m` ratio, cutoff) would likely find easy wins —
the paper itself notes `n=m/5` and `k=6` came from experiments on their Python
prototype, not necessarily optimal here.

---

## 6. Correctness & testing notes

- **How to verify:** run `hsss(p·q)` for known primes `p,q` and check the
  printed factors. The trio used during development: `961748941·982451653`
  (18d), `32416187567·32416190071` (22d), `10000000000000061·10000000000000079`
  (33d); plus 44- and 53-digit two-prime products.
- **Reproducible A/B:** the gather is RNG-driven, so wall-clock varies. Set the
  env var `HSSS_SEED=<n>` for a fixed RNG seed (added 2026-12), and
  `HSSS_DLP=0/1`, `HSSS_MULT=0/1` to toggle the two features at runtime without
  rebuilding. Example sweep:
  `for d in 0 1; do for m in 0 1; do HSSS_SEED=1 HSSS_DLP=$d HSSS_MULT=$m \
   bash -c 'echo "hsss(<N>)" | ./yafu -v'; done; done`
- **Gotchas baked in:**
  - `soe_wrapper` must be called with a reasonably large `highlimit`; it only
    `munmap`s its prime buffer, so a tiny range gives an invalid-free. The FB
    build sizes the range up front from ~`4m` (do not "optimize" it back to a
    small starting range).
  - Partial large primes are assumed `< 128·p_m`, which is `< 2³²` for the
    supported `m` range; `hsss_factor_F` divides the lp via a 64-bit mpz to be
    safe regardless.
  - GF(2) memory is `O(ncyc²/64)` — another reason block Lanczos is needed for
    large `m`.
- Build must stay clean under the project's `-Wall -Wconversion`.

---

## 7. Suggested order of work

1. **Multithread the gather** (§A) — largest speedup, unlocks realistic
   benchmarking against SIQS.
2. ~~Adopt `relation_batch` / 2LP~~ **(DONE 2026-12, §E)** — 2LP implemented and
   measured net-negative in range; left off by default behind `HSSS_DLP`.
   Multiplier + union-find cycles + de-dup also landed (§4).
3. **Block Lanczos** (§F) — needed before testing `m ≳ 5000` (≈60+ digits).
4. **M⁻¹ via `modinv_1`** (§B) and the collide-loop micro-opts (§D) — cheap,
   do alongside.
5. **Parameter sweep** (§G) once the above make runs fast enough to iterate —
   now scriptable via `HSSS_SEED`/`HSSS_DLP`/`HSSS_MULT`.

Then benchmark `hsss(N)` vs `siqs(N)` across 40–90 digits and record where SSS
is competitive — that comparison is the whole point of the standalone build.
