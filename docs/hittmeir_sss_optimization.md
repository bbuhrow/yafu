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
- **Status:** factors correctly (18/22/33/43/53/60-digit semiprimes verified). It
  is a faithful, *working* implementation meant to be benchmarked against
  yafu's SIQS, not yet a tuned competitor.

### 2026-12 iteration summary (read this first)

Four features were prototyped on top of the original working implementation. One
was kept; three were measured and reverted. The git history holds both states:

- `3218839` — original standalone SSS (first working version).
- `31e9b65` — **experiment branch**: Knuth-Schroeppel multiplier + 2LP via
  microecm + union-find cycles + relation de-dup. Preserved for reference.
- `09e4014` — **current HEAD**: reverts the 2LP/union-find/de-dup machinery,
  **keeps only the multiplier**. This is what the source file currently is.

**Kept (a win):** the Knuth-Schroeppel multiplier (§5.4). **Reverted (did not
pay off):** 2LP/DLP, union-find cycle construction, and relation de-dup (§6) —
they slowed the common case even with 2LP disabled. See §5 for what helped and
§6 for what didn't and why.

> **Note on env knobs:** an earlier draft of this doc referenced `HSSS_DLP`,
> `HSSS_MULT`, and `HSSS_SEED` environment variables for A/B testing. Those
> lived only on the reverted experiment branch (`31e9b65`) and are **not** in
> the current source. The multiplier is a compile-time `#define`
> (`HSSS_USE_MULTIPLIER 1`); the RNG is seeded from `fobj->lcg_state`. To
> reproduce the A/B harness, cherry-pick the knobs from `31e9b65` or re-add a
> `getenv` seed path (see §8).

The goal of SSS is the same as the Quadratic Sieve — find `x` with `f(x) =
(x+⌈√N⌉)² − N` smooth over a factor base — but it **replaces sieving with a
collision search** over affine transforms of the polynomial roots. That
collision search is the novel part and the main thing worth making fast. The
central structural fact to keep in mind (it explains most of §6) is in §6.0:
**SSS has no sieve, so it pays an explicit per-candidate smoothness cost that a
sieve gets for free.**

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
or add a fixed-seed path for reproducible A/B (see §8).

---

## 2. Current performance profile

Representative `-v` timing breakdowns (one run each; ±noise from the RNG;
multiplier on, which is HEAD):

| phase                | 43-digit (m=700) | 53-digit (m=2000) |
|----------------------|------------------|-------------------|
| factor-base build    | ~0.001 s         | ~0.01 s           |
| precompute (Γ/δ)     | ~0.000 s         | ~0.01 s           |
| **search (gather)**  | **~0.15 s**      | **~2.25 s**       |
| &nbsp;&nbsp; M⁻¹ inverses | 8.7%        | 9.2%              |
| &nbsp;&nbsp; build roots B | 7.7%       | 8.4%              |
| &nbsp;&nbsp; collide/cand  | 33.8%      | 32.3%             |
| &nbsp;&nbsp; smooth_batch  | 36.8%      | 32.5%             |
| cycle build          | ~0              | ~0                |
| linear algebra       | ~0.009 s        | ~0.1 s            |
| sqrt / gcd           | ~0.004 s        | ~0.02 s           |

Fixed-seed end-to-end totals on the development trio (multiplier on):
18-dig 0.004 s, 22-dig 0.004 s, 33-dig 0.017 s, 43-dig 0.156 s, 53-dig 2.25 s.

**The gather dominates (~95%).** Within it, `collide/cand` and `smooth_batch`
are the two big, roughly-equal costs, with the per-search M⁻¹ inversions and
root-list build each ~8–9%. Linear algebra and sqrt are negligible at these
sizes (but LA will not stay negligible — see §7).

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
  Multiplier-aware: primes dividing `k` become one-root primes (do **not** call
  `ShanksTonelli_1` on them).
- `hsss_choose_multiplier` — standalone Knuth-Schroeppel scoring (§5.4).
- `hsss_precompute` — `μ`, `Γ_i`, `δ_i`.
- `hsss_search` — the core (steps 1–7 above). Takes a `hsss_batch_t*`,
  `hsss_prof_t*`, `hsss_scratch_t*`.
- `hsss_smooth_batch` — Bernstein remainder tree: product tree of candidates,
  reduce `Fprod` once at the root, descend, then per-leaf square-and-gcd to get
  the smooth-free cofactor.
- `hsss_flush_batch` — run `smooth_batch` over the pending batch + classify
  (cofactor 1 ⇒ full `R`; `< lp_cut = 128·B` ⇒ partial `P`).
- `hsss_factor_F` — fully factor one `f(x)` over F (for the LA exponent rows and
  the sqrt exponent sums).
- `hsss_try_dep` — turn one null-space dependency into a gcd split. The gcd is
  taken against `k·N` then reduced mod the original `N` to strip the multiplier.
- `hittmeir_siqs` — entry point: multiplier choice, param selection, gather
  loop, cycles, LA, sqrt.

### Data structures
- `hsss_fb_t` — F as SoA (`p[]`, `s1[]`, `s2[]`, `logp[]`), plus `μ`, `Γ[]`, `δ[]`.
- `hsss_scratch_t` — the **collision counter**: `cnt[2B+1]` tallied by
  `κ+B`, with a `touched[]` index list so only touched entries are re-zeroed
  per `(i,q)` pair (no full memset, no qsort). `kappa[]` collects the colliding
  values. Allocated once, reused across all searches.
- `hsss_batch_t` — pending candidates (`v[]` = value, `x[]` = argument, `g[]` =
  cofactor out), plus `bits` = running sum of candidate bit-lengths. Flushed
  when `bits ≥ fprod_bits` (see §5.3), at a memory cap, or every 64 searches.
- Relations: `hsss_rel_list_t` of `{mpz x; uint64 lp}` (lp=1 ⇒ full).

---

## 4. What is implemented (current HEAD, `09e4014`)

The committed factorizer is the **original SSS gather/LA path plus the
Knuth-Schroeppel multiplier**, specifically:

- Full faithful SSS: factor-base/`S` build, `Γ/δ` precompute, the global
  `search(k,R,P)` collision core, Bernstein batch-smoothness remainder tree,
  **single-large-prime** cycle construction (partials sorted by large prime and
  paired on equality), bit-packed GF(2) **Gaussian** null-space, and the final
  square-root / gcd split.
- **Knuth-Schroeppel multiplier**, on by default (`HSSS_USE_MULTIPLIER 1`).
- Single large primes only (1LP). Partial cutoff `128·B`.
- One-run RNG seeded from `fobj->lcg_state`; `-v` profiling/progress.

It is **not** multithreaded, does **not** use block Lanczos, and does **not**
use 2LP, union-find cycles, or relation de-dup (those were tried and reverted —
§6).

---

## 5. What improved performance, in iteration order (with numbers)

These are the changes that helped and are in HEAD. Items 1–3 were made while
bringing the first version up to speed; item 4 is the 2026-12 win.

1. **Collision tally, not sort.** The first version built a `K` array of
   `4·|F\S|` κ-values per `(i,q)` and `qsort`ed it. Replaced by the
   direct-address counter in `hsss_scratch_t` (increment, record on reaching 3,
   clear via a touched-list). **~12× on the collide phase** — the single
   biggest gather speedup.
2. **Bernstein remainder tree for `smooth_batch`.** The first version did a huge
   `Fprod mod candidate` plus a gcd-strip loop *per candidate*. Replaced by a
   product tree + single root reduction + descent, so the expensive primorial
   reduction is done once for the whole batch instead of once per candidate.
   The per-candidate advantage grows with `m`.
3. **Candidate batching with a bit budget.** Searches accumulate candidates and
   `smooth_batch` runs per flush. **Critical tuning:** flush on a *bit budget*
   (`batch.bits ≥ mpz_sizeinbase(Fprod,2)`), **not** a fixed count. A fixed
   large count builds a product tree far bigger than `Fprod` and makes
   `smooth_batch` *slower* at small `m`; sizing the batch product to ≈`Fprod`
   keeps the tree right-sized at every `m` (43-digit search 0.206 → 0.157 s).
4. **Knuth-Schroeppel multiplier (2026-12, kept).** `hsss_choose_multiplier` is
   a faithful standalone copy of SIQS's `choose_multiplier_siqs` scoring. We do
   **not** call that function directly: it reads `siqs_primes`, a global lazily
   initialized only inside the SIQS driver, so calling it elsewhere segfaults.
   We factor `k·N` internally; multiplier primes become one-root primes of F
   (`√0 = 0`, so **do not** call `ShanksTonelli_1` on them — it infinite-loops
   on `a == 0`); the final gcd is reduced mod the original `N` to strip `k`.
   **Effect:** choosing `k` so small primes are more often quadratic residues
   raises smoothness density and cuts the number of searches needed — ~2.6×
   fewer searches at 43 digits (464 → 156), a clear win at the small end,
   roughly neutral by 53–60 digits (where the factor base already covers the
   small primes well). On by default.

---

## 6. What didn't work (and why)

### 6.0 The structural reason — SSS has no sieve
This frames every negative result below. In SIQS the sieve makes smoothness
detection essentially free per location: it adds logs across the interval and
only ever examines the handful of positions that "light up," so a non-smooth
location costs one `+=`. SSS replaces the sieve with the collision search and
must then **actively test every candidate for smoothness** via the remainder
tree. The tree is quasi-linear and already amortizes the primorial reduction
over the batch, but the gather still pays a real per-candidate cost that a sieve
avoids. Consequently, anything that **adds per-candidate work to the gather**
tends to lose, and anything that **trades relations for per-candidate speed**
has to overcome SSS already being relation-starved relative to a sieve. Both
patterns below are instances of this.

### 6.1 Two large primes (2LP/DLP) via microecm — net-negative, reverted
Added a `getfactor_uecm` split on each surviving cofactor in `(lpmax, lpmax²]`
to capture 2LP relations. **Result: net-negative at 44–60 digits.** It cut
searches by only ~5% (the extra large primes mostly appear once and never close
a cycle) while the per-candidate microecm splitting plus the far larger relation
set roughly **doubled** total time (60-digit: 15.1 s → 27.5 s). Reverted in
`09e4014`; the implementation survives on `31e9b65` behind what was then
`HSSS_USE_DLP`/`HSSS_DLP`. A 3LP path (tecm) was not pursued for the same
reason. It would likely only pay off at much larger `m`, where gather dominates
overwhelmingly and large-prime reuse is high.

### 6.2 Union-find cycles + relation de-dup — overhead, reverted
The experiment branch replaced single-LP pairing with union-find over the
large-prime graph, plus a per-flush de-dup of relations by `x̃` (SSS regenerates
the same collision, and duplicate partials would pair into trivial `f²` cycles →
trivial gcds), plus an exact per-flush cycle count. This is the *correct* design
for a heavy 2LP regime, but with 2LP off it only added overhead to the 1LP path
that never needed it: the per-flush `qsort`-based de-dup and cycle counting
pushed the 43-digit gather from ~0.157 s to ~0.55 s. Since 2LP itself didn't
pay off, the machinery it enables didn't either. Reverted together with 2LP;
HEAD uses the original single-LP equality pairing and an `R − distinct_lp`
cycle *estimate* for the termination test.

### 6.3 Batch-GCD via yafu's `relation_batch` — no detection speedup
Investigated swapping `hsss_smooth_batch` for yafu's `relation_batch` module.
**Finding:** the existing tree *is already* a Bernstein/Gerbicz batch-gcd — the
same core remainder-tree algorithm. `relation_batch` offers no smoothness-
*detection* speedup; its only real additions are product-tree node caching
(~2× on the multiply portion, ~64 MB/thread) and an ecm cofactor-splitting
backend. We kept the local tree (it also extracts the exact smooth-*free*
cofactor including multiplicity, which `relation_batch`'s single squarefree gcd
does not — feeding raw values in would misclassify squared FB primes as large
primes) and only borrowed the ecm backend for the 2LP experiment, which then
didn't pay off (§6.1). Net: the batch-gcd question is settled — no change.

### 6.4 (Related, SIQS side) M/q sub-sieve — net-negative
Not in this file, but the same lesson: sieving the `a/qᵢ` children inside SIQS
(`USE_SS_SEARCH`) cost 10–15% for ~1% more relations. The paper's win is the
subset-sum collision search itself, not a partial sieve bolted onto it.

### 6.5 Shelved idea — small-prime early-abort filter
A forum technique (`fsmooth_batch`) proposes a cheap √B-smooth-part pre-filter:
extract only the ≤√B smooth part, discard any candidate whose part isn't large
enough to possibly be B-smooth, and run the full test on the few survivors. It
is the *right direction* (a cheap pre-filter is the only real way to beat the
sieve's free rejection — §6.0), but its headline 30× is measured against a naive
per-candidate baseline the remainder tree already beats, and it is lossy
(discards >half of genuine smooths), which SSS can ill afford. **Shelved**, not
rejected; prototype behind a knob and A/B before trusting it (§7.5).

---

## 7. Optimization opportunities, ranked by importance

Ordered by expected impact on making SSS competitive with SIQS. The gather is
~95% of runtime, so items that attack it come first.

### 7.1 Multithread the gather — biggest win, not yet started
Each `search(k,R,P)` is independent (it only reads the shared factor base /
precompute and appends candidates). yafu already has a thread pool
(`ytools/threadpool.h`, used throughout `SIQS.c`). Give each worker its own
`hsss_scratch_t` and `hsss_batch_t` + RNG stream, run searches in parallel, and
merge relations under a lock (or per-thread relation lists merged at flush).
Close to linear speedup in cores, and it unlocks realistic benchmarking.

### 7.2 Inner-loop constant factors — compounding, cheap
These attack the dominant single-thread per-search cost, so they multiply with
threading. Do them together.
- **M⁻¹ inverses (~9%):** step 3 calls `mpz_invert` per prime. `M mod p` and the
  inverse fit in 32/64-bit — replace with `modinv_1(uint32,uint32)`
  (`arith/limb/limb1.h`) on `(uint32_t)mpz_fdiv_ui(M,p)`, removing the GMP call
  overhead for `nlarge` inversions every search. (Montgomery batch inversion
  does **not** apply — the moduli differ — so this is a constant-factor win.)
- **collide/cand (~33%), the inner loop:** SIMD the `κ_k = q·r_k mod p`
  evaluation across primes with per-prime Barrett/Montgomery magic numbers (the
  factor base is fixed, so precompute them once). Screen candidates with the
  stored `logp` sum before doing the full `mpz` `f(x̃)` / `divexact`. Consider
  `uint16` collision counts (cache) with an overflow guard.
- **build roots B (~8%):** keep `x` in a form that updates incrementally as each
  `δ_i` is added, instead of recomputing `x mod p` for all `p∈F\S` each inner
  iteration; or vectorize the `(s−x)·μ_p mod p` loop.

### 7.3 Block Lanczos — required before large `m` (≈60+ digits)
LA is a bit-packed **Gaussian** null-space, `O(ncyc²·ncols/64)` time and
`O(ncyc²/64)` memory — fine to a few thousand columns, but it dominates and then
explodes past `m ≈ 5000`. Swap in **block Lanczos**. yafu already has it:
`qs_solve_linear_system` (`factor/qs/msieve/gf2.c`) via
`find_cycles3`/`yafu_find_factors`. Reusing that path means adapting SSS
relations into yafu's `siqs_r`/`qs_la_col_t` structures (well-scoped), or
porting the block-Lanczos kernel to SSS's own relation format. This is a
prerequisite for testing the larger-`m` regime where SSS's asymptotics could
actually matter, so it ranks high despite LA being negligible today.

### 7.4 Parameter sweep
`m,n` come from paper Table 1; `k=6` (`HSSS_K_DEFAULT`),
`HSSS_COLLIDE_MIN=3`, the partial cutoff `128·B` (`HSSS_PARTIAL_MULT`), and the
batch bit-budget are all `#define`/literals near the top of the file. None have
been swept on this implementation. A fixed-seed tuning harness (grid over `k`,
`n/m` ratio, cutoff, budget multiple 0.5–4×) would likely find easy wins — the
paper's `n=m/5` and `k=6` came from their Python prototype, not necessarily
optimal here. Cheap once §7.1 makes iteration fast; needs the fixed-seed path
below.

### 7.5 Small-prime early-abort pre-filter (shelved — §6.5)
If revisited, prototype a √B-smooth-part early-abort in front of
`hsss_smooth_batch` behind a knob and A/B on the fixed-seed 43/53/60-digit set.
Only nets out if candidate *generation* is cheap relative to the smoothness
tree; don't expect the 30× the forum post reports. Lowest priority — it fights
the same headwind (§6.0) that sank 2LP and the M/q sieve.

---

## 8. Correctness & testing notes

- **How to verify:** run `hsss(p·q)` for known primes `p,q` and check the
  printed factors. The trio used during development: `961748941·982451653`
  (18d), `32416187567·32416190071` (22d), `10000000000000061·10000000000000079`
  (33d); plus 43- and 53-digit two-prime products.
- **Reproducible A/B:** the gather is RNG-driven (seeded from
  `fobj->lcg_state`), so wall-clock varies run to run. There is currently **no**
  committed fixed-seed path; to get one, re-add a `getenv("HSSS_SEED")` override
  of `c.rng` in `hittmeir_siqs` (one line, as on the reverted branch `31e9b65`),
  or hard-code `c.rng` temporarily. Average several runs when comparing without
  a fixed seed.
- **Gotchas baked in:**
  - `soe_wrapper` must be called with a reasonably large `highlimit`; it only
    `munmap`s its prime buffer, so a tiny range gives an invalid-free. The FB
    build sizes the range up front from ~`4m` (do not "optimize" it back to a
    small starting range).
  - Multiplier primes (those dividing `k`) are one-root primes: `√N ≡ 0`, so
    `ShanksTonelli_1(0,p)` must be skipped (it loops forever on `a == 0`).
  - Partial large primes are assumed `< 128·p_m`, which is `< 2³²` for the
    supported `m` range; `hsss_factor_F` divides the lp via a 64-bit mpz to be
    safe regardless.
  - GF(2) memory is `O(ncyc²/64)` — another reason block Lanczos (§7.3) is
    needed for large `m`.
- Build must stay clean under the project's `-Wall -Wconversion`.
