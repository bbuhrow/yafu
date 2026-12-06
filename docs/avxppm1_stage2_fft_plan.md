# Vectorized FFT stage 2 for the vectorized P+1/P-1 (`avxppm1.c`)

Status (2026-12-04): **plan only, no code written.** This document lays out
how to give `vecPPM1_1N_core` (`factor/avx-ecm/avxppm1.c`) a vectorized FFT
stage 2 that covers all 8 lanes at once, reusing the polynomial engine of
the AVX-ECM FFT continuation (`factor/avx-ecm/avxecm_stage2fft.c`,
`arith/vecpoly/`). It replaces the current stage 2, which runs GMP-ECM's
scalar P+1 stage 2 on the first `vec_stg2_lanes` lanes one at a time.

All function/line citations are against the tree as read on 2026-12-04
(uncommitted work present in `avxppm1.c`, `pm1.c` and elsewhere).

**The one blocking question (section 9.3.2) is now settled: SETTLED YES.** A
single Lucas V-based root set covers both P-1 and P+1 per lane; no separate
power generator is needed in the common path. See section 11 for the oracle
and its results (`arith/vecpoly/ecm_tests/lucas_oracle.py`).

## 1. Background: what stage 1 produces, what stage 2 does now

`vecPPM1_1N_core` (`avxppm1.c:2102`) runs 8 random P+1 bases on one input N
in REDC Montgomery form. The modulus is `montyconst->n` (radix 2^52,
`nwords = avxecm_redc_nwords(...)` words per lane, `avxppm1.c:2240`,
`avx_ecm.h:1000`), R = 2^(52*NWORDS). Special Mersenne arithmetic is off
(`forceNoMersenne = 1`, `avxppm1.c:2129`), so every input uses REDC and the
code is backend-generic radix-2^52.

Stage 1 is Lucas-sequence arithmetic: `pp1_dup` (V_{2n} = V_n^2 - 2,
`avxppm1.c:130`), `pp1_add` (V_{m+n} = V_m V_n - V_{m-n}, `avxppm1.c:137`),
driven by `vecLucasV` for prime powers (`avxppm1.c:64`) and `pp1_prac` for
primes (`avxppm1.c:145`). The stage-1 result is a vector `vecV` of 8 lanes,
each lane holding V_e(base_lane) for the group exponent e, in Montgomery
form. For a prime p | N, base b gives a P-1 test of p when b^2 - 4 is a QR
mod p and a P+1 test otherwise; with 8 bases both are covered with
probability about 1 - 2^-8.

Current stage 2 (`avxppm1.c:2520`-2576): for the first `stg2_lanes` lanes
(default 2, `factor_common.c:118`), extract the lane residue, de-Montgomery
it, and call GMP-ECM's `ecm_factor` with `method = ECM_PP1` from that V
value. GMP-ECM's P+1 stage 2 is a prime-pairing continuation. Measured
(i7-1165G7, C150, B1 = 3.75M, `-vecppm1_stg2 2`): stage 1 on all 8 lanes
1.57 s; stage 2 about 0.94-0.99 s per lane at the P+1 default B2 about
2.24e10, so the two lanes add about 2.0 s. Only 2 of 8 lanes get stage 2,
so about 6 of the 8 chances at a one-prime-beyond-B1 factor are left on the
table.

### Why the FFT engine applies

A P+1 stage 2 for base b and a prime p succeeds when the order of V in the
Lucas group mod p is B1-smooth but for one prime q in (B1, B2]. The
standard baby-step/giant-step continuation works on the values

* **P+1 (Lucas):** baby roots V_k for k in S1 = {1 <= k < D/2, gcd(k,D)=1},
  giant roots V_{jD}. V is affine (a single ring element, not a projective
  pair), with V_{2n} = V_n^2 - 2 and V_{m+n} = V_m V_n - V_{m-n}.
* **P-1 (powers):** baby roots x^k, giant roots x^{jD}, a geometric
  progression (x = the stage-1 residue; here the same lane of `vecV`, since
  the P+1 Lucas value at index 1 equals b + b^-1, but see section 3 — for
  the P-1 side we run a separate power-progression root set from the lane's
  own base, not from V).

The coverage condition is q | (jD +/- k), identical to ECM's. So the whole
B2/D/dF machinery of `avxecm_stage2fft.c` — the choice of D, the baby set
S1, the giant-step blocking, the product tree of baby roots F, the
block products G, H = prod G_i mod F, and the multipoint evaluation
prod_k H(root_k) — carries over unchanged. Only the **root generation**
differs: instead of x-only Montgomery curve points plus a batch inversion
to affine (`s2_dbl`/`s2_add`/`s2_mul`/`s2_normalize`, `avxecm_stage2fft.c:950`-1055),
P+1 uses the affine Lucas recurrences (no inversion) and P-1 uses a
geometric progression (no inversion).

This is exactly open item 5 of the FFT design doc
(`docs/avxecm_stage2_fft_design.md:394`): "Stage 2 for P-1/P+1
(`avxppm1.c`) could reuse vecpoly ... unreachable from yafu today."

## 2. The polynomial engine that is reused

Two layers already exist in `avxecm_stage2fft.c`:

**(a) ECM-specific root generation.** `s2_dbl`, `s2_add`, `s2_mul`
(`avxecm_stage2fft.c:950`-1014) are Montgomery x-only point arithmetic in
the vecpoly domain; `s2_normalize` (`:1019`) is a per-lane batch inversion
turning X:Z pairs into affine x. These are driven from `avxecm_s2fft_run`
(`:1480`): it produces baby roots x([k]Q) into `tree[0]` (`:1571`-1621) and
giant roots x([jD]Q) into blocks (`:1665`-1707). The Brent-Suyama path
(`:1529`-1567, `:1572`-1578, `:1635`-1664) is elliptic-specific (it needs a
y-coordinate and a curve) and is **not** reused for P+1/P-1.

**(b) Curve-agnostic polynomial work over Z/NZ, 8 lanes.** The `vp_*` API
(`arith/vecpoly/vecpoly.h`):

* `vp_ctx_init(N, n, logLmax)` (`vecpoly.h:125`): the shared read-only
  context (NTT primes, twiddles, CRT tables) for modulus N, n words,
  transforms up to 2^logLmax. `vp_work_init` (`:127`): per-thread buffers.
* `vp_set`/`vp_get` (`:143`,`:142`): integer <-> lane value, **no**
  Montgomery conversion (the caller decides the domain).
* `vp_cmul`/`vp_csqr` (`:180`,`:184`): coefficient-wise (per-root) products
  in the Montgomery domain.
* `vp_from_roots` (`:199`): product tree of m roots -> monic F, keeping
  chosen levels in `tree[]`.
* `vp_modf_init` (`:220`), `vp_mod_monic` (`:228`), `vp_mulmod_monic`
  (`:226`): reduction mod the fixed monic F.
* `vp_eval_tree` (`:232`), `vp_prod` (`:235`): multipoint evaluation of H at
  the roots of F, and the product of the values.

The parameter machinery (`s2_choose` `:599`, `s2_blocks` `:675`, the memory
and B2 model `s2_mem`/`s2_cost`/`s2_auto_B2`/`s2_fixed_cfg`, `:223`-671) is
also curve-agnostic: it depends on the modulus only through its word count
n and on B1/B2/D, never on the curve. The only curve-specific inputs to the
model are the cost constants `s2m.c1`/`s2m.c1e` (stage-1 mulmods per unit of
B1, `avxecm_stage2fft.c:131`-137) and the root-generation costs `groot` /
`broot` baked into `s2_cost` (`:244`); both need P+1/P-1 values (section 4).

The design doc confirms the engine reads "the modulus and Montgomery one
generically, so it would work [for other backends] too"
(`docs/avxecm_stage2_fft_design.md`, Verification notes around line 345-350).

## 3. Module layout (recommendation)

**Recommendation: a new file `factor/avx-ecm/avxppm1_stage2fft.c` (plus
`.h`), reusing layer (b) directly and holding its own layer-(a) root
generators. Do a *small* refactor of `avxecm_stage2fft.c` to export the
parameter chooser and the plain (non-Brent-Suyama) driver skeleton, rather
than copying them.**

Rationale:

* Layer (b) (`vp_*`) is already a clean library in `arith/vecpoly/` and
  needs **no** change.
* The root generators differ completely (affine Lucas / powers vs x-only
  curve points + inversion), so forcing them into `avxecm_stage2fft.c`
  behind a function-pointer "root backend" would entangle the
  Brent-Suyama machinery (which is ECM-only and large: `s2_bs_*`,
  roughly `avxecm_stage2fft.c:152`-264, `:1057`-1465) with code that will
  never use it. A separate file keeps the ECM continuation untouched and
  reviewable.
* The expensive-to-reproduce part is the **parameter/driver scaffolding**:
  `s2_choose`/`s2_blocks` (B2 and D/dF/lean/k selection), the per-thread
  allocation shape (`s2_thread_init` `:900`), and the block loop structure
  of `avxecm_s2fft_run` (`:1480`) once Brent-Suyama is removed (the plain
  branches at `:1579`-1621 and `:1665`-1707 plus the eval at `:1714`-1748).
  Copying these risks drift. So:

**Refactor touch-list in `avxecm_stage2fft.c` (small, additive):**

1. Expose the cost model so P+1/P-1 can reuse the chooser with its own
   constants. Two sub-options:
   - *(preferred, least code)* Add a thin wrapper `avxecm_s2fft_choose(...)`
     in `avxecm_stage2fft.c` that calls the existing static `s2_choose`
     (`:599`) and `s2_blocks` (`:675`) and returns t, k, lean, D, dF, j0,
     blocks, covered B2 and the shared `vp_ctx_t`. The P+1/P-1 file passes
     `bs = 0` (no Brent-Suyama) and its own `c1`/root-cost scaling. This
     keeps the model, the Dickman-rho probability (`s2_prob` `:343`) and the
     memory fit in one place.
   - The cost constants `s2m` are `static const` per ISA. Rather than expose
     them, add an optional "root cost override" parameter (two doubles:
     per-baby-root and per-giant-root template mulmods) that `s2_cost`
     (`:241`) uses in place of its elliptic `groot = 10*dF` / `broot =
     17*dF` (`:244`) when set. Default (unset) keeps ECM behaviour.
2. Keep `s2_dbl`/`s2_add`/`s2_mul`/`s2_normalize` where they are (ECM uses
   them). The P+1/P-1 file does **not** use them.

Everything else — the whole P+1/P-1 driver, the Lucas and power root
generators, and the domain bridge — lives in the new file. Estimate: about
40-60 lines added to `avxecm_stage2fft.[ch]` for the two export wrappers and
the optional root-cost override; the new file is roughly 400-500 lines, most
of it the driver (modelled on `avxecm_s2fft_run`'s plain branches) and two
short root generators.

Guard the new file with `#ifdef VP_HAVE_KERNELS` exactly as
`avxecm_stage2fft.c:59` does, with a stub `#else` branch (`:1768`-1783) so
non-AVX512/AVX2 builds link. Add it to `ECM_SRCS` in the `Makefile`
(alongside `avxecm_stage2fft.c` at line 980) and to both VS ecm projects
(the design doc's §10 "Code (as built)" notes the VS project edits needed
for the FFT files).

## 4. The domain bridge: `vec_monty_t` residues -> `vp_ctx` domain

Modelled on the per-lane conversion at the start of `avxecm_s2fft_run`
(`avxecm_stage2fft.c:1508`-1527).

The vecpoly domain is "x R_b^-1 R mod N per lane", where R_b is the stage-1
backend's Montgomery radix (2^(52*NWORDS)) and R = 2^(52*n) is vecpoly's
radix (n = `vp_ctx->n`). In ECM the conversion also strips R_b using the
lane's `mdata->one` (the backend's Montgomery 1 = R_b mod N):

```
vec_lane_get(mdata, t1, mdata->one, l); mpz_mod(t1, t1, N);     // = R_b mod N
mpz_invert(Rbi, t1, N); mpz_mul(Rbi, Rbi, R); mpz_mod(Rbi, Rbi, N);  // R_b^-1 R
... for each coordinate c: vec_lane_get(mdata,t1,c,l); mpz_mul(t1,t1,Rbi); mpz_mod; vp_set
```

For P+1/P-1 the setup is simpler because there is only **one** value per
lane to bridge (the Lucas value V, or the base for the power progression),
not a projective point plus a24:

**P+1 bridge.** For each lane l of `vecV` (the stage-1 output):
1. `vec_lane_get(montyconst, v1, montyconst->one, l)` -> R_b mod N; invert
   mod N; multiply by R (vecpoly's radix); reduce -> `Rbi` = R_b^-1 R mod N.
   (`vecPPM1_1N_core` builds `montyconst->one` at `avxppm1.c:2331`; the
   generic lane accessors are `vec_lane_get`/`vec_lane_set`,
   `avxecm_rns.c:68`,`:82`, which fall back to
   `extract_bignum_from_vec_to_mpz`/`insert_mpz_to_vec` for the radix
   backend used here.)
2. `vec_lane_get(montyconst, v1, vecV, l)`; `mpz_mul(v1,v1,Rbi)`;
   `mpz_mod(v1,v1,N)`; `vp_set(ctx, V1, v1, l)`. V1 is the vecpoly-domain
   Lucas value V_1 for this lane's base (the stage-1 residue is V_e, but for
   stage 2 we restart the Lucas recurrence from the stage-1 point, i.e. we
   treat the stage-1 result as the new "base" of the giant/baby walk — see
   section 5 on indexing).

Note N here is the *modulus of the arithmetic* (`montyconst->n` broadcast,
equal to the input N since Mersenne is forced off); use the same mpz N the
stage-1 code set up (`avxppm1.c:2312`/`2326`). The vp context must be built
on that same N.

**P-1 bridge.** P-1's baby/giant roots are x^k, x^{jD} for some base x. The
natural base is the lane's own starting value raised through stage 1 — but
the vectorized stage 1 computes a *Lucas* V-sequence, not a direct power.
Two consistent choices (section 5 picks one):
- Derive a P-1 base from the same lane: in a Lucas P+1 run the relevant
  P-1 structure is already carried by half the bases (those where b^2-4 is a
  QR), and the V value itself is x + x^-1 for the implicit x. We do **not**
  try to recover x; instead the P-1 coverage comes for free from the P+1
  root set because V_k = x^k + x^-k, and prod over the baby/giant structure
  of V-based polynomials catches q | (jD +/- k) for the P-1 order as well
  as the P+1 order. **This is the key simplification:** a single V-based
  (Lucas) FFT stage 2 covers both P-1 and P+1 for every lane, exactly as
  stage 1 does. So **we build only the Lucas root set**, and the "P-1 vs
  P+1" distinction is handled, as in stage 1, by running 8 bases and letting
  each be whichever test it is for a given p.

This removes the need for a separate power-progression generator in the
common path. Section 5's integration therefore builds one Lucas root set
per lane. (A dedicated power-progression P-1 generator is kept in reserve
only for the optional `pollard_loop` GMP-path service, section 5, where the
base x is known directly.)

## 5. Root generators

### 5.1 P+1 / Lucas (the common path)

Roots are V_k = V_k(V_1) where V_1 is the bridged stage-1 value (section 4).
Fill `tree[0]` with the baby roots and the giant blocks with giant roots,
mirroring `avxecm_s2fft_run` (`:1571`-1707) but with affine single
coefficients and the Lucas recurrences.

**Baby roots V_k, k in S1 (k < D/2, gcd(k,D)=1), into `tree[0]`.** The ECM
plain branch (`:1592`-1620) walks odd k by k += 2 with an xADD chain and a
batched inversion every `chunk` roots. The Lucas analogue needs **no
inversion** (V is already affine):

Maintain V_{k-2}, V_k and V_2 (all single coefficients). Step to V_{k+2}
with the addition formula V_{k+2} = V_k * V_2 - V_{k-2}, i.e. `vp_cmul` +
`vpk_sub` (one coefficient). This is the direct `pp1_add` analogue
(`avxppm1.c:137`) but in the vecpoly domain using `vp_cmul`
(`vecpoly.h:180`) and `vpk_sub` (`:166`). Whenever k is in S1 copy V_k
straight into `tree[0]` (no normalization step at all — delete the
`s2_normalize` call that the ECM path makes at `:1601`/`:1617`). Pad the
tail of `tree[0]` with copies of root 0 up to dF, as ECM does
(`:1619`-1620). Then `vp_from_roots(w, F, tree, tree[0], dF)` and
`vp_modf_init` exactly as `:1622`-1624.

**Cost:** one `vp_cmul` + one `vpk_sub` per odd k < D/2, i.e. about D/4
coefficient mulmods to produce phi(D)/2 = `nbaby` baby roots, versus ECM's
about 17*dF template mulmods (the xADD chain plus the batch inversion's
amortized cost). So **about 1 mulmod per baby candidate**, roughly 6x
cheaper than the ECM baby-root cost. (nbaby about 0.8*dF typically;
`s2_nbaby` `:375`.)

**Giant roots V_{jD}, j = j0 .. j0 + blocks*dF - 1, into G blocks.** ECM's
plain branch (`:1665`-1707) keeps three x-only points A=[(j-1)D]Q,
B=[jD]Q, C, advances by xADD with difference DQ, and batch-normalizes every
`chunk`. The Lucas analogue: keep V_{(j-1)D}, V_{jD}, and the constant
V_D; each giant step is

```
V_{(j+1)D} = V_{jD} * V_D - V_{(j-1)D}        // one vp_cmul + one vpk_sub
```

a single coefficient, **no inversion**. Write V_{jD} straight into
`VP_COEF(ctx, G, i)` (delete the `s2_normalize` at `:1690`). Seed with
V_{j0*D}, V_{(j0+1)D} and V_D computed by a Lucas ladder (`vecLucasV`'s
vecpoly-domain analogue, or `s2_mul`'s structure rewritten for V: a
Montgomery ladder on the Lucas sequence — about `2*log2(jD)` cmul/sqr each,
done 3 times at setup). After each block `vp_from_roots(w, G, NULL, G, dF)`
and `vp_mod_monic`/`vp_mulmod_monic` as `:1694`-1701.

**Cost:** one `vp_cmul` + one `vpk_sub` per giant step = **about 1 mulmod
per giant step**, versus ECM's `groot = 10*dF` (`:244`) — the giant-step
arithmetic is roughly 10x cheaper than ECM because there is no projective
point and no batch inversion. The dominant stage-2 cost therefore becomes
the polynomial work (G's product tree and H*G mod F), which is identical to
ECM and already measured (section 7).

**Indexing subtlety.** Stage 1 leaves `vecV` = V_e(base) for the group
exponent e. For stage 2 we treat V_e as the new base point P (its order mod
p is what stage 2 extends), so V_1 (section 4) is really "V at index 1 of
the stage-2 sequence" = the stage-1 output itself, and V_D, V_{jD}, V_k are
all iterates of *that* value. This matches how GMP-ECM's P+1 stage 2 starts
from the stage-1 residue (`avxppm1.c:2538`-2562 hands `params->x` = the lane
residue to `ecm_factor`). So V_1 <- bridged `vecV` lane; V_2 <- V_1^2 - 2
(`vp_csqr` + `vpk_sub` of 2R); V_D, V_{j0 D}, V_{(j0+1)D} by Lucas ladders.

### 5.2 P-1 / powers (reserve, for the optional GMP-path service)

If a standalone P-1 FFT stage 2 is ever wanted from a known base x (section
6's `pollard_loop` GMP path, where x is a direct residue not a Lucas value):
baby roots are x^k (k in S1) and giant roots x^{jD}. Both are geometric:
maintain x^2 (constant) and step x^{k+2} = x^k * x^2 (one `vp_cmul`); giant
step x^{(j+1)D} = x^{jD} * x^D (one `vp_cmul`). No subtraction, no
inversion: **about 0.5 mulmod per root**, even cheaper than Lucas. Seed
x^{j0 D} and x^D by `vecmodexp_1`-style binary powering in the vecpoly
domain. This generator is tiny (about 30 lines) and shares the same driver;
it is **optional** and not needed for the common 8-base path.

## 6. Parameter choice, B2 policy, memory

**Reuse `s2_choose`/`s2_blocks` via the wrapper from section 3.** They are
curve-agnostic; they need only n (word count of N), B1, B2, thread count and
the memory limit. Pass `bs = 0` (no Brent-Suyama: there is no Brent-Suyama
analogue for Lucas/power stage 2 here, and the cheap roots make it less
attractive anyway). Pass `edw_stage1 = 0`.

**The cost model needs P+1/P-1 constants.** `s2_cost` (`:241`) uses
`groot = 10*dF` and `broot = 17*dF` (`:244`) for the ECM root costs and
`s2m.c1` for stage-1 mulmods per unit of B1. For P+1/P-1:
- Root costs are far lower (about 1*dF giant, about 1*nbaby baby; section
  5). Supply these via the root-cost override (section 3, item 1b) so the
  automatic-B2 search balances correctly. With cheaper roots the model will
  favour a somewhat larger B2 / larger dF than ECM at the same memory.
- Stage-1 cost per unit of B1: P+1 stage 1 is Lucas PRAC, roughly 1 mulmod
  + ... per prime; measure a `c1_pp1` constant the same way the ECM ones
  were fit (`arith/vecpoly/ecm_tests/fit_s2.py`; the design doc §13.3).
  Until measured, a reasonable placeholder is the ECM `s2m.c1` value
  (PRAC-based) since Lucas PRAC has comparable per-prime cost; refine in
  tuning.

**B2 policy — recommendation: offer both, default to matching GMP-ECM's
P+1/P-1 default B2.** Two modes, mirroring `-avxecm_stg2 1` vs `2`:
- *Fixed B2* (default when the user gave B1 only): use GMP-ECM's P+1 default
  B2 = (something like the ECM default); but to keep behaviour familiar and
  comparable to the old per-lane path, default to GMP-ECM's **P+1 default
  B2** (what the current code gets, about 2.24e10 at B1 = 3.75M — see the
  measured run, `Using B1=... B2=22369549906`). Compute it the same way
  `ecm.c` does for the FFT ECM path (around `ecm.c:104`,`:117`: `auto_b2 =
  (avx_stg2_fft == 2) && stg2_is_default`), i.e. plumb a P+1/P-1 analogue.
  Simpler: keep the existing GMP-ECM default-B2 formula the scalar path
  already produced, so finds stay comparable.
- *Automatic B2 from the memory limit* (`s2_auto_B2`, `:454`): choose B2 for
  the least predicted time per factor within `avx_stg2_mem` MB/thread. This
  is strictly better when the user has not pinned B2, and is what the ECM
  `-avxecm_stg2 2` default does. **Recommend making this the default for the
  vectorized P+1/P-1 stage 2 too**, since all 8 lanes now share one stage-2
  run and the amortized cost is low.

**Memory per run.** `vp_ctx` + per-thread work area are sized by
`vp_ctx_bytes`/`vp_work_bytes` (`vecpoly.h`), the same as ECM. The P+1/P-1
driver allocates *less* than ECM's `s2_thread_init` (`:900`): no X/Z/pre
batch-inversion buffers of `3*chunk` coefficients (`:904`-906), no
Brent-Suyama tables (`:911`-930). It keeps G, H, F, the kept tree levels,
1/F and (non-lean) the transforms — identical to ECM's polynomial side.
So the memory model `s2_mem` (`:223`) slightly over-estimates (it includes
the 3*chunk root batch and, if bs set, BS tables); fine as an upper bound,
or trim the `3*(dF<CHUNK?dF:CHUNK)` term (`:230`) for the P+1/P-1 override.
At C150 (n = 10 words, 520-bit modulus) the ECM FFT stage 2 used about
71 MB/thread at dF = 4096 (measured, section 7); P+1/P-1 will be a little
less.

## 7. Integration into `vecPPM1_1N_core` and `pollard_loop`; options

### 7.1 `vecPPM1_1N_core`

Replace the stage-2 block (`avxppm1.c:2520`-2585) with a call into the new
FFT stage 2 covering all 8 lanes:

```
if (nfound == 0 && use_fft_stg2) {
    avxppm1_s2fft_t *s2 = avxppm1_s2fft_setup(N, B1, B2, threads,
        mem_mb, auto_b2, verbose);          // reuses s2_choose via wrapper
    if (s2) {
        // bridge all 8 lanes of vecV into the vp domain (section 4)
        // build Lucas baby+giant roots, run the block loop + eval (section 5)
        // each lane's result -> g = gcd(result, n); report + divide out
        avxppm1_s2fft_run(s2, montyconst, vecV, found[8], verbose);
        avxppm1_s2fft_free(s2);
    } else {
        // fall back to the current GMP-ECM per-lane path
    }
}
```

The result-to-gcd step mirrors `avxecm_s2fft_run`'s tail (`:1733`-1748): the
lane accumulator (prod of H at the roots, times folded inversion failures)
times R^-1 mod N, then `mpz_gcd` with n; on a non-trivial gcd call
`ppm1_report(fobj, g, "stage 2", lane)` (`avxppm1.c:2085`) and
`mpz_divexact(n, n, g)` as the current path does (`:2566`-2568).

Setup is cheap and shared, so build it once per `vecPPM1_1N_core` call
(there is one thread of 8 lanes per input here; `vecPPM1_1N_core` is
single-threaded over the 8-lane vector). For the multi-input batch paths
(`vecPP1`/`vecPM1`, `avxppm1.c:707`/`:1410`) the same per-call setup applies.

### 7.2 Options

Current options (`cmdOptions.c`): `-vecppm1_stg2 <n>` sets
`vec_stg2_lanes` (0..8, `cmdOptions.c:1531`-1536, `driver.c:1761`), the
number of lanes that run the old GMP-ECM stage 2; `-novecppm1`
(`:1526`-1527) disables the vectorized P+/-1 entirely.

**Recommendation: keep `-vecppm1_stg2` but reinterpret it, and add a mode
selector.**
- Add `fobj->pm1_obj.vec_stg2_fft` (and a `-vecppm1_fft` / value on
  `-vecppm1_stg2`) selecting: 0 = none, 1 = FFT (all 8 lanes), 2 = FFT with
  automatic B2 from the memory limit. Default 2, matching the ECM default
  (`AVXECM_STG2_FFT_DEFAULT` is 0 for ECM, but here the vectorized stage 2
  is a clear win on all 8 lanes, so default it on).
- Keep `vec_stg2_lanes` meaningful only as the legacy GMP-ECM fallback
  (e.g. `-vecppm1_stg2 0` = no stage 2; a new `-vecppm1_gmp_lanes` for the
  old behaviour if anyone wants it). Simpler: `-vecppm1_stg2` becomes the
  FFT on/off/auto switch, and the per-lane GMP path is retired (it only ever
  covered 2 lanes and is strictly dominated once the FFT path exists).
- Reuse `-avxecm_stg2mem` (`avx_stg2_mem`, `factor_common.c:188`, default
  256 MB) for the memory limit, or add `-vecppm1_stg2mem`; recommend reusing
  the existing one to avoid option sprawl.

### 7.3 Optional: serve `pollard_loop`'s GMP path

`pollard_loop` (`pm1.c:146`) already routes to `vecPPM1_1N_core` when
`pm1_use_vecppm1` (`pm1.c:137`) holds (AVX512, not preferring GMP-ECM,
>= 64-bit input). So the P-1 side is already vectorized and will get the new
stage 2 for free. The *scalar* GMP-ECM P-1 path (`pm1_wrapper`, taken when
`pm1_use_vecppm1` is false) could also be given a vectorized FFT P-1 stage 2
using the reserve power generator (section 5.2) — but that path is only used
when AVX512 is absent or GMP-ECM is preferred, so a vectorized stage 2 there
is pointless. **Mention only; do not implement.**

## 8. Verification

1. **Oracle against GMP-ECM P+1 stage 2, lane by lane.** For each lane,
   extract the bridged V value, run GMP-ECM `ECM_PP1` stage 2 from that same
   residue at the same B2 (the current code path, `avxppm1.c:2527`-2562),
   and require: every factor the scalar P+1 stage 2 finds in a lane, the FFT
   stage 2 also finds in that lane (the FFT covered B2 is rounded up to a
   whole block, so it may find a superset — same convention as ECM's
   `cmp_s2.sh`, which flags only *missed* pairing finds and tolerates
   FFT-only extras). Adapt `arith/vecpoly/ecm_tests/cmp_s2.sh` (it already
   compares pairing vs FFT lane for lane and counts misses).
2. **Constructed inputs.** Build N = p*q where p+1 (for the P+1 lanes) or
   p-1 (for the P-1 lanes) is B1-smooth times exactly one prime Q in
   (B1, B2]. The stage 2 must find p in the lane(s) whose base makes p a
   P+1 (resp. P-1) test, and the run over 8 random bases must find it with
   probability about 1 - 2^-8. A small generator script (analogous to
   `arith/vecpoly/ecm_tests/mkn.py`) produces such N for given B1, B2.
   Because the base determines P+1 vs P-1 per prime, test with fixed bases
   (seed the LCG, `lcg_state`) so the lane assignment is reproducible.
3. **Lane-by-lane agreement.** With fixed bases, dump each lane's stage-2
   result (the accumulator before gcd) and compare to a scalar GMP reference
   computed from the same bridged V (a Python/GMP oracle like
   `arith/vecpoly/ecm_tests/bs_oracle.py` but for Lucas V-sequences: build
   F = prod (X - V_k), G blocks = prod (X - V_{jD}), evaluate, check the
   product matches mod N in every lane).
4. **Three ISA builds.** IFMA, AVX-512F, AVX2 — the vecpoly kernels have all
   three (`vpk_fp_ntt` selects FP vs integer NTT, `vecpoly.h:158`), and the
   design doc verified all three for ECM (§11.4, §13.5). Build in WSL with
   `make` (IFMA native here), `make USE_AVX512=1` without IFMA, and
   `make USE_AVX2=1`; the binary is `./yafu`. Confirm identical finds across
   ISAs on the constructed inputs.

Test driver: run under WSL, e.g.
`echo 'pm1(<N>)' | ./yafu -B1pm1 <B1> -B2pm1 <B2> -vecppm1_stg2 <mode> -v -v`,
and for P+1 `pp1(<N>)` with the pp1 B1/B2 options. Existing stage-2 test
scripts live in `arith/vecpoly/ecm_tests/` (note: the task brief said
`ecm_tests/` at the repo root; the scripts are actually under
`arith/vecpoly/ecm_tests/` — `cmp_s2.sh`, `cmp_eds.sh`, `mkn.py`,
`bs_oracle.py`, `fit_s2.py`, `bench_s2.sh`).

## 9. Cost estimate, expected speedup, risks

### 9.1 Cost estimate

The polynomial work (F + 1/F, G's tree + H*G mod F, evaluation) is identical
to ECM's and already measured. Measured on this machine (i7-1165G7, IFMA,
1 thread, 8 curves/lanes, C150 = 520-bit modulus, n = 10 words):

| run | B1 | B2 | stage 2 wall (8 lanes) |
|---|---:|---:|---:|
| ECM FFT, 256 MB, dF 4096 | 50k | 2.2e10 | **12.2 s** |
| ECM FFT, 256 MB, dF 16384 | 400k | 2.3e10 | **5.2 s** |

(The dF-4096 run at B2 2.2e10 needs 137 blocks and is dominated by
`H*G mod F` 4.1 s + giant roots 7.9 s; the dF-16384 run needs only 9 blocks
and is far better. The chooser picks dF from B2 and the memory limit; at the
P+1 default B2 about 2.2e10 and 256 MB it would pick a large dF
automatically.) The giant-root generation in those numbers is ECM's
expensive x-only + inversion path; for P+1/P-1 the "giant roots + G" time is
dominated by G's product tree (unchanged) but the *root* part drops about
10x, so the dF-16384 "giant roots + G" of 2.7 s loses most of its
root-generation share.

So a realistic estimate for the **vectorized P+1/P-1 FFT stage 2 at C150,
B1 = 3.75M, B2 about 2.2e10, covering all 8 lanes: roughly 4-6 s** with an
adequate memory limit (letting the chooser pick dF about 16384), dominated
by the polynomial multiplies.

### 9.2 Speedup over the per-lane GMP-ECM stage 2

Current: 0.94-0.99 s/lane, run on only 2 lanes = about 2.0 s for 2 lanes of
coverage. To cover **all 8 lanes** the scalar path would cost about 7.6 s
(8 x 0.95 s). The FFT stage 2 covers all 8 lanes in about 4-6 s, so:
- **About 1.3-1.9x faster than the scalar path would be for equal (8-lane)
  coverage**, and
- **4x the coverage** of the current default (8 lanes vs 2) for roughly 2-3x
  the current wall time — i.e. both P-1 and P+1 get full stage-2 coverage of
  about 1 - 2^-8 instead of 1 - 2^-2.

The win grows with modulus size (the scalar GMP-ECM stage 2 cost per lane
rises with n, while the vectorized path amortizes 8 lanes over one NTT) and
with larger B2 (the FFT continuation's cost per unit of B2 falls like
t/dF, design doc §11.2).

### 9.3 Risks and open questions

1. **Cost-model constants.** `s2_cost`'s root costs and `c1` are ECM-fit.
   Wrong P+1/P-1 constants only mis-tune the automatic B2 (not correctness);
   fit them with `fit_s2.py` after a first working version. *Open:* measure
   Lucas-PRAC stage-1 mulmods per unit of B1 for the `c1_pp1` constant.
2. **The P-1-for-free claim (section 4) — SETTLED YES (section 11).** The
   argument that a single Lucas V-based root set covers both P-1 and P+1 per
   lane rests on V_k = w^k + w^-k and the symmetric coverage condition
   q | (jD +/- k). Confirmed both on paper and with the constructed-input
   oracle (`arith/vecpoly/ecm_tests/lucas_oracle.py`): 10/10 P-1-constructed
   and 10/10 P+1-constructed primes found by the single V-based root set,
   0/12 uncovered primes found (negative control). So the reserve power
   generator (section 5.2) is **not** needed in the common path. No longer a
   risk; retained here for traceability.
3. **Indexing / base choice (section 5.1).** Starting the stage-2 Lucas
   walk from the stage-1 V_e as the new base must match GMP-ECM's
   convention (which starts stage 2 from the stage-1 residue). Verify via the
   lane-by-lane oracle at a tiny B1/B2.
4. **Domain/R_b mismatch.** The bridge inverts `montyconst->one` per lane; a
   lane where stage 1 already hit the identity mod a factor has a
   non-invertible `one` — handle exactly as ECM does (fold into `found[l]`,
   continue with garbage; `avxecm_stage2fft.c:1514`/`:1537`-1544).
5. **Memory model over-estimate.** `s2_mem` includes ECM-only buffers;
   either accept the over-estimate (safe) or add the trimmed P+1/P-1 term.
6. **Default-on decision.** ECM leaves the FFT stage 2 off by default
   (`AVXECM_STG2_FFT_DEFAULT = 0`) pending t-level accounting. P+1/P-1 has no
   t-level subtlety (it is not curve-count-driven), so defaulting it on is
   safe once verified — but confirm the find rate on real inputs first.

## 10. Ordered implementation steps

1. **Settle the P-1-for-free question (risk 9.3.2) — DONE (section 11).**
   `arith/vecpoly/ecm_tests/lucas_oracle.py` confirms a single V-based
   baby/giant root set catches both P-1 and P+1 orders per lane (20/20 found,
   0/12 negative control). The reserve power generator (5.2) is **not**
   needed for the common path. Was blocking; now clear.
2. **Small refactor of `avxecm_stage2fft.[ch]`** (section 3): add
   `avxecm_s2fft_choose(...)` wrapping `s2_choose`/`s2_blocks`, and the
   optional root-cost override in `s2_cost`. No behaviour change for ECM
   (default override unset).
3. **New files `avxppm1_stage2fft.[ch]`**, `#ifdef VP_HAVE_KERNELS` guarded
   with `#else` stubs. Add to `Makefile` `ECM_SRCS` and both VS projects.
4. **Setup `avxppm1_s2fft_setup`**: call the chooser (bs=0, P+1/P-1 root
   costs), build the `vp_ctx` on N (`montyconst->n`), size the per-thread
   buffers (no X/Z/pre batch, no BS tables).
5. **Domain bridge** (section 4): bridge all 8 lanes of `vecV` into V_1 in
   the vp domain; compute V_2, V_D, V_{j0 D}, V_{(j0+1)D} by Lucas ladders.
6. **Lucas baby-root generator** -> `tree[0]`; `vp_from_roots` +
   `vp_modf_init` (section 5.1).
7. **Lucas giant-root generator + block loop**: per block fill G with
   V_{jD}, `vp_from_roots(G)`, `vp_mod_monic`/`vp_mulmod_monic` into H
   (modelled on `avxecm_s2fft_run:1665`-1707 with the inversion deleted).
8. **Evaluation + per-lane gcd**: `vp_eval_tree` + `vp_prod`
   (`:1714`-1717), then the result-to-gcd tail (`:1733`-1748) with
   `ppm1_report` + `mpz_divexact` per find.
9. **Wire into `vecPPM1_1N_core`** (section 7.1), replacing the GMP-ECM
   per-lane block; keep a fallback to it if setup returns NULL.
10. **Options** (section 7.2): add the FFT on/off/auto selector, reuse
    `avx_stg2_mem`; update `cmdOptions.[ch]`, `driver.c`, `factor_common.c`,
    `include/factor.h`.
11. **Verify** (section 8): oracle lane-by-lane vs GMP-ECM P+1 stage 2;
    constructed inputs with p+1 (and p-1) B1-smooth times one prime in
    (B1, B2]; all three ISA builds under WSL `make`.
12. **Fit the cost constants** (`fit_s2.py`) and decide the default
    (section 9.3.6). Optionally extend `ecmtune()` to pick B2 (FFT design
    doc open item 6).
13. *(Optional, defer)* reserve power-progression P-1 generator (5.2) for a
    standalone P-1 FFT stage 2 — step 1 showed it is **not** needed for the
    common path, so this is only for the GMP-path service (section 7.3), if
    ever wanted.

## 11. The P-1-for-free question, settled (2026-12-04)

**Question (plan step 1, the one blocking item):** does a single Lucas
V-based baby/giant root set — built with the P+1 recurrences V_{2n}=V_n^2-2,
V_{m+n}=V_m V_n-V_{m-n} — catch *both* the P+1 and the P-1 side of a prime p,
the way stage 1 does, so that no separate power-progression root set is
needed?

**Answer: yes.**

### 11.1 Why (on paper)

Write V_1 = w + w^-1, so the recurrences give V_k = w^k + w^-k for all k,
*purely algebraically* — they never reference whether w lies in F_p or
F_{p^2}. A base b is a P-1 test of p exactly when the discriminant b^2-4 is a
QR mod p (then w in F_p, ord(w) | p-1) and a P+1 test otherwise (w in F_{p^2},
ord(w) | p+1). The stage-2 match V_{jD} ≡ V_k (mod p) means

    w^{jD} + w^{-jD} ≡ w^k + w^{-k}  (mod p)
    <=>  w^{jD} ≡ w^{±k}  <=>  ord(w) | (jD ∓ k),

the same coverage condition in both cases. After stage 1 ord(w) is the single
remaining prime Q in (B1, B2]; the FFT evaluation forms prod_{j,k}(V_{jD} -
V_k) and a non-trivial gcd with N appears exactly when Q | (jD ± k) for some
covered pair. The recurrence and the match are identical whichever field w
lives in, so one V-based root set serves both sides.

### 11.2 Oracle and results

`arith/vecpoly/ecm_tests/lucas_oracle.py` reproduces the real stage-2 data
flow in Python big ints (all arithmetic mod N = p·p2, no F_{p^2} ever built —
that is the point): stage-1 exponentiation V_E by the Lucas ladder, baby
roots V_k(V_E) for k in S1, giant roots V_{jD}(V_E), and the product
prod_{j,k}(V_{jD} - V_k) with gcd(·, N). It constructs p with p-1 (P-1 case)
or p+1 (P+1 case) = s·Q, s B1-smooth and Q a prime in (B1, B2], and picks a
base b of the intended test type via the Jacobi symbol (b^2-4 | p).

Results (B1 = 200, B2 = 20000, D = 60 and 120):

* **P-1 (QR discriminant): 10/10 primes found.**
* **P+1 (NQR discriminant): 10/10 primes found.**
* Every case also confirmed stage-1 w has order exactly Q mod p, and that a
  find occurs iff Q | (jD ± k) is covered by some pair.
* **Negative control:** 12 primes constructed with Q in (2·B2, 3·B2]
  (uncovered) — **0/12 found**, so the oracle is discriminating, not
  trivially succeeding.

### 11.3 Consequence for the plan

The common 8-base path builds **one** Lucas V-based root set per lane
(section 5.1) and lets each base be whichever test it is for a given p,
exactly as stage 1 does. The power-progression generator (section 5.2) is
dropped from the required path; it survives only as an optional convenience
for a standalone P-1 stage 2 from a known base (section 7.3). The driver is
therefore the single Lucas path of steps 5-8, with no second root set and no
F-sharing complications.
