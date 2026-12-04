# AVX-ECM stage 2: EDS continuation (elliptic divisibility sequences)

Status (2026-12-03): the default avx-ecm stage 2 continuation (with
`-avxecm_stg2 1` or `2`, the latter, automatic B2, being the default mode).
The FFT continuation (`docs/avxecm_stage2_fft_design.md`,
`avxecm_stage2fft.c`) is selected with `-avxecm_fft`, and is used
automatically when a Brent-Suyama polynomial is requested (`-avxecm_bs`
other than the default or 0; `-v` says so). `-avxecm_eds` selects EDS
explicitly.
Code: `factor/avx-ecm/avxecm_stage2eds.[ch]`. Exact model:
`arith/vecpoly/ecm_tests/eds_model.py`. Lane-for-lane check against the FFT
stage 2: `arith/vecpoly/ecm_tests/cmp_eds.sh`.

Sources: the "EDS-BGS" stage 2 described in README.research of the
MakerOfDopamine/gmp-ecm `eds-stage2` branch (an elliptic analogue of the
Montgomery-Kruppa P+-1 stage 2, Montgomery and Kruppa, ANTS-VIII 2008), and a
prototype report by George Woltman ("prime95") on mersenneforum (the
single-progression kernel, batched inversions, memory measurements). The code here is written from the
mathematics: no code from the GMP-ECM branch (LGPL) is used.

## 1. Why

The FFT continuation spends ~157 template mulmods per giant step at 1024 bits
(dF = 4096): a product tree of the giant roots and H G mod F, O(log^2 dF) per
root. Here each giant step costs O(1) mulmods (one recurrence term, one kernel
entry, one product) plus O(log l) NTT work per point of a middle product.
The fixed cost per curve batch (building the baby-step products) is ~150
mulmods per phi(D), about what the FFT continuation spends on F, 1/F and the
evaluation. So at the same B2 stage 2 should be several times cheaper, and
for the same time B2 can be much larger. (Measured, section 6: ~1.5x at
B2 = 1e9 and ~2x at 1e10, no gain below 1e8.) The prime95 report measured it
competitive at B2 = 1e9 and ahead at 1e10, with a third to a half of the
memory of its polymult stage 2, at 199 digits.

Not here: Brent-Suyama (no analogue is known); even so EDS needs 7-27%
less time per factor than FFT with Brent-Suyama (section 7.1). Automatic
B2 with `-avxecm_stg2 2` (section 7). The cost model that chooses D, l and
B2 is calibrated on one machine only (section 6).

## 2. Mathematics

Stage 1 gives a Montgomery x-only point (X:Z) and (A+2)/4. With x0 = X/Z and
d = x0^3 + A x0^2 + x0, the point (x0, 1) lies on the twist d y^2 = x^3 + A
x^2 + x, whose x-only arithmetic is the same (so the point has the same order
mod every p). Scaled by 3 to the short Weierstrass form Y^2 = X^3 + a X + b:

    X = 9 d x0 + 3 A d,  Y = 27 d^2,  a = d^2 (81 - 27 A^2),  b = d^3 (54 A^3 - 243 A).

psi_k = psi_k(Q): division-polynomial values, psi_0 = 0, psi_1 = 1,
psi_2 = 2Y, psi_3, psi_4 the usual polynomials, psi_{-k} = -psi_k, and

    psi_{2m+1} = psi_{m+2} psi_m^3 - psi_{m-1} psi_{m+1}^3
    psi_{2m}   = psi_m (psi_{m+2} psi_{m-1}^2 - psi_{m-2} psi_{m+1}^2) / psi_2.

Mod p, psi_k = 0 iff ord(Q mod p) | k. A failed inversion of a value is
therefore a find (its product is folded into the lane's result).

**Sumset.** D = 2M, M odd squarefree (primes 3..47 below B1), h = M, giant
steps g_m = (2m+1) h. Z = sum over p | M of (D/p) R_{p-1}, with
R_f = {-(f-1), -(f-3), .., f-1} and R_{fr} = r R_f + R_r, so Z is a sum of
summands s R_f with f prime (odd f first, f = 2 last). Every unit u mod D
is g_m - z for exactly one (m, z), |Z| = phi(D). Theta_S[v] = prod_{z in S}
psi_{v-z}; prod_m Theta_Z[g_m] contains psi_u for every unit u in
[g_{m0} + zmax, g_{m1} - zmax].

**(I2) progressions.** For s(j) = psi_{e+jD}:
s(j+2) s(j-2) = A s(j+1) s(j-1) - B s(j)^2, A = (psi_2D/psi_D)^2,
B = psi_3D/psi_D, the same for every e.

**(I3) shift.** Sources v_k = v0 + kD (k < n, n = |S|, S symmetric),
c = -(sum of v_k), targets w_i = w0 + iD, a(d) = psi_{w0 - v0 + dD},
b(d) = psi_{w0 - v0 - c + dD}:

    Theta_S[w_i] = P_i / psi_{-c} * sum_k u_k b(i-k)/a(i-k),
    u_k = Theta_S[v_k] / R_k,  R_k = prod_{j != k} psi_{(k-j)D} = F_k F_{n-1-k} (-1)^{n-1-k},
    P_i = prod_{j<n} a(i-j),   F_k = prod_{d=1..k} psi_{dD}.

The sum is one middle product (sources u, kernel b/a).

**Home window.** The sources of a set of size n sit on giant steps
k0 .. k0+n-1 with k0 = -(n/2)+1 (n even) or -(n-1)/2 (n odd): off-centre so
that c = -n h (2 k0 + n) is not 0. For even n, c = -nD, so b(d) = a(d+n):
**the kernel is one progression** (the prime95 report's observation), and
P_i / P_{i-1} = a(i+n-1)/a(i-1) = kernel(i-1). Odd n (early in the build,
small) needs a second progression.

## 3. Algorithm (per thread, 8 curves, one per lane)

1. Curve and psi_2..psi_5, 1/psi_2 (eds_curve).
2. IF[k] = 1/F_k, k < phi: one progression psi_{dD} with its inverses,
   prefix products.
3. Build Theta_Z on the home window (eds_build), summand by summand:
   Theta_{S + sR_f}[v] = prod_{a in sR_f} Theta_S[v - a]. a = 0: the old
   window, by symmetry Theta_S[-v] = (-1)^|S| Theta_S[v], plus an extension
   shift for giant steps beyond it. a != 0: two shifts (targets g - a and
   g + a), each multiplied into the new window as it is produced. The first
   summand (S = {0}) is plain progressions.
4. Giant steps m0..m1: those inside the window come straight from it; the
   rest by one final shift in blocks of l - phi + 1, with P_i and 1/psi_{-c}
   dropped (units mod p), every output multiplied into the accumulator.
5. Lane result = accumulator x folded failures, to `work->stg2acc`.

Coverage: m0 = floor((B1 - zmax - h) / 2h), m1 = ceil((B2 + zmax - h) / 2h);
the covered B2 reported is (2 m1 + 1) h - zmax.

**Progressions** (eds_prog): nch interleaved chains (chain c = terms
j = c mod nch, step nch D), so one row of nch terms is contiguous and its
divisions share one batched inversion (8 lanes x mpz_invert per row); the
row's inverses are kept, so every term's inverse comes free (the last four
rows get one more batch). The first 4 nch terms (all of a short progression)
by the projective form (numerator/denominator, ~11 mulmods per term) and one
batch inversion. nch (a power of 2, 4..256) balances the start-up against
the per-row inversions. ~8 mulmods per chained term. Start values: 4 block
ladders (psi on 8 consecutive indices, ~40 mulmods per bit).

**Middle product** (eds_shift): per block of m <= mcap targets the kernel
(length L = n + m - 1 <= l) is multiplied by the sources u (length n),
and coefficients n-1 .. n+m-2 recovered by the CRT (the wrapped part of
the cyclic product lands below n-1). The product is streamed over the NTT
primes, EDS_GRP = 4 at a time: forward transform of the kernel, pointwise
product with u's transform, inverse; only the m kept outputs of each prime
go to `th->R` (stride mcap), and the CRT (`vpk_from_ntt_s`) runs once
after the last group. u's transform (all K primes, `th->U`) is computed
once per shift and kept, or, in lean mode, recomputed per group of every
block (`th->S2`). Small n (<= 12): schoolbook.

**Kernel FIFO** (even n, every shift but the smallest builds): with the
home window k0 = -n/2 + 1 the kernel is ker(j) = a(j + n) / a(j) and
P(t + 1) = P(t) ker(t), P carried from block to block. `th->Inv` is a FIFO
of 1/a on the n positions ahead of the kernel: each step generates a on
[c + n, c + n + st) with inverses appended to the FIFO, ker = a x Inv,
and the FIFO shifts by st. Neither a nor 1/a is ever held for a whole
block. Odd n (small, early in the build): the old sliding windows of a
and 1/a, allocated per shift.

## 4. Memory (per thread, c = 64 n bytes per coefficient, K NTT primes)

Persistent coefficients: home window phi, ker l, Inv phi + mcap, An mcap,
where mcap = max(l - phi + 1, min(phi, l - phi/2)) is the largest block
(`eds_mcap`); vectors (64 bytes): R K mcap, S EDS_GRP l, and U K l (or S2
EDS_GRP l in lean mode). Transient per curve batch: IF (phi), the build's
second window (phi), u, the build's outputs (~2.5 phi + 24, plus the
odd-n windows). `vp_work_init2(.., VP_WORK_NTT_ONLY | VP_WORK_NO_NTT)`:
no vecpoly coefficient scratch, no work NTT buffer. `eds_mem` is the
model; the chooser counts the thread's share of the shared context too.

Compared with the first version (2 K l transform vectors for the sources
and the NTT buffer, and whole-block a and 1/a windows), the streamed
product keeps K mcap instead of K l of the per-prime outputs, the work
buffer is EDS_GRP l instead of K l, and the FIFO replaces 2 (phi + l)
with phi + 2 mcap.

**Lean mode** (time for memory): u's transform is not kept; each block
retransforms u per prime group. Saves K l vectors, costs one extra
forward transform per block (~16% on the final shift at l = 16384). The
chooser (`eds_choose`, `eds_auto`) scores every (D, l, lean) that fits the
limit with the same model (`eds_cost` adds the retransform for lean), so
lean, always slower for the same D and l, is chosen only where it lets a
larger D or l fit and that predicts less time (fixed B2) or less time per
factor (automatic B2). `AVXECM_S2EDS_CFG="D,l,lean"` forces a configuration.

Measured (1024 bits, n = 20, K = 43; model, then peak working set minus
the 41 MB baseline in parentheses):

| D, l | first version | non-lean | lean |
|---|---:|---:|---:|
| 43890, 16384 | 216 MB | 159 MB (163) | 121 MB |
| 43890, 32768 | 360 MB | 305 MB | 229 MB |

Time (B2 = 1e10, final shift): non-lean ~5% slower than the first
version (3.08 vs 2.88 s: the streamed product loses some locality), lean
+16% (3.56 s); the build (~0.85 s) is unchanged. EDS_GRP 4, 8 and 16 time
the same, 1 and 2 are slower.

**The driver's pairing tables.** `thread_init` allocated the pairing stage
2's tables (~120 MB per thread at 1024 bits) even when a continuation (FFT
or EDS) replaces it; they are now skipped (`pair_small`) whenever
`avx_stg2_fft` is set. This is the largest single saving for both
continuations.

## 5. Verification

* `eds_model.py ident`: the ladder against the recursion, (I1), (I2) with
  chains, the sumset representing the units (D = 6 .. 30030).
* `eds_model.py algo`: the build and an exact shift against direct
  products (D = 6, 30, 210, 2310).
* `eds_model.py plant`: N = p q, points of prime order o mod p (as after
  stage 1): 86 of 86 cases with a covered multiple of o found, no other
  finds (100 cases, D = 30, 210, 2310).
* `cmp_eds.sh`: yafu, FFT vs EDS lane for lane at the same B2 (section 6).

## 6. Results

Machine: i7-1165G7 (Tiger Lake, AVX-512 IFMA), one thread, mingw64 build,
2026-12-03. Stage 2 wall time of one batch of 8 curves, B1 = 1e5, default
memory limit (256 MB per thread), `-avxecm_stg2 1` with and without
`-avxecm_eds`. Times vary by ~10% run to run (laptop); the FFT
continuation rounds B2 up further than EDS (its covered B2 is 1-19% larger
here), which flatters EDS by that much.

| bits | B2   | FFT s | FFT MB | EDS s | EDS MB | EDS D, phi, l       | FFT / EDS |
|------|------|-------|--------|-------|--------|---------------------|-----------|
|  400 | 1e7  | 0.032 |    6.7 | 0.031 |   17.8 | 2730, 576, 4096     | 1.0  |
|  400 | 1e8  | 0.173 |   27.5 | 0.089 |   35.9 | 7770, 1728, 8192    | 1.9  |
|  400 | 1e9  | 0.461 |   56.7 | 0.251 |   77.7 | 30030, 5760, 16384  | 1.8  |
|  400 | 1e10 | 2.159 |  116.9 | 0.820 |  157.7 | 62790, 12672, 32768 | 2.6  |
| 1024 | 1e7  | 0.121 |   16.3 | 0.139 |   44.2 | 2730, 576, 4096     | 0.87 |
| 1024 | 1e8  | 0.419 |   67.0 | 0.373 |   89.4 | 7770, 1728, 8192    | 1.1  |
| 1024 | 1e9  | 1.769 |  138.0 | 1.151 |  193.4 | 30030, 5760, 16384  | 1.5  |
| 1024 | 1e10 | 7.976 |  225.0 | 3.783 |  216.2 | 43890, 8640, 16384  | 2.1  |
| 2048 | 1e7  | 0.400 |   32.3 | 0.479 |   88.5 | 2730, 576, 4096     | 0.84 |
| 2048 | 1e8  | 1.404 |  133.1 | 1.395 |  178.7 | 7770, 1728, 8192    | 1.0  |
| 2048 | 1e9  | 7.116 |  214.1 | 4.360 |  242.7 | 30030, 5760, 8192   | 1.6  |
| 2048 | 1e10 | 41.15 |  214.1 | 21.16 |  242.7 | 30030, 5760, 8192   | 1.9  |

So EDS is the faster continuation from B2 ~ 1e8 up, about 1.5x at 1e9 and
2x at 1e10, at the same or somewhat more memory; at small B2 its fixed cost
(the build) and its larger minimum memory make it no better. This is less
than the "several times" of section 1: the transforms of the middle
products cost more than estimated there (below), and K NTT primes per
coefficient (42 at 1024 bits) make each transform point expensive.

**Where the time goes** (`-v -v -v` prints a profile: inversion batches,
ladders, shifts). At 1024 bits, B2 = 1e10, D = 43890, l = 16384: build
0.78 s, final shift 2.88 s; inside it the mpz part of the batch
inversions 0.19 s and the ladders 0.12 s, the rest the shifts (transforms,
CRT, progressions). Per giant step ~9 vector mulmods; per block two
transforms of length l at ~3.7 ns per point, prime and level.
A larger l helps only a little (D = 43890 at l = 32768: final shift 2.50 s,
360 MB instead of 216 MB). A very large D is much worse: D = 510510 (phi =
92160, l = 2^18) takes 10.7 s, all in the build.

**Cost model** (`eds_cost`, in vector mulmods): fitted to these
measurements and a measured vector mulmod of 0.085 / 0.467 / 1.90 us at
400 / 1024 / 2048 bits (~ n^1.9 in the word count n). Build phi (87 + 20 c
log2 phi), c the cost of one transform point at all K primes; final shift
9.3 per giant step plus two transforms (and the kernel's conversion) per
block. It reproduces the forced configurations at 1024 bits to ~7% and the
400-bit runs to ~15%. The constants are machine-specific (AVX-512 IFMA);
other targets should refit them.

**Correctness** (`cmp_eds.sh`, the EDS run at the FFT run's covered B2):
every FFT find also found by EDS, no EDS-only finds:

| bits | B1, B2       | batches | stage-2 finds |
|------|--------------|---------|---------------|
|  400 | 3000, 231284 | 30      | 50            |
|  400 | 2e4, 5e6     | 30      | 109           |
| 1024 | 3000, 231284 | 12      | 19            |
| 1024 | 2e4, 5e6     | 10      | 33            |
| 2048 | 3000, 231284 | 12      | 14            |

(The first 1024-bit run showed 4 misses, all in one batch, sigma0 = 1080;
the same batch rerun 48 times since, and every later run, was correct. The
cause is not known: something nondeterministic, e.g. uninitialized memory,
can't be excluded yet. Worth watching for.)

## 7. Automatic B2 (`-avxecm_stg2 2 -avxecm_eds`)

Same criterion as the FFT continuation's mode 2 (`s2_auto_B2`,
`docs/avxecm_stage2_fft_design.md` 11.3-11.5): the least predicted time per
factor, (T1 + T2) / P(B1, B2), at the factor size B1 is usually chosen for
(GMP-ECM's table), within the memory limit. The two share the model:
`avxecm_s2_c1` (T1 = c1 B1 template mulmods, c1 = 12.0 for the Edwards
stage 1 and 15.5 for PRAC on IFMA), `avxecm_s2_target_digits` and
`avxecm_s2_prob` (Dickman rho, one large prime, group order p/23), all in
`avxecm_stage2fft.c`. The vecpoly coefficient mulmod EDS counts in is the
same template mulmod: measured stage 1 costs 11.6 / 10.7 of them per unit
of B1 at 400 / 1024 bits (7.8 at 2048 bits, RNS backend, so T1 is
overestimated there and B2 comes out a little large, as for FFT).

`eds_auto`: for every D not dominated by a larger D with no larger phi
(`eds_dcands`, a few dozen) and every l that fits (memory now counts the
thread's share of the shared context, as FFT's does), the covered B2 from
the home window alone, then in quarter blocks of the final shift (an
eighth of the count beyond 8 blocks) until T2 > 4 T1; `-v` prints the
choice ("B2 chosen for the memory limit (target pNN, predicted stage 2 /
stage 1 time ...)"). An explicit `-B2ecm` is used as given, and
`ecm_plan_curve_params` (t-level accounting) sees the same B2
(`avxecm_s2eds_plan`), with no Brent-Suyama term.

Predicted vs measured T2/T1 (1 thread, 256 MB): 400 bits B1 2.5e5 0.55 /
0.49, 1e6 0.51 / 0.42; 1024 bits 2.5e5 0.62 / 0.83, 1e6 0.32 / 0.38. The
optimum is flat, so these errors cost little.

Verification of the larger configurations it picks (final shift
exercised: B1 3000, B2 2e8, `AVXECM_S2EDS_CFG`, `cmp_eds.sh`): 400 bits
D 43890 / l 32768 and D 9870 / l 8192, 43 of 43 FFT finds each; 1024
bits D 30030 / l 16384, 24 of 24; no EDS-only finds.

### 7.1 EDS without Brent-Suyama vs FFT with it

EDS has no Brent-Suyama extension, which adds 4-8% to the FFT
continuation's success probability. Is EDS still ahead? Both with their
automatic B2 (`-avxecm_stg2 2`; the FFT run also chooses its polynomial),
one batch each, measured T2 and T1 (the mean of the two runs: same stage
1), P from `ecm_prob` (the t-level model: Edwards family (iv), the
FFT's Brent-Suyama catch with its pairs; `ecm_tests/eds_vs_bs.py`). The
target factor size is the middle one; the others are 5 digits either side.

| bits | B1 | MB | FFT B2, BS | EDS B2 | BS prob. gain | P EDS / FFT+BS | time per factor EDS / FFT+BS (p-5, p, p+5) |
|---:|---:|---:|---|---:|---:|---:|---|
|  400 | 2.5e5 | 256 | 1.18e8, D_3 | 2.47e8 | 4.8% | 1.12 | 0.905, 0.895, 0.887 |
|  400 | 1e6 | 64 | 6.44e8, D_6 | 1.01e9 | 7.8% | 1.02 | 0.882, 0.882, 0.882 |
|  400 | 1e6 | 256 | 1.30e9, D_3 | 3.37e9 | 4.2% | 1.16 | 0.808, 0.799, 0.791 |
|  400 | 3e6 | 256 | 5.19e9, D_6 | 1.08e10 | 7.4% | 1.07 | 0.831, 0.828, 0.825 |
| 1024 | 2.5e5 | 256 | 1.57e8, D_3 | 1.04e9 | 4.7% | 1.41 | 0.915, 0.880, 0.855 |
| 1024 | 1e6 | 64 | 5.49e8, D_3 | 1.03e9 | 4.6% | 1.09 | 0.938, 0.932, 0.927 |
| 1024 | 1e6 | 256 | 1.95e9, D_3 | 3.57e9 | 4.1% | 1.08 | 0.861, 0.856, 0.852 |
| 1024 | 3e6 | 256 | 4.54e9, D_6 | 1.33e10 | 7.5% | 1.14 | 0.863, 0.856, 0.850 |
| 1024 | 3e6 | 1024 | 7.79e9, D_6 | 4.18e10 | 7.2% | 1.27 | 0.739, 0.727, 0.717 |
| 1024 | 1.1e7 | 256 | 1.43e10, D_6 | 4.20e10 | 7.3% | 1.14 | 0.876, 0.870, 0.865 |
| 2048 | 1e6 | 256 | 1.13e9, D_3 | 3.25e9 | 4.1% | 1.18 | 0.936, 0.923, 0.913 |
| 2048 | 3e6 | 256 | 3.22e9, D_3 | 9.07e9 | 4.0% | 1.18 | 0.909, 0.899, 0.892 |

("BS prob. gain": FFT+BS over the plain FFT stage 2 at the same B2, at the
target size; it is not a time gain, the extension costs time too. Net of
that cost Brent-Suyama gains 2-3.5% in time per factor, FFT design doc
14.8.)

1. **EDS wins everywhere measured**: 7-27% less time per factor than the
   FFT continuation with its best Brent-Suyama polynomial, typically
   12-15% at 256 MB. Its larger B2 (2-6x) more than replaces the
   extension's 4-8% extra probability; where its B2 is only a little
   larger (400 bits, 64 MB: P ratio 1.02) it wins by its lower T2 instead.
2. **The advantage grows with memory** (1024 bits, B1 3e6: 0.86 at 256 MB,
   0.73 at 1 GB) and slightly with the factor size, and is smallest at
   2048 bits and under a tight limit at 1024 bits (0.91-0.94), where the
   EDS transforms are relatively costly and its larger minimum memory
   forces a small D.
3. **Caveats.** One batch per point, so T2 is good to ~10% (which moves
   the ratio by ~3%); the probabilities are the model's (Brent-Suyama's
   catch is validated by the exact oracle only at 40-bit p); one machine
   (IFMA). On AVX2 / AVX-512F the transforms cost relatively more than on
   IFMA, which may narrow the gap; measure there before changing defaults.

## 8. Next steps

* Memory: the K mcap outputs (`th->R`) are now the largest buffer; an
  inverse transform that produces only the kept outputs, or a CRT run per
  prime group into a running result, would remove them. IF could be
  dropped (1/R_k from F_k F_{n-1-k} by one batch inversion per shift).
* Re-run the EDS / FFT+BS comparison (7.1) with the new memory figures:
  at 64 MB the lean mode allows a larger D.
* The final shift's transforms: the sources' transform is reused, but the
  kernel is a progression and could be transformed incrementally; a
  truncated (non power of 2) transform length would remove the l = pow2
  rounding.
* AVX2 / AVX-512F (non-IFMA) builds: untested, and need their own
  constants. EDS is now the default there too; if its constants turn out
  far off, `-avxecm_fft` is the fallback, or make the default depend on
  IFMA.
