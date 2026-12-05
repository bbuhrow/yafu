# Bayesian ECM-vs-sieve stopping rule

Status (2026-11-15, branch `ecm_prob`, uncommitted):
- Written: the core model with a standalone test driver, the extended tune (`bayestune()`, §3: ECM and SIQS measured, NFS lines from local runs), and `-plan bayesian` in `factor()` (§4).
- NFS times (2026-11-17): `bayestune()` test-sieves reference polys C120-C170 with yafu's parameters (§3.1); it matches the complete local C120-C140 runs to within -6% to +11% on sieve time and -3% to +8% on the whole job.

Code: `factor/ecm_bayes.c`, `include/ecm_bayes.h`. It depends only on `ecm_prob.h`.

## 1. Model

**Prior.** The prime factors of N in digit band d (10^(d-1) <= p < 10^d, the band that `ecm_obj.twork[d]` describes) are independent Poisson counts with mean

    lambda[d] = ln(d / (d-1))      (Mertens; random integer)

This is truncated below `dmin` digits (trial division, rho and factors already known) and above D/2 digits, since the smallest factor is at most sqrt N. The mass between 90 digits and D/2 is kept in one extra slot. ECM never finds those factors, but they count when conditioning on N being composite. The `HARD` prior puts all the mass within `margin` digits of D/2, for inputs believed to be balanced semiprimes.

**Posterior.** Completed ECM work W[d] (expected finds, i.e. `twork`) thins the process. Undetected factors have mean lambda[d] exp(-W[d]). Conditioning on at least one factor remaining (N is composite), a step that adds work w[d] finds a factor with probability

    P = (1 - e^-Ls) / (1 - e^-L),    L = sum lambda e^-W,   Ls = sum lambda e^-W (1 - e^-w)

As W grows, the remaining mass moves toward D/2, so a deeply pretested input is treated more and more as a hard semiprime.

**Value of a find.** If a d-digit factor is found, the sieve time saved is T(D) - V(D-d), where V(c) = P(c-digit cofactor composite) * T(c). It is averaged over the bands the step reaches. T is a callback: min(SIQS, GNFS) from tune data, or the SNFS time when an SNFS polynomial will be used.

**Rule.** Each failure lowers every later success probability, so this is a monotone stopping problem and one-step look-ahead is optimal. Every candidate B1 is evaluated for a step of equal time (default T(D)/1000, at least `min_curves`), but never more than the curves its level has left (`max_curves`), so the ratio describes the step that actually runs. The step with the best benefit/cost runs while that ratio is at least 1; otherwise the sieve starts. Sunk ECM time does not enter the decision.

API: `ecmbayes_prior`, `ecmbayes_option_init` (call once per B1, caches one curve's work grid), `ecmbayes_decide`. `ecmbayes_pfind` and `ecmbayes_saving` are exposed for logging.

## 2. Test driver

    gcc -O2 -DECMBAYES_MAIN -Iinclude factor/ecm_bayes.c factor/gmp-ecm/ecm_prob.c -lm
    ./a.out [-k s_per_1M_curve_at_C150] [-tscale x] [-q quantum_s] [-d from to step] [-v]

It simulates the all-fail path on a model machine:
- GNFS: 3960 s at C120 (the measured local run in `nfs_job_data/c120`), doubling every 7 digits.
- SIQS: doubling every 4 digits below C95.
- ECM curves: Edwards (iv) with GMP-ECM stage 2, k (B1/1e6) ((D+10)/160)^2 s.

It reports the expected total time (ECM plus sieve on N or the cofactor) for the Bayesian stop and for fixed 4/13 and 1/3 targets. Steps are chosen by the same ranking in all three, so the only difference is where they stop. **All the timings are placeholders until tune data exist.**

Default model (k = 0.1, i.e. fast AVX-ECM on 6 threads):

| D | T(D) | Bayes stop | ECM/T | E[total] Bayes | 4/13: stop, E[total] | 1/3: stop, E[total] |
|---|---|---|---|---|---|---|
| 100 | 547 s | t38.2 | 0.29 | 90 | t30.8, 126 | t33.4, 107 |
| 120 | 3960 s | t41.5 | 0.21 | 892 | t37.0, 978 | t40.0, 903 |
| 150 | 7.7e4 s | t47.3 | 0.16 | 16883 | t46.2, 16987 | t50.0, 17619 |
| 180 | 1.5e6 s | t54.1 | 0.13 | 3.04e5 | t55.4, 3.06e5 | t60.0, 3.74e5 |
| 200 | 1.1e7 s | t59.0 | 0.12 | 2.08e6 | t61.5, 2.14e6 | t66.7, 2.97e6 |

What this shows:
- With these placeholder timings, the 4/13 plan is close to optimal from C140 to C180: the Bayesian stop is within about 1 digit and 1% in expected time. The rule gains most at small sizes, where the sieve is cheap relative to ECM setup and 4/13 under-pretests (10-30% in this model), and above C190 (3%).
- Sensitivity matches the planning estimate. Halving T moves the stop about 2 digits (C150: t47.3 to t45.4). ECM 4x slower (k = 0.4) moves it 4-5 digits shallower, and then the gain over 4/13 is 5% at C150 and 17% at C180. So getting the ECM curve cost right matters more than fine NFS calibration.
- The expected total under random-integer inputs is dominated by early finds: P(find) is 0.79 for the first t35-sized step at C150.

## 3. Extended tune: `bayestune()`

This is a separate command (in `factor/tune.c`, listed in `docfile.txt`), so `tune()` is unchanged.

The ECM part runs `ecm_loop()`, the same engine, curve family, stage 2 and `-threads` that `factor()` uses:
- inputs are semiprimes with two factors of half the size, from C60 to C310;
- B1 = 50k, 250k and 1M everywhere, plus 3M for C90–C200;
- each point is 16 curves per thread (two AVX-ECM batches; one batch leaves per-call setup visible at small sizes);
- if a curve finds a factor, the point is redrawn with a new input.

It writes `bayes_tune.txt`:
- a header with the CPU, thread count, date and ECM options;
- one `ecm <digits> <bits> <B1> <curves> <s/curve> <B2>` line per point;
- an `ecm_eff` line: 1-thread against all-thread efficiency at C150, B1 = 250k.

`bayes_tune_load()` and `bayes_ecm_sec_per_curve(fobj, digits, B1)` read the file back:
- between B1 values they interpolate in log-log;
- beyond the measured B1 range they extrapolate with the end segment's slope, clamped to [0.8, 1.5];
- between sizes they interpolate log-linearly, and outside the size range scale as size^2;
- if the thread count differs from the tune, they scale linearly and print a warning.

Measured on an i5-11600K under WSL with 6 threads, 16 curves per thread: 529 s. The file is saved as `docs/nfs_job_data/bayes_tune_i5-11600K_6t.txt`.

Wall seconds per curve with 6 threads:

| C | 50k | 250k | 1M | 3M |
|---|---|---|---|---|
| 60 | 0.0018 | 0.0058 | 0.018 | |
| 100 | 0.0028 | 0.012 | 0.039 | 0.13 |
| 150 | 0.0040 | 0.020 | 0.082 | 0.24 |
| 200 | 0.0057 | 0.033 | 0.138 | 0.41 |
| 310 | 0.015 | 0.059 | 0.257 | |

Compared with one batch per thread (8 curves):
- The per-call setup is visible at small sizes and small B1: one batch read 15-45% slower at C60-C120.
- From C130 up at B1 >= 250k the two runs agree within about ±8%, which is the run-to-run noise. The earlier non-monotone points (C150 vs C160, C190 vs C200) are gone.
- The C150, 1M figure (0.082) is close to the test driver's placeholder (k = 0.1).

**Thread efficiency is 0.60 at 6 threads** (0.56-0.58 on the 2026-11-17 reruns) (C150, B1 = 250k: 0.064 s/curve on 1 thread, 0.018 on 6), and it was the same with one batch per thread. So it is not setup overhead. Likely causes are AVX-512 all-core clocks and memory bandwidth in the FFT stage 2. This is the size of thread-scaling effect discussed in planning, and it is below the 0.75 that `get_*_time_estimate` assumes for sieving. Measuring all three methods at the run's thread count keeps the ECM/sieve ratio honest.

### 3.1 Sieve times

**SIQS** is measured by `bayestune()` after the ECM part:
- whole jobs on random balanced semiprimes at C60, C65, ..., C95, two inputs per size from C85 (one per size below), in memory so no `siqs.dat` is touched;
- single inputs vary by about ±30% (a second C95 took 177 s against 237 s for the first), so the `siqs` lines from C70 up are a least-squares fit of ln t against digits, and the raw times are kept as `# siqs raw` comments;
- this adds about 10 minutes; the whole tune took 1067 s at 6 threads (ECM 460 s, SIQS 607 s).

On the i5-11600K (6 threads, WSL) the fit is ln t = -14.16 + 0.2051 D (x2 per 3.4 digits; C90 74 s, C95 206 s, C100 extrapolated 574 s). The `tune()` fit in yafu.ini has the same slope (0.206) and gives 56 s at C90 and 432 s at C100, so the estimate used in §4's first runs was about 25% low.

**NFS** is measured by test sieving reference polynomials (`bt_nfs_refs` in tune.c), 2-3 minutes per size:
- **References:** C120, C130 and C140 are the polys yafu's own poly select found for the local calibration runs below. C150, C160 and C170 are the median-Murphy-E NFS@Home polys from `docs/nfs_job_data/polys/`.
- **Parameters:** yafu's own choice for each job (`parse_job_file` / `get_ggnfs_params` / `fill_job_file`, the path `nfs()` takes for a job file with only a poly), so the time predicts what `factor()` would run.
- **Relations needed:** yafu's `min_rels`. From C149 up, where yafu falls back on the `nfs_set_min_rels` formula, it is scaled by the NFS@Home filtering brackets (`summary.md` §1): unique need / formula is about 0.95 at lpb 29, 0.84 at lpb 30 and 0.77 at lpb 31-32; raw = unique / (1 - ~17% duplicates); and yafu filters at `min_rels` and adds 5% per failed attempt. That gives x1.10 at lpb 29, x1.05 at lpb 30, x1.0 above.
- **Sampling** (suggested by the user in place of contiguous blocks): every thread runs its own siever on its own block of special-q, all at the same time, through `lasieve_launcher_tdata()` on a ytools threadpool (`nfs_bayes_spread()` in nfs.c). Each siever's own time and relation count is an independent rate at its q, the machine is loaded as in a real job, and no thread waits for another at the end of a block. The siever start-up time (one special-q per thread) is measured first and subtracted, because a real job pays it once per much larger range. A 100-q-per-thread pilot at the start sizes the blocks (120 s per thread) and estimates the span the job needs; the T blocks are then spread evenly from the start q to 1.2x that span (yields fall with q, so the start's yield underestimates it). With fewer than 3 threads, several rounds give at least 3 points.
- **Sieve time:** yield (rels/q) and wall time per q (one thread's seconds per q / T) are interpolated linearly in q between the points and held beyond them, and integrated from the start q until the needed relations are reached.
- **Whole job:** sieve time x 1.43. That factor is poly select (~7% of the job) plus filtering, LA and sqrt (~33% of the sieve time), from the local runs: 1.48, 1.36 and 1.46 at C120, C130, C140.
- `bayestune(8)` also sieves C150-C170 with the parameters NFS@Home used for those polys and the median raw relation count of NFS@Home jobs with those parameters (C150: 65M, C160: 131M, C170: 127M, from `jobs.csv`), written as `# nfs compare` comments that the model does not read.
- Files are named `bayestune_nfs.*` (and removed), so an NFS job in the working directory is not touched. The `nfs` lines are also kept when `bayestune()` runs without the NFS part, and `fit_sieve_times.py` remains for machines with complete runs.

Results on the i5-11600K (6 threads, WSL), against the complete local runs:

Two runs, sieve time (s), yafu parameters; the second run is the one saved in `docs/nfs_job_data/bayes_tune_i5-11600K_6t.txt`:

| C | yafu params | need (raw) | rels/s per thread at start | sieve, run 1 | sieve, run 2 | whole job (run 2) | local run: sieve / total |
|---|---|---|---|---|---|---|---|
| 120 | 1.3M/3.2M 29/29 12e | 19.2M | 957 | 2,690 | 2,691 | 3,848 s | 2,672 / 3,957 s |
| 130 | 2.8M/8.6M 30/30 13e | 36.0M | 610 | 8,323 | 8,119 | 11,611 s | 8,608 / 11,690 s |
| 140 | 5.2M/10.8M 30/30 13e | 58.0M | 274 | 30,233 | 27,793 | 39,744 s | 27,327 / 39,910 s |
| 150 | 25M/25M 29/29 14e | 49.4M | 50 | 169,980 | 167,080 | 238,924 s (2.8 days) | |
| 160 | 40M/40M 30/30 14e | 96.5M | 37 | 423,747 | 410,197 | 586,582 s (6.8 days) | |
| 170 | 59M/59M 31/31 14e | 181.9M | 31 | 1,162,800 | 1,203,419 | 1,720,889 s (19.9 days) | |

("sieve" for the local runs is sieve + filter minus relproc.) Repeat runs agree within about 8% (C140). Against the local runs the per-thread version is within -6% to +11% on sieve time and -3% to +8% on the whole job. The first version sieved three contiguous blocks with `do_sieving_nfs`; it read 10%, 1% and 18% high at C120-C140, because threads that finished their chunk early sat idle until the block ended.

Comparison mode (`bayestune(8)`): the same polys with the parameters NFS@Home used and the median raw relation count of NFS@Home jobs with those parameters:

| C | NFS@Home params | need (raw) | sieve | vs yafu params |
|---|---|---|---|---|
| 150 | 67M/67M 29/29 14e | 64.9M | 256,768 s | 1.54x |
| 160 | 67M/67M 30/30 14e | 130.5M | 596,653 s | 1.45x |
| 170 | 67M/67M 30/30 15e | 126.5M | 1,986,045 s | 1.65x |

On this machine yafu's parameters are faster at all three sizes. The NFS@Home counts are medians of oversieved jobs, so their need is overstated, but that does not make up 1.5x. The hand test sieve of the C150 poly with NFS@Home's parameters (`docs/nfs_job_data/test_sieve_c150`, about 36 rels/s per thread at 37.5-67M) agrees with the comparison run.

C150 is 6.0x C140 (2.9x per 10 digits from C120 to C140). The step coincides with the change in yafu's table between C148 (lpb 30, 13e, 7M/11M limits) and C150 (lpb 29, 14e, 25M/25M). NFS@Home's larger limits are slower still, so they are not the fix; whether something like the C148 row carried further would be faster is open (the C150-C185 rows are old extrapolations, `summary.md`). The Bayesian plan uses what yafu would actually run.

Local complete runs (i5-11600K, 6 sieve threads, default yafu parameters; `docs/nfs_job_data/runs.csv`):

| C | poly | sieve + filter | relproc | LA | sqrt | total | `tune()` fit |
|---|---|---|---|---|---|---|---|
| 120 | 301 | 3024 | 352 | 355 | 276 | 3957 | 4330 |
| 130 | 892 | 9525 | 917 | 1093 | 178 | 11690 | 13450 |
| 140 | 2647 | 28540 | 1213 | 7135 | 1591 | 39910 | 41750 |

(seconds; relproc, the msieve filtering, is included in sieve + filter; the `tune()` column is the WIN64 `tune_info` GNFS fit divided by 6 threads x 0.75, as `get_gnfs_time_estimate` does.) The old fallback was already within 15% here. The poly phase is logged as "1 threads" because msieve threads it internally, and it runs to a wall-clock deadline, so it is used as logged.

The three points fit ln T = a + b·D (x2 per 6.0 digits) and the GNFS shape ln T = a + k·L(D), L = (64/9)^(1/3) x^(1/3) (ln x)^(2/3) with x = D ln 10, equally well (residual sd 0.06-0.08 in ln). They differ only when extrapolated: at C180 the linear fit gives 3.96M s and the L shape 2.30M s (k = 0.81, x2 per 6.3 digits at C140 and 7.3 at C180). `fit_sieve_times.py` defaults to the L shape (`--model linear` for the other). A factor 1.7 at C180 moves the ECM stop by about ln 1.7 / ln r, under a digit; the C150+ test sieving will pin it down. The fitted lines (C110-C200) are in `docs/nfs_job_data/bayes_tune_i5-11600K_6t.txt`, together with the ECM and SIQS data from the same machine.

`bayes_sieve_sec()` does not extrapolate more than 5 digits below a method's first line; there the plan uses the `tune()` fit instead. Without this, NFS lines extrapolated from C120-C140 down to C95 gave 151 s against 206 s for SIQS, a crossover near C92, while `tune()` measures about C101 on this machine (lpb steps at C101/C106 and fixed overheads make small NFS jobs slower than the fit). The result is a small step at C105 (the `tune()` fit gives about 750 s at C104.9, the lines 580 s at C105). Estimates the plan used on balanced semiprimes after this change: C95 206 s (SIQS), C100 493 s and C103 689 s (`tune()` NFS fit, below SIQS), C108 861 s, C125 6966 s, C140 38590 s, C160 321600 s (NFS lines).

### 3.2 P-1 / P+1 times (`bayestune(16)`, also run with ECM)

`factor()`'s P-1 levels run either GMP-ECM P-1 or, on AVX512 builds, the vectorized P+/-1 (`vecPPM1_1N_core`: 8 random Lucas bases, about half of which test p - 1 and half p + 1). The tune measures whichever one `factor()` would run, with the options given on the command line, through `pollard_loop()`:
- sizes C60, C80, C100, C130, C160, C200, C250, C310 at B1 = 150k, 3.75M and 15M (the B1 of the three P-1 levels; 15M is skipped above C250);
- one run per point, redrawn (up to 5 times) if it finds a factor;
- the ECM bit (1) turns this part on as well, because the plan uses both.

Each point is a line `ppm1 <digits> <bits> <B1> <wall s> <B2> <sides> <c1> <c2>`:
- B2 is the bound the run actually covered: GMP-ECM's default (read back, or its fit 1.75e9 (B1/1e6)^1.74, which is within about 6%), the FFT stage 2's automatic B2 (which depends on `-avxecm_stg2mem`), or GMP-ECM's default on the lanes that went to GMP-ECM P+1;
- sides = 1 for P-1, 2 for vec P+/-1;
- c1 and c2 are the per-side coverage of stage 1 and stage 2: 1 for P-1; 1 - 2^-8 for vec stage 1; for stage 2, 1 - 2^-8 with the FFT on all lanes or 1 - 2^-m with m GMP-ECM lanes.

A `# ppm1_options:` line records `use_vecppm1`, `vec_stg2_fft`, `vec_stg2_lanes`, `avx_stg2_mem` and `prefer_gmpecm`, and the header's ECM options now include `avx_stg2_mem`. `bayes_ppm1_cost()` reads the lines back: B1 must match a measured one within 1%; time is log-linear in digits between sizes and scales as size^2 outside; B2, sides and coverage come from the nearest size. P-1 runs single-threaded, so there is no thread scaling.

## 4. `-plan bayesian`

`-plan bayesian` (alias `bayes`) is `PRETEST_BAYES`. It needs `tune()` data (`tune_info` for this CPU) and `bayes_tune.txt`; without either, it prints one notice and follows the normal plan. With both, in `schedule_work()`:
- At each ECM state, `bayes_schedule()` builds one option per standard B1 level that still has curves left:
  - curve parameters from `ecm_plan_curve_params`;
  - seconds per curve from `bayes_ecm_sec_per_curve`;
  - at least 8 x threads curves per step, and at most the curves left at that level.
  - **Why the cap matters (fixed 2026-12-05).** Before, the cap was applied only after the decision. Each level was ranked at T(D)/1000 worth of curves, which at low B1 is far more than the level holds and far past saturation (everything that B1 can find, it has found). So the step with the most reach won, the largest B1 with time to spare, and the low levels were skipped. At C150 (T = 4.7e5 s) the plan went from the three P-1 runs straight to 1184 curves at B1 = 3M. At C355, where T is extrapolated to about 1e15 s, it went to B1 = 850M after the P-1 runs: every level was ranked at about 9e9 curves, then cut to that level's 96804. With the cap, both run the levels in order (B1 = 2k, 11k, 50k, 250k, 1M, 3M, ...), each step a whole level until a level holds more than T/1000 worth of curves. The P-1 / P+1 options still compete, but after a few ECM levels their saving per second falls behind the next ECM level.
- It calls `ecmbayes_decide()` with `ecm_obj.twork`, the prior, and T(d) = min(SIQS, GNFS):
  - **Prior:** `-bayes_prior random` (the default) is the random-integer prior. `-bayes_prior hard` puts the smaller factor within 5 digits of half the size, for inputs known to be balanced semiprimes. On the C80 test, `hard` skips ECM entirely: 6.9 s, against 9.9 s with `random`.
  - **Sieve times:** each method uses the whole-job times from the `siqs <digits> <s> [threads]` / `nfs <digits> <s> [threads]` lines of `bayes_tune.txt` when the file has at least two of them (log-linear interpolation, extrapolation from the nearest two points). Each line is scaled linearly from its own thread count (the file's `threads:` header when the line has none). Otherwise it uses the tune fits divided by threads x 0.75, as in `get_*_time_estimate`.
  - **SNFS:** the input's own job is timed at the SNFS equivalent size when an SNFS polynomial was chosen.
- It then either runs the chosen level with the chosen curves (capped at that level's maximum) or switches to the sieve.
- The t-level target is disabled while the plan is active, including during the P-1/P+1 states. The normal target is still used only for the trivial-input check.
- The options' work grids are cached per input size. Recomputing them for every level on every step cost about 0.5 s per step.
- **Start-up pause (fixed; it affected every plan).** `init_factor_work()` plans the curves of all 11 ECM levels, and for AVX-ECM each plan runs the FFT stage 2 automatic-B2 search (`avxecm_s2fft_plan` → `s2_auto_B2`). That took 77 ms per level, about 0.84 s on a C91 before trial division started. Three changes in `avxecm_stage2fft.c`, none of which changes any result (704-point grid of size, B1, threads, memory and stage-1 type, identical output):
  - `s2_prob` is evaluated once per (polynomial, t, blocks) instead of once per (k, lean) configuration as well, with the same tie-breaking;
  - `s2_nbaby` is cached per D;
  - `avxecm_s2fft_plan` results are memoized (64 entries).
  A plan now takes 8.5 ms, and repeat calls are free, so the pause is about 0.09 s.
  - The per-level maximum curves are now planned only when a level is first reached: `ecm_level_max()` in autofactor.c, resolved inside `get_next_state()`, and also used by the `-work` preload and `bayes_schedule()`. The pause before trial division is gone, which matters for long lists of small inputs.
  - One side effect: a level's maximum now uses the size of the composite being worked on when the level is reached (for example the cofactor left after rho), not the original input's size.
- Each decision is printed at `-v` and logged to factor.log ("bayes: t.., sieve .. s, best .. curves at B1=.. P(factor) .. ratio ..: run|stop").

The build files changed with it:
- `ecm_prob.c` and `ecm_bayes.c` are now common sources (Makefile `COMMON_SRCS`, VS `factor_common` project). `siqs_demo` links `factor_common`, which calls `ecmprob_init`, so it failed to link before.
- The Makefile link targets now depend on the archive rules instead of re-archiving inline. Under `make -j`, several targets rewriting the same `.a` raced and broke the `ecm_demo` link.
- All four targets build with `make -j12` in WSL. Under VS 2022 (clang-cl), every changed source compiles in the `factor_common`, `ecm` and `yafu` projects (compile only, output redirected; linking not tested). The MinGW build is untested.

First runs (i5-11600K, WSL, 6 threads):

| input | normal plan | bayesian |
|---|---|---|
| C80 = p40 p41 | t24.9, 8.2 s | t28.2, 11.5 s |
| C100 = p30 p70 | 5.4 s (p30 found by ECM) | 8.5 s (p30 found at B1 = 1M) |

How to read these:
- The predicted step costs matched the run: about 0.5 s per 48 curves at B1 = 250k on the C100.
- The C80 stop is deeper than the normal plan because ECM is cheap next to the estimated 7 s SIQS. That is the right choice in expectation over random inputs, but it costs about 3 s on a balanced semiprime.
- Single inputs can't show the expected gain. The comparison needs a set of random composites (or aliquot cofactors) per size, run with both plans.
- At C100 the decision used a SIQS estimate of 432 s, extrapolated from the tune fit. The measured SIQS times (§3.1) confirm it to within about 30%.

### 4.1 P-1 / P+1 in the plan

The P-1 levels are one-shot options in the same decision:
- **Work model.** A run with bounds (B1, B2) finds a d-digit p if p - 1 (or, for vec P+/-1, p + 1 on a P+1 base) is (B1, B2)-semismooth. `ecm_prob.c` has a P-1 family (`ECMPROB_FAM_PM1`) whose extra smoothness is the mean exponent of q in p - 1 over random primes, sum ln q / (q - 1)^2 = 1.2270. With G1 = P(B1-smooth) and G = P((B1, B2)-semismooth) from that model, one side finds p with probability q_side = c1 G1 + c2 (G - G1). The run finds p with probability q = 1 - (1 - q_side)^sides, and its work is w[d] = -ln(1 - q) (`ecmprob_ppm1_work`).
- **Kept apart from ECM.** The P±1 work is accumulated in `ecm_obj.pm1work[]`, not `twork[]`, so the reported t-level stays ECM-only. Runs at increasing B1 are nested (a larger run covers what a smaller one did), so `pm1work` is the elementwise maximum over runs, not the sum. The decision uses W = twork + pm1work.
- **Options.** At each ECM decision and at each P-1 state, every P-1 level not yet run adds an option with `max_curves = 1`: its cost is the tuned time, its work is what it adds over `pm1work`. Without `ppm1` lines in `bayes_tune.txt` (an older file), no P-1 option is offered, and the P-1 states run as in the normal plan.
- **Decisions** print as "best step P-1/P+1 at B1=..., B2=...".
- After a run, `pollard_loop()` records what it covered (`pm1_obj.last_B1/B2/sides/c1/c2`); `do_work()` turns that into work, so a run whose stage 2 fell back or whose B2 differed from the tune is still counted as run.

Benchmark (tools/bench_ppm1.py, 1 thread, i7-1165G7, 256 MB, `-vecppm1_fft 2`): vec P+/-1 finds about twice as many factors as GMP-ECM P-1 for 2.5-3.5x the time. Its efficiency (P(find)/s) is 0.53-0.73 of GMP P-1, and about equal to GMP P-1 plus GMP P+1 run separately. The Bayes plan handles this by cost: if vec P+/-1 is not worth its time on an input, it is not run.

First runs (i7-1165G7, WSL, tune with `-vecppm1_fft 2 -avxecm_stg2mem 128`; `-v -v` prints every P-1/P+1 option's figures):
- C85 = p30 p55, 4 threads: the options are evaluated at every step but never chosen. ECM at B1 = 11k-250k gives 5-30x the saving per second, because P±1 runs on one thread and its wall time is charged against all four. The plan runs no P-1 at all, where the normal plan would have run B1 = 150k.
- C118 = p40 p80, 1 thread: the plan runs vec P+/-1 at B1 = 150k (0.17 s), then 3.75M (3.2 s), then switches to ECM. After those two runs the 15M level's find probability falls from 0.32 to 0.07, because the runs are nested, and the level is not run.
- Open: P±1 uses one thread of a multi-threaded run. Running it alongside ECM curves, or splitting the vec P+/-1 stage 2 across threads, would make it competitive there.

### Sieve-time lines and tools

- `bayestune([what])` measures ECM (1), SIQS (2) and NFS (4) (§3.1), all three by default; 8 adds the NFS@Home-parameter comparison. Parts not run keep their lines from the existing file.
- `docs/nfs_job_data/fit_sieve_times.py RUNS.csv [--testsieve TS.csv] --append bayes_tune.txt` writes the `nfs` lines:
  - RUNS.csv is the output of `parse_yafu_nfs.py`, and the script fits ln T over the complete local runs, against L(D) by default or against digits with `--model linear`;
  - optional test-sieve rows (`digits,rels_needed,rels_per_sec`) for larger sizes add points T = (rels/rate + post) / (1 - poly fraction);
  - post-processing (filter + LA + sqrt) is fitted from the runs, or with one run assumed to grow as 1.07^(1.75 D);
  - lines are written as `nfs <digits> <s> <threads>`; any existing `nfs` lines are replaced.
- `docs/ecm_bayes_bench.py --yafu ./yafu --sizes 70,80,90 --count 20` benchmarks the two plans:
  - it factors the same random composites (or `--kind semiprime`) with each plan, one batch per plan and size;
  - it reports totals, medians and the paired difference with its standard error;
  - run it on an idle machine.

## 5. Open items

1. **NFS above C140.** `bayestune()` now test-sieves C120-C170 (§3.1). Open: the 1.43 whole-job factor is from C120-C140 runs (LA grows faster than sieving, so it is probably low at C160+); no reference above C170, so C180+ is extrapolated from C160-C170; and C150 is 6x C140 at yafu's table step from 13e to 14e. NFS@Home's parameters are 1.5x slower on this machine, so the open question is whether yafu's C150+ rows can be smoothed (test-sieve the C150 poly with the C148 row's parameters).
2. **Benchmark.** The first run (`test_bayes_t3`, 1000 random inputs each at C60-C90) did not exercise the rule: the bayesian runs follow the normal plan's steps exactly (section 6), so `-plan bayesian` fell back to the normal plan on that machine (no `tune_info` for its CPU or no `bayes_tune.txt`). Re-run with both present, and check for the "following the normal plan" notice. The replay predicts about -17% at C80 and -25% at C90, so 200-300 inputs per size are enough to see it.
3. **Windows builds:** a full MSVC link, and MinGW.
4. **Step choice.** The greedy ranking can pick small B1 values when the quantum is small. That doesn't change the stop much but costs about 1% in E[total] (quantum 10 s against T/1000 at C150). Consider ranking by benefit/cost over a few look-ahead steps, or restricting to B1 >= the current t-level's B1.
5. **Cofactor value.** V(c) ignores further ECM on the cofactor (an upper bound). That is fine in the GNFS range; check near the SIQS crossover.
6. **Prior for real inputs.** Validate on aliquot and Cunningham cofactor corpora: compare the predicted find rate per t-level with the observed one.

## 6. Replay: `bayessim()`

A benchmark of real factorizations needs thousands of inputs to see a few percent: which plan's ECM happens to find a factor is luck, and single runs could stall (34 of the 8000 `test_bayes_t3` runs lost about 10 s each, in both plans: a race in the ytools threadpool that missed a mutex unlock until a retry timeout, since fixed in threadpool.c). `bayessim()` replays the plans instead, on inputs whose factorizations are known.

**What is real and what is simulated.** The real `schedule_work()` picks every step, so curve planning, level maxima, the P-1 states, the trivial-input rule and `-plan bayesian` behave as in `factor()`. Only the work is simulated:
- trial division and rho remove the primes below `rho_bound` (10^6);
- P-1 finds p when p - 1 is B1-smooth but for one prime up to B2 (B2 approximates GMP-ECM's P-1 default);
- ECM: each prime has an Exp(1) threshold, drawn per (input, replicate, prime). It is found in the step where its accumulated hazard, the sum of curves x -ln(1 - P(curve finds p)) from `ecmprob_prob`, first passes the threshold. All plans use the same thresholds (common random numbers), so they are compared on the same luck;
- AVX-ECM curve counts are rounded up as `vec_ecm_main` runs them (whole vectors per thread);
- the sieve finishes whatever composite is left.

**Costs** come from a model of the machine the inputs ran on. `docs/bayes_sim_prep.py prep factor.json` fits it from the runs themselves:
- ECM: a per-call overhead plus curves x c (B1/1e5)^e (digits/70)^q. Above the largest B1 in the data, the per-curve time grows as B1^`ecm_e_hi` (default 1: stage 1 is linear in B1);
- P-1: a + b digits per level;
- SIQS: the median time per composite size, smoothed. It comes from runs where the SIQS input is known: exactly two prime factors above the rho bound, and SIQS ran.

`-plan bayesian` can be given the model's true costs, or scaled ones (`bayes <siqs_scale> <ecm_scale>`), through `bayes_cost_hook` in autofactor.c. That shows what wrong cost estimates cost. `bayes_tune` uses the machine's own tune data instead.

**Files** (working directory):
- `bayes_sim_in.txt`: `<class> <prime> <prime> ...`, one input per line;
- `bayes_sim_cost.txt`: `reps`, `seed`, `lanes`, `rho_bound`, `ecm_step`, `ecm_curve c e q`, `ecm_b1max`, `ecm_e_hi`, `pm1 B1 B2 a b`, `siqs digits seconds`, and `policy <name> normal|light|deep|noecm|custom <r>|bayes <sq> <ecm>|bayes_tune` lines (the first is the baseline);
- output: `bayes_sim_out.csv` (each input's mean costs per plan) and `bayes_sim_paths.csv` (each input's steps per plan when ECM finds nothing).

`bayes_sim_prep.py check factor.json --sim-dir D` compares the replay with the runs it was fitted from.

Two supporting changes:
- `ecm_prob.c` keeps the last 256 per-curve probability grids (per thread), so `record_curves_completed` and `get_curves_required` no longer spend about 1.5 ms evaluating 81 probabilities on every call;
- `bayes_schedule()` caches step options per input size instead of only for the last size.

**test_bayes_t3** (bench machine, 8 threads; 4000 inputs, 16 replicates, 75 s):

Validation of the normal plan:
- its replayed ECM steps match the observed runs on 96-98% of inputs: identical, or the observed run stopped earlier because it found a factor;
- the mean ECM + P-1 + SIQS time per input is within 7% of observed at C70-C90 (C90: replay 2.24 s, observed 2.10 s). At C60, P-1 is overestimated by about 5 ms.

The bayesian runs:
- the observed bayesian runs match the replayed normal path just as well (C90: 278 identical, 406 prefix, 12 different, against 274/410/12 for the normal runs), and the replayed bayesian path poorly. So the benchmark compared the normal plan with itself.

Replay, mean seconds per input (ECM + P-1 + sieve) and the paired difference from the normal plan:

| class | normal | bayes | bayes, SIQS believed x0.5 | x2 | deep | light |
|---|---|---|---|---|---|---|
| C60 | 0.041 | +0.4% (se 0.8) | +2.1% | +8.1% | -0.4% | +1.3% |
| C70 | 0.098 | -0.9% (se 1.8) | -1.2% | +9.7% | -1.5% | +23% |
| C80 | 0.400 | **-17.3%** (se 3.4) | -13.9% | -11.8% | -3.6% | +46% |
| C90 | 2.24 | **-24.8%** (se 4.6) | -21.4% | -16.3% | -7.5% | +62% |

How to read this:
- At C80-C90 the normal plan stops ECM far too early on this machine. Its 4/13 target (t25-t28) leaves about 2 s of SIQS at C90. On inputs that reach the sieve, the rule keeps running 64-curve steps up through B1 = 1M and 3M.
- The gain survives a factor of 2 error in the believed SIQS time either way, and large-B1 curves costed as B1^1.2 (C80 -16.6%, C90 -22.2%). The sieve estimate is not the critical input at these sizes.
- At C60-C70 the plans are within noise of each other. Believing SIQS twice as expensive as it is costs about 8-10% there, so a sieve estimate biased high (for example a fit with too few points) hurts small inputs.
- The replay's ECM finds come from the same `ecm_prob` model the rule uses. The normal-plan check validates it only up to B1 = 250k, so a real benchmark with the rule active should confirm the C80-C90 gain.
- With `-plan bayesian` the P-1 level-2 state is rarely reached: the rule leaves lower ECM levels unfinished, and P-1 level 2 follows the 25-digit level. The replay counts what that costs; it is included in the numbers above.

## 7. Memory options, B2 and the plan

`-avxecm_stg2mem` sets the memory of the FFT stage 2 for AVX-ECM and, with `-vecppm1_fft 2`, for vec P+/-1. Both choose B2 automatically within it, so the option changes both the time per run and the probability of a find. How the plan treats this:

1. **The find side is already right.** The ECM options take B2 from `ecm_plan_curve_params`, which uses `avx_stg2_mem`; the P±1 options take B2 from the tune lines measured with that limit. The work credited after a run is what it actually covered.
2. **The cost side must match.** Seconds per curve and per P±1 run depend on the limit, so `bayes_tune.txt` is specific to it. The tune records it (header and `# ppm1_options:`), and the plan warns once (`bayes_tune_check_options`) when the run's options differ from the tune's: P±1 method, FFT mode or memory limit. Re-tune with the same options as the production runs: `bayestune(17)` re-measures ECM and P±1 and keeps the sieve lines.
3. **A limit is a cap, not a target.** More memory buys a larger B2 at a cost that grows faster than the find probability, and the automatic B2 already picks the best probability per second up to the cap. A limit set lower than necessary only lowers B2; it does not change which method the plan should prefer by much.
4. **Possible extensions, not implemented:**
   - tune at 2-3 limits (for example 64, 256 and 1024 MB) and interpolate cost and B2 by limit, so a different `-avxecm_stg2mem` doesn't need a re-tune;
   - let the plan choose the limit per step (up to the user's cap) by benefit per second, which would also cover small inputs, where a large B2 is wasted next to a short sieve.
5. **Default FFT mode.** `-vecppm1_fft 0` (GMP-ECM P+1 on some lanes for stage 2) stays the default. Mode 2 is worth making the default only if a benchmark shows vec P+/-1 with the FFT stage 2 beats the GMP-ECM-lane version in P(find) per second at the plan's B1 levels.

