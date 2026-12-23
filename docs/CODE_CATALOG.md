# YAFU code catalog

Source map for revision `bf600eb0`. Paths are relative to the repository root. Search for the named symbols to follow the code across revisions. The [README](../README.md) covers installation and first runs. The [project wiki](https://github.com/bbuhrow/yafu/wiki) and [CLI help text](../docfile.txt) are the user-facing references.

## Where to start

| Question | First stop | Follow through |
|---|---|---|
| Why did a switch have no effect? | [cmdOptions.c](../top/cmdParser/cmdOptions.c) | `applyOpt`, then `options_to_factobj` in [driver.c](../top/driver.c) |
| What does a calculator function call? | [calc.c](../top/cmdParser/calc.c) | Match its index in `function_names` to the case in `feval` |
| Why did factoring switch methods? | [autofactor.c](../factor/autofactor.c) | `schedule_work`, `get_next_state`, timing estimates, plan and remaining cofactor |
| Where did a factor or its primality label come from? | [factor_common.c](../factor/factor_common.c) | `add_to_factor_list`, `compute_factor_type`, `print_factors` |
| Which ECM backend ran? | [ecm.c](../factor/gmp-ecm/ecm.c) | `ecm_loop`, build guards and backend calls |
| Why did SIQS stop collecting relations? | [SIQS.c](../factor/qs/SIQS.c) | `siqs_sync`, `siqs_dispatch`, relation counts and filter results |
| How does NFS resume a job? | [nfs.c](../factor/nfs/nfs.c) | `NFS_STATE_RESUMEPOLY`, `NFS_STATE_RESUMESIEVE`, [file handling](../factor/nfs/nfs_filemanip.c) |
| Where are primes counted or returned? | [wrapper.c](../ysieve/wrapper.c) | `soe_wrapper`, [sieve control](../ysieve/soe.c), [counting](../ysieve/count.c) |
| Is this source in my executable? | [Makefile](../Makefile) | Follow the target through archives, object lists, source groups and conditional flags. Check [Visual Studio projects](../build.vc22/) separately. |

## Trace a command

For `yafu "factor(10403)"`, follow these boundaries. The example should yield 101 and 103. Larger inputs exercise more of the scheduler.

1. [top/driver.c](../top/driver.c) owns `main`, input modes, batch processing and session cleanup. It reads [yafu.ini](../yafu.ini) via `readINI` before `processOpts` handles command-line arguments. See [cmdOptions.h](../top/cmdParser/cmdOptions.h) for `options_t`. The driver initializes the factor object, then resets it and reapplies options in the input loop. Check both setup and reset when a bug affects only the second expression.
2. The driver passes a `meta_t` containing the factor object and output settings to `process_expression`. In [top/cmdParser/calc.c](../top/cmdParser/calc.c), follow `calc` to `feval`. For a new function keep `NUM_FUNC`, `function_names`, `function_nargs` and the dispatch case aligned. Optional arguments are right-aligned. A one-argument call to a two-slot function places its argument in `operands[1]`.
3. The calculator's `factor` case calls [factor()](../factor/autofactor.c). Explicit calls such as `siqs`, `ecm` and `nfs` enter their own drivers directly. To reproduce a scheduling issue, use the automated entry point. To isolate a kernel, try its direct command.
4. [include/factor.h](../include/factor.h) defines `fact_obj_t`, including `ecm_obj`, `qs_obj`, `nfs_obj`, `autofact_obj` and the `yfactor_list_t *factors` result. [factor_common.c](../factor/factor_common.c) owns `init_factobj`, `reset_factobj`, `free_factobj` and list operations. For incomplete results inspect `get_composite`, `contains_any_composite_factor` and `get_prod_of_factors`. Check `write_factor_json` in autofactor.c for serialized output.

The [Python GUI](../yafu_gui/README.md) has its own [option schema](../yafu_gui/yafu_options.json) and INI handling. Demo directories also contain copies of calc.c and cmdOptions.c. Start CLI changes under `top/cmdParser/`.

## Automated factoring and pretesting

[include/autofactor.h](../include/autofactor.h) and [factor/autofactor.c](../factor/autofactor.c) are the pair to read together. Distinguish the job-wide factor object from `factor_work_t`, which tracks work for the current input.

- **Selection.** Start at `factor` and follow `init_factor_work`, `schedule_work` and `do_work`. Inspect `get_qs_time_estimate`, `get_gnfs_time_estimate` and `check_tune_params` for crossover decisions. [tune.c](../factor/tune.c) measures performance and `apply_tuneinfo` in the driver loads tuning data.
- **After a split.** Trace the working integer `b`, `work_snaps_switch` and the factor list together. `check_if_done` and `check_for_exit_on_factor` cover completion and requested early exits. The same file also provides `factor64` and `factor_tiny`.
- **Bayesian plan.** Check `bayes_data_ok` and `bayes_schedule` before changing the [decision model](../factor/ecm_bayes.c). [ecm_prob.c](../factor/gmp-ecm/ecm_prob.c) supplies probability and work estimates. [bayes_sim.c](../factor/bayes_sim.c) supports simulations. Read the [stopping rule](ecm_bayes.md) alongside [t-level accounting](ecm_prob.md).

| Method | Implementation |
|---|---|
| Trial division and Fermat | [trialdiv.c](../factor/trialdiv.c) contains both `zTrial` and `zFermat` |
| Pollard rho and Shanks | [rho.c](../factor/rho.c) has `brent_loop` and [squfof.c](../factor/squfof.c) has `sp_shanks_loop`. See also [vecrho.c](../factor/vecrho.c) and [LehmanClean.c](../factor/LehmanClean.c). |
| P−1, P+1 and elliptic curves | [pm1.c](../factor/gmp-ecm/pm1.c), [pp1.c](../factor/gmp-ecm/pp1.c), [ecm.c](../factor/gmp-ecm/ecm.c) and [yafu_ecm.h](../include/yafu_ecm.h) |
| Small cofactors | [gmp-ecm/](../factor/gmp-ecm/) includes microecm, tinyecm, micropm1 and tinyrho. Check [batch_factor.c](../factor/batch_factor.c) and [cofactorize_siqs.c](../factor/qs/cofactorize_siqs.c) for callers processing many candidates. |
| Vector ECM and P±1 | [avx-ecm/](../factor/avx-ecm/) contains avxecm, avxecm_edwards, avxecm_rns, avxppm1 and vecarith families. Separate stage-two files implement EDS and FFT approaches. |
| CPU Edwards ECM | [avxecm_edw_stage1](../factor/avx-ecm/avxecm_edwards.c) runs signed windows and hands Montgomery coordinates to stage two. [avx_ecm_main.c](../factor/avx-ecm/avx_ecm_main.c) selects the backend. See [vecarith52.c](../factor/avx-ecm/vecarith52.c) for AVX-512 `vecaddmod52` and `vecsubmod52`, [vecarith52_avx2.c](../factor/avx-ecm/vecarith52_avx2.c) for AVX2 and [avx2mont](../arith/avx2mont/) for standalone experiments. [ae_bench](../factor/avx-ecm/bench/ae_bench.c) times point operations with `-e` and audits Edwards chains against GMP with `-ed -spare 3`. See the [Edwards design](avxecm_edwards_plan.md) for range limits. |
| Paired ECM stage two | [vec_ecm_stage2_pair](../factor/avx-ecm/avxecm.c) caches the fixed giant-step sum and difference, swaps point and affine buffers on table shifts, and calls `batch_invert_pt_to_bignum` to normalize new points using the output slice as scratch. For 52-bit AVX2 and AVX-512 AMM, it adds the modulus twice to each normalized giant X to reduce borrow corrections in `CROSS_PRODUCT_INV`. Compare these coordinates modulo N. |

For arithmetic work, start with the [vector arithmetic handoff](handoff_vector_arith.md), [IFMA analysis](avxecm_ifma_analysis.md), [EDS design](avxecm_stage2_eds_design.md) or [FFT design](avxecm_stage2_fft_design.md). For GPU work distinguish [GPU ECM arithmetic](../arith/gpurns/) from [GPU cofactorization](../factor/gpu_cofactorization.c) and its [OpenCL counterpart](../factor/gpu_cofactorization_cl.c). The [CIOS design](gpu_ecm_cios_plan.md) covers the Montgomery port. The [experiment history](gpu_ecm_experiment_history.md) indexes the returned A100 packages and their validation results. Integer CIOS is the production path at every compiled size: `cios_cfg` in the [GPU driver](../arith/gpurns/grns_gpu.cu) reaches 2048 bits, and `-rns` and `-dpf` select the RNS Yao and FP64 engines as references only. `gm_tune` in [gmont.h](../arith/gpurns/gmont.h) carries the per-word-count tuning the Edwards kernels compile with -- products in flight (`GMONT_IL_<L>`, two through L = 24 and one above, a register-file crossover) and multiplier rows per trip (`GMONT_K_<L>`) -- with `-DGMONT_INTERLEAVE=n`, `-DGMONT_LOOP_K=n` and `-DGMONT_LAZY6=1` overriding every entry at once for experiments. TPI is 1 at every L. `window_cap` sizes the wNAF table against free device memory and reports a narrowed window. For the A100 experiment package see [run 5](../arith/gpurns/EXP_README.md) and [exp_run.sh](../arith/gpurns/exp_run.sh); its `prod` variant times the production build and every other variant is a single-axis control against it. Set `OFFLINE=1` to compile and link on a host without a GPU. [Offline results](../arith/gpurns/offline_run4.csv) include chain resource use and static SASS counts for run 4. The [GPU driver](../arith/gpurns/grns_gpu.cu) dispatches `prof` through `prof_one` to `k_edwc_chain`. [CMont and CDpf](../arith/gpurns/gmont_ops_c.h) implement the integer and FP64 Montgomery engines. [CYao](../arith/gpurns/grns_edw_ops_c.h) uses `GRNS_Y_FP52` for `cw_product52` and `GRNS_Y_COLUMNS` to delay the carry merge in `cw_cmul_dig`. [gpu_limb52.h](../arith/gpurns/gpu_limb52.h) shares exact FP64 products and limb conversion with CDpf. [gmont_test](../arith/gpurns/gmont_test.cpp) and [grns_edwc_test](../arith/gpurns/grns_edwc_test.cpp) check host arithmetic and Edwards point operations. The [GPU handoff](gpu_ecm_handoff.md) gives experiment context. Design notes describe particular branches and stages of development. Verify active paths against the build and dispatch code.

## Quadratic sieves

For the CLI's self-initializing quadratic sieve, start in [factor/qs/SIQS.c](../factor/qs/SIQS.c). Read [qs.h](../include/qs.h), [qs_impl.h](../include/qs_impl.h) and [siqs_strategy.h](../include/siqs_strategy.h) for interfaces, shared `static_conf_t` and worker `dynamic_conf_t` data. The following filenames are relative to [factor/qs/](../factor/qs/).

| Phase | Code to inspect |
|---|---|
| Parameters and setup | `siqs_params.c`, `siqs_aux.c` and initialization in `SIQS.c`. See the [tuning guide](SIQS_TUNING_HOWTO.md) and [bench notes](../siqs_bench.md). |
| Worker lifecycle | `SIQS` registers `process_poly` with [ytools/threadpool.c](../ytools/threadpool.c). Trace `siqs_dispatch` and `siqs_sync` around the worker. Check the single-thread path too. |
| Polynomials and roots | `new_poly.c`, `poly_roots*.c` and `update_poly_roots*.c`. Match the block size and instruction set to the selected function. |
| Sieving | `sieve.c`, `med_sieve_*`, `large_sieve.c` and `direct_sieve*.c`. See [direct interval sieving](direct_sieve.md), [L2 debugging](L2_SIEVE_DEBUG_NOTES.md) and [small-prime variation](siqs_spv_implementation_notes.md). |
| Candidate verification | `tdiv_scan*`, `tdiv_small.c`, `tdiv_med*`, `tdiv_resieve*`, `tdiv_large.c`, `tdiv.c` and `cofactorize_siqs.c` |
| Relations to factors | Follow `yafu_qs_filter_relations` into [filter.c](../factor/qs/filter.c), then the SIQS-specific [GF(2)](../factor/qs/msieve/gf2.c) and [square root](../factor/qs/msieve/sqrt.c) sources. |

**Other entry points.** [smallmpqs.c](../factor/qs/smallmpqs.c), [tinySIQS.c](../factor/tinyqs/tinySIQS.c), [kmpqs/](../factor/kmpqs/) and the msieve [mpqs/](../mpqs/) tree are separate implementations. For `hsss` see [hittmeir_siqs.c](../factor/qs/hittmeir_siqs.c) and [Smooth Subsum Search notes](hittmeir_sss_optimization.md).

## Number field sieve

[**factor/nfs/**](../factor/nfs/) controls the YAFU job. [**gnfs/**](../gnfs/) contains msieve algorithms. The lattice siever has a separate build. For a failed run, first identify the state in [nfs.c](../factor/nfs/nfs.c) and inspect the job data in [nfs.h](../include/nfs.h) and [nfs_impl.h](../include/nfs_impl.h).

1. **Initialize or resume.** Follow `NFS_STATE_INIT`, `STARTNEW` and the resume cases into [nfs_filemanip.c](../factor/nfs/nfs_filemanip.c). Check [snfs.c](../factor/nfs/snfs.c) for special-form handling.
2. **Select polynomials.** [nfs_poly.c](../factor/nfs/nfs_poly.c) coordinates selection. In [gnfs/poly/](../gnfs/poly/), stage1 contains CPU and GPU sieve engines, stage2 contains optimization and root sieving, and size_score.c and root_score.c handle scoring. Check `NFS_SRCS` before editing the parallel `poly_brb_mod` tree.
3. **Collect relations.** Trace `nfs_set_sievername`, [nfs_sieving.c](../factor/nfs/nfs_sieving.c) and [nfs_threading.c](../factor/nfs/nfs_threading.c). The root `make lasieve` target selects [factor/lasieve5_64/](../factor/lasieve5_64/README.md). Its main source is still named `gnfs-lasieve4e.c`. The tree also contains lasieve4_64 and a Windows NFS@Home variant. Check `NFS_STATE_CADO` for the alternative job path.
4. **Filter and solve.** Follow `FILTCHECK`, `FILTER`, `LINALG` and `SQRT` in the state machine. [nfs_postproc.c](../factor/nfs/nfs_postproc.c) contains `do_msieve_filtering` and `extract_factors`. Follow [gnfs.c](../gnfs/gnfs.c) into [relation processing](../gnfs/relation.c), [filtering](../gnfs/filter/), [matrix construction](../gnfs/gf2.c) and [square roots](../gnfs/sqrt/). Shared code lives in [common/filter/](../common/filter/) and [common/lanczos/](../common/lanczos/). For intermittent failures see the [Lanczos race analysis](lanczos_threadpool_race.md).

## Number theory and shared infrastructure

| Area | Source map |
|---|---|
| Prime generation | [soe.h](../ysieve/soe.h) and [wrapper.c](../ysieve/wrapper.c) expose `soe_init`, `soe_wrapper` and `soe_finalize`. In [ysieve/](../ysieve/) follow soe.c, roots.c, offsets.c, presieve.c, linesieve.c and worker.c, then count.c or primes.c. Separate prime_sieve.c implementations exist under factor/ and common/. |
| Primality | [arith.c](../arith/arith.c) includes `is_mpz_prp` and `llt`. [top/aprcl/](../top/aprcl/) contains tinyprp.c and mpz_aprcl.c. Check which target uses [mpz_aprcl32.c](../aprcl/mpz_aprcl32.c) before changing proof code. |
| Arithmetic | [arith.h](../include/arith.h) indexes general helpers. See [monty.c](../arith/monty.c), [fftmul.c](../arith/fftmul.c), [limb routines](../arith/limb/README.md), [Edwards arithmetic](../arith/edwards/), [vector polynomials](../arith/vecpoly/) and [residue number systems](rns_design.md). |
| Runtime | [ytools/](../ytools/) supplies utilities and a thread pool. [common/](../common/) has msieve threading, savefiles, multiprecision, small factoring and accelerator interfaces. Compare [include/](../include/) and [ms_include/](../ms_include/) when types or macros differ across targets. |
| Experiments | [plans/](../plans/) includes standalone OpenCL port harnesses. [tools/](../tools/) includes a trial-division benchmark and ECM probability utility. [docs/nfs_job_data/](nfs_job_data/) contains reference data for tuning. |

## Build and verification shortcuts

Use the [build instructions](../README.md) and [configuration example](../config.mk.example) for dependencies and CPU options. The root Makefile links `yafu` with `libysiqs.a`, `libyecm.a`, `libynfs.a` and `libmsieve.a`. Search `COMMON_SRCS` for shared routines, `MSIEVE_YAFU_SRCS` for SIQS postprocessing and `QS_SRCS` for msieve MPQS.

| Make target | Scope |
|---|---|
| `make test` or `make test-run` | Build or build and run `yafu_test`. Layers 0–2 cover arithmetic, modular operations, primality, sieving and ECM kernels. |
| `make test-full` or `make test-full-run` | Build or build and run `yafu_test_full` with factoring archives, vector methods and layer 3 SIQS/SNFS tests. |

See [test/README.md](../test/README.md) for optional backends and coverage. Use the runner's `--list` to check what the build includes. For parser or scheduling changes, also exercise the CLI with the relevant options and multiple expressions.

Useful searches from the repository root with ripgrep installed:

```powershell
rg -n 'function_names|function_nargs|feval\(' top/cmdParser/calc.c
rg -n 'schedule_work\(|do_work\(|check_if_done\(' factor/autofactor.c
rg -n 'case NFS_STATE_' factor/nfs/nfs.c
rg -n '^(YAFU|MSIEVE|COMMON|ECM|NFS|QS).*SRCS|^LASIEVE_DIR' Makefile
```
