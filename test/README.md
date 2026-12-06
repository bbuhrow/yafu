# YAFU modular test system

A single, layered test runner for YAFU, replacing the scattered ad-hoc
`test_*` routines with one harness that reports a pass/fail table and exits
non-zero on any failure (CI-wireable).

## Layout

```
test/
  testkit.h / testkit.c     the framework: registration, assertions,
                            deterministic RNG, micro-benchmarks, CLI runner
  test_data.h / test_data.c shared known-answer corpus (primes, composites,
                            strong pseudoprimes, Carmichaels, semiprimes) +
                            an exact uint64 primality oracle + generators,
                            plus a corpus self-check module
  test_main.c               lists the modules to run
  layer0/                   primitive tests (arith/limb/mp_platform.h)
    test_mp_arith.c           umul128 / udiv128 / add-/sub-carry chains
    test_mp_bitscan.c         lead/trail zero-count, reset-lsb
    test_limb_inline.c        header-only limb kernels: 32-bit primitives, 64-bit modular,
                              128-bit arithmetic, 52-bit x8 (no GMP, self-contained refs)
  layer1/                   kernel tests (link YAFU + GMP)
    test_limb.c               arith/limb vs GMP: 128-bit Montgomery (edges, aliasing), sp helpers,
                              gcds, jacobi, sqrt mod p, 104-bit x8 kernels
    test_sp_arith.c           arith.h single-word mul/div/mulmod/modexp/modinv
    test_modular.c            Montgomery (mpz + 128-bit) vs GMP
    test_primality.c          APRCL/BPSW/MR + tinyprp vs the corpus
  layer2/
    test_ecm.c                microecm / tinyecm on known semiprimes
    test_ocl_ecm.c            OpenCL kernels gbl_ecm / gbl_ecm96 / gbl_pm196
                              (only built with WITH_OPENCL=1, see below)
  layer3/                   (top-level `make test-full`, see below)
    test_siqs.c               SIQS on the 50/60/70-digit siqsbench composites
    test_snfs.c               SNFS form detection, algebraic/Aurifeuillian/power
                              splits, poly n and roots; factor() method choice
                              and options via the yafu binary
  Makefile
```

## The layer model

- **Layer 0 — primitives.** The platform arithmetic in `arith/limb/mp_platform.h`.
  Checked against self-contained portable-C reference oracles; no external
  dependencies. This is where the `mp_arith` / `mp_bitscan` harnesses now live.
- **Layer 1 — kernels.** Arithmetic and number-theory building blocks
  (single-word arith, Montgomery, primality). GMP is the reference oracle;
  these link against YAFU objects.
- **Layer 2 — factorization routines** (rho, squfof, ecm, siqs, tinyqs, …)
  and **Layer 3 — integration** (the `factor()` dispatcher, `calc`, black-box
  binary) are the next passes and are not included here.

Adding a module is: write `t_*` test functions taking `tk_ctx *`, list them
in a `tk_test[]`, expose one `const tk_module`, and add its `extern` to
`test_main.c`. No registration macros or linker tricks.

## Building

Default (framework + Layer 0). Needs only your include path so it can find
`mp_platform.h`; no GMP, no YAFU objects:

```
make subset            # or just: make
./yafu_test
```

Full (adds Layer 1). Point it at your tree and the YAFU objects to link:

```
make full YAFU_ROOT=/path/to/yafu YAFU_OBJS="...objects except the driver..."
./yafu_test
```

See the Makefile header for the variables. Layer 1 is gated behind
`-DTK_NO_LAYER1` (the subset build defines it), so the framework and Layer 0
always build even without GMP.

## Layer 3 (test-full)

Built from the top-level Makefile; links the full factoring archives:

```
make test-full
./yafu_test_full snfs -v        # run from the yafu source root
```

`layer3/test_snfs.c` has two kinds of tests:

- **In-process** (tag `fast`): one test per special form, including targeted
  cyclotomic Brent forms, mirroring what
  factor() does: `snfs_find_form()` on the full input, then
  `snfs_choose_poly()` on the input less primes < 10^5. Each checks the form
  type; that the factor list still multiplies to the input; the reduced input
  size and the number of algebraic / Aurifeuillian / difference-of-powers
  pieces split off; that the polynomial is for the reduced input and that f
  and g share a root mod n; and the degree and difficulty. The expected values
  are pinned: if a deliberate change to poly selection moves them, rerun with
  `YAFU_TEST_SNFS_REPORT=1` to print the actuals, check them, and update the
  table.
- **Black-box** (tag `cli`): runs the built yafu (`$YAFU_BIN`, else `./yafu.exe`
  or `./yafu`) in `./yafu_test_snfs.tmp/<test>/`, where no yafu.ini is found,
  so defaults apply. `-plan none -max_nfs 1 -max_siqs 1 -v` makes factor()
  report its method choice and the sieve it would start, then stop. This
  checks `-gnfs`, `-xover`, `-snfs_xover` and `-pretest`, and the SNFS ECM
  depth. It also checks `-np` job files from factor() and snfs(), and an SNFS
  input where ECM with `-sigma 781956810 -threads 1` finds a factor and the
  job falls back to SIQS. Without a binary these tests print a note and pass.

## OpenCL kernel tests

`layer2/test_ocl_ecm.c` runs the production OpenCL kernels
(`factor/opencl_tinyecm.cl`) on a GPU and checks every factor they return
against known-structure inputs. It is only part of the build when OpenCL is
enabled, from the top-level Makefile:

```
make WITH_OPENCL=1 test
./yafu_test ocl_ecm -v          # run from the yafu source root
```

- With no OpenCL GPU the module prints a note and passes.
- `YAFU_OCL_PLATFORM=<substring>` picks a platform by name;
  `YAFU_OCL_KERNEL_DIR=<dir>` points at the `.cl` files if you do not run from
  the source root (default `factor`).
- The first run compiles the kernels, which can take tens of seconds on some
  drivers (later runs are cached by the driver).

## Running

```
./yafu_test                     run everything
./yafu_test --list              list modules and tests with their tags
./yafu_test mp_arith modular    run only these modules (bare args = names)
./yafu_test --tag primitives    run only tests carrying a tag
./yafu_test --seed 12345        set the RNG seed (printed so failures reproduce)
./yafu_test --bench             also run micro-benchmarks (never affects pass/fail)
./yafu_test --stop              stop after the first failing test
```

Assertions are non-aborting by default (`TK_CHECK*`): a test reports every
failure it finds in one run. `TK_REQUIRE` aborts just the current test when
continuing is pointless. Each test gets an independent, reproducible RNG
stream derived from the seed.

## Status of this pass (for review)

- **Framework, shared data, Layer 0** are compile-clean (`-Wall -Wextra
  -Wpedantic`) and were run: the corpus self-check, `meta`, `mp_arith`, and
  `mp_bitscan` all pass. Layer 0 was exercised here against a portable stand-in
  for `mp_platform.h`; in your tree it includes the real header unchanged, so
  it then measures the actual intrinsics (visible under `--bench`).
- **Layer 1** is written against the real YAFU/GMP signatures and passes a
  `-Wall -Wextra` syntax check against those prototypes, but has **not** been
  run here (no GMP/YAFU objects in the scratch environment). Expect to build
  it in-tree first. A few call conventions I couldn't compile against are
  flagged inline with `NOTE:` / `[LIMB-ORDER]` / `[PRP-CONV]` — grep for those
  and confirm on first build.

### Deliberately deferred
`test.sh`, `testbench.txt`, all NFS, and the `lasieve*` sievers are out of
scope for now. Layer 2 (factorization routines, incl. the `microecm` harness)
and Layer 3 (integration) come after this is reviewed. A `sieve` module
(ysieve `soe` vs known π(x)) is the natural next Layer-1 addition.
