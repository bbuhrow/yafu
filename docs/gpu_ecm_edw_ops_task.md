# Task: write `arith/gpurns/grns_edw_ops.h` (GPU Edwards ECM, Phase 3)

Self-contained brief for a fresh session.  Background: `docs/gpu_ecm_rns_plan.md`
(the plan; §8–10 are results so far) and `docs/gpu_ecm_handoff.md`.

## Goal

A header of C++ function templates that do yafu's Edwards-curve ECM stage-1
point arithmetic on the word-generic RNS engines in `arith/gpurns/`.  The same
code is compiled by nvcc (device kernels, one curve per thread) and by plain
g++ in WSL (the host reference), so results must be bit-identical.

Only this one file is in scope.  Don't edit `grns_gpu.cu` or the other
`arith/gpurns` files; the driver, kernels and tests come afterwards in another
session.

## What already exists (read these first)

- `arith/gpurns/grns_eng.h`.  It defines `GRNS_HD` (`__host__ __device__` under
  nvcc/hipcc, empty otherwise) and two engines, `SEng` and `YEng`.  Each has:
  - `mul(z, x, y, st)`: Montgomery product.
  - `add(z, x, y, st)`: x + y.
  - `sub(z, x, y, st)`: x − y + 2kN.

  All three take strided operands: word i of a number is at `p[i*st]`.  Aliasing
  z with x or y is allowed for all three.  `grns_eng.h` also has `Setup`
  (`to_monty`, `from_monty`, `nw` = words per value).
- `arith/gpurns/grns.h` and `grns_core.h`.  They define the bounds, in units of
  kN:
  - `mul` outputs are < 1.
  - `mul` inputs may be up to `GRNS_HEADROOM` = 8.
  - `sub` adds `GRNS_SUBMULT` = 2, so the subtrahend must be ≤ 2.
  - `add` simply sums its inputs.
- `arith/gpurns/grns_edw.h` / `.c`: host GMP pieces.
  - `grns_edw_curve` gives the start point (X, Y, 1, XY) and 2d.
  - `grns_edw_wnaf` gives digits in {0, ±1, ±3, …} and returns the top index.
  - `grns_edw_choose_w` picks the window width w for a chunk, at least
    `GRNS_EDW_W_MIN` = 4.
  - The table has `ntab = 1 << (w-2)` entries.
- **The CPU reference to port**: `factor/avx-ecm/avxecm_edwards.c`, functions
  `edw_dbl`, `edw_add`, `edw_cache` and `edw_mul_chunk`.  Port them operation
  for operation, in the same order.  That order must also match what the
  "want T" logic expects (T is skipped unless the next operation is an
  addition).

## Required design

- **Storage view.**
  ```
  struct EdwView { uint32_t *b; size_t vs; int st;
                   GRNS_HD uint32_t *v(int idx) const { return b + (size_t)idx * vs; } };
  ```
  For lane l of L lanes with nw words per value: b = buf + l, vs = nw·L, st = L.
  For a single number: b = buf, vs = nw, st = 1.
- **Value indices** (an enum).
  - R = 0..3 (X Y Z T)
  - P2 = 4..7
  - C2 = 8..11
  - temporaries 12..21
  - D2 = 22
  - ONE = 23
  - TAB = 24: table entry j (the point (2j+1)·R) is at TAB + 4j, as
    (Y−X, Y+X, 2d·T, 2Z).

  Also add the macro `EDW_NVAL(ntab) = 24 + 4*ntab`.
- **Templates**, all `template <class E> GRNS_HD`:
  - `edw_dbl(e, V, out, in, want_t)`: out may equal in.
  - `edw_add(e, V, out, in, tabidx, neg, want_t)`: adds the cached point at
    `tabidx`, negated if `neg`.
  - `edw_cache(e, V, dst, src)`: uses D2.
  - `edw_identity(e, V, idx)`: X = T = 0, Y = Z = ONE.  0 can be made as
    `sub(x, x, x)` if that keeps the bounds, or copied from a stored zero (if
    so, add an index for it).
  - `edw_table(e, V, ntab)`: as in the first half of `edw_mul_chunk`, ending
    with R = identity.
  - `edw_chain(e, V, dig, hi, lo, top)`: the digit loop of `edw_mul_chunk`,
    from i = hi down to i = lo.  It doubles only when i < top, so the chain can
    be split into several kernel launches over digit ranges.
- **Bounds.** Check them by hand and write them in comments.  Every `mul`
  input must stay < 8kN.  Every `sub` subtrahend must be a `mul` output.  The
  expected maximum is about 5kN.
- Use no allocation, no GMP, no recursion and no `std::` in the templates.
  They must compile as device code.

## Done when

1. In WSL (GMP at `../../../gmp-install/wsl/6.2.1` relative to `arith/gpurns`),
   a small throwaway g++ program compiles the header and checks it against a
   plain GMP projective computation.  Do not use `grns_edw_oracle` here: it
   checks the scalar multiple, which comes later.  The program should:
   - set up `Setup` for small 512-bit, Yao 1024 and Yao 2048;
   - build a curve with `grns_edw_curve`;
   - check `edw_dbl`, and `edw_add` with `neg` = 0 and 1, by converting results
     with `from_monty` and comparing projectively (X·z ≡ x·Z mod N, and so on);
   - run `edw_table` and then `edw_chain` on a ~200-bit scalar, and compare
     with `grns_edw_oracle` mod N.

   Build it with `grns_setup.c` and `grns_edw.c`.  The test program itself does
   not need to be kept.
2. On Windows, nvcc compiles the header inside a trivial kernel:
   `vcvars64.bat` from VS2019, `nvcc -arch=sm_75 -c`, with
   `-I C:\projects\factoring\gmp-install\mingw\6.2.1\include` for gmp.h.  The
   dev box has no NVIDIA GPU, so this is a compile check only.
3. Nothing is committed; report what was built and verified.
