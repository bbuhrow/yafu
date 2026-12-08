# Task: GPU Edwards ECM stage 1, driver, tests and the `ecm` GPU mode (Phase 3)

This brief is self-contained, for a fresh session. Background:
- `docs/gpu_ecm_rns_plan.md` has the plan; §8–10 are results so far, including the A100 run.
- `docs/gpu_ecm_handoff.md` is the earlier handoff.
- `docs/gpu_ecm_edw_ops_task.md` is the brief for the point-arithmetic header, which is already done.

## Already in place (`arith/gpurns/`)

- **`grns_core.h`, `grns.h`, `grns_setup.c`**: the RNS arithmetic and its host setup. They are verified bit-identical between host and an A100.
- **`grns_eng.h`**:
  - `GRNS_HD`, plus engines `SEng`/`YEng` with `mul`/`add`/`sub(z, x, y, st)`.
  - `Cfg`, `lane_put`/`lane_get`.
  - `Setup`, with these members:
    - `init` (random N);
    - `init_n(cfg, N)` (a given N, e.g. a composite);
    - `to_monty`/`from_monty`, `check`, `N()`, `nw`;
    - `s_eng()`/`y_eng()` (host engines).
- **`grns_edw.h/.c`**: host GMP pieces.
  - `grns_edw_curve(X,Y,Z,T,d2,a24,m,n,&factor,fg)` builds the lane start point.
  - `grns_edw_chunks` gives the stage-1 scalar in chunks.
  - `grns_edw_wnaf`, `grns_edw_choose_w`.
  - `grns_edw_oracle(xo,yo,x,y,d,k,n,g)` is an independent affine [k]P.
  - `grns_edw_save_line` writes a GMP-ECM save line.
  - The header documents each function.
- **`grns_edw_ops.h`**: point arithmetic templates, `GRNS_HD`, written by another session.
  - `EdwView {b, vs, st}`, with value slots `EDW_R, EDW_P2, EDW_C2, EDW_TMP, EDW_D2, EDW_ONE, EDW_TAB`.
  - `EDW_NVAL(ntab)`, `EDW_X/Y/Z/T`.
  - `edw_dbl`, `edw_add`, `edw_cache`, `edw_identity`.
  - `edw_table(e, V, ntab)`: builds the table from R, then sets R = identity.
  - `edw_chain(e, V, dig, hi, lo, top)`: runs digits hi down to lo, so it can be split across launches.
- **Lane layout**: value idx, word i of lane l is at `buf[(idx*nw + i)*L + l]`. So lane l's view is `b = buf + l, vs = nw*L, st = L`.
- **`grns_gpu.cu`**: now includes `grns_eng.h`, `grns_edw.h`, `grns_edw_ops.h`. It has modes `test`, `bench`, `micro`, `all`. It compiles with nvcc.

## To build

1. **`grns_edw_drv.h` (host C++, shared by the GPU program and the host test).** A job object that does these things:
   - **Setup per lane.** Build the scalar chunks (and K = their product). Then fill a host lane buffer of `EDW_NVAL(1 << (wmax-2))` values per lane. Lane l gets curve parameter m = m0, m0+1, …, skipping failures as `grns_edw_curve` does. It stores R = (X, Y, Z, T), D2 and ONE in Montgomery form, and records m and the "set up from a factor" flag per lane.
   - **Chunk loop**, templated on a runner. For each chunk:
     - `w = choose_w(chunk, wmax)`, `top = wnaf(...)`;
     - `runner.table(1 << (w-2))`;
     - `runner.chain(dig, top)`.
   - **Host runner.** It runs `edw_table`/`edw_chain` on a lane range of a buffer with the host engine. This is the reference.
   - **Per-lane checks.**
     - `from_monty` of R.
     - `gcd(X, N)` gives the found factor.
     - Compare against `grns_edw_oracle` on the lane's affine point with K, mod N or mod a factor p:
       - projective equality X ≡ x·Z, Y ≡ y·Z, and T·Z ≡ X·Y;
       - an oracle inversion failure means no verdict;
       - factor-set-up lanes are skipped;
       - d = d2/2 mod N.
     - A save line per lane via `grns_edw_save_line`.
2. **`grns_edw_test.cpp` (WSL g++ host test) plus a Makefile target.** Use small 512, Yao 1024 (n=7) and Yao 2048 (n=6). Set N = p·q, with p a ~24–26-bit prime and q the rest, built with `Setup::init_n`. Use B1 ≈ 500–2000 and a small chunkbits (e.g. 512) to force several chunks. Check that:
   - every non-factor lane matches the oracle mod N;
   - a lane's `gcd(X,N)` contains p exactly when the oracle mod p gives x ≡ 0;
   - at least one lane finds p.

   GMP is at `../../../gmp-install/wsl/6.2.1`; see the existing Makefile.
3. **`ecm` mode in `grns_gpu.cu`.**
   - **Kernels.** `k_edw_table<E>` and `k_edw_chain<E>`, one lane per thread, the digit array in device memory. Upload the engine tables with the existing `dev_engine`/`DevTabs`.
   - **GPU runner.** It splits each chain into launches over digit ranges. The range length is adapted from event timings, aiming at about 100 ms per launch so display watchdogs don't fire.
   - **Correctness.** Run about 1024 lanes, B1 = 2000, small chunkbits. Compare the first 8 lanes word for word (the whole lane) against the host runner on a copy of the initial buffer. Check the oracle on 4 lanes and the factor test above. Print PASSED/FAILED per configuration.
   - **Timing.** Use B1 ≈ 3000, the default chunkbits 65536, and L ≈ SMs × 64. Report curves/s and µs per curve, for small 1024, Yao 1024 and Yao 2048. Both L and B1 should be settable on the command line.
   - Add `ecm` to `all`, and update the usage comment at the top.
4. **Checks you can run here.**
   - Run the WSL host test; it must pass.
   - Compile-check with nvcc on Windows. This machine has no NVIDIA GPU, so it is a compile check only:
     ```
     cmd /c '"C:\Program Files (x86)\Microsoft Visual Studio\2019\Community\VC\Auxiliary\Build\vcvars64.bat" >nul && nvcc -arch=sm_75 -DGRNS_Y_MAXS=40 -I C:\projects\factoring\gmp-install\mingw\6.2.1\include -c grns_gpu.cu -o %TEMP%\chk.obj'
     ```
     The `vswhere` warning is harmless.
   - Make sure `make gpu` and `build_gpu.bat` also build any new object files, such as `grns_edw.c`.
5. **Docs.** Add §11 to `docs/gpu_ecm_rns_plan.md`: what Phase 3 contains, the GPU run instructions for `./grns_gpu ecm [L] [B1]`, and what output to send back. Don't commit; report back when ready for a GPU run.
