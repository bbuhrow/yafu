# Task: Phase 4 option-C kernel for GPU Edwards ECM (warp = 32 curves)

Self-contained brief for a fresh session. Implements the design in
`docs/gpu_ecm_rns_plan.md` §12 (read §3C and §12 in full first). Phase 3
(option A, one curve per thread) is done, committed, and GPU-verified on an
A100 (§11a); this is the register-resident, warp-cooperative rewrite that
removes option A's overhead.

Only the option-C path is in scope. **Do not change** `grns_core.h`, `grns.h`,
`grns_setup.c`, `grns_edw.h/.c`, `grns_edw_ops.h` (the option-A ops), or the
existing `test`/`bench`/`micro`/`ecm` modes. Add new files and new modes.

## Read first (all in `arith/gpurns/`, plus the plan)

- `docs/gpu_ecm_rns_plan.md` §3C (the mapping), §12 (the concrete plan, with
  the per-mulmod steps, the round structure, the file list, and the risks).
  §11a has the option-A A100 numbers to beat (Yao 2048: 3147 us/curve).
- `grns_core.h`: the arithmetic. Note especially
  - `grns_s_mulmod` / `grns_y_mulmod`: the full single-thread mulmod, whose
    phases option C splits across a warp -- channel products + first reduction,
    first (inexact) extension via `BtoCN`/folded matrix with `ur` and `alpha'`,
    second (exact) extension through r. Follow its exact arithmetic so results
    stay bit-identical.
  - `grns_y_chmul` / `grns_y_cmul_acc` and the `grns_mw_*` multi-word helpers
    (Yao channel products are multi-word).
  - The **exactness rule** in the header: a residue is a function of the exact
    sums only, so splitting the MACs across warps and regrouping them is
    bit-exact. This is what lets option C match option A word for word.
- `grns.h`: `GRNS_HEADROOM` 8, `GRNS_SUBMULT` 2, and the per-struct field
  meanings (`grns_s_t`, `grns_y_t`): the matrix tables (`BtoCN`, `CtoB`,
  `F1/G1/G2`, `Bt/Ct`), `negMC`, `subc`/`subr`, `Kb`, `Eb/Ec`, etc. These are
  the uniform operands.
- `grns_eng.h`: `SEng`/`YEng` wrap the per-thread mulmod; option C needs its
  own warp-cooperative engine instead (see below), but reuse `Setup`,
  `dev_engine`/`DevTabs` (in `grns_gpu.cu`) for uploading the same tables.
- `grns_edw_ops.h`: the option-A point ops to mirror operation-for-operation
  (same formulas, same T-skipping, same cached-point form, same bounds).
- `grns_edw_drv.h`: `EdwJob` (setup, chunk loop, oracle/factor checks). Reuse
  it; add a channel-major pack/unpack for option C's state (see step 3).

## What to build

### 1. `grns_edw_ops_c.h` -- warp-cooperative point ops

- A `WarpCtx` (or template params) carrying: the regime's engine `P`, the warp
  index g, warp count t, this thread's channel slice, and a pointer to the
  block's shared gather buffer. Lane = `threadIdx.x & 31` = curve.
- `grns_round_mul<E>(ctx, out[], a[], b[], count)`: steps 1-4 of §12.2 for a
  batch of up to 4 independent products. It does the channel-local products,
  the shared-memory xi gather + `__syncthreads`, the uniform-matrix first
  extension (with `ur`/`alpha'`), then the second extension + `__syncthreads`.
  Each thread keeps only its channel slice of each operand/result in registers.
- Channel-local `add`/`sub` (no barrier): the same `grns_*_addmod`/`submod`
  arithmetic restricted to this thread's channels.
- `edw_dbl_c`, `edw_add_c`, `edw_cache_c`, `edw_identity_c`, `edw_table_c`,
  `edw_chain_c`: the §12.3 round structure (dbl/add each = 2 rounds = 4
  barriers). Mirror `grns_edw_ops.h` exactly otherwise, including when T is
  produced and the table/chain loop shape.
- **Host-compilable** (`GRNS_HD`, with t = 1 and the 32 lanes walked
  sequentially when not under `__CUDACC__`), so the WSL test runs it as a
  reference without a GPU.
- Keep the bounds comments; re-derive for the warp split (same values, the
  MACs are just partitioned).

### 2. `grns_gpu.cu` -- kernels and an `ecmc` mode

- `k_edwc_table<E>` / `k_edwc_chain<E>`: block = 32 curves, t warps
  (`blockDim = 32 * t`). Shared memory sized for the 4-wide round gather at the
  config's K (see §12.2/12.3). One block's 32 curves share the point ops; the
  grid is `nblocks = L / 32`.
- Choose t per config: small t | nB; Yao t = n. Template or switch on t.
- An `ecmc` mode mirroring `do_ecm`: same `edw_make_pq` correctness setup
  (compare the first 8 curves **word for word** against the option-A
  `HostRunner`, then oracle + factor test), then timing at the same sizes as
  §11a so the two are directly comparable. Add `-c` or a distinct mode name;
  include it in `all`. Update the usage comment.

### 3. `EdwJob` channel-major state (in `grns_edw_drv.h`)

Option A stores value idx, word i of lane l at `buf[(idx*nw + i)*L + l]`.
Option C wants each block's 32 curves' channels grouped for coalesced,
warp-local access. Add `pack_c`/`unpack_c` (or a layout flag) that writes/reads
the block-major layout the kernel expects, **without** changing the option-A
path. The oracle/factor checks read back through `unpack_c` to plain integers.

## Done when

1. **WSL host build + test.** A new or extended host test compiles
   `grns_edw_ops_c.h` (t = 1) and checks the option-C ops bit-identical to the
   option-A `HostRunner` for small 512, Yao 1024, Yao 2048, over several
   chunks. GMP at `../../../gmp-install/wsl/6.2.1`; add a Makefile target.
2. **nvcc compile check** on Windows (no GPU here, compile only):
   ```
   cmd /c '"C:\Program Files (x86)\Microsoft Visual Studio\2019\Community\VC\Auxiliary\Build\vcvars64.bat" >nul && nvcc -arch=sm_80 -DGRNS_Y_MAXS=40 -Xptxas -v -I C:\projects\factoring\gmp-install\mingw\6.2.1\include -c grns_gpu.cu -o %TEMP%\chk.obj'
   ```
   Report the per-kernel register/stack/shared from `-Xptxas -v` for
   `k_edwc_*`; the point of option C is registers (target ~128-200/thread) and
   low stack (option A's Yao kernels used 12.5 KB -- option C should be far
   less). The `vswhere` warning is harmless.
3. Fill in §12 subsections of the plan with what landed (and any t/register
   findings). Don't commit; report back. A GPU run comes after, so also note in
   §12 what `./grns_gpu ecmc` should print and how to compare with §11a.

## Notes

- Match option A's commit style; attribution line for commits is handled by the
  session that commits, not this one.
- If register pressure forces it, park T or the cached-table operand in shared
  memory (§12.6) and say so.
- The 2048-bit Yao config (n=6, s=11) is the one to make fast; it is option A's
  worst case and the clearest demonstration.
