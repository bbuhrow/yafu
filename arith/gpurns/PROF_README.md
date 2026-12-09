# Option-C kernel profiling package

One script builds everything, runs the measurements and packs the results into
a single `prof_out_<date>.tar.gz` to send back. Steps that the machine
cannot do (no Nsight Compute, no counter permission) are skipped and noted in
`run_log.txt`; the rest still runs.

## Run

Linux / WSL2 (CUDA toolkit + GMP), from this folder:

    chmod +x prof_run.sh
    ./prof_run.sh 80 /path/to/gmp          # SM (80 = A100), GMP_PREFIX (omit for system GMP)

Windows (x64 Native Tools prompt, MPIR as for `build_gpu.bat`):

    prof_run.bat 80 C:\deps\mpir\lib\x64\Release

Optional settings (environment variables): `BANDS="512 1024 2048"`, `B1=50000`,
`DEV=0`, `NCU=/path/to/ncu` (`NCU=none` skips it), `NCU_SET=full`, `SKIP=6`.

Time: the two builds take as long as the usual `make gpu`, and run in parallel.
The timed runs take seconds. With `--set full`, each ncu run replays one kernel
launch about 40 times, so expect a few minutes per band.

## Nsight Compute permission

GPU performance counters are admin-only by default. If `run_log.txt` reports
`ERR_NVGPUCTRPERM`, either rerun with `sudo` (Linux), or allow counter access
for all users: on Linux the `NVreg_RestrictProfilingToAdminUsers=0` module
option, on Windows the NVIDIA Control Panel's "Developer > Manage GPU
Performance Counters". The rest of the package is still useful without ncu.

## What is measured

* `time_<band>.txt`: the normal build, `grns_gpu prof <band> -b1 50000`: one
  wave of curves on a random N of that size (fixed seed), chain and table
  time, registers / stack / shared memory / blocks per SM.
* `phase_<band>.txt`: the same run with `-DGRNS_PROF=1` (`grns_gpu_prof`).
  `clock64()` timers split the chain kernel's warp time into the three compute
  phases of a `mul()` round, the two `__syncthreads`, and everything outside
  `mul()`, and give the achieved MAC rate. The timers perturb the code a
  little, so the absolute time comes from `time_<band>.txt`.
* `ncu_<band>.*`: one `k_edwc_chain` launch (after `SKIP` warm-up launches):
  the `.ncu-rep` report and text/CSV exports (details, raw metrics, and per-SASS
  stall samples where the ncu version supports that).
* `build_*.txt`: ptxas resource usage for every kernel; `grns_gpu.sass.gz`:
  the SASS, for counting instructions between barriers; `env.txt`: card
  specs (name, compute capability, memory, clocks, power limit) and the CUDA
  release; no host name or other system details.

New in the program for this: the `prof` mode (`grns_gpu prof <bits> [-b1 B1]
[-c curves] [-m0 sigma0]`), the `gpu_prof` make target (also `build_gpu.bat
<sm> <mpir> prof`) and the `NVXFLAGS` make variable for extra nvcc flags.
