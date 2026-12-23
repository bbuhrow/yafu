# GPU Edwards ECM experiment history

This record covers the two December 8 RNS packages and four subsequent A100
packages. Each entry links to the returned measurements and records the
configuration changes, correctness outcomes, and follow-up that was actually
shipped. Counts are variant and operand-size cases. A case may have several
timed repetitions.

The earlier [Phase 3 log](../arith/gpurns/phase3_output.txt) and
[Phase 4 log](../arith/gpurns/phase4_output.txt) each report zero correctness
failures. The [RNS design notes](gpu_ecm_rns_plan.md) describe those phases.

## December 8, first RNS package

The package compared the baseline with three-product batching, coefficient
placement, launch bounds, product-round width, and variants of word handling,
addition, subtraction, and folding. All 36 reported cases passed. The run
shared the GPU with another job. The second package kept several of these
controls and added column scanning and specialized squaring.
[Returned summary](../arith/gpurns/exp_out_20261208_2124/summary.txt)

## December 8, second RNS package

The package tested column scanning in base extension and a specialized square,
separately and together. It repeated coefficient-placement and launch-bound
comparisons, including combined variants. All 36 cases passed. The next
returned package introduced an integer Montgomery comparison alongside RNS.
[Returned summary](../arith/gpurns/exp_out_20261208_2225/summary.txt)

## December 10, Run 1

The first Montgomery package tested threads per curve, warps per block, PTX
versus portable rows, dual accumulators, specialized squaring, and unrolling.
It included RNS reference cases. All 49 cases passed. Run 2 followed with
explicit resident-block limits, outlined multiplication, partially rolled
loops, and an FP64 Montgomery implementation.
[Returned summary](../arith/gpurns/exp_out_20261210_0800/summary.txt) ·
[CIOS design notes](gpu_ecm_cios_plan.md)

## December 11, Run 2

The package varied block size and residency, compared inline and out-of-line
products, and tested multiplier loop widths and thread mappings. There were
67 passing cases and 19 entries marked failed. All 19 were FP64 entries whose
binary fell through to RNS dispatch. The argument parser consumed `-dpf` as
a compact `-d` device argument, so none of those entries evaluated FP64.
Run 3 fixed dispatch and added product interleaving, rolled dual accumulators,
and a six-spare-bit lazy arithmetic experiment.
[Returned summary](../arith/gpurns/exp_out_20261211_1103/summary.txt) ·
[Representative dispatch log](../arith/gpurns/exp_out_20261211_1103/run_dpf_254.txt)

## December 15, Run 3

The package varied product interleaving and multiplier loop widths, tested
single-thread-per-curve variants at additional sizes, added exact-width controls
and lazy arithmetic cases, and reran FP64. All 74 cases passed, including the
FP64 correctness checks.

The summary paired chain-kernel registers with the table-kernel stack size
because its stack expression matched the last stack field on the line. The two
stack values differed in 50 cases. The corrected CSV was regenerated from the
per-case logs and includes separate resource fields and median timings.

Run 4 extended the size coverage through 2048 bits, added tests of earlier FP64
loop rolling and two resident waves, and introduced two Yao changes. One used
FP64 for ordinary channel products and one accumulated integer dot products
independently before merging carries. Run 4 also corrected stack reporting and
added compile-only mode.
[Returned summary](../arith/gpurns/exp_out_20261215_083407_gpu0_99290/summary.txt) ·
[Corrected CSV](../arith/gpurns/exp_out_20261215_083407_gpu0_99290/chain_results.csv)

## December 16, Run 4

The package covered 84 cases across 21 variants. It included wide integer and
FP64 Montgomery cases, additional dual-accumulator configurations, lazy
arithmetic, and four matched Yao variants covering the baseline, each of the
two changes individually, and both together. The WSL study records static
compiler output separately from the returned GPU measurements.

All 19 builds succeeded. Of the 84 cases, 79 passed correctness and completed
all three timed repetitions. Five cases have no timing result.

| Cases | Recorded outcome |
| --- | --- |
| `wave2` at 766 and 768 bits, `big2` at 1022 and 1024 bits | The runner placed `-waves 2` before `prof`. The binary treated the flag as the mode and exited without running the correctness check or timing. |
| `fpwide` at 2048 bits | The correctness check passed. A later CUDA allocation failed before the first timing. The device banner reported 2.7 GB free. |

The CSV labels those five cases `FAILED` because the field tracks the whole
case. The raw logs distinguish a skipped check from a passed check followed
by an allocation failure. Across the 80 checks that ran, each reported two
successful affine-oracle comparisons, two no-verdict results, and zero
planted-factor disagreements. The chain and table resource fields matched
all 237 completed repetitions. All 91 spill entries matched the build logs.
[Returned summary](../arith/gpurns/exp_out_20261216_085444_gpu0_1869108/summary.txt) ·
[Results CSV](../arith/gpurns/exp_out_20261216_085444_gpu0_1869108/chain_results.csv) ·
[Offline study](../arith/gpurns/offline_run4.csv)

## December 23, the gmp-ecm yardstick

The handoff's open question 3 asked for a CGBN comparison. The returned run is
from [gchilders' gmp-ecm fork](../arith/gpurns/gchilders_gpu_750b.txt), not the
CGBN build, on the same A100: a 750-bit input at B1=1000000, 27648 curves,
Step 1 in 88307 ms of GPU time, 313 curves per second.

It reaches the same mapping this code reaches. Its selected kernel is TPI 1 at
L=24 with 27648 curves, 255 registers and 216 blocks of 128 threads, which is
two blocks per SM of four warps each: eight resident warps, the same occupancy
as our one block of eight. The wave size is therefore not a batching policy on
either side but the number of curves that have to be in flight when one thread
owns a whole curve. The 6912 figure quoted for CGBN builds is a different
mapping, one curve per warp slot at full occupancy.

Its kernel selection also prints a full TPI sweep, which settles a question run
4 left open with a single data point. Per curve-bit at 768 bits: TPI 1 0.00220,
TPI 2 0.00264, TPI 4 0.00295, TPI 8 0.00368, and TPI 16 0.00853 at 1024 bits.
TPI is monotone, so there is nothing above 1 worth building, and no TPI cases
were added to run 5 beyond the one size where TPI 1 had never been timed.

On end-to-end throughput it is ahead. Per curve-bit it runs 0.00220 us against
our 0.00242 at 766 bits (run 4's best, 174.72 us/curve over a 72134-bit scalar),
about 10%, and it does that while walking the scalar bit by bit where the
Edwards wNAF needs fewer multiplies per bit. Its memory footprint is 10.6 MB for
the whole wave against our window table's 403 MB at the same size, so the wNAF
trades global-memory traffic for arithmetic. Whether that trade is still worth
making at w = 7 has never been measured; the window has been 7 in every package.

## December 23, consolidation for production

No new measurements. Run 4's per-size winners were moved into the code and the
build was reduced to one binary.

Until now the winning configuration was a property of a build, not of a size:
`GMONT_INTERLEAVE`, `GMONT_LOOP_K` and `GMONT_LAZY6` were whole-build macros, so
the 21 run-4 variants could not be combined. They are now `gm_tune<L>` in
[gmont.h](../arith/gpurns/gmont.h), read at the three sites in
[gmont_ops_c.h](../arith/gpurns/gmont_ops_c.h) that used the macros, each of
which already sat inside a template parameterized by the word count. The table
reproduces each run-4 winner exactly: two products in flight with 4, 8, 10 and 6
rows per trip at L = 8, 16, 20 and 24, and one product with 4 rows from L = 28
up. The old macros still override every entry at once, which is how run 5's
controls are built.

The committed defaults had matched no measured variant. They were TPI 2 above
L = 16, interleave 4, a rolled loop only from L = 24, no dual accumulator under
it, and L = 40, 48 and 64 compiled out, so `run` fell through to the RNS kernels
above 1024 bits. The case closest to those defaults, `tpi2` at 1022 bits, timed
421 us against 308. TPI is now 1 at every L, the rolled loop starts at L = 8 with
the dual accumulator, and all sizes through 2048 bits are compiled; `GMONT_LSEL`
still restricts a build to named sizes, and the wide ones are opt-out there.

`cios_cfg` now covers every compiled size and is documented as the production
path, with `-rns` and `-dpf` as references. Run 4 is unambiguous about both:
RNS Yao never won below 1536 bits and only tied at 1536 and 2048, and FP64 lost
everywhere it was measured, on a part with 1:2 FP64 where the consumer targets
are 1:32 or worse.

Two sizing bugs were fixed. The window cap was a hardcoded 1.5 GB in four copies
of the same loop, which is how run 4's 2048-bit FP64 case passed its correctness
check and then died in cudaMalloc on a device with 2.7 GB free; `window_cap` now
measures against what the device reports free and prints a line when it narrows
the window. In the runner, the per-case flags went before the mode word, and
`do_prof` only scans from the mode word on, so `-waves 2` became the mode itself
and the binary exited without running: that cost run 4 the four `wave2` and
`big2` cases, the only probe of whether more resident work helps. The runner now
records free device memory per case and warns below 8 GB.

Verified on the host only, since this machine has no nvcc: `gmont_test` passes
102 CIOS cases word-for-word against the reference across every L and both
final-subtraction modes, `grns_edwc_test` passes the Edwards point operations
that exercise the interleave grouping, and `grns_edw_test` and `grns_test` pass.
Register counts, spill and occupancy are unverified until run 5.

[Run 5 package](../arith/gpurns/EXP_README.md): 42 cases over 8 builds, against
run 4's 84 over 19. `prod` is the production binary at 20 sizes; `k12`, `k4`,
`il2`, `il1`, `lazy6`, `tpi64`, `wave2` and `rns` each change one axis at
matched sizes. It needs an idle GPU with at least 8 GB free -- run 4 shared the
device at up to 83% utilization with 2.7 GB free, which is why none of its
sub-10% comparisons could be used.
