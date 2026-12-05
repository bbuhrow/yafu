/*
 * Vectorized FFT stage 2 for the vectorized P+1/P-1 (avxppm1.c).
 * Plan: docs/avxppm1_stage2_fft_plan.md.
 *
 * Reuses the AVX-ECM FFT continuation's polynomial engine (arith/vecpoly,
 * avxecm_stage2fft.c layer (b)) with affine Lucas root generation instead
 * of x-only curve points.  One Lucas V-based root set per lane covers both
 * the P+1 and the P-1 side (plan section 11).
 */

#ifndef AVXPPM1_STAGE2FFT_H
#define AVXPPM1_STAGE2FFT_H

#include <stdint.h>
#include <gmp.h>
#include "../../arith/vecmont/vecmont.h"      // vec_monty_t, vec_bignum_t

typedef struct avxppm1_s2fft_s avxppm1_s2fft_t;

// Shared setup for one run: N the arithmetic modulus (mdata->n, odd),
// stage-2 range (B1, B2], per-thread memory limit in MB.  auto_b2: pick B2
// for the memory limit instead of covering the requested B2.  Returns NULL
// if unavailable (no vector kernels, B2 <= B1, B1 too small, or nothing
// fits the memory limit).
avxppm1_s2fft_t *avxppm1_s2fft_setup(mpz_t N, uint64_t B1, uint64_t B2,
    int threads, double mem_mb, int auto_b2, int verbose);
// the covered B2 (rounded up to whole blocks)
uint64_t avxppm1_s2fft_B2(avxppm1_s2fft_t *s);
// Stage 2 for the 8 lanes of one thread, from the stage-1 Lucas values vecV
// (Montgomery form wrt mdata).  For each lane res[l] gets the V-based
// product mod N; gcd(res[l], the input) is a candidate factor.  res is 8
// initialized mpz_t.  Returns 0.
int avxppm1_s2fft_run(avxppm1_s2fft_t *s, int tid, vec_monty_t *mdata,
    vec_bignum_t *vecV, mpz_t *res, int verbose);
void avxppm1_s2fft_free(avxppm1_s2fft_t *s);

#endif
