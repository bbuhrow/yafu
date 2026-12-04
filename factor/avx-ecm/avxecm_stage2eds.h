/*
 * ========== Note: created by Claude with prompting by bbuhrow ==========
 *
 * AVX-ECM stage 2, EDS continuation (avxecm_stage2eds.c): elliptic
 * divisibility sequences and shifts of evaluation values.
 * Design: docs/avxecm_stage2_eds_design.md.  The default continuation;
 * -avxecm_fft selects the FFT one (avxecm_stage2fft.c).
 */

#ifndef AVXECM_STAGE2EDS_H
#define AVXECM_STAGE2EDS_H

#include <stdint.h>
#include <gmp.h>

typedef struct avxecm_s2eds_s avxecm_s2eds_t;

// Shared setup for one run: N = the arithmetic modulus (the backend's
// mdata->n), stage 2 range (B1, B2], per-thread memory limit in MB.  Picks
// D and the transform length; the covered B2 (>= B2) is avxecm_s2eds_B2().
// NULL if the EDS stage 2 is unavailable (no vector kernels, B2 <= B1, or
// nothing fits the memory limit).
// auto_b2: ignore B2 and choose D, l and B2 for the least predicted time
// per factor within the memory limit, by the FFT continuation's criterion
// (avxecm_stage2fft.h; no Brent-Suyama here).  edw_stage1: stage 1 is the
// Edwards stage 1 (its predicted cost per unit of B1 is lower).
avxecm_s2eds_t *avxecm_s2eds_setup(mpz_t N, uint64_t B1, uint64_t B2,
    int threads, double mem_mb, int auto_b2, int edw_stage1, int verbose);
uint64_t avxecm_s2eds_B2(avxecm_s2eds_t *s);
// what avxecm_s2eds_setup would choose for an nbits-bit modulus, without
// building it: 0 if unavailable, else 1 with the covered B2
int avxecm_s2eds_plan(uint32_t nbits, uint64_t B1, uint64_t B2, int threads,
    double mem_mb, int auto_b2, int edw_stage1, uint64_t *B2out);
void avxecm_s2eds_free(avxecm_s2eds_t *s);

#endif
