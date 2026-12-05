/*
 * AVX-ECM stage 2, FFT continuation (avxecm_stage2fft.c).
 * Design: arith/avxecm_stage2_fft_design.md.
 */

#ifndef AVXECM_STAGE2FFT_H
#define AVXECM_STAGE2FFT_H

#include <stdint.h>
#include <gmp.h>

typedef struct avxecm_s2fft_s avxecm_s2fft_t;

#define AVXECM_BS_AUTO      64      // choose the Brent-Suyama polynomial
#define AVXECM_BS_DEFAULT   65      // option not given: AVXECM_BS_AUTO with
                                    // the automatic B2, else off

// Shared setup for one run: N = the arithmetic modulus (the backend's
// mdata->n), stage 2 range (B1, B2], per-thread memory limit in MB.
// Picks dF, D and the block count; the covered B2 (>= B2) is
// avxecm_s2fft_B2().  NULL if the FFT stage 2 is unavailable (no vector
// kernels, B2 <= B1, or B1 too small for the smallest D).
// auto_b2: ignore B2 and choose the most efficient one for the memory
// limit (design doc section 11.3: the least predicted time per factor at
// the factor size B1 is usually chosen for).  bs: Brent-Suyama polynomial
// (0 off, S > 1 x^S, S < -1 Dickson D_|S|(x, -1); design doc section 14;
// AVXECM_BS_AUTO: the least predicted time per factor among plain, D_3,
// D_6 and D_12).  edw_stage1: stage 1 is the Edwards stage 1 (curve type 2),
// which is cheaper per unit of B1 than PRAC (the automatic B2 balances
// against the predicted stage-1 time).
avxecm_s2fft_t *avxecm_s2fft_setup(mpz_t N, uint64_t B1, uint64_t B2,
    int threads, double mem_mb, int auto_b2, int bs, int edw_stage1, int verbose);
uint64_t avxecm_s2fft_B2(avxecm_s2fft_t *s);
// the covered B2, Brent-Suyama polynomial and stage 2 pairs (baby roots x
// giant steps) of a setup, for the ECM probability model (ecm_prob.h)
void avxecm_s2fft_info(avxecm_s2fft_t *s, uint64_t *B2, int *bs, double *pairs);
// what avxecm_s2fft_setup would choose for an nbits-bit modulus, without
// building it (bs may be AVXECM_BS_DEFAULT, resolved as setup's caller
// does): returns 0 if the FFT stage 2 is unavailable, else 1 with the
// covered B2, the polynomial and the pairs
int avxecm_s2fft_plan(uint32_t nbits, uint64_t B1, uint64_t B2, int threads,
    double mem_mb, int auto_b2, int bs, int edw_stage1,
    uint64_t *B2out, int *bsout, double *pairs);
void avxecm_s2fft_free(avxecm_s2fft_t *s);

// ---- curve-agnostic parameter choice, shared with the P+1/P-1 FFT stage 2
// (avxppm1_stage2fft.c) ----
// The plain (no Brent-Suyama) stage-2 parameters for a modulus of n words:
// D, dF = 2^t, the baby set S1, the giant-step base j0 and block count, the
// covered B2 and the tree/memory configuration.  These depend on the curve
// only through the cost model (which this wrapper does not expose); the
// geometry is identical for ECM, P+1 and P-1.
typedef struct
{
    int n;                  // words per coefficient (vp_ctx n)
    int t, kstride, lean;   // dF = 2^t; tree levels kept every kstride; lean
    uint32_t D, dF, nbaby, chunk;
    uint32_t *baby;         // nbaby entries, the k in S1 (malloc; caller frees)
    uint64_t j0, B1, B2;    // giant steps j0 .. j0 + blocks*dF - 1; covered B2
    uint32_t blocks;
    double mem, ctxmem;     // predicted bytes per thread / shared
} avxecm_s2fft_params_t;

// Choose the plain stage-2 parameters (bs = 0).  auto_b2: pick B2 for the
// memory limit (else cover the requested B2).  Returns 1 on success (and
// fills *out, with out->baby allocated), 0 if unavailable (no kernels,
// B2 <= B1, B1 too small, or nothing fits the memory limit).
int avxecm_s2fft_choose(mpz_t N, uint64_t B1, uint64_t B2, int threads,
    double mem_mb, int auto_b2, avxecm_s2fft_params_t *out);
void avxecm_s2fft_params_free(avxecm_s2fft_params_t *out);

// the automatic-B2 model, shared with the EDS continuation: predicted
// stage 1 template mulmods per unit of B1, the factor size B1 is usually
// chosen for, and P(B1, B2) without Brent-Suyama for a factor of that size
double avxecm_s2_c1(int edw_stage1);
double avxecm_s2_target_digits(double B1);
double avxecm_s2_prob(double digits, double B1, double B2);

#endif
