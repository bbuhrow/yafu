/*
 * Vectorized Pollard-Brent rho (factor/vecrho.c): 8 polynomials
 * x^2 + c_l, one per SIMD lane, all modulo the same n, run in lock step on
 * the vector Montgomery arithmetic in arith/vecmont.
 */
#ifndef VECRHO_H
#define VECRHO_H

#include "gmp.h"
#include <stdint.h>

#define VECRHO_LANES 8
#define VECRHO_MAXFACT 64

typedef struct
{
    int nfactors;
    mpz_t factor[VECRHO_MAXFACT];  // factors pulled out of n, in order found
    int lane[VECRHO_MAXFACT];      // lane (polynomial index) that found it
    uint32_t gcds;                 // gcd blocks run (the "iterations" count)
    uint64_t steps;                // x -> x^2+c steps run per lane
    int dead_lanes;                // lanes whose cycle closed mod n (g == n)
} vecrho_result_t;

void vecrho_result_init(vecrho_result_t *res);
void vecrho_result_clear(vecrho_result_t *res);

// Run Brent's rho on n with the 8 polynomials x^2 + c[l], at most imax gcd
// blocks (same meaning as yafu's rho_obj.iterations / mbrent's imax).
// n must be odd and > 1.  Each factor found is divided out of n and the
// 8 lanes continue on the cofactor (states reduced mod the new n), until
// the cofactor is 1 or a probable prime or the budget runs out.  On return
// n holds the unfactored cofactor (1 if fully split).  Returns the number
// of factors found.  maxfactors > 0 stops after that many factors.
// Returns -1 if vector arithmetic is unavailable (no AVX2 / AVX-512 build).
int vecrho_brent(mpz_t n, const uint32_t c[VECRHO_LANES], uint32_t imax,
    int maxfactors, vecrho_result_t *res);

#endif
