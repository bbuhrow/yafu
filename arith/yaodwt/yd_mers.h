// Base-3 Fermat PRP test of 2^p - 1 on the folded DWT fast path, with
// Gerbicz-Li checking. Replaces the GMP Lucas-Lehmer loop in arith.c.
//
// This is a probable-prime test, not a proof: a PRP verdict says 2^p - 1 is a
// base-3 Fermat probable prime. That is the trade Prime95 made when it
// retired LL as its primary test, and it is what buys the Gerbicz check,
// which LL has no equivalent of.
#ifndef YD_MERS_H
#define YD_MERS_H

#include <stdint.h>

// Largest exponent the engine can configure (8 channels, 17.5 bits a digit,
// longest transform the radix ladder builds).
#define YD_MERS_MAX 150000000

// Hard floor for the fast engines: below this the Lucas-Lehmer loop is both
// cheapest and a proof rather than a PRP, so it is worth keeping. Above it,
// mersenne_prp_engine decides between the Yao kernel and the DWT.
#define MERSENNE_PRP_MIN_EXP 4000

// 1 = probable prime, 0 = composite, -1 = could not run (exponent out of
// range, no admissible channel set, or this build has no AVX-512). vflag:
// 0 silent, 1 summary line, 2 progress. L and M are the Gerbicz block and
// check intervals; pass 0 for the defaults. A -1 return is a signal to fall
// back, not a failure of the test.
int mersenne_prp_dwt(uint32_t p, int vflag, int L, int M);

// Microseconds per squaring at this exponent, -1 if the engine declines.
double mersenne_prp_dwt_time(uint32_t p, int steps);

// Squares the base a few times against mpz_powm: a build check.
int mersenne_prp_dwt_selftest(uint32_t p, int steps);

// 1 if the DWT engine is expected to beat GMP's square-and-fold at this
// exponent, from a measured cost model of both. The crossover is a sawtooth,
// not a single threshold, because the admissible transform lengths form a
// coarse grid.
int mersenne_prp_dwt_wins(uint32_t p);

// What the selector would choose for this exponent, for tuning and for
// crossover measurement. Returns 0 on success.
int mersenne_prp_dwt_params(uint32_t p, int *w, int *T, int *r0, double *bits_digit);

// The one-number Yao RNS kernel (arith/rns), which owns the band between the
// Lucas-Lehmer loop and the DWT -- see REVIEW.md section 9.
int mersenne_prp_yao1(uint32_t p, int vflag, int L, int M);
int mersenne_prp_yao1_selftest(uint32_t p, int steps);
double mersenne_prp_yao1_time(uint32_t p, int steps);

// Which engine is cheapest at this exponent: 0 none (the caller's own
// Lucas-Lehmer loop wins, or nothing applies), 1 the one-number Yao kernel,
// 2 the DWT.  mersenne_prp_fast runs whichever that is: 1 PRP, 0 composite,
// -1 declined, in which case fall back.
int mersenne_prp_engine(uint32_t p);
int mersenne_prp_fast(uint32_t p, int vflag);

// Predicted microseconds a squaring for whichever engine mersenne_prp_fast
// would run, or for the caller's Lucas-Lehmer loop when neither wins. This is
// the cost model, not a measurement. Callers use it to budget work that could
// make the test unnecessary -- trial factoring weighs its cost against this.
double mersenne_prp_sq_us(uint32_t p);

#endif
