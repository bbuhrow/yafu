/*
 * Host-side (GMP) pieces of the GPU Edwards ECM stage 1: curve construction,
 * the stage-1 scalar in chunks, wNAF recoding, an independent affine oracle
 * and the stage-2 hand-off.  Follows factor/avx-ecm/avxecm_edwards.c and
 * avxecm.c (edw_family4, vec_build_one_curve_edwards) so GPU and CPU stage 1
 * compute the same points.  See docs/gpu_ecm_rns_plan.md (Phase 3).
 *
 * Curves: a = -1 twisted Edwards -x^2 + y^2 = 1 + d x^2 y^2, d = -e^4, from
 * family (iv) of Gelin-Kleinjung-Lenstra (16 | #E), parameter m >= 2.
 */

#ifndef GRNS_EDW_H
#define GRNS_EDW_H

#include <stdint.h>
#include <stdio.h>
#include <gmp.h>

#ifdef __cplusplus
extern "C" {
#endif

#define GRNS_EDW_W_MIN      4
#define GRNS_EDW_TAB_COST   1.1     // table point cost in chain additions

// The family (iv) curve for parameter m: point (x, y), d, and (A+2)/4 of the
// Montgomery image.  Returns 1, or 0 with g = gcd(denominator, n) when an
// inversion fails (g may be 1 or n).
int grns_edw_family4(mpz_t x, mpz_t y, mpz_t d, mpz_t a24, uint64_t m, mpz_t n, mpz_t g);

// One lane's starting point as yafu builds it: extended (x : y : 1 : xy)
// and 2d.  If a denominator shares a proper factor g with n the lane becomes
// (g : 1 + g : 1 : g(1+g)), d2 = 0, a24 = 1 (the identity mod g's primes),
// as avxecm.c does; values 0 mod n move on to m + 1.  Returns the m used;
// *factor = 1 and g in fg when a proper factor turned up.
uint64_t grns_edw_curve(mpz_t X, mpz_t Y, mpz_t Z, mpz_t T, mpz_t d2, mpz_t a24,
    uint64_t m, mpz_t n, int *factor, mpz_t fg);

// The stage-1 scalar as yafu's Edwards stage 1 builds it: the largest power
// q^e < b1 of every prime q < b1, multiplied into chunks of about chunkbits
// bits.  Returns the number of chunks (*chunks: caller frees with
// grns_edw_chunks_free).
int grns_edw_chunks(mpz_t **chunks, uint64_t b1, int chunkbits);
void grns_edw_chunks_free(mpz_t *chunks, int nchunks);

// width-w NAF of k (digits in {0, +-1, +-3, ..., +-(2^(w-1) - 1)}); returns
// the index of the top digit.  len >= bits(k) + 1.
int grns_edw_wnaf(int16_t *dig, int len, mpz_t k, int w);

// window width with the fewest additions for this chunk (<= wmax)
int grns_edw_choose_w(mpz_t k, int wmax);

// Independent check: [k](x, y) in affine coordinates with the unified
// addition (one inversion per step).  Returns 1, or 0 with g set when an
// inversion fails.
int grns_edw_oracle(mpz_t xo, mpz_t yo, mpz_t x, mpz_t y, mpz_t d, mpz_t k, mpz_t n, mpz_t g);

// Affine odd multiples (2j+1)(x, y), j < ntab, into xs[j], ys[j] (one inversion pair per
// addition).  Returns 0 with g set when an inversion fails.
int grns_edw_affine_table(mpz_t *xs, mpz_t *ys, int ntab, mpz_t x, mpz_t y, mpz_t d, mpz_t n,
    mpz_t g);

// A save_b1 line for GMP-ECM / yafu stage 2 from the Edwards (Y : Z) of a
// lane (plain residues, not Montgomery form): the Montgomery image
// X = Z + Y, Z = Z - Y on A = 4 a24 - 2.
void grns_edw_save_line(FILE *f, mpz_t a24, uint64_t b1, mpz_t n, mpz_t Y, mpz_t Z);

#ifdef __cplusplus
}
#endif

#endif
