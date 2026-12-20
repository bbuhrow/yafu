/*
 * yao_dwt_mod: Yao RNS Montgomery multiplication mod a generic odd N, with
 * every channel product done by yao_dwt (weighted FFT mod 2^w - d) and the
 * base extensions done directly on the DWT digits.
 *
 * One number = one yd_vec_t (n = 8 channels per base): B channel i in the
 * real lane i (|X|_{b_i}), C channel j in the imaginary lane j
 * (|X C_j^-1|_{c_j}, pre-scaled as in rns_yao.h), plus r = X mod 2^52.
 * Channel values are balanced digits (signed representatives).
 *
 * Mulmod, per call (all 8 lanes at once):
 *   1  DWT  x_i y_i (re) and x'_j y'_j (im)                 16 products
 *   2  DWT  * f1_i (re) -> xi_i,  * g1_j (im) -> A_j         16 products
 *   3  ext  Q_j = sum_i xi_i |B_i|_{c_j} + k M_B   (digit MACs, re -> im)
 *   4  DWT  Q_j * g2_j (im)                                    8 products
 *   5       xi'_j = A_j + Q_j g2_j;  alpha' from the r channel
 *   6  ext  U_i = sum_j xi'_j |C_j|_{b_i} + alpha' |-M_C|_{b_i} (im -> re)
 * Balanced digits make xi_i signed, so the Montgomery quotient gets the
 * offset k M_B (k = n/2 + 1), which keeps Z >= 0, and alpha' is signed.
 * The 52-bit extension constants are split in 30-bit halves so every
 * digit sum is exact in doubles.
 */
#ifndef YAO_DWT_MOD_H
#define YAO_DWT_MOD_H

#include "yao_dwt.h"
#include "rns_yao.h"

typedef struct { yd_vec_t v; uint64_t r; } ydm_num_t;        // a number
typedef struct { yd_vec_t t; uint64_t r; } ydm_pre_t;        // pre-transformed

typedef struct
{
    rnsy_fixed_t *fx;
    mpz_t modulus, MBmodN, MBinvmodN;
    yd_ctx_t *c;
    int n, koff;
    double bits;                    // digit width used
    yd_vec_t K12t, K3t;             // transforms of (f1 | g1) and (0 | g2)
    yd_vec_t MBk, nMC;              // digits of k M_B mod c_j (im), |-M_C|_{b_i} (re)
    double *e1lo, *e1hi;            // [8 inputs][8 lanes] first extension
    double *e2lo, *e2hi;            //   and second (sign folded in)
    uint64_t BrN[8], Cr[8], MBinv_r, MCinv_r, kN_r;
    yd_vec_t s1, s2, P, Q, B;       // scratch
    double *S0, *S1;
    int amin, amax;                 // alpha' seen
    long abad;                      // alpha' out of range (corrupted input)
} ydm_ctx_t;

// bmax: digit width limit (0: default per length); NULL if setup fails
ydm_ctx_t *ydm_init(mpz_t N, double bmax);
void ydm_free(ydm_ctx_t *m);
ydm_num_t ydm_alloc(ydm_ctx_t *m);
void ydm_nfree(ydm_num_t x);
void ydm_copy(ydm_ctx_t *m, ydm_num_t *dst, const ydm_num_t *src);

// a (any integer) <-> Montgomery form (direct CRT conversion)
void ydm_to_monty(ydm_ctx_t *m, ydm_num_t *x, mpz_t a);
void ydm_from_monty(ydm_ctx_t *m, mpz_t a, const ydm_num_t *x);
void ydm_pre(ydm_ctx_t *m, ydm_pre_t *p, const ydm_num_t *x);   // p->t allocated by caller

// z = x * y * M_B^-1 (Montgomery); z may alias x.  Returns max roundoff.
double ydm_sqr(ydm_ctx_t *m, ydm_num_t *z, const ydm_num_t *x);
double ydm_mul(ydm_ctx_t *m, ydm_num_t *z, const ydm_num_t *x, const ydm_num_t *y);
double ydm_mulp(ydm_ctx_t *m, ydm_num_t *z, const ydm_num_t *x, const ydm_pre_t *y);

// x = k x (k small, no reduction: the bound grows by k; Yao inputs allow
// up to RNS_HEADROOM k N, so follow it with a mulmod)
void ydm_mul_small(ydm_ctx_t *m, ydm_num_t *x, uint32_t k);

#endif
