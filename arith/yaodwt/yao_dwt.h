/*
 * yao_dwt: products modulo 2^w - d_ch for 16 Yao channels at once, by an
 * irrational-base discrete weighted transform (Crandall-Fagin, Percival):
 * a double-precision complex FFT of length N with the reduction mod
 * 2^w - d implicit in the cyclic convolution (no zero padding, no fold).
 *
 * Representation of a channel value X (mod 2^w - d): N balanced digits,
 *   X = sum_k x_k 2^(e_k),  e_k = ceil(w k / N),  |x_k| <= 2^(b_k - 1)
 * (b_k = e_(k+1) - e_k in {floor(w/N), ceil(w/N)}), as doubles.  Since d
 * enters a - b = 2^w - d with exponent 1, Percival's mixed radix (3.5)
 * is plain binary: only the weights a_k = 2^(e_k - wk/N) d^(k/N) are
 * irrational.
 *
 * Layout: 16 real channels in 8 complex lanes, channel 2L + h in lane L,
 * real part (h = 0) or imaginary part (h = 1); digit k of the set at
 * re[k*8 + L], im[k*8 + L].  Two real channels share one complex
 * transform; the pointwise step separates them through conjugate
 * symmetry, so each FFT carries 16 real products.
 *
 * Frequency domain is bit-reversed (DIF forward, DIT inverse).
 */
#ifndef YAO_DWT_H
#define YAO_DWT_H

#include <stdint.h>
#include <gmp.h>

#define YD_LANES 8
#define YD_NCH   16
#define YD_WT    5        // weight tables: 2^YD_WT low entries
#define YD_BLK   256      // stages of length <= this run block-wise (L1)

typedef struct
{
    int w, N, logN;         // logN = -1 unless N is a power of 2
    int r0, m, logm;        // N = r0 * m, r0 in {1, 3, 5}, m = 2^logm
    uint32_t d[YD_NCH];
    int *e;                 // [N + 1] digit exponents
    double *pw, *ipw;       // [N] 2^b_k, 2^-b_k
    double *ws, *iws;       // [N] 2^(e_k - wk/N), 1 / (4 N 2^(e_k - wk/N))
    double *dhr, *dhi, *dlr, *dli;      // d^(k/N), k = hi 2^YD_WT + lo, hi / lo
    double *idhr, *idhi, *idlr, *idli;  //   tables per lane (re / im), inverses
    double *twr, *twi;      // [N / 2] e^(-2 pi i j / N)
    uint32_t *part;         // [N] bit-reversed position of frequency -f
    double dre[8], dim[8];  // d per lane, re / im channels
} yd_ctx_t;

typedef struct
{
    double *re, *im;        // N * 8 each, 64-byte aligned
} yd_vec_t;

yd_ctx_t *yd_init(int w, int logN, const uint32_t *d);
// any N = r0 2^k, r0 in {1, 3, 5}, 2^k >= 4; NULL otherwise
yd_ctx_t *yd_init_n(int w, int N, const uint32_t *d);
void yd_free(yd_ctx_t *c);
yd_vec_t yd_alloc(yd_ctx_t *c);
void yd_vfree(yd_vec_t v);
void yd_copy(yd_ctx_t *c, yd_vec_t dst, yd_vec_t src);

// test conversions (scalar, GMP)
void yd_set(yd_ctx_t *c, yd_vec_t v, int ch, mpz_t X);   // any X >= 0
void yd_get(yd_ctx_t *c, mpz_t X, yd_vec_t v, int ch);   // X in [0, 2^w - d)

// weighted forward transform of digits (into t; t may be v)
void yd_fwd(yd_ctx_t *c, yd_vec_t t, yd_vec_t v);
// z = digits of a * b, from transforms ta, tb (tb may be ta: square);
// ta is overwritten.  Returns the max rounding error |t - round(t)|.
double yd_pmul_inv(yd_ctx_t *c, yd_vec_t z, yd_vec_t ta, yd_vec_t tb);

// convenience: z = x * y, z = x^2, z = x * (pre-transformed constant tk)
double yd_mul(yd_ctx_t *c, yd_vec_t z, yd_vec_t x, yd_vec_t y, yd_vec_t s1, yd_vec_t s2);
double yd_sqr(yd_ctx_t *c, yd_vec_t z, yd_vec_t x, yd_vec_t s1);
double yd_mulk(yd_ctx_t *c, yd_vec_t z, yd_vec_t x, yd_vec_t tk, yd_vec_t s1);

// exact integer digits (|x_k| < 2^51) -> balanced digits mod 2^w - dv[lane]
void yd_carry(const yd_ctx_t *c, double *x, const double *dv);
// value mod 2^52 of the channel in array x (re or im), lane
uint64_t yd_low52(const yd_ctx_t *c, const double *x, int lane);

#endif
