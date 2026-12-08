/*
 * GPU-oriented RNS Montgomery arithmetic: host setup, conversions and
 * checks.  The arithmetic itself is in grns_core.h (host + device).
 * See docs/gpu_ecm_rns_plan.md.
 *
 * This is the word-generic (wb <= 32 bit words) counterpart of arith/rns/
 * (52-bit IFMA words).  The algorithms are the same:
 *  - small regime (grns_s_*): Bajard two-base RNS Montgomery, single-word
 *    channels 2^wb - d, inexact first extension with Gandino's folded matrix,
 *    exact second extension through the redundant channel r = 2^wb.
 *  - Yao regime (grns_y_*): n + n channels of s words, moduli 2^(wb s) - d,
 *    extension constants prod (dc - db) of cB / cC words (multi-word when
 *    they exceed wb bits; the trailing-zero shift is used when it saves a word).
 *
 * Representation of an integer X (0 <= X < M_B): B channels |X|_{b_i}, C
 * channels |X C_j^{-1}|_{c_j}, r = X mod 2^wb.  Montgomery form of a is
 * a M_B mod N, any representative.  Bounds as arith/rns/rns.h: mulmod
 * outputs < k N, k = nB + 2 (small) or n + 2 (Yao); mulmod inputs may be up
 * to GRNS_HEADROOM k N; submod adds GRNS_SUBMULT k N.
 */

#ifndef GRNS_H
#define GRNS_H

#include <stdint.h>
#include <gmp.h>
#include "grns_core.h"

#define GRNS_HEADROOM   8
#define GRNS_SUBMULT    2

#ifdef __cplusplus
extern "C" {
#endif

// ---------------------------------------------------------------------------
// small regime
// ---------------------------------------------------------------------------

typedef struct
{
    int maxbits, wb;
    int nB, nC, nch, k;
    uint32_t *db, *dc, *b, *c;
    uint32_t *BtoC;         // [(nC+1) nB] |B_i|_{c_j}, row nC = |B_i|_r
    uint32_t *CtoB;         // [(nB+1) nC] |C_j|_{b_i}, row nB = |C_j|_r
    uint32_t *negMC;        // [nB]
    uint32_t *cmb;          // [nC] |C_j M_B^{-1}|_{c_j}
    uint32_t *Biinv, *Cjinv;
    uint32_t MBinv_r, MCinv_r;
    mpz_t MB, MC;
    mpz_t *Bi;
} grns_s_fixed_t;

typedef struct
{
    grns_s_fixed_t *fx;
    grns_s_t P;             // the parameter block grns_core.h uses
    mpz_t N, MBmodN, MBinvmodN;
    uint32_t *f1;           // [nB]
    uint32_t *BtoCN;        // [(nC+1) nB]
    uint32_t *subc;         // [nch]
    uint32_t *one;          // [nch] Montgomery 1
} grns_s_ctx_t;

// NULL if more than GRNS_S_MAXK channels per base would be needed
grns_s_fixed_t *grns_s_fixed_init(int maxbits, int wb);
void grns_s_fixed_free(grns_s_fixed_t *fx);
grns_s_ctx_t *grns_s_ctx_init(grns_s_fixed_t *fx, mpz_t N);    // NULL if gcd(N, M_B M_C) != 1
void grns_s_ctx_free(grns_s_ctx_t *ctx);

// single numbers (st = 1), uint32_t[nch]
void grns_s_from_int(grns_s_ctx_t *ctx, uint32_t *x, mpz_t X);  // 0 <= X < M_B
void grns_s_to_int(grns_s_ctx_t *ctx, mpz_t X, const uint32_t *x);
void grns_s_to_monty(grns_s_ctx_t *ctx, uint32_t *x, mpz_t a);
void grns_s_from_monty(grns_s_ctx_t *ctx, mpz_t a, const uint32_t *x);
// 0 if x is a valid representation of some X < bm*N (all words < 2^wb, C
// and r channels consistent with the B channels), else a nonzero code:
// 1 word range, 2 bound, 4 C channel, 8 r channel
int grns_s_check(grns_s_ctx_t *ctx, const uint32_t *x, int bm);

// ---------------------------------------------------------------------------
// Yao regime
// ---------------------------------------------------------------------------

#define GRNS_YN GRNS_Y_MAXN

typedef struct
{
    int maxbits, wb;
    int n, s, w, k;
    int nwords, rword;      // 2 n s + 1, 2 n s
    int cB, cC, kw, cneg, shifted;
    int vB, vC;             // max bits of the unshifted constants
    int vBt, vCt;           // max bits of the stored constants
    uint32_t db[GRNS_YN], dc[GRNS_YN];
    uint32_t zB[GRNS_YN], zC[GRNS_YN];
    uint32_t *Bt, *Ct;      // see grns_y_t
    uint32_t *negMC, *Kb;
    uint32_t Br[GRNS_YN], Cr[GRNS_YN];
    uint32_t MBinv_r, MCinv_r;
    mpz_t b[GRNS_YN], c[GRNS_YN];
    mpz_t g1_c[GRNS_YN], Cjinv_c[GRNS_YN];
    mpz_t Bi[GRNS_YN], Biinv_b[GRNS_YN];
    mpz_t negMC_b[GRNS_YN], K_b[GRNS_YN];
    mpz_t MB, MC, two_w;
} grns_y_fixed_t;

typedef struct
{
    grns_y_fixed_t *fx;
    grns_y_t P;
    mpz_t N, MBmodN, MBinvmodN;
    uint32_t *F1, *G1, *G2; // [ch][k][t]
    uint32_t *Eb, *Ec;      // [ch][s+1]
    uint32_t BrN[GRNS_YN];
    uint32_t *subc;         // [nwords]
    uint32_t *one;          // [nwords]
} grns_y_ctx_t;

// n channels per base; NULL if a constant needs more than GRNS_Y_MAXC words
// or s > GRNS_Y_MAXS
grns_y_fixed_t *grns_y_fixed_init_n(int maxbits, int wb, int n);
void grns_y_fixed_free(grns_y_fixed_t *fx);
// word multiply-adds per mulmod (channel products + extensions), the
// quantity the GPU kernel is bound by
double grns_y_cost(const grns_y_fixed_t *fx);
double grns_s_cost(const grns_s_fixed_t *fx);
// the n with the lowest grns_y_cost (0 if none fits)
int grns_y_choose_n(int maxbits, int wb);
grns_y_ctx_t *grns_y_ctx_init(grns_y_fixed_t *fx, mpz_t N);
void grns_y_ctx_free(grns_y_ctx_t *ctx);

void grns_y_from_int(grns_y_ctx_t *ctx, uint32_t *x, mpz_t X);
void grns_y_to_int(grns_y_ctx_t *ctx, mpz_t X, const uint32_t *x);
void grns_y_to_monty(grns_y_ctx_t *ctx, uint32_t *x, mpz_t a);
void grns_y_from_monty(grns_y_ctx_t *ctx, mpz_t a, const uint32_t *x);
int grns_y_check(grns_y_ctx_t *ctx, const uint32_t *x, int bm);

#ifdef __cplusplus
}
#endif

#endif
