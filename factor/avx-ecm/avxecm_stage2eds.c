/*
Copyright (c) 2026, Ben Buhrow
All rights reserved.

Redistribution and use in source and binary forms, with or without
modification, are permitted provided that the following conditions are met:

1. Redistributions of source code must retain the above copyright notice, this
   list of conditions and the following disclaimer.
2. Redistributions in binary form must reproduce the above copyright notice,
   this list of conditions and the following disclaimer in the documentation
   and/or other materials provided with the distribution.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND
ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED
WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT OWNER OR CONTRIBUTORS BE LIABLE FOR
ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES
(INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES;
LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND
ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
(INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
*/

/*
 * ========== Note: created by Claude with prompting by bbuhrow ==========
 *
 * The method: the "EDS-BGS" stage 2 of MakerOfDopamine
 * (https://github.com/MakerOfDopamine/gmp-ecm, branch eds-stage2,
 * README.research), which adapts the stage 2 of P. L. Montgomery and
 * A. Kruppa, "Improved stage 2 to P+-1 factoring algorithms" (ANTS-VIII,
 * 2008) to the elliptic divisibility sequences of M. Ward, "Memoir on
 * elliptic divisibility sequences" (Amer. J. Math. 70, 1948); the
 * single-progression kernel and batched inversions follow George Woltman's
 * ("prime95") EDS prototype report on mersenneforum.org.
 *
 * AVX-ECM stage 2, EDS continuation (docs/avxecm_stage2_eds_design.md):
 * elliptic divisibility sequences and shifts of evaluation values, after
 * the "EDS-BGS" stage 2 described for GMP-ECM (an elliptic analogue of the
 * Montgomery-Kruppa P+-1 stage 2) and the single-progression kernel noted
 * for prime95.  Written from the mathematics; the exact Python model is
 * arith/vecpoly/ecm_tests/eds_model.py.  One curve per lane (8 per
 * thread), polynomial products from arith/vecpoly.
 *
 * Q = stage-1 point (Montgomery x-only), moved to the short Weierstrass
 * curve Y^2 = X^3 + a X + b through the twist d y^2 = x^3 + A x^2 + x,
 * d = f(x0) (the point (x0, 1), same x-only multiples, same order), scaled
 * by 3.  psi_k = psi_k(Q): division-polynomial values, psi_k = 0 mod p iff
 * ord(Q mod p) | k.
 *
 * D = 2M, M odd squarefree, h = M; giant steps g_m = (2m+1) h; Z = the
 * Montgomery-Kruppa sumset of (D/p) R_{p-1} (one representative per unit
 * class, |Z| = phi(D)); Theta_S[v] = prod_{z in S} psi_{v-z}.  The result
 * prod_m Theta_Z[g_m] contains psi_u for every unit u in the covered range.
 *
 *   (I2) psi along e + jD: s(j+2) s(j-2) = A s(j+1) s(j-1) - B s(j)^2,
 *        A = (psi_2D/psi_D)^2, B = psi_3D/psi_D; interleaved chains with
 *        one batched inversion per row.
 *   (I3) shift: Theta_S on targets w0 + iD from n sources v0 + kD is
 *        diagonal x Toeplitz x diagonal: one middle product (NTT).
 *   Build Theta_Z on a home window of n = phi(D) giant steps, summand by
 *   summand; then one final shift onto all giant steps (in blocks of
 *   l - n + 1), with the per-target factors (units mod p) dropped.
 *
 * Memory per thread: the home window, the sequence window and its
 * inverses, the kernel, the stored transform of the sources and the NTT
 * buffer (eds_mem).
 */

#include "ytools.h"	//for gettimeofday using gcc
#include "avx_ecm.h"
#include "arith.h"
#include "avxecm_stage2eds.h"
#include "avxecm_stage2fft.h"
#include "../../arith/vecpoly/vecpoly.h"
#include <math.h>
#include <string.h>
#include <stdlib.h>

#ifdef VP_HAVE_KERNELS

#define EDS_NCHMAX   256        // interleaved chains in a progression, at most
#define EDS_PROJMAX  (4 * EDS_NCHMAX)   // projective terms / batch size, at most
#define EDS_SCHOOL   12         // middle products with n <= this: schoolbook
#define EDS_NCOEF    16         // cached recurrence coefficients
#define EDS_MAXSUM   64
#define EDS_NPC      48         // scratch coefficients
#define EDS_GRP      4          // NTT primes per pass of a streamed product
#define EDS_MAXPHI   (1u << 18)

typedef struct
{
    int64_t s;      // summand s R_f
    int f;
} eds_summand_t;

typedef struct
{
    vp_work_t *w;
    uint64_t *T;            // home window Theta_Z (phi)
    uint64_t *ker;          // kernel window (lmax)
    uint64_t *Inv;          // FIFO of sequence inverses (phi + mcap)
    uint64_t *An;           // new sequence terms, then a block's outputs (mcap)
    uint64_t *U;            // transform of the sources: K * lmax vectors (not lean)
    uint64_t *S, *S2;       // EDS_GRP primes of the kernel / sources (lean) transform
    uint64_t *R;            // kept outputs of the products: K * mcap vectors
    uint64_t *den, *pre;    // projective denominators, batch-inversion prefix
    uint64_t *cx, *cy, *rowbuf;
    uint64_t *pc;           // scratch, PC(i)
    uint64_t *cv;           // curve constants, CV_*
    uint64_t *cA, *cB;      // recurrence coefficients cache
    int64_t cstep[EDS_NCOEF];
    int ncoef, cnext;
    mpz_t found[8], t1, t2;
    double tbuild, tfinal;
    double pinv, ppsi, pshift;   // profile: mpz inversions, ladders, shifts (s)
    uint64_t ninv, npsi, nshift;
} eds_thread_t;

struct avxecm_s2eds_s
{
    mpz_t N, R, R2, Ri;     // R = 2^(52 n), R2 = R^2 mod N, Ri = R^-1 mod N
    int n, threads;
    uint64_t B1, B2;
    int64_t D, h, zmax;
    uint32_t phi;
    int64_t m0, m1;         // giant steps (2m+1) h, m0 <= m <= m1
    uint32_t l;             // transform length of the final shift
    uint32_t mcap;          // targets per block of a shift, at most
    int lean;               // sources' transform recomputed per block (not kept)
    int ns;
    eds_summand_t sm[EDS_MAXSUM];
    vp_ctx_t *ctx;
    eds_thread_t *thr;
    double mem, ctxmem, cost;
};

#define CO(a, j) VP_COEF(ctx, (a), (j))
#define PC(i) VP_COEF(ctx, th->pc, (i))

// curve constants
#define CV_X    0
#define CV_Y    1
#define CV_A4   2
#define CV_B    3
#define CV_P2   4
#define CV_P3   5
#define CV_P4   6
#define CV_P5   7
#define CV_IP2  8
#define CV_M1   9       // -1
#define CV_MP2  10      // -psi_2
#define CV(i) VP_COEF(ctx, th->cv, (i))

// ---- sumset, window ----

static int eds_odd_primes(int64_t M, int64_t *ps)
{
    int np = 0;
    int64_t q;
    for (q = 3; M > 1; q += 2)
        if (M % q == 0)
        {
            ps[np++] = q;
            M /= q;
            if (M % q == 0)
                return -1;          // not squarefree
        }
    return np;
}

// Z = sum_{p | M} (D/p) R_{p-1}, R_{f r} = r R_f + R_r: summands (s, f),
// odd f first (largest first), f = 2 last.  Returns their number.
static int eds_summands(int64_t D, eds_summand_t *sm)
{
    int64_t ps[32];
    int np = eds_odd_primes(D / 2, ps), i, j, ns = 0;
    for (i = 0; i < np; i++)
    {
        int64_t s = D / ps[i], rest = ps[i] - 1, m = ps[i] - 1, q;
        for (q = 2; m > 1; q++)
            while (m % q == 0)
            {
                m /= q;
                rest /= q;
                sm[ns].s = s * rest;
                sm[ns].f = (int)q;
                ns++;
            }
    }
    for (i = 1; i < ns; i++)
    {
        eds_summand_t x = sm[i];
        j = i - 1;
        while ((j >= 0) && (((sm[j].f == 2) && (x.f != 2)) ||
            (((sm[j].f == 2) == (x.f == 2)) && (sm[j].f < x.f))))
        {
            sm[j + 1] = sm[j];
            j--;
        }
        sm[j + 1] = x;
    }
    return ns;
}

// first giant step of the home window of |S| = n: off-centre, so that
// c = -n h (2 k0 + n) is not 0 (-n D for even n, -n h for odd n)
static int64_t eds_window(int64_t n)
{
    return (n % 2 == 0) ? -(n / 2) + 1 : -((n - 1) / 2);
}

// ---- arithmetic helpers ----

static void eds_copy(vp_ctx_t *ctx, uint64_t *d, const uint64_t *a, uint32_t cnt)
{
    if (d != a)
        memmove(d, a, (size_t)cnt * 8 * (size_t)ctx->n * sizeof(uint64_t));
}

// dst = k R mod N in every lane (k may be negative)
static void eds_setc(avxecm_s2eds_t *s, eds_thread_t *th, uint64_t *dst, long k)
{
    vp_ctx_t *ctx = s->ctx;
    int l;
    mpz_set_si(th->t1, k);
    mpz_mul(th->t1, th->t1, s->R);
    mpz_mod(th->t1, th->t1, s->N);
    for (l = 0; l < 8; l++)
        vp_set(ctx, dst, th->t1, l);
}

// dst = src * k (one coefficient; dst may be src)
static void eds_mulk(avxecm_s2eds_t *s, eds_thread_t *th, uint64_t *dst, const uint64_t *src, long k)
{
    vp_ctx_t *ctx = s->ctx;
    uint64_t *c = PC(47);
    eds_setc(s, th, c, k);
    vp_cmul(th->w, dst, src, c, 1);
}

static void eds_tic(struct timeval *t) { gettimeofday(t, NULL); }
static double eds_toc(struct timeval *t)
{
    struct timeval u;
    gettimeofday(&u, NULL);
    return ytools_difftime(t, &u);
}

// out[i] = 1 / in[i], i < cnt (Montgomery's batch inversion, per lane; out
// may be in; pre: cnt coefficients).  A lane whose product is not
// invertible has found a factor: it is folded into found[lane] and the
// lane continues with garbage.
static void eds_inv(avxecm_s2eds_t *s, eds_thread_t *th, uint32_t cnt,
    const uint64_t *in, uint64_t *out, uint64_t *pre)
{
    vp_work_t *w = th->w;
    vp_ctx_t *ctx = w->ctx;
    uint64_t *t = PC(30), *u = PC(31);
    uint32_t i;
    int l;
    struct timeval tv;

    if (cnt == 0)
        return;
    eds_copy(ctx, pre, in, 1);
    for (i = 1; i < cnt; i++)
        vp_cmul(w, CO(pre, i), CO(pre, i - 1), CO(in, i), 1);
    th->ninv++;
    eds_tic(&tv);
    for (l = 0; l < 8; l++)
    {
        // value v R; want v^-1 R = (v R)^-1 R^2
        vp_get(ctx, th->t1, CO(pre, cnt - 1), l);
        mpz_mod(th->t1, th->t1, s->N);
        if (mpz_invert(th->t2, th->t1, s->N) == 0)
        {
            mpz_mul(th->found[l], th->found[l], th->t1);
            mpz_mod(th->found[l], th->found[l], s->N);
            mpz_set_ui(th->t2, 1);
        }
        mpz_mul(th->t2, th->t2, s->R2);
        mpz_mod(th->t2, th->t2, s->N);
        vp_set(ctx, t, th->t2, l);
    }
    th->pinv += eds_toc(&tv);
    for (i = cnt - 1; i > 0; i--)
    {
        vp_cmul(w, u, t, CO(in, i), 1);
        vp_cmul(w, CO(out, i), t, CO(pre, i - 1), 1);
        eds_copy(ctx, t, u, 1);
    }
    eds_copy(ctx, CO(out, 0), t, 1);
}

// ---- psi at one index: block ladder on psi_{m-3} .. psi_{m+4} ----
// (psi_2m = psi_m (psi_{m+2} psi_{m-1}^2 - psi_{m-2} psi_{m+1}^2) / psi_2,
//  psi_2m+1 = psi_{m+2} psi_m^3 - psi_{m-1} psi_{m+1}^3); ~40 mulmods/bit.
// Uses PC(0..25).
static void eds_psi_(avxecm_s2eds_t *s, eds_thread_t *th, int64_t k, uint64_t *r);
static void eds_psi(avxecm_s2eds_t *s, eds_thread_t *th, int64_t k, uint64_t *r)
{
    struct timeval tv;
    eds_tic(&tv);
    eds_psi_(s, th, k, r);
    th->ppsi += eds_toc(&tv);
    th->npsi++;
}
static void eds_psi_(avxecm_s2eds_t *s, eds_thread_t *th, int64_t k, uint64_t *r)
{
    vp_work_t *w = th->w;
    vp_ctx_t *ctx = w->ctx;
    uint64_t *bA[8], *bB[8], *sq = PC(16), *t0 = PC(24), *t1 = PC(25);
    uint64_t **blk = bA, **nb = bB, **tp;
    uint64_t uk;
    int neg = 0, bit, i, j, t;

    if (k == 0)
    {
        memset(r, 0, (size_t)8 * (size_t)ctx->n * sizeof(uint64_t));
        return;
    }
    if (k < 0)
    {
        neg = 1;
        k = -k;
    }
    uk = (uint64_t)k;
    for (i = 0; i < 8; i++)
    {
        bA[i] = PC(i);
        bB[i] = PC(8 + i);
    }
    // psi_{-2} .. psi_5
    eds_copy(ctx, blk[0], CV(CV_MP2), 1);
    eds_copy(ctx, blk[1], CV(CV_M1), 1);
    memset(blk[2], 0, (size_t)8 * (size_t)ctx->n * sizeof(uint64_t));
    eds_copy(ctx, blk[3], th->w->one, 1);
    eds_copy(ctx, blk[4], CV(CV_P2), 1);
    eds_copy(ctx, blk[5], CV(CV_P3), 1);
    eds_copy(ctx, blk[6], CV(CV_P4), 1);
    eds_copy(ctx, blk[7], CV(CV_P5), 1);
    for (bit = 63; ((uk >> bit) & 1) == 0; bit--);
    for (bit--; bit >= 0; bit--)
    {
        int b = (int)((uk >> bit) & 1);
        for (i = 0; i < 8; i++)
            vp_csqr(w, CO(sq, i), blk[i], 1);
        for (j = 0; j < 8; j++)
        {
            t = b - 3 + j;                  // target 2m + t; blk[i] = psi_{m-3+i}
            if ((t & 1) == 0)
            {
                i = t / 2 + 3;
                vp_cmul(w, t0, blk[i + 2], CO(sq, i - 1), 1);
                vp_cmul(w, t1, blk[i - 2], CO(sq, i + 1), 1);
                vpk_sub(ctx, t0, t0, t1, 1);
                vp_cmul(w, t0, t0, blk[i], 1);
                vp_cmul(w, nb[j], t0, CV(CV_IP2), 1);
            }
            else
            {
                i = (t - 1) / 2 + 3;
                vp_cmul(w, t0, blk[i + 2], blk[i], 1);
                vp_cmul(w, t0, t0, CO(sq, i), 1);
                vp_cmul(w, t1, blk[i - 1], blk[i + 1], 1);
                vp_cmul(w, t1, t1, CO(sq, i + 1), 1);
                vpk_sub(ctx, nb[j], t0, t1, 1);
            }
        }
        tp = blk; blk = nb; nb = tp;
    }
    if (neg)
        vpk_neg(ctx, r, blk[3], 1);
    else
        eds_copy(ctx, r, blk[3], 1);
}

// recurrence coefficients for step st: A = (psi_2st / psi_st)^2,
// B = psi_3st / psi_st (cached).  Uses PC(26..29).
static void eds_coefs(avxecm_s2eds_t *s, eds_thread_t *th, int64_t st,
    uint64_t **A, uint64_t **B)
{
    vp_work_t *w = th->w;
    vp_ctx_t *ctx = w->ctx;
    int i;
    for (i = 0; i < th->ncoef; i++)
        if (th->cstep[i] == st)
        {
            *A = CO(th->cA, i);
            *B = CO(th->cB, i);
            return;
        }
    if (th->ncoef < EDS_NCOEF)
        i = th->ncoef++;
    else
    {
        i = th->cnext;
        th->cnext = (th->cnext + 1) % EDS_NCOEF;
    }
    eds_psi(s, th, st, PC(26));
    eds_inv(s, th, 1, PC(26), PC(27), PC(28));
    eds_psi(s, th, 2 * st, PC(28));
    vp_cmul(w, PC(28), PC(28), PC(27), 1);
    vp_csqr(w, CO(th->cA, i), PC(28), 1);
    eds_psi(s, th, 3 * st, PC(29));
    vp_cmul(w, CO(th->cB, i), PC(29), PC(27), 1);
    th->cstep[i] = st;
    *A = CO(th->cA, i);
    *B = CO(th->cB, i);
}

// chains for a progression of L terms: a power of 2 balancing the start-up
// (4 nch projective terms, ~14 mulmods each) against one batch inversion
// (8 lanes x mpz_invert) per row; 0: all terms projective
static uint32_t eds_nch(uint32_t L, int n)
{
    double inv = 8.0 * (4.0 + 160.0 / n), c;
    uint32_t nch = 4;
    if (L <= 64)
        return 0;
    c = sqrt((double)L * inv / 56.0);
    while ((nch < EDS_NCHMAX) && (2.0 * nch <= c * 1.41))
        nch *= 2;
    if (4 * nch >= L)
        return 0;
    return nch;
}

// out[j] = psi_{e + j st}, j < L; inv[j] = 1 / out[j] if inv != NULL.
// The first terms (all, for short progressions) by the projective
// recurrence and one batch inversion; then nch interleaved chains (chain c:
// terms j = c mod nch, step nch st), one batched inversion per row of nch
// terms, whose inverses are kept.  ~8 mulmods per chained term.
static void eds_prog(avxecm_s2eds_t *s, eds_thread_t *th, int64_t e, int64_t st,
    uint32_t L, uint64_t *out, uint64_t *inv)
{
    vp_work_t *w = th->w;
    vp_ctx_t *ctx = w->ctx;
    uint32_t nch = eds_nch(L, s->n), L0, i, j, r, rows;
    uint64_t *A, *B;

    if (L == 0)
        return;
    L0 = nch ? 4 * nch : L;
    if (L0 > L)
        L0 = L;
    for (j = 0; (j < L0) && (j < 4); j++)
        eds_psi(s, th, e + (int64_t)j * st, CO(out, j));
    if (L0 > 4)
    {
        uint64_t *x = PC(32), *y = PC(33), *d2 = PC(34), *n2 = PC(35);
        uint64_t *den = th->den;
        eds_coefs(s, th, st, &A, &B);
        for (j = 0; j < 4; j++)
            eds_copy(ctx, CO(den, j), w->one, 1);
        for (i = 4; i < L0; i++)
        {
            uint32_t m = i - 2;
            vp_cmul(w, x, CO(out, m + 1), CO(out, m - 1), 1);
            vp_cmul(w, y, CO(den, m + 1), CO(den, m - 1), 1);
            vp_csqr(w, d2, CO(den, m), 1);
            vp_csqr(w, n2, CO(out, m), 1);
            vp_cmul(w, x, x, A, 1);
            vp_cmul(w, x, x, d2, 1);
            vp_cmul(w, n2, n2, B, 1);
            vp_cmul(w, n2, n2, y, 1);
            vpk_sub(ctx, x, x, n2, 1);
            vp_cmul(w, CO(out, i), x, CO(den, m - 2), 1);
            vp_cmul(w, y, y, d2, 1);
            vp_cmul(w, CO(den, i), y, CO(out, m - 2), 1);
        }
        eds_inv(s, th, L0 - 4, CO(den, 4), CO(den, 4), th->pre);
        vp_cmul(w, CO(out, 4), CO(out, 4), CO(den, 4), L0 - 4);
    }
    if (L0 == L)
    {
        if (inv != NULL)
            eds_inv(s, th, L, out, inv, th->pre);
        return;
    }

    eds_coefs(s, th, (int64_t)nch * st, &A, &B);
    rows = (L + nch - 1) / nch;
    for (r = 4; r < rows; r++)
    {
        uint32_t j0 = r * nch, cnt = (L - j0 < nch) ? L - j0 : nch, c;
        uint64_t *ri = (inv != NULL) ? CO(inv, j0 - 4 * nch) : th->rowbuf;
        // divide by row r - 4 (all of it: its inverses are kept)
        eds_inv(s, th, nch, CO(out, j0 - 4 * nch), ri, th->pre);
        vp_cmul(w, th->cx, CO(out, j0 - nch), CO(out, j0 - 3 * nch), cnt);
        vp_csqr(w, th->cy, CO(out, j0 - 2 * nch), cnt);
        for (c = 0; c < cnt; c++)
        {
            vp_cmul(w, CO(th->cx, c), CO(th->cx, c), A, 1);
            vp_cmul(w, CO(th->cy, c), CO(th->cy, c), B, 1);
        }
        vpk_sub(ctx, th->cx, th->cx, th->cy, cnt);
        vp_cmul(w, CO(out, j0), th->cx, ri, cnt);
    }
    if (inv != NULL)
    {
        // the last 4 rows have no inverses yet
        uint32_t j1 = (rows - 4) * nch;
        eds_inv(s, th, L - j1, CO(out, j1), CO(inv, j1), th->pre);
    }
}

// ---- the shift (I3) ----

typedef void (*eds_sink_t)(avxecm_s2eds_t *s, eds_thread_t *th, void *arg,
    uint32_t i0, uint64_t *y, uint32_t m);

// Theta_S[w0 + iD], i < M, from T[k] = Theta_S[(2(k0+k)+1) h], k < n (S
// symmetric, |S| = n, k0 = eds_window(n)), handed to sink in blocks.
// exact = 0 drops the per-target factors P_i = prod_j psi_{w_i - v_j} and
// the constant 1/psi_{-c} (units mod p: for the final shift).  Transform
// length at most lmax; IF[k] = 1 / prod_{d=1..k} psi_{dD}.
static void eds_shift_(avxecm_s2eds_t *s, eds_thread_t *th, const uint64_t *T,
    uint32_t n, int64_t k0, int64_t w0, uint32_t M, uint32_t lmax, int exact,
    const uint64_t *IF, eds_sink_t sink, void *arg);
static void eds_shift(avxecm_s2eds_t *s, eds_thread_t *th, const uint64_t *T,
    uint32_t n, int64_t k0, int64_t w0, uint32_t M, uint32_t lmax, int exact,
    const uint64_t *IF, eds_sink_t sink, void *arg)
{
    struct timeval tv;
    eds_tic(&tv);
    eds_shift_(s, th, T, n, k0, w0, M, lmax, exact, IF, sink, arg);
    th->pshift += eds_toc(&tv);
    th->nshift++;
}
static void eds_shift_(avxecm_s2eds_t *s, eds_thread_t *th, const uint64_t *T,
    uint32_t n, int64_t k0, int64_t w0, uint32_t M, uint32_t lmax, int exact,
    const uint64_t *IF, eds_sink_t sink, void *arg)
{
    vp_work_t *w = th->w;
    vp_ctx_t *ctx = w->ctx;
    int64_t D = s->D, h = s->h, v0 = (2 * k0 + 1) * h;
    int64_t c = -(int64_t)n * h * (2 * k0 + (int64_t)n), delta = w0 - v0, e0;
    int64_t off = (c % D == 0) ? -c / D : -1;     // b(d) = a(d + off)
    int school = (n <= EDS_SCHOOL), K = ctx->K, g0, g1;
    uint32_t l = 0, Mb, i0, m, L, k, i, pm = 0;
    uint32_t base = 0, have = 0, wc = 0;        // off < 0: window Aw / IAw
    uint32_t kh = 0;                            // off > 0: kernel entries held
    uint64_t *u, *y = th->An, *bseq = NULL, *Aw = NULL, *IAw = NULL;
    uint64_t *P = PC(36), *tt = PC(37);

    u = vp_alloc(n, ctx->n);
    // u_k = T_k / R_k, R_k = prod_{j != k} psi_{(k-j)D} = F_k F_{n-1-k} (-1)^{n-1-k}
    for (k = 0; k < n; k++)
    {
        vp_cmul(w, CO(u, k), CO(IF, k), CO(IF, n - 1 - k), 1);
        if ((n - 1 - k) & 1)
            vpk_neg(ctx, CO(u, k), CO(u, k), 1);
    }
    vp_cmul(w, u, u, T, n);
    if (exact)
    {
        eds_psi(s, th, -c, P);
        eds_inv(s, th, 1, P, tt, th->pre);
        for (k = 0; k < n; k++)
            vp_cmul(w, CO(u, k), CO(u, k), tt, 1);
    }

    // block size: at most mcap (the outputs kept per prime, th->R, and y in
    // th->An); NTT length the least power of 2 for one block, at most lmax
    Mb = (M < s->mcap) ? M : s->mcap;
    if (!school)
    {
        l = 1;
        while ((l < n + Mb - 1) && (l < lmax))
            l <<= 1;
        if (l - n + 1 < Mb)
            Mb = l - n + 1;
        if (!s->lean)
        {
            vpk_to_ntt(ctx, th->U, l, u, n);
            vpk_fwd(ctx, th->U, l);
        }
    }

    // sequence position j (from 0) is a(j) = psi_{e0 + jD}; block targets
    // i0 .. i0 + m - 1 use kernel positions i0 .. i0 + n + m - 2
    e0 = delta - (int64_t)(n - 1) * D;
    if (off > 0)
    {
        // kernel a(j + off) / a(j), slid from block to block; th->Inv is a
        // FIFO of 1/a on [i0 + kh, i0 + kh + off)
        eds_prog(s, th, e0, D, (uint32_t)off, th->ker, th->Inv);
        if (exact)
        {
            // P(t) = prod_{k<n} a(t + k), P(t + 1) = P(t) kernel(t)
            eds_copy(ctx, P, th->ker, 1);
            for (k = 1; k < n; k++)
                vp_cmul(w, P, P, CO(th->ker, k), 1);
        }
    }
    else
    {
        // odd n (small windows only): sliding windows of a and 1/a, and the
        // second progression b, sized for this shift
        wc = n + Mb + 8;
        Aw = vp_alloc(wc, ctx->n);
        IAw = vp_alloc(wc, ctx->n);
        bseq = vp_alloc(n + Mb - 1, ctx->n);
    }

    for (i0 = 0; i0 < M; i0 += m)
    {
        m = (M - i0 < Mb) ? M - i0 : Mb;
        L = n + m - 1;
        if (off > 0)
        {
            if (pm > 0)
            {
                if (exact)
                    vp_cmul(w, P, P, CO(th->ker, pm - 1), 1);
                eds_copy(ctx, th->ker, CO(th->ker, pm), kh - pm);
                kh -= pm;
            }
            while (kh < L)
            {
                uint32_t st = (L - kh < s->mcap) ? L - kh : s->mcap;
                int64_t ca = (int64_t)i0 + kh;      // first new kernel position
                eds_prog(s, th, e0 + (ca + off) * D, D, st, th->An, CO(th->Inv, (uint32_t)off));
                vp_cmul(w, CO(th->ker, kh), th->An, th->Inv, st);
                eds_copy(ctx, th->Inv, CO(th->Inv, st), (uint32_t)off);
                kh += st;
            }
        }
        else
        {
            if (i0 > base)
            {
                uint32_t drop = i0 - base;
                eds_copy(ctx, Aw, CO(Aw, drop), have - drop);
                eds_copy(ctx, IAw, CO(IAw, drop), have - drop);
                have -= drop;
                base = i0;
            }
            if (have < L)
            {
                eds_prog(s, th, e0 + (int64_t)(base + have) * D, D, L - have,
                    CO(Aw, have), CO(IAw, have));
                have = L;
            }
            eds_prog(s, th, e0 - c + (int64_t)i0 * D, D, L, bseq, NULL);
            vp_cmul(w, th->ker, bseq, IAw, L);
        }

        // y_i = sum_k u_k ker[i - k + n - 1]
        if (school)
        {
            for (i = 0; i < m; i++)
            {
                vp_cmul(w, CO(y, i), u, CO(th->ker, i + n - 1), 1);
                for (k = 1; k < n; k++)
                {
                    vp_cmul(w, tt, CO(u, k), CO(th->ker, i + n - 1 - k), 1);
                    vpk_add(ctx, CO(y, i), CO(y, i), tt, 1);
                }
            }
        }
        else
        {
            // a few primes at a time; of each product only the outputs
            // n-1 .. n+m-2 are kept (th->R, stride mcap) for the CRT
            for (g0 = 0; g0 < K; g0 = g1)
            {
                const uint64_t *src;
                g1 = (g0 + EDS_GRP < K) ? g0 + EDS_GRP : K;
                vpk_to_ntt_r(ctx, th->S, l, th->ker, L, g0, g1);
                vpk_fwd_r(ctx, th->S, l, g0, g1);
                if (s->lean)
                {
                    vpk_to_ntt_r(ctx, th->S2, l, u, n, g0, g1);
                    vpk_fwd_r(ctx, th->S2, l, g0, g1);
                    src = th->S2;
                }
                else
                    src = th->U + (size_t)g0 * l * 8;
                vpk_pmul_r(ctx, th->S, th->S, src, l, g0, g1);
                vpk_inv_r(ctx, th->S, l, g0, g1);
                for (k = (uint32_t)g0; k < (uint32_t)g1; k++)
                    memcpy(th->R + (size_t)k * s->mcap * 8,
                        th->S + ((size_t)(k - (uint32_t)g0) * l + (n - 1)) * 8,
                        (size_t)m * 8 * sizeof(uint64_t));
            }
            vpk_from_ntt_s(ctx, y, th->R, s->mcap, l, 0, m);
        }

        if (exact)
        {
            if (off > 0)
            {
                // P carried across blocks: P(i0) on entry, P(i0 + m - 1)
                // on exit (the next block's slide steps it to P(i0 + m))
                vp_cmul(w, y, y, P, 1);
                for (i = 1; i < m; i++)
                {
                    vp_cmul(w, P, P, CO(th->ker, i - 1), 1);
                    vp_cmul(w, CO(y, i), CO(y, i), P, 1);
                }
            }
            else
            {
                // P_i = prod_{j<n} a(i - j); P_i / P_{i-1} = a(i+n-1) / a(i-1)
                eds_copy(ctx, P, Aw, 1);
                for (k = 1; k < n; k++)
                    vp_cmul(w, P, P, CO(Aw, k), 1);
                vp_cmul(w, y, y, P, 1);
                for (i = 1; i < m; i++)
                {
                    vp_cmul(w, tt, CO(Aw, i + n - 1), CO(IAw, i - 1), 1);
                    vp_cmul(w, P, P, tt, 1);
                    vp_cmul(w, CO(y, i), CO(y, i), P, 1);
                }
            }
        }
        sink(s, th, arg, i0, y, m);
        pm = m;
    }
    vp_free(u);
    if (Aw != NULL)
    {
        vp_free(Aw);
        vp_free(IAw);
        vp_free(bseq);
    }
}

// sinks
static void eds_sink_mul(avxecm_s2eds_t *s, eds_thread_t *th, void *arg,
    uint32_t i0, uint64_t *y, uint32_t m)
{
    vp_ctx_t *ctx = s->ctx;
    uint64_t *dst = (uint64_t *)arg;
    vp_cmul(th->w, CO(dst, i0), CO(dst, i0), y, m);
}

static void eds_sink_acc(avxecm_s2eds_t *s, eds_thread_t *th, void *arg,
    uint32_t i0, uint64_t *y, uint32_t m)
{
    vp_ctx_t *ctx = s->ctx;
    uint64_t *acc = (uint64_t *)arg;
    uint32_t i;
    for (i = 0; i < m; i++)
        vp_cmul(th->w, acc, acc, CO(y, i), 1);
}

typedef struct
{
    uint64_t *dst;
    int64_t kstart, rbeg;
    uint32_t cnt;
    int sign;
} eds_ext_t;

// extension of the home window: output r = rbeg + i goes to k = r and to
// k = -1 - r (times the symmetry sign), where in [kstart, kstart + cnt)
static void eds_sink_ext(avxecm_s2eds_t *s, eds_thread_t *th, void *arg,
    uint32_t i0, uint64_t *y, uint32_t m)
{
    vp_ctx_t *ctx = s->ctx;
    eds_ext_t *x = (eds_ext_t *)arg;
    uint64_t *t = PC(38);
    uint32_t i;
    for (i = 0; i < m; i++)
    {
        int64_t r = x->rbeg + (int64_t)i0 + (int64_t)i, k2 = -1 - r;
        if ((r >= x->kstart) && (r < x->kstart + (int64_t)x->cnt))
            vp_cmul(th->w, CO(x->dst, r - x->kstart), CO(x->dst, r - x->kstart), CO(y, i), 1);
        if ((k2 >= x->kstart) && (k2 < x->kstart + (int64_t)x->cnt))
        {
            if (x->sign < 0)
                vpk_neg(ctx, t, CO(y, i), 1);
            else
                eds_copy(ctx, t, CO(y, i), 1);
            vp_cmul(th->w, CO(x->dst, k2 - x->kstart), CO(x->dst, k2 - x->kstart), t, 1);
        }
    }
}

// dst[k - kstart] *= Theta_S[(2k+1) h], k in [kstart, kstart + cnt), from the
// home window (k0, T, n): symmetry k -> -1 - k (sign), extension shift
static void eds_home(avxecm_s2eds_t *s, eds_thread_t *th, const uint64_t *T, uint32_t n,
    int64_t k0, int64_t kstart, uint32_t cnt, int sign, uint64_t *dst, const uint64_t *IF)
{
    vp_ctx_t *ctx = s->ctx;
    uint64_t *t = PC(39);
    int64_t rbeg = k0 + (int64_t)n, rmax = INT64_MIN, k;
    for (k = kstart; k < kstart + (int64_t)cnt; k++)
    {
        int64_t r = (k >= k0) ? k : -1 - k;
        if (r >= rbeg)
        {
            if (r > rmax) rmax = r;
            continue;
        }
        if ((k < k0) && (sign < 0))
            vpk_neg(ctx, t, CO(T, r - k0), 1);
        else
            eds_copy(ctx, t, CO(T, r - k0), 1);
        vp_cmul(th->w, CO(dst, k - kstart), CO(dst, k - kstart), t, 1);
    }
    if (rmax >= rbeg)
    {
        eds_ext_t x;
        x.dst = dst;
        x.kstart = kstart;
        x.rbeg = rbeg;
        x.cnt = cnt;
        x.sign = sign;
        eds_shift(s, th, T, n, k0, (2 * rbeg + 1) * s->h, (uint32_t)(rmax - rbeg + 1),
            s->l, 1, IF, eds_sink_ext, &x);
    }
}

// Theta_Z on its home window into th->T (k0 = eds_window(phi))
static void eds_build(avxecm_s2eds_t *s, eds_thread_t *th, const uint64_t *IF)
{
    vp_work_t *w = th->w;
    vp_ctx_t *ctx = w->ctx;
    int64_t D = s->D, h = s->h, k0 = 0;
    uint64_t *T = th->T, *T2 = vp_alloc(s->phi, ctx->n), *tp;
    uint32_t n = 1, n2, j;
    int si, ai, haveT = 0;

    for (si = 0; si < s->ns; si++)
    {
        int64_t sv = s->sm[si].s, k0n;
        int f = s->sm[si].f, sign = (n % 2) ? -1 : 1;
        n2 = n * (uint32_t)f;
        k0n = eds_window(n2);
        for (j = 0; j < n2; j++)
            eds_copy(ctx, CO(T2, j), w->one, 1);
        for (ai = 1; ai <= f; ai++)
        {
            int64_t a = sv * (2 * ai - f - 1);
            int sg;
            if (a < 0)
                continue;
            if (a == 0)
            {
                if (!haveT)
                {
                    eds_prog(s, th, (2 * k0n + 1) * h, D, n2, th->ker, NULL);
                    vp_cmul(w, T2, T2, th->ker, n2);
                }
                else
                    eds_home(s, th, T, n, k0, k0n, n2, sign, T2, IF);
                continue;
            }
            // Theta_S[g - a] Theta_S[g + a] on the giant steps g of the window
            for (sg = -1; sg <= 1; sg += 2)
            {
                int64_t w0 = (2 * k0n + 1) * h + sg * a;
                if (!haveT)
                {
                    eds_prog(s, th, w0, D, n2, th->ker, NULL);
                    vp_cmul(w, T2, T2, th->ker, n2);
                }
                else
                    eds_shift(s, th, T, n, k0, w0, n2, s->l, 1, IF, eds_sink_mul, T2);
            }
        }
        tp = T; T = T2; T2 = tp;
        n = n2;
        k0 = k0n;
        haveT = 1;
    }
    if (T != th->T)
    {
        eds_copy(ctx, th->T, T, n);
        T2 = T;
    }
    vp_free(T2);
}

// ---- cost and memory model ----

// In template (vector) mulmods; fitted on an i7-1165G7 (IFMA), 2026-12-03,
// from per-phase timings at 400 and 1024 bits (forced D, l) and a measured mulmod
// (0.085 / 0.467 / 1.90 us at n = 8 / 20 / 40).
// Build: phi (EDS_CB0 + EDS_CB1 c log2 phi), c = the NTT cost of one point
// at all K primes (the build's shifts are a geometric sum of middle
// products); final shift: EDS_CG per giant step (progression with
// inverses, kernel, CRT out, accumulate), per block two transforms of
// length l (kernel forward, product inverse) and the kernel's conversion
// in, plus four ladders.
#define EDS_CB0     87.0
#define EDS_CB1     20.0
#define EDS_CG      9.3 
#define EDS_CN      0.0080      // per point, prime and level of one transform, at n = 20
#define EDS_CV      0.5         // conversion in, per coefficient at n = 20

// targets per block of a shift, at most: the final shift's block, but
// enough for the build's largest shift (phi/2 sources, phi targets) in one
// transform when l allows it
static uint32_t eds_mcap(uint32_t phi, uint32_t l)
{
    uint32_t m = l - phi + 1, b = l - phi / 2;
    if (b > phi) b = phi;
    return (m > b) ? m : b;
}

// lean: the sources' transform is recomputed per block of the final shift
// (one more transform of length l and phi conversions per block after the
// first) instead of kept (K l vectors)
static double eds_cost(int n, uint32_t phi, double G, uint32_t l, int K, int lean)
{
    double Mb = (double)(l - phi + 1), blocks = ceil(G / Mb), lg = log2((double)l);
    // NTT and conversions relative to a mulmod: the mulmod grows ~ n^1.9,
    // the per-prime NTT work does not depend on n
    double sc = pow(20.0 / n, 1.9);
    double c = EDS_CN * sc * K;
    double blk = 2.0 * c * (double)l * lg + EDS_CV * sc * (double)l + 4.0 * 40.0 * 34.0;
    // the sources' transform: measured ~half a full transform (lean, per block)
    double ucost = 0.5 * c * (double)l * lg + EDS_CV * sc * (double)phi;
    return phi * (EDS_CB0 + EDS_CB1 * c * log2((double)phi + 1.0))
        + ucost * (lean ? (blocks > 1 ? blocks : 1) : 1) + G * EDS_CG + blocks * blk;
}

// bytes per thread.  Persistent: T (phi), the kernel window (l), the
// inverse FIFO (phi + mcap), new terms / outputs (mcap), small scratch; the
// streamed product's kept outputs (K mcap vectors), one group of primes of
// the kernel's transform (EDS_GRP l) and the sources' transform (K l, or
// EDS_GRP l when lean).  Transient (per curve batch, the build's peak): IF,
// the build's second window and u (2.5 phi), and the odd-n windows of the
// early build (a few times the odd part of phi).
static double eds_mem(int n, uint32_t phi, uint32_t l, int K, int lean, double *ctxb)
{
    double cb = 64.0 * n, mc = (double)eds_mcap(phi, l), odd = (double)phi;
    double pers, vec, trans;
    int logl = 0;
    while (((uint32_t)odd & 1) == 0 && odd > 1) odd /= 2;
    pers = ((double)phi + l + (phi + mc) + mc + 2.0 * EDS_PROJMAX + 3.0 * EDS_NCHMAX
        + EDS_NPC + 16 + 2 * EDS_NCOEF) * cb;
    vec = ((double)K * mc + EDS_GRP * (double)l + (lean ? EDS_GRP : K) * (double)l) * 64.0;
    trans = (2.5 * phi + 6.0 * odd + 24) * cb;
    while ((1u << logl) < l) logl++;
    if (ctxb != NULL)
        *ctxb = (double)vp_ctx_bytes(n, K, logl);
    return pers + vec + trans
        + (double)vp_work_bytes2(n, K, logl, VP_WORK_NTT_ONLY | VP_WORK_NO_NTT);
}

static int64_t eds_zmax(int64_t D)
{
    eds_summand_t sm[EDS_MAXSUM];
    int ns = eds_summands(D, sm), i;
    int64_t z = 0;
    for (i = 0; i < ns; i++)
        z += sm[i].s * (sm[i].f - 1);
    return z;
}

// giant steps (2m+1) h, m in [m0, m1], covering the units in [B1, B2]
static void eds_range(int64_t D, uint64_t B1, uint64_t B2, int64_t *m0, int64_t *m1,
    uint64_t *B2c)
{
    int64_t h = D / 2, z = eds_zmax(D), a;
    a = (int64_t)B1 - z - h;
    *m0 = (a <= 0) ? 0 : a / (2 * h);
    a = (int64_t)B2 + z - h;
    *m1 = (a + 2 * h - 1) / (2 * h);
    *B2c = (uint64_t)((2 * *m1 + 1) * h - z);
}

static const int eds_pr[] = { 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47 };
#define EDS_NPR ((int)(sizeof(eds_pr) / sizeof(eds_pr[0])))

typedef struct
{
    int64_t D;
    uint32_t phi, l;
    int lean;
    double cost, mem, ctx;
    uint64_t B2;            // covered B2 (automatic B2: the chosen one)
    double ratio, digits;   // automatic B2: predicted T2 / T1, target size
} eds_cfg_t;

typedef struct
{
    int64_t D;
    uint32_t phi;
} eds_dcand_t;

// the usable D = 2 M (M odd squarefree, primes <= 47 below B1, phi <= 2^18)
// and, with AVXECM_S2EDS_CFG="D,l", only the forced one; with efficient,
// only those not dominated by a D at least as large with no larger phi
// (a larger D covers more per giant step for the same window).  Returns
// the count; *out is malloc'ed, sorted by phi.
static int eds_dcands(uint64_t B1, int efficient, eds_dcand_t **out)
{
    uint32_t mask, nm = 1u << EDS_NPR;
    const char *env = getenv("AVXECM_S2EDS_CFG");
    eds_dcand_t *c = (eds_dcand_t *)malloc((size_t)nm * sizeof(eds_dcand_t)), t;
    int cnt = 0, i, j, k;
    for (mask = 1; mask < nm; mask++)
    {
        int64_t M = 1;
        uint64_t phi = 1;
        int ok = 1;
        for (i = 0; i < EDS_NPR && ok; i++)
            if (mask & (1u << i))
            {
                M *= eds_pr[i];
                phi *= (uint64_t)(eds_pr[i] - 1);
                if (((uint64_t)eds_pr[i] >= B1) || (phi > EDS_MAXPHI))
                    ok = 0;
            }
        if (!ok || (phi < 2))
            continue;
        if ((env != NULL) && (atoll(env) != 2 * M))
            continue;
        c[cnt].D = 2 * M;
        c[cnt].phi = (uint32_t)phi;
        cnt++;
    }
    // insertion sort by phi, then D descending (cnt is a few thousand at most)
    for (i = 1; i < cnt; i++)
    {
        t = c[i];
        for (j = i - 1; (j >= 0) && ((c[j].phi > t.phi) ||
            ((c[j].phi == t.phi) && (c[j].D < t.D))); j--)
            c[j + 1] = c[j];
        c[j + 1] = t;
    }
    if (efficient)
    {
        int64_t dmax = 0;
        for (i = 0, k = 0; i < cnt; i++)
            if (c[i].D > dmax)
            {
                dmax = c[i].D;
                c[k++] = c[i];
            }
        cnt = k;
    }
    *out = c;
    return cnt;
}

// transform lengths for phi: the 3 powers of 2 from the least >= phi + 2
// (within VP_MAX_LOGL; with AVXECM_S2EDS_CFG only the forced one)
static int eds_lcands(uint32_t phi, uint32_t *ls)
{
    const char *env = getenv("AVXECM_S2EDS_CFG"), *cm;
    uint32_t l;
    int k, cnt = 0;
    for (l = 1; l < phi + 2; l <<= 1);
    for (k = 0; k < 3; k++, l <<= 1)
    {
        if (l > (1u << VP_MAX_LOGL))
            break;
        if ((env != NULL) && ((cm = strchr(env, ',')) != NULL) && ((uint32_t)atol(cm + 1) != l))
            continue;
        ls[cnt++] = l;
    }
    return cnt;
}

// memory per thread for (n, phi, l, lean) incl. this thread's share of the
// shared context; *K the NTT prime count
static double eds_cfg_mem(int n, uint32_t phi, uint32_t l, int lean, int threads, int *K,
    double *mem, double *ctxb)
{
    int logl = 0;
    while ((1u << logl) < l) logl++;
    *K = vp_nprimes(n, logl);
    *mem = eds_mem(n, phi, l, *K, lean, ctxb);
    return *mem + *ctxb / threads;
}

// lean modes to try: both, or the one AVXECM_S2EDS_CFG="D,l,lean" forces
static int eds_lean_lo(void)
{
    const char *e = getenv("AVXECM_S2EDS_CFG"), *c;
    if ((e != NULL) && ((c = strchr(e, ',')) != NULL) && ((c = strchr(c + 1, ',')) != NULL))
        return atoi(c + 1) != 0;
    return 0;
}
static int eds_lean_hi(void)
{
    const char *e = getenv("AVXECM_S2EDS_CFG"), *c;
    if ((e != NULL) && ((c = strchr(e, ',')) != NULL) && ((c = strchr(c + 1, ',')) != NULL))
        return atoi(c + 1) != 0;
    return 1;
}

// giant steps of the final shift for [m0, m1] (those below phi/2 + 1 come
// from the home window)
static double eds_G(uint32_t phi, int64_t m0, int64_t m1)
{
    int64_t ms = (m0 > (int64_t)phi / 2 + 1) ? m0 : (int64_t)phi / 2 + 1;
    return (m1 >= ms) ? (double)(m1 + 1 - ms) : 0.0;
}

// least-cost (D, l) for a fixed B2 within the memory limit.  Returns 0 if
// none fits.
static int eds_choose(int n, uint64_t B1, uint64_t B2, int threads, double cap,
    eds_cfg_t *best)
{
    eds_dcand_t *dc;
    int nd = eds_dcands(B1, 0, &dc), i, j, nl, found = 0, forced;
    forced = (getenv("AVXECM_S2EDS_CFG") != NULL);
    best->cost = 1e300;
    for (i = 0; i < nd; i++)
    {
        int64_t m0, m1;
        uint64_t B2c;
        uint32_t ls[3];
        eds_range(dc[i].D, B1, B2, &m0, &m1, &B2c);
        nl = eds_lcands(dc[i].phi, ls);
        for (j = 0; j < 2 * nl; j++)
        {
            double cost, mem, ctxb;
            int K, lean = j & 1;
            if ((lean < eds_lean_lo()) || (lean > eds_lean_hi()))
                continue;
            if ((eds_cfg_mem(n, dc[i].phi, ls[j / 2], lean, threads, &K, &mem, &ctxb) > cap) && !forced)
                continue;
            cost = eds_cost(n, dc[i].phi, eds_G(dc[i].phi, m0, m1), ls[j / 2], K, lean);
            if (cost < best->cost)
            {
                best->cost = cost;
                best->D = dc[i].D;
                best->phi = dc[i].phi;
                best->l = ls[j / 2];
                best->lean = lean;
                best->mem = mem;
                best->ctx = ctxb;
                best->B2 = B2c;
                best->ratio = 0;
                best->digits = 0;
                found = 1;
            }
        }
    }
    free(dc);
    return found;
}

// Automatic B2 (the FFT continuation's criterion, avxecm_stage2fft.c
// s2_auto_B2): for every efficient D and every l that fits, the covered B2
// from the home window alone and then in steps of a quarter block of the
// final shift (an eighth of the count beyond 8 blocks) until stage 2 costs
// 4 stage 1s, the one with the most P(B1, B2) / (T1 + T2) at the factor
// size B1 is usually chosen for.  T1 = c1 B1 template mulmods (predicted,
// avxecm_s2_c1: stage 2 is set up before stage 1 runs).  No Brent-Suyama.
static int eds_auto(int n, uint64_t B1, int threads, double cap, int edw_stage1,
    eds_cfg_t *best)
{
    eds_dcand_t *dc;
    int nd = eds_dcands(B1, 1, &dc), i, j, nl, found = 0, forced;
    double T1 = avxecm_s2_c1(edw_stage1) * (double)B1, ebest = 0;
    double dig = avxecm_s2_target_digits((double)B1);
    forced = (getenv("AVXECM_S2EDS_CFG") != NULL);
    for (i = 0; i < nd; i++)
    {
        int64_t D = dc[i].D, h = D / 2, z = eds_zmax(D), m0, m1, ms;
        uint64_t B2c;
        uint32_t ls[3], phi = dc[i].phi;
        eds_range(D, B1, B1 + 1, &m0, &m1, &B2c);
        ms = (m0 > (int64_t)phi / 2 + 1) ? m0 : (int64_t)phi / 2 + 1;
        nl = eds_lcands(phi, ls);
        for (j = 0; j < 2 * nl; j++)
        {
            uint32_t lj = ls[j / 2];
            double mem, ctxb, Mb = (double)(lj - phi + 1);
            int K, q, lean = j & 1;
            if ((lean < eds_lean_lo()) || (lean > eds_lean_hi()))
                continue;
            if ((eds_cfg_mem(n, phi, lj, lean, threads, &K, &mem, &ctxb) > cap) && !forced)
                continue;
            // q = quarter blocks; q = 0: the home window only
            for (q = 0; ; q = (q < 32) ? q + 1 : q + q / 8)
            {
                double T2, P, e;
                if (q == 0)
                {
                    if (m0 > (int64_t)phi / 2)
                        continue;
                    m1 = (int64_t)phi / 2;
                }
                else
                    m1 = ms + (int64_t)ceil(q * Mb / 4.0) - 1;
                if ((2 * m1 + 1) * h - z <= (int64_t)B1)
                    continue;
                B2c = (uint64_t)((2 * m1 + 1) * h - z);
                if (B2c > (uint64_t)1e15)
                    break;
                T2 = eds_cost(n, phi, eds_G(phi, m0, m1), lj, K, lean);
                if (T2 > 4.0 * T1)
                    break;
                P = avxecm_s2_prob(dig, (double)B1, (double)B2c);
                e = P / (T1 + T2);
                if (e > ebest)
                {
                    ebest = e;
                    best->cost = T2;
                    best->D = D;
                    best->phi = phi;
                    best->l = lj;
                    best->lean = lean;
                    best->mem = mem;
                    best->ctx = ctxb;
                    best->B2 = B2c;
                    best->ratio = T2 / T1;
                    best->digits = dig;
                    found = 1;
                }
            }
        }
    }
    free(dc);
    return found;
}

// ---- setup / plan / free ----

// the configuration for a modulus of n words: automatic B2 (if asked
// for and something fits), else the least-cost one for B2
static int eds_config(int n, uint64_t B1, uint64_t B2, int threads, double mem_mb,
    int *auto_b2, int edw_stage1, eds_cfg_t *cfg)
{
    double cap = mem_mb * 1048576.0;
    if (threads < 1) threads = 1;
    if (*auto_b2 && eds_auto(n, B1, threads, cap, edw_stage1, cfg))
        return 1;
    *auto_b2 = 0;
    if (B2 <= B1)
        return 0;
    return eds_choose(n, B1, B2, threads, cap, cfg);
}

avxecm_s2eds_t *avxecm_s2eds_setup(mpz_t N, uint64_t B1, uint64_t B2,
    int threads, double mem_mb, int auto_b2, int edw_stage1, int verbose)
{
    avxecm_s2eds_t *s;
    eds_cfg_t cfg;
    int n, logl = 0;
    uint64_t B2c;

    if (mpz_even_p(N))
        return NULL;
    if (threads < 1) threads = 1;
    n = (int)((mpz_sizeinbase(N, 2) + 3 + 51) / 52);
    if (n < 2) n = 2;
    if (!eds_config(n, B1, B2, threads, mem_mb, &auto_b2, edw_stage1, &cfg))
        return NULL;
    B2 = cfg.B2;

    s = (avxecm_s2eds_t *)calloc(1, sizeof(avxecm_s2eds_t));
    s->n = n;
    s->threads = threads;
    s->B1 = B1;
    s->D = cfg.D;
    s->h = cfg.D / 2;
    s->phi = cfg.phi;
    s->l = cfg.l;
    s->zmax = eds_zmax(s->D);
    s->ns = eds_summands(s->D, s->sm);
    s->lean = cfg.lean;
    s->mcap = eds_mcap(s->phi, s->l);
    s->mem = cfg.mem;
    s->ctxmem = cfg.ctx;
    s->cost = cfg.cost;
    eds_range(s->D, B1, B2, &s->m0, &s->m1, &B2c);
    s->B2 = B2c;
    mpz_init_set(s->N, N);
    mpz_init(s->R);
    mpz_init(s->R2);
    mpz_init(s->Ri);
    mpz_set_ui(s->R, 1);
    mpz_mul_2exp(s->R, s->R, (mp_bitcnt_t)(52 * n));
    mpz_mul(s->R2, s->R, s->R);
    mpz_mod(s->R2, s->R2, N);
    mpz_invert(s->Ri, s->R, N);
    while ((1u << logl) < s->l) logl++;
    s->ctx = vp_ctx_init(N, n, logl);
    if (s->ctx == NULL)
    {
        avxecm_s2eds_free(s);
        return NULL;
    }
    s->thr = (eds_thread_t *)calloc((size_t)threads, sizeof(eds_thread_t));

    if (verbose > 0)
    {
        // (doubles: exact here, and no 64-bit printf formats to worry about)
        printf("ecm: EDS stage 2: B2 = %1.0f, D = %1.0f, phi(D) = %u, "
            "giant steps %1.0f..%1.0f, transform %u%s, %d NTT primes\n",
            (double)s->B2, (double)s->D, s->phi, (double)s->m0, (double)s->m1,
            s->l, s->lean ? " (lean)" : "", s->ctx->K);
        printf("ecm: EDS stage 2: %1.1f MB/thread + %1.1f MB shared (limit %g MB/thread), "
            "predicted %1.3g mulmods\n",
            s->mem / 1048576.0, s->ctxmem / 1048576.0, mem_mb, s->cost);
        if (auto_b2)
            printf("ecm: EDS stage 2: B2 chosen for the memory limit (target p%1.0f, "
                "predicted stage 2 / stage 1 time %1.2f)\n", cfg.digits, cfg.ratio);
    }
    return s;
}

uint64_t avxecm_s2eds_B2(avxecm_s2eds_t *s)
{
    return s->B2;
}

int avxecm_s2eds_plan(uint32_t nbits, uint64_t B1, uint64_t B2, int threads,
    double mem_mb, int auto_b2, int edw_stage1, uint64_t *B2out)
{
    int n = (int)((nbits + 3 + 51) / 52);
    eds_cfg_t cfg;
    if (n < 2) n = 2;
    if (!eds_config(n, B1, B2, threads, mem_mb, &auto_b2, edw_stage1, &cfg))
        return 0;
    *B2out = cfg.B2;
    return 1;
}

static void eds_thread_free(eds_thread_t *th)
{
    int l;
    if (th->w == NULL)
        return;
    vp_free(th->T); vp_free(th->Inv); vp_free(th->An); vp_free(th->ker);
    if (th->U != NULL) vp_free(th->U);
    vp_free(th->S);
    if (th->S2 != NULL) vp_free(th->S2);
    vp_free(th->R);
    vp_free(th->den); vp_free(th->pre);
    vp_free(th->cx); vp_free(th->cy); vp_free(th->rowbuf);
    vp_free(th->pc); vp_free(th->cv); vp_free(th->cA); vp_free(th->cB);
    for (l = 0; l < 8; l++) mpz_clear(th->found[l]);
    mpz_clear(th->t1);
    mpz_clear(th->t2);
    vp_work_free(th->w);
    th->w = NULL;
}

void avxecm_s2eds_free(avxecm_s2eds_t *s)
{
    int i;
    if (s == NULL) return;
    if (s->thr != NULL)
    {
        for (i = 0; i < s->threads; i++)
            eds_thread_free(&s->thr[i]);
        free(s->thr);
    }
    vp_ctx_free(s->ctx);
    mpz_clear(s->N);
    mpz_clear(s->R);
    mpz_clear(s->R2);
    mpz_clear(s->Ri);
    free(s);
}

static void eds_thread_init(avxecm_s2eds_t *s, eds_thread_t *th)
{
    int n = s->ctx->n, l;
    size_t K = (size_t)s->ctx->K;
    th->w = vp_work_init2(s->ctx, VP_WORK_NTT_ONLY | VP_WORK_NO_NTT);
    th->T = vp_alloc(s->phi, n);
    th->Inv = vp_alloc(s->phi + s->mcap, n);
    th->An = vp_alloc(s->mcap, n);
    th->ker = vp_alloc(s->l, n);
    // x vectors of 8 u64 = x / n coefficients (rounded up)
    th->U = s->lean ? NULL : vp_alloc((K * s->l + (size_t)n - 1) / (size_t)n, n);
    th->S = vp_alloc(((size_t)EDS_GRP * s->l + (size_t)n - 1) / (size_t)n, n);
    th->S2 = s->lean ? vp_alloc(((size_t)EDS_GRP * s->l + (size_t)n - 1) / (size_t)n, n) : NULL;
    th->R = vp_alloc((K * s->mcap + (size_t)n - 1) / (size_t)n, n);
    th->den = vp_alloc(EDS_PROJMAX, n);
    th->pre = vp_alloc(EDS_PROJMAX, n);
    th->cx = vp_alloc(EDS_NCHMAX, n);
    th->cy = vp_alloc(EDS_NCHMAX, n);
    th->rowbuf = vp_alloc(EDS_NCHMAX, n);
    th->pc = vp_alloc(EDS_NPC, n);
    th->cv = vp_alloc(16, n);
    th->cA = vp_alloc(EDS_NCOEF, n);
    th->cB = vp_alloc(EDS_NCOEF, n);
    for (l = 0; l < 8; l++) mpz_init(th->found[l]);
    mpz_init(th->t1);
    mpz_init(th->t2);
}

// ---- the curve ----

// From the backend's Montgomery x-only point (X:Z) and (A+2)/4: affine x0,
// d = x0^3 + A x0^2 + x0, the scaled Weierstrass point and curve
//   X = 9 d x0 + 3 A d, Y = 27 d^2, a = d^2 (81 - 27 A^2), b = d^3 (54 A^3 - 243 A)
// and psi_2..psi_5, 1/psi_2 into th->cv.
static void eds_curve(avxecm_s2eds_t *s, eds_thread_t *th, vec_monty_t *mdata,
    ecm_work *work, ecm_pt *P)
{
    vp_work_t *w = th->w;
    vp_ctx_t *ctx = w->ctx;
    uint64_t *x0 = PC(0), *A = PC(1), *d = PC(2), *t = PC(3), *u = PC(4);
    uint64_t *X2 = PC(5), *X3 = PC(6), *X4 = PC(7), *a2 = PC(8), *v = PC(9), *b2 = PC(10);
    uint64_t *X = CV(CV_X), *Y = CV(CV_Y), *a = CV(CV_A4), *b = CV(CV_B);
    mpz_t Rbi, z;
    int l;

    mpz_init(Rbi);
    mpz_init(z);
    for (l = 0; l < 8; l++)
    {
        // backend Montgomery form (R_b) -> this domain: x R_b^-1 R
        vec_lane_get(mdata, th->t1, mdata->one, l);
        mpz_mod(th->t1, th->t1, s->N);
        if (mpz_invert(Rbi, th->t1, s->N) == 0)
            mpz_set_ui(Rbi, 1);
        // x0 = X / Z (the R_b factors cancel), times R
        vec_lane_get(mdata, th->t1, P->X, l);
        vec_lane_get(mdata, z, P->Z, l);
        mpz_mod(z, z, s->N);
        if (mpz_invert(th->t2, z, s->N) == 0)
        {
            // stage 1 already reached the identity mod a factor
            mpz_mul(th->found[l], th->found[l], z);
            mpz_mod(th->found[l], th->found[l], s->N);
            mpz_set_ui(th->t1, 2);
            mpz_set_ui(th->t2, 1);
        }
        mpz_mul(th->t1, th->t1, th->t2);
        mpz_mul(th->t1, th->t1, s->R);
        mpz_mod(th->t1, th->t1, s->N);
        vp_set(ctx, x0, th->t1, l);
        // A = 4 (A+2)/4 - 2
        vec_lane_get(mdata, th->t1, work->s, l);
        mpz_mul(th->t1, th->t1, Rbi);
        mpz_mul_ui(th->t1, th->t1, 4);
        mpz_sub_ui(th->t1, th->t1, 2);
        mpz_mul(th->t1, th->t1, s->R);
        mpz_mod(th->t1, th->t1, s->N);
        vp_set(ctx, A, th->t1, l);
    }
    mpz_clear(Rbi);
    mpz_clear(z);

    // d = x0 (x0 (x0 + A) + 1)
    vpk_add(ctx, d, x0, A, 1);
    vp_cmul(w, d, d, x0, 1);
    vpk_add(ctx, d, d, w->one, 1);
    vp_cmul(w, d, d, x0, 1);
    // X = d (9 x0 + 3 A), Y = 27 d^2
    eds_mulk(s, th, t, x0, 9);
    eds_mulk(s, th, u, A, 3);
    vpk_add(ctx, t, t, u, 1);
    vp_cmul(w, X, d, t, 1);
    vp_csqr(w, u, d, 1);                    // d^2
    eds_mulk(s, th, Y, u, 27);
    // a = d^2 (81 - 27 A^2)
    vp_csqr(w, t, A, 1);                    // A^2
    eds_mulk(s, th, v, t, -27);
    eds_setc(s, th, a2, 81);
    vpk_add(ctx, v, v, a2, 1);
    vp_cmul(w, a, u, v, 1);
    // b = d^3 A (54 A^2 - 243)
    eds_mulk(s, th, v, t, 54);
    eds_setc(s, th, a2, -243);
    vpk_add(ctx, v, v, a2, 1);
    vp_cmul(w, v, v, A, 1);
    vp_cmul(w, u, u, d, 1);                 // d^3
    vp_cmul(w, b, u, v, 1);

    // psi_2 = 2Y, psi_3 = 3X^4 + 6aX^2 + 12bX - a^2
    vpk_add(ctx, CV(CV_P2), Y, Y, 1);
    vp_csqr(w, X2, X, 1);
    vp_cmul(w, X3, X2, X, 1);
    vp_csqr(w, X4, X2, 1);
    vp_csqr(w, a2, a, 1);
    eds_mulk(s, th, t, X4, 3);
    vp_cmul(w, u, a, X2, 1);
    eds_mulk(s, th, u, u, 6);
    vpk_add(ctx, t, t, u, 1);
    vp_cmul(w, u, b, X, 1);
    eds_mulk(s, th, u, u, 12);
    vpk_add(ctx, t, t, u, 1);
    vpk_sub(ctx, CV(CV_P3), t, a2, 1);
    // psi_4 = 4Y (X^6 + 5aX^4 + 20bX^3 - 5a^2X^2 - 4abX - 8b^2 - a^3)
    vp_csqr(w, t, X3, 1);                   // X^6
    vp_cmul(w, u, a, X4, 1);
    eds_mulk(s, th, u, u, 5);
    vpk_add(ctx, t, t, u, 1);
    vp_cmul(w, u, b, X3, 1);
    eds_mulk(s, th, u, u, 20);
    vpk_add(ctx, t, t, u, 1);
    vp_cmul(w, u, a2, X2, 1);
    eds_mulk(s, th, u, u, 5);
    vpk_sub(ctx, t, t, u, 1);
    vp_cmul(w, u, a, b, 1);
    vp_cmul(w, u, u, X, 1);
    eds_mulk(s, th, u, u, 4);
    vpk_sub(ctx, t, t, u, 1);
    vp_csqr(w, b2, b, 1);
    eds_mulk(s, th, u, b2, 8);
    vpk_sub(ctx, t, t, u, 1);
    vp_cmul(w, u, a2, a, 1);
    vpk_sub(ctx, t, t, u, 1);
    vp_cmul(w, t, t, Y, 1);
    eds_mulk(s, th, CV(CV_P4), t, 4);
    // psi_5 = psi_4 psi_2^3 - psi_3^3
    vp_csqr(w, t, CV(CV_P2), 1);
    vp_cmul(w, t, t, CV(CV_P2), 1);
    vp_cmul(w, t, t, CV(CV_P4), 1);
    vp_csqr(w, u, CV(CV_P3), 1);
    vp_cmul(w, u, u, CV(CV_P3), 1);
    vpk_sub(ctx, CV(CV_P5), t, u, 1);
    // 1/psi_2 (not invertible: 2Q = O mod a factor), -1, -psi_2
    eds_inv(s, th, 1, CV(CV_P2), CV(CV_IP2), PC(11));
    vpk_neg(ctx, CV(CV_M1), w->one, 1);
    vpk_neg(ctx, CV(CV_MP2), CV(CV_P2), 1);
}

// Stage 2 for the 8 curves of one thread (called from
// vec_ecm_stage2_fft_work_fcn after stage 1): the curve, the table
// IF[k] = 1 / prod_{d=1..k} psi_{dD}, Theta_Z on the home window, then
// the giant steps: home-window values below k0 + phi, the final shift
// above.  The product times any factors folded in by failed inversions is
// the lane's result, written to work->stg2acc for the caller's gcd.
int avxecm_s2eds_run(avxecm_s2eds_t *s, int tid, vec_monty_t *mdata, ecm_work *work,
    ecm_pt *P, int verbose)
{
    eds_thread_t *th = &s->thr[tid];
    vp_ctx_t *ctx = s->ctx;
    vp_work_t *w;
    uint64_t *IF, *acc;
    int64_t k0, m, ms;
    uint32_t n = s->phi, k;
    int l;
    struct timeval t0, t1v;

    if (th->w == NULL)
        eds_thread_init(s, th);
    w = th->w;
    th->ncoef = 0;
    th->cnext = 0;
    for (l = 0; l < 8; l++) mpz_set_ui(th->found[l], 1);
    th->pinv = th->ppsi = th->pshift = 0;
    th->ninv = th->npsi = th->nshift = 0;

    gettimeofday(&t0, NULL);
    eds_curve(s, th, mdata, work, P);

    // IF table: psi_{dD}, d = 1 .. phi-1, with inverses, prefix products
    IF = vp_alloc(n, ctx->n);
    eds_copy(ctx, IF, w->one, 1);
    if (n > 1)
    {
        eds_prog(s, th, s->D, s->D, n - 1, th->ker, th->Inv);
        for (k = 1; k < n; k++)
            vp_cmul(w, CO(IF, k), CO(IF, k - 1), CO(th->Inv, k - 1), 1);
    }
    eds_build(s, th, IF);
    k0 = eds_window(n);
    gettimeofday(&t1v, NULL);
    th->tbuild = ytools_difftime(&t0, &t1v);

    // giant steps: the home window directly, then the final shift
    t0 = t1v;
    acc = PC(40);
    eds_copy(ctx, acc, w->one, 1);
    for (m = s->m0; (m <= s->m1) && (m < k0 + (int64_t)n); m++)
        vp_cmul(w, acc, acc, CO(th->T, m - k0), 1);
    ms = (s->m0 > k0 + (int64_t)n) ? s->m0 : k0 + (int64_t)n;
    if (ms <= s->m1)
        eds_shift(s, th, th->T, n, k0, (2 * ms + 1) * s->h, (uint32_t)(s->m1 - ms + 1),
            s->l, 0, IF, eds_sink_acc, acc);
    vp_free(IF);
    gettimeofday(&t1v, NULL);
    th->tfinal = ytools_difftime(&t0, &t1v);

    if (verbose > 1)
        printf("EDS stage 2 (thread %d): build %1.3f s, final shift %1.3f s\n",
            tid, th->tbuild, th->tfinal);
    if (verbose > 2)
        printf("EDS profile: %1.0f inversion batches %1.3f s (mpz part), %1.0f ladders %1.3f s, "
            "%1.0f shifts %1.3f s (incl. final)\n", (double)th->ninv, th->pinv,
            (double)th->npsi, th->ppsi, (double)th->nshift, th->pshift);

    // lane result = found * acc (as a plain integer), into the backend
    // accumulator (only its gcd with N is used)
    for (l = 0; l < 8; l++)
    {
        vp_get(ctx, th->t1, acc, l);
        mpz_mul(th->t1, th->t1, s->Ri);
        mpz_mul(th->t1, th->t1, th->found[l]);
        mpz_mod(th->t1, th->t1, s->N);
        vec_lane_set(mdata, work->stg2acc, th->t1, l);
    }
    return 0;
}

#else

avxecm_s2eds_t *avxecm_s2eds_setup(mpz_t N, uint64_t B1, uint64_t B2,
    int threads, double mem_mb, int auto_b2, int edw_stage1, int verbose)
{
    return NULL;
}
uint64_t avxecm_s2eds_B2(avxecm_s2eds_t *s) { return 0; }
int avxecm_s2eds_plan(uint32_t nbits, uint64_t B1, uint64_t B2, int threads,
    double mem_mb, int auto_b2, int edw_stage1, uint64_t *B2out)
{
    return 0;
}
void avxecm_s2eds_free(avxecm_s2eds_t *s) { }
int avxecm_s2eds_run(avxecm_s2eds_t *s, int tid, vec_monty_t *mdata, ecm_work *work,
    ecm_pt *P, int verbose)
{
    return -1;
}

#endif
