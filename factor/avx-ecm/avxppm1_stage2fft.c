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
 * Vectorized FFT stage 2 for the vectorized P+1/P-1 (avxppm1.c).
 * Plan: docs/avxppm1_stage2_fft_plan.md.
 *
 * Stage 1 (vecPPM1_1N_core) leaves 8 Lucas values V_E, one per lane.  For a
 * prime p | N and a base b, b is a P-1 test of p when b^2-4 is a QR mod p
 * and a P+1 test otherwise; the Lucas recurrences V_{2n}=V_n^2-2,
 * V_{m+n}=V_m V_n-V_{m-n} compute V_k = w^k+w^-k purely algebraically, so a
 * single V-based baby/giant root set covers both sides (plan section 11,
 * verified by arith/vecpoly/ecm_tests/lucas_oracle.py).
 *
 * The polynomial work (F = prod(X - V_k), G blocks, H = prod G mod F, the
 * multipoint evaluation) is the AVX-ECM FFT continuation's curve-agnostic
 * vecpoly engine (avxecm_stage2fft.c layer (b), arith/vecpoly).  Only the
 * roots differ: affine Lucas values, so no projective point and no batch
 * inversion (contrast s2_dbl/s2_add/s2_normalize in avxecm_stage2fft.c).
 * Each baby/giant step is ~1 mulmod.
 */

#include "avx_ecm.h"
#include "arith.h"
#include "avxppm1_stage2fft.h"
#include "avxecm_stage2fft.h"
#include "../../arith/vecpoly/vecpoly.h"
#include "ytools.h"
#include <math.h>
#include <string.h>
#include <stdlib.h>
#include <stdio.h>

#ifdef VP_HAVE_KERNELS

typedef struct
{
    vp_work_t *w;
    uint64_t *G, *H, *F, **tree;    // dF coefficients each; F is H unless lean
    vp_modf_t *mf;
    uint64_t *pt;                   // Lucas scratch: 24 coefficients
} pp1s2_thread_t;

struct avxppm1_s2fft_s
{
    vp_ctx_t *ctx;
    int t, kstride, lean;
    uint32_t dF, D, nbaby, chunk;
    uint32_t *baby;                 // the k in S1
    uint64_t j0;
    uint32_t blocks;
    uint64_t B1, B2;
    double mem, ctxmem;
    pp1s2_thread_t *thr;
    int threads;
    mpz_t N, R;                     // arithmetic modulus, 2^(52n)
};

// scratch slots in th->pt
#define PT_TWO  0       // V_0 = 2, Montgomery
#define PT_V1   1       // V_1 = the bridged stage-1 value (8 lanes)
#define PT_V2   2       // V_2
#define PT_VD   3       // V_D (giant step)
#define PT_LA   4       // ladder va
#define PT_LB   5       // ladder vb
#define PT_LC   6       // ladder vab
#define PT_LD   7       // ladder square
#define PT_BM2  8       // baby V_{k-2}
#define PT_BK   9       // baby V_k
#define PT_BP   10      // baby V_{k+2}
#define PT_GA   11      // giant V_{(j-1)D}
#define PT_GB   12      // giant V_{jD}
#define PT_GC   13      // giant V_{(j+1)D}

#define PC(th, i) VP_COEF((th)->w->ctx, (th)->pt, (i))

static void pp1s2_copy(vp_ctx_t *ctx, uint64_t *d, const uint64_t *a)
{
    memcpy(d, a, (size_t)8 * (size_t)ctx->n * sizeof(uint64_t));
}

// R = A^2 - 2  (Lucas duplication; R may alias A).  two = V_0.
static void lv_dup(pp1s2_thread_t *th, uint64_t *R, const uint64_t *A,
    const uint64_t *two)
{
    vp_work_t *w = th->w;
    vp_csqr(w, R, A, 1);
    vpk_sub(w->ctx, R, R, two, 1);
}

// R = A*B - C  (Lucas addition V_{m+n} = V_m V_n - V_{m-n}).  R must be
// distinct from C; R may alias A or B (product computed before the sub).
static void lv_add(pp1s2_thread_t *th, uint64_t *R, const uint64_t *A,
    const uint64_t *B, const uint64_t *C)
{
    vp_work_t *w = th->w;
    vp_cmul(w, R, A, B, 1);
    vpk_sub(w->ctx, R, R, C, 1);
}

// out = V_k given V_1 (one coefficient, 8 lanes), k >= 0.  Montgomery ladder
// on (V_a, V_{a+1}).  Uses PT_LA..PT_LD; out must not be V1 or two.
static void lv_index(pp1s2_thread_t *th, uint64_t *out, const uint64_t *V1,
    uint64_t k, const uint64_t *two)
{
    vp_ctx_t *ctx = th->w->ctx;
    uint64_t *va = PC(th, PT_LA), *vb = PC(th, PT_LB);
    uint64_t *vab = PC(th, PT_LC), *sq = PC(th, PT_LD);
    int b;
    if (k == 0) { pp1s2_copy(ctx, out, two); return; }
    if (k == 1) { pp1s2_copy(ctx, out, V1); return; }
    pp1s2_copy(ctx, va, two);               // V_0
    pp1s2_copy(ctx, vb, V1);                // V_1
    b = 63;
    while (((k >> b) & 1) == 0) b--;
    for (; b >= 0; b--)
    {
        lv_add(th, vab, va, vb, V1);        // V_{2a+1} = V_a V_{a+1} - V_1
        if ((k >> b) & 1)
        {
            lv_dup(th, sq, vb, two);        // V_{2a+2}
            pp1s2_copy(ctx, va, vab);
            pp1s2_copy(ctx, vb, sq);
        }
        else
        {
            lv_dup(th, sq, va, two);        // V_{2a}
            pp1s2_copy(ctx, vb, vab);
            pp1s2_copy(ctx, va, sq);
        }
    }
    pp1s2_copy(ctx, out, va);
}

static void pp1s2_thread_init(avxppm1_s2fft_t *s, pp1s2_thread_t *th)
{
    int n = s->ctx->n, i;
    th->w = vp_work_init(s->ctx);
    th->G = vp_alloc(s->dF, n);
    th->H = vp_alloc(s->dF, n);
    th->F = s->lean ? vp_alloc(s->dF, n) : th->H;
    th->pt = vp_alloc(24, n);
    th->tree = (uint64_t **)malloc((size_t)s->t * sizeof(uint64_t *));
    for (i = 0; i < s->t; i++)
        th->tree[i] = (i % s->kstride == 0) ? vp_alloc(s->dF, n) : NULL;
}

static void pp1s2_thread_free(avxppm1_s2fft_t *s, pp1s2_thread_t *th)
{
    int i;
    if (th->w == NULL) return;
    vp_free(th->G);
    vp_free(th->H);
    if (s->lean) vp_free(th->F);
    vp_free(th->pt);
    for (i = 0; i < s->t; i++)
        if (th->tree[i] != NULL) vp_free(th->tree[i]);
    free(th->tree);
    vp_work_free(th->w);
    th->w = NULL;
}

avxppm1_s2fft_t *avxppm1_s2fft_setup(mpz_t N, uint64_t B1, uint64_t B2,
    int threads, double mem_mb, int auto_b2, int verbose)
{
    avxppm1_s2fft_t *s;
    avxecm_s2fft_params_t pr;

    if (mpz_even_p(N))
        return NULL;
    if (threads < 1) threads = 1;
    if (!avxecm_s2fft_choose(N, B1, B2, threads, mem_mb, auto_b2, &pr))
        return NULL;

    s = (avxppm1_s2fft_t *)calloc(1, sizeof(avxppm1_s2fft_t));
    s->t = pr.t;
    s->kstride = pr.kstride;
    s->lean = pr.lean;
    s->D = pr.D;
    s->dF = pr.dF;
    s->nbaby = pr.nbaby;
    s->chunk = pr.chunk;
    s->j0 = pr.j0;
    s->blocks = pr.blocks;
    s->B1 = pr.B1;
    s->B2 = pr.B2;
    s->mem = pr.mem;
    s->ctxmem = pr.ctxmem;
    s->threads = threads;
    s->baby = pr.baby;              // take ownership (do not params_free)
    mpz_init_set(s->N, N);
    mpz_init(s->R);
    mpz_set_ui(s->R, 1);
    mpz_mul_2exp(s->R, s->R, (mp_bitcnt_t)(52 * pr.n));

    s->ctx = vp_ctx_init(N, pr.n, s->t + 1);
    if (s->ctx == NULL)
    {
        mpz_clear(s->N); mpz_clear(s->R);
        free(s->baby);
        free(s);
        return NULL;
    }
    s->thr = (pp1s2_thread_t *)calloc((size_t)threads, sizeof(pp1s2_thread_t));

    if (verbose > 0)
    {
        printf("pm1: FFT stage 2: B2 = %" PRIu64 ", D = %u, dF = %u (%u baby roots), "
            "%u block%s, %d NTT primes\n",
            s->B2, s->D, s->dF, s->nbaby, s->blocks, s->blocks > 1 ? "s" : "",
            s->ctx->K);
        printf("pm1: FFT stage 2: %1.1f MB/thread + %1.1f MB shared "
            "(limit %g MB/thread)\n",
            s->mem / 1048576.0, s->ctxmem / 1048576.0, mem_mb);
    }
    return s;
}

uint64_t avxppm1_s2fft_B2(avxppm1_s2fft_t *s)
{
    return s->B2;
}

void avxppm1_s2fft_free(avxppm1_s2fft_t *s)
{
    int i;
    if (s == NULL) return;
    if (s->thr != NULL)
    {
        for (i = 0; i < s->threads; i++)
            pp1s2_thread_free(s, &s->thr[i]);
        free(s->thr);
    }
    vp_ctx_free(s->ctx);
    free(s->baby);
    mpz_clear(s->N);
    mpz_clear(s->R);
    free(s);
}

int avxppm1_s2fft_run(avxppm1_s2fft_t *s, int tid, vec_monty_t *mdata,
    vec_bignum_t *vecV, mpz_t *res, int verbose)
{
    pp1s2_thread_t *th = &s->thr[tid];
    vp_ctx_t *ctx = s->ctx;
    vp_work_t *w;
    mpz_t t1, t2, Rbi, Ri;
    uint64_t *two, *V1, *V2, *VD;
    uint32_t i, k, idx;
    int l;
    struct timeval t0, t1v;
    double tb = 0, tg = 0, tf = 0, te = 0;

    if (th->w == NULL)
        pp1s2_thread_init(s, th);
    w = th->w;

    mpz_init(t1);
    mpz_init(t2);
    mpz_init(Rbi);
    mpz_init(Ri);

    two = PC(th, PT_TWO);
    V1 = PC(th, PT_V1);
    V2 = PC(th, PT_V2);
    VD = PC(th, PT_VD);

    // V_0 = 2 in the vecpoly Montgomery domain
    vpk_add(ctx, two, w->one, w->one, 1);

    // bridge each lane's stage-1 Lucas value (Montgomery wrt R_b) into this
    // domain (x R_b^-1 R mod N), modelled on avxecm_s2fft_run
    for (l = 0; l < 8; l++)
    {
        vec_lane_get(mdata, t1, mdata->one, l);     // R_b mod N
        mpz_mod(t1, t1, s->N);
        if (mpz_invert(Rbi, t1, s->N) == 0)
            mpz_set_ui(Rbi, 1);
        mpz_mul(Rbi, Rbi, s->R);
        mpz_mod(Rbi, Rbi, s->N);
        vec_lane_get(mdata, t1, vecV, l);
        mpz_mul(t1, t1, Rbi);
        mpz_mod(t1, t1, s->N);
        vp_set(ctx, V1, t1, l);
    }

    gettimeofday(&t0, NULL);

    // V_2 = V_1^2 - 2
    lv_dup(th, V2, V1, two);

    // ---- baby roots V_k, k in S1, into tree[0] (padded to dF) ----
    {
        uint64_t *Vkm2 = PC(th, PT_BM2), *Vk = PC(th, PT_BK), *Vkp = PC(th, PT_BP);
        pp1s2_copy(ctx, Vk, V1);            // V_1
        pp1s2_copy(ctx, Vkm2, V1);          // V_{-1} = V_1
        idx = 0;
        for (k = 1; k < s->D / 2; k += 2)
        {
            if ((idx < s->nbaby) && (s->baby[idx] == k))
                pp1s2_copy(ctx, VP_COEF(ctx, th->tree[0], idx++),  Vk);
            // V_{k+2} = V_k V_2 - V_{k-2}
            lv_add(th, Vkp, Vk, V2, Vkm2);
            pp1s2_copy(ctx, Vkm2, Vk);
            pp1s2_copy(ctx, Vk, Vkp);
        }
        for (; idx < s->dF; idx++)
            pp1s2_copy(ctx, VP_COEF(ctx, th->tree[0], idx),
                VP_COEF(ctx, th->tree[0], 0));
    }
    vp_from_roots(w, th->F, th->tree, th->tree[0], s->dF);
    th->mf = vp_modf_init(w, th->F, s->dF,
        s->lean ? 0 : VP_MODF_KEEP_INV | VP_MODF_KEEP_F, th->G);
    gettimeofday(&t1v, NULL);
    tb = ytools_difftime(&t0, &t1v);

    // ---- giant roots V_{jD}, j = j0 .. j0 + blocks*dF - 1 ----
    {
        uint64_t *A = PC(th, PT_GA), *B = PC(th, PT_GB), *C = PC(th, PT_GC);
        uint32_t b;
        lv_index(th, VD, V1, s->D, two);
        lv_index(th, A, V1, s->j0 * s->D, two);
        lv_index(th, B, V1, (s->j0 + 1) * s->D, two);
        for (b = 0; b < s->blocks; b++)
        {
            gettimeofday(&t0, NULL);
            for (i = 0; i < s->dF; i++)
            {
                pp1s2_copy(ctx, VP_COEF(ctx, th->G, i), A);
                lv_add(th, C, B, VD, A);        // V_{(j+1)D} = V_{jD} V_D - V_{(j-1)D}
                pp1s2_copy(ctx, A, B);
                pp1s2_copy(ctx, B, C);
            }
            vp_from_roots(w, th->G, NULL, th->G, s->dF);
            gettimeofday(&t1v, NULL);
            tg += ytools_difftime(&t0, &t1v);
            t0 = t1v;
            if (b == 0)
                vp_mod_monic(w, th->mf, th->H, th->G);      // F may be H
            else
                vp_mulmod_monic(w, th->mf, th->H, th->G);
            gettimeofday(&t1v, NULL);
            tf += ytools_difftime(&t0, &t1v);
        }
    }

    // ---- evaluate H at the baby roots, multiply up ----
    gettimeofday(&t0, NULL);
    vp_eval_tree(w, th->mf, th->tree, th->H, th->H, th->G);
    vp_prod(w, th->G, th->H, s->dF);
    gettimeofday(&t1v, NULL);
    te = ytools_difftime(&t0, &t1v);

    // lane result = prod * R^-1 mod N
    mpz_invert(Ri, s->R, s->N);
    for (l = 0; l < 8; l++)
    {
        vp_get(ctx, t1, th->G, l);
        mpz_mul(t1, t1, Ri);
        mpz_mod(res[l], t1, s->N);
    }

    if (verbose > 1)
        printf("pm1: FFT stage 2 (thread %d): F + 1/F %1.3f s, giant roots + G "
            "%1.3f s, H*G mod F %1.3f s, eval %1.3f s\n", tid, tb, tg, tf, te);

    vp_modf_free(th->mf);
    th->mf = NULL;
    mpz_clear(t1);
    mpz_clear(t2);
    mpz_clear(Rbi);
    mpz_clear(Ri);
    return 0;
}

#else

avxppm1_s2fft_t *avxppm1_s2fft_setup(mpz_t N, uint64_t B1, uint64_t B2,
    int threads, double mem_mb, int auto_b2, int verbose)
{
    return NULL;
}
uint64_t avxppm1_s2fft_B2(avxppm1_s2fft_t *s) { return 0; }
int avxppm1_s2fft_run(avxppm1_s2fft_t *s, int tid, vec_monty_t *mdata,
    vec_bignum_t *vecV, mpz_t *res, int verbose) { return -1; }
void avxppm1_s2fft_free(avxppm1_s2fft_t *s) { }

#endif
