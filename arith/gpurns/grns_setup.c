/*
 * GPU-oriented RNS: host setup (GMP), conversions and representation checks.
 * See grns.h.
 */

#include "grns.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

static void die(const char *msg)
{
    fprintf(stderr, "grns: %s\n", msg);
    exit(1);
}

static void *xcalloc(size_t n, size_t sz)
{
    void *p = calloc(n ? n : 1, sz);
    if (p == NULL)
        die("out of memory");
    return p;
}

#define ALLOC32(n) ((uint32_t *)xcalloc((size_t)(n), sizeof(uint32_t)))

static uint64_t gcd64(uint64_t a, uint64_t b)
{
    while (b)
    {
        uint64_t t = a % b;
        a = b;
        b = t;
    }
    return a;
}

// all values here are < 2^32, so the _ui GMP calls are portable (unsigned
// long is at least 32 bits everywhere)
static uint32_t mpz_mod32(mpz_t x, uint32_t m)
{
    return (uint32_t)mpz_fdiv_ui(x, (unsigned long)m);
}

static uint32_t mpz_lowbits(mpz_t x, int wb, mpz_t t)
{
    mpz_fdiv_r_2exp(t, x, (mp_bitcnt_t)wb);     // any sign
    return (uint32_t)mpz_get_ui(t);
}

static uint32_t inv_mod_2wb(mpz_t x, int wb, mpz_t t, mpz_t u)
{
    mpz_set_ui(u, 0);
    mpz_setbit(u, (mp_bitcnt_t)wb);
    if (!mpz_invert(t, x, u))
        die("no inverse mod 2^wb");
    return (uint32_t)mpz_get_ui(t);
}

// X >= 0 into nw wb-bit words; dies if it does not fit
static void words_from_mpz(uint32_t *dst, int nw, mpz_t X, int wb)
{
    mpz_t t, r;
    int k;
    if (mpz_sgn(X) < 0)
        die("negative constant");
    mpz_init_set(t, X);
    mpz_init(r);
    for (k = 0; k < nw; k++)
    {
        mpz_fdiv_r_2exp(r, t, (mp_bitcnt_t)wb);
        dst[k] = (uint32_t)mpz_get_ui(r);
        mpz_fdiv_q_2exp(t, t, (mp_bitcnt_t)wb);
    }
    if (mpz_sgn(t) != 0)
        die("constant does not fit its words");
    mpz_clear(t);
    mpz_clear(r);
}

static void mpz_from_words(mpz_t X, const uint32_t *src, int nw, int stride, int wb)
{
    int k;
    mpz_set_ui(X, 0);
    for (k = nw - 1; k >= 0; k--)
    {
        mpz_mul_2exp(X, X, (mp_bitcnt_t)wb);
        mpz_add_ui(X, X, (unsigned long)src[k * stride]);
    }
}

static uint32_t wmask(int wb)
{
    return (wb == 32) ? 0xffffffffu : ((1u << wb) - 1);
}

// ===========================================================================
// small regime
// ===========================================================================

// FCFS moduli 2^wb - d, d odd ascending (< 2^16), pairwise coprime
static int select_moduli32(uint32_t *dpool, int count, int wb)
{
    uint64_t *m = (uint64_t *)xcalloc((size_t)count, sizeof(uint64_t));
    int n = 0;
    uint64_t d;
    for (d = 1; n < count && d < (1u << 16); d += 2)
    {
        uint64_t cand = ((uint64_t)1 << wb) - d;
        int i, ok = 1;
        for (i = 0; i < n && ok; i++)
            ok = (gcd64(cand, m[i]) == 1);
        if (ok)
        {
            dpool[n] = (uint32_t)d;
            m[n++] = cand;
        }
    }
    free(m);
    return n;
}

grns_s_fixed_t *grns_s_fixed_init(int maxbits, int wb)
{
    grns_s_fixed_t *fx;
    // every modulus is > 2^wb - 2^16 > 2^(wb - 0.001) for wb >= 24
    const double wbe = wb - 0.001;
    int nB, nC, i, j, npool;
    uint32_t *dpool;
    mpz_t t, u, bound, Cj;

    if (wb < 24 || wb > 32)
        die("word width must be 24..32 bits");
    fx = (grns_s_fixed_t *)xcalloc(1, sizeof(grns_s_fixed_t));
    fx->maxbits = maxbits;
    fx->wb = wb;

    // M_B >= h^2 k^2 2^maxbits, k = nB + 2; M_C >= 2 k 2^maxbits
    for (nB = 1; ; nB++)
        if (wbe * nB >= maxbits + 2.0 * log2((double)GRNS_HEADROOM * (nB + 2)) + 1)
            break;
    for (nC = 1; ; nC++)
        if (wbe * nC >= maxbits + log2(2.0 * (nB + 2)) + 1)
            break;
    if (nB > GRNS_S_MAXK || nC > GRNS_S_MAXK)
    {
        free(fx);
        return NULL;
    }

    fx->nB = nB;
    fx->nC = nC;
    fx->nch = nB + nC + 1;
    fx->k = nB + 2;

    npool = nB + nC;
    dpool = ALLOC32(npool);
    if (select_moduli32(dpool, npool, wb) < npool)
        die("not enough moduli 2^wb - d with d < 2^16");

    fx->db = ALLOC32(nB); fx->b = ALLOC32(nB);
    fx->dc = ALLOC32(nC); fx->c = ALLOC32(nC);
    {
        // interleave the pool between B and C, the remainder to the larger base
        int ib = 0, ic = 0, p = 0;
        while (ib < nB || ic < nC)
        {
            if (ib < nB && (ib <= ic || ic >= nC))
                fx->db[ib++] = dpool[p++];
            else
                fx->dc[ic++] = dpool[p++];
        }
    }
    free(dpool);
    for (i = 0; i < nB; i++)
        fx->b[i] = (uint32_t)(((uint64_t)1 << wb) - fx->db[i]);
    for (j = 0; j < nC; j++)
        fx->c[j] = (uint32_t)(((uint64_t)1 << wb) - fx->dc[j]);

    mpz_init(t); mpz_init(u); mpz_init(bound); mpz_init(Cj);
    mpz_init_set_ui(fx->MB, 1);
    mpz_init_set_ui(fx->MC, 1);
    for (i = 0; i < nB; i++)
        mpz_mul_ui(fx->MB, fx->MB, fx->b[i]);
    for (j = 0; j < nC; j++)
        mpz_mul_ui(fx->MC, fx->MC, fx->c[j]);

    mpz_set_ui(bound, (unsigned long)(GRNS_HEADROOM * fx->k));
    mpz_mul(bound, bound, bound);
    mpz_mul_2exp(bound, bound, (mp_bitcnt_t)maxbits);
    if (mpz_cmp(fx->MB, bound) < 0)
        die("M_B bound check failed");
    mpz_set_ui(bound, (unsigned long)(2 * fx->k));
    mpz_mul_2exp(bound, bound, (mp_bitcnt_t)maxbits);
    if (mpz_cmp(fx->MC, bound) < 0)
        die("M_C bound check failed");

    fx->Bi = (mpz_t *)xcalloc((size_t)nB, sizeof(mpz_t));
    fx->Biinv = ALLOC32(nB);
    fx->Cjinv = ALLOC32(nC);
    fx->BtoC = ALLOC32((nC + 1) * nB);
    fx->CtoB = ALLOC32((nB + 1) * nC);
    fx->negMC = ALLOC32(nB);
    fx->cmb = ALLOC32(nC);

    for (i = 0; i < nB; i++)
    {
        mpz_init(fx->Bi[i]);
        mpz_divexact_ui(fx->Bi[i], fx->MB, fx->b[i]);
        mpz_set_ui(u, fx->b[i]);
        mpz_invert(t, fx->Bi[i], u);
        fx->Biinv[i] = (uint32_t)mpz_get_ui(t);
        for (j = 0; j < nC; j++)
            fx->BtoC[j * nB + i] = mpz_mod32(fx->Bi[i], fx->c[j]);
        fx->BtoC[nC * nB + i] = mpz_lowbits(fx->Bi[i], wb, t);
    }
    for (j = 0; j < nC; j++)
    {
        mpz_divexact_ui(Cj, fx->MC, fx->c[j]);
        mpz_set_ui(u, fx->c[j]);
        mpz_invert(t, Cj, u);
        fx->Cjinv[j] = (uint32_t)mpz_get_ui(t);
        for (i = 0; i < nB; i++)
            fx->CtoB[i * nC + j] = mpz_mod32(Cj, fx->b[i]);
        fx->CtoB[nB * nC + j] = mpz_lowbits(Cj, wb, t);
        mpz_invert(t, fx->MB, u);
        mpz_mul(t, t, Cj);
        fx->cmb[j] = mpz_mod32(t, fx->c[j]);
    }
    mpz_neg(t, fx->MC);
    for (i = 0; i < nB; i++)
        fx->negMC[i] = mpz_mod32(t, fx->b[i]);
    fx->MCinv_r = inv_mod_2wb(fx->MC, wb, t, u);
    fx->MBinv_r = inv_mod_2wb(fx->MB, wb, t, u);

    mpz_clear(t); mpz_clear(u); mpz_clear(bound); mpz_clear(Cj);
    return fx;
}

void grns_s_fixed_free(grns_s_fixed_t *fx)
{
    int i;
    for (i = 0; i < fx->nB; i++)
        mpz_clear(fx->Bi[i]);
    free(fx->Bi);
    free(fx->db); free(fx->dc); free(fx->b); free(fx->c);
    free(fx->BtoC); free(fx->CtoB); free(fx->negMC); free(fx->cmb);
    free(fx->Biinv); free(fx->Cjinv);
    mpz_clear(fx->MB); mpz_clear(fx->MC);
    free(fx);
}

double grns_s_cost(const grns_s_fixed_t *fx)
{
    // two extensions plus the 3 channel mulreds per B/C channel pair
    return (double)(fx->nC + 1) * fx->nB + (double)(fx->nB + 1) * fx->nC
        + 2.0 * fx->nB + 2.0 * fx->nC;
}

grns_s_ctx_t *grns_s_ctx_init(grns_s_fixed_t *fx, mpz_t N)
{
    grns_s_ctx_t *ctx;
    int nB = fx->nB, nC = fx->nC, wb = fx->wb, i, j;
    uint32_t *g2, NMBinv_r;
    mpz_t t, u;

    if (mpz_even_p(N) || (int)mpz_sizeinbase(N, 2) > fx->maxbits)
    {
        fprintf(stderr, "grns: N must be odd and < 2^%d\n", fx->maxbits);
        return NULL;
    }
    mpz_init(t); mpz_init(u);
    mpz_gcd(t, N, fx->MB);
    mpz_gcd(u, N, fx->MC);
    if (mpz_cmp_ui(t, 1) != 0 || mpz_cmp_ui(u, 1) != 0)
    {
        mpz_clear(t); mpz_clear(u);
        return NULL;
    }

    ctx = (grns_s_ctx_t *)xcalloc(1, sizeof(grns_s_ctx_t));
    ctx->fx = fx;
    mpz_init_set(ctx->N, N);
    ctx->f1 = ALLOC32(nB);
    ctx->BtoCN = ALLOC32((nC + 1) * nB);
    g2 = ALLOC32(nC);

    for (i = 0; i < nB; i++)
    {
        // |-N^{-1} B_i^{-1}|_{b_i}
        mpz_set_ui(u, fx->b[i]);
        mpz_invert(t, N, u);
        mpz_mul_ui(t, t, fx->Biinv[i]);
        mpz_neg(t, t);
        ctx->f1[i] = mpz_mod32(t, fx->b[i]);
    }
    for (j = 0; j < nC; j++)
    {
        // |N M_B^{-1} C_j^{-1}|_{c_j}
        mpz_set_ui(u, fx->c[j]);
        mpz_invert(t, fx->MB, u);
        mpz_mul(t, t, N);
        mpz_mul_ui(t, t, fx->Cjinv[j]);
        g2[j] = mpz_mod32(t, fx->c[j]);
    }
    mpz_set_ui(u, 0);
    mpz_setbit(u, (mp_bitcnt_t)wb);
    mpz_invert(t, fx->MB, u);
    mpz_mul(t, t, N);
    NMBinv_r = mpz_lowbits(t, wb, t);

    // Gandino: fold g2 into the first extension matrix
    for (j = 0; j < nC; j++)
        for (i = 0; i < nB; i++)
            ctx->BtoCN[j * nB + i] = (uint32_t)(((uint64_t)fx->BtoC[j * nB + i] * g2[j]) % fx->c[j]);
    for (i = 0; i < nB; i++)
        ctx->BtoCN[nC * nB + i] = (fx->BtoC[nC * nB + i] * NMBinv_r) & wmask(wb);
    free(g2);

    mpz_init(ctx->MBmodN);
    mpz_init(ctx->MBinvmodN);
    mpz_mod(ctx->MBmodN, fx->MB, N);
    mpz_invert(ctx->MBinvmodN, fx->MB, N);

    // the parameter block (needed by from_int below only through fx)
    ctx->P.wb = wb;
    ctx->P.mask = wmask(wb);
    ctx->P.nB = nB;
    ctx->P.nC = nC;
    ctx->P.db = fx->db;
    ctx->P.dc = fx->dc;
    ctx->P.f1 = ctx->f1;
    ctx->P.cmb = fx->cmb;
    ctx->P.BtoCN = ctx->BtoCN;
    ctx->P.CtoB = fx->CtoB;
    ctx->P.negMC = fx->negMC;
    ctx->P.MBinv_r = fx->MBinv_r;
    ctx->P.MCinv_r = fx->MCinv_r;

    ctx->subc = ALLOC32(fx->nch);
    mpz_mul_ui(t, N, (unsigned long)(GRNS_SUBMULT * fx->k));
    grns_s_from_int(ctx, ctx->subc, t);
    ctx->P.subc = ctx->subc;

    ctx->one = ALLOC32(fx->nch);
    mpz_set_ui(t, 1);
    grns_s_to_monty(ctx, ctx->one, t);

    mpz_clear(t); mpz_clear(u);
    return ctx;
}

void grns_s_ctx_free(grns_s_ctx_t *ctx)
{
    mpz_clear(ctx->N); mpz_clear(ctx->MBmodN); mpz_clear(ctx->MBinvmodN);
    free(ctx->f1); free(ctx->BtoCN); free(ctx->subc); free(ctx->one);
    free(ctx);
}

void grns_s_from_int(grns_s_ctx_t *ctx, uint32_t *x, mpz_t X)
{
    grns_s_fixed_t *fx = ctx->fx;
    int nB = fx->nB, nC = fx->nC, i, j;
    mpz_t t;
    mpz_init(t);
    for (i = 0; i < nB; i++)
        x[i] = mpz_mod32(X, fx->b[i]);
    for (j = 0; j < nC; j++)
        x[nB + j] = (uint32_t)(((uint64_t)mpz_mod32(X, fx->c[j]) * fx->Cjinv[j]) % fx->c[j]);
    x[nB + nC] = mpz_lowbits(X, fx->wb, t);
    mpz_clear(t);
}

void grns_s_to_int(grns_s_ctx_t *ctx, mpz_t X, const uint32_t *x)
{
    grns_s_fixed_t *fx = ctx->fx;
    int i;
    mpz_t t;
    mpz_init(t);
    mpz_set_ui(X, 0);
    for (i = 0; i < fx->nB; i++)
    {
        uint32_t v = (uint32_t)(((uint64_t)(x[i] % fx->b[i]) * fx->Biinv[i]) % fx->b[i]);
        mpz_mul_ui(t, fx->Bi[i], v);
        mpz_add(X, X, t);
    }
    mpz_mod(X, X, fx->MB);
    mpz_clear(t);
}

void grns_s_to_monty(grns_s_ctx_t *ctx, uint32_t *x, mpz_t a)
{
    mpz_t t;
    mpz_init(t);
    mpz_mul(t, a, ctx->MBmodN);
    mpz_mod(t, t, ctx->N);
    grns_s_from_int(ctx, x, t);
    mpz_clear(t);
}

void grns_s_from_monty(grns_s_ctx_t *ctx, mpz_t a, const uint32_t *x)
{
    grns_s_to_int(ctx, a, x);
    mpz_mul(a, a, ctx->MBinvmodN);
    mpz_mod(a, a, ctx->N);
}

int grns_s_check(grns_s_ctx_t *ctx, const uint32_t *x, int bm)
{
    grns_s_fixed_t *fx = ctx->fx;
    int nB = fx->nB, nC = fx->nC, j, code = 0;
    uint32_t mask = wmask(fx->wb);
    mpz_t X, t;

    for (j = 0; j < fx->nch; j++)
        if (x[j] & ~mask)
            return 1;
    mpz_init(X); mpz_init(t);
    grns_s_to_int(ctx, X, x);
    mpz_mul_ui(t, ctx->N, (unsigned long)bm);
    if (mpz_cmp(X, t) >= 0)
        code |= 2;
    for (j = 0; j < nC; j++)
    {
        uint32_t e = (uint32_t)(((uint64_t)mpz_mod32(X, fx->c[j]) * fx->Cjinv[j]) % fx->c[j]);
        if (e != x[nB + j] % fx->c[j])
            code |= 4;
    }
    if (mpz_lowbits(X, fx->wb, t) != x[nB + nC])
        code |= 8;
    mpz_clear(X); mpz_clear(t);
    return code;
}

// ===========================================================================
// Yao regime
// ===========================================================================

static int capacity_s(int maxbits, int wb, int n)
{
    int s;
    for (s = 1; ; s++)
        if ((double)n * wb * s - 0.01 >= maxbits + 2.0 * log2((double)GRNS_HEADROOM * (n + 2)) + 1)
            return s;
}

// Store constants full[a][o] (a = summed index, o = output channel) in
// words of wb bits.  Per output, the common trailing zeros are shifted out
// when that saves a word.  Returns the words per constant (max over
// outputs); *vfull / *vstored get the max bit lengths.
static int fit_constants(uint32_t **out, uint32_t *z, mpz_t full[GRNS_YN][GRNS_YN],
    int n, int wb, int *vfull, int *vstored, int *shifted)
{
    int a, o, cw = 0, words[GRNS_YN];
    mpz_t v;
    mpz_init(v);
    *vfull = *vstored = 0;
    for (o = 0; o < n; o++)
    {
        int zmin = 1 << 30, bu = 0, bs = 0, wu, ws;
        for (a = 0; a < n; a++)
        {
            int bits = (int)mpz_sizeinbase(full[a][o], 2);
            int tz = (int)mpz_scan1(full[a][o], 0);
            if (bits > bu)
                bu = bits;
            if (tz < zmin)
                zmin = tz;
        }
        for (a = 0; a < n; a++)
        {
            mpz_tdiv_q_2exp(v, full[a][o], (mp_bitcnt_t)zmin);
            if ((int)mpz_sizeinbase(v, 2) > bs)
                bs = (int)mpz_sizeinbase(v, 2);
        }
        wu = (bu + wb - 1) / wb;
        ws = (bs + wb - 1) / wb;
        if (ws < wu)
        {
            z[o] = (uint32_t)zmin;
            words[o] = ws;
            *shifted = 1;
            if (bs > *vstored) *vstored = bs;
        }
        else
        {
            z[o] = 0;
            words[o] = wu;
            if (bu > *vstored) *vstored = bu;
        }
        if (bu > *vfull)
            *vfull = bu;
        if (words[o] > cw)
            cw = words[o];
    }
    if (cw > GRNS_Y_MAXC)
    {
        mpz_clear(v);
        return 0;
    }
    *out = ALLOC32(n * n * cw);
    for (a = 0; a < n; a++)
        for (o = 0; o < n; o++)
        {
            mpz_tdiv_q_2exp(v, full[a][o], (mp_bitcnt_t)z[o]);
            words_from_mpz(*out + (a * n + o) * cw, cw, v, wb);
        }
    mpz_clear(v);
    return cw;
}

static void yfixed_alloc_mpz(grns_y_fixed_t *fx)
{
    int i;
    for (i = 0; i < GRNS_YN; i++)
    {
        mpz_init(fx->b[i]); mpz_init(fx->c[i]);
        mpz_init(fx->g1_c[i]); mpz_init(fx->Cjinv_c[i]);
        mpz_init(fx->Bi[i]); mpz_init(fx->Biinv_b[i]);
        mpz_init(fx->negMC_b[i]); mpz_init(fx->K_b[i]);
    }
    mpz_init(fx->MB); mpz_init(fx->MC); mpz_init(fx->two_w);
}

grns_y_fixed_t *grns_y_fixed_init_n(int maxbits, int wb, int n)
{
    grns_y_fixed_t *fx;
    mpz_t pool[2 * GRNS_YN], full[GRNS_YN][GRNS_YN], t, u, bound;
    uint32_t dpool[2 * GRNS_YN];
    int s, i, j, k, cnt, okB, okC, kbits;
    uint64_t d;

    if (n < 2 || n > GRNS_YN || wb < 24 || wb > 32)
        return NULL;
    s = capacity_s(maxbits, wb, n);
    if (s > GRNS_Y_MAXS)
        return NULL;

    fx = (grns_y_fixed_t *)xcalloc(1, sizeof(grns_y_fixed_t));
    yfixed_alloc_mpz(fx);
    mpz_init(t); mpz_init(u); mpz_init(bound);
    for (i = 0; i < GRNS_YN; i++)
        for (j = 0; j < GRNS_YN; j++)
            mpz_init(full[i][j]);

    fx->maxbits = maxbits;
    fx->wb = wb;
    fx->n = n;
    fx->s = s;
    fx->w = wb * s;
    fx->k = n + 2;
    fx->nwords = 2 * n * s + 1;
    fx->rword = 2 * n * s;
    mpz_setbit(fx->two_w, (mp_bitcnt_t)fx->w);

    // FCFS: 2^w - d, d odd ascending, pairwise coprime
    for (cnt = 0, d = 1; cnt < 2 * n; d += 2)
    {
        int good = 1;
        mpz_sub_ui(t, fx->two_w, (unsigned long)d);
        for (i = 0; i < cnt && good; i++)
        {
            mpz_gcd(u, t, pool[i]);
            good = (mpz_cmp_ui(u, 1) == 0);
        }
        if (good)
        {
            mpz_init_set(pool[cnt], t);
            dpool[cnt++] = (uint32_t)d;
        }
    }
    // split: B gets the smaller offsets (uniform constant signs)
    mpz_set_ui(fx->MB, 1);
    mpz_set_ui(fx->MC, 1);
    for (i = 0; i < n; i++)
    {
        fx->db[i] = dpool[i];
        fx->dc[i] = dpool[n + i];
        mpz_set(fx->b[i], pool[i]);
        mpz_set(fx->c[i], pool[n + i]);
        mpz_mul(fx->MB, fx->MB, fx->b[i]);
        mpz_mul(fx->MC, fx->MC, fx->c[i]);
    }
    for (i = 0; i < 2 * n; i++)
        mpz_clear(pool[i]);

    mpz_set_ui(bound, (unsigned long)(GRNS_HEADROOM * fx->k));
    mpz_mul(bound, bound, bound);
    mpz_mul_2exp(bound, bound, (mp_bitcnt_t)maxbits);
    if (mpz_cmp(fx->MB, bound) < 0)
        die("Yao M_B bound check failed");
    mpz_set_ui(bound, (unsigned long)(2 * fx->k));
    mpz_mul_2exp(bound, bound, (mp_bitcnt_t)maxbits);
    if (mpz_cmp(fx->MC, bound) < 0)
        die("Yao M_C bound check failed");

    // first extension: full[i][j] = prod_{k!=i} (dc_j - db_k) == |B_i|_{c_j}
    for (i = 0; i < n; i++)
    {
        mpz_divexact(fx->Bi[i], fx->MB, fx->b[i]);
        for (j = 0; j < n; j++)
        {
            mpz_set_ui(full[i][j], 1);
            for (k = 0; k < n; k++)
                if (k != i)
                    mpz_mul_ui(full[i][j], full[i][j], (unsigned long)(fx->dc[j] - fx->db[k]));
            mpz_sub(u, full[i][j], fx->Bi[i]);
            if (!mpz_divisible_p(u, fx->c[j]))
                die("first extension constant mismatch");
        }
    }
    okB = fit_constants(&fx->Bt, fx->zB, full, n, wb, &fx->vB, &fx->vBt, &fx->shifted);

    // second extension: full[j][i] = prod_{k!=j} (dc_k - db_i), and
    // |C_j|_{b_i} == (-1)^(n-1) full[j][i]
    fx->cneg = (n - 1) & 1;
    for (j = 0; j < n; j++)
    {
        mpz_t Cj;
        mpz_init(Cj);
        mpz_divexact(Cj, fx->MC, fx->c[j]);
        for (i = 0; i < n; i++)
        {
            mpz_set_ui(full[j][i], 1);
            for (k = 0; k < n; k++)
                if (k != j)
                    mpz_mul_ui(full[j][i], full[j][i], (unsigned long)(fx->dc[k] - fx->db[i]));
            if (fx->cneg)
                mpz_add(u, full[j][i], Cj);
            else
                mpz_sub(u, full[j][i], Cj);
            if (!mpz_divisible_p(u, fx->b[i]))
                die("second extension constant mismatch");
        }
        fx->Cr[j] = mpz_lowbits(Cj, wb, t);
        mpz_invert(fx->Cjinv_c[j], Cj, fx->c[j]);
        mpz_invert(fx->g1_c[j], fx->MB, fx->c[j]);
        mpz_mul(fx->g1_c[j], fx->g1_c[j], Cj);
        mpz_mod(fx->g1_c[j], fx->g1_c[j], fx->c[j]);
        mpz_clear(Cj);
    }
    okC = fit_constants(&fx->Ct, fx->zC, full, n, wb, &fx->vC, &fx->vCt, &fx->shifted);

    for (i = 0; i < GRNS_YN; i++)
        for (j = 0; j < GRNS_YN; j++)
            mpz_clear(full[i][j]);

    if (!okB || !okC)
    {
        mpz_clear(t); mpz_clear(u); mpz_clear(bound);
        grns_y_fixed_free(fx);
        return NULL;
    }
    fx->cB = okB;
    fx->cC = okC;

    // K_i = ceil(2^(w + vC + ceil(log2 n)) / b_i) b_i > sum_j xi'_j |C_j|~
    kbits = fx->w + fx->vC + (int)ceil(log2((double)n));
    fx->kw = (kbits + 1 + wb - 1) / wb;
    fx->Kb = ALLOC32(n * fx->kw);
    fx->negMC = ALLOC32(n * s);
    for (i = 0; i < n; i++)
    {
        fx->Br[i] = mpz_lowbits(fx->Bi[i], wb, t);
        mpz_invert(fx->Biinv_b[i], fx->Bi[i], fx->b[i]);
        mpz_neg(t, fx->MC);
        mpz_mod(fx->negMC_b[i], t, fx->b[i]);
        words_from_mpz(fx->negMC + i * s, s, fx->negMC_b[i], wb);

        mpz_set_ui(t, 0);
        mpz_setbit(t, (mp_bitcnt_t)kbits);
        mpz_cdiv_q(fx->K_b[i], t, fx->b[i]);
        mpz_mul(fx->K_b[i], fx->K_b[i], fx->b[i]);
        words_from_mpz(fx->Kb + i * fx->kw, fx->kw, fx->K_b[i], wb);
    }
    fx->MBinv_r = inv_mod_2wb(fx->MB, wb, t, u);
    fx->MCinv_r = inv_mod_2wb(fx->MC, wb, t, u);

    mpz_clear(t); mpz_clear(u); mpz_clear(bound);
    return fx;
}

void grns_y_fixed_free(grns_y_fixed_t *fx)
{
    int i;
    for (i = 0; i < GRNS_YN; i++)
    {
        mpz_clear(fx->b[i]); mpz_clear(fx->c[i]);
        mpz_clear(fx->g1_c[i]); mpz_clear(fx->Cjinv_c[i]);
        mpz_clear(fx->Bi[i]); mpz_clear(fx->Biinv_b[i]);
        mpz_clear(fx->negMC_b[i]); mpz_clear(fx->K_b[i]);
    }
    mpz_clear(fx->MB); mpz_clear(fx->MC); mpz_clear(fx->two_w);
    free(fx->Bt); free(fx->Ct); free(fx->negMC); free(fx->Kb);
    free(fx);
}

double grns_y_cost(const grns_y_fixed_t *fx)
{
    // 5 s x s channel products per channel pair (x y and the rotated
    // constant products f1, g1, g2: the a*G1 and q*G2 products are 2 of the
    // 5), two n x n extensions of s x c words, alpha' * |-M_C| (s per i)
    double n = fx->n, s = fx->s;
    return 5.0 * n * s * s + n * n * s * (fx->cB + fx->cC) + n * s;
}

int grns_y_choose_n(int maxbits, int wb)
{
    int n, best = 0;
    double bestc = 1e300;
    for (n = 2; n <= GRNS_YN; n++)
    {
        grns_y_fixed_t *fx = grns_y_fixed_init_n(maxbits, wb, n);
        if (fx == NULL)
            continue;
        if (grns_y_cost(fx) < bestc)
        {
            bestc = grns_y_cost(fx);
            best = n;
        }
        grns_y_fixed_free(fx);
    }
    return best;
}

// tab[k] = f 2^(wb k) mod m, k < s, s words each
static void rotations(uint32_t *tab, mpz_t f, mpz_t m, int s, int wb)
{
    mpz_t t;
    int k;
    mpz_init(t);
    for (k = 0; k < s; k++)
    {
        mpz_mul_2exp(t, f, (mp_bitcnt_t)(wb * k));
        mpz_mod(t, t, m);
        words_from_mpz(tab + k * s, s, t, wb);
    }
    mpz_clear(t);
}

static void y_get_ch(grns_y_fixed_t *fx, mpz_t X, const uint32_t *x, int base, int ch)
{
    mpz_from_words(X, x + (base * fx->n + ch) * fx->s, fx->s, 1, fx->wb);
}

grns_y_ctx_t *grns_y_ctx_init(grns_y_fixed_t *fx, mpz_t N)
{
    grns_y_ctx_t *ctx;
    int n = fx->n, s = fx->s, wb = fx->wb, i;
    mpz_t t, u, f;

    if (mpz_even_p(N) || (int)mpz_sizeinbase(N, 2) > fx->maxbits)
    {
        fprintf(stderr, "grns: N must be odd and < 2^%d\n", fx->maxbits);
        return NULL;
    }
    mpz_init(t); mpz_init(u); mpz_init(f);
    mpz_gcd(t, N, fx->MB);
    mpz_gcd(u, N, fx->MC);
    if (mpz_cmp_ui(t, 1) != 0 || mpz_cmp_ui(u, 1) != 0)
    {
        mpz_clear(t); mpz_clear(u); mpz_clear(f);
        return NULL;
    }

    ctx = (grns_y_ctx_t *)xcalloc(1, sizeof(grns_y_ctx_t));
    ctx->fx = fx;
    mpz_init_set(ctx->N, N);
    ctx->F1 = ALLOC32(n * s * s);
    ctx->G1 = ALLOC32(n * s * s);
    ctx->G2 = ALLOC32(n * s * s);
    ctx->Eb = ALLOC32(n * (s + 1));
    ctx->Ec = ALLOC32(n * (s + 1));

    // BrN_i = |B_i|_r N M_B^{-1} mod 2^wb
    mpz_set_ui(u, 0);
    mpz_setbit(u, (mp_bitcnt_t)wb);
    mpz_invert(t, fx->MB, u);
    mpz_mul(t, t, N);
    for (i = 0; i < n; i++)
    {
        mpz_mul_ui(u, t, fx->Br[i]);
        ctx->BrN[i] = mpz_lowbits(u, wb, u);
    }

    for (i = 0; i < n; i++)
    {
        // f1_i = |-N^{-1} B_i^{-1}|_{b_i}
        mpz_invert(f, N, fx->b[i]);
        mpz_mul(f, f, fx->Biinv_b[i]);
        mpz_neg(f, f);
        mpz_mod(f, f, fx->b[i]);
        rotations(ctx->F1 + i * s * s, f, fx->b[i], s, wb);

        rotations(ctx->G1 + i * s * s, fx->g1_c[i], fx->c[i], s, wb);

        // g2_j = |N M_B^{-1} C_j^{-1}|_{c_j}
        mpz_invert(f, fx->MB, fx->c[i]);
        mpz_mul(f, f, N);
        mpz_mul(f, f, fx->Cjinv_c[i]);
        mpz_mod(f, f, fx->c[i]);
        rotations(ctx->G2 + i * s * s, f, fx->c[i], s, wb);
    }

    mpz_init(ctx->MBmodN);
    mpz_init(ctx->MBinvmodN);
    mpz_mod(ctx->MBmodN, fx->MB, N);
    mpz_invert(ctx->MBinvmodN, fx->MB, N);

    ctx->subc = ALLOC32(fx->nwords);
    mpz_mul_ui(t, N, (unsigned long)(GRNS_SUBMULT * fx->k));
    grns_y_from_int(ctx, ctx->subc, t);
    for (i = 0; i < n; i++)
    {
        // E = subconst channel + 2m
        y_get_ch(fx, t, ctx->subc, 0, i);
        mpz_addmul_ui(t, fx->b[i], 2);
        words_from_mpz(ctx->Eb + i * (s + 1), s + 1, t, wb);
        y_get_ch(fx, t, ctx->subc, 1, i);
        mpz_addmul_ui(t, fx->c[i], 2);
        words_from_mpz(ctx->Ec + i * (s + 1), s + 1, t, wb);
    }

    ctx->P.wb = wb;
    ctx->P.mask = wmask(wb);
    ctx->P.n = n;
    ctx->P.s = s;
    ctx->P.cB = fx->cB;
    ctx->P.cC = fx->cC;
    ctx->P.kw = fx->kw;
    ctx->P.cneg = fx->cneg;
    ctx->P.db = fx->db;
    ctx->P.dc = fx->dc;
    ctx->P.zB = fx->zB;
    ctx->P.zC = fx->zC;
    ctx->P.Bt = fx->Bt;
    ctx->P.Ct = fx->Ct;
    ctx->P.F1 = ctx->F1;
    ctx->P.G1 = ctx->G1;
    ctx->P.G2 = ctx->G2;
    ctx->P.negMC = fx->negMC;
    ctx->P.Kb = fx->Kb;
    ctx->P.Eb = ctx->Eb;
    ctx->P.Ec = ctx->Ec;
    ctx->P.BrN = ctx->BrN;
    ctx->P.Cr = fx->Cr;
    ctx->P.subr = ctx->subc[fx->rword];
    ctx->P.MBinv_r = fx->MBinv_r;
    ctx->P.MCinv_r = fx->MCinv_r;

    ctx->one = ALLOC32(fx->nwords);
    mpz_set_ui(t, 1);
    grns_y_to_monty(ctx, ctx->one, t);

    mpz_clear(t); mpz_clear(u); mpz_clear(f);
    return ctx;
}

void grns_y_ctx_free(grns_y_ctx_t *ctx)
{
    mpz_clear(ctx->N); mpz_clear(ctx->MBmodN); mpz_clear(ctx->MBinvmodN);
    free(ctx->F1); free(ctx->G1); free(ctx->G2);
    free(ctx->Eb); free(ctx->Ec);
    free(ctx->subc); free(ctx->one);
    free(ctx);
}

void grns_y_from_int(grns_y_ctx_t *ctx, uint32_t *x, mpz_t X)
{
    grns_y_fixed_t *fx = ctx->fx;
    int n = fx->n, s = fx->s, i;
    mpz_t t;
    mpz_init(t);
    for (i = 0; i < n; i++)
    {
        mpz_mod(t, X, fx->b[i]);
        words_from_mpz(x + i * s, s, t, fx->wb);
        mpz_mod(t, X, fx->c[i]);
        mpz_mul(t, t, fx->Cjinv_c[i]);
        mpz_mod(t, t, fx->c[i]);
        words_from_mpz(x + (n + i) * s, s, t, fx->wb);
    }
    x[fx->rword] = mpz_lowbits(X, fx->wb, t);
    mpz_clear(t);
}

void grns_y_to_int(grns_y_ctx_t *ctx, mpz_t X, const uint32_t *x)
{
    grns_y_fixed_t *fx = ctx->fx;
    int i;
    mpz_t t;
    mpz_init(t);
    mpz_set_ui(X, 0);
    for (i = 0; i < fx->n; i++)
    {
        y_get_ch(fx, t, x, 0, i);
        mpz_mul(t, t, fx->Biinv_b[i]);
        mpz_mod(t, t, fx->b[i]);
        mpz_addmul(X, t, fx->Bi[i]);
    }
    mpz_mod(X, X, fx->MB);
    mpz_clear(t);
}

void grns_y_to_monty(grns_y_ctx_t *ctx, uint32_t *x, mpz_t a)
{
    mpz_t t;
    mpz_init(t);
    mpz_mul(t, a, ctx->MBmodN);
    mpz_mod(t, t, ctx->N);
    grns_y_from_int(ctx, x, t);
    mpz_clear(t);
}

void grns_y_from_monty(grns_y_ctx_t *ctx, mpz_t a, const uint32_t *x)
{
    grns_y_to_int(ctx, a, x);
    mpz_mul(a, a, ctx->MBinvmodN);
    mpz_mod(a, a, ctx->N);
}

int grns_y_check(grns_y_ctx_t *ctx, const uint32_t *x, int bm)
{
    grns_y_fixed_t *fx = ctx->fx;
    uint32_t mask = wmask(fx->wb);
    int j, code = 0;
    mpz_t X, t, u;

    for (j = 0; j < fx->nwords; j++)
        if (x[j] & ~mask)
            return 1;
    mpz_init(X); mpz_init(t); mpz_init(u);
    grns_y_to_int(ctx, X, x);
    mpz_mul_ui(t, ctx->N, (unsigned long)bm);
    if (mpz_cmp(X, t) >= 0)
        code |= 2;
    for (j = 0; j < fx->n; j++)
    {
        y_get_ch(fx, u, x, 1, j);
        mpz_mod(u, u, fx->c[j]);
        mpz_mod(t, X, fx->c[j]);
        mpz_mul(t, t, fx->Cjinv_c[j]);
        mpz_mod(t, t, fx->c[j]);
        if (mpz_cmp(t, u) != 0)
            code |= 4;
    }
    if (mpz_lowbits(X, fx->wb, t) != x[fx->rword])
        code |= 8;
    mpz_clear(X); mpz_clear(t); mpz_clear(u);
    return code;
}
