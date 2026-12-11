/*
 * C++ glue shared by the CUDA program (grns_gpu.cu) and the host-only tests
 * (grns_edw_test.cpp): one engine interface over both RNS regimes, and a
 * configured engine + context ("Setup").  The engines call grns_core.h, so
 * host and device results are bit-identical.
 */

#ifndef GRNS_ENG_H
#define GRNS_ENG_H

#include <stdio.h>
#include <stdint.h>
#include <gmp.h>
#include "grns.h"
#include "gmont.h"

#if defined(__CUDACC__) || defined(__HIPCC__)
#define GRNS_HD __host__ __device__
#else
#define GRNS_HD
#endif

struct SEng
{
    grns_s_t P;
    GRNS_HD uint32_t mul(uint32_t *z, const uint32_t *x, const uint32_t *y, int st) const
    { return grns_s_mulmod(&P, z, x, y, st); }
    GRNS_HD void add(uint32_t *z, const uint32_t *x, const uint32_t *y, int st) const
    { grns_s_addmod(&P, z, x, y, st); }
    GRNS_HD void sub(uint32_t *z, const uint32_t *x, const uint32_t *y, int st) const
    { grns_s_submod(&P, z, x, y, st); }
};

struct YEng
{
    grns_y_t P;
    GRNS_HD uint32_t mul(uint32_t *z, const uint32_t *x, const uint32_t *y, int st) const
    { return grns_y_mulmod(&P, z, x, y, st); }
    GRNS_HD void add(uint32_t *z, const uint32_t *x, const uint32_t *y, int st) const
    { grns_y_addmod(&P, z, x, y, st); }
    GRNS_HD void sub(uint32_t *z, const uint32_t *x, const uint32_t *y, int st) const
    { grns_y_submod(&P, z, x, y, st); }
};

struct Cfg
{
    int yao, wb, bits, n;       // n = 0: cost-model choice
    int mont;                   // 1: CIOS Montgomery (gmont.h); L / fs / TPI chosen from bits;
                                // 2: the FP64 engine (52-bit limbs, CDpf); n chosen from bits
};

// one configured engine (host tables) and its context
struct Setup
{
    int yao, nw, k, maxalpha;
    int mont, mL, mfs, mtpi;    // CIOS Montgomery setup (mont = 1, 2): L words, fs, TPI
    int mn;                     // mont = 2: 52-bit limbs
    gmont_ctx *mctx;
    grns_s_fixed_t *sfx; grns_s_ctx_t *sctx;
    grns_y_fixed_t *yfx; grns_y_ctx_t *yctx;
    char name[96];

    bool fixed(const Cfg &c)
    {
        yao = c.yao;
        mont = c.mont;
        mctx = NULL;
        sfx = NULL; sctx = NULL; yfx = NULL; yctx = NULL;
        mn = 0;
        if (mont == 2)
        {
            yao = 0;
            if (!gdpf_choose(c.bits, &mn))
                return false;
            mL = (52 * mn + 31) / 32; mfs = 0; mtpi = 1;
            nw = mL; k = 1; maxalpha = 0;
            sprintf(name, "dpf         %5d bits n=%2d (L=%2d)", c.bits, mn, mL);
            return true;
        }
        if (mont)
        {
            yao = 0;
            if (!gmont_choose(c.bits, &mL, &mfs, &mtpi))
                return false;
            nw = mL; k = 1; maxalpha = 0;
            sprintf(name, "mont        %5d bits L=%2d TPI=%2d fs=%d", c.bits, mL, mtpi, mfs);
            return true;
        }
        if (yao)
        {
            int n = c.n ? c.n : grns_y_choose_n(c.bits, c.wb);
            yfx = n ? grns_y_fixed_init_n(c.bits, c.wb, n) : NULL;
            if (yfx == NULL)
                return false;
            nw = yfx->nwords; k = yfx->k; maxalpha = n + 1;
            sprintf(name, "yao   wb=%d %5d bits n=%2d s=%2d c=%d/%d", c.wb, c.bits, n, yfx->s,
                yfx->cB, yfx->cC);
        }
        else
        {
            sfx = grns_s_fixed_init(c.bits, c.wb);
            if (sfx == NULL)
                return false;
            nw = sfx->nch; k = sfx->k; maxalpha = sfx->nC + 1;
            sprintf(name, "small wb=%d %5d bits K=%3d", c.wb, c.bits, sfx->nB);
        }
        return true;
    }
    // a random odd N of exactly c.bits bits
    bool init(const Cfg &c, gmp_randstate_t rs)
    {
        mpz_t N;
        if (!fixed(c))
            return false;
        mpz_init(N);
        do
        {
            mpz_urandomb(N, rs, (mp_bitcnt_t)c.bits);
            mpz_setbit(N, (mp_bitcnt_t)(c.bits - 1));
            mpz_setbit(N, 0);
            if (mont)
                mctx = mont == 2 ? gmont_ctx_new_dpf(N, mn) : gmont_ctx_new(N, mL, mfs);
            else if (yao)
                yctx = grns_y_ctx_init(yfx, N);
            else
                sctx = grns_s_ctx_init(sfx, N);
        } while (mont ? mctx == NULL : yao ? yctx == NULL : sctx == NULL);
        mpz_clear(N);
        return true;
    }
    // a given N (<= c.bits bits)
    bool init_n(const Cfg &c, mpz_t N)
    {
        if (!fixed(c))
            return false;
        if (mont)
            mctx = mont == 2 ? gmont_ctx_new_dpf(N, mn) : gmont_ctx_new(N, mL, mfs);
        else if (yao)
            yctx = grns_y_ctx_init(yfx, N);
        else
            sctx = grns_s_ctx_init(sfx, N);
        if (mont ? mctx == NULL : yao ? yctx == NULL : sctx == NULL)
        {
            done();
            return false;
        }
        return true;
    }
    void done()
    {
        if (mctx) gmont_ctx_free(mctx);
        mctx = NULL;
        if (yctx) grns_y_ctx_free(yctx);
        if (yfx) grns_y_fixed_free(yfx);
        if (sctx) grns_s_ctx_free(sctx);
        if (sfx) grns_s_fixed_free(sfx);
        sfx = NULL; sctx = NULL; yfx = NULL; yctx = NULL;
    }
    mpz_srcptr N() { return mont ? mctx->N : yao ? yctx->N : sctx->N; }
    void to_monty(uint32_t *x, mpz_t a)
    {
        if (mont) gmont_to_monty(mctx, x, a);
        else if (yao) grns_y_to_monty(yctx, x, a);
        else grns_s_to_monty(sctx, x, a);
    }
    void from_monty(mpz_t a, const uint32_t *x)
    {
        if (mont) gmont_from_monty(mctx, a, x);
        else if (yao) grns_y_from_monty(yctx, a, x);
        else grns_s_from_monty(sctx, a, x);
    }
    MEng m_eng() { MEng e; e.P = mctx->P; return e; }
    int check(const uint32_t *x, int bm) { return yao ? grns_y_check(yctx, x, bm) : grns_s_check(sctx, x, bm); }
    SEng s_eng() { SEng e; e.P = sctx->P; return e; }
    YEng y_eng() { YEng e; e.P = yctx->P; return e; }
};

static inline void lane_put(uint32_t *v, int L, int l, const uint32_t *x, int nw)
{
    for (int i = 0; i < nw; i++)
        v[(size_t)i * L + l] = x[i];
}

static inline void lane_get(uint32_t *x, const uint32_t *v, int L, int l, int nw)
{
    for (int i = 0; i < nw; i++)
        x[i] = v[(size_t)i * L + l];
}

#endif
