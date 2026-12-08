/*
 * Tests of the word-generic RNS core (grns_core.h) against GMP.
 *   grns_test [iterations] [seed]     mul/sqr/add/sub chains, worst-case
 *                                     inputs, bounds, representation checks,
 *                                     strided (lane-interleaved) layout
 *   grns_test consts                  Yao constant widths and MAC counts
 */

#include "grns.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

// ---------------------------------------------------------------------------
// a regime-neutral wrapper so one test body covers both regimes
// ---------------------------------------------------------------------------

typedef struct
{
    int yao;
    grns_s_ctx_t *s;
    grns_y_ctx_t *y;
    int nw, k, maxalpha;
    mpz_t *N, *MBinvmodN;
} eng_t;

static uint32_t e_mul(eng_t *e, uint32_t *z, const uint32_t *x, const uint32_t *y, int st)
{
    return e->yao ? grns_y_mulmod(&e->y->P, z, x, y, st) : grns_s_mulmod(&e->s->P, z, x, y, st);
}
static void e_add(eng_t *e, uint32_t *z, const uint32_t *x, const uint32_t *y)
{
    if (e->yao) grns_y_addmod(&e->y->P, z, x, y, 1); else grns_s_addmod(&e->s->P, z, x, y, 1);
}
static void e_sub(eng_t *e, uint32_t *z, const uint32_t *x, const uint32_t *y)
{
    if (e->yao) grns_y_submod(&e->y->P, z, x, y, 1); else grns_s_submod(&e->s->P, z, x, y, 1);
}
static void e_to_monty(eng_t *e, uint32_t *x, mpz_t a)
{
    if (e->yao) grns_y_to_monty(e->y, x, a); else grns_s_to_monty(e->s, x, a);
}
static void e_from_monty(eng_t *e, mpz_t a, const uint32_t *x)
{
    if (e->yao) grns_y_from_monty(e->y, a, x); else grns_s_from_monty(e->s, a, x);
}
static void e_from_int(eng_t *e, uint32_t *x, mpz_t a)
{
    if (e->yao) grns_y_from_int(e->y, x, a); else grns_s_from_int(e->s, x, a);
}
static int e_check(eng_t *e, const uint32_t *x, int bm)
{
    return e->yao ? grns_y_check(e->y, x, bm) : grns_s_check(e->s, x, bm);
}

static const char *cfg = "";
static int fails = 0;

static void fail(const char *what, const char *why, int iter)
{
    if (fails < 20)
        printf("  FAIL %s %s: %s (iter %d)\n", cfg, what, why, iter);
    fails++;
}

// value mod N and representation (bound bm*N) of an output
static void expect(eng_t *e, const uint32_t *x, mpz_t want, int bm, const char *what, int iter)
{
    mpz_t a;
    int code;
    mpz_init(a);
    e_from_monty(e, a, x);
    if (mpz_cmp(a, want) != 0)
        fail(what, "wrong value mod N", iter);
    code = e_check(e, x, bm);
    if (code)
    {
        char buf[64];
        sprintf(buf, "representation check code %d", code);
        fail(what, buf, iter);
    }
    mpz_clear(a);
}

static void alpha_ok(eng_t *e, uint32_t alpha, const char *what, int iter)
{
    if (alpha > (uint32_t)e->maxalpha)
        fail(what, "alpha' out of range", iter);
}

#define LANES 5     // odd, so a stride bug can't hide behind a power of two

static void run(eng_t *e, int bits, int iters, gmp_randstate_t rs)
{
    mpz_t N, a, b, m, t, u;
    uint32_t *x, *y, *z, *w, *vx, *vy, *vz, *ref;
    uint32_t al;
    int it, nw = e->nw, l, i;

    mpz_init_set(N, *e->N);
    mpz_init(a); mpz_init(b); mpz_init(m); mpz_init(t); mpz_init(u);
    x = calloc(nw, 4); y = calloc(nw, 4); z = calloc(nw, 4); w = calloc(nw, 4);
    vx = calloc((size_t)nw * LANES, 4); vy = calloc((size_t)nw * LANES, 4);
    vz = calloc((size_t)nw * LANES, 4); ref = calloc((size_t)nw * LANES, 4);

    for (it = 0; it < iters; it++)
    {
        mpz_urandomm(a, rs, N);
        mpz_urandomm(b, rs, N);
        e_to_monty(e, x, a);
        e_to_monty(e, y, b);

        al = e_mul(e, z, x, y, 1);
        alpha_ok(e, al, "mul", it);
        mpz_mul(m, a, b); mpz_mod(m, m, N);
        expect(e, z, m, e->k, "mul", it);

        // aliasing: z = z^2
        memcpy(w, z, (size_t)nw * 4);
        al = e_mul(e, w, w, w, 1);
        alpha_ok(e, al, "sqr", it);
        mpz_mul(t, m, m); mpz_mod(t, t, N);
        expect(e, w, t, e->k, "sqr", it);

        // (z + w)(z - w), inputs < 2kN and < kN + 2kN + kN
        e_add(e, x, z, w);
        e_sub(e, y, z, w);
        expect(e, x, (mpz_add(u, m, t), mpz_mod(u, u, N), u), 2 * e->k, "add", it);
        mpz_sub(u, m, t); mpz_mod(u, u, N);
        expect(e, y, u, 4 * e->k, "sub", it);
        al = e_mul(e, z, x, y, 1);
        alpha_ok(e, al, "add/sub/mul", it);
        mpz_add(a, m, t); mpz_sub(b, m, t);
        mpz_mul(u, a, b); mpz_mod(u, u, N);
        expect(e, z, u, e->k, "add/sub/mul", it);

        // Edwards-like chain: (x + y)^2 - x^2 - y^2 + 2 z^2 with lazy sums
        // (the deepest RNS add/sub pattern of edw_dbl, product inputs < 8kN)
        {
            uint32_t *s1 = calloc(nw, 4), *s2 = calloc(nw, 4), *s3 = calloc(nw, 4);
            mpz_t A, B;
            mpz_init(A); mpz_init(B);
            mpz_urandomm(A, rs, N); mpz_urandomm(B, rs, N);
            e_to_monty(e, x, A); e_to_monty(e, y, B);
            e_mul(e, x, x, x, 1);           // A^2 in [0, kN)  (as a product output)
            e_mul(e, y, y, y, 1);
            e_add(e, s1, x, y);             // H = A + B < 2kN
            e_sub(e, s2, x, y);             // G = A - B < 3kN
            e_add(e, s3, s1, s2);           // H + G < 5kN  -> product input
            al = e_mul(e, z, s3, s1, 1);    // (H + G) H
            alpha_ok(e, al, "edw chain", it);
            mpz_mul(A, A, A); mpz_mul(B, B, B);
            mpz_add(t, A, B); mpz_sub(u, A, B); mpz_add(u, u, t);
            mpz_mul(u, u, t); mpz_mod(u, u, N);
            expect(e, z, u, e->k, "edw chain", it);
            free(s1); free(s2); free(s3);
            mpz_clear(A); mpz_clear(B);
        }
    }

    // worst case: X = h k N - 1 raw (not Montgomery), squared
    mpz_mul_ui(t, N, (unsigned long)GRNS_HEADROOM * e->k);
    mpz_sub_ui(t, t, 1);
    e_from_int(e, x, t);
    al = e_mul(e, z, x, x, 1);
    alpha_ok(e, al, "worst-case", 0);
    mpz_mul(m, t, t);
    mpz_mul(m, m, *e->MBinvmodN);
    mpz_mul(m, m, *e->MBinvmodN);
    mpz_mod(m, m, N);
    expect(e, z, m, e->k, "worst-case", 0);

    // squaring chain
    mpz_urandomm(a, rs, N);
    e_to_monty(e, x, a);
    for (it = 0; it < iters * 4; it++)
    {
        al = e_mul(e, x, x, x, 1);
        alpha_ok(e, al, "sqr chain", it);
    }
    mpz_ui_pow_ui(t, 2, (unsigned long)iters * 4);
    mpz_powm(m, a, t, N);
    expect(e, x, m, e->k, "sqr chain", it);

    // strided layout: LANES numbers interleaved (word i of lane l at
    // i*LANES + l) must give word-for-word the single-number results
    for (l = 0; l < LANES; l++)
    {
        mpz_urandomm(a, rs, N);
        mpz_urandomm(b, rs, N);
        e_to_monty(e, x, a);
        e_to_monty(e, y, b);
        for (i = 0; i < nw; i++)
        {
            vx[i * LANES + l] = x[i];
            vy[i * LANES + l] = y[i];
        }
        e_mul(e, z, x, y, 1);
        e_add(e, w, z, y);
        e_sub(e, w, w, x);
        for (i = 0; i < nw; i++)
            ref[i * LANES + l] = w[i];
    }
    for (l = 0; l < LANES; l++)
    {
        if (e->yao)
        {
            grns_y_mulmod(&e->y->P, vz + l, vx + l, vy + l, LANES);
            grns_y_addmod(&e->y->P, vz + l, vz + l, vy + l, LANES);
            grns_y_submod(&e->y->P, vz + l, vz + l, vx + l, LANES);
        }
        else
        {
            grns_s_mulmod(&e->s->P, vz + l, vx + l, vy + l, LANES);
            grns_s_addmod(&e->s->P, vz + l, vz + l, vy + l, LANES);
            grns_s_submod(&e->s->P, vz + l, vz + l, vx + l, LANES);
        }
    }
    if (memcmp(vz, ref, (size_t)nw * LANES * 4) != 0)
        fail("strided", "lane-interleaved result differs from single-number", 0);

    free(x); free(y); free(z); free(w);
    free(vx); free(vy); free(vz); free(ref);
    mpz_clear(N); mpz_clear(a); mpz_clear(b); mpz_clear(m); mpz_clear(t); mpz_clear(u);
    (void)bits;
}

// The checks must be able to fail: a corrupted C or r word must be
// rejected, and a corrupted table entry (*tab) must give a wrong product.
static void selftest(eng_t *e, uint32_t *tab, int cword, gmp_randstate_t rs)
{
    mpz_t a, b, m, got;
    uint32_t *x = calloc(e->nw, 4), *y = calloc(e->nw, 4), *z = calloc(e->nw, 4);
    mpz_init(a); mpz_init(b); mpz_init(m); mpz_init(got);

    mpz_urandomm(a, rs, *e->N);
    mpz_urandomm(b, rs, *e->N);
    e_to_monty(e, x, a);
    e_to_monty(e, y, b);
    memcpy(z, x, (size_t)e->nw * 4);
    z[cword] ^= 1;
    if (e_check(e, z, e->k) == 0)
        fail("selftest", "corrupted C channel not detected", 0);
    memcpy(z, x, (size_t)e->nw * 4);
    z[e->nw - 1] ^= 1;
    if (e_check(e, z, e->k) == 0)
        fail("selftest", "corrupted r channel not detected", 0);

    *tab ^= 1;
    e_mul(e, z, x, y, 1);
    *tab ^= 1;
    e_from_monty(e, got, z);
    mpz_mul(m, a, b); mpz_mod(m, m, *e->N);
    if (mpz_cmp(got, m) == 0 && e_check(e, z, e->k) == 0)
        fail("selftest", "corrupted table entry not detected", 0);

    free(x); free(y); free(z);
    mpz_clear(a); mpz_clear(b); mpz_clear(m); mpz_clear(got);
}

static void random_N(mpz_t N, int bits, gmp_randstate_t rs)
{
    mpz_urandomb(N, rs, (mp_bitcnt_t)bits);
    mpz_setbit(N, (mp_bitcnt_t)(bits - 1));
    mpz_setbit(N, 0);
}

static void test_small(int bits, int wb, int iters, gmp_randstate_t rs)
{
    grns_s_fixed_t *fx = grns_s_fixed_init(bits, wb);
    grns_s_ctx_t *ctx;
    eng_t e;
    mpz_t N;
    char buf[96];
    int f0 = fails;

    mpz_init(N);
    do
    {
        random_N(N, bits, rs);
        ctx = grns_s_ctx_init(fx, N);
    } while (ctx == NULL);

    memset(&e, 0, sizeof(e));
    e.s = ctx;
    e.nw = fx->nch;
    e.k = fx->k;
    e.maxalpha = fx->nC + 1;
    e.N = &ctx->N;
    e.MBinvmodN = &ctx->MBinvmodN;
    sprintf(buf, "small wb=%d %d bits", wb, bits);
    cfg = buf;
    run(&e, bits, iters, rs);
    selftest(&e, &ctx->BtoCN[fx->nB / 2], fx->nB, rs);
    printf("%-26s nB/nC = %3d/%3d, d <= %5u, MACs %8.0f  %s\n", buf, fx->nB, fx->nC,
        fx->dc[fx->nC - 1] > fx->db[fx->nB - 1] ? fx->dc[fx->nC - 1] : fx->db[fx->nB - 1],
        grns_s_cost(fx), fails == f0 ? "ok" : "FAILED");
    grns_s_ctx_free(ctx);
    grns_s_fixed_free(fx);
    mpz_clear(N);
}

static void test_yao(int bits, int wb, int n, int iters, gmp_randstate_t rs)
{
    grns_y_fixed_t *fx = grns_y_fixed_init_n(bits, wb, n);
    grns_y_ctx_t *ctx;
    eng_t e;
    mpz_t N;
    char buf[96];
    int f0 = fails;

    if (fx == NULL)
    {
        printf("yao wb=%d %d bits n=%d: no setup (constants > %d words or s > %d)\n",
            wb, bits, n, GRNS_Y_MAXC, GRNS_Y_MAXS);
        return;
    }
    mpz_init(N);
    do
    {
        random_N(N, bits, rs);
        ctx = grns_y_ctx_init(fx, N);
    } while (ctx == NULL);

    memset(&e, 0, sizeof(e));
    e.yao = 1;
    e.y = ctx;
    e.nw = fx->nwords;
    e.k = fx->k;
    e.maxalpha = n + 1;
    e.N = &ctx->N;
    e.MBinvmodN = &ctx->MBinvmodN;
    sprintf(buf, "yao wb=%d %d bits n=%d", wb, bits, n);
    cfg = buf;
    run(&e, bits, iters, rs);
    selftest(&e, &ctx->G2[fx->s / 2], n * fx->s, rs);
    printf("%-26s s = %2d, cB/cC = %d/%d, v = %d/%d (stored %d/%d)%s, MACs %8.0f  %s\n",
        buf, fx->s, fx->cB, fx->cC, fx->vB, fx->vC, fx->vBt, fx->vCt,
        fx->shifted ? " shifted" : "", grns_y_cost(fx), fails == f0 ? "ok" : "FAILED");
    grns_y_ctx_free(ctx);
    grns_y_fixed_free(fx);
    mpz_clear(N);
}

// Yao constant widths and per-mulmod MAC counts against the small regime and
// radix CIOS (2 W^2 word MACs, W = ceil(bits / wb))
static void consts_report(void)
{
    static const int sizes[] = { 512, 1024, 1536, 2048, 3072, 4096, 8192, 16384 };
    int wbs[] = { 32, 30 }, wi, si, n;

    for (wi = 0; wi < 2; wi++)
    {
        int wb = wbs[wi];
        printf("\nwb = %d: Yao setups (n: s cB/cC vB/vC MACs), best n marked *\n", wb);
        for (si = 0; si < (int)(sizeof(sizes) / sizeof(sizes[0])); si++)
        {
            int bits = sizes[si], best = grns_y_choose_n(bits, wb);
            double W = (bits + wb - 1) / wb, cbest = 0;
            grns_s_fixed_t *sf = grns_s_fixed_init(bits, wb);
            if (sf)
            {
                printf("%5d bits: CIOS %7.0f  small %7.0f (K = %d)\n", bits, 2 * W * W,
                    grns_s_cost(sf), sf->nB);
                grns_s_fixed_free(sf);
            }
            else
                printf("%5d bits: CIOS %7.0f  small: too many channels\n", bits, 2 * W * W);
            for (n = 2; n <= GRNS_Y_MAXN; n++)
            {
                grns_y_fixed_t *fx = grns_y_fixed_init_n(bits, wb, n);
                if (fx == NULL)
                {
                    printf("      n=%2d: --\n", n);
                    continue;
                }
                if (n == best)
                    cbest = grns_y_cost(fx);
                printf("     %cn=%2d: s=%2d c=%d/%d v=%2d/%2d%s %8.0f\n", n == best ? '*' : ' ',
                    n, fx->s, fx->cB, fx->cC, fx->vB, fx->vC, fx->shifted ? " sh" : "   ",
                    grns_y_cost(fx));
                grns_y_fixed_free(fx);
            }
            if (best)
                printf("     best n = %d: %.2fx fewer MACs than CIOS\n", best, 2 * W * W / cbest);
        }
    }
}

int main(int argc, char **argv)
{
    static const int ssizes[] = { 64, 128, 256, 512, 1024, 2048, 4096, 8192 };
    static const int ysizes[] = { 256, 512, 1024, 2048, 3072, 4096, 8192 };
    int iters = 20, wbs[] = { 32, 30 }, wi, i;
    unsigned long seed = (unsigned long)time(NULL);
    gmp_randstate_t rs;

    if (argc > 1 && strcmp(argv[1], "consts") == 0)
    {
        consts_report();
        return 0;
    }
    if (argc > 1)
        iters = atoi(argv[1]);
    if (argc > 2)
        seed = strtoul(argv[2], NULL, 10);
    printf("grns_test: %d iterations, seed %lu\n", iters, seed);
    gmp_randinit_default(rs);
    gmp_randseed_ui(rs, seed);

    for (wi = 0; wi < 2; wi++)
    {
        int wb = wbs[wi];
        for (i = 0; i < (int)(sizeof(ssizes) / sizeof(ssizes[0])); i++)
            test_small(ssizes[i], wb, ssizes[i] > 4096 ? iters / 4 + 1 : iters, rs);
        for (i = 0; i < (int)(sizeof(ysizes) / sizeof(ysizes[0])); i++)
        {
            int bits = ysizes[i], nb = grns_y_choose_n(bits, wb);
            int it = bits > 4096 ? iters / 4 + 1 : iters;
            // the cost-model pick plus a small and a large n, odd n included
            // (the second extension's sign differs for odd n)
            test_yao(bits, wb, nb, it, rs);
            if (nb != 4) test_yao(bits, wb, 4, it, rs);
            if (nb != 7) test_yao(bits, wb, 7, it, rs);
            if (nb != 12) test_yao(bits, wb, 12, it, rs);
        }
    }
    printf("%s: %d failures\n", fails ? "FAILED" : "PASSED", fails);
    gmp_randclear(rs);
    return fails != 0;
}
