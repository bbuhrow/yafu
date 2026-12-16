/*
 * Unit test of the CIOS arithmetic (gmont.h, gmont_ops_c.h) against GMP:
 * for each configured L and both fs modes, random and edge-case operands
 * (0, 1, N-1, M-1, words of all ones / zeros, values near R / 4 and 2N), check
 *   gmont_mul / add / sub (the host reference)  == GMP (mod N, and range)
 *   CMont<L, TPI, FS> mul / sqr / add / sub     == the host reference, word for word
 * for the default TPI and every other valid TPI of a few L.
 *   make gmont_test && ./gmont_test [seed]
 */

// the host test compiles every FP64 (52-bit limb) configuration
#ifndef GDPF_N_3
#define GDPF_N_3 1
#define GDPF_N_5 1
#define GDPF_N_8 1
#define GDPF_N_10 1
#define GDPF_N_13 1
#define GDPF_N_15 1
#define GDPF_N_18 1
#define GDPF_N_20 1
#define GDPF_N_25 1
#define GDPF_N_30 1
#define GDPF_N_40 1
#endif
#include <stdio.h>
#include <stdlib.h>
#include <vector>
#include "gmont_ops_c.h"

static int g_bad = 0;

// Exercise the raw 52-bit Yao convolution before folding, including
// leading partial limbs and maximum carries across all column boundaries.
template<int S>
static void check_channel52(gmp_randstate_t rs)
{
    mpz_t a, b, want, got;
    mpz_inits(a, b, want, got, NULL);
    uint32_t x[S], y[S], product[2 * S + 1];
    for (int i = 0; i < 256; i++)
    {
        mpz_urandomb(a, rs, 32 * S);
        mpz_urandomb(b, rs, 32 * S);
        if (i < 3)
        {
            mpz_set_ui(a, 1);
            mpz_mul_2exp(a, a, 32 * S);
            mpz_sub_ui(a, a, 1);
            if (i == 0) mpz_set(b, a);
            else mpz_set_ui(b, i - 1);
        }
        gmont_put(x, S, a);
        gmont_put(y, S, b);
        cw_product52<S>(product, x, y);
        mpz_import(got, 2 * S + 1, -1, sizeof(uint32_t), 0, 0, product);
        mpz_mul(want, a, b);
        if (mpz_cmp(got, want))
        {
            printf("FAIL: 52-bit channel product S=%d sample=%d\n", S, i);
            g_bad++;
            break;
        }
    }
    mpz_clears(a, b, want, got, NULL);
}

static void rnd_val(uint32_t *x, const gmont_ctx *c, gmp_randstate_t rs, int kind)
{
    const int L = c->P.L;
    mpz_t a, lim;
    mpz_inits(a, lim, NULL);
    mpz_set(lim, c->N);
    if (!c->P.fs)
        mpz_mul_2exp(lim, lim, 1);              // valid inputs < M = 2N
    switch (kind)
    {
    case 0: mpz_set_ui(a, 0); break;
    case 1: mpz_set_ui(a, 1); break;
    case 2: mpz_sub_ui(a, c->N, 1); break;
    case 3: mpz_sub_ui(a, lim, 1); break;
    case 4: mpz_set(a, c->N); if (c->P.fs) mpz_sub_ui(a, a, 2); break;
    case 5:                                     // low words all ones, below lim
        mpz_set_ui(a, 1); mpz_mul_2exp(a, a, 32 * (L / 2)); mpz_sub_ui(a, a, 1); break;
    case 6:                                     // lim - 2^(32 k) for a random k
        mpz_set_ui(a, 1); mpz_mul_2exp(a, a, 32 * (gmp_urandomm_ui(rs, L))); mpz_sub(a, lim, a); break;
    default: mpz_urandomm(a, rs, lim); break;
    }
    if (mpz_sgn(a) < 0) mpz_set_ui(a, 0);
    mpz_mod(a, a, lim);
    gmont_put(x, L, a);
    mpz_clears(a, lim, NULL);
}

static int below(const uint32_t *x, int L, mpz_srcptr lim)
{
    mpz_t a;
    mpz_init(a);
    mpz_import(a, L, -1, 4, 0, 0, x);
    int r = mpz_cmp(a, lim) < 0;
    mpz_clear(a);
    return r;
}

// reference vs GMP
static void check_ref(const gmont_ctx *c, const uint32_t *x, const uint32_t *y)
{
    const int L = c->P.L;
    uint32_t z[GMONT_MAXL];
    mpz_t a, b, r, e, lim;
    mpz_inits(a, b, r, e, lim, NULL);
    mpz_set(lim, c->N);
    if (!c->P.fs) mpz_mul_2exp(lim, lim, 1);
    mpz_import(a, L, -1, 4, 0, 0, x);
    mpz_import(b, L, -1, 4, 0, 0, y);
    for (int op = 0; op < 3; op++)
    {
        if (op == 0) { gmont_mul(c->P, z, x, y, 1); mpz_mul(e, a, b); mpz_mul(e, e, c->Rinv); }
        if (op == 1) { gmont_add(c->P, z, x, y, 1); mpz_add(e, a, b); }
        if (op == 2) { gmont_sub(c->P, z, x, y, 1); mpz_sub(e, a, b); }
        mpz_mod(e, e, c->N);
        mpz_import(r, L, -1, 4, 0, 0, z);
        mpz_mod(r, r, c->N);
        if (mpz_cmp(r, e) || !below(z, L, lim))
        {
            if (g_bad < 10)
                printf("  ref FAIL L=%d fs=%d op=%d\n", L, c->P.fs, op);
            g_bad++;
        }
    }
    mpz_clears(a, b, r, e, lim, NULL);
}

template <class R>
static void check_engine(const gmont_ctx *c, gmp_randstate_t rs)
{
    const gmont_par &P = c->P;
    if (!R::match(P))
        return;
    enum { TPI = R::TPB / R::CPB, W = R::W };
    typedef typename R::V V;
    std::vector<V> buf(7);
    V &x = buf[0], &y = buf[1], &zm = buf[2], &zs = buf[3], &za = buf[4], &zb = buf[5];
    R r(P, NULL);
    int nb = 0;
    for (int rep = 0; rep < 20; rep++)
    {
        std::vector<uint32_t> xs(R::CPB * P.L), ys(R::CPB * P.L);
        for (int cv = 0; cv < R::CPB; cv++)
        {
            const int kx = (rep == 0) ? cv % 8 : (int)gmp_urandomm_ui(rs, 10);
            const int ky = (rep == 0) ? (cv / 8) % 8 : (int)gmp_urandomm_ui(rs, 10);
            rnd_val(&xs[cv * P.L], c, rs, kx);
            rnd_val(&ys[cv * P.L], c, rs, ky);
            if (rep == 1) ys[cv * P.L] = 0, memcpy(&ys[cv * P.L], &xs[cv * P.L], 4 * P.L);
            check_ref(c, &xs[cv * P.L], &ys[cv * P.L]);
            for (int k = 0; k < TPI; k++)
                for (int w = 0; w < W; w++)
                {
                    x.w[cv * TPI + k][w] = xs[cv * P.L + k * W + w];
                    y.w[cv * TPI + k][w] = ys[cv * P.L + k * W + w];
                }
        }
        {
            CMulOp<V> o[2] = { { &zm, &x, &y }, { &zb, &y, &x } };
            r.template mul<2>(o);
            CMulOp<V> q[1] = { { &zs, &x, &x } };
            r.template sqr<1>(q);
        }
        r.add(za, x, y);
        V zd;
        r.sub(zd, x, y);
        for (int cv = 0; cv < R::CPB; cv++)
        {
            uint32_t em[GMONT_MAXL], es[GMONT_MAXL], ea[GMONT_MAXL], ed[GMONT_MAXL];
            const uint32_t *px = &xs[cv * P.L], *py = &ys[cv * P.L];
            gmont_mul(P, em, px, py, 1);
            gmont_mul(P, es, px, px, 1);
            gmont_add(P, ea, px, py, 1);
            gmont_sub(P, ed, px, py, 1);
            int d = 0;
            for (int k = 0; k < TPI; k++)
                for (int w = 0; w < W; w++)
                {
                    const int i = k * W + w, s = cv * TPI + k;
                    d |= zm.w[s][w] != em[i];
                    d |= zb.w[s][w] != em[i];
                    d |= zs.w[s][w] != es[i];
                    d |= za.w[s][w] != ea[i];
                    d |= zd.w[s][w] != ed[i];
                }
            if (d)
                nb++;
        }
    }
    printf("  %s L=%2d TPI=%2d fs=%d: %s (%d curves differ)\n", R::kind(), (int)R::L, (int)TPI, P.fs,
        nb ? "FAILED" : "ok", nb);
    g_bad += nb;
}

int main(int argc, char **argv)
{
    gmp_randstate_t rs;
    gmp_randinit_default(rs);
    gmp_randseed_ui(rs, argc > 1 ? (unsigned long)atol(argv[1]) : 7);
    check_channel52<3>(rs);
    check_channel52<5>(rs);
    check_channel52<6>(rs);
    check_channel52<7>(rs);
    check_channel52<10>(rs);
    check_channel52<11>(rs);
    check_channel52<40>(rs);
    static const int ls[] = { 4, 8, 12, 16, 20, 24, 28, 32, 40, 48, 64 };
    for (size_t li = 0; li < sizeof(ls) / sizeof(ls[0]); li++)
        for (int fs = 0; fs < 2; fs++)
            for (int nrep = 0; nrep < 3; nrep++)
            {
                const int L = ls[li];
                mpz_t N;
                mpz_init(N);
                // nrep 0: top bit set (largest N), 1: random size, 2: N = 2^b - small
                const int b = (nrep == 1) ? 32 * L - (fs ? 0 : 2) - (int)gmp_urandomm_ui(rs, 31)
                    : 32 * L - (fs ? 0 : 2);
                if (nrep == 2)
                {
                    mpz_set_ui(N, 1);
                    mpz_mul_2exp(N, N, b);
                    mpz_sub_ui(N, N, 1 + 2 * gmp_urandomm_ui(rs, 1000));
                }
                else
                {
                    mpz_urandomb(N, rs, b);
                    mpz_setbit(N, b - 1);
                    mpz_setbit(N, 0);
                }
                gmont_ctx *c = gmont_ctx_new(N, L, fs);
                if (!c)
                {
                    printf("no ctx L=%d fs=%d b=%d\n", L, fs, b);
                    g_bad++;
                    mpz_clear(N);
                    continue;
                }
                printf("L=%2d fs=%d %4d-bit N:\n", L, fs, (int)mpz_sizeinbase(N, 2));
#define X(l, t, f) check_engine<CMont<l, t, f> >(c, rs);
                GMONT_CONFIGS(X)
#undef X
                if (L == 8) { check_engine<CMont<8, 2, 0> >(c, rs); check_engine<CMont<8, 2, 1> >(c, rs);
                              check_engine<CMont<8, 4, 0> >(c, rs); check_engine<CMont<8, 4, 1> >(c, rs); }
                if (L == 16) { check_engine<CMont<16, 8, 0> >(c, rs); check_engine<CMont<16, 8, 1> >(c, rs);
                               check_engine<CMont<16, 1, 0> >(c, rs); check_engine<CMont<16, 1, 1> >(c, rs); }
                if (L == 32) { check_engine<CMont<32, 16, 0> >(c, rs); check_engine<CMont<32, 16, 1> >(c, rs);
                               check_engine<CMont<32, 1, 0> >(c, rs); check_engine<CMont<32, 1, 1> >(c, rs); }
                gmont_ctx_free(c);
                mpz_clear(N);
            }
    // the FP64 engine (52-bit radix): reference vs GMP, CDpf vs the reference
    static const int ns[] = { 3, 5, 8, 10, 13, 15, 18, 20, 25, 30, 40 };
    for (size_t ni = 0; ni < sizeof(ns) / sizeof(ns[0]); ni++)
        for (int nrep = 0; nrep < 3; nrep++)
        {
            const int n = ns[ni];
            mpz_t N;
            mpz_init(N);
            const int b = (nrep == 1) ? 52 * n - 2 - (int)gmp_urandomm_ui(rs, 40) : 52 * n - 2;
            if (nrep == 2)
            {
                mpz_set_ui(N, 1);
                mpz_mul_2exp(N, N, b);
                mpz_sub_ui(N, N, 1 + 2 * gmp_urandomm_ui(rs, 1000));
            }
            else
            {
                mpz_urandomb(N, rs, b);
                mpz_setbit(N, b - 1);
                mpz_setbit(N, 0);
            }
            gmont_ctx *c = gmont_ctx_new_dpf(N, n);
            if (!c)
            {
                printf("no dpf ctx n=%d b=%d\n", n, b);
                g_bad++;
                mpz_clear(N);
                continue;
            }
            printf("n=%2d (L=%2d) %4d-bit N:\n", n, c->P.L, (int)mpz_sizeinbase(N, 2));
            for (int rep = 0; rep < 200; rep++)
            {
                uint32_t x[GMONT_MAXL], y[GMONT_MAXL];
                rnd_val(x, c, rs, rep < 64 ? rep % 8 : 9);
                rnd_val(y, c, rs, rep < 64 ? rep / 8 : 9);
                check_ref(c, x, y);
            }
#define XD(k) check_engine<CDpf<k> >(c, rs);
            GDPF_CONFIGS(XD)
#undef XD
            gmont_ctx_free(c);
            mpz_clear(N);
        }
    printf("gmont_test: %s\n", g_bad ? "FAILED" : "PASSED");
    return g_bad != 0;
}
