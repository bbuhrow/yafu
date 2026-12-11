/*
 * Montgomery (CIOS) arithmetic mod N for the GPU Edwards ECM stage 1, N up to
 * 32 GMONT_MAXL bits: the host-side context and the host reference engine.
 * The GPU engine is CMont in gmont_ops_c.h.  See docs/gpu_ecm_cios_plan.md.
 *
 * Representation: L 32-bit words, Montgomery form with R = 2^(32 L).
 *   fs = 1 ("full size", any odd N < R):  values in [0, N), every product
 *          ends with a conditional subtraction of N.
 *   fs = 0 ("lazy", N < R / 4):           values in [0, 2N), no final
 *          subtraction (inputs < 2N give a product < 2N), add / sub reduce
 *          by 2N.
 * Every operation is a function of its inputs' integer values only: the
 * Montgomery product is t = (x y + m N) / R with m = -x y N^-1 mod R (unique),
 * then the fs policy.  So any correct implementation (host loop, one thread,
 * a group of threads with shuffles) gives the same words, and the host
 * engine below is the bit-exact reference for the GPU.
 */

#ifndef GMONT_H
#define GMONT_H

#include <stdint.h>
#include <stdio.h>
#include <string.h>
#include <gmp.h>

#if defined(__CUDACC__) || defined(__HIPCC__)
#define GMONT_HD __host__ __device__
#else
#define GMONT_HD
#endif

#define GMONT_MAXL 64

// parameters, passed by value as a kernel argument (lands in the constant
// bank, so P.N[w] with a compile-time w is a constant-bank operand)
struct gmont_par
{
    int L, fs;
    uint32_t ninv;              // -N^-1 mod 2^32
    uint32_t N[GMONT_MAXL];
    uint32_t M[GMONT_MAXL];     // the add / sub modulus: N (fs = 1) or 2N (fs = 0)
};

// ---------------------------------------------------------------------------
// The CIOS configurations compiled for the GPU, one line per size step:
// X(L, TPI, FS).  L words (32 L bits), TPI threads per curve, FS as above.
// A modulus of b bits uses the smallest L with b <= 32 L: FS = 0 if
// b <= 32 L - 2, else FS = 1.  Per-L TPI defaults can be overridden for
// experiments (-DGMONT_TPI_<L>=k); -DGMONT_LSEL -DGMONT_L_<L>=1 builds only
// the listed sizes.  Steps of 128 bits up to 1024 for now (plan section 5).
// Defaults from the first A100 run: TPI 1 up to L = 16, 2 above.
// ---------------------------------------------------------------------------
#ifndef GMONT_TPI_4
#define GMONT_TPI_4 1
#endif
#ifndef GMONT_TPI_8
#define GMONT_TPI_8 1
#endif
#ifndef GMONT_TPI_12
#define GMONT_TPI_12 1
#endif
#ifndef GMONT_TPI_16
#define GMONT_TPI_16 1
#endif
#ifndef GMONT_TPI_20
#define GMONT_TPI_20 2
#endif
#ifndef GMONT_TPI_24
#define GMONT_TPI_24 2
#endif
#ifndef GMONT_TPI_28
#define GMONT_TPI_28 2
#endif
#ifndef GMONT_TPI_32
#define GMONT_TPI_32 2
#endif

#if defined(GMONT_LSEL)
#define GMONT_LON(l) GMONT_L_##l
#ifndef GMONT_L_4
#define GMONT_L_4 0
#endif
#ifndef GMONT_L_8
#define GMONT_L_8 0
#endif
#ifndef GMONT_L_12
#define GMONT_L_12 0
#endif
#ifndef GMONT_L_16
#define GMONT_L_16 0
#endif
#ifndef GMONT_L_20
#define GMONT_L_20 0
#endif
#ifndef GMONT_L_24
#define GMONT_L_24 0
#endif
#ifndef GMONT_L_28
#define GMONT_L_28 0
#endif
#ifndef GMONT_L_32
#define GMONT_L_32 0
#endif
#endif

// GMONT_SEL(X, l, t): X(l, t, 0) X(l, t, 1) if L = l is selected
#if defined(GMONT_LSEL)
#define GMONT_SEL(X, l, t) GMONT_SEL_(GMONT_LON(l), X, l, t)
#define GMONT_SEL_(on, X, l, t) GMONT_SEL__(on, X, l, t)
#define GMONT_SEL__(on, X, l, t) GMONT_SEL_##on(X, l, t)
#define GMONT_SEL_0(X, l, t)
#define GMONT_SEL_1(X, l, t) X(l, t, 0) X(l, t, 1)
#else
#define GMONT_SEL(X, l, t) X(l, t, 0) X(l, t, 1)
#endif

#define GMONT_CONFIGS(X)               \
    GMONT_SEL(X,  4, GMONT_TPI_4)      \
    GMONT_SEL(X,  8, GMONT_TPI_8)      \
    GMONT_SEL(X, 12, GMONT_TPI_12)     \
    GMONT_SEL(X, 16, GMONT_TPI_16)     \
    GMONT_SEL(X, 20, GMONT_TPI_20)     \
    GMONT_SEL(X, 24, GMONT_TPI_24)     \
    GMONT_SEL(X, 28, GMONT_TPI_28)     \
    GMONT_SEL(X, 32, GMONT_TPI_32)

// -DGMONT_NONE=1: no CIOS configurations (RNS-only build, for comparisons)
#if defined(GMONT_NONE) && GMONT_NONE
#undef GMONT_CONFIGS
#define GMONT_CONFIGS(X)
#endif

// the configuration for a b-bit modulus; returns 0 if none is compiled
static inline int gmont_choose(int b, int *L, int *fs, int *tpi)
{
    int bestL = 0, bestT = 0;
#define X(l, t, f) if (f == 0 && b <= 32 * (l) && (bestL == 0 || (l) < bestL)) { bestL = (l); bestT = (t); }
    GMONT_CONFIGS(X)
#undef X
    if (!bestL)
        return 0;
    *L = bestL;
    *tpi = bestT;
    *fs = (b > 32 * bestL - 2);
    return 1;
}

// ---------------------------------------------------------------------------
// host / device reference arithmetic on L-word numbers, word i at x[i * st]
// ---------------------------------------------------------------------------

// t = x y R^-1 (the unique Montgomery product), then the fs policy
GMONT_HD static inline void gmont_mul(const gmont_par &P, uint32_t *z, const uint32_t *x,
    const uint32_t *y, int st)
{
    const int L = P.L;
    uint32_t t[GMONT_MAXL + 2];
    for (int j = 0; j < L + 2; j++)
        t[j] = 0;
    for (int i = 0; i < L; i++)
    {
        const uint64_t yi = y[(size_t)i * st];
        uint64_t c = 0;
        for (int j = 0; j < L; j++)
        {
            uint64_t v = (uint64_t)t[j] + (uint64_t)x[(size_t)j * st] * yi + c;
            t[j] = (uint32_t)v;
            c = v >> 32;
        }
        uint64_t v = (uint64_t)t[L] + c;
        t[L] = (uint32_t)v;
        t[L + 1] = (uint32_t)(v >> 32);
        const uint64_t m = (uint32_t)(t[0] * P.ninv);
        v = (uint64_t)t[0] + m * P.N[0];
        c = v >> 32;
        for (int j = 1; j < L; j++)
        {
            v = (uint64_t)t[j] + m * P.N[j] + c;
            t[j - 1] = (uint32_t)v;
            c = v >> 32;
        }
        v = (uint64_t)t[L] + c;
        t[L - 1] = (uint32_t)v;
        t[L] = t[L + 1] + (uint32_t)(v >> 32);
        t[L + 1] = 0;
    }
    if (P.fs)
    {
        // t < 2N: subtract N if t >= N (t[L] is the bit above 32 L)
        uint32_t d[GMONT_MAXL];
        int64_t b = 0;
        for (int j = 0; j < L; j++)
        {
            int64_t v = (int64_t)t[j] - P.N[j] - b;
            d[j] = (uint32_t)v;
            b = v < 0;
        }
        if (t[L] || !b)
            for (int j = 0; j < L; j++)
                t[j] = d[j];
    }
    for (int j = 0; j < L; j++)
        z[(size_t)j * st] = t[j];
}

// z = x + y reduced by M (result < M when x, y < M)
GMONT_HD static inline void gmont_add(const gmont_par &P, uint32_t *z, const uint32_t *x,
    const uint32_t *y, int st)
{
    const int L = P.L;
    uint32_t s[GMONT_MAXL], d[GMONT_MAXL];
    uint64_t c = 0;
    for (int j = 0; j < L; j++)
    {
        uint64_t v = (uint64_t)x[(size_t)j * st] + y[(size_t)j * st] + c;
        s[j] = (uint32_t)v;
        c = v >> 32;
    }
    int64_t b = 0;
    for (int j = 0; j < L; j++)
    {
        int64_t v = (int64_t)s[j] - P.M[j] - b;
        d[j] = (uint32_t)v;
        b = v < 0;
    }
    const int use_d = c || !b;
    for (int j = 0; j < L; j++)
        z[(size_t)j * st] = use_d ? d[j] : s[j];
}

// z = x - y, + M if negative
GMONT_HD static inline void gmont_sub(const gmont_par &P, uint32_t *z, const uint32_t *x,
    const uint32_t *y, int st)
{
    const int L = P.L;
    uint32_t d[GMONT_MAXL];
    int64_t b = 0;
    for (int j = 0; j < L; j++)
    {
        int64_t v = (int64_t)x[(size_t)j * st] - y[(size_t)j * st] - b;
        d[j] = (uint32_t)v;
        b = v < 0;
    }
    const uint32_t msk = b ? 0xffffffffu : 0;
    uint64_t c = 0;
    for (int j = 0; j < L; j++)
    {
        uint64_t v = (uint64_t)d[j] + (P.M[j] & msk) + c;
        z[(size_t)j * st] = (uint32_t)v;
        c = v >> 32;
    }
}

// the host / option-A engine (grns_edw_ops.h interface)
struct MEng
{
    gmont_par P;
    GMONT_HD uint32_t mul(uint32_t *z, const uint32_t *x, const uint32_t *y, int st) const
    { gmont_mul(P, z, x, y, st); return 0; }
    GMONT_HD void add(uint32_t *z, const uint32_t *x, const uint32_t *y, int st) const
    { gmont_add(P, z, x, y, st); }
    GMONT_HD void sub(uint32_t *z, const uint32_t *x, const uint32_t *y, int st) const
    { gmont_sub(P, z, x, y, st); }
};

// ---------------------------------------------------------------------------
// host context (GMP)
// ---------------------------------------------------------------------------

struct gmont_ctx
{
    gmont_par P;
    mpz_t N, R2, Rinv;          // R^2 mod N, R^-1 mod N
};

static inline void gmont_put(uint32_t *x, int L, mpz_srcptr a)
{
    size_t cnt = 0;
    memset(x, 0, sizeof(uint32_t) * L);
    mpz_export(x, &cnt, -1, sizeof(uint32_t), 0, 0, a);
}

// NULL if N is even or too large for (L, fs)
static inline gmont_ctx *gmont_ctx_new(mpz_srcptr N, int L, int fs)
{
    if (L < 1 || L > GMONT_MAXL || mpz_even_p(N) || mpz_cmp_ui(N, 3) < 0)
        return NULL;
    if (mpz_sizeinbase(N, 2) > (size_t)(32 * L - (fs ? 0 : 2)))
        return NULL;
    gmont_ctx *c = new gmont_ctx;
    memset(&c->P, 0, sizeof c->P);
    c->P.L = L;
    c->P.fs = fs;
    mpz_init_set(c->N, N);
    mpz_inits(c->R2, c->Rinv, NULL);
    gmont_put(c->P.N, L, N);
    mpz_t M, R;
    mpz_inits(M, R, NULL);
    mpz_mul_ui(M, N, fs ? 1 : 2);
    gmont_put(c->P.M, L, M);
    uint32_t n0 = c->P.N[0], inv = 1;
    for (int i = 0; i < 5; i++)
        inv *= 2 - n0 * inv;                // Newton: inv = n0^-1 mod 2^32
    c->P.ninv = (uint32_t)(0u - inv);
    mpz_set_ui(R, 1);
    mpz_mul_2exp(R, R, 32 * L);
    mpz_mul(c->R2, R, R);
    mpz_mod(c->R2, c->R2, N);
    mpz_invert(c->Rinv, R, N);
    mpz_clears(M, R, NULL);
    return c;
}

static inline void gmont_ctx_free(gmont_ctx *c)
{
    if (!c)
        return;
    mpz_clears(c->N, c->R2, c->Rinv, NULL);
    delete c;
}

// x = a R mod N (canonical, < N, a valid input in both fs modes)
static inline void gmont_to_monty(const gmont_ctx *c, uint32_t *x, mpz_t a)
{
    mpz_t t;
    mpz_init(t);
    mpz_mul_2exp(t, a, 32 * c->P.L);
    mpz_mod(t, t, c->N);
    gmont_put(x, c->P.L, t);
    mpz_clear(t);
}

// a = x R^-1 mod N (any representative x < R)
static inline void gmont_from_monty(const gmont_ctx *c, mpz_t a, const uint32_t *x)
{
    mpz_import(a, c->P.L, -1, sizeof(uint32_t), 0, 0, x);
    mpz_mul(a, a, c->Rinv);
    mpz_mod(a, a, c->N);
}

#endif
