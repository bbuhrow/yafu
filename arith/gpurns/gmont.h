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
 * 52-bit radix (n52 > 0, the FP64 engine CDpf in gmont_ops_c.h): R =
 * 2^(52 n52), lazy only (fs = 0, N < R / 4); values are still stored as
 * L = ceil(52 n52 / 32) 32-bit words, and add / sub are the same functions.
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

#if defined(GDPF_N_40) && GDPF_N_40
#define GMONT_MAXL 65               // 40 * 52 bits in the FP64-only wide build
#else
#define GMONT_MAXL 64
#endif
#define GMONT_MAXN52 40             // 52-bit limbs (2080 bits)
#define GMONT_M52 0xfffffffffffffull

// parameters, passed by value as a kernel argument (lands in the constant
// bank, so P.N[w] with a compile-time w is a constant-bank operand)
struct gmont_par
{
    int L, fs;
    uint32_t ninv;              // -N^-1 mod 2^32
    uint32_t N[GMONT_MAXL];
    uint32_t M[GMONT_MAXL];     // the add / sub modulus: N (fs = 1) or 2N (fs = 0)
    int n52;                    // > 0: 52-bit radix, R = 2^(52 n52) (CDpf); 0: R = 2^(32 L)
    uint64_t ninv52;            // -N^-1 mod 2^52
    uint64_t N52[GMONT_MAXN52]; // N in 52-bit limbs
    double Nd[GMONT_MAXN52];    // the same limbs as doubles (exact)
};

// ---------------------------------------------------------------------------
// The CIOS configurations compiled for the GPU, one line per size step:
// X(L, TPI, FS).  L words (32 L bits), TPI threads per curve, FS as above.
// A modulus of b bits uses the smallest L with b <= 32 L: FS = 0 if
// b <= 32 L - 2, else FS = 1.  Per-L TPI defaults can be overridden for
// experiments (-DGMONT_TPI_<L>=k); -DGMONT_LSEL -DGMONT_L_<L>=1 builds only
// the listed sizes.  Defaults through 1024 bits, opt-in L=40,48,64 for larger inputs.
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

#ifndef GMONT_TPI_40
#define GMONT_TPI_40 2
#endif
#ifndef GMONT_L_40
#define GMONT_L_40 0
#endif
#ifndef GMONT_TPI_48
#define GMONT_TPI_48 2
#endif
#ifndef GMONT_L_48
#define GMONT_L_48 0
#endif
#ifndef GMONT_TPI_64
#define GMONT_TPI_64 2
#endif
#ifndef GMONT_L_64
#define GMONT_L_64 0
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

// Larger sizes are opt-in to keep default CUDA build times bounded.
#ifdef GMONT_LSEL
#define GMONT_WIDE(X) GMONT_SEL(X, 40, GMONT_TPI_40) GMONT_SEL(X, 48, GMONT_TPI_48) GMONT_SEL(X, 64, GMONT_TPI_64)
#else
#define GMONT_WIDE(X)
#endif
#define GMONT_CONFIGS(X)               \
    GMONT_SEL(X,  4, GMONT_TPI_4)      \
    GMONT_SEL(X,  8, GMONT_TPI_8)      \
    GMONT_SEL(X, 12, GMONT_TPI_12)     \
    GMONT_SEL(X, 16, GMONT_TPI_16)     \
    GMONT_SEL(X, 20, GMONT_TPI_20)     \
    GMONT_SEL(X, 24, GMONT_TPI_24)     \
    GMONT_SEL(X, 28, GMONT_TPI_28)     \
    GMONT_SEL(X, 32, GMONT_TPI_32) GMONT_WIDE(X)

// -DGMONT_NONE=1: no CIOS configurations (RNS-only build, for comparisons)
#if defined(GMONT_NONE) && GMONT_NONE
#undef GMONT_CONFIGS
#define GMONT_CONFIGS(X)
#endif

// ---------------------------------------------------------------------------
// The FP64 (52-bit limb) configurations, X(n): n limbs, TPI 1, lazy.  None by
// default; -DGDPF_N_<n>=1 builds the listed ones (n = 3 5 8 10 13 15 18 20
// and 25 30 40 for the wide experiments).  Selected at run time by -dpf.
// ---------------------------------------------------------------------------
#define GDPF_ON(n) GDPF_ON_(GDPF_N_##n)
#define GDPF_ON_(v) GDPF_ON__(v)
#define GDPF_ON__(v) GDPF_IF_##v
#define GDPF_IF_1(X, n) X(n)
#define GDPF_IF_GDPF_N_3(X, n)
#define GDPF_IF_GDPF_N_5(X, n)
#define GDPF_IF_GDPF_N_8(X, n)
#define GDPF_IF_GDPF_N_10(X, n)
#define GDPF_IF_GDPF_N_13(X, n)
#define GDPF_IF_GDPF_N_15(X, n)
#define GDPF_IF_GDPF_N_18(X, n)
#define GDPF_IF_GDPF_N_20(X, n)
#define GDPF_IF_GDPF_N_25(X, n)
#define GDPF_IF_GDPF_N_30(X, n)
#define GDPF_IF_GDPF_N_40(X, n)
#define GDPF_SEL(X, n) GDPF_ON(n)(X, n)
#define GDPF_CONFIGS(X) \
    GDPF_SEL(X, 3) GDPF_SEL(X, 5) GDPF_SEL(X, 8) GDPF_SEL(X, 10) \
    GDPF_SEL(X, 13) GDPF_SEL(X, 15) GDPF_SEL(X, 18) GDPF_SEL(X, 20) \
    GDPF_SEL(X, 25) GDPF_SEL(X, 30) GDPF_SEL(X, 40)

// the FP64 configuration for a b-bit modulus (smallest n with b <= 52 n - 2)
static inline int gdpf_choose(int b, int *n)
{
    int best = 0;
#define X(k) if (b <= 52 * (k) - 2 && (best == 0 || (k) < best)) best = (k);
    GDPF_CONFIGS(X)
#undef X
    *n = best;
    return best != 0;
}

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

// 52 x 52 -> 104-bit product, exact, portable: hi = P >> 52, lo = P mod 2^52
GMONT_HD static inline void gmont_mul52(uint64_t a, uint64_t b, uint64_t *hi, uint64_t *lo)
{
    const uint64_t a0 = a & 0x3ffffff, a1 = a >> 26, b0 = b & 0x3ffffff, b1 = b >> 26;
    const uint64_t mid = a1 * b0 + a0 * b1;                 // < 2^53
    uint64_t l = a0 * b0 + ((mid & 0x3ffffff) << 26);       // < 2^53
    *hi = a1 * b1 + (mid >> 26) + (l >> 52);
    *lo = l & GMONT_M52;
}

// L 32-bit words (stride st) <-> n 52-bit limbs
GMONT_HD static inline void gmont_to52(uint64_t *d, int n, const uint32_t *x, int L, int st)
{
    for (int j = 0; j < n; j++)
    {
        const int q = 52 * j / 32, r = 52 * j % 32;
        uint64_t v = x[(size_t)q * st];
        if (q + 1 < L) v |= (uint64_t)x[(size_t)(q + 1) * st] << 32;
        v >>= r;
        if (r > 12 && q + 2 < L) v |= (uint64_t)x[(size_t)(q + 2) * st] << (64 - r);
        d[j] = v & GMONT_M52;
    }
}
GMONT_HD static inline void gmont_from52(uint32_t *z, int L, int st, const uint64_t *d, int n)
{
    for (int i = 0; i < L; i++)
    {
        const int q = 32 * i / 52, r = 32 * i % 52;
        uint64_t v = q < n ? d[q] >> r : 0;
        if (r > 20 && q + 1 < n) v |= d[q + 1] << (52 - r);
        z[(size_t)i * st] = (uint32_t)v;
    }
}

// the 52-bit-radix Montgomery product (lazy): t = (x y + m N) / 2^(52 n)
GMONT_HD static inline void gmont_mul_r52(const gmont_par &P, uint32_t *z, const uint32_t *x,
    const uint32_t *y, int st)
{
    const int n = P.n52;
    uint64_t a[GMONT_MAXN52], b[GMONT_MAXN52], t[GMONT_MAXN52 + 2], h, l;
    gmont_to52(a, n, x, P.L, st);
    gmont_to52(b, n, y, P.L, st);
    for (int j = 0; j < n + 2; j++)
        t[j] = 0;
    for (int i = 0; i < n; i++)
    {
        uint64_t c = 0;
        for (int j = 0; j < n; j++)
        {
            gmont_mul52(a[j], b[i], &h, &l);
            const uint64_t v = t[j] + l + c;
            t[j] = v & GMONT_M52;
            c = (v >> 52) + h;
        }
        uint64_t v = t[n] + c;
        t[n] = v & GMONT_M52;
        t[n + 1] += v >> 52;
        const uint64_t m = (t[0] * P.ninv52) & GMONT_M52;
        c = 0;
        for (int j = 0; j < n; j++)
        {
            gmont_mul52(P.N52[j], m, &h, &l);
            const uint64_t w = t[j] + l + c;
            if (j > 0)
                t[j - 1] = w & GMONT_M52;
            c = (w >> 52) + h;
        }
        v = t[n] + c;
        t[n - 1] = v & GMONT_M52;
        v = t[n + 1] + (v >> 52);
        t[n] = v;
        t[n + 1] = 0;
    }
    gmont_from52(z, P.L, st, t, n);
}

// t = x y R^-1 (the unique Montgomery product), then the fs policy
GMONT_HD static inline void gmont_mul(const gmont_par &P, uint32_t *z, const uint32_t *x,
    const uint32_t *y, int st)
{
    if (P.n52)
    {
        gmont_mul_r52(P, z, x, y, st);
        return;
    }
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

// the 52-bit-radix (FP64 engine) context: n limbs, lazy; NULL if N is even or
// has more than 52 n - 2 bits
static inline gmont_ctx *gmont_ctx_new_dpf(mpz_srcptr N, int n)
{
    if (n < 1 || n > GMONT_MAXN52 || mpz_even_p(N) || mpz_cmp_ui(N, 3) < 0)
        return NULL;
    if (mpz_sizeinbase(N, 2) > (size_t)(52 * n - 2))
        return NULL;
    const int L = (52 * n + 31) / 32;
    if (L > GMONT_MAXL) return NULL;
    gmont_ctx *c = new gmont_ctx;
    memset(&c->P, 0, sizeof c->P);
    c->P.L = L;
    c->P.fs = 0;
    c->P.n52 = n;
    mpz_init_set(c->N, N);
    mpz_inits(c->R2, c->Rinv, NULL);
    gmont_put(c->P.N, L, N);
    mpz_t M, R;
    mpz_inits(M, R, NULL);
    mpz_mul_ui(M, N, 2);
    gmont_put(c->P.M, L, M);
    gmont_to52(c->P.N52, n, c->P.N, L, 1);
    for (int j = 0; j < n; j++)
        c->P.Nd[j] = (double)c->P.N52[j];
    uint64_t n0 = c->P.N52[0], inv = 1;
    for (int i = 0; i < 6; i++)
        inv *= 2 - n0 * inv;                // Newton: inv = n0^-1 mod 2^64
    c->P.ninv52 = (0 - inv) & GMONT_M52;
    mpz_set_ui(R, 1);
    mpz_mul_2exp(R, R, 52 * n);
    mpz_mul(c->R2, R, R);
    mpz_mod(c->R2, c->R2, N);
    mpz_invert(c->Rinv, R, N);
    mpz_clears(M, R, NULL);
    return c;
}

// log2 R
static inline int gmont_rbits(const gmont_par &P) { return P.n52 ? 52 * P.n52 : 32 * P.L; }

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
    mpz_mul_2exp(t, a, gmont_rbits(c->P));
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
