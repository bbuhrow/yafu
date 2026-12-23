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
// the listed sizes.  All sizes through 2048 bits are on by default.
//
// TPI = 1 at every L, i.e. one thread owns a whole curve.  Run 4 measured
// TPI = 2 at 1022, 1024, 1280 and 1536 bits and it lost every time (421 vs 308
// at 1022), even though it carried no spill at all where TPI = 1 spilled 400
// bytes: the per-row shuffles for the Montgomery q digit and the carry cost
// more than the spill they remove.  gchilders' gmp-ecm fork measures the same
// ordering on this GPU across its whole TPI range (us per curve-bit, 768-bit
// kernels: TPI 1 0.00220, TPI 2 0.00264, TPI 4 0.00295, TPI 8 0.00368), so the
// trend continues past TPI = 2 and there is nothing above 1 worth building.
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
#define GMONT_TPI_20 1
#endif
#ifndef GMONT_TPI_24
#define GMONT_TPI_24 1
#endif
#ifndef GMONT_TPI_28
#define GMONT_TPI_28 1
#endif
#ifndef GMONT_TPI_32
#define GMONT_TPI_32 1
#endif

#ifndef GMONT_TPI_40
#define GMONT_TPI_40 1
#endif
#ifndef GMONT_L_40
#ifdef GMONT_LSEL                   // a restricted build lists what it wants
#define GMONT_L_40 0
#else
#define GMONT_L_40 1
#endif
#endif
#ifndef GMONT_TPI_48
#define GMONT_TPI_48 1
#endif
#ifndef GMONT_L_48
#ifdef GMONT_LSEL                   // a restricted build lists what it wants
#define GMONT_L_48 0
#else
#define GMONT_L_48 1
#endif
#endif
#ifndef GMONT_TPI_64
#define GMONT_TPI_64 1
#endif
#ifndef GMONT_L_64
#ifdef GMONT_LSEL                   // a restricted build lists what it wants
#define GMONT_L_64 0
#else
#define GMONT_L_64 1
#endif
#endif

// ---------------------------------------------------------------------------
// Per-L tuning, from the 2026-12-16 A100 package (run 4).  Two entries per
// word count, both overridable as -DGMONT_IL_<L>=n / -DGMONT_K_<L>=n:
//
//   GMONT_IL_<L>  independent products kept in flight (the interleave limit,
//                 1..4).  Two products hide each other's latency and pay for
//                 themselves up to L = 24; from L = 28 the second product no
//                 longer fits the register file and spills, and one product at
//                 a time is 19% faster at L = 28, 38% at L = 32 and 2.6x at
//                 L = 40.  The crossover is a register-file limit, so it moves
//                 with the architecture: re-measure it on a new target.
//   GMONT_K_<L>   multiplier rows per trip of the rolled loop.  It must divide
//                 L / TPI; CMont::KR falls back to 2 or 1 rows when it does
//                 not.  Measured best is L / 2 at L = 8, 16 and 20 (12% over
//                 K = 4 at L = 20), and K = 4 wherever one product is used.
//
// Measured winners (us/curve, B1 = 50000, 27648 curves, A100, run 4):
//   L= 8  256 bits  il 2 k 4   25.8
//   L=16  512 bits  il 2 k 8   81.2  (il 2 k 4: 91.8)
//   L=20  640 bits  il 2 k 10 127.4  (il 2 k 4: 135.5)
//   L=24  768 bits  il 2 k 6  185.0  (il 2 k 4: 195.7; k 12 unresolved, below)
//   L=28  896 bits  il 1 k 4  260.3  (il 2 k 4: 320.6, at 894 bits)
//   L=32 1024 bits  il 1 k 4  335.3  (il 2 k 4: 542.3)
//   L=40 1280 bits  il 1 k 4  563.0  (il 2 k 4: 1440.2)
//   L=48 1536 bits  il 1 k 4  853.6
//
// Unmeasured entries, to settle in the next package: L = 4 and L = 12 (no run-4
// case; K follows the L / 2 pattern of their measured neighbours), L = 24 at
// K = 12 (run 4's 766-bit K = 12 case came out faster than its own 768-bit case,
// which inverts the fs ordering every other variant shows, so that case is not
// usable and K = 6 is the conservative pick), and L = 64 at TPI 1 (run 4 timed
// 2048 bits only at TPI 2, 1880 us; il 1 k 4 follows L = 40 and L = 48).
// ---------------------------------------------------------------------------
#ifndef GMONT_IL_4
#define GMONT_IL_4 2
#endif
#ifndef GMONT_K_4
#define GMONT_K_4 2
#endif
#ifndef GMONT_IL_8
#define GMONT_IL_8 2
#endif
#ifndef GMONT_K_8
#define GMONT_K_8 4
#endif
#ifndef GMONT_IL_12
#define GMONT_IL_12 2
#endif
#ifndef GMONT_K_12
#define GMONT_K_12 6
#endif
#ifndef GMONT_IL_16
#define GMONT_IL_16 2
#endif
#ifndef GMONT_K_16
#define GMONT_K_16 8
#endif
#ifndef GMONT_IL_20
#define GMONT_IL_20 2
#endif
#ifndef GMONT_K_20
#define GMONT_K_20 10
#endif
#ifndef GMONT_IL_24
#define GMONT_IL_24 2
#endif
#ifndef GMONT_K_24
#define GMONT_K_24 6
#endif
#ifndef GMONT_IL_28
#define GMONT_IL_28 1
#endif
#ifndef GMONT_K_28
#define GMONT_K_28 4
#endif
#ifndef GMONT_IL_32
#define GMONT_IL_32 1
#endif
#ifndef GMONT_K_32
#define GMONT_K_32 4
#endif
#ifndef GMONT_IL_40
#define GMONT_IL_40 1
#endif
#ifndef GMONT_K_40
#define GMONT_K_40 4
#endif
#ifndef GMONT_IL_48
#define GMONT_IL_48 1
#endif
#ifndef GMONT_K_48
#define GMONT_K_48 4
#endif
#ifndef GMONT_IL_64
#define GMONT_IL_64 1
#endif
#ifndef GMONT_K_64
#define GMONT_K_64 4
#endif

// GMONT_LAZY6_<L>: skip the intermediate sum correction at this L (Edwards
// only, fs = 0, N < R/64; see gmont_ops_c.h addsub1).  Off everywhere: run 4
// measured it against a K = 4 build and the 9% it gained at L = 20 and L = 28
// is the same 9% the right loop width gains, so the two are confounded and it
// was a 2% loss at L = 24 and L = 32.  Re-measure it against this table.
#ifndef GMONT_LAZY6
#define GMONT_LAZY6 0
#endif

// -DGMONT_INTERLEAVE=n and -DGMONT_LOOP_K=n override every entry of the table
// at once, which is how the experiment package builds one variant per setting;
// the per-L macros above override a single entry.  Neither has a default, so
// an unset flag leaves the table in control.
#ifdef GMONT_INTERLEAVE
#define GMONT_IL_OF(l) GMONT_INTERLEAVE
#else
#define GMONT_IL_OF(l) GMONT_IL_##l
#endif
#ifdef GMONT_LOOP_K
#define GMONT_K_OF(l) GMONT_LOOP_K
#else
#define GMONT_K_OF(l) GMONT_K_##l
#endif

// per-L tuning as compile-time constants.  The primary template covers any L
// the table does not list (CMont is instantiated at other L by the host tests).
template <int L> struct gm_tune
{
#ifdef GMONT_INTERLEAVE
    enum { il = GMONT_INTERLEAVE };
#else
    enum { il = 2 };
#endif
#ifdef GMONT_LOOP_K
    enum { k = GMONT_LOOP_K };
#else
    enum { k = 4 };
#endif
    enum { lazy6 = GMONT_LAZY6 };
};
#define GMONT_TUNE(l)                                                       \
    template <> struct gm_tune<l> {                                         \
        enum { il = GMONT_IL_OF(l), k = GMONT_K_OF(l), lazy6 = GMONT_LAZY6 }; \
        static_assert((int)il >= 1 && (int)il <= 4,                         \
            "GMONT_IL_" #l ": the interleave limit is 1..4");               \
        static_assert((int)k >= 1, "GMONT_K_" #l " >= 1");                  \
    };
GMONT_TUNE(4) GMONT_TUNE(8) GMONT_TUNE(12) GMONT_TUNE(16) GMONT_TUNE(20)
GMONT_TUNE(24) GMONT_TUNE(28) GMONT_TUNE(32) GMONT_TUNE(40) GMONT_TUNE(48)
GMONT_TUNE(64)
#undef GMONT_TUNE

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

// GMONT_ON(on, X, l, t): X(l, t, 0) X(l, t, 1) if `on` is 1, nothing if it is 0
#define GMONT_ON(on, X, l, t) GMONT_ON_(on, X, l, t)
#define GMONT_ON_(on, X, l, t) GMONT_ON_##on(X, l, t)
#define GMONT_ON_0(X, l, t)
#define GMONT_ON_1(X, l, t) X(l, t, 0) X(l, t, 1)

// GMONT_SEL(X, l, t): L = l unless GMONT_LSEL restricts the build to a subset
#if defined(GMONT_LSEL)
#define GMONT_SEL(X, l, t) GMONT_ON(GMONT_LON(l), X, l, t)
#else
#define GMONT_SEL(X, l, t) X(l, t, 0) X(l, t, 1)
#endif

// The sizes over 1024 bits are always gated on their own GMONT_L_<l> (on by
// default, so `run` reaches 2048 bits on CIOS), whether or not GMONT_LSEL is
// restricting the rest.  Turn them off with -DGMONT_L_40=0 etc. when a build
// only needs the smaller sizes and nvcc time or memory is the constraint.
#define GMONT_WSEL(X, l, t) GMONT_ON(GMONT_L_##l, X, l, t)
#define GMONT_WIDE(X) GMONT_WSEL(X, 40, GMONT_TPI_40) GMONT_WSEL(X, 48, GMONT_TPI_48) \
    GMONT_WSEL(X, 64, GMONT_TPI_64)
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
