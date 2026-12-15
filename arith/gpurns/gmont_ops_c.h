/*
 * CMont<L, TPI, FS>: the CIOS Montgomery engine for the option-C Edwards
 * kernels (grns_edw_ops_c.h point code, grns_gpu.cu kernels).  See
 * docs/gpu_ecm_cios_plan.md.
 *
 * Mapping: a curve's numbers (L 32-bit words, Montgomery form, gmont.h) are
 * spread over TPI adjacent lanes of one warp, W = L / TPI words per lane,
 * lane rank k holding words [k W, (k+1) W).  A block is GMONT_WPB warps, i.e.
 * TPB = 32 GMONT_WPB threads and CPB = TPB / TPI curves.  No shared memory and
 * no barriers: the only communication is shuffles inside a curve's lanes.
 *
 * One algorithm, two exchange policies:
 *   device: one rank per thread (NR = 1); exchanges are __shfl_sync /
 *           __ballot_sync within the TPI-lane segment;
 *   host:   all TPI ranks of one curve in one call (NR = TPI); exchanges read
 *           the other ranks' arrays.
 * So the host test (grns_edwc_test) runs the very per-rank code the GPU runs,
 * and every result equals gmont.h's reference functions (the Montgomery
 * product is unique), which the GPU check compares word for word.
 *
 * CIOS per product, outer step i = 0 .. L-1 (word i of y, owned by rank i / W):
 *   bi = y_i (broadcast);  t += x * bi;  m = t_0 * n' (rank 0, broadcast);
 *   t += m * N;  t >>= 32 (each rank takes its upper neighbour's low word).
 * Each rank keeps its W words plus a two-word overflow (the part of its slice
 * sum at and above 2^(32 W)), which belongs to the next rank's position 0 and
 * is folded in by the shift.  After L steps the overflows are added into the
 * next ranks and the remaining 0/1 carries resolved with one carry-lookahead
 * over a ballot (generate / propagate bits), so no data-dependent loop.
 */

#ifndef GMONT_OPS_C_H
#define GMONT_OPS_C_H

#include "gmont.h"
#include "grns_edw_ops_c.h"

#ifndef GMONT_WPB
#define GMONT_WPB 8                 // warps per block (block = 32 GMONT_WPB threads); A100 run 1:
                                    // 8 beat 4 (fewer resident warps per SM was faster)
#endif
#ifndef GMONT_V_PTX
#define GMONT_V_PTX 1               // device rows as PTX madc chains (0: portable 64-bit C)
#endif
#ifndef GMONT_V_SQR
#define GMONT_V_SQR 0               // squaring rounds use a squaring product (TPI = 1 only)
#endif
#if defined(__CUDA_ARCH__)
#define GMONT_NOUNROLL _Pragma("unroll 1")
#else
#define GMONT_NOUNROLL
#endif
#ifndef GMONT_OUTER_UNROLL
#define GMONT_OUTER_UNROLL 0        // 1: unroll the outer (rank) loop too (more code, TPI > 1)
#endif
#ifndef GMONT_INTERLEAVE
#define GMONT_INTERLEAVE 4
#endif
static_assert(GMONT_INTERLEAVE >= 1 && GMONT_INTERLEAVE <= 4, "interleave must be 1..4");
#ifndef GMONT_DUAL_ROLL
#define GMONT_DUAL_ROLL 0
#endif
#ifndef GMONT_V_DUAL
#define GMONT_V_DUAL 1              // TPI = 1: dual (even / odd position) accumulators, see gm_dual
#endif
#ifndef GMONT_LOOP_MINL
#define GMONT_LOOP_MINL 24          // L >= this: rolled multiplier loop, GMONT_LOOP_K rows per trip
                                    // (gmp-ecm's GPU code unrolls only up to L = 20); 99: never
#endif
#ifndef GMONT_LOOP_K
#define GMONT_LOOP_K 4              // rows per trip of the rolled loop (falls to 2 or 1 if it
                                    // does not divide W)
#endif
#ifndef GDPF_LOOP_MINN
#define GDPF_LOOP_MINN 13           // FP64 engine: n >= this: rolled row loop, GDPF_LOOP_K rows per trip
#endif
#ifndef GDPF_LOOP_K
#define GDPF_LOOP_K 4               // (the largest divisor of n up to this)
#endif
#ifndef GMONT_NOINLINE
#define GMONT_NOINLINE 0            // device: each product is a call to one out-of-line copy per
                                    // config (gm_mul_ni) instead of being inlined at every call site
                                    // of the point formulas: ~10x less kernel code, products no
                                    // longer interleaved, and a call / argument copy per product
#endif

// ---------------------------------------------------------------------------
// carry-flag primitives.  Device: one PTX instruction each, the carry in the
// hardware flag (each chain must be an uninterrupted sequence of these).
// Host: the same semantics on an explicit flag, so host tests check the exact
// instruction sequence the device runs.  acc is in / out.
// ---------------------------------------------------------------------------

struct GmCC
{
#if !defined(__CUDA_ARCH__)
    uint32_t f;
#endif
};

#if defined(__CUDA_ARCH__)
#define GM_ASM(s, acc, ...) asm volatile(s : "+r"(acc) : __VA_ARGS__)
GRNS_HDI void gm_madlo_cc(GmCC &, uint32_t &acc, uint32_t a, uint32_t b)
{ GM_ASM("mad.lo.cc.u32 %0, %1, %2, %0;", acc, "r"(a), "r"(b)); }
GRNS_HDI void gm_madclo_cc(GmCC &, uint32_t &acc, uint32_t a, uint32_t b)
{ GM_ASM("madc.lo.cc.u32 %0, %1, %2, %0;", acc, "r"(a), "r"(b)); }
GRNS_HDI void gm_madchi_cc(GmCC &, uint32_t &acc, uint32_t a, uint32_t b)
{ GM_ASM("madc.hi.cc.u32 %0, %1, %2, %0;", acc, "r"(a), "r"(b)); }
GRNS_HDI void gm_addc_cc(GmCC &, uint32_t &acc)
{ asm volatile("addc.cc.u32 %0, %0, 0;" : "+r"(acc)); }
GRNS_HDI void gm_addc(GmCC &, uint32_t &acc)
{ asm volatile("addc.u32 %0, %0, 0;" : "+r"(acc)); }
#undef GM_ASM
#else
static inline void gm_madlo_cc(GmCC &c, uint32_t &acc, uint32_t a, uint32_t b)
{ uint64_t v = (uint64_t)acc + (uint32_t)(a * b); acc = (uint32_t)v; c.f = (uint32_t)(v >> 32); }
static inline void gm_madclo_cc(GmCC &c, uint32_t &acc, uint32_t a, uint32_t b)
{ uint64_t v = (uint64_t)acc + (uint32_t)(a * b) + c.f; acc = (uint32_t)v; c.f = (uint32_t)(v >> 32); }
static inline void gm_madchi_cc(GmCC &c, uint32_t &acc, uint32_t a, uint32_t b)
{ uint64_t v = (uint64_t)acc + (uint32_t)(((uint64_t)a * b) >> 32) + c.f; acc = (uint32_t)v; c.f = (uint32_t)(v >> 32); }
static inline void gm_addc_cc(GmCC &c, uint32_t &acc)
{ uint64_t v = (uint64_t)acc + c.f; acc = (uint32_t)v; c.f = (uint32_t)(v >> 32); }
static inline void gm_addc(GmCC &c, uint32_t &acc)
{ acc += c.f; }
#endif

// One CIOS row on dual accumulators, by absolute word position p:
//   E holds 64-bit pairs at (even p, p+1), O at (odd p, p+1),
// so every product a[j] b (at position i + j) adds into an aligned register
// pair of one of them -- two carry chains, no realignment moves, and the
// per-step shift of CIOS is just which positions are live (renaming, as the
// loops are fully unrolled).  Each chain ends with one addc into the word above
// its top, at position i + L or i + L + 1: no product has reached those
// positions yet (step i's products end at i + L), so the word holds at most the
// few carries of steps i - 1 and i and cannot overflow.
template <int L>
GRNS_HDI void gm_dual_row(uint32_t (&E)[2 * L + 4], uint32_t (&O)[2 * L + 4], const uint32_t *a,
    uint32_t b, const int i)
{
    GRNS_UNROLL
    for (int par = 0; par < 2; par++)
    {
        uint32_t (&A)[2 * L + 4] = par ? O : E;
        const int j0 = (i + par) & 1;            // first j with (i + j) of this parity
        if (j0 >= L)
            continue;
        GmCC cc;
        int top = 0;
        GRNS_UNROLL
        for (int j = j0; j < L; j += 2)
        {
            const int p = i + j;
            if (j == j0)
                gm_madlo_cc(cc, A[p], a[j], b);
            else
                gm_madclo_cc(cc, A[p], a[j], b);
            gm_madchi_cc(cc, A[p + 1], a[j], b);
            top = p + 1;
        }
        gm_addc(cc, A[top + 1]);
    }
}

// ---------------------------------------------------------------------------
// exchange policies
// ---------------------------------------------------------------------------

#if defined(__CUDA_ARCH__)
template <int TPI>
struct GmX
{
    enum { NR = 1 };
    static __device__ __forceinline__ int rank(int) { return (int)(threadIdx.x & (TPI - 1)); }
    // v at rank src (the same value for every rank)
    static __device__ __forceinline__ uint32_t from(const uint32_t (&v)[1], int src)
    {
        return TPI == 1 ? v[0] : __shfl_sync(0xffffffffu, v[0], src, TPI);
    }
    // v at rank r + 1 (0 at the top rank)
    static __device__ __forceinline__ uint32_t down(const uint32_t (&v)[1], int)
    {
        if (TPI == 1)
            return 0;
        const uint32_t x = __shfl_down_sync(0xffffffffu, v[0], 1, TPI);
        return rank(0) == TPI - 1 ? 0u : x;
    }
    // v at rank r - 1 (0 at rank 0)
    static __device__ __forceinline__ uint32_t up(const uint32_t (&v)[1], int)
    {
        if (TPI == 1)
            return 0;
        const uint32_t x = __shfl_up_sync(0xffffffffu, v[0], 1, TPI);
        return rank(0) == 0 ? 0u : x;
    }
    // bit k = (b at rank k) & 1
    static __device__ __forceinline__ uint32_t mask(const uint32_t (&b)[1])
    {
        if (TPI == 1)
            return b[0] & 1u;
        const uint32_t m = __ballot_sync(0xffffffffu, b[0] & 1u);
        const uint32_t sh = threadIdx.x & 31 & ~(uint32_t)(TPI - 1);
        return TPI == 32 ? m : (m >> sh) & ((1u << TPI) - 1);
    }
};
#else
template <int TPI>
struct GmX
{
    enum { NR = TPI };
    static inline int rank(int j) { return j; }
    static inline uint32_t from(const uint32_t (&v)[TPI], int src) { return v[src]; }
    static inline uint32_t down(const uint32_t (&v)[TPI], int j) { return j + 1 < TPI ? v[j + 1] : 0u; }
    static inline uint32_t up(const uint32_t (&v)[TPI], int j) { return j > 0 ? v[j - 1] : 0u; }
    static inline uint32_t mask(const uint32_t (&b)[TPI])
    {
        uint32_t m = 0;
        for (int j = 0; j < TPI; j++)
            m |= (b[j] & 1u) << j;
        return m;
    }
};
#endif

// carry lookahead over the ranks of one curve: g = carry out of each rank with
// carry-in 0, p = rank passes a carry-in through.  Returns the carry-in mask
// and the carry out of the top rank in *top.
template <int TPI>
GRNS_HDI uint32_t gm_lookahead(uint32_t g, uint32_t p, uint32_t *top)
{
    uint32_t c = 0, cin = 0;
    GRNS_UNROLL
    for (int k = 0; k < TPI; k++)
    {
        cin |= c << k;
        c = ((g >> k) & 1u) | ((p >> k) & 1u & c);
    }
    *top = c;
    return cin;
}

// ---------------------------------------------------------------------------
// word rows: t[0 .. W+1] (W words + two overflow words) += a[0 .. W-1] * b
// ---------------------------------------------------------------------------

template <int W>
GRNS_HDI void gm_row(uint32_t (&t)[W + 2], const uint32_t *a, uint32_t b)
{
#if defined(__CUDA_ARCH__) && GMONT_V_PTX
    // two independent chains, even and odd products, each a run of
    // (mad.lo, mad.hi) pairs on adjacent words, which ptxas can fuse into
    // IMAD.WIDE.U32(.X); both carry out into the overflow words
    asm volatile("mad.lo.cc.u32 %0, %1, %2, %0;" : "+r"(t[0]) : "r"(a[0]), "r"(b));
    asm volatile("madc.hi.cc.u32 %0, %1, %2, %0;" : "+r"(t[1]) : "r"(a[0]), "r"(b));
    GRNS_UNROLL
    for (int j = 2; j < W; j += 2)
    {
        asm volatile("madc.lo.cc.u32 %0, %1, %2, %0;" : "+r"(t[j]) : "r"(a[j]), "r"(b));
        asm volatile("madc.hi.cc.u32 %0, %1, %2, %0;" : "+r"(t[j + 1]) : "r"(a[j]), "r"(b));
    }
    // even chain's last hi went to t[W - 1] (W even) or t[W] (W odd)
    if (W & 1)
        asm volatile("addc.u32 %0, %0, 0;" : "+r"(t[W + 1]));
    else
    {
        asm volatile("addc.cc.u32 %0, %0, 0;" : "+r"(t[W]));
        asm volatile("addc.u32 %0, %0, 0;" : "+r"(t[W + 1]));
    }
    if (W > 1)
    {
        asm volatile("mad.lo.cc.u32 %0, %1, %2, %0;" : "+r"(t[1]) : "r"(a[1]), "r"(b));
        asm volatile("madc.hi.cc.u32 %0, %1, %2, %0;" : "+r"(t[2]) : "r"(a[1]), "r"(b));
        GRNS_UNROLL
        for (int j = 3; j < W; j += 2)
        {
            asm volatile("madc.lo.cc.u32 %0, %1, %2, %0;" : "+r"(t[j]) : "r"(a[j]), "r"(b));
            asm volatile("madc.hi.cc.u32 %0, %1, %2, %0;" : "+r"(t[j + 1]) : "r"(a[j]), "r"(b));
        }
        // odd chain ends at t[W] (W even) or t[W - 1] (W odd)
        if (W & 1)
        {
            asm volatile("addc.cc.u32 %0, %0, 0;" : "+r"(t[W]));
            asm volatile("addc.u32 %0, %0, 0;" : "+r"(t[W + 1]));
        }
        else
            asm volatile("addc.u32 %0, %0, 0;" : "+r"(t[W + 1]));
    }
#else
    uint64_t c = 0;
    GRNS_UNROLL
    for (int j = 0; j < W; j++)
    {
        const uint64_t v = (uint64_t)t[j] + (uint64_t)a[j] * b + c;
        t[j] = (uint32_t)v;
        c = v >> 32;
    }
    const uint64_t v = (uint64_t)t[W] + c;
    t[W] = (uint32_t)v;
    t[W + 1] += (uint32_t)(v >> 32);
#endif
}

// ---------------------------------------------------------------------------
// GMONT_NOINLINE: one out-of-line product per config; operands and result by
// value (registers under the call ABI), parameters from global memory
// (c_gmpar, uploaded by the driver before each launch)
// ---------------------------------------------------------------------------

template <int W>
struct GmW
{
    uint32_t w[W];
};
#if GMONT_NOINLINE && defined(__CUDACC__)
__device__ gmont_par c_gmpar;            // global (the 64 KB constant bank is full of RNS tables)
template <class C, int SQ>
__device__ __noinline__ GmW<C::W> gm_mul_ni(GmW<C::W> x, GmW<C::W> y);
#endif

// ---------------------------------------------------------------------------
// the engine
// ---------------------------------------------------------------------------

template <int L_, int TPI, int FS>
struct CMont
{
    enum {
        L = L_, W = L_ / TPI,
        TPB = 32 * GMONT_WPB, CPB = TPB / TPI, T = GMONT_WPB,
        NW = L_ / TPI, MONT = 1, CT = 0,
        LOOP = L_ >= GMONT_LOOP_MINL,
        KR = !LOOP ? L_ / TPI : (L_ / TPI) % GMONT_LOOP_K == 0 ? GMONT_LOOP_K : (L_ / TPI) % 2 == 0 ? 2 : 1
    };
    static_assert(L_ % TPI == 0 && (TPI & (TPI - 1)) == 0 && TPI <= 32, "TPI: a power of 2 dividing L");
    static_assert(TPI == 1 || L_ / TPI >= 2, "W >= 2 when TPI > 1 (overflow resolution)");
    static_assert(L_ <= GMONT_MAXL, "L <= GMONT_MAXL");
    typedef GmX<TPI> G;
    enum { NR = G::NR };
#if defined(__CUDA_ARCH__)
    enum { LN = 1 };
#else
    enum { LN = TPB };                          // the host walks every thread slot of a block
#endif
    typedef CV<W, LN> V;
    typedef gmont_par Par;
    typedef MEng Eng;

    const gmont_par &P;
#if defined(__CUDA_ARCH__)
    uint32_t nr[TPI > 1 ? W : 1], mr[TPI > 1 ? W : 1];    // this rank's words of N and M (TPI > 1)
#endif

    GRNS_HDI CMont(const gmont_par &p, uint32_t *) : P(p)
    {
#if defined(__CUDA_ARCH__)
        if (TPI > 1)
        {
            const int k = G::rank(0);
            GRNS_UNROLL
            for (int w = 0; w < W; w++)
            {
                nr[w] = P.N[k * W + w];
                mr[w] = P.M[k * W + w];
            }
        }
#endif
    }
    static size_t shwords() { return 0; }
    static const char *kind() { return "mont"; }
    static bool match(const gmont_par &p) { return p.L == L_ && p.fs == FS && p.n52 == 0; }
    static double macs(const gmont_par &) { return 2.0 * L_ * L_ + L_; }
    static GRNS_HDI size_t blk_words(int nval) { return (size_t)nval * W * TPB; }

    // word w of local rank j's slice of N / M
    GRNS_HDI uint32_t Nw(int j, int w) const
    {
#if defined(__CUDA_ARCH__)
        (void)j;
        return TPI > 1 ? nr[w] : P.N[w];
#else
        return P.N[G::rank(j) * W + w];
#endif
    }
    GRNS_HDI uint32_t Mw(int j, int w) const
    {
#if defined(__CUDA_ARCH__)
        (void)j;
        return TPI > 1 ? mr[w] : P.M[w];
#else
        return P.M[G::rank(j) * W + w];
#endif
    }

    // state layout: word w of value idx of thread slot s of a block at
    // blk[(idx W + w) TPB + s]; curve c = s / TPI, rank = s % TPI
    GRNS_HDI void load(V &v, const uint32_t *blk, int idx) const
    {
        for (int sl = 0; sl < LN; sl++)
        {
#if defined(__CUDA_ARCH__)
            const int s = threadIdx.x;
#else
            const int s = sl;
#endif
            GRNS_UNROLL
            for (int w = 0; w < W; w++)
                v.w[sl][w] = blk[((size_t)idx * W + w) * TPB + s];
        }
    }
    GRNS_HDI void store(const V &v, uint32_t *blk, int idx) const
    {
        for (int sl = 0; sl < LN; sl++)
        {
#if defined(__CUDA_ARCH__)
            const int s = threadIdx.x;
#else
            const int s = sl;
#endif
            GRNS_UNROLL
            for (int w = 0; w < W; w++)
                blk[((size_t)idx * W + w) * TPB + s] = v.w[sl][w];
        }
    }

    // ---- multi-rank helpers on one curve (local ranks j < NR, slots s0 + j) ----

    // s[j] += cin bit of rank j (a lookahead result); no carry out by construction
    static GRNS_HDI void add_cin(uint32_t (&s)[NR][W], uint32_t cin)
    {
        GRNS_UNROLL
        for (int j = 0; j < NR; j++)
        {
            uint32_t c = (cin >> G::rank(j)) & 1u;
            GRNS_UNROLL
            for (int w = 0; w < W; w++)
            {
                const uint32_t x = s[j][w] + c;
                c = c & (x == 0);
                s[j][w] = x;
            }
        }
    }
    // s[j] -= borrow-in bit of rank j; no borrow out by construction
    static GRNS_HDI void sub_bin(uint32_t (&s)[NR][W], uint32_t bin)
    {
        GRNS_UNROLL
        for (int j = 0; j < NR; j++)
        {
            uint32_t b = (bin >> G::rank(j)) & 1u;
            GRNS_UNROLL
            for (int w = 0; w < W; w++)
            {
                const uint32_t x = s[j][w];
                s[j][w] = x - b;
                b = b & (x == 0);
            }
        }
    }
    // d = s - (M or N) across the ranks; returns the borrow out of the top rank
    template <int USE_M>
    GRNS_HDI uint32_t sub_mod(uint32_t (&d)[NR][W], const uint32_t (&s)[NR][W]) const
    {
        uint32_t g[NR], pz[NR], top;
        GRNS_UNROLL
        for (int j = 0; j < NR; j++)
        {
            uint32_t b = 0, z = 1;
            GRNS_UNROLL
            for (int w = 0; w < W; w++)
            {
                const uint32_t m = USE_M ? Mw(j, w) : Nw(j, w);
                const uint64_t v = (uint64_t)s[j][w] - m - b;
                d[j][w] = (uint32_t)v;
                b = (uint32_t)(v >> 63);
                z &= (d[j][w] == 0);
            }
            g[j] = b;
            pz[j] = z;
        }
        const uint32_t bin = gm_lookahead<TPI>(G::mask(g), G::mask(pz), &top);
        sub_bin(d, bin);
        return top;
    }

    // one curve's add / sub (ranks s0 .. s0 + NR - 1 of the value slots)
    template <int SUB>
    GRNS_HDI void addsub1(V &z, const V &x, const V &y, int s0) const
    {
        uint32_t s[NR][W], g[NR], p[NR], top;
        GRNS_UNROLL
        for (int j = 0; j < NR; j++)
        {
            uint32_t c = 0, q = 1;
            GRNS_UNROLL
            for (int w = 0; w < W; w++)
            {
                const uint32_t a = x.w[s0 + j][w], b = y.w[s0 + j][w];
                if (SUB)
                {
                    const uint64_t v = (uint64_t)a - b - c;
                    s[j][w] = (uint32_t)v;
                    c = (uint32_t)(v >> 63);
                    q &= (s[j][w] == 0);
                }
                else
                {
                    const uint64_t v = (uint64_t)a + b + c;
                    s[j][w] = (uint32_t)v;
                    c = (uint32_t)(v >> 32);
                    q &= (s[j][w] == 0xffffffffu);
                }
            }
            g[j] = c;
            p[j] = q;
        }
        const uint32_t cin = gm_lookahead<TPI>(G::mask(g), G::mask(p), &top);
        if (SUB)
        {
            sub_bin(s, cin);
            // negative (top borrow): add M; the carry out is dropped
            const uint32_t msk = top ? 0xffffffffu : 0u;
            uint32_t g2[NR], p2[NR], t2;
            GRNS_UNROLL
            for (int j = 0; j < NR; j++)
            {
                uint32_t c = 0, q = 1;
                GRNS_UNROLL
                for (int w = 0; w < W; w++)
                {
                    const uint64_t v = (uint64_t)s[j][w] + (Mw(j, w) & msk) + c;
                    s[j][w] = (uint32_t)v;
                    c = (uint32_t)(v >> 32);
                    q &= (s[j][w] == 0xffffffffu);
                }
                g2[j] = c;
                p2[j] = q;
            }
            add_cin(s, gm_lookahead<TPI>(G::mask(g2), G::mask(p2), &t2));
            GRNS_UNROLL
            for (int j = 0; j < NR; j++)
                GRNS_UNROLL
                for (int w = 0; w < W; w++)
                    z.w[s0 + j][w] = s[j][w];
        }
        else
        {
            add_cin(s, cin);
#if GMONT_LAZY6
            // Edwards only, N < R/64. Subtrahends remain < 2N, so the
            // existing borrow correction suffices. Sums can reach 6N
            // (C+G in doubling); products < 36N^2 reduce back below 2N.
            if (!FS && !P.n52 && (P.N[L_ - 1] >> 26) == 0)
            {
                GRNS_UNROLL
                for (int j = 0; j < NR; j++)
                    GRNS_UNROLL
                    for (int w = 0; w < W; w++)
                        z.w[s0 + j][w] = s[j][w];
                return;
            }
#endif
            uint32_t d[NR][W];
            const uint32_t bt = sub_mod<1>(d, s);
            const bool use_d = top || !bt;
            GRNS_UNROLL
            for (int j = 0; j < NR; j++)
                GRNS_UNROLL
                for (int w = 0; w < W; w++)
                    z.w[s0 + j][w] = use_d ? d[j][w] : s[j][w];
        }
    }

    GRNS_HDI void add(V &z, const V &x, const V &y) const
    {
        for (int s0 = 0; s0 < LN; s0 += NR)
            addsub1<0>(z, x, y, s0);
    }
    GRNS_HDI void sub(V &z, const V &x, const V &y) const
    {
        for (int s0 = 0; s0 < LN; s0 += NR)
            addsub1<1>(z, x, y, s0);
    }

    // CNT independent Montgomery products for one curve, interleaved step by step
    template <int CNT>
    GRNS_HDI void mul1(const CMulOp<V> (&op)[CNT], int s0) const
    {
        uint32_t t[CNT][NR][W + 2];
        GRNS_UNROLL
        for (int k = 0; k < CNT; k++)
            GRNS_UNROLL
            for (int j = 0; j < NR; j++)
                GRNS_UNROLL
                for (int w = 0; w < W + 2; w++)
                    t[k][j][w] = 0;

        // outer: the rank that owns the y words; inner: its W words
#if GMONT_OUTER_UNROLL
        GRNS_UNROLL
#else
GMONT_NOUNROLL
#endif
        for (int src = 0; src < TPI; src++)
        {
            // the y words, KR rows per loop trip (KR = W: one trip, fully
            // unrolled; LOOP: a rolled loop, the copy shifted down KR words
            // per trip so the rows index it statically)
            uint32_t yr[CNT][NR][W];
            GRNS_UNROLL
            for (int k = 0; k < CNT; k++)
                GRNS_UNROLL
                for (int j = 0; j < NR; j++)
                    GRNS_UNROLL
                    for (int w = 0; w < W; w++)
                        yr[k][j][w] = op[k].y->w[s0 + j][w];
GMONT_NOUNROLL
            for (int wc = 0; wc < W; wc += KR)
            {
                GRNS_UNROLL
                for (int kk = 0; kk < KR; kk++)
                {
                    GRNS_UNROLL
                    for (int k = 0; k < CNT; k++)
                    {
                        uint32_t yv[NR];
                        GRNS_UNROLL
                        for (int j = 0; j < NR; j++)
                            yv[j] = yr[k][j][kk];
                        const uint32_t bi = G::from(yv, src);
                        GRNS_UNROLL
                        for (int j = 0; j < NR; j++)
                            gm_row<W>(t[k][j], op[k].x->w[s0 + j], bi);
                    }
                    GRNS_UNROLL
                    for (int k = 0; k < CNT; k++)
                    {
                        uint32_t t0[NR];
                        GRNS_UNROLL
                        for (int j = 0; j < NR; j++)
                            t0[j] = t[k][j][0];
                        const uint32_t m = G::from(t0, 0) * P.ninv;
                        GRNS_UNROLL
                        for (int j = 0; j < NR; j++)
                        {
                            uint32_t nw[W];
                            GRNS_UNROLL
                            for (int w = 0; w < W; w++)
                                nw[w] = Nw(j, w);
                            gm_row<W>(t[k][j], nw, m);
                        }
                    }
                    // t >>= 32: rank r's top word gets rank r+1's word 0 plus r's overflow
                    GRNS_UNROLL
                    for (int k = 0; k < CNT; k++)
                    {
                        uint32_t t0[NR], nb[NR];
                        GRNS_UNROLL
                        for (int j = 0; j < NR; j++)
                            t0[j] = t[k][j][0];
                        GRNS_UNROLL
                        for (int j = 0; j < NR; j++)
                            nb[j] = G::down(t0, j);
                        GRNS_UNROLL
                        for (int j = 0; j < NR; j++)
                        {
                            GRNS_UNROLL
                            for (int w = 0; w < W - 1; w++)
                                t[k][j][w] = t[k][j][w + 1];
                            const uint64_t v = (uint64_t)t[k][j][W] + nb[j];
                            t[k][j][W - 1] = (uint32_t)v;
                            t[k][j][W] = t[k][j][W + 1] + (uint32_t)(v >> 32);
                            t[k][j][W + 1] = 0;
                        }
                    }
                }
                GRNS_UNROLL
                for (int k = 0; k < CNT; k++)
                    GRNS_UNROLL
                    for (int j = 0; j < NR; j++)
                        GRNS_UNROLL
                        for (int w = 0; w + KR < W; w++)
                            yr[k][j][w] = yr[k][j][w + KR];
            }
        }

        // resolve: rank r adds rank r-1's overflow, then 0/1 carries by lookahead
        GRNS_UNROLL
        for (int k = 0; k < CNT; k++)
        {
            uint32_t olo[NR], ohi[NR], g[NR], p[NR], s[NR][W], top;
            GRNS_UNROLL
            for (int j = 0; j < NR; j++)
            {
                olo[j] = t[k][j][W];
                ohi[j] = t[k][j][W + 1];
            }
            GRNS_UNROLL
            for (int j = 0; j < NR; j++)
            {
                const uint32_t ilo = G::up(olo, j), ihi = G::up(ohi, j);
                uint64_t c = 0;
                uint32_t q = 1;
                GRNS_UNROLL
                for (int w = 0; w < W; w++)
                {
                    const uint32_t inc = (w == 0) ? ilo : (w == 1) ? ihi : 0u;
                    const uint64_t v = (uint64_t)t[k][j][w] + inc + c;
                    s[j][w] = (uint32_t)v;
                    c = v >> 32;
                    q &= (s[j][w] == 0xffffffffu);
                }
                g[j] = (uint32_t)c;
                p[j] = q;
            }
            const uint32_t cin = gm_lookahead<TPI>(G::mask(g), G::mask(p), &top);
            add_cin(s, cin);
            if (FS)
            {
                // the bit above 32 L: the top rank's overflow plus the final carry
                const uint32_t ctop = G::from(olo, TPI - 1) + top;
                uint32_t d[NR][W];
                const uint32_t bt = sub_mod<0>(d, s);
                const bool use_d = ctop || !bt;
                GRNS_UNROLL
                for (int j = 0; j < NR; j++)
                    GRNS_UNROLL
                    for (int w = 0; w < W; w++)
                        s[j][w] = use_d ? d[j][w] : s[j][w];
            }
            GRNS_UNROLL
            for (int j = 0; j < NR; j++)
                GRNS_UNROLL
                for (int w = 0; w < W; w++)
                    op[k].z->w[s0 + j][w] = s[j][w];
        }
    }

#if GMONT_V_SQR
    // z = x^2 R^-1 for TPI = 1: cross products once, doubled, plus the diagonal,
    // then a separate Montgomery reduction of the 2L-word square (the same
    // unique result as mul1).  S(S+1)/2 + S^2 + S MACs instead of 2 S^2 + S.
    template <int CNT>
    GRNS_HDI void sqr1(const CMulOp<V> (&op)[CNT], int s0) const
    {
        GRNS_UNROLL
        for (int k = 0; k < CNT; k++)
        {
            const uint32_t *x = op[k].x->w[s0];
            uint32_t T[2 * W + 2];
            GRNS_UNROLL
            for (int i = 0; i < 2 * W + 2; i++)
                T[i] = 0;
            // cross products x_i x_j, i < j, at word i + j
            GRNS_UNROLL
            for (int i = 0; i < W - 1; i++)
            {
                uint64_t c = 0;
                GRNS_UNROLL
                for (int j = i + 1; j < W; j++)
                {
                    const uint64_t v = (uint64_t)T[i + j] + (uint64_t)x[i] * x[j] + c;
                    T[i + j] = (uint32_t)v;
                    c = v >> 32;
                }
                T[i + W] = (uint32_t)c;
            }
            // T = 2 T + diagonal
            {
                uint64_t c = 0;
                uint32_t prev = 0;
                GRNS_UNROLL
                for (int i = 0; i < 2 * W; i++)
                {
                    const uint32_t d2 = (T[i] << 1) | (prev >> 31);
                    prev = T[i];
                    const uint64_t sq = (uint64_t)x[i / 2] * x[i / 2];
                    const uint32_t dg = (i & 1) ? (uint32_t)(sq >> 32) : (uint32_t)sq;
                    const uint64_t v = (uint64_t)d2 + dg + c;
                    T[i] = (uint32_t)v;
                    c = v >> 32;
                }
                T[2 * W] = (uint32_t)c;
            }
            // Montgomery reduction: W steps of T += (T_i n') N 2^(32 i)
            GRNS_UNROLL
            for (int i = 0; i < W; i++)
            {
                const uint32_t m = T[i] * P.ninv;
                uint64_t c = 0;
                GRNS_UNROLL
                for (int j = 0; j < W; j++)
                {
                    const uint64_t v = (uint64_t)T[i + j] + (uint64_t)m * Nw(0, j) + c;
                    T[i + j] = (uint32_t)v;
                    c = v >> 32;
                }
                GRNS_UNROLL
                for (int j = i + W; j < 2 * W + 1; j++)
                {
                    const uint64_t v = (uint64_t)T[j] + c;
                    T[j] = (uint32_t)v;
                    c = v >> 32;
                }
            }
            uint32_t s[NR][W];      // NR = 1 here (TPI = 1)
            GRNS_UNROLL
            for (int w = 0; w < W; w++)
                s[0][w] = T[W + w];
            if (FS)
            {
                uint32_t d[NR][W];
                const uint32_t bt = sub_mod<0>(d, s);
                const bool use_d = T[2 * W] || !bt;
                GRNS_UNROLL
                for (int w = 0; w < W; w++)
                    s[0][w] = use_d ? d[0][w] : s[0][w];
            }
            GRNS_UNROLL
            for (int w = 0; w < W; w++)
                op[k].z->w[s0][w] = s[0][w];
        }
    }
#endif

    // TPI = 1, dual accumulators (gm_dual_row): CNT products interleaved step
    // by step; the running carry c is the carry out of the retired position i
    // (word i of E + O + c is 0 after the reduction row; c <= 2)
    template <int CNT>
    GRNS_HDI void mul1_dual(const CMulOp<V> (&op)[CNT], int s0) const
    {
        uint32_t E[CNT][2 * L_ + 4], O[CNT][2 * L_ + 4], c[CNT];
        GRNS_UNROLL
        for (int k = 0; k < CNT; k++)
        {
            c[k] = 0;
            GRNS_UNROLL
            for (int p = 0; p < 2 * L_ + 4; p++)
                E[k][p] = O[k][p] = 0;
        }
        // An even tile preserves the parity of both aligned carry chains.
        enum { K = LOOP ? KR : L_ };
        static_assert(K == L_ || K % 2 == 0, "dual tiles must preserve parity");
        uint32_t y[CNT][L_];
        GRNS_UNROLL
        for (int k = 0; k < CNT; k++)
            GRNS_UNROLL
            for (int w = 0; w < L_; w++)
                y[k][w] = op[k].y->w[s0][w];
        GMONT_NOUNROLL
        for (int row = 0; row < L_; row += K)
        {
            GRNS_UNROLL
            for (int i = 0; i < K; i++)
            {
                GRNS_UNROLL
                for (int k = 0; k < CNT; k++)
                    gm_dual_row<L_>(E[k], O[k], op[k].x->w[s0], y[k][i], i);
                GRNS_UNROLL
                for (int k = 0; k < CNT; k++)
                {
                    const uint32_t m = (E[k][i] + O[k][i] + c[k]) * P.ninv;
                    gm_dual_row<L_>(E[k], O[k], P.N, m, i);
                }
                GRNS_UNROLL
                for (int k = 0; k < CNT; k++)
                    c[k] = (uint32_t)(((uint64_t)E[k][i] + O[k][i] + c[k]) >> 32);
            }
            // Retire K columns, retaining the two high carry words.
            GRNS_UNROLL
            for (int k = 0; k < CNT; k++)
            {
                GRNS_UNROLL
                for (int w = 0; w < L_ + 2; w++)
                {
                    E[k][w] = E[k][w + K];
                    O[k][w] = O[k][w + K];
                }
                GRNS_UNROLL
                for (int w = L_ + 2; w < L_ + 2 + K; w++)
                    E[k][w] = O[k][w] = 0;
                GRNS_UNROLL
                for (int w = 0; w < L_ - K; w++)
                    y[k][w] = y[k][w + K];
            }
        }
        GRNS_UNROLL
        for (int k = 0; k < CNT; k++)
        {
            uint32_t s[NR][W];
            uint64_t v = c[k];
            GRNS_UNROLL
            for (int w = 0; w < L_; w++)
            {
                v += (uint64_t)E[k][w] + O[k][w];
                s[0][w] = (uint32_t)v;
                v >>= 32;
            }
            if (FS)
            {
                // the bit(s) above 32 L
                const uint32_t ctop = (uint32_t)v | E[k][L_] | O[k][L_] | E[k][L_ + 1] |
                    O[k][L_ + 1];
                uint32_t d[NR][W];
                const uint32_t bt = sub_mod<0>(d, s);
                const bool use_d = ctop || !bt;
                GRNS_UNROLL
                for (int w = 0; w < W; w++)
                    s[0][w] = use_d ? d[0][w] : s[0][w];
            }
            GRNS_UNROLL
            for (int w = 0; w < W; w++)
                op[k].z->w[s0][w] = s[0][w];
        }
    }

    template <int X_> struct GmI {};
    template <int CNT>
    GRNS_HDI void mulx(const CMulOp<V> (&op)[CNT], int s0, GmI<0>) const { mul1<CNT>(op, s0); }
    template <int CNT>
    GRNS_HDI void mulx(const CMulOp<V> (&op)[CNT], int s0, GmI<1>) const { mul1_dual<CNT>(op, s0); }

    // Edwards rounds have independent outputs. Split at compile time so
    // each group retains static register indexing, including the short tail.
    template <int START, int CNT>
    GRNS_HDI void group(const CMulOp<V> (&op)[CNT], int s0, GmI<1>) const
    {
        enum { N = CNT - START < GMONT_INTERLEAVE ? CNT - START : GMONT_INTERLEAVE };
        CMulOp<V> part[N];
        GRNS_UNROLL
        for (int i = 0; i < N; i++) part[i] = op[START + i];
        mulx<N>(part, s0, GmI<(GMONT_V_DUAL && TPI == 1 && (!LOOP || GMONT_DUAL_ROLL)) ? 1 : 0>());
        group<START + N>(op, s0, GmI<(START + N < CNT) ? 1 : 0>());
    }
    template <int START, int CNT>
    GRNS_HDI void group(const CMulOp<V> (&)[CNT], int, GmI<0>) const {}

    template <int CNT>
    GRNS_HDI void mul_in(const CMulOp<V> (&op)[CNT]) const
    {
        GRNS_PROF_START(gp_t);
        GRNS_PROF_COUNT(GP_ROUNDS, 1);
        GRNS_PROF_COUNT(GP_PRODS, CNT);
        for (int s0 = 0; s0 < LN; s0 += NR)
            group<0>(op, s0, GmI<1>());
        GRNS_PROF_MARK(gp_t, GP_P1);
    }
    template <int CNT>
    GRNS_HDI void sqr_in(const CMulOp<V> (&op)[CNT]) const
    {
#if GMONT_V_SQR
        if (TPI == 1 && !LOOP)
        {
            GRNS_PROF_START(gp_t);
            GRNS_PROF_COUNT(GP_ROUNDS, 1);
            GRNS_PROF_COUNT(GP_PRODS, CNT);
            for (int s0 = 0; s0 < LN; s0 += NR)
                sqr1<CNT>(op, s0);
            GRNS_PROF_MARK(gp_t, GP_P1);
            return;
        }
#endif
        mul_in<CNT>(op);
    }

    // the point formulas' entry points
#if GMONT_NOINLINE && defined(__CUDA_ARCH__)
    template <int SQ, int CNT>
    __device__ __forceinline__ void mul_ni(const CMulOp<V> (&op)[CNT]) const
    {
        GRNS_UNROLL
        for (int k = 0; k < CNT; k++)
        {
            GmW<W> x, y;
            GRNS_UNROLL
            for (int w = 0; w < W; w++)
            {
                x.w[w] = op[k].x->w[0][w];
                y.w[w] = op[k].y->w[0][w];
            }
            const GmW<W> z = gm_mul_ni<CMont, SQ>(x, y);
            GRNS_UNROLL
            for (int w = 0; w < W; w++)
                op[k].z->w[0][w] = z.w[w];
        }
    }
    template <int CNT>
    __device__ __forceinline__ void mul(const CMulOp<V> (&op)[CNT]) const { mul_ni<0, CNT>(op); }
    template <int CNT>
    __device__ __forceinline__ void sqr(const CMulOp<V> (&op)[CNT]) const { mul_ni<1, CNT>(op); }
#else
    template <int CNT>
    GRNS_HDI void mul(const CMulOp<V> (&op)[CNT]) const { mul_in<CNT>(op); }
    template <int CNT>
    GRNS_HDI void sqr(const CMulOp<V> (&op)[CNT]) const { sqr_in<CNT>(op); }
#endif
};


// L 32-bit words <-> n 52-bit limbs, compile-time shapes (gmont_to52 / gmont_from52)
template <int NL, int LW>
GRNS_HDI void gm_to52(uint64_t (&d)[NL], const uint32_t *x)
{
    GRNS_UNROLL
    for (int j = 0; j < NL; j++)
    {
        const int q = 52 * j / 32, r = 52 * j % 32;
        uint64_t v = x[q];
        if (q + 1 < LW) v |= (uint64_t)x[q + 1] << 32;
        v >>= r;
        if (r > 12 && q + 2 < LW) v |= (uint64_t)x[q + 2] << (64 - r);
        d[j] = v & GMONT_M52;
    }
}
template <int NL, int LW>
GRNS_HDI void gm_from52(uint32_t *z, const uint64_t (&d)[NL + 1])
{
    GRNS_UNROLL
    for (int i = 0; i < LW; i++)
    {
        const int q = 32 * i / 52, r = 32 * i % 52;
        uint64_t v = q < NL ? d[q] >> r : 0;
        if (r > 20 && q + 1 < NL) v |= d[q + 1] << (52 - r);
        z[i] = (uint32_t)v;
    }
}

// ---------------------------------------------------------------------------
// CDpf<NL>: the FP64 engine.  N in NL 52-bit limbs, R = 2^(52 NL), lazy
// (values < 2N), one thread per curve.  Storage, load / store and add / sub
// are CMont's (the same integer values in L = ceil(52 NL / 32) words; add /
// sub do not depend on R); only the product differs.
//
// Product of two 52-bit limbs a, b (exact in doubles) on the FP64 units
// (Emmart, Luo, Weems, ARITH 2018):
//   h = fma_rz(a, b, 2^104)          = 2^104 + floor(ab / 2^52) 2^52 (exact)
//   s = (2^104 + 2^52) - h           (exact)
//   l = fma_rz(a, b, s)              = 2^52 + (ab mod 2^52)          (exact)
// The integers are the doubles' bit patterns minus those of 2^104 and 2^52,
// so h and l are added to 64-bit integer accumulators as they are and the
// constant offsets are subtracted once per row.  The host runs the same
// algorithm with an exact integer product giving the same bit patterns.
// CIOS by 52-bit rows; accumulator words stay unnormalized (< 2^60 for
// NL <= 40) except word 0, whose carry goes up at each shift.
// ---------------------------------------------------------------------------

#define GDPF_OFFH 0x4670000000000000ull      // bits of 2^104
#define GDPF_OFFL 0x4330000000000000ull      // bits of 2^52
#if defined(__CUDA_ARCH__)
typedef double gdpf_t;
static __device__ __forceinline__ gdpf_t gdpf_of(uint64_t x)
{
    return __longlong_as_double((long long)(x | GDPF_OFFL)) - __longlong_as_double((long long)GDPF_OFFL);
}
static __device__ __forceinline__ void gdpf_prod(gdpf_t a, gdpf_t b, uint64_t &h, uint64_t &l)
{
    const double hd = __fma_rz(a, b, __longlong_as_double((long long)GDPF_OFFH));
    const double sd = __longlong_as_double((long long)(GDPF_OFFH + 1)) - hd;
    const double ld = __fma_rz(a, b, sd);
    h = (uint64_t)__double_as_longlong(hd);
    l = (uint64_t)__double_as_longlong(ld);
}
#else
typedef uint64_t gdpf_t;
static inline gdpf_t gdpf_of(uint64_t x) { return x; }
static inline void gdpf_prod(gdpf_t a, gdpf_t b, uint64_t &h, uint64_t &l)
{
    uint64_t hi, lo;
    gmont_mul52(a, b, &hi, &lo);
    h = hi + GDPF_OFFH;
    l = lo + GDPF_OFFL;
}
#endif

// the largest divisor of N that is <= K (rows per trip of a rolled loop)
template <int N, int K>
struct GmDiv { enum { v = N % K == 0 ? K : GmDiv<N, K - 1>::v }; };
template <int N>
struct GmDiv<N, 1> { enum { v = 1 }; };

template <int NL>
struct CDpf : CMont<(52 * NL + 31) / 32, 1, 0>
{
    typedef CMont<(52 * NL + 31) / 32, 1, 0> B;
    typedef typename B::V V;
    enum {
        N52 = NL, LW = (52 * NL + 31) / 32,
        LOOP = NL >= GDPF_LOOP_MINN,
        KR = !LOOP ? NL : GmDiv<NL, GDPF_LOOP_K>::v
    };
    static_assert(NL <= GMONT_MAXN52, "NL <= GMONT_MAXN52");

    GRNS_HDI CDpf(const gmont_par &p, uint32_t *sm) : B(p, sm) {}
    static const char *kind() { return "dpf"; }
    static bool match(const gmont_par &p) { return p.n52 == NL && p.L == LW; }
    static double macs(const gmont_par &) { return 2.0 * NL * NL + NL; }

    // z = x y / 2^(52 NL) for the value slot s0 (words of x, y, z)
    GRNS_HDI void mul1(V &z, const V &x, const V &y, int s0) const
    {
        const gmont_par &P = this->P;
        gdpf_t xd[NL], yd[NL];
        {
            uint64_t xl[NL], yl[NL];
            gm_to52<NL, LW>(xl, x.w[s0]);
            gm_to52<NL, LW>(yl, y.w[s0]);
            GRNS_UNROLL
            for (int j = 0; j < NL; j++)
            {
                xd[j] = gdpf_of(xl[j]);
                yd[j] = gdpf_of(yl[j]);
            }
        }
        uint64_t t[NL + 1];
        GRNS_UNROLL
        for (int j = 0; j <= NL; j++)
            t[j] = 0;
GMONT_NOUNROLL
        for (int ic = 0; ic < NL; ic += KR)
        {
            GRNS_UNROLL
            for (int kk = 0; kk < KR; kk++)
            {
                uint64_t h, l;
                const gdpf_t b = yd[kk];
                GRNS_UNROLL
                for (int j = 0; j < NL; j++)
                {
                    gdpf_prod(xd[j], b, h, l);
                    t[j] += l;
                    t[j + 1] += h;
                }
                t[0] -= GDPF_OFFL;
                const uint64_t m = (t[0] * P.ninv52) & GMONT_M52;
                const gdpf_t md = gdpf_of(m);
                GRNS_UNROLL
                for (int j = 0; j < NL; j++)
                {
#if defined(__CUDA_ARCH__)
                    gdpf_prod(P.Nd[j], md, h, l);
#else
                    gdpf_prod(P.N52[j], md, h, l);
#endif
                    t[j] += l;
                    t[j + 1] += h;
                }
                // the row offsets: word 0 one more lo, words 1 .. NL-1 two lo + two hi, NL two hi
                t[0] -= GDPF_OFFL;
                GRNS_UNROLL
                for (int j = 1; j < NL; j++)
                    t[j] -= 2 * (GDPF_OFFL + GDPF_OFFH);
                t[NL] -= 2 * GDPF_OFFH;
                // t[0] = 0 mod 2^52: shift one limb, its carry into the new word 0
                const uint64_t c = t[0] >> 52;
                GRNS_UNROLL
                for (int j = 0; j < NL; j++)
                    t[j] = t[j + 1];
                t[NL] = 0;
                t[0] += c;
            }
            GRNS_UNROLL
            for (int j = 0; j + KR < NL; j++)
                yd[j] = yd[j + KR];
        }
        // normalize (the result < 2N < 2^(52 NL))
        uint64_t c = 0;
        GRNS_UNROLL
        for (int j = 0; j < NL; j++)
        {
            const uint64_t v = t[j] + c;
            t[j] = v & GMONT_M52;
            c = v >> 52;
        }
        gm_from52<NL, LW>(z.w[s0], t);
    }

    template <int CNT>
    GRNS_HDI void mul(const CMulOp<V> (&op)[CNT]) const
    {
        GRNS_PROF_START(gp_t);
        GRNS_PROF_COUNT(GP_ROUNDS, 1);
        GRNS_PROF_COUNT(GP_PRODS, CNT);
        for (int s0 = 0; s0 < B::LN; s0++)
            GRNS_UNROLL
            for (int k = 0; k < CNT; k++)
                mul1(*op[k].z, *op[k].x, *op[k].y, s0);
        GRNS_PROF_MARK(gp_t, GP_P1);
    }
    template <int CNT>
    GRNS_HDI void sqr(const CMulOp<V> (&op)[CNT]) const { mul<CNT>(op); }
};

#if GMONT_NOINLINE && defined(__CUDACC__)
template <class C, int SQ>
__device__ __noinline__ GmW<C::W> gm_mul_ni(GmW<C::W> x, GmW<C::W> y)
{
    const C r(c_gmpar, nullptr);
    typename C::V xv, yv, zv;
    GRNS_UNROLL
    for (int w = 0; w < C::W; w++)
    {
        xv.w[0][w] = x.w[w];
        yv.w[0][w] = y.w[w];
    }
    const CMulOp<typename C::V> op[1] = {{&zv, &xv, &yv}};
    if (SQ)
        r.template sqr_in<1>(op);
    else
        r.template mul_in<1>(op);
    GmW<C::W> z;
    GRNS_UNROLL
    for (int w = 0; w < C::W; w++)
        z.w[w] = zv.w[0][w];
    return z;
}
#endif

#endif
