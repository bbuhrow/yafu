/*
 * Edwards-curve ECM stage-1 point arithmetic, "option C" (docs/gpu_ecm_rns_plan.md
 * section 12): a block is 32 curves x t warps.  Lane l of every warp is curve l;
 * warp g owns channel group g, so a thread holds only its group's slice of each
 * value (registers), and the point stays in registers for a whole launch.
 *
 * A mulmod is split over the t warps (grns_core.h's mulmod, same arithmetic):
 *   phase 1  channel-local: products + first reduction -> xi (B channels), the
 *            C channel products; xi goes to shared memory           [barrier]
 *   phase 2  first extension (uniform matrix x gathered xi) + ur; the new
 *            C-channel words go to shared memory                    [barrier]
 *   phase 3  alpha' from the gathered C words, second extension -> B channels
 * so a "round" of up to MAXR independent products costs 2 barriers, and one
 * point op (dbl or add) is 2 rounds = 4 barriers.  Regrouping the MACs across
 * warps is bit-exact (the exactness rule in grns_core.h): results match the
 * option-A host runner word for word.
 *
 * Host-compilable: off the device (no __CUDA_ARCH__) a "thread" is a slot
 * s = g*32 + lane, all T*32 slots of a block are walked sequentially inside
 * every phase and the barrier is a no-op, so the host runs exactly the code
 * the device runs (with all T groups, not just one).
 *
 * Bounds (units of kN) are those of grns_edw_ops.h: the same operations in the
 * same order, only the grouping of the MACs differs.
 *   dbl: mul inputs max F < 5; subtrahends S, B are mul outputs.
 *   add: mul inputs max 3; subtrahends X, A, C are mul outputs.
 *
 * Value storage in memory (block-major, channel-slice-major): word w of the
 * slice of group g of value idx of lane l of block b is at
 *   buf[(((b * nval + idx) * T + g) * NW + w) * 32 + l]
 * (EdwJob::pack_c / unpack_c); NW = words per thread's slice of a value:
 *   small: [0,CPT) B channels g*CPT+a, [CPT,2CPT) C channels g*CPT+a, then r
 *   Yao:   [0,GC*S) B channel g*GC+c word t at c*S+t, [GC*S,2GC*S) the same
 *          for C, then r
 * r (= X mod 2^wb) is kept redundantly by every group.
 */

#ifndef GRNS_EDW_OPS_C_H
#define GRNS_EDW_OPS_C_H

#include <stdint.h>
#include <stddef.h>
#include "grns_eng.h"
#include "grns_edw_ops.h"       // EDW_* value indices

#if defined(__CUDA_ARCH__) || defined(__HIP_DEVICE_COMPILE__)
#define GRNS_UNROLL _Pragma("unroll")
#else
#define GRNS_UNROLL
#endif

// everything on the option-C path is force-inlined on the device: the point
// values are register arrays passed by pointer (CMulOp), and a call that is not
// inlined forces them into local memory
#if defined(__CUDACC__)
#define GRNS_HDI __host__ __device__ __forceinline__
#else
#define GRNS_HDI inline
#endif

#include "gpu_limb52.h"

#ifndef GRNS_Y_FP52
#define GRNS_Y_FP52 0
#endif
#ifndef GRNS_Y_COLUMNS
#define GRNS_Y_COLUMNS 0
#endif

#define GRNS_MAXR 4             // products per round (gather buffer width)

// The gather buffers live in the kernel's dynamic shared memory.  On the device
// it is named directly here (every extern __shared__ array starts at the same
// address), so ptxas always sees shared-space accesses (LDS/STS) even when the
// R object holding the pointer cannot be kept in registers.
#if defined(__CUDA_ARCH__)
extern __shared__ uint32_t grns_dsm[];
#define GRNS_SHP grns_dsm
#else
#define GRNS_SHP sh
#endif

// ---------------------------------------------------------------------------
// optional phase timers (build with -DGRNS_PROF=1; device code only, no code
// otherwise).  Lane 0 of each warp adds clock64() deltas for the phases of
// every mul() round into per-warp shared slots; k_edwc_chain zeroes them on
// entry and flushes them to g_grns_prof (grns_gpu.cu) on exit.  Slots are
// summed over all warps of all blocks, so each is in warp-cycles.
//   P1/P2/P3  the three compute phases of a round
//   S1/S2     the two __syncthreads (wait + barrier latency)
//   TOTAL     whole chain kernel per warp; TOTAL - sum(P, S) = everything
//             outside mul(): add/sub, table loads, digit loop, state I/O
//   ROUNDS / PRODS  counts of mul() calls and of products in them
// ---------------------------------------------------------------------------
enum { GP_P1, GP_S1, GP_P2, GP_S2, GP_P3, GP_TOTAL, GP_ROUNDS, GP_PRODS, GP_NSLOT };

#if defined(GRNS_PROF) && GRNS_PROF && defined(__CUDA_ARCH__)
#define GRNS_PROF_ON 1
#define GRNS_PROF_MAXW 32
__shared__ unsigned long long grns_prof_sm[GRNS_PROF_MAXW][GP_NSLOT];
#define GRNS_PROF_START(t) unsigned long long t = clock64()
#define GRNS_PROF_MARK(t, k) do {                                           \
        unsigned long long _gp_n = clock64();                               \
        if ((threadIdx.x & 31) == 0)                                        \
            grns_prof_sm[threadIdx.x >> 5][k] += _gp_n - (t);               \
        (t) = _gp_n;                                                        \
    } while (0)
#define GRNS_PROF_COUNT(k, v) do {                                          \
        if ((threadIdx.x & 31) == 0)                                        \
            grns_prof_sm[threadIdx.x >> 5][k] += (v);                       \
    } while (0)
#else
#define GRNS_PROF_ON 0
#define GRNS_PROF_START(t) ((void)0)
#define GRNS_PROF_MARK(t, k) ((void)0)
#define GRNS_PROF_COUNT(k, v) ((void)0)
#endif

// ---------------------------------------------------------------------------
// thread context: device = one slot; host = all T*32 slots of a block
// ---------------------------------------------------------------------------

template <int T>
struct Cx
{
#ifdef __CUDA_ARCH__
    enum { LN = 1 };
    static __device__ __forceinline__ int lane(int) { return threadIdx.x & 31; }
    static __device__ __forceinline__ int grp(int) { return threadIdx.x >> 5; }
    static __device__ __forceinline__ void sync() { __syncthreads(); }
#else
    enum { LN = 32 * T };
    static inline int lane(int s) { return s & 31; }
    static inline int grp(int s) { return s >> 5; }
    static inline void sync() {}
#endif
};

// a value's slice: NW words per slot
template <int NW, int LN>
struct CV
{
    uint32_t w[LN][NW];
};

template <class V>
struct CMulOp
{
    V *z;
    const V *x;
    const V *y;
};

// ---------------------------------------------------------------------------
// memory access shared by both regimes
// ---------------------------------------------------------------------------

// The RNS engines' layout: block-major, lane = curve, warp = channel group.
template <class R>
GRNS_HDI void rns_load(typename R::V &v, const uint32_t *blk, int idx)
{
    typedef Cx<R::T> X;
    for (int sl = 0; sl < X::LN; sl++)
    {
        const uint32_t *p = blk + (((size_t)idx * R::T + X::grp(sl)) * R::NW) * 32 + X::lane(sl);
        GRNS_UNROLL
        for (int w = 0; w < R::NW; w++)
            v.w[sl][w] = p[(size_t)w * 32];
    }
}

template <class R>
GRNS_HDI void rns_store(const typename R::V &v, uint32_t *blk, int idx)
{
    typedef Cx<R::T> X;
    for (int sl = 0; sl < X::LN; sl++)
    {
        uint32_t *p = blk + (((size_t)idx * R::T + X::grp(sl)) * R::NW) * 32 + X::lane(sl);
        GRNS_UNROLL
        for (int w = 0; w < R::NW; w++)
            p[(size_t)w * 32] = v.w[sl][w];
    }
}

// The curve code loads / stores state through the engine, which owns the
// layout (block = R::CPB curves on R::TPB threads, R::blk_words(nval) words).
template <class R>
GRNS_HDI void cm_load(const R &r, typename R::V &v, const uint32_t *blk, int idx)
{
    r.load(v, blk, idx);
}

template <class R>
GRNS_HDI void cm_store(const R &r, const typename R::V &v, uint32_t *blk, int idx)
{
    r.store(v, blk, idx);
}

// block shape and layout members shared by the RNS engines (T warps, lane = curve)
#define GRNS_RNS_LAYOUT(SELF)                                                       \
    enum { TPB = 32 * T, CPB = 32, MONT = 0 };                                      \
    static GRNS_HDI size_t blk_words(int nval) { return (size_t)nval * T * NW * 32; } \
    GRNS_HDI void load(V &v, const uint32_t *blk, int idx) const { rns_load<SELF>(v, blk, idx); } \
    GRNS_HDI void store(const V &v, uint32_t *blk, int idx) const { rns_store<SELF>(v, blk, idx); } \
    template <int CNT> GRNS_HDI void sqr(const CMulOp<V> (&o)[CNT]) const { this->template mul<CNT>(o); }

// ---------------------------------------------------------------------------
// small regime: K channels per base, T warps, CPT = K / T channels each
// ---------------------------------------------------------------------------

template <int K, int T_>
struct CSmall
{
    enum { T = T_, CPT = K / T_, NW = 2 * (K / T_) + 1 };
    typedef Cx<T_> X;
    typedef CV<NW, X::LN> V;
    typedef grns_s_t Par;
    typedef SEng Eng;

    const grns_s_t &P;
    uint32_t *sh;           // shwords() words of shared memory

    GRNS_HDI CSmall(const grns_s_t &p, uint32_t *s) : P(p), sh(s) {}
    static size_t shwords() { return (size_t)2 * GRNS_MAXR * K * 32; }
    enum { CT = 1 };                // tables in the constant bank (grns_gpu.cu)
    static bool match(const grns_s_t &p) { return p.nB == K && p.nC == K && (K % T_) == 0; }
    static const char *kind() { return "small"; }
    static double macs(const grns_s_t &p) { return 2.0 * p.nB * p.nB + 4.0 * p.nB; }  // rough
    GRNS_RNS_LAYOUT(CSmall)

    GRNS_HDI void add(V &z, const V &x, const V &y) const
    {
        const int wb = P.wb;
        const uint32_t mask = P.mask;
        for (int sl = 0; sl < X::LN; sl++)
        {
            const int g = X::grp(sl);
            GRNS_UNROLL
            for (int a = 0; a < CPT; a++)
            {
                const int i = g * CPT + a;
                z.w[sl][a] = grns_red64((uint64_t)x.w[sl][a] + y.w[sl][a], P.db[i], wb, mask);
                z.w[sl][CPT + a] = grns_red64((uint64_t)x.w[sl][CPT + a] + y.w[sl][CPT + a],
                    P.dc[i], wb, mask);
            }
            z.w[sl][NW - 1] = (x.w[sl][NW - 1] + y.w[sl][NW - 1]) & mask;
        }
    }

    // x - y + SUBMULT k N
    GRNS_HDI void sub(V &z, const V &x, const V &y) const
    {
        const int wb = P.wb;
        const uint32_t mask = P.mask;
        const uint64_t two_w1 = (uint64_t)1 << (wb + 1);
        for (int sl = 0; sl < X::LN; sl++)
        {
            const int g = X::grp(sl);
            GRNS_UNROLL
            for (int a = 0; a < CPT; a++)
            {
                const int i = g * CPT + a;
                z.w[sl][a] = grns_red64((uint64_t)x.w[sl][a] + P.subc[i] + two_w1
                    - 2 * (uint64_t)P.db[i] - y.w[sl][a], P.db[i], wb, mask);
                z.w[sl][CPT + a] = grns_red64((uint64_t)x.w[sl][CPT + a] + P.subc[K + i] + two_w1
                    - 2 * (uint64_t)P.dc[i] - y.w[sl][CPT + a], P.dc[i], wb, mask);
            }
            z.w[sl][NW - 1] = (x.w[sl][NW - 1] + P.subc[2 * K] - y.w[sl][NW - 1]) & mask;
        }
    }

    // CNT independent products z_k = x_k * y_k (z may alias an operand)
    template <int CNT>
    GRNS_HDI void mul(const CMulOp<V> (&op)[CNT]) const
    {
        const int wb = P.wb;
        const uint32_t mask = P.mask;
        uint32_t *s1 = GRNS_SHP, *s2 = GRNS_SHP + GRNS_MAXR * K * 32;
        GRNS_PROF_START(gp_t);
        GRNS_PROF_COUNT(GP_ROUNDS, 1);
        GRNS_PROF_COUNT(GP_PRODS, CNT);
        uint32_t tC[X::LN][CNT][CPT], urb[X::LN][CNT], ur2[X::LN][CNT];

        // phase 1: channel products, xi -> shared
        for (int sl = 0; sl < X::LN; sl++)
        {
            const int g = X::grp(sl), ln = X::lane(sl);
            GRNS_UNROLL
            for (int k = 0; k < CNT; k++)
            {
                const V &x = *op[k].x, &y = *op[k].y;
                GRNS_UNROLL
                for (int a = 0; a < CPT; a++)
                {
                    const int i = g * CPT + a;
                    s1[(k * K + i) * 32 + ln] = grns_mulred(grns_mulred(x.w[sl][a], y.w[sl][a],
                        P.db[i], wb, mask), P.f1[i], P.db[i], wb, mask);
                    tC[sl][k][a] = grns_mulred(x.w[sl][CPT + a], y.w[sl][CPT + a], P.dc[i], wb, mask);
                }
                urb[sl][k] = x.w[sl][NW - 1] * y.w[sl][NW - 1] * P.MBinv_r;
            }
        }
        GRNS_PROF_MARK(gp_t, GP_P1);
        X::sync();
        GRNS_PROF_MARK(gp_t, GP_S1);

        // phase 2: first extension + ur; C-channel words -> shared
        for (int sl = 0; sl < X::LN; sl++)
        {
            const int g = X::grp(sl), ln = X::lane(sl);
            uint32_t ur[CNT], hi[CNT][CPT];
            uint64_t lo[CNT][CPT];
            const uint32_t *rowr = P.BtoCN + K * K;
            GRNS_UNROLL
            for (int k = 0; k < CNT; k++)
            {
                ur[k] = urb[sl][k];
                GRNS_UNROLL
                for (int a = 0; a < CPT; a++)
                {
                    lo[k][a] = (uint64_t)tC[sl][k][a] * P.cmb[g * CPT + a];
                    hi[k][a] = 0;
                }
            }
            for (int i = 0; i < K; i++)
            {
                uint32_t bv[CPT];
                const uint32_t rr = rowr[i];
                GRNS_UNROLL
                for (int a = 0; a < CPT; a++)
                    bv[a] = P.BtoCN[(g * CPT + a) * K + i];
                GRNS_UNROLL
                for (int k = 0; k < CNT; k++)
                {
                    const uint32_t xi = s1[(k * K + i) * 32 + ln];
                    ur[k] += xi * rr;
                    GRNS_UNROLL
                    for (int a = 0; a < CPT; a++)
                        GRNS_ACC(hi[k][a], lo[k][a], xi, bv[a]);
                }
            }
            GRNS_UNROLL
            for (int k = 0; k < CNT; k++)
            {
                ur2[sl][k] = ur[k] & mask;
                GRNS_UNROLL
                for (int a = 0; a < CPT; a++)
                {
                    const int j = g * CPT + a;
                    const uint32_t zc = grns_red96(hi[k][a], lo[k][a], P.dc[j], wb, mask);
                    op[k].z->w[sl][CPT + a] = zc;
                    s2[(k * K + j) * 32 + ln] = zc;
                }
            }
        }
        GRNS_PROF_MARK(gp_t, GP_P2);
        X::sync();
        GRNS_PROF_MARK(gp_t, GP_S2);

        // phase 3: alpha' and the second extension to the B channels
        for (int sl = 0; sl < X::LN; sl++)
        {
            const int g = X::grp(sl), ln = X::lane(sl);
            uint32_t sr[CNT], hi[CNT][CPT];
            uint64_t lo[CNT][CPT];
            const uint32_t *rowr = P.CtoB + K * K;
            GRNS_UNROLL
            for (int k = 0; k < CNT; k++)
            {
                sr[k] = 0;
                GRNS_UNROLL
                for (int a = 0; a < CPT; a++)
                {
                    lo[k][a] = 0;
                    hi[k][a] = 0;
                }
            }
            for (int j = 0; j < K; j++)
            {
                uint32_t bv[CPT];
                const uint32_t cr = rowr[j];
                GRNS_UNROLL
                for (int a = 0; a < CPT; a++)
                    bv[a] = P.CtoB[(g * CPT + a) * K + j];
                GRNS_UNROLL
                for (int k = 0; k < CNT; k++)
                {
                    const uint32_t zc = s2[(k * K + j) * 32 + ln];
                    sr[k] += zc * cr;
                    GRNS_UNROLL
                    for (int a = 0; a < CPT; a++)
                        GRNS_ACC(hi[k][a], lo[k][a], zc, bv[a]);
                }
            }
            GRNS_UNROLL
            for (int k = 0; k < CNT; k++)
            {
                const uint32_t alpha = ((sr[k] - ur2[sl][k]) * P.MCinv_r) & mask;
                GRNS_UNROLL
                for (int a = 0; a < CPT; a++)
                {
                    const int i = g * CPT + a;
                    GRNS_ACC(hi[k][a], lo[k][a], alpha, P.negMC[i]);
                    op[k].z->w[sl][a] = grns_red96(hi[k][a], lo[k][a], P.db[i], wb, mask);
                }
                op[k].z->w[sl][NW - 1] = ur2[sl][k];
            }
        }
        GRNS_PROF_MARK(gp_t, GP_P3);
    }
};

// ---------------------------------------------------------------------------
// Yao regime: N channels per base of S words, GC channels per warp (device
// T = N / GC warps; GC = 1 is the design point), constants of CB / CC words.
// Fixed word size 32 (the setups used here); shifts < 32 bits (ws = 0).
// ---------------------------------------------------------------------------

// multi-word helpers on register arrays with compile-time lengths (the same
// integers as grns_mw_* in grns_core.h)
template <int LEN>
GRNS_FN void cw_clear(uint64_t (&c)[LEN])
{
    GRNS_UNROLL
    for (int t = 0; t < LEN; t++)
        c[t] = 0;
}

template <int LEN>
GRNS_FN void cw_madd(uint64_t (&c)[LEN], int pos, uint32_t a, uint32_t b, int wb, uint32_t mask)
{
    uint64_t p = (uint64_t)a * b;
    c[pos] += p & mask;
    c[pos + 1] += p >> wb;
}

template <int LEN>
GRNS_FN void cw_norm(uint32_t (&dig)[LEN], const uint64_t (&c)[LEN], int wb, uint32_t mask)
{
    uint64_t carry = 0;
    GRNS_UNROLL
    for (int t = 0; t < LEN; t++)
    {
        uint64_t v = c[t] + carry;
        dig[t] = (uint32_t)(v & mask);
        carry = v >> wb;
    }
}

// dig <<= z bits, 0 <= z < wb
template <int LEN>
GRNS_FN void cw_shl(uint32_t (&dig)[LEN], int z, int wb, uint32_t mask)
{
    if (z == 0)
        return;
    GRNS_UNROLL
    for (int t = LEN - 1; t >= 0; t--)
    {
        uint64_t v = (uint64_t)dig[t] << z;
        if (t > 0)
            v |= (uint64_t)dig[t - 1] >> (wb - z);
        dig[t] = (uint32_t)(v & mask);
    }
}

// 96-bit rolling (comba) accumulator for the Yao path: value = a0 + a1 2^32 + a2 2^64
// at the weight of the current output digit.  mac = PTX mad.lo.cc / madc.hi.cc / addc
// chain on the device (wb = 32 only).  Same exact integers as the 64-bit column sums,
// so the digits produced by emit() equal cw_norm() of those sums.
struct CAcc
{
    uint32_t a0, a1, a2;
};

GRNS_FN void ca_clear(CAcc &r) { r.a0 = r.a1 = r.a2 = 0; }

GRNS_FN void ca_mac(CAcc &r, uint32_t a, uint32_t b)
{
#if defined(__CUDA_ARCH__)
    asm("mad.lo.cc.u32 %0, %3, %4, %0;\n\t"
        "madc.hi.cc.u32 %1, %3, %4, %1;\n\t"
        "addc.u32 %2, %2, 0;"
        : "+r"(r.a0), "+r"(r.a1), "+r"(r.a2) : "r"(a), "r"(b));
#else
    uint64_t p = (uint64_t)a * b;
    uint64_t t = (uint64_t)r.a0 + (uint32_t)p;
    r.a0 = (uint32_t)t;
    t = (t >> 32) + r.a1 + (p >> 32);
    r.a1 = (uint32_t)t;
    r.a2 += (uint32_t)(t >> 32);
#endif
}

GRNS_FN void ca_add(CAcc &r, uint32_t d)
{
#if defined(__CUDA_ARCH__)
    asm("add.cc.u32 %0, %0, %3;\n\t"
        "addc.cc.u32 %1, %1, 0;\n\t"
        "addc.u32 %2, %2, 0;"
        : "+r"(r.a0), "+r"(r.a1), "+r"(r.a2) : "r"(d));
#else
    uint64_t t = (uint64_t)r.a0 + d;
    r.a0 = (uint32_t)t;
    t = (t >> 32) + r.a1;
    r.a1 = (uint32_t)t;
    r.a2 += (uint32_t)(t >> 32);
#endif
}

// take the lowest digit and shift the accumulator down one digit
GRNS_FN uint32_t ca_emit(CAcc &r)
{
    uint32_t d = r.a0;
    r.a0 = r.a1;
    r.a1 = r.a2;
    r.a2 = 0;
    return d;
}

// iterated fold mod 2^(32 S) - d; the result is dig[0..S).  One fold pass is a
// comba: new[p] = dig[p] (p < S) + dig[p + S] d, with the carries rolled through.
//
// GRNS_V_FOLD: the same map V -> (V mod 2^(32S)) + (V >> 32S) d applied a fixed,
// compile-time number of times, with no data-dependent loop.  The map is the
// identity once V < 2^(32S), so applying it at least as often as the loop would
// gives the identical result.  Each general pass over L words leaves a value
// below 2^(32S) + 2^(32(L-S+1)), i.e. at most NL = max(S, L-S+1) + 1 words, so
// the passes shrink at compile time to S + 1 words; then the top word t:
// V = lo + t d < 2^(32S) + 2^64 carries at most 1 out of S words, and after
// that wrap V = r + d with r < 2^64 cannot carry again (needs S >= 3).
template <int L, int S, int LEN, int K = (L > S + 1 ? 2 : (L == S + 1 ? 1 : 0))>
struct CFold
{
    static GRNS_HDI void run(uint32_t (&)[LEN], uint32_t) {}     // L <= S: done
};

template <int L, int S, int LEN>
struct CFold<L, S, LEN, 2>
{
    static GRNS_HDI void run(uint32_t (&dig)[LEN], uint32_t d)
    {
        enum { M = (L - S + 1 > S) ? (L - S + 1) : S, NL = M + 1 };
        CAcc a;
        ca_clear(a);
        GRNS_UNROLL
        for (int p = 0; p < NL; p++)
        {
            if (p < S)
                ca_add(a, dig[p]);
            if (p + S < L)
                ca_mac(a, dig[p + S], d);
            dig[p] = ca_emit(a);
        }
        GRNS_UNROLL
        for (int p = NL; p < L; p++)
            dig[p] = 0;
        CFold<NL, S, LEN>::run(dig, d);
    }
};

template <int L, int S, int LEN>
struct CFold<L, S, LEN, 1>
{
    static GRNS_HDI void run(uint32_t (&dig)[LEN], uint32_t d)
    {
        static_assert(S >= 3, "CFold: the final wrap needs S >= 3");
        const uint64_t pr = (uint64_t)dig[S] * d;
        dig[S] = 0;
        uint64_t v = (uint64_t)dig[0] + (uint32_t)pr;
        dig[0] = (uint32_t)v;
        v = (v >> 32) + dig[1] + (pr >> 32);
        dig[1] = (uint32_t)v;
        GRNS_UNROLL
        for (int t = 2; t < S; t++)
        {
            v = (v >> 32) + dig[t];
            dig[t] = (uint32_t)v;
        }
        const uint32_t w = (0u - (uint32_t)(v >> 32)) & d;     // the wrap: + d once
        v = (uint64_t)dig[0] + w;
        dig[0] = (uint32_t)v;
        GRNS_UNROLL
        for (int t = 1; t < S; t++)
        {
            v = (v >> 32) + dig[t];
            dig[t] = (uint32_t)v;
        }
    }
};

#ifndef GRNS_V_FOLD
#define GRNS_V_FOLD 1
#endif

template <int LEN, int S>
GRNS_FN void cw_fold(uint32_t (&dig)[LEN], uint32_t d, int wb, uint32_t mask)
{
    (void)wb; (void)mask;
#if GRNS_V_FOLD
    CFold<LEN, S, LEN>::run(dig, d);
#else
    for (;;)
    {
        uint32_t top = 0;
        GRNS_UNROLL
        for (int t = S; t < LEN; t++)
            top |= dig[t];
        if (!top)
            return;
        CAcc a;
        ca_clear(a);
        GRNS_UNROLL
        for (int p = 0; p < LEN; p++)
        {
            if (p < S)
                ca_add(a, dig[p]);
            if (p + S < LEN)
                ca_mac(a, dig[p + S], d);
            dig[p] = ca_emit(a);
        }
    }
#endif
}

// Exact channel product, still in the original 32-bit Yao basis. Split
// 52x52 into adjacent 52-bit columns. At most 2*M halves per column
// (M <= 25 for S <= 40), so normalized carries and sums fit in 64 bits.
// Unsigned wrap of the double bit-pattern offsets cancels modulo 2^64.
template <int S>
GRNS_FN void cw_product52(uint32_t *dig, const uint32_t *x, const uint32_t *y)
{
    enum { M = (32 * S + 51) / 52 };
    static_assert(M <= 25, "check the column bound for larger Yao channels");
    uint64_t a[M], b[M], col[2 * M + 1] = {};
    gdpf_t ax[M], by[M];
    gm_to52<M, S>(a, x);
    gm_to52<M, S>(b, y);
    GRNS_UNROLL
    for (int i = 0; i < M; i++)
    {
        ax[i] = gdpf_of(a[i]);
        by[i] = gdpf_of(b[i]);
    }
    GRNS_UNROLL
    for (int i = 0; i < M; i++)
    {
        GRNS_UNROLL
        for (int j = 0; j < M; j++)
        {
            uint64_t hi, lo;
            gdpf_prod(ax[i], by[j], hi, lo);
            col[i + j] += lo;
            col[i + j + 1] += hi;
        }
    }
    GRNS_UNROLL
    for (int k = 0; k < 2 * M; k++)
    {
        const int nl = k < M ? k + 1 : 2 * M - 1 - k;
        const int nh = k < M ? k : 2 * M - k;
        col[k] -= nl * GDPF_OFFL + nh * GDPF_OFFH;
        col[k + 1] += col[k] >> 52;
        col[k] &= GMONT_M52;
    }
    gm_from52<2 * M, 2 * S>(dig, col);
    dig[2 * S] = 0;
}

// out = fold(x y), S-word operands (product-scanning)
template <int S>
GRNS_FN void cw_chmul(uint32_t *out, const uint32_t *x, const uint32_t *y, uint32_t d, int wb,
    uint32_t mask)
{
    uint32_t dig[2 * S + 1];
#if GRNS_Y_FP52
    cw_product52<S>(dig, x, y);
#else
    CAcc a;
    ca_clear(a);
    GRNS_UNROLL
    for (int p = 0; p < 2 * S + 1; p++)
    {
        GRNS_UNROLL
        for (int u = 0; u < S; u++)
        {
            const int v = p - u;
            if (v >= 0 && v < S)
                ca_mac(a, x[u], y[v]);
        }
        dig[p] = ca_emit(a);
    }
#endif
    cw_fold<2 * S + 1, S>(dig, d, wb, mask);
    GRNS_UNROLL
    for (int u = 0; u < S; u++)
        out[u] = dig[u];
}

// GRNS_V_COLSCAN: dig[0..LEN) = normalized sum_i xs_i * tab_i, xs_i = S words of
// channel i in the gather buffer (stride 32 between words, S * 32 between
// channels), tab_i = L words at tab + i * TS.  Product-scanning over all N
// channels at once: one 96-bit accumulator per column and one carry chain,
// instead of one chain per channel added into 64-bit columns (cw_row_acc +
// cw_norm).  The same integer, so the same digits.
template <int N, int S, int L, int LEN>
GRNS_FN void cw_colscan(uint32_t (&dig)[LEN], const uint32_t *xs, const uint32_t *tab, int TS)
{
    CAcc r;
    ca_clear(r);
    GRNS_UNROLL
    for (int p = 0; p < LEN; p++)
    {
        GRNS_UNROLL
        for (int kk = 0; kk < L; kk++)
        {
            const int t = p - kk;
            if (t >= 0 && t < S)
            {
                GRNS_UNROLL
                for (int i = 0; i < N; i++)
                    ca_mac(r, xs[(i * S + t) * 32], tab[i * TS + kk]);
            }
        }
        dig[p] = ca_emit(r);
    }
}

// dig[0..S+2) = normalized sum_k a[k] tab[k*S + t] 2^(32 t) (+ the same for a2/tab2 if NT == 2)
template <int S, int NT>
GRNS_FN void cw_cmul_dig(uint32_t (&dg)[S + 2], const uint32_t *a, const uint32_t *tab,
    const uint32_t *a2, const uint32_t *tab2)
{
    CAcc r;
    ca_clear(r);
    GRNS_UNROLL
    for (int t = 0; t < S + 2; t++)
    {
#if GRNS_Y_COLUMNS
        // Let each F1 / G1+G2 column start independently. Merge the
        // previous column's two carry words only after its dot product.
        const uint64_t carry = ((uint64_t)r.a1 << 32) | r.a0;
        ca_clear(r);
#endif
        if (t < S)
        {
            GRNS_UNROLL
            for (int k = 0; k < S; k++)
                ca_mac(r, a[k], tab[k * S + t]);
            if (NT == 2)
            {
                GRNS_UNROLL
                for (int k = 0; k < S; k++)
                    ca_mac(r, a2[k], tab2[k * S + t]);
            }
        }
#if GRNS_Y_COLUMNS
        const uint64_t low = (uint64_t)r.a0 + (uint32_t)carry;
        const uint64_t high = (uint64_t)r.a1 + (carry >> 32) + (low >> 32);
        r.a0 = (uint32_t)low;
        r.a1 = (uint32_t)high;
        r.a2 += (uint32_t)(high >> 32);
#endif
        dg[t] = ca_emit(r);
    }
}

// c[0..S+L) += x (S words) * y (L words), added as normalized digits
template <int S, int L, int LEN>
GRNS_FN void cw_row_acc(uint64_t (&c)[LEN], const uint32_t (&x)[S], const uint32_t (&y)[L])
{
    CAcc r;
    ca_clear(r);
    GRNS_UNROLL
    for (int p = 0; p < S + L; p++)
    {
        GRNS_UNROLL
        for (int kk = 0; kk < L; kk++)
        {
            const int t = p - kk;
            if (t >= 0 && t < S)
                ca_mac(r, x[t], y[kk]);
        }
        c[p] += ca_emit(r);
    }
}

// experiment variants of the Yao kernel (0 = the measured baseline; each one
// computes the same integers, so results stay bit-identical)
#ifndef GRNS_V_COLSCAN
#define GRNS_V_COLSCAN 1    // base-extension sums by column across all channels
#endif
#ifndef GRNS_V_CWB
#define GRNS_V_CWB 1        // word size 32 / mask as compile-time constants (match() requires wb = 32)
#endif
#ifndef GRNS_V_ADDSUB
#define GRNS_V_ADDSUB 1     // add / sub: unsigned 64-bit carry chains, the add folds from S + 1 words
#endif
#if GRNS_V_CWB
#define GRNS_YWB const int wb = 32; const uint32_t mask = 0xffffffffu; (void)wb; (void)mask
#else
#define GRNS_YWB const int wb = P.wb; const uint32_t mask = P.mask; (void)wb; (void)mask
#endif

// Table placement per configuration: the tables go to the constant bank when
// they total at most GRNS_CT_MAXW words, else to global memory (read through
// L1).  The constant cache serves a warp-uniform address in one go but thrashes
// once the tables outgrow it.  A100 crossover: the 1024-bit band (833 words,
// 3.3 KB) is faster with the constant bank, every larger band (1280 bits and
// up, from 1092 words) with global memory.  See docs/gpu_ecm_rns_plan.md 14.6.
#ifndef GRNS_CT_MAXW
#define GRNS_CT_MAXW 1024
#endif

template <int N, int S, int GC_, int CB, int CC, int KW, int CNEG, int ZW>
struct CYao
{
    enum {
        T = N / GC_, GC = GC_, NW = 2 * GC_ * S + 1,
        LENQ = S + CB + 2 + ZW,
        LENS = S + CC + 2 + ZW,
        LENU = (KW > S + CC + 2 + ZW ? KW : S + CC + 2 + ZW) + 1
    };
    typedef Cx<N / GC_> X;
    typedef CV<NW, X::LN> V;
    typedef grns_y_t Par;
    typedef YEng Eng;
    // word offsets of the tables as dev_engine stages them (grns_gpu.cu);
    // O_END = total table words, which decides the placement (CT)
    enum {
        O_db = 0, O_dc = N, O_zB = 2 * N, O_zC = 3 * N, O_Bt = 4 * N,
        O_Ct = O_Bt + N * N * CB, O_F1 = O_Ct + N * N * CC, O_G1 = O_F1 + N * S * S,
        O_G2 = O_G1 + N * S * S, O_negMC = O_G2 + N * S * S, O_Kb = O_negMC + N * S,
        O_Eb = O_Kb + N * KW, O_Ec = O_Eb + N * (S + 1), O_BrN = O_Ec + N * (S + 1),
        O_Cr = O_BrN + N, O_END = O_Cr + N
    };
    enum { CT = (O_END <= GRNS_CT_MAXW) };

    const grns_y_t &P;
    uint32_t *sh;

    GRNS_HDI CYao(const grns_y_t &p, uint32_t *s) : P(p), sh(s) {}
    static size_t shwords() { return (size_t)2 * GRNS_MAXR * N * S * 32; }
    static const char *kind() { return "yao"; }
    // MACs per product (folds and add/sub not counted): channel products and the
    // F1 / G1 G2 constant products, the two extensions, alpha'
    static double macs(const grns_y_t &p)
    {
        return 5.0 * p.n * p.s * p.s + (double)p.n * p.n * p.s * (p.cB + p.cC) + (double)p.n * p.s;
    }
    GRNS_RNS_LAYOUT(CYao)
    static bool match(const grns_y_t &p)
    {
        if (p.n != N || p.s != S || p.cB != CB || p.cC != CC || p.kw != KW || p.cneg != CNEG ||
            p.wb != 32 || (N % GC_) != 0)
            return false;
        int zmax = 0;
        for (int i = 0; i < N; i++)
        {
            if (p.zB[i] >= 32 || p.zC[i] >= 32)
                return false;
            if (p.zB[i] || p.zC[i])
                zmax = 1;
        }
        return zmax == ZW;
    }

    // z = x + y (sub = 0) or x + E - y (sub = 1), per local channel (grns_y_addsub)
    template <int SUB>
    GRNS_HDI void addsub(V &z, const V &x, const V &y) const
    {
        GRNS_YWB;
        for (int sl = 0; sl < X::LN; sl++)
        {
            const int g = X::grp(sl);
            GRNS_UNROLL
            for (int base = 0; base < 2; base++)
            {
                GRNS_UNROLL
                for (int c = 0; c < GC; c++)
                {
                    const int ch = g * GC + c, off = base * GC * S + c * S;
                    const uint32_t d = base ? P.dc[ch] : P.db[ch];
                    uint32_t dig[S + 2];
#if GRNS_V_ADDSUB
                    if (SUB)
                    {
                        // (x + E) - y, E = Eb / Ec (S + 1 words): the same integer
                        const uint32_t *E = (base ? P.Ec : P.Eb) + ch * (S + 1);
                        uint32_t a2[S + 2];
                        uint64_t v = 0;
                        GRNS_UNROLL
                        for (int t = 0; t < S; t++)
                        {
                            v = (v >> 32) + x.w[sl][off + t] + E[t];
                            a2[t] = (uint32_t)v;
                        }
                        v = (v >> 32) + E[S];
                        a2[S] = (uint32_t)v;
                        a2[S + 1] = (uint32_t)(v >> 32);
                        uint64_t bw = 0;
                        GRNS_UNROLL
                        for (int t = 0; t < S + 2; t++)
                        {
                            const uint64_t u = (uint64_t)a2[t] - (t < S ? y.w[sl][off + t] : 0u) - bw;
                            dig[t] = (uint32_t)u;
                            bw = u >> 63;
                        }
                        cw_fold<S + 2, S>(dig, d, wb, mask);
                    }
                    else
                    {
                        uint64_t v = 0;
                        GRNS_UNROLL
                        for (int t = 0; t < S; t++)
                        {
                            v = (v >> 32) + x.w[sl][off + t] + y.w[sl][off + t];
                            dig[t] = (uint32_t)v;
                        }
                        dig[S] = (uint32_t)(v >> 32);
                        dig[S + 1] = 0;
#if GRNS_V_FOLD
                        CFold<S + 1, S, S + 2>::run(dig, d);     // dig[S + 1] = 0
#else
                        cw_fold<S + 2, S>(dig, d, wb, mask);
#endif
                    }
#else
                    if (SUB)
                    {
                        const uint32_t *E = (base ? P.Ec : P.Eb) + ch * (S + 1);
                        int64_t carry = 0;
                        GRNS_UNROLL
                        for (int t = 0; t < S + 2; t++)
                        {
                            int64_t v = carry + ((t <= S) ? (int64_t)E[t] : 0);
                            if (t < S)
                                v += (int64_t)x.w[sl][off + t] - (int64_t)y.w[sl][off + t];
                            dig[t] = (uint32_t)((uint64_t)v & mask);
                            carry = v >> wb;
                        }
                    }
                    else
                    {
                        uint64_t carry = 0;
                        GRNS_UNROLL
                        for (int t = 0; t < S + 2; t++)
                        {
                            uint64_t v = carry;
                            if (t < S)
                                v += (uint64_t)x.w[sl][off + t] + y.w[sl][off + t];
                            dig[t] = (uint32_t)(v & mask);
                            carry = v >> wb;
                        }
                    }
                    cw_fold<S + 2, S>(dig, d, wb, mask);
#endif
                    GRNS_UNROLL
                    for (int t = 0; t < S; t++)
                        z.w[sl][off + t] = dig[t];
                }
            }
            z.w[sl][NW - 1] = SUB ? ((x.w[sl][NW - 1] + P.subr - y.w[sl][NW - 1]) & mask)
                                  : ((x.w[sl][NW - 1] + y.w[sl][NW - 1]) & mask);
        }
    }
    GRNS_HDI void add(V &z, const V &x, const V &y) const { addsub<0>(z, x, y); }
    GRNS_HDI void sub(V &z, const V &x, const V &y) const { addsub<1>(z, x, y); }

    template <int CNT>
    GRNS_HDI void mul(const CMulOp<V> (&op)[CNT]) const
    {
        GRNS_YWB;
        uint32_t *s1 = GRNS_SHP, *s2 = GRNS_SHP + GRNS_MAXR * N * S * 32;
        GRNS_PROF_START(gp_t);
        GRNS_PROF_COUNT(GP_ROUNDS, 1);
        GRNS_PROF_COUNT(GP_PRODS, CNT);
        uint32_t tC[X::LN][CNT][GC][S], urb[X::LN][CNT], ur2[X::LN][CNT];

        // phase 1: xi_i = fold(fold(x_i y_i) f1_i) -> shared; C channel products kept
        for (int sl = 0; sl < X::LN; sl++)
        {
            const int g = X::grp(sl), ln = X::lane(sl);
            GRNS_UNROLL
            for (int k = 0; k < CNT; k++)
            {
                const V &x = *op[k].x, &y = *op[k].y;
                GRNS_UNROLL
                for (int c = 0; c < GC; c++)
                {
                    const int ch = g * GC + c;
                    uint32_t a[S];
                    uint32_t dg[S + 2];
                    cw_chmul<S>(a, &x.w[sl][c * S], &y.w[sl][c * S], P.db[ch], wb, mask);
                    cw_cmul_dig<S, 1>(dg, a, P.F1 + ch * S * S, nullptr, nullptr);
                    cw_fold<S + 2, S>(dg, P.db[ch], wb, mask);
                    GRNS_UNROLL
                    for (int t = 0; t < S; t++)
                        s1[(k * N * S + ch * S + t) * 32 + ln] = dg[t];
                    cw_chmul<S>(tC[sl][k][c], &x.w[sl][GC * S + c * S], &y.w[sl][GC * S + c * S],
                        P.dc[ch], wb, mask);
                }
                urb[sl][k] = x.w[sl][NW - 1] * y.w[sl][NW - 1] * P.MBinv_r;
            }
        }
        GRNS_PROF_MARK(gp_t, GP_P1);
        X::sync();
        GRNS_PROF_MARK(gp_t, GP_S1);

        // phase 2: Q_j = fold((sum_i xi_i |B_i|~) << zB_j);
        //          xi'_j = fold(fold(x'_j y'_j) g1_j + Q_j g2_j) -> shared
        for (int sl = 0; sl < X::LN; sl++)
        {
            const int g = X::grp(sl), ln = X::lane(sl);
            GRNS_UNROLL
            for (int k = 0; k < CNT; k++)
            {
                uint32_t ur = urb[sl][k];
                GRNS_UNROLL
                for (int c = 0; c < GC; c++)
                {
                    const int j = g * GC + c;
                    uint32_t qd[LENQ];
#if GRNS_V_COLSCAN
                    if (c == 0)
                        for (int i = 0; i < N; i++)
                            ur += s1[(k * N * S + i * S) * 32 + ln] * P.BrN[i];
                    cw_colscan<N, S, CB>(qd, s1 + k * N * S * 32 + ln, P.Bt + j * CB, N * CB);
#else
                    uint64_t q[LENQ];
                    cw_clear(q);
                    for (int i = 0; i < N; i++)
                    {
                        uint32_t xw[S], bt[CB];
                        GRNS_UNROLL
                        for (int t = 0; t < S; t++)
                            xw[t] = s1[(k * N * S + i * S + t) * 32 + ln];
                        GRNS_UNROLL
                        for (int kk = 0; kk < CB; kk++)
                            bt[kk] = P.Bt[(i * N + j) * CB + kk];
                        if (c == 0)
                            ur += xw[0] * P.BrN[i];
                        cw_row_acc<S, CB>(q, xw, bt);
                    }
                    cw_norm(qd, q, wb, mask);
#endif
                    cw_shl(qd, (int)P.zB[j], wb, mask);
                    cw_fold<LENQ, S>(qd, P.dc[j], wb, mask);

                    uint32_t dg[S + 2];
                    cw_cmul_dig<S, 2>(dg, tC[sl][k][c], P.G1 + j * S * S, qd, P.G2 + j * S * S);
                    cw_fold<S + 2, S>(dg, P.dc[j], wb, mask);
                    GRNS_UNROLL
                    for (int t = 0; t < S; t++)
                    {
                        op[k].z->w[sl][GC * S + c * S + t] = dg[t];
                        s2[(k * N * S + j * S + t) * 32 + ln] = dg[t];
                    }
                }
                ur2[sl][k] = ur & mask;
            }
        }
        GRNS_PROF_MARK(gp_t, GP_P2);
        X::sync();
        GRNS_PROF_MARK(gp_t, GP_S2);

        // phase 3: alpha' = (sum_j |xi'_j|_r |C_j|_r - U_r) M_C^{-1};
        //          U_i = fold(+-(sum_j xi'_j |C_j|~ << zC_i) + alpha' |-M_C|_{b_i})
        for (int sl = 0; sl < X::LN; sl++)
        {
            const int g = X::grp(sl), ln = X::lane(sl);
            GRNS_UNROLL
            for (int k = 0; k < CNT; k++)
            {
                uint32_t sr = 0;
                for (int j = 0; j < N; j++)
                    sr += s2[(k * N * S + j * S) * 32 + ln] * P.Cr[j];
                const uint32_t alpha = ((sr - ur2[sl][k]) * P.MCinv_r) & mask;
                GRNS_UNROLL
                for (int c = 0; c < GC; c++)
                {
                    const int i = g * GC + c;
                    uint32_t dig[LENU];
#if GRNS_V_COLSCAN
                    cw_colscan<N, S, CC>(dig, s2 + k * N * S * 32 + ln, P.Ct + i * CC, N * CC);
#else
                    uint64_t u[LENU];
                    cw_clear(u);
                    for (int j = 0; j < N; j++)
                    {
                        uint32_t sw[S], ct[CC];
                        GRNS_UNROLL
                        for (int t = 0; t < S; t++)
                            sw[t] = s2[(k * N * S + j * S + t) * 32 + ln];
                        GRNS_UNROLL
                        for (int kk = 0; kk < CC; kk++)
                            ct[kk] = P.Ct[(j * N + i) * CC + kk];
                        cw_row_acc<S, CC>(u, sw, ct);
                    }
                    cw_norm(dig, u, wb, mask);
#endif
                    cw_shl(dig, (int)P.zC[i], wb, mask);
                    if (CNEG)
                    {
                        int64_t borrow = 0;     // dig = K_i - dig (a borrow = setup bug, ignored)
                        GRNS_UNROLL
                        for (int t = 0; t < LENU; t++)
                        {
                            int64_t v = (int64_t)((t < KW) ? P.Kb[i * KW + t] : 0) - dig[t] - borrow;
                            borrow = (v < 0);
                            dig[t] = (uint32_t)((uint64_t)v & mask);
                        }
                    }
                    {
                        CAcc r;
                        ca_clear(r);
                        GRNS_UNROLL
                        for (int t = 0; t < LENU; t++)
                        {
                            ca_add(r, dig[t]);
                            if (t < S)
                                ca_mac(r, alpha, P.negMC[i * S + t]);
                            dig[t] = ca_emit(r);
                        }
                    }
                    cw_fold<LENU, S>(dig, P.db[i], wb, mask);
                    GRNS_UNROLL
                    for (int t = 0; t < S; t++)
                        op[k].z->w[sl][c * S + t] = dig[t];
                }
                op[k].z->w[sl][NW - 1] = ur2[sl][k];
            }
        }
        GRNS_PROF_MARK(gp_t, GP_P3);
    }
};

// ---------------------------------------------------------------------------
// point operations (mirror grns_edw_ops.h, one 32-curve block, round structure)
// ---------------------------------------------------------------------------

// one round of CNT independent products (CNT <= GRNS_MAXR)
template <class R, int CNT>
GRNS_HDI void cmul_r(const R &r, const CMulOp<typename R::V> (&o)[CNT])
{
    r.template mul<CNT>(o);
}

// a round of CNT squarings (o[k].x == o[k].y); engines without a squaring
// product forward to mul
template <class R, int CNT>
GRNS_HDI void csqr_r(const R &r, const CMulOp<typename R::V> (&o)[CNT])
{
    r.template sqr<CNT>(o);
}

// Q (4 values X Y Z T) = 2 Q, in place.  Round 1 {X^2, Y^2, Z^2, (X+Y)^2},
// channel-local add/sub, round 2 {E F, G H, F G, [E H]}.  Bounds as edw_dbl.
template <class R>
GRNS_HDI void edw_dbl_c(const R &r, typename R::V *Q, int want_t)
{
    typedef typename R::V V;
    V A, B, zz, Sq, u, C, H, Ev, G, F;
    r.add(u, Q[EDW_X], Q[EDW_Y]);
    {
        CMulOp<V> o[4] = { { &A, &Q[EDW_X], &Q[EDW_X] }, { &B, &Q[EDW_Y], &Q[EDW_Y] },
            { &zz, &Q[EDW_Z], &Q[EDW_Z] }, { &Sq, &u, &u } };
        csqr_r(r, o);
    }
    r.add(C, zz, zz);
    r.add(H, A, B);
    r.sub(Ev, H, Sq);
    r.sub(G, A, B);
    r.add(F, C, G);
    if (want_t)
    {
        CMulOp<V> o[4] = { { &Q[EDW_X], &Ev, &F }, { &Q[EDW_Y], &G, &H }, { &Q[EDW_Z], &F, &G },
            { &Q[EDW_T], &Ev, &H } };
        cmul_r(r, o);
    }
    else
    {
        CMulOp<V> o[3] = { { &Q[EDW_X], &Ev, &F }, { &Q[EDW_Y], &G, &H }, { &Q[EDW_Z], &F, &G } };
        cmul_r(r, o);
    }
}

// Q += cq, in place.  cq[0] and cq[1] are the cached (Y-X, Y+X) in the order
// they multiply (u, v): swapped by the caller for a negated entry (neg).
// cq[2] = 2d T, cq[3] = 2 Z.  Bounds as edw_add_c.
template <class R>
GRNS_HDI void edw_add_cq(const R &r, typename R::V *Q, const typename R::V *cq, int neg, int want_t,
    int mixed = 0)
{
    typedef typename R::V V;
    V u, v, A, B, C, D, Ev, F, G, H;
    r.sub(u, Q[EDW_Y], Q[EDW_X]);
    r.add(v, Q[EDW_Y], Q[EDW_X]);
    if (mixed)
    {
        // affine table entry (Z = 1): D = 2 Z, no product (cq[3] is not used)
        CMulOp<V> o[3] = { { &A, &u, &cq[0] }, { &B, &v, &cq[1] }, { &C, &Q[EDW_T], &cq[2] } };
        cmul_r(r, o);
        r.add(D, Q[EDW_Z], Q[EDW_Z]);
    }
    else
    {
        CMulOp<V> o[4] = { { &A, &u, &cq[0] }, { &B, &v, &cq[1] }, { &C, &Q[EDW_T], &cq[2] },
            { &D, &Q[EDW_Z], &cq[3] } };
        cmul_r(r, o);
    }
    r.sub(Ev, B, A);
    r.add(H, B, A);
    if (neg)
    {
        r.add(F, D, C);
        r.sub(G, D, C);
    }
    else
    {
        r.sub(F, D, C);
        r.add(G, D, C);
    }
    if (want_t)
    {
        CMulOp<V> o[4] = { { &Q[EDW_X], &Ev, &F }, { &Q[EDW_Y], &G, &H }, { &Q[EDW_Z], &F, &G },
            { &Q[EDW_T], &Ev, &H } };
        cmul_r(r, o);
    }
    else
    {
        CMulOp<V> o[3] = { { &Q[EDW_X], &Ev, &F }, { &Q[EDW_Y], &G, &H }, { &Q[EDW_Z], &F, &G } };
        cmul_r(r, o);
    }
}

// dst = cached form of src (needs T): (Y-X, Y+X, 2d T, 2Z)
template <class R>
GRNS_HDI void edw_cache_c(const R &r, typename R::V *dst, const typename R::V *src,
    const typename R::V &d2)
{
    typedef typename R::V V;
    r.sub(dst[EDW_YMX], src[EDW_Y], src[EDW_X]);
    r.add(dst[EDW_YPX], src[EDW_Y], src[EDW_X]);
    r.add(dst[EDW_Z2], src[EDW_Z], src[EDW_Z]);
    CMulOp<V> o[1] = { { &dst[EDW_T2D], &src[EDW_T], &d2 } };
    cmul_r(r, o);
}

// Q = (0 : 1 : 1 : 0).  Zero is mul(sub(1,1) = 2kN, 1), as in edw_identity.
template <class R>
GRNS_HDI void edw_identity_c(const R &r, typename R::V *Q, const typename R::V &one)
{
    typedef typename R::V V;
    V t;
    r.sub(t, one, one);
    CMulOp<V> o[4] = { { &Q[EDW_X], &t, &one }, { &Q[EDW_T], &t, &one }, { &Q[EDW_Y], &one, &one },
        { &Q[EDW_Z], &one, &one } };
    cmul_r(r, o);
}

// One block (32 curves) of state at blk.  Table of cached odd multiples at
// EDW_TAB + 4j, then R = identity; also stores 2R (EDW_P2) and its cached
// form (EDW_C2), so the state can be compared with the option-A runner
// (the EDW_TMP values are not kept).
template <class R>
GRNS_HDI void edw_table_c(const R &r, uint32_t *blk, int ntab)
{
    typedef typename R::V V;
    V Q[4], P2[4], C2[4], cq[4], d2, one;
    for (int j = 0; j < 4; j++)
        cm_load(r, Q[j], blk, EDW_R + j);
    cm_load(r, d2, blk, EDW_D2);
    cm_load(r, one, blk, EDW_ONE);

    edw_cache_c(r, cq, Q, d2);
    for (int j = 0; j < 4; j++)
        cm_store(r, cq[j], blk, EDW_TAB + j);
    for (int j = 0; j < 4; j++)
        P2[j] = Q[j];
    edw_dbl_c(r, P2, 1);
    edw_cache_c(r, C2, P2, d2);
    for (int j = 0; j < 4; j++)
    {
        cm_store(r, P2[j], blk, EDW_P2 + j);
        cm_store(r, C2[j], blk, EDW_C2 + j);
    }
    for (int i = 1; i < ntab; i++)
    {
        edw_add_cq(r, Q, C2, 0, 1);
        edw_cache_c(r, cq, Q, d2);
        for (int j = 0; j < 4; j++)
            cm_store(r, cq[j], blk, EDW_TAB + 4 * i + j);
    }
    edw_identity_c(r, Q, one);
    for (int j = 0; j < 4; j++)
        cm_store(r, Q[j], blk, EDW_R + j);
}

// digit loop for i = hi down to lo (see edw_chain); R is loaded and stored once
template <class R>
GRNS_HDI void edw_chain_c(const R &r, uint32_t *blk, const int16_t *dig, int hi, int lo, int top,
    int mixed = 0)
{
    typedef typename R::V V;
    V Q[4], cq[4];
    for (int j = 0; j < 4; j++)
        cm_load(r, Q[j], blk, EDW_R + j);
    for (int i = hi; i >= lo; i--)
    {
        const int v = dig[i];
        if (i < top)
            edw_dbl_c(r, Q, (v != 0) || (i == 0));
        if (v != 0)
        {
            const int e = EDW_TAB + 4 * ((v < 0 ? -v : v) >> 1), neg = v < 0;
            cm_load(r, cq[0], blk, e + (neg ? EDW_YPX : EDW_YMX));
            cm_load(r, cq[1], blk, e + (neg ? EDW_YMX : EDW_YPX));
            cm_load(r, cq[2], blk, e + EDW_T2D);
            if (!mixed)
                cm_load(r, cq[3], blk, e + EDW_Z2);
            edw_add_cq(r, Q, cq, neg, i == 0, mixed);
        }
    }
    for (int j = 0; j < 4; j++)
        cm_store(r, Q[j], blk, EDW_R + j);
}

#endif
