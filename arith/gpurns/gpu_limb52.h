#ifndef GPU_LIMB52_H
#define GPU_LIMB52_H

// Shared by the Edwards Yao channel product and CDpf. Included after
// GRNS_HDI and GRNS_UNROLL are defined in grns_edw_ops_c.h.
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

#endif
