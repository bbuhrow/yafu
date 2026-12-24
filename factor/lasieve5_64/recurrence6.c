/* recurrence6.c
  By Jens Franke.
  6/13/04: Hacked up for use in GGNFS by Chris Monico.
  9/30/22: Vector AVX512 code contributed by Ben Buhrow

  This program is free software; you can redistribute it and/or
  modify it under the terms of the GNU General Public License
  as published by the Free Software Foundation; either version 2
  of the License, or (at your option) any later version.

  You should have received a copy of the GNU General Public License along
  with this program; see the file COPYING.  If not, write to the Free
  Software Foundation, Inc., 59 Temple Place - Suite 330, Boston, MA
  02111-1307, USA.
*/


#include <sys/types.h>
#include <limits.h>
#include <stdint.h>
#include <stdlib.h>
#include "asm/siever-config.h"
#include "if.h"
#include "recurrence6.h"
#include "x86-intrin-compat.h"

#ifdef _MSC_VER
// so that I can read the code in MSVC without it being grayed out.
// It will not build in Visual studio.
#define AVX512_LASIEVE_SETUP
#endif



static u32_t A, A_bits, ub;

/* The reduction loop of get_recurrence_info: Euclid on (r, p) with the
   cofactors s, t, stopped as soon as b or c drops below A, then one
   partial step.  s*c + t*b = p throughout (each step changes one vector
   by a multiple of the other), and A <= p, so all four values fit in
   32 bits for any p and the loop is done in 32 bits for every I_bits;
   only the post-processing of the I16 siever needs 64 bits (see there).
   Measured on a Xeon Gold 6230, 81 -> 60 ns per prime for the I16
   loop that used 64-bit divisions before (OPTIMIZATION_PLAN.md item 2b);
   results are identical. */
static inline void ri_reduce_c(u32_t p, u32_t r, u32_t* B, u32_t* S, u32_t* C, u32_t* T)
{
    u32_t b = r, s = 1, c = p, t = 0, k;
    for (;;) {
        if (b < A) { k = (c - A) / b + 1; t += k * s; c -= k * b; break; }
        k = c / b; c = c % b; t += k * s;
        if (c < A) { k = (b - A) / c + 1; s += k * t; b -= k * c; break; }
        k = b / c; b = b % c; s += k * t;
    }
    *B = b; *S = s; *C = c; *T = t;
}

#if defined(__x86_64__) && defined(__GNUC__) && defined(USE_RI_ASM)
/* Opt-in (make RI_ASM=1), not the default: the same reduction as
   cado-nfs's las does it (sieve/las-reduce-plattice-production-asm.hpp,
   with mi0 = c, j0 = t, i1 = b, j1 = s and I = A).  Both vectors live
   packed in one 64-bit register each, u0 = (-t : c) and u1 = (s : b), so
   that one 64-bit subtraction is a whole step c -= b, t += s.  The
   quotients are small most of the time (about 45% are 1, 17% are 2, 9%
   are 3), so up to six steps are done by subtraction with conditional
   moves, and a division is used only when 6*b <= c (the 32-bit product
   6*b can wrap only when the quotient is at most 5, and a wrap then
   merely selects the division).
   This pays only where the integer divider is slow: on a Xeon Gold 6230
   (Cascade Lake) 49 against 59 ns per prime, Sieve-Change -6% (I14) and
   -13% (I16) in the generic siever; on a Ryzen 7 8745HS (Zen 4) it is
   26 against 19 ns and Sieve-Change +15%, and no smaller subtraction cap
   beats the plain loop there (OPTIMIZATION_PLAN.md item 2b).  The CPUs
   that run the generic flavour mostly have fast dividers, so the plain
   loop is the default. */
static inline void ri_reduce_asm(u32_t p, u32_t r, u32_t* B, u32_t* S, u32_t* C, u32_t* T)
{
    u64_t u0 = (u64_t)p;                   /* (-t : c), t = 0 */
    u64_t u1 = ((u64_t)1 << 32) | r;       /* (s : b),  s = 1 */
    u64_t branch;                          /* 0: left by b < A; A: left by c < A */
    u32_t b, s, c, t, k;
#define RI_SUB_1 "movq %[u0], %%rdx\n subq %[u1], %[u0]\n cmpl %k[u1], %%edx\n cmovb %%rdx, %[u0]\n"
#define RI_SUB_2 "movq %[u1], %%rdx\n subq %[u0], %[u1]\n cmpl %k[u0], %%edx\n cmovb %%rdx, %[u1]\n"
    __asm__ volatile(
        ".p2align 4,0x90\n"
        "0:\n"                                  /* reduce u0 by u1 while b >= A */
        "xorl %k[branch], %k[branch]\n"
        "cmpl %k[u1], %k[I]\n"
        "ja 9f\n"
        "leal (%k[u1], %k[u1], 2), %%edx\n"      /* 6*b <= c: divide */
        "shl $1, %%edx\n"
        "cmpl %k[u0], %%edx\n"
        "jbe 2f\n"
        "subq %[u1], %[u0]\n"                   /* quotient >= 1: first step unconditional */
        RI_SUB_1 RI_SUB_1 RI_SUB_1 RI_SUB_1 RI_SUB_1
        "1:\n"                                  /* reduce u1 by u0 while c >= A */
        "movl %k[I], %k[branch]\n"
        "cmpl %k[u0], %k[I]\n"
        "ja 9f\n"
        "leal (%k[u0], %k[u0], 2), %%edx\n"
        "shl $1, %%edx\n"
        "cmpl %k[u1], %%edx\n"
        "jbe 3f\n"
        "subq %[u0], %[u1]\n"
        RI_SUB_2 RI_SUB_2 RI_SUB_2 RI_SUB_2 RI_SUB_2
        "jmp 0b\n"
        "3:\n"                                  /* u1 -= (b/c) * u0 */
        "xorl %%edx, %%edx\n"
        "movl %k[u1], %%eax\n"
        "divl %k[u0]\n"                         /* eax = b/c, edx = b%c */
        "shr $32, %[u1]\n"                      /* u1 = s */
        "shl $32, %%rdx\n"
        "shld $32, %[u0], %q[branch]\n"         /* branch = -t */
        "imull %k[branch], %%eax\n"
        "subl %%eax, %k[u1]\n"                  /* s += k*t */
        "shld $32, %%rdx, %[u1]\n"              /* u1 = (s : b%c) */
        "jmp 0b\n"
        "2:\n"                                  /* u0 -= (c/b) * u1 */
        "xorl %%edx, %%edx\n"
        "movl %k[u0], %%eax\n"
        "divl %k[u1]\n"
        "shr $32, %[u0]\n"
        "shl $32, %%rdx\n"
        "shld $32, %[u1], %q[branch]\n"         /* branch = s */
        "imull %k[branch], %%eax\n"
        "subl %%eax, %k[u0]\n"                  /* -t -= k*s */
        "shld $32, %%rdx, %[u0]\n"
        "jmp 1b\n"
        "9:\n"
        : [branch] "=&r"(branch), [u0] "+r"(u0), [u1] "+r"(u1)
        : [I] "r"(A)
        : "eax", "edx", "cc");
#undef RI_SUB_1
#undef RI_SUB_2
    b = (u32_t)u1; s = (u32_t)(u1 >> 32); c = (u32_t)u0; t = (u32_t)0 - (u32_t)(u0 >> 32);
    /* the partial last step of the classical loop */
    if ((u32_t)branch == 0) { k = (c - A) / b + 1; t += k * s; c -= k * b; }
    else { k = (b - A) / c + 1; s += k * t; b -= k * c; }
    *B = b; *S = s; *C = c; *T = t;
}
#endif

/* RI_REDUCE: the reduction into the caller's b, s, c, t (u32 or u64).
   make RI_ASM=selftest uses the asm core and also runs the plain loop,
   aborting on any difference; the stderr log then counts the agreements. */
#if defined(__x86_64__) && defined(__GNUC__) && defined(USE_RI_ASM)
#ifdef RI_SELFTEST
#define RI_REDUCE { u32_t b_, s_, c_, t_, b2_, s2_, c2_, t2_; static u64_t calls = 0; \
        ri_reduce_asm(p, r, &b_, &s_, &c_, &t_); ri_reduce_c(p, r, &b2_, &s2_, &c2_, &t2_); \
        if (b_ != b2_ || s_ != s2_ || c_ != c2_ || t_ != t2_) \
            Schlendrian("ri_reduce_asm p=%u r=%u: %u %u %u %u vs plain %u %u %u %u\n", \
                p, r, b_, s_, c_, t_, b2_, s2_, c2_, t2_); \
        if (++calls % 50000000 == 0) fprintf(stderr, "ri_reduce_asm: %llu calls, all agree\n", (unsigned long long)calls); \
        b = b_; s = s_; c = c_; t = t_; }
#else
#define RI_REDUCE { u32_t b_, s_, c_, t_; ri_reduce_asm(p, r, &b_, &s_, &c_, &t_); b = b_; s = s_; c = c_; t = t_; }
#endif
#else
#define RI_REDUCE { u32_t b_, s_, c_, t_; ri_reduce_c(p, r, &b_, &s_, &c_, &t_); b = b_; s = s_; c = c_; t = t_; }
#endif

void rec_info_init(u32_t A1, u32_t ub1)
{
    u32_t aa;

    if (A1 > USHRT_MAX)complain("Recurrence init: A=%u exceeds %u\n", A1, USHRT_MAX);
    A = A1;
    if (A % 2 != 0)complain("rec_info_init with odd range %u\n", A1);
    // the looser bound on ub will work (so far) with -J 16 if the 
    // intermediate calculations are performed with u64's instead
    // of u32's.  We use these new calculations only when I=16
    // (the post-processing after the reduction loop; the loop itself
    // is 32-bit for every I, see ri_reduce_c)
    if (ub1 > (USHRT_MAX / 2 + 2))  //(USHRT_MAX / 4 + 1)
        complain("Recurrence init: ub=%u exceeds %u\n", ub1, (USHRT_MAX / 2 + 2));
    if (ub1 < 2)
        complain("Recurrence time %u too small\n", ub1);
    ub = ub1;
    for (aa = 1, A_bits = 0; A_bits <= CHAR_BIT * sizeof(u32_t); A_bits++, aa *= 2)
        if (aa == A)break;
    if (A_bits > CHAR_BIT * sizeof(u32_t))
        complain("rec_info_init: A=%u not a power of two\n", A);
}

#if I_bits == 16

// works for everything include I_bits==16 and -J 16
// but, it's slower if 16 x 16 is not needed.
u32_t get_recurrence_info(u32_t* res_ptr, u32_t p, u32_t r, u32_t FBsize)
{
    u64_t b, c, s, t;

    if (r == 0) {
        b = 1;
        s = 2 * ub + 1;     // max: USHRT_MAX + 5
        c = A - 3;
        t = 2 * ub;         // max: USHRT_MAX + 4

        goto done;
    }
    if (r >= p) {

        b = 1;
        s = 0;
        c = A - 1;
        t = 2 * ub + 1;     // max: USHRT_MAX + 5

        goto done;
    }

    RI_REDUCE

    {
        i64_t d;

        d = t - s;
        s = (s <= 2 * ub ? s : 2 * ub + 2 - (s & 1));
        if (t > 2 * ub) {
            if (d < 0 || d> 2 * ub)
                d = 2 * ub + 2 + (s & 1) - (t & 1);
            t = s + d;
        }
    }

done:
    {

        if (((s << A_bits) + b) > (1ULL << 32))
        {
            printf("s too big\b");
            exit(1);
        }

        if (((t << A_bits) - c) > (1ULL << 32))
        {
            printf("t too big\b");
            exit(1);
        }

        res_ptr[0] = (u32_t)((s << A_bits) + b);
#ifdef CONTIGUOUS_RI
        res_ptr[FBsize] = (t << A_bits) - c;
#else
        res_ptr[1] = (u32_t)((t << A_bits) - c);
#endif
    }

    return 2;
}

#else

// works for everything except I_bits==16 and -J 16
u32_t get_recurrence_info(u32_t* res_ptr, u32_t p, u32_t r, u32_t FBsize)
{
    u32_t b, c, s, t;

    if (r == 0) {
        b = 1;
        s = 2 * ub + 1;     
        c = A - 3;
        t = 2 * ub;         

        goto done;
    }
    if (r >= p) {

        b = 1;
        s = 0;
        c = A - 1;
        t = 2 * ub + 1;     

        goto done;
    }

#if 0 //def HAVE_ASM_GETBC
    asm_getbc(r, p, A, &b, &s, &c, &t);
#else
    RI_REDUCE
#endif

#if 0
    {
        u32_t b1, c1, s1, t1;

        asm_getbc(r, p, A, &b1, &s1, &c1, &t1);
        if (b1 != b || c1 != c || s1 != s || t1 != t)Schlendrian("Asm ri\n");
    }
#endif

    {
        i32_t d;

        d = t - s;
        s = (s <= 2 * ub ? s : 2 * ub + 2 - (s & 1));
        if (t > 2 * ub) {
            if (d < 0 || d> 2 * ub)
                d = 2 * ub + 2 + (s & 1) - (t & 1);
            t = s + d;
        }
    }

done:
    {
        res_ptr[0] = (s << A_bits) + b;
#ifdef CONTIGUOUS_RI
        res_ptr[FBsize] = (t << A_bits) - c;
#else
        res_ptr[1] = (t << A_bits) - c;
#endif
    }

#if 0
    {
        u32_t z[2];
        u32_t have_it[3] = { 0,0,0 };

        z[0] = A + b;
        z[1] = s;
        {
            u32_t ot;
#ifdef ULONG_RI
            u32_t* xx;
#else
            u16_t* xx;
#endif

            ot = (z[0] & 1) + 2 * (z[1] & 1);
            if (ot == 1)xx = x1;
            else if (ot == 2)xx = x2;
            else xx = x3;
            have_it[ot - 1] = 1;
#ifdef ULONG_RI
            * xx = ((z[1] / 2) << A_bits) | (z[0] / 2);
#else
            xx[0] = z[0] / 2;
            xx[1] = z[1] / 2;
#endif
        }

        if (b + c <= A && s <= t) {
            if (b + c < A) {
                z[0] = A;
                z[1] = 1;
            }
            else {
                z[0] = 0;
                z[1] = t - s;
            }
        }
        else {
            z[0] = A + b - c;
            z[1] = t + s;
        }
#if 0
        z[1] = (z[1] <= 2 * ub ? z[1] : 2 * ub + 2 - (z[1] & 1));
#else
        z[1] = (z[1] <= USHRT_MAX ? z[1] : 2 * ub + 2 - (z[1] & 1));
#endif
        {
            u32_t ot;
#ifdef ULONG_RI
            u32_t* xx;
#else
            u16_t* xx;
#endif

            ot = (z[0] & 1) + 2 * (z[1] & 1);
            if (ot == 1)xx = x1;
            else if (ot == 2)xx = x2;
            else xx = x3;
            have_it[ot - 1] = 1;
#ifdef ULONG_RI
            * xx = ((z[1] / 2) << A_bits) | (z[0] / 2);
#else
            xx[0] = z[0] / 2;
            xx[1] = z[1] / 2;
#endif

            z[0] = A - c;
            z[1] = t;

            {
                u32_t ot;
#ifdef ULONG_RI
                u32_t* xx;
#else
                u16_t* xx;
#endif

                ot = (z[0] & 1) + 2 * (z[1] & 1);
                if (ot == 1)xx = x1;
                else if (ot == 2)xx = x2;
                else xx = x3;
                have_it[ot - 1] = 1;
#ifdef ULONG_RI
                * xx = ((z[1] / 2) << A_bits) | (z[0] / 2);
#else
                xx[0] = z[0] / 2;
                xx[1] = z[1] / 2;
#endif

                if (have_it[0] == 0)Schlendrian("???");
            }

#endif

#ifdef CONTIGUOUS_RI
    return 1;
#else
    return 2;
#endif
}
#endif

#ifdef AVX2_LASIEVE_SETUP
#include "asm/setup-avx2.h"

/* get_recurrence_info for SETUP_AVX2_LANES primes p, ascending, with sieve
   roots x, with exactly its results (asm/setup-avx2.h says how).  The
   reduction loop runs in lockstep for all of them; the special roots x ==
   0 and x >= p take their constants, as in the scalar function.  Primes
   below A, where the scalar arithmetic wraps, go through the scalar
   function; so does a batch whose result would not fit in 32 bits, which
   the scalar function then reports (I16 only, as there). */
u32_t get_recurrence_info_avx2(u32_t* res_ptr, const u32_t* p, const u32_t* x, u32_t FBsize)
{
    enum { NV = SETUP_AVX2_NV, L = SETUP_AVX2_LANES };
    __m256i pv[NV], xv[NV], act[NV], b[NV], s[NV], c[NV], t[NV];
    __m256i zero = s4_zero(), one = s4_one(), Av = _mm256_set1_epi64x(A);
    __m256i ub2 = _mm256_set1_epi64x(2 * ub), ub2p2 = _mm256_set1_epi64x(2 * ub + 2);
    /* the constants of the special roots, as (s << A_bits) + b and (t << A_bits) - c */
    __m256i z0 = _mm256_set1_epi64x(((u64_t)(2 * ub + 1) << A_bits) + 1);
    __m256i z1 = _mm256_set1_epi64x(((u64_t)(2 * ub) << A_bits) - (A - 3));
    __m256i g0 = _mm256_set1_epi64x(1);
    __m256i g1 = _mm256_set1_epi64x(((u64_t)(2 * ub + 1) << A_bits) - (A - 1));
    int v, l;
#ifdef CONTIGUOUS_RI
    const u32_t stride = 1;
#else
    const u32_t stride = 2;
#endif

    if (p[0] < A) {
        for (l = 0; l < L; l++)
            get_recurrence_info(res_ptr + stride * l, p[l], x[l], FBsize);
        return stride * L;
    }
#pragma GCC unroll 8
    for (v = 0; v < NV; v++) {
        __m256i zr, ge;
        pv[v] = s4_load(p + 4 * v);
        xv[v] = s4_load(x + 4 * v);
        zr = _mm256_cmpeq_epi64(xv[v], zero);                   /* x == 0 */
        ge = _mm256_andnot_si256(s4_gt(pv[v], xv[v]), _mm256_set1_epi64x(-1));  /* x >= p */
        act[v] = _mm256_andnot_si256(_mm256_or_si256(zr, ge), _mm256_set1_epi64x(-1));
    }
    s4_ri_reduce_n(pv, xv, act, Av, b, s, c, t);
#pragma GCC unroll 8
    for (v = 0; v < NV; v++) {
        __m256i d, s1, t1, dbad, res0, res1, zr, ge;
        /* the post-processing of get_recurrence_info */
        d = _mm256_sub_epi64(t[v], s[v]);
        s1 = s4_sel(s[v], _mm256_sub_epi64(ub2p2, _mm256_and_si256(s[v], one)), s4_gt(s[v], ub2));
        dbad = _mm256_or_si256(s4_gt(zero, d), s4_gt(d, ub2));
        d = s4_sel(d, _mm256_sub_epi64(_mm256_add_epi64(ub2p2, _mm256_and_si256(s1, one)),
            _mm256_and_si256(t[v], one)), dbad);
        t1 = s4_sel(t[v], _mm256_add_epi64(s1, d), s4_gt(t[v], ub2));
        res0 = _mm256_add_epi64(_mm256_slli_epi64(s1, A_bits), b[v]);
        res1 = _mm256_sub_epi64(_mm256_slli_epi64(t1, A_bits), c[v]);
#if I_bits == 16
        {
            __m256i lim = _mm256_set1_epi64x((i64_t)1 << 32);
            __m256i big = _mm256_or_si256(_mm256_or_si256(s4_gt(res0, lim), s4_gt(zero, res0)),
                _mm256_or_si256(s4_gt(res1, lim), s4_gt(zero, res1)));
            big = _mm256_and_si256(big, act[v]);
            if (!s4_none(big)) {
                for (l = 0; l < L; l++)
                    get_recurrence_info(res_ptr + stride * l, p[l], x[l], FBsize);
                return stride * L;
            }
        }
#endif
        /* the special roots */
        zr = _mm256_cmpeq_epi64(xv[v], zero);
        ge = _mm256_andnot_si256(s4_gt(pv[v], xv[v]), _mm256_set1_epi64x(-1));
        res0 = s4_sel(s4_sel(res0, z0, zr), g0, ge);
        res1 = s4_sel(s4_sel(res1, z1, zr), g1, ge);
#ifdef CONTIGUOUS_RI
        {
            __m256i idx = _mm256_setr_epi32(0, 2, 4, 6, 0, 2, 4, 6);
            _mm_storeu_si128((__m128i*)(res_ptr + 4 * v),
                _mm256_castsi256_si128(_mm256_permutevar8x32_epi32(res0, idx)));
            _mm_storeu_si128((__m128i*)(res_ptr + FBsize + 4 * v),
                _mm256_castsi256_si128(_mm256_permutevar8x32_epi32(res1, idx)));
        }
#else
        /* lane l of res0 and res1 are res_ptr[2l] and res_ptr[2l+1] */
        _mm256_storeu_si256((__m256i*)(res_ptr + 8 * v),
            _mm256_or_si256(s4_clean(res0), _mm256_slli_epi64(res1, 32)));
#endif
    }
#ifdef AVX2_SETUP_SELFTEST
    {
        static u64_t calls = 0;
        u32_t chk[2 * L];
        for (l = 0; l < L; l++) {
            get_recurrence_info(chk, p[l], x[l], L);
#ifdef CONTIGUOUS_RI
            if (chk[0] != res_ptr[l] || chk[L] != res_ptr[l + FBsize])
                Schlendrian("get_recurrence_info_avx2: p=%u x=%u: %u %u vs scalar %u %u\n",
                    p[l], x[l], res_ptr[l], res_ptr[l + FBsize], chk[0], chk[L]);
#else
            if (chk[0] != res_ptr[2 * l] || chk[1] != res_ptr[2 * l + 1])
                Schlendrian("get_recurrence_info_avx2: p=%u x=%u: %u %u vs scalar %u %u\n",
                    p[l], x[l], res_ptr[2 * l], res_ptr[2 * l + 1], chk[0], chk[1]);
#endif
        }
        if (++calls % 1000000 == 0)
            fprintf(stderr, "get_recurrence_info_avx2: %llu batches, all agree\n", (unsigned long long)calls);
    }
#endif
    return stride * L;
}
#endif

#ifdef AVX512_LASIEVE_SETUP

#if defined(INTEL_COMPILER) || defined(INTEL_LLVM_COMPILER)
#define ROUNDING_MODE (_MM_FROUND_TO_ZERO | _MM_FROUND_NO_EXC)
#else
#define ROUNDING_MODE _MM_FROUND_CUR_DIRECTION
#endif

        __inline __m512i tmp_cvtround_ps_epu32(__m512 in, int dummy)
        {
            //_MM_SET_ROUNDING_MODE(_MM_ROUND_TOWARD_ZERO);
            return _mm512_cvt_roundps_epu32(in, ROUNDING_MODE);
            //return _mm512_sub_epi32(_mm512_castps_si512(
            //    _mm512_add_ps(_mm512_castsi512_ps(_mm512_set1_epi32(0x4B000000)), in)),
            //    _mm512_set1_epi32(0x4B000000));
        }

        __inline __m512 tmp_cvt_epu32_ps(__m512i in)
        {
            return _mm512_cvtepu32_ps(in);
            //return _mm512_sub_ps(_mm512_castsi512_ps(
            //    _mm512_add_epi32(_mm512_set1_epi32(0x4B000000), in)),
            //    _mm512_castsi512_ps(_mm512_set1_epi32(0x4B000000)));
        }


        void divrem16xu32_avx512(uint32_t* out, uint32_t* rem, uint32_t* dividend, uint32_t* divisor) {
            __m512i zmm4 = _mm512_loadu_si512(dividend);
            __m512i zmm5 = _mm512_loadu_si512(divisor);
            __m512i zmm7 = _mm512_set1_epi32(-1);
            __m512  zmm3 = _mm512_set1_ps(1.0f);

            // Convert to float: dividend rounds down, divisor rounds up.
            // Rounding divisor up biases its reciprocal slightly low,
            // ensuring the FP quotient never overshoots the true value.
            __m512 zmm0 = _mm512_cvt_roundepu32_ps(zmm4, _MM_FROUND_NO_EXC);
            __m512 zmm1 = _mm512_cvt_roundepu32_ps(zmm5, _MM_FROUND_NO_EXC);

            // Reciprocal of divisor, rounded down
            zmm1 = _mm512_div_round_ps(zmm3, zmm1, _MM_FROUND_TO_NEG_INF | _MM_FROUND_NO_EXC);

            // --- Single Newton iteration ---
            zmm0 = _mm512_mul_round_ps(zmm0, zmm1, _MM_FROUND_TO_NEG_INF | _MM_FROUND_NO_EXC);
            __m512i zmm3i = _mm512_cvt_roundps_epu32(zmm0, _MM_FROUND_NO_EXC);

            __m512i zmm2 = _mm512_mullo_epi32(zmm3i, zmm5);   // quotient * divisor
            zmm4 = _mm512_sub_epi32(zmm4, zmm2);              // remainder

            // --- Off-by-one correction ---
            __mmask16 k1 = _mm512_cmpge_epu32_mask(zmm4, zmm5);

            zmm3i = _mm512_mask_sub_epi32(zmm3i, k1, zmm3i, zmm7); // quotient += 1
            zmm4 = _mm512_mask_sub_epi32(zmm4, k1, zmm4, zmm5); // remainder -= divisor

            _mm512_storeu_si512(out, zmm3i);
            _mm512_storeu_si512(rem, zmm4);
        }

        void div16xu32_avx512_mask(uint32_t* out, __mmask16 mask, uint32_t* dividend, uint32_t* divisor) {
            __m512i zmm4 = _mm512_loadu_si512(dividend);
            __m512i zmm5 = _mm512_loadu_si512(divisor);
            __m512i zmm7 = _mm512_set1_epi32(-1);
            __m512  zmm3 = _mm512_set1_ps(1.0f);

            __m512 zmm0 = _mm512_cvt_roundepu32_ps(zmm4, _MM_FROUND_NO_EXC);
            __m512 zmm1 = _mm512_cvt_roundepu32_ps(zmm5, _MM_FROUND_NO_EXC);
            zmm1 = _mm512_div_round_ps(zmm3, zmm1, _MM_FROUND_TO_NEG_INF | _MM_FROUND_NO_EXC);

            // --- Single iteration ---
            zmm0 = _mm512_mul_round_ps(zmm0, zmm1, _MM_FROUND_TO_NEG_INF | _MM_FROUND_NO_EXC);
            __m512i zmm3i = _mm512_cvt_roundps_epu32(zmm0, _MM_FROUND_NO_EXC);

            __m512i zmm2 = _mm512_mullo_epi32(zmm3i, zmm5);  // quotient * divisor
            zmm4 = _mm512_sub_epi32(zmm4, zmm2);             // remainder

            // --- Off-by-one correction ---
            __mmask16 k1 = _mm512_cmpge_epu32_mask(zmm4, zmm5);
            zmm3i = _mm512_mask_sub_epi32(zmm3i, k1, zmm3i, zmm7); // quotient += 1

            // Masked store: only lanes set in `mask` are written back to out[]
            _mm512_mask_storeu_epi32(out, mask, zmm3i);
        }

        void div16xu32_avx512_mask_rem(uint32_t* rem, __mmask16 mask, uint32_t* dividend, uint32_t* divisor) {
            __m512i zmm4 = _mm512_loadu_si512(dividend);
            __m512i zmm5 = _mm512_loadu_si512(divisor);
            __m512i zmm7 = _mm512_set1_epi32(-1);
            __m512  zmm3 = _mm512_set1_ps(1.0f);

            __m512 zmm0 = _mm512_cvt_roundepu32_ps(zmm4, _MM_FROUND_NO_EXC);
            __m512 zmm1 = _mm512_cvt_roundepu32_ps(zmm5, _MM_FROUND_NO_EXC);
            zmm1 = _mm512_div_round_ps(zmm3, zmm1, _MM_FROUND_TO_NEG_INF | _MM_FROUND_NO_EXC);

            // --- Single iteration ---
            zmm0 = _mm512_mul_round_ps(zmm0, zmm1, _MM_FROUND_TO_NEG_INF | _MM_FROUND_NO_EXC);
            __m512i zmm3i = _mm512_cvt_roundps_epu32(zmm0, _MM_FROUND_NO_EXC);

            __m512i zmm2 = _mm512_mullo_epi32(zmm3i, zmm5);  // quotient * divisor
            zmm4 = _mm512_sub_epi32(zmm4, zmm2);             // remainder

            // --- Off-by-one correction (remainder only, no quotient needed) ---
            __mmask16 k1 = _mm512_cmpge_epu32_mask(zmm4, zmm5);
            zmm4 = _mm512_mask_sub_epi32(zmm4, k1, zmm4, zmm5); // remainder -= divisor

            // Masked store: only lanes set in `mask` are written back to rem[]
            _mm512_mask_storeu_epi32(rem, mask, zmm4);
        }

        __m512i div_epu32_x16(__m512i n, __m512i d)
        {
            //_MM_SET_ROUNDING_MODE(_MM_ROUND_TOWARD_ZERO);

            __m512 d1ps = tmp_cvt_epu32_ps(d);
            __m512 n1ps = tmp_cvt_epu32_ps(n);
            __m512i q2, q, r;

            n1ps = _mm512_div_round_ps(n1ps, d1ps, ROUNDING_MODE);
            q = _mm512_cvttps_epu32(n1ps);

            __m512i qd = _mm512_mullo_epi32(q, d);
            r = _mm512_sub_epi32(n, qd);

            // fix q too big by a little, with special check for
            // numerators close to 2^32 and denominators close to 1
            __mmask16 err = _mm512_cmpgt_epu32_mask(r, n) |
                (_mm512_cmpgt_epu32_mask(r, d) & _mm512_cmplt_epu32_mask(
                    _mm512_sub_epi32(_mm512_set1_epi32(0), r), _mm512_set1_epi32(1024)));
            if (err)
            {
                n1ps = tmp_cvt_epu32_ps(_mm512_sub_epi32(_mm512_set1_epi32(0), r));

                n1ps = _mm512_div_round_ps(n1ps, d1ps, ROUNDING_MODE);
                q2 = _mm512_add_epi32(_mm512_set1_epi32(1), _mm512_cvttps_epu32(n1ps));

                q = _mm512_mask_sub_epi32(q, err, q, q2);
                r = _mm512_mask_add_epi32(r, err, r, _mm512_mullo_epi32(q2, d));
            }

            // fix q too small by a little bit
            err = _mm512_cmpge_epu32_mask(r, d);
            if (err)
            {
                n1ps = tmp_cvt_epu32_ps(r);               

                n1ps = _mm512_div_round_ps(n1ps, d1ps, ROUNDING_MODE);
                q2 = _mm512_cvttps_epu32(n1ps);

                q = _mm512_mask_add_epi32(q, err, q, q2);
                r = _mm512_mask_sub_epi32(r, err, r, _mm512_mullo_epi32(q2, d));
            }

            return q;
        }

        __m512i div_mask_epu32_x16(__m512i q, __mmask16 msk, __m512i n, __m512i d)
        {
            __m512 d1ps = _mm512_cvtepu32_ps(d);
            __m512 n1ps = _mm512_cvtepu32_ps(n);
            __m512i q2, r;

            //n1ps = _mm512_div_ps(n1ps, d1ps);
            //q = _mm512_mask_cvt_roundps_epu32(q, msk, n1ps, (_MM_FROUND_TO_ZERO | _MM_FROUND_NO_EXC));

            n1ps = _mm512_mask_div_round_ps(n1ps, msk, n1ps, d1ps, ROUNDING_MODE);
            q = _mm512_mask_cvttps_epu32(q, msk, n1ps);

            __m512i qd = _mm512_mullo_epi32(q, d);
            r = _mm512_sub_epi32(n, qd);

            // fix q too big by a little, with special check for
            // numerators close to 2^32 and denominators close to 1
            __mmask16 err = _mm512_cmpgt_epu32_mask(r, n) |
                (_mm512_cmpgt_epu32_mask(r, d) & _mm512_cmplt_epu32_mask(
                    _mm512_sub_epi32(_mm512_set1_epi32(0), r), _mm512_set1_epi32(1024)));
            if (err)
            {
                n1ps = _mm512_cvtepu32_ps(_mm512_sub_epi32(_mm512_set1_epi32(0), r));
                
                //n1ps = _mm512_div_ps(n1ps, d1ps);
                //q2 = _mm512_add_epi32(_mm512_set1_epi32(1), _mm512_cvt_roundps_epu32(n1ps,
                //    (_MM_FROUND_TO_ZERO | _MM_FROUND_NO_EXC)));

                n1ps = _mm512_div_round_ps(n1ps, d1ps, ROUNDING_MODE);
                q2 = _mm512_add_epi32(_mm512_set1_epi32(1), _mm512_cvttps_epu32(n1ps));

                q = _mm512_mask_sub_epi32(q, err, q, q2);
                r = _mm512_mask_add_epi32(r, err, r, _mm512_mullo_epi32(q2, d));
            }

            // fix q too small by a little bit
            err = _mm512_cmpge_epu32_mask(r, d);
            if (err)
            {
                n1ps = _mm512_cvtepu32_ps(r);

                //n1ps = _mm512_div_ps(n1ps, d1ps);
                //q2 = _mm512_cvt_roundps_epu32(n1ps,
                //    (_MM_FROUND_TO_ZERO | _MM_FROUND_NO_EXC));

                n1ps = _mm512_div_round_ps(n1ps, d1ps, ROUNDING_MODE);
                q2 = _mm512_cvttps_epu32(n1ps);

                q = _mm512_mask_add_epi32(q, err, q, q2);
                r = _mm512_mask_sub_epi32(r, err, r, _mm512_mullo_epi32(q2, d));
            }

            return q;
        }

        __m512i rem_mask_epu32_x16(__m512i r, __mmask16 msk, __m512i n, __m512i d)
        {
            __m512 d1ps = _mm512_cvtepu32_ps(d);
            __m512 n1ps = _mm512_cvtepu32_ps(n);
            __m512i q2, q;

            //n1ps = _mm512_div_ps(n1ps, d1ps);
            //q = _mm512_cvt_roundps_epu32(n1ps, (_MM_FROUND_TO_ZERO | _MM_FROUND_NO_EXC));

            n1ps = _mm512_div_round_ps(n1ps, d1ps, ROUNDING_MODE);
            q = _mm512_cvttps_epu32(n1ps);

            __m512i qd = _mm512_mullo_epi32(q, d);
            r = _mm512_mask_sub_epi32(r, msk, n, qd);

            // fix q too big by a little, with special check for
            // numerators close to 2^32 and denominators close to 1
            __mmask16 err = _mm512_mask_cmpgt_epu32_mask(msk, r, n) |
                (_mm512_mask_cmpgt_epu32_mask(msk, r, d) & _mm512_mask_cmplt_epu32_mask(msk,
                    _mm512_sub_epi32(_mm512_set1_epi32(0), r), _mm512_set1_epi32(1024)));
            if (err)
            {
                n1ps = _mm512_cvtepu32_ps(_mm512_sub_epi32(_mm512_set1_epi32(0), r));

                //n1ps = _mm512_div_ps(n1ps, d1ps);
                //q2 = _mm512_add_epi32(_mm512_set1_epi32(1), _mm512_cvt_roundps_epu32(n1ps,
                //    (_MM_FROUND_TO_ZERO | _MM_FROUND_NO_EXC)));

                n1ps = _mm512_div_round_ps(n1ps, d1ps, ROUNDING_MODE);
                q2 = _mm512_add_epi32(_mm512_set1_epi32(1), _mm512_cvttps_epu32(n1ps));

                q = _mm512_mask_sub_epi32(q, err, q, q2);
                r = _mm512_mask_add_epi32(r, err, r, _mm512_mullo_epi32(q2, d));
            }

            // fix q too small by a little bit
            err = _mm512_mask_cmpge_epu32_mask(msk, r, d);
            if (err)
            {
                n1ps = _mm512_cvtepu32_ps(r);

                //n1ps = _mm512_div_ps(n1ps, d1ps);
                //q2 = _mm512_cvt_roundps_epu32(n1ps,
                //    (_MM_FROUND_TO_ZERO | _MM_FROUND_NO_EXC));

                n1ps = _mm512_div_round_ps(n1ps, d1ps, ROUNDING_MODE);
                q2 = _mm512_cvttps_epu32(n1ps);

                q = _mm512_mask_add_epi32(q, err, q, q2);
                r = _mm512_mask_sub_epi32(r, err, r, _mm512_mullo_epi32(q2, d));
            }

            return r;
        }

        __m512i div_epu64_x8_simple(__m512i vn, __m512i vd)
        {
            u64_t n[8], d[8];
            __m512i vr;
            _mm512_storeu_si512(n, vn);
            _mm512_storeu_si512(d, vd);

            int i;
            for (i = 0; i < 8; i++)
                n[i] = n[i] / d[i];

            vr = _mm512_loadu_epi64(n);

            return vr;
        }

        __m512i div_mask_epu64_x8_simple(__m512i vq, __mmask8 msk, __m512i vn, __m512i vd)
        {
            u64_t q[8], n[8], d[8];
            __m512i vr;
            u32_t umsk = msk;
            _mm512_storeu_si512(n, vn);
            _mm512_storeu_si512(d, vd);
            _mm512_storeu_si512(q, vq);

            int i;
            for (i = 0; i < 8; i++)
            {
                if ((umsk & (1 << i)) > 0)
                    n[i] = n[i] / d[i];
                else
                    n[i] = q[i];
            }

            vr = _mm512_loadu_epi64(n);

            return vr;
        }

        __m512i rem_mask_epu64_x8_simple(__m512i vq, __mmask8 msk, __m512i vn, __m512i vd)
        {
            u64_t q[8], n[8], d[8];
            __m512i vr;
            u32_t umsk = msk;
            _mm512_storeu_si512(n, vn);
            _mm512_storeu_si512(d, vd);
            _mm512_storeu_si512(q, vq);

            int i;
            for (i = 0; i < 8; i++)
            {
                if ((umsk & (1 << i)) > 0)
                    n[i] = n[i] % d[i];
                else
                    n[i] = q[i];
            }

            vr = _mm512_loadu_epi64(n);

            return vr;
        }

        // port the 32-bit routines to 64 bit 
        __m512i div_epu64_x8(__m512i n, __m512i d)
        {
            __m512d d1pd = _mm512_cvtepu64_pd(d);
            __m512d n1pd = _mm512_cvtepu64_pd(n);
            __m512i q2, q, r;

            n1pd = _mm512_div_round_pd(n1pd, d1pd, ROUNDING_MODE);
            q = _mm512_cvttpd_epu64(n1pd);

            __m512i qd = _mm512_mullo_epi64(q, d);
            r = _mm512_sub_epi64(n, qd);

            // fix q too big by a little, with special check for
            // numerators close to 2^64 and denominators close to 1
            __mmask8 err = _mm512_cmpgt_epu64_mask(r, n) |
                (_mm512_cmpgt_epu64_mask(r, d) & _mm512_cmplt_epu64_mask(
                    _mm512_sub_epi64(_mm512_set1_epi64(0), r), _mm512_set1_epi64(1024)));
            if (err)
            {
                n1pd = _mm512_cvtepu64_pd(_mm512_sub_epi64(_mm512_set1_epi64(0), r));

                n1pd = _mm512_div_round_pd(n1pd, d1pd, ROUNDING_MODE);
                q2 = _mm512_add_epi64(_mm512_set1_epi64(1), _mm512_cvttpd_epu64(n1pd));

                q = _mm512_mask_sub_epi64(q, err, q, q2);
                r = _mm512_mask_add_epi64(r, err, r, _mm512_mullo_epi64(q2, d));
            }

            // fix q too small by a little bit
            err = _mm512_cmpge_epu64_mask(r, d);
            if (err)
            {
                n1pd = _mm512_cvtepu64_pd(r);

                n1pd = _mm512_div_round_pd(n1pd, d1pd, ROUNDING_MODE);
                q2 = _mm512_cvttpd_epu64(n1pd);

                q = _mm512_mask_add_epi64(q, err, q, q2);
                r = _mm512_mask_sub_epi64(r, err, r, _mm512_mullo_epi64(q2, d));
            }

            return q;
        }

        __m512i div_mask_epu64_x8(__m512i q, __mmask8 msk, __m512i n, __m512i d)
        {
            __m512d d1pd = _mm512_cvtepu64_pd(d);
            __m512d n1pd = _mm512_cvtepu64_pd(n);
            __m512i q2, r;

            n1pd = _mm512_mask_div_round_pd(n1pd, msk, n1pd, d1pd, ROUNDING_MODE);
            q = _mm512_mask_cvttpd_epu64(q, msk, n1pd);

            __m512i qd = _mm512_mullo_epi64(q, d);
            r = _mm512_sub_epi64(n, qd);

            // fix q too big by a little, with special check for
            // numerators close to 2^64 and denominators close to 1
            __mmask8 err = _mm512_cmpgt_epu64_mask(r, n) |
                (_mm512_cmpgt_epu64_mask(r, d) & _mm512_cmplt_epu64_mask(
                    _mm512_sub_epi64(_mm512_set1_epi64(0), r), _mm512_set1_epi64(1024)));
            if (err)
            {
                n1pd = _mm512_cvtepu64_pd(_mm512_sub_epi64(_mm512_set1_epi64(0), r));

                n1pd = _mm512_div_round_pd(n1pd, d1pd, ROUNDING_MODE);
                q2 = _mm512_add_epi64(_mm512_set1_epi64(1), _mm512_cvttpd_epu64(n1pd));

                q = _mm512_mask_sub_epi64(q, err, q, q2);
                r = _mm512_mask_add_epi64(r, err, r, _mm512_mullo_epi64(q2, d));
            }

            // fix q too small by a little bit
            err = _mm512_cmpge_epu64_mask(r, d);
            if (err)
            {
                n1pd = _mm512_cvtepu64_pd(r);

                n1pd = _mm512_div_round_pd(n1pd, d1pd, ROUNDING_MODE);
                q2 = _mm512_cvttpd_epu64(n1pd);

                q = _mm512_mask_add_epi64(q, err, q, q2);
                r = _mm512_mask_sub_epi64(r, err, r, _mm512_mullo_epi64(q2, d));
            }

            return q;
        }

        __m512i rem_mask_epu64_x8(__m512i r, __mmask8 msk, __m512i n, __m512i d)
        {
            __m512d d1pd = _mm512_cvtepu64_pd(d);
            __m512d n1pd = _mm512_cvtepu64_pd(n);
            __m512i q2, q;

            n1pd = _mm512_div_round_pd(n1pd, d1pd, ROUNDING_MODE);
            q = _mm512_cvttpd_epu64(n1pd);

            __m512i qd = _mm512_mullo_epi64(q, d);
            r = _mm512_mask_sub_epi64(r, msk, n, qd);

            // fix q too big by a little, with special check for
            // numerators close to 2^64 and denominators close to 1
            __mmask8 err = _mm512_mask_cmpgt_epu64_mask(msk, r, n) |
                (_mm512_mask_cmpgt_epu64_mask(msk, r, d) & _mm512_mask_cmplt_epu64_mask(msk,
                    _mm512_sub_epi64(_mm512_set1_epi64(0), r), _mm512_set1_epi64(1024)));
            if (err)
            {
                n1pd = _mm512_cvtepu64_pd(_mm512_sub_epi64(_mm512_set1_epi64(0), r));
                n1pd = _mm512_div_round_pd(n1pd, d1pd, ROUNDING_MODE);
                q2 = _mm512_add_epi64(_mm512_set1_epi64(1), _mm512_cvttpd_epu64(n1pd));

                q = _mm512_mask_sub_epi64(q, err, q, q2);
                r = _mm512_mask_add_epi64(r, err, r, _mm512_mullo_epi64(q2, d));
            }

            // fix q too small by a little bit
            err = _mm512_mask_cmpge_epu64_mask(msk, r, d);
            if (err)
            {
                n1pd = _mm512_cvtepu64_pd(r);

                n1pd = _mm512_div_round_pd(n1pd, d1pd, ROUNDING_MODE);
                q2 = _mm512_cvttpd_epu64(n1pd);

                q = _mm512_mask_add_epi64(q, err, q, q2);
                r = _mm512_mask_sub_epi64(r, err, r, _mm512_mullo_epi64(q2, d));
            }

            return r;
        }

        void div8xu64_avx512(uint64_t* out, uint64_t* rem, uint64_t* dividend, uint64_t* divisor) {
            __m512i zmm4 = _mm512_loadu_si512(dividend);
            __m512i zmm5 = _mm512_loadu_si512(divisor);
            __m512i zmm7 = _mm512_set1_epi64(-1LL);
            __m512d zmm3 = _mm512_set1_pd(1.0);

            __m512d zmm0 = _mm512_cvt_roundepu64_pd(zmm4, _MM_FROUND_NO_EXC);
            __m512d zmm1 = _mm512_cvt_roundepu64_pd(zmm5, _MM_FROUND_NO_EXC);
            zmm1 = _mm512_div_round_pd(zmm3, zmm1, _MM_FROUND_TO_NEG_INF | _MM_FROUND_NO_EXC);

            // --- First iteration ---
            zmm0 = _mm512_mul_round_pd(zmm0, zmm1, _MM_FROUND_TO_NEG_INF | _MM_FROUND_NO_EXC);
            __m512i zmm3i = _mm512_cvtt_roundpd_epu64(zmm0, _MM_FROUND_NO_EXC);

            __m512i zmm2 = _mm512_mullox_epi64(zmm3i, zmm5);  // first * divisor
            zmm4 = _mm512_sub_epi64(zmm4, zmm2);              // remainder after 1st iteration

            // --- Second iteration ---
            zmm0 = _mm512_cvt_roundepu64_pd(zmm4, _MM_FROUND_NO_EXC);
            zmm0 = _mm512_mul_round_pd(zmm0, zmm1, _MM_FROUND_TO_NEG_INF | _MM_FROUND_NO_EXC);
            __m512i zmm2i = _mm512_cvtt_roundpd_epu64(zmm0, _MM_FROUND_NO_EXC);

            __m512i zmm3_final = _mm512_add_epi64(zmm3i, zmm2i);  // first + second

            zmm2 = _mm512_mullox_epi64(zmm2i, zmm5);              // second * divisor
            zmm4 = _mm512_sub_epi64(zmm4, zmm2);                  // final remainder before correction

            // --- Off-by-one correction (applied to both quotient and remainder) ---
            __mmask8 k1 = _mm512_cmpge_epu64_mask(zmm4, zmm5);

            zmm3_final = _mm512_mask_sub_epi64(zmm3_final, k1, zmm3_final, zmm7); // quotient += 1
            zmm4 = _mm512_mask_sub_epi64(zmm4, k1, zmm4, zmm5); // remainder -= divisor

            _mm512_storeu_si512(out, zmm3_final);
            _mm512_storeu_si512(rem, zmm4);
        }


#if I_bits == 16
        // works for everything include I_bits==16 and -J 16
        // but, it's slower if 16 x 16 is not needed.
        u32_t get_recurrence_info_16(u32_t* res_ptr, __m512i p, __m512i r, u32_t FBsize)
        {
            __m512i zero = _mm512_set1_epi64(0);
            __m512i b = zero, c = zero, s = zero, t = zero;
            __m512i one = _mm512_set1_epi64(1);
            __m512i vA = _mm512_set1_epi64(A);
            __m512i ub2 = _mm512_slli_epi64(_mm512_set1_epi64(ub), 1);
            int offset;

            for (offset = 0; offset < 16; offset += 8)
            {
                __m512i r64, p64;

                if (offset == 0)
                {
                    __m256i tmp = _mm512_extracti32x8_epi32(r, 0);
                    r64 = _mm512_cvtepu32_epi64(tmp);
                    tmp = _mm512_extracti32x8_epi32(p, 0);
                    p64 = _mm512_cvtepu32_epi64(tmp);
                }
                else
                {
                    __m256i tmp = _mm512_extracti32x8_epi32(r, 1);
                    r64 = _mm512_cvtepu32_epi64(tmp);
                    tmp = _mm512_extracti32x8_epi32(p, 1);
                    p64 = _mm512_cvtepu32_epi64(tmp);
                }

                __mmask8 r0 = _mm512_cmpeq_epi64_mask(r64, zero);
                __mmask8 rp = _mm512_cmpge_epu64_mask(r64, p64);

                //if (r == 0) {
                //	b = 1;
                //	s = 2 * ub + 1;
                //	c = A - 3;
                //	t = 2 * ub;
                //
                //	goto done;
                //}
                b = _mm512_mask_set1_epi64(b, r0, 1);
                t = _mm512_mask_mov_epi64(t, r0, ub2);
                s = _mm512_mask_add_epi64(s, r0, ub2, one);
                c = _mm512_mask_sub_epi64(c, r0, vA, _mm512_set1_epi64(3));

                //if (r >= p) {
                //
                //    b = 1;
                //    s = 0;
                //    c = A - 1;
                //    t = 2 * ub + 1;
                //
                //    goto done;
                //}

                b = _mm512_mask_set1_epi64(b, rp, 1);
                t = _mm512_mask_add_epi64(t, rp, ub2, one);
                s = _mm512_mask_mov_epi64(s, rp, zero);
                c = _mm512_mask_sub_epi64(c, rp, vA, one);

                __mmask8 skipped = r0 | rp;
                __mmask8 m = ~skipped;

                {
                    //b = r;
                    //s = 1;
                    //c = p;
                    //t = 0;
                    b = _mm512_mask_mov_epi64(b, m, r64);
                    s = _mm512_mask_mov_epi64(s, m, one);
                    c = _mm512_mask_mov_epi64(c, m, p64);
                    t = _mm512_mask_mov_epi64(t, m, zero);

                    for (;;) {
                        __m512i k;
                        __mmask8 bA = _mm512_cmplt_epu64_mask(b, vA);

                        //if (b < A) {
                        //
                        //    k = (c - A) / b + 1;
                        //    t += k * s;
                        //    c -= k * b;
                        //    break;
                        //}

                        //k = _mm512_mask_add_epi32(k, m & bA, _mm512_div_epu32(_mm512_sub_epi32(c, vA), b), one);
                        k = _mm512_mask_add_epi64(k, m & bA,
                            div_epu64_x8(_mm512_sub_epi64(c, vA), b), one);

                        t = _mm512_mask_add_epi64(t, m & bA, t, _mm512_mullo_epi64(k, s));
                        c = _mm512_mask_sub_epi64(c, m & bA, c, _mm512_mullo_epi64(k, b));

                        m = m & (~bA);
                        if (m == 0)
                            break;

                        //k = c / b;
                        //c = c % b;
                        //t += k * s;

                        //k = _mm512_mask_div_epu32(k, m, c, b);
                        //c = _mm512_mask_rem_epu32(c, m, c, b);
                        k = div_mask_epu64_x8(k, m, c, b);
                        c = rem_mask_epu64_x8(c, m, c, b);

                        t = _mm512_mask_add_epi64(t, m, t, _mm512_mullo_epi64(k, s));

                        __mmask8 cA = _mm512_cmplt_epu64_mask(c, vA);
                        //if (c < A) {
                        //
                        //    k = (b - A) / c + 1;
                        //    s += k * t;
                        //    b -= k * c;
                        //    break;
                        //}

                        //k = _mm512_mask_add_epi32(k, m & cA, _mm512_div_epu32(_mm512_sub_epi32(b, vA), c), one);
                        k = _mm512_mask_add_epi64(k, m & cA,
                            div_epu64_x8(_mm512_sub_epi64(b, vA), c), one);

                        s = _mm512_mask_add_epi64(s, m & cA, s, _mm512_mullo_epi64(k, t));
                        b = _mm512_mask_sub_epi64(b, m & cA, b, _mm512_mullo_epi64(k, c));

                        m = m & (~cA);
                        if (m == 0)
                            break;

                        //k = b / c;
                        //b = b % c;
                        //s += k * t;

                        //k = _mm512_mask_div_epu32(k, m, b, c);
                        //b = _mm512_mask_rem_epu32(b, m, b, c);
                        k = div_mask_epu64_x8(k, m, b, c);
                        b = rem_mask_epu64_x8(b, m, b, c);

                        s = _mm512_mask_add_epi64(s, m, s, _mm512_mullo_epi64(k, t));
                    }
                }


                //{
                //    i32_t d;
                //
                //    d = t - s;
                //    s = (s <= 2 * ub ? s : 2 * ub + 2 - (s & 1));
                //    if (t > 2 * ub) {
                //        if (d < 0 || d> 2 * ub)
                //          d = 2 * ub + 2 + (s & 1) - (t & 1);
                //        t = s + d;
                //    }
                //}

                {
                    m = ~skipped;
                    __m512i d = _mm512_mask_sub_epi64(zero, m, t, s);
                    __mmask8 s_ub2 = _mm512_cmpgt_epu64_mask(s, ub2);
                    __m512i two = _mm512_set1_epi64(2);

                    s = _mm512_mask_mov_epi64(s, m & s_ub2,
                        _mm512_sub_epi64(_mm512_add_epi64(ub2, two), _mm512_and_epi64(s, one)));

                    __mmask8 t_ub2 = _mm512_cmpgt_epu64_mask(t, ub2);
                    __mmask8 d_0 = _mm512_cmplt_epi64_mask(d, zero);
                    __mmask8 d_ub2 = _mm512_cmpgt_epi64_mask(d, ub2);

                    d = _mm512_mask_sub_epi64(d, m & (d_0 | d_ub2),
                        _mm512_add_epi64(_mm512_add_epi64(ub2, two),
                            _mm512_and_epi64(s, one)), _mm512_and_epi64(t, one));

                    t = _mm512_mask_add_epi64(t, m & t_ub2, s, d);
                }

                //done:

                int i;
#if defined(__GNUC__) && !defined(__INTEL_COMPILER)
                __attribute__((aligned(64))) u64_t sm[8];
                __attribute__((aligned(64))) u64_t bm[8];
                __attribute__((aligned(64))) u64_t tm[8];
                __attribute__((aligned(64))) u64_t cm[8];
#else
                u64_t sm[8], bm[8], tm[8], cm[8];
#endif

                _mm512_storeu_si512(sm, s);
                _mm512_storeu_si512(bm, b);
                _mm512_storeu_si512(tm, t);
                _mm512_storeu_si512(cm, c);


                for (i = 0; i < 8; i++)
                {
#ifdef CONTIGUOUS_RI
                    res_ptr[i] = (sm[i] << A_bits) + bm[i];
                    res_ptr[i + FBsize] = (tm[i] << A_bits) - cm[i];
#else
                    if (((sm[i] << A_bits) + bm[i]) > (1ULL << 32))
                    {
                        printf("s too big\n");
                        exit(1);
                    }

                    if (((tm[i] << A_bits) - cm[i]) > (1ULL << 32))
                    {
                        printf("t too big\n");
                        exit(1);
                    }

                    res_ptr[2 * (offset + i) + 0] = (u32_t)((sm[i] << A_bits) + bm[i]);
                    res_ptr[2 * (offset + i) + 1] = (u32_t)((tm[i] << A_bits) - cm[i]);
#endif
                }
            }

#ifdef CONTIGUOUS_RI
            return 16;
#else

#if 0
            // check results against the good version

            int i;
            u32_t pi[16];
            u32_t ri[16];
            _mm512_storeu_si512(pi, p);
            _mm512_storeu_si512(ri, r);

            // each of the 16 inputs generates 2 continguous outputs
            for (i = 0; i < 16; i++)
            {
                // get the results we computed with vectorized code
                u32_t res1 = res_ptr[2 * i + 0];
                u32_t res2 = res_ptr[2 * i + 1];

                // compute this input the good way
                get_recurrence_info(&res_ptr[2 * i], pi[i], ri[i], FBsize);

                // compare the results
                int fail = 0;
                if (res_ptr[2 * i + 0] != res1)
                {
                    printf("fail 0: p = %u, r = %u, vec result %u, u32 result %u\n",
                        pi[i], ri[i], res1, res_ptr[2 * i + 0]);
                    fail++;
                }

                if (res_ptr[2 * i + 1] != res2)
                {
                    printf("fail 1: p = %u, r = %u, vec result %u, u32 result %u\n",
                        pi[i], ri[i], res2, res_ptr[2 * i + 1]);
                    fail++;
                }

                if (fail > 0)
                    exit(0);

            }

            printf("computed 16 inputs correctly\n");

#endif

            return 32;
#endif
        }

#else
        // works for everything except I_bits==16 and -J 16
        u32_t get_recurrence_info_16(u32_t * res_ptr, __m512i p, __m512i r, u32_t FBsize)
        {
            __m512i zero = _mm512_setzero_epi32();
            __m512i b = zero, c = zero, s = zero, t = zero;
            __m512i one = _mm512_set1_epi32(1);
            __m512i vA = _mm512_set1_epi32(A);
            __m512i ub2 = _mm512_slli_epi32(_mm512_set1_epi32(ub), 1);
            __mmask16 r0 = _mm512_cmpeq_epi32_mask(r, zero);
            __mmask16 rp = _mm512_cmpge_epu32_mask(r, p);
            __m512i mask32 = _mm512_set1_epi64(0xffffffff);

            //if (r == 0) {
            //	b = 1;
            //	s = 2 * ub + 1;
            //	c = A - 3;
            //	t = 2 * ub;
            //
            //	goto done;
            //}
            b = _mm512_mask_set1_epi32(b, r0, 1);
            t = _mm512_mask_mov_epi32(t, r0, ub2);
            s = _mm512_mask_add_epi32(s, r0, ub2, one);
            c = _mm512_mask_sub_epi32(c, r0, vA, _mm512_set1_epi32(3));

            //if (r >= p) {
            //
            //    b = 1;
            //    s = 0;
            //    c = A - 1;
            //    t = 2 * ub + 1;
            //
            //    goto done;
            //}

            b = _mm512_mask_set1_epi32(b, rp, 1);
            t = _mm512_mask_add_epi32(t, rp, ub2, one);
            s = _mm512_mask_mov_epi32(s, rp, zero);
            c = _mm512_mask_sub_epi32(c, rp, vA, one);

            __mmask16 skipped = r0 | rp;
            __mmask16 m = ~skipped;

            {
                //b = r;
                //s = 1;
                //c = p;
                //t = 0;
                b = _mm512_mask_mov_epi32(b, m, r);
                s = _mm512_mask_mov_epi32(s, m, one);
                c = _mm512_mask_mov_epi32(c, m, p);
                t = _mm512_mask_mov_epi32(t, m, zero);

                for (;;) {
                    __m512i k;
                    __mmask16 bA = _mm512_cmplt_epu32_mask(b, vA);

                    //if (b < A) {
                    //
                    //    k = (c - A) / b + 1;
                    //    t += k * s;
                    //    c -= k * b;
                    //    break;
                    //}

                    //k = _mm512_mask_add_epi32(k, m & bA, _mm512_div_epu32(_mm512_sub_epi32(c, vA), b), one);
                    k = _mm512_mask_add_epi32(k, m & bA, div_epu32_x16(_mm512_sub_epi32(c, vA), b), one);

                    t = _mm512_mask_add_epi32(t, m & bA, t, _mm512_mullo_epi32(k, s));
                    c = _mm512_mask_sub_epi32(c, m & bA, c, _mm512_mullo_epi32(k, b));

                    m = m & (~bA);
                    if (m == 0)
                        break;

                    //k = c / b;
                    //c = c % b;
                    //t += k * s;

                    //k = _mm512_mask_div_epu32(k, m, c, b);
                    //c = _mm512_mask_rem_epu32(c, m, c, b);
                    k = div_mask_epu32_x16(k, m, c, b);
                    c = rem_mask_epu32_x16(c, m, c, b);

                    t = _mm512_mask_add_epi32(t, m, t, _mm512_mullo_epi32(k, s));

                    __mmask16 cA = _mm512_cmplt_epu32_mask(c, vA);
                    //if (c < A) {
                    //
                    //    k = (b - A) / c + 1;
                    //    s += k * t;
                    //    b -= k * c;
                    //    break;
                    //}

                    //k = _mm512_mask_add_epi32(k, m & cA, _mm512_div_epu32(_mm512_sub_epi32(b, vA), c), one);
                    k = _mm512_mask_add_epi32(k, m & cA, div_epu32_x16(_mm512_sub_epi32(b, vA), c), one);

                    s = _mm512_mask_add_epi32(s, m & cA, s, _mm512_mullo_epi32(k, t));
                    b = _mm512_mask_sub_epi32(b, m & cA, b, _mm512_mullo_epi32(k, c));

                    m = m & (~cA);
                    if (m == 0)
                        break;

                    //k = b / c;
                    //b = b % c;
                    //s += k * t;

                    //k = _mm512_mask_div_epu32(k, m, b, c);
                    //b = _mm512_mask_rem_epu32(b, m, b, c);
                    k = div_mask_epu32_x16(k, m, b, c);
                    b = rem_mask_epu32_x16(b, m, b, c);

                    s = _mm512_mask_add_epi32(s, m, s, _mm512_mullo_epi32(k, t));
                }
            }


            //{
            //    i32_t d;
            //
            //    d = t - s;
            //    s = (s <= 2 * ub ? s : 2 * ub + 2 - (s & 1));
            //    if (t > 2 * ub) {
            //        if (d < 0 || d> 2 * ub)
            //          d = 2 * ub + 2 + (s & 1) - (t & 1);
            //        t = s + d;
            //    }
            //}

            {
                m = ~skipped;
                __m512i d = _mm512_mask_sub_epi32(zero, m, t, s);
                __mmask16 s_ub2 = _mm512_cmpgt_epu32_mask(s, ub2);
                __m512i two = _mm512_set1_epi32(2);

                s = _mm512_mask_mov_epi32(s, m & s_ub2,
                    _mm512_sub_epi32(_mm512_add_epi32(ub2, two), _mm512_and_epi32(s, one)));

                __mmask16 t_ub2 = _mm512_cmpgt_epu32_mask(t, ub2);
                __mmask16 d_0 = _mm512_cmplt_epi32_mask(d, zero);
                __mmask16 d_ub2 = _mm512_cmpgt_epi32_mask(d, ub2);

                d = _mm512_mask_sub_epi32(d, m & (d_0 | d_ub2),
                    _mm512_add_epi32(_mm512_add_epi32(ub2, two), _mm512_and_epi32(s, one)), _mm512_and_epi32(t, one));

                t = _mm512_mask_add_epi32(t, m & t_ub2, s, d);
            }

            //done:

            int i;
#if defined(__GNUC__) && !defined(__INTEL_COMPILER)
            __attribute__((aligned(64))) u32_t sm[16];
            __attribute__((aligned(64))) u32_t bm[16];
            __attribute__((aligned(64))) u32_t tm[16];
            __attribute__((aligned(64))) u32_t cm[16];
#else
            u32_t sm[16], bm[16], tm[16], cm[16];
#endif

            _mm512_storeu_si512(sm, s);
            _mm512_storeu_si512(bm, b);
            _mm512_storeu_si512(tm, t);
            _mm512_storeu_si512(cm, c);


            for (i = 0; i < 16; i++)
            {
#ifdef CONTIGUOUS_RI
                res_ptr[i] = (sm[i] << A_bits) + bm[i];
                res_ptr[i + FBsize] = (tm[i] << A_bits) - cm[i];
#else
                res_ptr[2 * i + 0] = (sm[i] << A_bits) + bm[i];
                res_ptr[2 * i + 1] = (tm[i] << A_bits) - cm[i];
#endif
            }

#ifdef CONTIGUOUS_RI
            return 16;
#else
            return 32;
#endif
        }

#endif


#endif

#if !defined(LASIEVE_X86_ASM) && !defined(CONTIGUOUS_RI)
/* Without x86 assembly (arm64): get_recurrence_info for SETUP_LANES primes
   at once, with exactly its arithmetic and results.  The partial Euclid is
   run in lockstep for all of them: a chain of dependent divisions with an
   unpredictable end, so several side by side overlap the divisions and
   share the mispredicted loop exits. */
#if I_bits == 16
typedef u64_t rec_t;
typedef i64_t rec_d;
#else
typedef u32_t rec_t;
typedef i32_t rec_d;
#endif

static inline void rec_finish(u32_t* res_ptr, rec_t b, rec_t s, rec_t c, rec_t t)
{
    rec_d d;

    d = t - s;
    s = (s <= 2 * ub ? s : 2 * ub + 2 - (s & 1));
    if (t > 2 * ub) {
        if (d < 0 || d > 2 * ub)
            d = 2 * ub + 2 + (s & 1) - (t & 1);
        t = s + d;
    }
#if I_bits == 16
    if (((s << A_bits) + b) > (1ULL << 32)) {
        printf("s too big\b");
        exit(1);
    }
    if (((t << A_bits) - c) > (1ULL << 32)) {
        printf("t too big\b");
        exit(1);
    }
#endif
    res_ptr[0] = (u32_t)((s << A_bits) + b);
    res_ptr[1] = (u32_t)((t << A_bits) - c);
}

/* res_ptr[2*l..2*l+1] for (p[l], r[l]); returns 2*SETUP_LANES */
u32_t get_recurrence_info_n(u32_t* res_ptr, const u32_t* p, const u32_t* r, u32_t FBsize)
{
    enum { L = SETUP_LANES };
    rec_t b[L], s[L], c[L], t[L];
    int done[L], l, all;

    for (l = 0; l < L; l++)
        if (r[l] == 0 || r[l] >= p[l]) {
            for (l = 0; l < L; l++)
                get_recurrence_info(res_ptr + 2 * l, p[l], r[l], FBsize);
            return 2 * L;
        }
    for (l = 0; l < L; l++) {
        b[l] = r[l]; s[l] = 1; c[l] = p[l]; t[l] = 0; done[l] = 0;
    }
    for (;;) {
        all = 1;
        for (l = 0; l < L; l++) {
            rec_t fin = b[l] < A, k = (c[l] - A * fin) / b[l] + fin;
            if (!done[l]) { c[l] -= k * b[l]; t[l] += k * s[l]; done[l] = fin; }
            all &= done[l];
        }
        if (all)
            break;
        all = 1;
        for (l = 0; l < L; l++) {
            rec_t fin = c[l] < A, k = (b[l] - A * fin) / c[l] + fin;
            if (!done[l]) { b[l] -= k * c[l]; s[l] += k * t[l]; done[l] = fin; }
            all &= done[l];
        }
        if (all)
            break;
    }
    for (l = 0; l < L; l++)
        rec_finish(res_ptr + 2 * l, b[l], s[l], c[l], t[l]);
    return 2 * L;
}

#endif
