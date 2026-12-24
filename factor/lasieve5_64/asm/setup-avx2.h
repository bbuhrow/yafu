/* setup-avx2.h: the lattice setup of lasieve_setup (lasieve-prepn.c) and
   get_recurrence_info (recurrence6.c) for several factor-base primes at
   once with AVX2 (the x86-64-v3 flavour; needs FMA as well, which that
   level includes).

   Layout.  A __m256i holds four primes, one per 64-bit lane.  A value is
   either "clean", a non-negative integer below 2^32 in the low dword with
   the high dword zero, or a full signed 64-bit integer, as each function
   says.  Four such vectors (SETUP_AVX2_NV) are run in lockstep, so that
   the dependent chains of the Euclidean loops overlap and the mispredicted
   loop exits are shared.

   Arithmetic.  There is no 64-bit multiply, no unsigned compare and no
   integer division in AVX2, so every quotient is estimated in double
   precision and the remainder is then computed exactly with the 32x32 ->
   64-bit integer multiplies and corrected by at most one step.  The
   estimates are good enough for that:
   - floor(r0/r1) for integers 0 < r1 <= r0 < 2^31 is exact: a correctly
     rounded quotient can cross an integer only if r0/r1 is within half an
     ulp of it, and the distance of r0/r1 from an integer other than itself
     is at least 1/r1 > 2^-31, far more than half an ulp of a number below
     2^31 (2^-23);
   - the quotient of v = r*b - a by p, computed as a fused multiply-add
     times a rounded 1/p, is within 3*2^-53 relative error of v/p, i.e.
     within 2^-21 absolutely when |v/p| < 2^31, so its floor is off by at
     most one and the remainder lands in (-p, 2p);
   - the quotient of the product of two residues by p, from the rounded
     product times the rounded 1/p, is within the same bound.
   Integers are moved between the two domains without conversion
   instructions: or-ing a clean value into the bit pattern of 1.5*2^52
   gives 1.5*2^52 + x as a double, and adding 1.5*2^52 to a double in
   [-2^51, 2^51) leaves the integer part, two's complement, in the low 32
   bits of the mantissa, so the low dword of the result is the integer mod
   2^32 (the high dword is then garbage, which the 32x32 multiplies, which
   read only the low dwords, ignore).

   Every result is identical to the scalar code's; make SETUP_AVX2=selftest
   checks that at run time, lane by lane. */
#ifndef SETUP_AVX2_H
#define SETUP_AVX2_H

#include "../x86-intrin-compat.h"

#ifndef SETUP_AVX2_NV
#define SETUP_AVX2_NV 4                       /* vectors per batch */
#endif
#define SETUP_AVX2_LANES (4 * SETUP_AVX2_NV)  /* primes per batch */

#define S4_MAGIC 0x1.8p52

static inline __m256i s4_zero(void) { return _mm256_setzero_si256(); }
static inline __m256i s4_one(void) { return _mm256_set1_epi64x(1); }
static inline __m256i s4_lo32(void) { return _mm256_set1_epi64x(0xffffffff); }

/* four u32 from memory, one per lane (clean) */
static inline __m256i s4_load(const u32_t* p)
{
	return _mm256_cvtepu32_epi64(_mm_loadu_si128((const __m128i*)p));
}

/* clean x -> (double)x */
static inline __m256d s4_to_pd(__m256i x)
{
	const __m256d magic = _mm256_set1_pd(S4_MAGIC);
	return _mm256_sub_pd(_mm256_castsi256_pd(_mm256_or_si256(x, _mm256_castpd_si256(magic))), magic);
}

/* floor(y) mod 2^32 in the low dwords, for y in [-2^51, 2^51); high dwords garbage */
static inline __m256i s4_floor_lo(__m256d y)
{
	const __m256d magic = _mm256_set1_pd(S4_MAGIC);
	return _mm256_castpd_si256(_mm256_add_pd(_mm256_floor_pd(y), magic));
}

/* the low dwords of q as a clean value */
static inline __m256i s4_clean(__m256i q)
{
	return _mm256_and_si256(q, s4_lo32());
}

/* lanes where the signed 64-bit a > b */
static inline __m256i s4_gt(__m256i a, __m256i b) { return _mm256_cmpgt_epi64(a, b); }

/* a where mask is clear, b where it is set (mask lane-wide) */
static inline __m256i s4_sel(__m256i a, __m256i b, __m256i mask)
{
	return _mm256_blendv_epi8(a, b, mask);
}

static inline int s4_none(__m256i mask) { return _mm256_testz_si256(mask, mask); }

/* v mod p for the signed 64-bit v = r*b - a, with r, b clean, b < 2^31, |a|
   < 2^31 given as a signed 64-bit broadcast and its double, and p > max(b,
   |a|) clean with pinv = (double)1/p: then -1 < v/p < p + 1 < 2^31 and the
   estimated quotient fits a signed dword.  Result clean, in [0, p). */
static inline __m256i s4_lin_mod(__m256i r, __m256d rd, __m256i b, __m256d bd,
	__m256i a, __m256d ad, __m256i p, __m256i pm1, __m256d pinv)
{
	__m256d vd = _mm256_fmsub_pd(rd, bd, ad);                        /* r*b - a, one rounding */
	__m256i q = s4_floor_lo(_mm256_mul_pd(vd, pinv));               /* floor(v/p) + {-1,0,1} */
	__m256i v = _mm256_sub_epi64(_mm256_mul_epu32(r, b), a);        /* exact */
	__m256i rem = _mm256_sub_epi64(v, _mm256_mul_epi32(q, p));      /* in (-p, 2p) */
	rem = _mm256_add_epi64(rem, _mm256_and_si256(s4_gt(s4_zero(), rem), p));
	rem = _mm256_sub_epi64(rem, _mm256_and_si256(s4_gt(rem, pm1), p));
	return rem;
}

/* x*y mod p for clean x, y < p < 2^31; result clean */
static inline __m256i s4_mul_mod(__m256i x, __m256i y, __m256i p, __m256i pm1, __m256d pinv)
{
	__m256d prod = _mm256_mul_pd(s4_to_pd(x), s4_to_pd(y));
	__m256i q = s4_floor_lo(_mm256_mul_pd(prod, pinv));             /* >= 0, off by at most one */
	__m256i rem = _mm256_sub_epi64(_mm256_mul_epu32(x, y), _mm256_mul_epu32(q, p));
	rem = _mm256_add_epi64(rem, _mm256_and_si256(s4_gt(s4_zero(), rem), p));
	rem = _mm256_sub_epi64(rem, _mm256_and_si256(s4_gt(rem, pm1), p));
	return rem;
}

/* 1/d mod p by the extended Euclidean algorithm for SETUP_AVX2_NV vectors
   in lockstep.  Lanes where act is clear are left alone (their inv is
   undefined); in the others 0 < d < p must hold.  The remainders (r0, r1)
   and the magnitudes of the cofactors (t0, t1) are stepped until r1 <= 1;
   the cofactors alternate in sign, so the inverse is t1 or p - t1 by the
   parity of the number of steps.  r1 == 0 then means gcd(d, p) > 1: that
   lane is reported in *bad and the caller falls back to the scalar code
   (which complains). */
static inline void s4_inv_n(const __m256i* d, const __m256i* p, const __m256i* act_in,
	__m256i* inv, __m256i* bad)
{
	__m256i r0[SETUP_AVX2_NV], r1[SETUP_AVX2_NV], t0[SETUP_AVX2_NV], t1[SETUP_AVX2_NV];
	__m256i par[SETUP_AVX2_NV], act[SETUP_AVX2_NV];
	__m256i one = s4_one(), zero = s4_zero();
	int v;

#pragma GCC unroll 8
	for (v = 0; v < SETUP_AVX2_NV; v++) {
		r0[v] = p[v]; r1[v] = d[v]; t0[v] = zero; t1[v] = one; par[v] = zero;
		act[v] = _mm256_and_si256(act_in[v], s4_gt(r1[v], one));
	}
	for (;;) {
		__m256i any = zero;
#pragma GCC unroll 8
		for (v = 0; v < SETUP_AVX2_NV; v++) {
			__m256i q, r2, t2;
			q = s4_floor_lo(_mm256_div_pd(s4_to_pd(r0[v]), s4_to_pd(r1[v])));
			r2 = _mm256_sub_epi64(r0[v], _mm256_mul_epu32(q, r1[v]));
			t2 = _mm256_add_epi64(t0[v], _mm256_mul_epu32(q, t1[v]));
			r0[v] = s4_sel(r0[v], r1[v], act[v]);
			r1[v] = s4_sel(r1[v], r2, act[v]);
			t0[v] = s4_sel(t0[v], t1[v], act[v]);
			t1[v] = s4_sel(t1[v], t2, act[v]);
			par[v] = _mm256_xor_si256(par[v], act[v]);
			act[v] = _mm256_and_si256(act[v], s4_gt(r1[v], one));
			any = _mm256_or_si256(any, act[v]);
		}
		if (s4_none(any))
			break;
	}
#pragma GCC unroll 8
	for (v = 0; v < SETUP_AVX2_NV; v++) {
		/* even number of steps: t1; odd: p - t1 */
		inv[v] = s4_sel(t1[v], _mm256_sub_epi64(p[v], t1[v]), par[v]);
		bad[v] = _mm256_and_si256(act_in[v], _mm256_cmpeq_epi64(r1[v], zero));
	}
}

/* The reduction loop of get_recurrence_info (see ri_reduce_c in
   recurrence6.c) for SETUP_AVX2_NV vectors in lockstep: Euclid on (r, p)
   with cofactors, stopped as soon as b or c drops below A, then one
   partial step.  Lanes where act is clear are left alone (b, s, c, t
   undefined); in the others 0 < r < p.  A is clean. */
static inline void s4_ri_reduce_n(const __m256i* p, const __m256i* r, const __m256i* act_in,
	__m256i A, __m256i* b, __m256i* s, __m256i* c, __m256i* t)
{
	__m256i act[SETUP_AVX2_NV];
	__m256i one = s4_one(), zero = s4_zero();
	int v;

#pragma GCC unroll 8
	for (v = 0; v < SETUP_AVX2_NV; v++) {
		b[v] = r[v]; s[v] = one; c[v] = p[v]; t[v] = zero; act[v] = act_in[v];
	}
	for (;;) {
		__m256i any = zero;
		/* c -= k*b, t += k*s with k = c/b, or k = (c-A)/b + 1 if b < A (last step) */
#pragma GCC unroll 8
		for (v = 0; v < SETUP_AVX2_NV; v++) {
			__m256i fin = s4_gt(A, b[v]);
			__m256i num = _mm256_sub_epi64(c[v], _mm256_and_si256(fin, A));
			__m256i k = s4_floor_lo(_mm256_div_pd(s4_to_pd(num), s4_to_pd(b[v])));
			k = _mm256_add_epi64(k, _mm256_and_si256(fin, one));    /* k < 2^31: no carry out of the low dword */
			c[v] = s4_sel(c[v], _mm256_sub_epi64(c[v], _mm256_mul_epu32(k, b[v])), act[v]);
			t[v] = s4_sel(t[v], _mm256_add_epi64(t[v], _mm256_mul_epu32(k, s[v])), act[v]);
			act[v] = _mm256_andnot_si256(fin, act[v]);
			any = _mm256_or_si256(any, act[v]);
		}
		if (s4_none(any))
			break;
		any = zero;
		/* b -= k*c, s += k*t with k = b/c, or k = (b-A)/c + 1 if c < A */
#pragma GCC unroll 8
		for (v = 0; v < SETUP_AVX2_NV; v++) {
			__m256i fin = s4_gt(A, c[v]);
			__m256i num = _mm256_sub_epi64(b[v], _mm256_and_si256(fin, A));
			__m256i k = s4_floor_lo(_mm256_div_pd(s4_to_pd(num), s4_to_pd(c[v])));
			k = _mm256_add_epi64(k, _mm256_and_si256(fin, one));
			b[v] = s4_sel(b[v], _mm256_sub_epi64(b[v], _mm256_mul_epu32(k, c[v])), act[v]);
			s[v] = s4_sel(s[v], _mm256_add_epi64(s[v], _mm256_mul_epu32(k, t[v])), act[v]);
			act[v] = _mm256_andnot_si256(fin, act[v]);
			any = _mm256_or_si256(any, act[v]);
		}
		if (s4_none(any))
			break;
	}
}

#endif
