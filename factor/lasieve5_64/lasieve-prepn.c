/* lasieve-prepn.c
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




/*4:*/
#line 19 "lasieve-prepn.w"

#include <sys/types.h> 
#include <math.h> 
#include <stdlib.h>
#include "asm/siever-config.h"
#include "recurrence6.h"
#include "asm/32bit.h"
#include <stdint.h>
#include <stdio.h>
#include "if.h"
#include "x86-intrin-compat.h"
#include "avx512_aux.h"

#include <fenv.h>

/* --- Montgomery root transform for the scalar path ------------------------
   For an odd factor-base prime p < 2^31 with affine root r, the sieve root
   is x = (r*b1 - a1) / (a0 - r*b0) mod p.  The classical code below does this
   with mull+divl multiplications and the trial-subtraction Euclid of
   asm_modinv32.  This version follows cado-nfs's las (las-arith.hpp,
   las-fbroot-qlattice.hpp): with invp = -1/p mod 2^32 from four Newton
   steps, the numerator and denominator are reduced by signed REDC (they
   are < 2^32 p in magnitude since |a|, |b| < 2^31 and r < p), the inverse
   is a binary extended gcd whose cofactors are never reduced mod p and
   are divided by the accumulated power of 2 once at the end, and the
   quotient is one more REDC.  The 2^32 factors cancel.  Measured on a
   Xeon Gold 6230 against the classical code: 154 against 206 ns per
   prime for the whole root transform (OPTIMIZATION_PLAN.md item 2).
   Results are identical to the classical code.  Build with
   -DLASIEVE_SETUP_NO_REDC (make SETUP_REDC=0) to use the old path. */
#ifndef LASIEVE_SETUP_NO_REDC
#define SETUP_REDC_OK(p) (((p) & 1) && (p) < 0x80000000u)

static inline u32_t setup_invp(u32_t p)     /* -1/p mod 2^32, p odd */
{
	u32_t r = (3 * p) ^ 2;
	r *= 2 - r * p; r *= 2 - r * p; r *= 2 - r * p; r *= 2 - r * p;
	return (u32_t)0 - r;
}

static inline u32_t setup_redc(u64_t x, u32_t p, u32_t invp)   /* x < 2^32 p: x/2^32 mod p */
{
	u32_t t = (u32_t)x * invp;
	u32_t u = (u32_t)((x + (u64_t)t * p) >> 32);   /* < 2p; no carry since p < 2^31 */
	return u >= p ? u - p : u;
}

static inline u32_t setup_redc_signed(i64_t x, u32_t p, u32_t invp)   /* |x| < 2^32 p */
{
	u64_t xu = x >= 0 ? (u64_t)x : (u64_t)x + ((u64_t)p << 32);
	return setup_redc(xu, p, invp);
}

/* 2^32/a mod p for 0 < a < p, p odd: binary extended gcd with unreduced
   cofactors (las invmod_redc_32).  u/2^t is the inverse when the loop ends;
   the final division by 2^(t-32) is one partial REDC. */
static inline u32_t setup_inv_redc(u32_t a, u32_t p, u32_t invp)
{
	u32_t b = p, u = 1, v = 0, lsh = __builtin_ctz(a), t = lsh;

	a >>= lsh;
	for (;;) {
		u32_t diff1 = b - a, diff2, v2;
		if (diff1 == 0) break;
		lsh = __builtin_ctz(diff1); diff1 >>= lsh;
		v2 = v << lsh; diff2 = (a - b) >> lsh;
		v += u; u <<= lsh; t += lsh;
#if defined(__x86_64__) && defined(__GNUC__)
		/* gcc turns the C version into a branch, which mispredicts half
		   the time; the cmov form is what las uses. */
		__asm__("cmp %[b], %[a]\n\t"
			"cmovb %[diff1], %[b]\n\t"
			"cmovnb %[diff2], %[a]\n\t"
			"cmovnb %[v], %[u]\n\t"
			"cmovnb %[v2], %[v]"
			: [a] "+r"(a), [b] "+r"(b), [u] "+r"(u), [v] "+r"(v)
			: [diff1] "rm"(diff1), [diff2] "rm"(diff2), [v2] "rm"(v2) : "cc");
#else
		if (a < b) b = diff1; else { a = diff2; u = v; v = v2; }
#endif
	}
	if (a != 1)
		Schlendrian("modular inversion mod %u failed\n", p);
	if (t >= 32) {
		u32_t sh = t - 32, tt = (u * invp) & ((1u << sh) - 1);
		u = (u32_t)((u + (u64_t)tt * p) >> sh);
	} else {
		while (t++ < 32) { u32_t w = u + u; u = (w >= p || w < u) ? w - p : w; }
	}
	return u;
}

/* the sieve root for prime p, affine root r (r != p), lattice (a0,a1,b0,b1);
   p when the denominator vanishes, as the classical code */
static inline u32_t setup_root_redc(u32_t p, u32_t r, i32_t a0, i32_t a1, i32_t b0, i32_t b1)
{
	u32_t invp = setup_invp(p);
	i64_t num = (i64_t)r * b1 - a1, den = (i64_t)a0 - (i64_t)r * b0;
	u32_t d = setup_redc_signed(den, p, invp), x;
	if (d == 0) x = p;
	else x = setup_redc((u64_t)setup_inv_redc(d, p, invp) * setup_redc_signed(num, p, invp), p, invp);
#ifdef SETUP_REDC_SELFTEST
	/* make SETUP_REDC=selftest: recompute x the classical way and abort on
	   any difference; count the calls so the stderr log shows the path
	   is taken.  Needs modulo32 == p, which the callers guarantee. */
	{
		static u64_t calls = 0;
		u32_t y, A0, A1, B0, B1;
		A0 = (u32_t)((a0 >= 0 ? a0 : -(i64_t)a0) % p); if (a0 < 0 && A0) A0 = p - A0;
		A1 = (u32_t)((a1 >= 0 ? a1 : -(i64_t)a1) % p); if (a1 < 0 && A1) A1 = p - A1;
		B0 = (u32_t)b0 % p; B1 = (u32_t)b1 % p;
		y = modsub32(A0, modmul32(r, B0));
		if (y != 0) y = modmul32(asm_modinv32(y), modsub32(modmul32(r, B1), A1)); else y = p;
		if (x != y)
			Schlendrian("setup_root_redc: p=%u r=%u a0=%d a1=%d b0=%d b1=%d: %u vs classical %u\n",
				p, r, a0, a1, b0, b1, x, y);
		if (++calls % 50000000 == 0) fprintf(stderr, "setup_root_redc: %llu calls, all agree\n", (unsigned long long)calls);
	}
#endif
	return x;
}
#else
#define SETUP_REDC_OK(p) 0
#define setup_root_redc(p, r, a0, a1, b0, b1) 0
#endif
#if defined(AVX2_LASIEVE_SETUP) && defined(AVX512_LASIEVE_SETUP)
#error "AVX2_LASIEVE_SETUP and AVX512_LASIEVE_SETUP are exclusive; the AVX-512 one would win silently"
#endif
#ifdef AVX2_LASIEVE_SETUP
#include "asm/setup-avx2.h"

/* The scalar root transform of the blocks below, for any p: what the
   vector batch falls back to and is checked against. */
static u32_t setup_root_scalar(u32_t p, u32_t r, i32_t a0, i32_t a1, i32_t b0, i32_t b1)
{
	u32_t x, A0, A1, B0, B1;

	modulo32 = p;
	if (SETUP_REDC_OK(p) && r != p)
		return setup_root_redc(p, r, a0, a1, b0, b1);
	B0 = (u32_t)b0 % p; B1 = (u32_t)b1 % p;
	if (r == p) {
		x = B0;
		if (x == 0) return p;
		x = modmul32(modinv32(x), B1);
		return x > 0 ? p - x : x;
	}
	A0 = (u32_t)(a0 >= 0 ? (i64_t)a0 : -(i64_t)a0) % p; if (a0 < 0 && A0) A0 = p - A0;
	A1 = (u32_t)(a1 >= 0 ? (i64_t)a1 : -(i64_t)a1) % p; if (a1 < 0 && A1) A1 = p - A1;
	x = modsub32(A0, modmul32(r, B0));
	if (x == 0) return p;
	return modmul32(asm_modinv32(x), modsub32(modmul32(r, B1), A1));
}

/* x mod p for the clean broadcast x < 2^31 (xd its double): the quotient
   estimate x*(1/p) is within 2^-21 of x/p, so the remainder lands in (-p,
   2p) and one correction each way makes it exact. */
static inline __m256i setup_avx2_red(__m256i x, __m256d xd, __m256i p, __m256i pm1, __m256d pinv)
{
	__m256i q = s4_floor_lo(_mm256_mul_pd(xd, pinv));
	__m256i rem = _mm256_sub_epi64(x, _mm256_mul_epu32(q, p));
	rem = _mm256_add_epi64(rem, _mm256_and_si256(s4_gt(s4_zero(), rem), p));
	rem = _mm256_sub_epi64(rem, _mm256_and_si256(s4_gt(rem, pm1), p));
	return rem;
}

/* -x mod p for the clean x < p */
static inline __m256i setup_avx2_neg(__m256i x, __m256i p)
{
	return _mm256_andnot_si256(_mm256_cmpeq_epi64(x, s4_zero()), _mm256_sub_epi64(p, x));
}

/* The root transform and get_recurrence_info for SETUP_AVX2_LANES
   consecutive factor-base primes below 2^31 (the caller checks), with the
   scalar code's results (asm/setup-avx2.h says why): x = (r*b1 - a1) /
   (a0 - r*b0) mod p, or p when the denominator vanishes.  The lattice
   coordinates are first reduced mod p (so the primes may be below them);
   a projective root r == p, and a prime not coprime to its denominator,
   are done by the scalar code and merged in.  Returns the advance of
   ri_ptr. */
static u32_t lasieve_setup_avx2_batch(const u32_t* FB, const u32_t* proots,
	i32_t a0, i32_t a1, i32_t b0, i32_t b1, u32_t* ri_ptr, u32_t FBsize)
{
	enum { NV = SETUP_AVX2_NV, L = SETUP_AVX2_LANES };
	__m256i p[NV], pm1[NV], den[NV], num[NV], act[NV], inv[NV], bad[NV], zd[NV], fix[NV];
	__m256d pinv[NV];
	__m256i zero = s4_zero(), allset = _mm256_set1_epi64x(-1);
	u32_t absa0 = (u32_t)(a0 >= 0 ? (i64_t)a0 : -(i64_t)a0);
	u32_t absa1 = (u32_t)(a1 >= 0 ? (i64_t)a1 : -(i64_t)a1);
	__m256i a0v = _mm256_set1_epi64x(absa0), a1v = _mm256_set1_epi64x(absa1);
	__m256i b0v = _mm256_set1_epi64x((u32_t)b0), b1v = _mm256_set1_epi64x((u32_t)b1);
	__m256d a0d = _mm256_set1_pd(absa0), a1d = _mm256_set1_pd(absa1);
	__m256d b0d = _mm256_set1_pd(b0), b1d = _mm256_set1_pd(b1), ones = _mm256_set1_pd(1.0);
	__m256i idx = _mm256_setr_epi32(0, 2, 4, 6, 0, 2, 4, 6);
	u32_t xm[L], fixm = 0;
	int v, l;

#pragma GCC unroll 8
	for (v = 0; v < NV; v++) {
		__m256i r = s4_load(proots + 4 * v), w, A0, A1, B0, B1;
		__m256d rd = s4_to_pd(r);
		p[v] = s4_load(FB + 4 * v);
		pm1[v] = _mm256_sub_epi64(p[v], s4_one());
		pinv[v] = _mm256_div_pd(ones, s4_to_pd(p[v]));
		/* the lattice coordinates mod p */
		A0 = setup_avx2_red(a0v, a0d, p[v], pm1[v], pinv[v]);
		A1 = setup_avx2_red(a1v, a1d, p[v], pm1[v], pinv[v]);
		B0 = setup_avx2_red(b0v, b0d, p[v], pm1[v], pinv[v]);
		B1 = setup_avx2_red(b1v, b1d, p[v], pm1[v], pinv[v]);
		if (a0 < 0) A0 = setup_avx2_neg(A0, p[v]);
		if (a1 < 0) A1 = setup_avx2_neg(A1, p[v]);
		w = s4_lin_mod(r, rd, B0, s4_to_pd(B0), A0, s4_to_pd(A0), p[v], pm1[v], pinv[v]);  /* (r*b0 - a0) mod p */
		zd[v] = _mm256_cmpeq_epi64(w, zero);
		den[v] = _mm256_andnot_si256(zd[v], _mm256_sub_epi64(p[v], w));                   /* (a0 - r*b0) mod p */
		num[v] = s4_lin_mod(r, rd, B1, s4_to_pd(B1), A1, s4_to_pd(A1), p[v], pm1[v], pinv[v]);  /* (r*b1 - a1) mod p */
		fix[v] = _mm256_cmpeq_epi64(r, p[v]);                                             /* projective root */
		act[v] = _mm256_andnot_si256(_mm256_or_si256(zd[v], fix[v]), allset);
	}
	s4_inv_n(den, p, act, inv, bad);
#pragma GCC unroll 8
	for (v = 0; v < NV; v++) {
		__m256i x = s4_mul_mod(num[v], inv[v], p[v], pm1[v], pinv[v]);
		x = s4_sel(x, p[v], zd[v]);
		_mm_storeu_si128((__m128i*)(xm + 4 * v), _mm256_castsi256_si128(_mm256_permutevar8x32_epi32(x, idx)));
		fixm |= (u32_t)_mm256_movemask_pd(_mm256_castsi256_pd(_mm256_or_si256(fix[v], bad[v]))) << (4 * v);
	}
	for (l = 0; fixm != 0; l++, fixm >>= 1)
		if (fixm & 1)
			xm[l] = setup_root_scalar(FB[l], proots[l], a0, a1, b0, b1);
#ifdef AVX2_SETUP_SELFTEST
	/* make SETUP_AVX2=selftest: every root against the scalar code; the
	   stderr log counts the batches so that it shows the path is taken */
	{
		static u64_t calls = 0;
		for (l = 0; l < L; l++) {
			u32_t y = setup_root_scalar(FB[l], proots[l], a0, a1, b0, b1);
			if (xm[l] != y)
				Schlendrian("lasieve_setup_avx2: p=%u r=%u a0=%d a1=%d b0=%d b1=%d: %u vs scalar %u\n",
					FB[l], proots[l], a0, a1, b0, b1, xm[l], y);
		}
		if (++calls % 1000000 == 0) fprintf(stderr, "lasieve_setup_avx2: %llu batches, all agree\n", (unsigned long long)calls);
	}
#endif
	return get_recurrence_info_avx2(ri_ptr, FB, xm, FBsize);
}
#endif

#pragma STDC FENV_ACCESS ON

#ifdef _MSC_VER
// so that I can read the code in MSVC without it being grayed out.
// It will not build in Visual studio.
#define AVX512_LASIEVE_SETUP
#endif

#ifdef AVX512_LASIEVE_SETUP

#if defined(INTEL_COMPILER) || defined(INTEL_LLVM_COMPILER)
#define ROUNDING_MODE (_MM_FROUND_TO_ZERO | _MM_FROUND_NO_EXC)
#else
#define ROUNDING_MODE _MM_FROUND_CUR_DIRECTION
#endif

__m512i rem_epu32_x16(__m512i n, __m512i d)
{
	// DANGER: I haven't proven this works for every possible input.
	__m512 d1ps = _mm512_cvtepu32_ps(d);
	__m512 n1ps = _mm512_cvtepu32_ps(n);
	__m512i q2, q, r;

	//n1ps = _mm512_div_ps(n1ps, d1ps);
	//q = _mm512_cvt_roundps_epu32(n1ps, (_MM_FROUND_TO_ZERO | _MM_FROUND_NO_EXC));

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
		n1ps = _mm512_cvtepu32_ps(_mm512_sub_epi32(_mm512_set1_epi32(0), r));
		
		//n1ps = _mm512_div_ps(n1ps, d1ps);
		//q2 = _mm512_add_epi32(_mm512_set1_epi32(1), tmp_cvtround_ps_epu32(n1ps,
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
		//q2 = tmp_cvtround_ps_epu32(n1ps,
		//    (_MM_FROUND_TO_ZERO | _MM_FROUND_NO_EXC));
		n1ps = _mm512_div_round_ps(n1ps, d1ps, ROUNDING_MODE);
		q2 = _mm512_cvttps_epu32(n1ps);

		q = _mm512_mask_add_epi32(q, err, q, q2);
		r = _mm512_mask_sub_epi32(r, err, r, _mm512_mullo_epi32(q2, d));
	}

	return r;
}

__m512i rem_epu64_x8(__m512i n, __m512i d)
{
	// DANGER: I haven't proven this works for every possible input.
	__m512d d1pd = _mm512_cvtepu64_pd(d);
	__m512d n1pd = _mm512_cvtepu64_pd(n);
	__m512i q, q2, r;

	//n1pd = _mm512_div_pd(n1pd, d1pd);
	//q = _mm512_cvt_roundpd_epu64(n1pd, (_MM_FROUND_TO_ZERO | _MM_FROUND_NO_EXC));
	
	n1pd = _mm512_div_round_pd(n1pd, d1pd, ROUNDING_MODE);
	q = _mm512_cvttpd_epu64(n1pd);
	
	__m512i qd = _mm512_mullo_epi64(q, d);
	r = _mm512_sub_epi64(n, qd);

	// fix q too big by a little, with special check for
	// numerators close to 2^64 and denominators close to 1
	// DANGER: the special check is unused for 64-bits, only for 32-bits.
	// This routine is only used in modmul32 and input numerators
	// shouldn't get that large in normal cases.  The factor base
	// would need to be close to 2^32...
	__mmask8 err = _mm512_cmpgt_epu64_mask(r, n); // |
		//(_mm512_cmpgt_epu64_mask(r, d) & _mm512_cmplt_epu64_mask(
		//	_mm512_sub_epi64(_mm512_set1_epi64(0), r), _mm512_set1_epi64(1024)));
	if (err)
	{
		n1pd = _mm512_cvtepu64_pd(_mm512_sub_epi64(_mm512_set1_epi64(0), r));
		
		//n1pd = _mm512_div_pd(n1pd, d1pd);
		//q2 = _mm512_add_epi64(_mm512_set1_epi64(1), _mm512_cvt_roundpd_epu64(n1pd,
		//	(_MM_FROUND_TO_ZERO | _MM_FROUND_NO_EXC)));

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
		
		//n1pd = _mm512_div_pd(n1pd, d1pd);
		//q2 = _mm512_cvt_roundpd_epu64(n1pd,
		//	(_MM_FROUND_TO_ZERO | _MM_FROUND_NO_EXC));

		n1pd = _mm512_div_round_pd(n1pd, d1pd, ROUNDING_MODE);
		q2 = _mm512_cvttpd_epu64(n1pd);

		q = _mm512_mask_add_epi64(q, err, q, q2);
		r = _mm512_mask_sub_epi64(r, err, r, _mm512_mullo_epi64(q2, d));
	}

	return r;
}

void divrem_mask_epu32_x16(__m512i* q, __m512i* r, __mmask16 msk, __m512i n, __m512i d)
{
	// DANGER: I haven't proven this works for every possible input.
	__m512 d1ps = _mm512_cvtepu32_ps(d);
	__m512 n1ps = _mm512_cvtepu32_ps(n);
	__m512i q2;

	// n1ps = _mm512_div_ps(n1ps, d1ps);
	// *q = _mm512_mask_cvt_roundps_epu32(*q, msk, n1ps, (_MM_FROUND_TO_ZERO | _MM_FROUND_NO_EXC));

	n1ps = _mm512_div_round_ps(n1ps, d1ps, ROUNDING_MODE);
	*q = _mm512_mask_cvttps_epu32(*q, msk, n1ps);

	__m512i qd = _mm512_mullo_epi32(*q, d);
	*r = _mm512_mask_sub_epi32(*r, msk, n, qd);

	// fix q too big by a little, with special check for
	// numerators close to 2^32 and denominators close to 1
	__mmask16 err = _mm512_mask_cmpgt_epu32_mask(msk, *r, n) |
		(_mm512_mask_cmpgt_epu32_mask(msk, *r, d) & _mm512_mask_cmplt_epu32_mask(msk,
			_mm512_sub_epi32(_mm512_set1_epi32(0), *r), _mm512_set1_epi32(1024)));
	if (err)
	{
		n1ps = _mm512_cvtepu32_ps(_mm512_sub_epi32(_mm512_set1_epi32(0), *r));

		//n1ps = _mm512_div_ps(n1ps, d1ps);
		//q2 = _mm512_add_epi32(_mm512_set1_epi32(1), tmp_cvtround_ps_epu32(n1ps,
		//    (_MM_FROUND_TO_ZERO | _MM_FROUND_NO_EXC)));

		n1ps = _mm512_div_round_ps(n1ps, d1ps, ROUNDING_MODE);
		q2 = _mm512_add_epi32(_mm512_set1_epi32(1), _mm512_cvttps_epu32(n1ps));

		*q = _mm512_mask_sub_epi32(*q, err, *q, q2);
		*r = _mm512_mask_add_epi32(*r, err, *r, _mm512_mullo_epi32(q2, d));
	}

	// fix q too small by a little bit
	err = _mm512_mask_cmpge_epu32_mask(msk, *r, d);
	if (err)
	{
		n1ps = _mm512_cvtepu32_ps(*r);

		//n1ps = _mm512_div_ps(n1ps, d1ps);
		//q2 = tmp_cvtround_ps_epu32(n1ps,
		//    (_MM_FROUND_TO_ZERO | _MM_FROUND_NO_EXC));
		n1ps = _mm512_div_round_ps(n1ps, d1ps, ROUNDING_MODE);
		q2 = _mm512_cvttps_epu32(n1ps);

		*q = _mm512_mask_add_epi32(*q, err, *q, q2);
		*r = _mm512_mask_sub_epi32(*r, err, *r, _mm512_mullo_epi32(q2, d));
	}

	return;
}

__m512i modmul32_16(__m512i z, __mmask16 ndmsk, __m512i x, __m512i y, __m512i p)
{
	// multiply the 16-element 32-bit vectors a and b to produce two 8-element
	// 64-bit vector products e64 and o64, where e64 is the even elements
	// of a*b and o64 is the odd elements of a*b
	//__m512i t1 = _mm512_shuffle_epi32(a, 0xB1);
	//__m512i t2 = _mm512_shuffle_epi32(b, 0xB1);

	//_mm512_shuffle_epi32(a, 0xB1);
	//_mm512_shuffle_epi32(b, 0xB1);
	__m512i e = _mm512_mul_epu32(x, y);
	__m512i o = _mm512_mul_epu32(_mm512_shuffle_epi32(x, 0xB1), _mm512_shuffle_epi32(y, 0xB1));

	//e = _mm512_rem_epu64(e, _mm512_and_epi64(p, _mm512_set1_epi64(0x00000000ffffffff)));
	//o = _mm512_rem_epu64(o, _mm512_and_epi64(_mm512_shuffle_epi32(p, 0xB1), _mm512_set1_epi64(0x00000000ffffffff)));

	e = rem_epu64_x8(e, _mm512_and_epi64(p, _mm512_set1_epi64(0x00000000ffffffff)));
	o = rem_epu64_x8(o, _mm512_and_epi64(_mm512_shuffle_epi32(p, 0xB1), _mm512_set1_epi64(0x00000000ffffffff)));

	x = _mm512_or_epi64(e, _mm512_shuffle_epi32(o, 0xB1));
	return _mm512_mask_blend_epi32(ndmsk, z, x);
}

__m512i modinv_16(__m512i y, __mmask16 ndmsk, __m512i x, __m512i p)
{
	__m512i ps1, ps2, parity, dividend, divisor, rem, q, t;
	__mmask16 dmsk = 0, lmsk, inmsk = ndmsk;

	__m512i zero = _mm512_setzero_epi32();
	__m512i one = _mm512_set1_epi32(1);
	__m512i mask32 = _mm512_set1_epi64(0xffffffff);

	q = one;
	rem = x;
	dividend = p;
	divisor = rem;
	ps1 = q;

	ps2 = zero;
	parity = zero;

	ndmsk = ndmsk & _mm512_cmpgt_epu32_mask(divisor, one);
	dmsk = ~ndmsk;

	while (ndmsk > 0) {

		rem = _mm512_mask_sub_epi32(rem, ndmsk, dividend, divisor);
		t = _mm512_sub_epi32(rem, divisor);
		lmsk = _mm512_mask_cmpge_epu32_mask(ndmsk, rem, divisor);

		if (lmsk > 0) {

			q = _mm512_mask_add_epi32(q, lmsk, q, ps1);
			rem = _mm512_mask_add_epi32(rem, lmsk, t, zero);

			t = _mm512_sub_epi32(t, divisor);
			lmsk = _mm512_mask_cmpge_epu32_mask(ndmsk, rem, divisor);


			if (lmsk > 0) {

				q = _mm512_mask_add_epi32(q, lmsk, q, ps1);
				rem = _mm512_mask_add_epi32(rem, lmsk, t, zero);

				t = _mm512_sub_epi32(t, divisor);
				lmsk = _mm512_mask_cmpge_epu32_mask(ndmsk, rem, divisor);


				if (lmsk > 0) {
					q = _mm512_mask_add_epi32(q, lmsk, q, ps1);
					rem = _mm512_mask_add_epi32(rem, lmsk, t, zero);

					t = _mm512_sub_epi32(t, divisor);
					lmsk = _mm512_mask_cmpge_epu32_mask(ndmsk, rem, divisor);


					if (lmsk > 0) {
						q = _mm512_mask_add_epi32(q, lmsk, q, ps1);
						rem = _mm512_mask_add_epi32(rem, lmsk, t, zero);

						t = _mm512_sub_epi32(t, divisor);
						lmsk = _mm512_mask_cmpge_epu32_mask(ndmsk, rem, divisor);


						if (lmsk > 0) {
							q = _mm512_mask_add_epi32(q, lmsk, q, ps1);
							rem = _mm512_mask_add_epi32(rem, lmsk, t, zero);

							t = _mm512_sub_epi32(t, divisor);
							lmsk = _mm512_mask_cmpge_epu32_mask(ndmsk, rem, divisor);


							if (lmsk > 0) {
								q = _mm512_mask_add_epi32(q, lmsk, q, ps1);
								rem = _mm512_mask_add_epi32(rem, lmsk, t, zero);

								t = _mm512_sub_epi32(t, divisor);
								lmsk = _mm512_mask_cmpge_epu32_mask(ndmsk, rem, divisor);


								if (lmsk > 0) {
									q = _mm512_mask_add_epi32(q, lmsk, q, ps1);
									rem = _mm512_mask_add_epi32(rem, lmsk, t, zero);

									t = _mm512_sub_epi32(t, divisor);
									lmsk = _mm512_mask_cmpge_epu32_mask(ndmsk, rem, divisor);

									if (lmsk > 0) {

										q = _mm512_mask_add_epi32(q, lmsk, q, ps1);
										rem = _mm512_mask_add_epi32(rem, lmsk, t, zero);

										lmsk = _mm512_mask_cmpge_epu32_mask(ndmsk, rem, divisor);


										if (lmsk > 0) {

											divrem_mask_epu32_x16(&q, &rem, lmsk, dividend, divisor);
											q = _mm512_mask_mullo_epi32(q, lmsk, q, ps1);

										}
									}
								}
							}
						}
					}
				}
			}
		}

		q = _mm512_mask_add_epi32(q, ndmsk, q, ps2);
		parity = _mm512_mask_andnot_epi32(parity, ndmsk, parity, _mm512_set1_epi32(0xffffffff));
		dividend = _mm512_mask_mov_epi32(dividend, ndmsk, divisor);
		divisor = _mm512_mask_mov_epi32(divisor, ndmsk, rem);
		ps2 = _mm512_mask_mov_epi32(ps2, ndmsk, ps1);
		ps1 = _mm512_mask_mov_epi32(ps1, ndmsk, q);
		ndmsk = _mm512_cmpgt_epu32_mask(divisor, one);
		dmsk = ~ndmsk;

	}

	ps1 = _mm512_mask_blend_epi32(_mm512_cmpeq_epi32_mask(parity, zero), _mm512_sub_epi32(p, ps1), ps1);
	return _mm512_mask_blend_epi32(inmsk, y, ps1);
}

__m512i modsub32_16(__m512i z, __mmask16 ndmsk, __m512i x, __m512i y, __m512i p)
{
	z = _mm512_mask_sub_epi32(z, ndmsk, x, y);
	__mmask16 m = _mm512_cmpgt_epu32_mask(y, x);
	z = _mm512_mask_add_epi32(z, ndmsk & m, z, p);
	return z;
}

#endif


#if !defined(LASIEVE_X86_ASM) && !defined(AVX512_LASIEVE_SETUP)
/* Without x86 assembly (arm64): the same results as the code in
   lasieve_setup below, computed SETUP_LANES (recurrence6.h) factor base
   primes at a time.  Each prime needs a modular inverse and then
   get_recurrence_info, two chains of dependent divisions with
   unpredictable ends; running several in lockstep overlaps the divisions
   and shares the mispredicted loop exits.  8 lanes was fastest on an M3
   (I14 test job: 16.3 s with 2 lanes, 15.0 s with 4, 14.9 s with 8,
   16.0 s with 16). */

/* a mod p, for a = (neg ? -absa : absa); small: absa < p */
static inline u32_t c2_res(u32_t absa, int neg, u32_t p, int small)
{
	u32_t r = small ? absa : absa % p;
	return (neg && r) ? p - r : r;
}

static inline u32_t c2_mul(u32_t a, u32_t b, u32_t p)
{
	return (u32_t)(((u64_t)a * b) % p);
}

static inline u32_t c2_sub(u32_t a, u32_t b, u32_t p)
{
	return a >= b ? a - b : a + (p - b);
}

/* 1/x mod p for 0 < x < p, gcd 1: extended Euclid on (p, x) with the
   cofactors kept unsigned; their sign alternates, so the result is t or
   p - t by the parity of the number of steps. */
static inline u32_t c2_inv(u32_t x, u32_t p)
{
	u32_t r0 = p, r1 = x, t0 = 0, t1 = 1, n = 0;
	while (r1 > 1) {
		u32_t q = r0 / r1, r = r0 - q * r1, t = t0 + q * t1;
		r0 = r1; r1 = r; t0 = t1; t1 = t; n++;
	}
	if (r1 != 1)
		Schlendrian("modular inversion of %u mod %u failed\n", x, p);
	return (n & 1) ? p - t1 : t1;
}

/* SETUP_LANES inverses in lockstep */
static inline void cn_inv(const u32_t* x, const u32_t* p, u32_t* inv)
{
	enum { L = SETUP_LANES };
	u32_t r0[L], r1[L], t0[L], t1[L], n[L];
	int l;

	for (l = 0; l < L; l++) {
		r0[l] = p[l]; r1[l] = x[l]; t0[l] = 0; t1[l] = 1; n[l] = 0;
	}
	for (;;) {
		int any = 0;
		for (l = 0; l < L; l++) any |= r1[l] > 1;
		if (!any) break;
		for (l = 0; l < L; l++) {
			int a = r1[l] > 1;
			u32_t q = r0[l] / r1[l], r = r0[l] - q * r1[l], t = t0[l] + q * t1[l];
			r0[l] = a ? r1[l] : r0[l]; r1[l] = a ? r : r1[l];
			t0[l] = a ? t1[l] : t0[l]; t1[l] = a ? t : t1[l]; n[l] += a;
		}
	}
	for (l = 0; l < L; l++) {
		if (r1[l] != 1)
			Schlendrian("modular inversion of %u mod %u failed\n", x[l], p[l]);
		inv[l] = (n[l] & 1) ? p[l] - t1[l] : t1[l];
	}
}

/* x for one prime, as the scalar code in lasieve_setup */
static inline u32_t c2_x1(u32_t p, u32_t r, u32_t A0, u32_t A1, u32_t B0, u32_t B1)
{
	u32_t x;
	if (r == p) {
		x = B0;
		if (x == 0) return p;
		x = c2_mul(c2_inv(x, p), B1, p);
		return x > 0 ? p - x : x;
	}
	x = c2_sub(A0, c2_mul(r, B0, p), p);
	if (x == 0) return p;
	return c2_mul(c2_inv(x, p), c2_sub(c2_mul(r, B1, p), A1, p), p);
}

static void
lasieve_setup_c2(u32_t* FB, u32_t* proots, u32_t fbsz, i32_t a0, i32_t a1, i32_t b0, i32_t b1,
	u32_t* ri_ptr, u32_t FBsize)
{
	u32_t absa0 = a0 >= 0 ? (u32_t)a0 : (u32_t)(-(i64_t)a0);
	u32_t absa1 = a1 >= 0 ? (u32_t)a1 : (u32_t)(-(i64_t)a1);
	int neg0 = a0 < 0, neg1 = a1 < 0;
	u32_t ub0 = (u32_t)b0, ub1 = (u32_t)b1;
	u32_t bound = absa0;
	u32_t fbi;

	if (bound < absa1) bound = absa1;
	if (bound < ub0) bound = ub0;
	if (bound < ub1) bound = ub1;

	for (fbi = 0; fbi + SETUP_LANES <= fbsz; fbi += SETUP_LANES) {
		enum { L = SETUP_LANES };
		u32_t p[L], d[L], nu[L], x[L], iv[L];
		int l, ok = 1;

		for (l = 0; l < L; l++) {
			u32_t pp = FB[fbi + l], rr = proots[fbi + l];
			int sm = pp > bound;
			u32_t A0 = c2_res(absa0, neg0, pp, sm), A1 = c2_res(absa1, neg1, pp, sm);
			u32_t B0 = c2_res(ub0, 0, pp, sm), B1 = c2_res(ub1, 0, pp, sm);
			p[l] = pp;
			if (rr == pp) {
				ok = 0;
				d[l] = 1; nu[l] = 0;
			} else {
				d[l] = c2_sub(A0, c2_mul(rr, B0, pp), pp);
				nu[l] = c2_sub(c2_mul(rr, B1, pp), A1, pp);
				ok &= d[l] != 0;
			}
		}
		if (ok) {
			cn_inv(d, p, iv);
			for (l = 0; l < L; l++)
				x[l] = c2_mul(iv[l], nu[l], p[l]);
		} else {
			for (l = 0; l < L; l++) {
				u32_t pp = p[l];
				int sm = pp > bound;
				x[l] = c2_x1(pp, proots[fbi + l], c2_res(absa0, neg0, pp, sm),
					c2_res(absa1, neg1, pp, sm), c2_res(ub0, 0, pp, sm), c2_res(ub1, 0, pp, sm));
			}
		}
		ri_ptr += get_recurrence_info_n(ri_ptr, p, x, FBsize);
	}
	for (; fbi < fbsz; fbi++) {
		u32_t p = FB[fbi];
		int sm = p > bound;
		u32_t x = c2_x1(p, proots[fbi], c2_res(absa0, neg0, p, sm), c2_res(absa1, neg1, p, sm),
			c2_res(ub0, 0, p, sm), c2_res(ub1, 0, p, sm));
		ri_ptr += get_recurrence_info(ri_ptr, p, x, FBsize);
	}
}
#endif

void
lasieve_setup(u32_t* FB, u32_t* proots, u32_t fbsz, i32_t a0, i32_t a1, i32_t b0, i32_t b1,
	u32_t* ri_ptr, u32_t FBsize)
{
	u32_t b0_ul, b1_ul, absa0, absa1;

	if (b0 < 0 || b1 < 0)
		Schlendrian("lasieve_setup called with negative 2-nd coordinate (%d,%d)\n",
			b0, b1);
	if (fbsz <= 0)return;

#if !defined(LASIEVE_X86_ASM) && !defined(AVX512_LASIEVE_SETUP)
	lasieve_setup_c2(FB, proots, fbsz, a0, a1, b0, b1, ri_ptr, FBsize);
	return;
#endif

#if !defined(AVX512_LASIEVE_SETUP) && defined( HAVE_ASM_LASIEVE_SETUP)
	/*7:*/
#line 155 "lasieve-prepn.w"

	if (FB[fbsz - 1] < FLOAT_SETUP_BOUND1 &&
		fabs(a0) + FB[fbsz - 1] * b0 < FLOAT_SETUP_BOUND2 &&
		fabs(a1) + FB[fbsz - 1] * b1 < FLOAT_SETUP_BOUND2) {
		asm_lasieve_setup(FB, proots, fbsz, a0, a1, b0, b1, ri_ptr);
		return;
	}/*:7*/
#line 39 "lasieve-prepn.w"

#endif

	b0_ul = (u32_t)b0;
	b1_ul = (u32_t)b1;
	if (a0 >= 0) {
		absa0 = (u32_t)a0;
#define A0MOD0(p) (absa0%p)

#define A0MOD1(p) absa0

		if (a1 >= 0) {
			absa1 = (u32_t)a1;



#define A1MOD0(p) (absa1%p)
#define A1MOD1(p) absa1
			/*5:*/
#line 95 "lasieve-prepn.w"

			{
				u32_t fbi, fbp_bound;



#define B0MOD(p) (b0_ul%p)
#define B1MOD(p) (b1_ul%p)
#define A0MOD(p) A0MOD0(p)
#define A1MOD(p) A1MOD0(p)
				fbp_bound = absa1 < absa0 ? absa0 : absa1;
				if (fbp_bound < b0_ul)fbp_bound = b0_ul;
				if (fbp_bound < b1_ul)fbp_bound = b1_ul;

#ifdef AVX512_LASIEVE_SETUP

				
				for (fbi = 0; (fbi < (fbsz - 16)) && (fbsz >= 16); fbi += 16)/*6:*/
#line 129 "lasieve-prepn.w"

				{
					__m512i x;
					__m512i m32 = _mm512_loadu_si512(&FB[fbi]);
					__m512i pr = _mm512_loadu_si512(&proots[fbi]);
					__m512i zero = _mm512_setzero_epi32();
					uint32_t xm[16];

					if (_mm512_cmpgt_epu32_mask(m32, _mm512_set1_epi32(fbp_bound)) > 0)
						break;

					__m512i vb0 = rem_epu32_x16(_mm512_set1_epi32(b0_ul), m32);
					__m512i vb1 = rem_epu32_x16(_mm512_set1_epi32(b1_ul), m32);
					__m512i vabsa0 = rem_epu32_x16(_mm512_set1_epi32(absa0), m32);
					__m512i vabsa1 = rem_epu32_x16(_mm512_set1_epi32(absa1), m32);
					__mmask16 m1 = _mm512_cmpeq_epu32_mask(pr, m32);

					if (m1 > 0)
					{
						// if a proot == p (rare), fall back to unvectorized code
						// to handle it.
						int ii;
						for (ii = 0; ii < 16; ii++)
						{
							if (m1 & (1 << ii))
							{
								modulo32 = FB[fbi + ii];
								u32_t x32 = B0MOD(modulo32);
								if (x32 == 0)x32 = modulo32;
								else {
									x32 = modmul32(modinv32(x32), B1MOD(modulo32));
									if (x32 > 0)x32 = modulo32 - x32;
								}
								xm[ii] = x32;
							}
						}
						x = _mm512_loadu_si512(xm);
					}

					// else:
					// most of the time there will be no proots == 0, but
					// when there are, mask them so we don't overwrite 
					// the computation above.
					m1 = ~m1;
					{
						__m512i t = zero;
						t = modmul32_16(t, m1, pr, vb0, m32);
						x = modsub32_16(x, m1, vabsa0, t, m32);
						__mmask16 m2 = _mm512_cmpgt_epu32_mask(x, zero);
						__mmask16 m1_nonzero = m1;
						m1 = m1 & m2;
						t = modmul32_16(t, m1, pr, vb1, m32);
						t = modsub32_16(t, m1, t, vabsa1, m32);
						x = modinv_16(x, m1, x, m32);
						x = modmul32_16(x, m1, x, t, m32);
						x = _mm512_mask_mov_epi32(x, m1_nonzero & ~m2, m32);
					}

					ri_ptr += get_recurrence_info_16(ri_ptr, m32, x, FBsize);

				}

				_mm256_zeroupper();

				for (; fbi < fbsz && FB[fbi] <= fbp_bound; fbi++)
				{
					u32_t x;
					modulo32 = FB[fbi];
					if (SETUP_REDC_OK(modulo32) && proots[fbi] != modulo32)
						x = setup_root_redc(modulo32, proots[fbi], a0, a1, b0, b1);
					else

					if (proots[fbi] == modulo32) {
						x = B0MOD(modulo32);
						if (x == 0)x = modulo32;
						else {
							x = modmul32(modinv32(x), B1MOD(modulo32));
							if (x > 0)x = modulo32 - x;
						}
					}
					else {
						x = modsub32(A0MOD(modulo32), modmul32(proots[fbi], B0MOD(modulo32)));
						if (x != 0) {
							x = modmul32(asm_modinv32(x), modsub32(modmul32(proots[fbi], B1MOD(modulo32)),
								A1MOD(modulo32)));
						}
						else {

							x = FB[fbi];
						}
					}
					ri_ptr += get_recurrence_info(ri_ptr, FB[fbi], x, FBsize);
				}

#else
				fbi = 0;
#ifdef AVX2_LASIEVE_SETUP
				/* batches of consecutive primes up to the bound (asm/setup-avx2.h);
				   the scalar loop below does the rest */
				for (; fbi + SETUP_AVX2_LANES <= fbsz && FB[fbi + SETUP_AVX2_LANES - 1] <= fbp_bound;
					fbi += SETUP_AVX2_LANES)
					ri_ptr += lasieve_setup_avx2_batch(FB + fbi, proots + fbi, a0, a1, b0, b1, ri_ptr, FBsize);
#endif
				for (; fbi < fbsz && FB[fbi] <= fbp_bound; fbi++)/*6:*/
#line 129 "lasieve-prepn.w"

				{
					u32_t x;
					modulo32 = FB[fbi];
					if (SETUP_REDC_OK(modulo32) && proots[fbi] != modulo32)
						x = setup_root_redc(modulo32, proots[fbi], a0, a1, b0, b1);
					else

					if (proots[fbi] == modulo32) {
						x = B0MOD(modulo32);
						if (x == 0)x = modulo32;
						else {
							x = modmul32(modinv32(x), B1MOD(modulo32));
							if (x > 0)x = modulo32 - x;
						}
					}
					else {
						x = modsub32(A0MOD(modulo32), modmul32(proots[fbi], B0MOD(modulo32)));
						if (x != 0) {
							x = modmul32(asm_modinv32(x), modsub32(modmul32(proots[fbi], B1MOD(modulo32)),
								A1MOD(modulo32)));
						}
						else {

							x = FB[fbi];
						}
					}
					ri_ptr += get_recurrence_info(ri_ptr, FB[fbi], x, FBsize);
				}
#endif

				/*:6*/
#line 108 "lasieve-prepn.w"

#undef A0MOD
#undef A1MOD
#undef B0MOD
#undef B1MOD
#define B0MOD(p) b0_ul
#define B1MOD(p) b1_ul
#define A0MOD(p) A0MOD1(p)
#define A1MOD(p) A1MOD1(p)



#ifdef AVX512_LASIEVE_SETUP
				
				for (; (fbi < (fbsz - 16)) && (fbsz >= 16); fbi += 16)/*6:*/
#line 129 "lasieve-prepn.w"

				{
					__m512i x;
					__m512i m32 = _mm512_loadu_si512(&FB[fbi]);
					__m512i pr = _mm512_loadu_si512(&proots[fbi]);
					__mmask16 m1 = _mm512_cmpeq_epu32_mask(pr, m32);
					__m512i vb0 = _mm512_set1_epi32(b0_ul);
					__m512i vb1 = _mm512_set1_epi32(b1_ul);
					__m512i zero = _mm512_setzero_epi32();
					uint32_t xm[16];

					if (m1 > 0)
					{
						int ii;
						for (ii = 0; ii < 16; ii++)
						{
							if (m1 & (1 << ii))
							{
								modulo32 = FB[fbi + ii];
								u32_t x32 = B0MOD(modulo32);
								if (x32 == 0)x32 = modulo32;
								else {
									x32 = modmul32(modinv32(x32), B1MOD(modulo32));
									if (x32 > 0)x32 = modulo32 - x32;
								}
								xm[ii] = x32;
							}
						}
						x = _mm512_loadu_si512(xm);
					}

					// else:
					// most of the time there will be no proots == 0, but
					// when there are, mask them so we don't overwrite 
					// the computation above.
					m1 = ~m1;
					{
						__m512i t = zero;
						t = modmul32_16(t, m1, pr, vb0, m32);
						x = modsub32_16(x, m1, _mm512_set1_epi32(absa0), t, m32);
						__mmask16 m2 = _mm512_cmpgt_epu32_mask(x, zero);
						__mmask16 m1_nonzero = m1;
						m1 = m1 & m2;
						t = modmul32_16(t, m1, pr, vb1, m32);
						t = modsub32_16(t, m1, t, _mm512_set1_epi32(absa1), m32);
						x = modinv_16(x, m1, x, m32);
						x = modmul32_16(x, m1, x, t, m32);
						x = _mm512_mask_mov_epi32(x, m1_nonzero & ~m2, m32);
					}

					ri_ptr += get_recurrence_info_16(ri_ptr, m32, x, FBsize);

				}

				_mm256_zeroupper();

				for (; fbi < fbsz; fbi++)
				{
					u32_t x;
					modulo32 = FB[fbi];
					if (SETUP_REDC_OK(modulo32) && proots[fbi] != modulo32)
						x = setup_root_redc(modulo32, proots[fbi], a0, a1, b0, b1);
					else

					if (proots[fbi] == modulo32) {
						x = b0_ul;
						if (x == 0)x = modulo32;
						else {
							x = modmul32(modinv32(x), b1_ul);
							if (x > 0)x = modulo32 - x;
						}
					}
					else {
						x = modsub32(absa0, modmul32(proots[fbi], b0_ul));
						if (x != 0) {
							x = modmul32(asm_modinv32(x), modsub32(modmul32(proots[fbi], b1_ul), absa1));
						}
						else {

							x = FB[fbi];
						}
					}
					ri_ptr += get_recurrence_info(ri_ptr, FB[fbi], x, FBsize);
				}

#else
#ifdef AVX2_LASIEVE_SETUP
				/* batches of consecutive primes below 2^31 (asm/setup-avx2.h);
				   the scalar loop below does the rest */
				for (; fbi + SETUP_AVX2_LANES <= fbsz && FB[fbi + SETUP_AVX2_LANES - 1] < 0x80000000u;
					fbi += SETUP_AVX2_LANES)
					ri_ptr += lasieve_setup_avx2_batch(FB + fbi, proots + fbi, a0, a1, b0, b1, ri_ptr, FBsize);
#endif
				for (; fbi < fbsz; fbi++)/*6:*/
#line 129 "lasieve-prepn.w"

				{
					u32_t x;
					modulo32 = FB[fbi];
					if (SETUP_REDC_OK(modulo32) && proots[fbi] != modulo32)
						x = setup_root_redc(modulo32, proots[fbi], a0, a1, b0, b1);
					else

					if (proots[fbi] == modulo32) {
						//printf("rare case? proots = %u, modulo32 = %u, b0_ul = %u, ",
						//	proots[fbi], modulo32, b0_ul);
						x = B0MOD(modulo32);
						if (x == 0)x = modulo32;
						else {
							x = modmul32(modinv32(x), B1MOD(modulo32));
							if (x > 0)x = modulo32 - x;
						}
						//printf("x = %u\n", x);
					}
					else {
						x = modsub32(A0MOD(modulo32), modmul32(proots[fbi], B0MOD(modulo32)));
						if (x != 0) {
							x = modmul32(asm_modinv32(x), modsub32(modmul32(proots[fbi], B1MOD(modulo32)),
								A1MOD(modulo32)));
						}
						else {

							x = FB[fbi];
						}
					}
					ri_ptr += get_recurrence_info(ri_ptr, FB[fbi], x, FBsize);
				}
#endif

				/*:6*/
#line 121 "lasieve-prepn.w"

#undef B0MOD
#undef B1MOD
#undef A0MOD
#undef A1MOD
			}

			/*:5*/
#line 55 "lasieve-prepn.w"

#undef A1MOD0
#undef A1MOD1
		}
		else {
			u32_t aux;

			absa1 = (u32_t)(-a1);
#define A1MOD0(p) ((aux= absa1%p)> 0 ? p-aux : 0 )
#define A1MOD1(p) (p-absa1)
			/*5:*/
#line 95 "lasieve-prepn.w"

			{
				u32_t fbi, fbp_bound;



#define B0MOD(p) (b0_ul%p)
#define B1MOD(p) (b1_ul%p)
#define A0MOD(p) A0MOD0(p)
#define A1MOD(p) A1MOD0(p)
				fbp_bound = absa1 < absa0 ? absa0 : absa1;
				if (fbp_bound < b0_ul)fbp_bound = b0_ul;
				if (fbp_bound < b1_ul)fbp_bound = b1_ul;

#ifdef AVX512_LASIEVE_SETUP
				for (fbi = 0; (fbi < (fbsz - 16)) && (fbsz >= 16); fbi += 16)/*6:*/
#line 129 "lasieve-prepn.w"

				{
					__m512i x;
					__m512i m32 = _mm512_loadu_si512(&FB[fbi]);
					__m512i pr = _mm512_loadu_si512(&proots[fbi]);
					__m512i zero = _mm512_setzero_epi32();
					uint32_t xm[16];

					if (_mm512_cmpgt_epu32_mask(m32, _mm512_set1_epi32(fbp_bound)) > 0)
						break;

					__m512i vb0 = rem_epu32_x16(_mm512_set1_epi32(b0_ul), m32);
					__m512i vb1 = rem_epu32_x16(_mm512_set1_epi32(b1_ul), m32);
					__m512i vabsa0 = rem_epu32_x16(_mm512_set1_epi32(absa0), m32);
					__m512i vabsa1 = rem_epu32_x16(_mm512_set1_epi32(absa1), m32); 
					__mmask16 m1 = _mm512_cmpgt_epu32_mask(vabsa1, zero);

					vabsa1 = _mm512_mask_sub_epi32(vabsa1, m1, m32, vabsa1);
					m1 = _mm512_cmpeq_epu32_mask(pr, m32);

					if (m1 > 0)
					{
						int ii;
						for (ii = 0; ii < 16; ii++)
						{
							if (m1 & (1 << ii))
							{
								modulo32 = FB[fbi + ii];
								u32_t x32 = B0MOD(modulo32);
								if (x32 == 0)x32 = modulo32;
								else {
									x32 = modmul32(modinv32(x32), B1MOD(modulo32));
									if (x32 > 0)x32 = modulo32 - x32;
								}
								xm[ii] = x32;
							}
						}
						x = _mm512_loadu_si512(xm);
					}

					// else:
					// most of the time there will be no proots == 0, but
					// when there are, mask them so we don't overwrite 
					// the computation above.
					m1 = ~m1;
					{
						__m512i t = zero;
						t = modmul32_16(t, m1, pr, vb0, m32);
						x = modsub32_16(x, m1, vabsa0, t, m32);
						__mmask16 m2 = _mm512_cmpgt_epu32_mask(x, zero);
						__mmask16 m1_nonzero = m1;
						m1 = m1 & m2;
						t = modmul32_16(t, m1, pr, vb1, m32);
						t = modsub32_16(t, m1, t, vabsa1, m32);
						x = modinv_16(x, m1, x, m32);
						x = modmul32_16(x, m1, x, t, m32);
						x = _mm512_mask_mov_epi32(x, m1_nonzero & ~m2, m32);
					}

					ri_ptr += get_recurrence_info_16(ri_ptr, m32, x, FBsize);

				}

				_mm256_zeroupper();

				for (; fbi < fbsz && FB[fbi] <= fbp_bound; fbi++)
				{
					u32_t x;
					modulo32 = FB[fbi];
					if (SETUP_REDC_OK(modulo32) && proots[fbi] != modulo32)
						x = setup_root_redc(modulo32, proots[fbi], a0, a1, b0, b1);
					else

					if (proots[fbi] == modulo32) {
						x = B0MOD(modulo32);
						if (x == 0)x = modulo32;
						else {
							x = modmul32(modinv32(x), B1MOD(modulo32));
							if (x > 0)x = modulo32 - x;
						}
					}
					else {
						x = modsub32(A0MOD(modulo32), modmul32(proots[fbi], B0MOD(modulo32)));
						if (x != 0) {
							x = modmul32(asm_modinv32(x), modsub32(modmul32(proots[fbi], B1MOD(modulo32)),
								A1MOD(modulo32)));
						}
						else {

							x = FB[fbi];
						}
					}
					ri_ptr += get_recurrence_info(ri_ptr, FB[fbi], x, FBsize);
				}

#else
				fbi = 0;
#ifdef AVX2_LASIEVE_SETUP
				/* batches of consecutive primes up to the bound (asm/setup-avx2.h);
				   the scalar loop below does the rest */
				for (; fbi + SETUP_AVX2_LANES <= fbsz && FB[fbi + SETUP_AVX2_LANES - 1] <= fbp_bound;
					fbi += SETUP_AVX2_LANES)
					ri_ptr += lasieve_setup_avx2_batch(FB + fbi, proots + fbi, a0, a1, b0, b1, ri_ptr, FBsize);
#endif
				for (; fbi < fbsz && FB[fbi] <= fbp_bound; fbi++)/*6:*/
#line 129 "lasieve-prepn.w"

				{
					u32_t x;
					modulo32 = FB[fbi];
					if (SETUP_REDC_OK(modulo32) && proots[fbi] != modulo32)
						x = setup_root_redc(modulo32, proots[fbi], a0, a1, b0, b1);
					else

					if (proots[fbi] == modulo32) {
						x = B0MOD(modulo32);
						if (x == 0)x = modulo32;
						else {
							x = modmul32(modinv32(x), B1MOD(modulo32));
							if (x > 0)x = modulo32 - x;
						}
					}
					else {
						x = modsub32(A0MOD(modulo32), modmul32(proots[fbi], B0MOD(modulo32)));
						if (x != 0) {
							x = modmul32(asm_modinv32(x), modsub32(modmul32(proots[fbi], B1MOD(modulo32)),
								A1MOD(modulo32)));
						}
						else {

							x = FB[fbi];
						}
					}
					ri_ptr += get_recurrence_info(ri_ptr, FB[fbi], x, FBsize);
				}
#endif

				/*:6*/
#line 108 "lasieve-prepn.w"

#undef A0MOD
#undef A1MOD
#undef B0MOD
#undef B1MOD
#define B0MOD(p) b0_ul
#define B1MOD(p) b1_ul
#define A0MOD(p) A0MOD1(p)
#define A1MOD(p) A1MOD1(p)

#ifdef AVX512_LASIEVE_SETUP
				for (; (fbi < (fbsz - 16)) && (fbsz >= 16); fbi += 16)/*6:*/
				{
					__m512i x;
					__m512i m32 = _mm512_loadu_si512(&FB[fbi]);
					__m512i pr = _mm512_loadu_si512(&proots[fbi]);
					__mmask16 m1 = _mm512_cmpeq_epu32_mask(pr, m32);
					__m512i vb0 = _mm512_set1_epi32(b0_ul);
					__m512i vb1 = _mm512_set1_epi32(b1_ul);
					__m512i zero = _mm512_setzero_epi32();
					uint32_t xm[16];

					if (m1 > 0)
					{
						int ii;
						for (ii = 0; ii < 16; ii++)
						{
							if (m1 & (1 << ii))
							{
								modulo32 = FB[fbi + ii];
								u32_t x32 = B0MOD(modulo32);
								if (x32 == 0)x32 = modulo32;
								else {
									x32 = modmul32(modinv32(x32), B1MOD(modulo32));
									if (x32 > 0)x32 = modulo32 - x32;
								}
								xm[ii] = x32;
							}
						}
						x = _mm512_loadu_si512(xm);
					}

					// else:
					// most of the time there will be no proots == 0, but
					// when there are, mask them so we don't overwrite 
					// the computation above.
					m1 = ~m1;
					{
						__m512i t = zero;
						t = modmul32_16(t, m1, pr, vb0, m32);
						x = modsub32_16(x, m1, _mm512_set1_epi32(absa0), t, m32);
						__mmask16 m2 = _mm512_cmpgt_epu32_mask(x, zero);
						__mmask16 m1_nonzero = m1;
						m1 = m1 & m2;
						t = modmul32_16(t, m1, pr, vb1, m32);
						t = modsub32_16(t, m1, t, _mm512_sub_epi32(m32, _mm512_set1_epi32(absa1)), m32);
						x = modinv_16(x, m1, x, m32);
						x = modmul32_16(x, m1, x, t, m32);
						x = _mm512_mask_mov_epi32(x, m1_nonzero & ~m2, m32);
					}

					ri_ptr += get_recurrence_info_16(ri_ptr, m32, x, FBsize);

				}

				_mm256_zeroupper();

				for (; fbi < fbsz; fbi++)
				{
					u32_t x;
					modulo32 = FB[fbi];
					if (SETUP_REDC_OK(modulo32) && proots[fbi] != modulo32)
						x = setup_root_redc(modulo32, proots[fbi], a0, a1, b0, b1);
					else

					if (proots[fbi] == modulo32) {
						x = b0_ul;
						if (x == 0)x = modulo32;
						else {
							x = modmul32(modinv32(x), b1_ul);
							if (x > 0)x = modulo32 - x;
						}
					}
					else {
						x = modsub32(absa0, modmul32(proots[fbi], b0_ul));
						if (x != 0) {
							x = modmul32(asm_modinv32(x), modsub32(modmul32(proots[fbi], b1_ul), (modulo32 - absa1)));
						}
						else {

							x = FB[fbi];
						}
					}
					ri_ptr += get_recurrence_info(ri_ptr, FB[fbi], x, FBsize);
				}

#else
#ifdef AVX2_LASIEVE_SETUP
				/* batches of consecutive primes below 2^31 (asm/setup-avx2.h);
				   the scalar loop below does the rest */
				for (; fbi + SETUP_AVX2_LANES <= fbsz && FB[fbi + SETUP_AVX2_LANES - 1] < 0x80000000u;
					fbi += SETUP_AVX2_LANES)
					ri_ptr += lasieve_setup_avx2_batch(FB + fbi, proots + fbi, a0, a1, b0, b1, ri_ptr, FBsize);
#endif
				for (; fbi < fbsz; fbi++)/*6:*/
#line 129 "lasieve-prepn.w"

				{
					u32_t x;
					modulo32 = FB[fbi];
					if (SETUP_REDC_OK(modulo32) && proots[fbi] != modulo32)
						x = setup_root_redc(modulo32, proots[fbi], a0, a1, b0, b1);
					else

					if (proots[fbi] == modulo32) {
						x = B0MOD(modulo32);
						if (x == 0)x = modulo32;
						else {
							x = modmul32(modinv32(x), B1MOD(modulo32));
							if (x > 0)x = modulo32 - x;
						}
					}
					else {
						x = modsub32(A0MOD(modulo32), modmul32(proots[fbi], B0MOD(modulo32)));
						if (x != 0) {
							x = modmul32(asm_modinv32(x), modsub32(modmul32(proots[fbi], B1MOD(modulo32)),
								A1MOD(modulo32)));
						}
						else {

							x = FB[fbi];
						}
					}
					ri_ptr += get_recurrence_info(ri_ptr, FB[fbi], x, FBsize);
				}

#endif

				/*:6*/
#line 121 "lasieve-prepn.w"

#undef B0MOD
#undef B1MOD
#undef A0MOD
#undef A1MOD
			}

			/*:5*/
#line 64 "lasieve-prepn.w"

#undef A1MOD0
#undef A1MOD1
#undef A0MOD0
#undef A0MOD1
		}
	}
	else {
		absa0 = (u32_t)(-a0);
#define A0MOD0(p) ((aux= absa0%p)> 0 ? p-aux : 0 )
#define A0MOD1(p) (p-absa0)
		if (a1 >= 0) {
			u32_t aux;
			absa1 = (u32_t)a1;
#define A1MOD0(p) (absa1%p)
#define A1MOD1(p) absa1
			/*5:*/
#line 95 "lasieve-prepn.w"

			{
				u32_t fbi, fbp_bound;



#define B0MOD(p) (b0_ul%p)
#define B1MOD(p) (b1_ul%p)
#define A0MOD(p) A0MOD0(p)
#define A1MOD(p) A1MOD0(p)
				fbp_bound = absa1 < absa0 ? absa0 : absa1;
				if (fbp_bound < b0_ul)fbp_bound = b0_ul;
				if (fbp_bound < b1_ul)fbp_bound = b1_ul;

#ifdef AVX512_LASIEVE_SETUP

				for (fbi = 0; (fbi < (fbsz - 16)) && (fbsz >= 16); fbi += 16)/*6:*/
#line 129 "lasieve-prepn.w"

				{
					__m512i x;
					__m512i m32 = _mm512_loadu_si512(&FB[fbi]);
					__m512i pr = _mm512_loadu_si512(&proots[fbi]);
					__m512i zero = _mm512_setzero_epi32();
					uint32_t xm[16];

					if (_mm512_cmpgt_epu32_mask(m32, _mm512_set1_epi32(fbp_bound)) > 0)
						break;

					__m512i vb0 = rem_epu32_x16(_mm512_set1_epi32(b0_ul), m32);
					__m512i vb1 = rem_epu32_x16(_mm512_set1_epi32(b1_ul), m32);
					__m512i vabsa0 = rem_epu32_x16(_mm512_set1_epi32(absa0), m32); 
					__m512i vabsa1 = rem_epu32_x16(_mm512_set1_epi32(absa1), m32);
					__mmask16 m1 = _mm512_cmpgt_epu32_mask(vabsa0, zero);

					vabsa0 = _mm512_mask_sub_epi32(vabsa0, m1, m32, vabsa0);

					m1 = _mm512_cmpeq_epu32_mask(pr, m32);

					if (m1 > 0)
					{
						int ii;
						for (ii = 0; ii < 16; ii++)
						{
							if (m1 & (1 << ii))
							{
								modulo32 = FB[fbi + ii];
								u32_t x32 = B0MOD(modulo32);
								if (x32 == 0)x32 = modulo32;
								else {
									x32 = modmul32(modinv32(x32), B1MOD(modulo32));
									if (x32 > 0)x32 = modulo32 - x32;
								}
								xm[ii] = x32;
							}
						}
						x = _mm512_loadu_si512(xm);
					}

					// else:
					// most of the time there will be no proots == 0, but
					// when there are, mask them so we don't overwrite 
					// the computation above.
					m1 = ~m1;
					{
						__m512i t = zero;
						t = modmul32_16(t, m1, pr, vb0, m32);
						x = modsub32_16(x, m1, vabsa0, t, m32);
						__mmask16 m2 = _mm512_cmpgt_epu32_mask(x, zero);
						__mmask16 m1_nonzero = m1;
						m1 = m1 & m2;
						t = modmul32_16(t, m1, pr, vb1, m32);
						t = modsub32_16(t, m1, t, vabsa1, m32);
						x = modinv_16(x, m1, x, m32);
						x = modmul32_16(x, m1, x, t, m32);
						x = _mm512_mask_mov_epi32(x, m1_nonzero & ~m2, m32);
					}

					ri_ptr += get_recurrence_info_16(ri_ptr, m32, x, FBsize);

				}

				_mm256_zeroupper();

				for (; fbi < fbsz && FB[fbi] <= fbp_bound; fbi++)
				{
					u32_t x;
					modulo32 = FB[fbi];
					if (SETUP_REDC_OK(modulo32) && proots[fbi] != modulo32)
						x = setup_root_redc(modulo32, proots[fbi], a0, a1, b0, b1);
					else

					if (proots[fbi] == modulo32) {
						x = B0MOD(modulo32);
						if (x == 0)x = modulo32;
						else {
							x = modmul32(modinv32(x), B1MOD(modulo32));
							if (x > 0)x = modulo32 - x;
						}
					}
					else {
						x = modsub32(A0MOD(modulo32), modmul32(proots[fbi], B0MOD(modulo32)));
						if (x != 0) {
							x = modmul32(asm_modinv32(x), modsub32(modmul32(proots[fbi], B1MOD(modulo32)),
								A1MOD(modulo32)));
						}
						else {

							x = FB[fbi];
						}
					}
					ri_ptr += get_recurrence_info(ri_ptr, FB[fbi], x, FBsize);
				}

#else
				fbi = 0;
#ifdef AVX2_LASIEVE_SETUP
				/* batches of consecutive primes up to the bound (asm/setup-avx2.h);
				   the scalar loop below does the rest */
				for (; fbi + SETUP_AVX2_LANES <= fbsz && FB[fbi + SETUP_AVX2_LANES - 1] <= fbp_bound;
					fbi += SETUP_AVX2_LANES)
					ri_ptr += lasieve_setup_avx2_batch(FB + fbi, proots + fbi, a0, a1, b0, b1, ri_ptr, FBsize);
#endif
				for (; fbi < fbsz && FB[fbi] <= fbp_bound; fbi++)/*6:*/
#line 129 "lasieve-prepn.w"

				{
					u32_t x;
					modulo32 = FB[fbi];
					if (SETUP_REDC_OK(modulo32) && proots[fbi] != modulo32)
						x = setup_root_redc(modulo32, proots[fbi], a0, a1, b0, b1);
					else

					if (proots[fbi] == modulo32) {
						x = B0MOD(modulo32);
						if (x == 0)x = modulo32;
						else {
							x = modmul32(modinv32(x), B1MOD(modulo32));
							if (x > 0)x = modulo32 - x;
						}
					}
					else {
						x = modsub32(A0MOD(modulo32), modmul32(proots[fbi], B0MOD(modulo32)));
						if (x != 0) {
							x = modmul32(asm_modinv32(x), modsub32(modmul32(proots[fbi], B1MOD(modulo32)),
								A1MOD(modulo32)));
						}
						else {

							x = FB[fbi];
						}
					}
					ri_ptr += get_recurrence_info(ri_ptr, FB[fbi], x, FBsize);
				}
#endif

				/*:6*/
#line 108 "lasieve-prepn.w"

#undef A0MOD
#undef A1MOD
#undef B0MOD
#undef B1MOD
#define B0MOD(p) b0_ul
#define B1MOD(p) b1_ul
#define A0MOD(p) A0MOD1(p)
#define A1MOD(p) A1MOD1(p)


#ifdef AVX512_LASIEVE_SETUP
				for (; (fbi < (fbsz - 16)) && (fbsz >= 16); fbi += 16)/*6:*/
				{
					__m512i x;
					__m512i m32 = _mm512_loadu_si512(&FB[fbi]);
					__m512i pr = _mm512_loadu_si512(&proots[fbi]);
					__mmask16 m1 = _mm512_cmpeq_epu32_mask(pr, m32);
					__m512i vb0 = _mm512_set1_epi32(b0_ul);
					__m512i vb1 = _mm512_set1_epi32(b1_ul);
					__m512i zero = _mm512_setzero_epi32();
					uint32_t xm[16];

					if (m1 > 0)
					{
						int ii;
						for (ii = 0; ii < 16; ii++)
						{
							if (m1 & (1 << ii))
							{
								modulo32 = FB[fbi + ii];
								u32_t x32 = B0MOD(modulo32);
								if (x32 == 0)x32 = modulo32;
								else {
									x32 = modmul32(modinv32(x32), B1MOD(modulo32));
									if (x32 > 0)x32 = modulo32 - x32;
								}
								xm[ii] = x32;
							}
						}
						x = _mm512_loadu_si512(xm);
					}

					// else:
					// most of the time there will be no proots == 0, but
					// when there are, mask them so we don't overwrite 
					// the computation above.
					m1 = ~m1;
					{
						__m512i t = zero;
						t = modmul32_16(t, m1, pr, vb0, m32);
						x = modsub32_16(x, m1, _mm512_sub_epi32(m32, _mm512_set1_epi32(absa0)), t, m32);
						__mmask16 m2 = _mm512_cmpgt_epu32_mask(x, zero);
						__mmask16 m1_nonzero = m1;
						m1 = m1 & m2;
						t = modmul32_16(t, m1, pr, vb1, m32);
						t = modsub32_16(t, m1, t, _mm512_set1_epi32(absa1), m32);
						x = modinv_16(x, m1, x, m32);
						x = modmul32_16(x, m1, x, t, m32);
						x = _mm512_mask_mov_epi32(x, m1_nonzero & ~m2, m32);
					}

					ri_ptr += get_recurrence_info_16(ri_ptr, m32, x, FBsize);


				}

				_mm256_zeroupper();

				for (; fbi < fbsz; fbi++)
				{
					u32_t x;
					modulo32 = FB[fbi];
					if (SETUP_REDC_OK(modulo32) && proots[fbi] != modulo32)
						x = setup_root_redc(modulo32, proots[fbi], a0, a1, b0, b1);
					else

					if (proots[fbi] == modulo32) {
						x = b0_ul;
						if (x == 0)x = modulo32;
						else {
							x = modmul32(modinv32(x), b1_ul);
							if (x > 0)x = modulo32 - x;
						}
					}
					else {
						x = modsub32(modulo32 - absa0, modmul32(proots[fbi], b0_ul));
						if (x != 0) {
							x = modmul32(asm_modinv32(x), modsub32(modmul32(proots[fbi], b1_ul), absa1));
						}
						else {

							x = FB[fbi];
						}
					}
					ri_ptr += get_recurrence_info(ri_ptr, FB[fbi], x, FBsize);
				}
#else

#ifdef AVX2_LASIEVE_SETUP
				/* batches of consecutive primes below 2^31 (asm/setup-avx2.h);
				   the scalar loop below does the rest */
				for (; fbi + SETUP_AVX2_LANES <= fbsz && FB[fbi + SETUP_AVX2_LANES - 1] < 0x80000000u;
					fbi += SETUP_AVX2_LANES)
					ri_ptr += lasieve_setup_avx2_batch(FB + fbi, proots + fbi, a0, a1, b0, b1, ri_ptr, FBsize);
#endif
				for (; fbi < fbsz; fbi++)/*6:*/
#line 129 "lasieve-prepn.w"

				{
					u32_t x;
					modulo32 = FB[fbi];
					if (SETUP_REDC_OK(modulo32) && proots[fbi] != modulo32)
						x = setup_root_redc(modulo32, proots[fbi], a0, a1, b0, b1);
					else

					if (proots[fbi] == modulo32) {
						x = B0MOD(modulo32);
						if (x == 0)x = modulo32;
						else {
							x = modmul32(modinv32(x), B1MOD(modulo32));
							if (x > 0)x = modulo32 - x;
						}
					}
					else {
						x = modsub32(A0MOD(modulo32), modmul32(proots[fbi], B0MOD(modulo32)));
						if (x != 0) {
							x = modmul32(asm_modinv32(x), modsub32(modmul32(proots[fbi], B1MOD(modulo32)),
								A1MOD(modulo32)));
						}
						else {

							x = FB[fbi];
						}
					}
					ri_ptr += get_recurrence_info(ri_ptr, FB[fbi], x, FBsize);
				}
#endif

				/*:6*/
#line 121 "lasieve-prepn.w"

#undef B0MOD
#undef B1MOD
#undef A0MOD
#undef A1MOD
			}

			/*:5*/
#line 79 "lasieve-prepn.w"

#undef A1MOD0
#undef A1MOD1
		}
		else {
			u32_t aux;
			absa1 = (u32_t)(-a1);
#define A1MOD0(p) ((aux= absa1%p)> 0 ? p-aux : 0 )
#define A1MOD1(p) (p-absa1)
			/*5:*/
#line 95 "lasieve-prepn.w"

			{
				u32_t fbi, fbp_bound;



#define B0MOD(p) (b0_ul%p)
#define B1MOD(p) (b1_ul%p)
#define A0MOD(p) A0MOD0(p)
#define A1MOD(p) A1MOD0(p)
				fbp_bound = absa1 < absa0 ? absa0 : absa1;
				if (fbp_bound < b0_ul)fbp_bound = b0_ul;
				if (fbp_bound < b1_ul)fbp_bound = b1_ul;

#ifdef AVX512_LASIEVE_SETUP
				for (fbi = 0; (fbi < (fbsz - 16)) && (fbsz >= 16); fbi += 16)/*6:*/
#line 129 "lasieve-prepn.w"

				{
					__m512i x;
					__m512i m32 = _mm512_loadu_si512(&FB[fbi]);
					__m512i pr = _mm512_loadu_si512(&proots[fbi]);
					__m512i zero = _mm512_setzero_epi32();
					uint32_t xm[16];

					if (_mm512_cmpgt_epu32_mask(m32, _mm512_set1_epi32(fbp_bound)) > 0)
						break;

					__m512i vb0 = rem_epu32_x16(_mm512_set1_epi32(b0_ul), m32);
					__m512i vb1 = rem_epu32_x16(_mm512_set1_epi32(b1_ul), m32);
					__m512i vabsa0 = rem_epu32_x16(_mm512_set1_epi32(absa0), m32);
					__m512i vabsa1 = rem_epu32_x16(_mm512_set1_epi32(absa1), m32);

					__mmask16 m1 = _mm512_cmpgt_epu32_mask(vabsa0, zero);
					__mmask16 m2 = _mm512_cmpgt_epu32_mask(vabsa1, zero);

					vabsa0 = _mm512_mask_sub_epi32(vabsa0, m1, m32, vabsa0);
					vabsa1 = _mm512_mask_sub_epi32(vabsa1, m2, m32, vabsa1);

					m1 = _mm512_cmpeq_epu32_mask(pr, m32);

					if (m1 > 0)
					{
						int ii;
						for (ii = 0; ii < 16; ii++)
						{
							if (m1 & (1 << ii))
							{
								modulo32 = FB[fbi + ii];
								u32_t x32 = B0MOD(modulo32);
								if (x32 == 0)x32 = modulo32;
								else {
									x32 = modmul32(modinv32(x32), B1MOD(modulo32));
									if (x32 > 0)x32 = modulo32 - x32;
								}
								xm[ii] = x32;
							}
						}
						x = _mm512_loadu_si512(xm);
					}

					// else:
					// most of the time there will be no proots == 0, but
					// when there are, mask them so we don't overwrite 
					// the computation above.
					m1 = ~m1;
					{
						__m512i t = zero;
						t = modmul32_16(t, m1, pr, vb0, m32);
						x = modsub32_16(x, m1, vabsa0, t, m32);
						__mmask16 m2 = _mm512_cmpgt_epu32_mask(x, zero);
						__mmask16 m1_nonzero = m1;
						m1 = m1 & m2;
						t = modmul32_16(t, m1, pr, vb1, m32);
						t = modsub32_16(t, m1, t, vabsa1, m32);
						x = modinv_16(x, m1, x, m32);
						x = modmul32_16(x, m1, x, t, m32);
						x = _mm512_mask_mov_epi32(x, m1_nonzero & ~m2, m32);
					}

					ri_ptr += get_recurrence_info_16(ri_ptr, m32, x, FBsize);

				}

				_mm256_zeroupper();

				for (; fbi < fbsz && FB[fbi] <= fbp_bound; fbi++)
				{
					u32_t x;
					modulo32 = FB[fbi];
					if (SETUP_REDC_OK(modulo32) && proots[fbi] != modulo32)
						x = setup_root_redc(modulo32, proots[fbi], a0, a1, b0, b1);
					else

					if (proots[fbi] == modulo32) {
						x = B0MOD(modulo32);
						if (x == 0)x = modulo32;
						else {
							x = modmul32(modinv32(x), B1MOD(modulo32));
							if (x > 0)x = modulo32 - x;
						}
					}
					else {
						x = modsub32(A0MOD(modulo32), modmul32(proots[fbi], B0MOD(modulo32)));
						if (x != 0) {
							x = modmul32(asm_modinv32(x), modsub32(modmul32(proots[fbi], B1MOD(modulo32)),
								A1MOD(modulo32)));
						}
						else {

							x = FB[fbi];
						}
					}
					ri_ptr += get_recurrence_info(ri_ptr, FB[fbi], x, FBsize);
				}

#else
				fbi = 0;
#ifdef AVX2_LASIEVE_SETUP
				/* batches of consecutive primes up to the bound (asm/setup-avx2.h);
				   the scalar loop below does the rest */
				for (; fbi + SETUP_AVX2_LANES <= fbsz && FB[fbi + SETUP_AVX2_LANES - 1] <= fbp_bound;
					fbi += SETUP_AVX2_LANES)
					ri_ptr += lasieve_setup_avx2_batch(FB + fbi, proots + fbi, a0, a1, b0, b1, ri_ptr, FBsize);
#endif
				for (; fbi < fbsz && FB[fbi] <= fbp_bound; fbi++)/*6:*/
#line 129 "lasieve-prepn.w"

				{
					u32_t x;
					modulo32 = FB[fbi];
					if (SETUP_REDC_OK(modulo32) && proots[fbi] != modulo32)
						x = setup_root_redc(modulo32, proots[fbi], a0, a1, b0, b1);
					else

					if (proots[fbi] == modulo32) {
						x = B0MOD(modulo32);
						if (x == 0)x = modulo32;
						else {
							x = modmul32(modinv32(x), B1MOD(modulo32));
							if (x > 0)x = modulo32 - x;
						}
					}
					else {
						x = modsub32(A0MOD(modulo32), modmul32(proots[fbi], B0MOD(modulo32)));
						if (x != 0) {
							x = modmul32(asm_modinv32(x), modsub32(modmul32(proots[fbi], B1MOD(modulo32)),
								A1MOD(modulo32)));
						}
						else {

							x = FB[fbi];
						}
					}
					ri_ptr += get_recurrence_info(ri_ptr, FB[fbi], x, FBsize);
				}
#endif


				/*:6*/
#line 108 "lasieve-prepn.w"

#undef A0MOD
#undef A1MOD
#undef B0MOD
#undef B1MOD
#define B0MOD(p) b0_ul
#define B1MOD(p) b1_ul
#define A0MOD(p) A0MOD1(p)
#define A1MOD(p) A1MOD1(p)


#ifdef AVX512_LASIEVE_SETUP
//u32_t count = fbsz;
				for (; (fbi < (fbsz - 16)) && (fbsz >= 16); fbi += 16)/*6:*/
				{
					__m512i x;
					__m512i m32 = _mm512_loadu_si512(&FB[fbi]);
					__m512i pr = _mm512_loadu_si512(&proots[fbi]);
					__mmask16 m1 = _mm512_cmpeq_epu32_mask(pr, m32);
					__m512i vb0 = _mm512_set1_epi32(b0_ul);
					__m512i vb1 = _mm512_set1_epi32(b1_ul);
					__m512i zero = _mm512_setzero_epi32();
					uint32_t xm[16];

					if (m1 > 0)
					{
						int ii;
						for (ii = 0; ii < 16; ii++)
						{
							if (m1 & (1 << ii))
							{
								modulo32 = FB[fbi + ii];
								u32_t x32 = B0MOD(modulo32);
								if (x32 == 0)x32 = modulo32;
								else {
									x32 = modmul32(modinv32(x32), B1MOD(modulo32));
									if (x32 > 0)x32 = modulo32 - x32;
								}
								xm[ii] = x32;
							}
						}
						x = _mm512_loadu_si512(xm);
					}

					// else:
					// most of the time there will be no proots == 0, but
					// when there are, mask them so we don't overwrite 
					// the computation above.
					m1 = ~m1;
					{
						__m512i t = zero;
						t = modmul32_16(t, m1, pr, vb0, m32);
						x = modsub32_16(x, m1, _mm512_sub_epi32(m32, _mm512_set1_epi32(absa0)), t, m32);
						__mmask16 m2 = _mm512_cmpgt_epu32_mask(x, zero);
						__mmask16 m1_nonzero = m1;
						m1 = m1 & m2;
						t = modmul32_16(t, m1, pr, vb1, m32);
						t = modsub32_16(t, m1, t, _mm512_sub_epi32(m32, _mm512_set1_epi32(absa1)), m32);
						x = modinv_16(x, m1, x, m32);
						x = modmul32_16(x, m1, x, t, m32);
						x = _mm512_mask_mov_epi32(x, m1_nonzero & ~m2, m32);
					}

					ri_ptr += get_recurrence_info_16(ri_ptr, m32, x, FBsize);

				}

				_mm256_zeroupper();

				for (; fbi < fbsz; fbi++)
				{
					u32_t x;
					modulo32 = FB[fbi];
					if (SETUP_REDC_OK(modulo32) && proots[fbi] != modulo32)
						x = setup_root_redc(modulo32, proots[fbi], a0, a1, b0, b1);
					else

					if (proots[fbi] == modulo32) {
						x = b0_ul;
						if (x == 0)x = modulo32;
						else {
							x = modmul32(modinv32(x), b1_ul);
							if (x > 0)x = modulo32 - x;
						}
					}
					else {
						x = modsub32(modulo32 - absa0, modmul32(proots[fbi], b0_ul));
						if (x != 0) {
							x = modmul32(asm_modinv32(x), modsub32(modmul32(proots[fbi], b1_ul), modulo32 - absa1));
						}
						else {

							x = FB[fbi];
						}
					}
					ri_ptr += get_recurrence_info(ri_ptr, FB[fbi], x, FBsize);
				}
#else


#ifdef AVX2_LASIEVE_SETUP
				/* batches of consecutive primes below 2^31 (asm/setup-avx2.h);
				   the scalar loop below does the rest */
				for (; fbi + SETUP_AVX2_LANES <= fbsz && FB[fbi + SETUP_AVX2_LANES - 1] < 0x80000000u;
					fbi += SETUP_AVX2_LANES)
					ri_ptr += lasieve_setup_avx2_batch(FB + fbi, proots + fbi, a0, a1, b0, b1, ri_ptr, FBsize);
#endif
				for (; fbi < fbsz; fbi++)/*6:*/
#line 129 "lasieve-prepn.w"

				{
					u32_t x;
					modulo32 = FB[fbi];
					if (SETUP_REDC_OK(modulo32) && proots[fbi] != modulo32)
						x = setup_root_redc(modulo32, proots[fbi], a0, a1, b0, b1);
					else

					if (proots[fbi] == modulo32) {
						x = B0MOD(modulo32);
						if (x == 0)x = modulo32;
						else {
							x = modmul32(modinv32(x), B1MOD(modulo32));
							if (x > 0)x = modulo32 - x;
						}
					}
					else {
						x = modsub32(A0MOD(modulo32), modmul32(proots[fbi], B0MOD(modulo32)));
						if (x != 0) {
							x = modmul32(asm_modinv32(x), modsub32(modmul32(proots[fbi], B1MOD(modulo32)),
								A1MOD(modulo32)));
						}
						else {

							x = FB[fbi];
						}
					}
					ri_ptr += get_recurrence_info(ri_ptr, FB[fbi], x, FBsize);
				}
#endif

				/*:6*/
#line 121 "lasieve-prepn.w"

#undef B0MOD
#undef B1MOD
#undef A0MOD
#undef A1MOD
			}

			/*:5*/
#line 87 "lasieve-prepn.w"

#undef A1MOD0
#undef A1MOD1
		}
	}

}

/*:4*/
