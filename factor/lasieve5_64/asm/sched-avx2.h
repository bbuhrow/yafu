/* sched-avx2.h: helpers shared by the AVX2 (8-lane) bucket fill in
   lasched.c and medsched.c.

   The AVX-512 fill (AVX512_LASCHED) walks 16 primes side by side with
   mask registers.  AVX2 has no mask registers and no unsigned 32-bit
   compares, so the same walk is written here with 8 lanes, vector masks
   (all ones / all zeros per lane) and min/max tricks for the unsigned
   compares.  Only included when AVX2_LASCHED is defined, which needs a
   compiler target with AVX2 (the x86-64-v3 flavour). */
#ifndef SCHED_AVX2_H
#define SCHED_AVX2_H

#include <immintrin.h>

/* a >= b, unsigned, as a lane mask: max(a,b) == a. */
static inline __m256i sched_avx2_ge_epu32(__m256i a, __m256i b)
{
	return _mm256_cmpeq_epi32(_mm256_max_epu32(a, b), a);
}

/* a <= b, unsigned, as a lane mask: max(a,b) == b. */
static inline __m256i sched_avx2_le_epu32(__m256i a, __m256i b)
{
	return _mm256_cmpeq_epi32(_mm256_max_epu32(a, b), b);
}

/* The lane bits of a mask vector: bit k set iff lane k is all ones. */
static inline u32_t sched_avx2_movemask(__m256i m)
{
	return (u32_t)_mm256_movemask_ps(_mm256_castsi256_ps(m));
}

/* Load the recurrence vectors of 8 primes: *r0 gets ri[0] of each prime,
   *r1 gets ri[1].  Without CONTIGUOUS_RI the pairs are interleaved in
   memory (r0,r1,r0,r1,...; RI_INCR 2), so two 8-lane loads are
   de-interleaved: vpermd puts the even lanes of each load in its low
   half and the odd lanes in its high half, then the halves are paired.
   With CONTIGUOUS_RI the two vectors are FBsize apart and load directly. */
static inline void sched_avx2_load_ri(const u32_t* ri, u32_t ri_offset,
	__m256i* r0, __m256i* r1)
{
#ifdef CONTIGUOUS_RI
	*r0 = _mm256_loadu_si256((const __m256i*)ri);
	*r1 = _mm256_loadu_si256((const __m256i*)(ri + ri_offset));
#else
	const __m256i deint = _mm256_set_epi32(7, 5, 3, 1, 6, 4, 2, 0);
	__m256i lo = _mm256_permutevar8x32_epi32(_mm256_loadu_si256((const __m256i*)ri), deint);
	__m256i hi = _mm256_permutevar8x32_epi32(_mm256_loadu_si256((const __m256i*)(ri + 8)), deint);
	(void)ri_offset;
	*r0 = _mm256_permute2x128_si256(lo, hi, 0x20);   /* low halves: the r0 */
	*r1 = _mm256_permute2x128_si256(lo, hi, 0x31);   /* high halves: the r1 */
#endif
}

/* One step of the lattice walk for the lanes not yet past the bound:
   ij += (i < b ? r0 : 0) + (i >= a ? r1 : 0) with i = ij & (n_i - 1).
   a, b, i are below n_i < 2^31, so signed compares are exact there.
   vdone marks the lanes already past the bound; they must not move. */
static inline __m256i sched_avx2_step(__m256i vij, __m256i vdone,
	__m256i vni_m1, __m256i va, __m256i vb, __m256i vr0, __m256i vr1)
{
	__m256i vi = _mm256_and_si256(vij, vni_m1);
	__m256i step = _mm256_add_epi32(
		_mm256_and_si256(_mm256_cmpgt_epi32(vb, vi), vr0),      /* i < b  */
		_mm256_andnot_si256(_mm256_cmpgt_epi32(va, vi), vr1));  /* i >= a */
	return _mm256_add_epi32(vij, _mm256_andnot_si256(vdone, step));
}

/* The first ij of each of 8 primes for oddness type ot != 0, the vector
   form of the scalar case analysis in lasched/medsched (cases A..D):
     A: (r0 & ot_mask) == ot_tester            -> r0
     B: (r1 & ot_mask) == (ot_tester ^ n_i)    -> r1
     C: i0 <= i1 and r0 <= r1                  -> i0 == i1 ? r1 - r0 : n_i
     D: otherwise                              -> r0 + r1
   followed by ij = (ij + e) / 2 with e = ~ot_tester & n_i.  Case D can
   exceed 2^32 before the halving (both vectors "tall" with -J 16), so it
   is computed as floor((r0 + r1) / 2) + e / 2 = (r0 & r1) + ((r0 ^ r1)
   >> 1) + (e >> 1), which never wraps (e is even).  The Schlendrian check
   of the scalar code for case C with ot != 2 is left to the scalar tail,
   as in the AVX-512 fill. */
static inline __m256i sched_avx2_first_ij(__m256i vr0, __m256i vr1,
	__m256i vni, __m256i vni_m1, __m256i vot_mask, __m256i vot_tester)
{
	__m256i ve = _mm256_andnot_si256(vot_tester, vni);
	__m256i i0 = _mm256_and_si256(vr0, vni_m1), i1 = _mm256_and_si256(vr1, vni_m1);
	__m256i mA = _mm256_cmpeq_epi32(_mm256_and_si256(vr0, vot_mask), vot_tester);
	__m256i mB = _mm256_cmpeq_epi32(_mm256_and_si256(vr1, vot_mask),
		_mm256_xor_si256(vot_tester, vni));
	__m256i mC = _mm256_and_si256(sched_avx2_le_epu32(i0, i1), sched_avx2_le_epu32(vr0, vr1));
	__m256i mEq = _mm256_cmpeq_epi32(i0, i1);
	__m256i vC = _mm256_blendv_epi8(vni, _mm256_sub_epi32(vr1, vr0), mEq);
	__m256i vD = _mm256_add_epi32(
		_mm256_add_epi32(_mm256_and_si256(vr0, vr1),
			_mm256_srli_epi32(_mm256_xor_si256(vr0, vr1), 1)),
		_mm256_srli_epi32(ve, 1));
	__m256i vij = _mm256_blendv_epi8(vD, _mm256_srli_epi32(_mm256_add_epi32(vC, ve), 1), mC);
	vij = _mm256_blendv_epi8(vij, _mm256_srli_epi32(_mm256_add_epi32(vr1, ve), 1), mB);
	vij = _mm256_blendv_epi8(vij, _mm256_srli_epi32(_mm256_add_epi32(vr0, ve), 1), mA);
	return vij;
}

#endif
