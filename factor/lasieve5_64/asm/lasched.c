/*2:*/
#line 15 "lasched.w"

#include <sys/types.h> 
#include <limits.h> 

#include "siever-config.h"
#include "lasched.h"
#include "../if.h"

#define L1_SIZE (1<<L1_BITS)
#define i_bits (I_bits-1)
#define n_i (1<<i_bits)

#include "../x86-intrin-compat.h"
#ifdef AVX2_LASCHED
#include "sched-avx2.h"
#endif
#include <stdlib.h>


#define U16_SHIFT (CHAR_BIT*sizeof(u16_t))

#ifdef LASCHED_SKIP3
lasched_skip3_t lasched_skip3;
u32_t lasched_trash[32];   /* at most 16 redirected entries per step before the rewind */

/* Divisibility by 3 of a 32-bit x without a division: x * 3^-1 (mod 2^32)
   is x/3 <= 0x55555555 exactly when 3 | x, and larger otherwise. */
#define SKIP3_INV3 0xAAAAAAABu
#define SKIP3_THIRD 0x55555555u

#if defined(AVX512_LASCHED)
/* Lanes whose cell has 3 | gcd(i,j): see lasched.h. */
static inline __mmask16
skip3_mask512(__m512i vij, __m512i vni_m1, __m512i vadd_i, __m512i vadd_j, __mmask16 enable)
{
	__m512i vinv3 = _mm512_set1_epi32(SKIP3_INV3), vthird = _mm512_set1_epi32(SKIP3_THIRD);
	__m512i vi = _mm512_add_epi32(_mm512_and_epi32(vij, vni_m1), vadd_i);
	__m512i vj = _mm512_add_epi32(_mm512_srli_epi32(vij, i_bits), vadd_j);
	__mmask16 m = _mm512_mask_cmple_epu32_mask(enable, _mm512_mullo_epi32(vi, vinv3), vthird);
	return _mm512_mask_cmple_epu32_mask(m, _mm512_mullo_epi32(vj, vinv3), vthird);
}
/* the bucket positions to store through: skipped lanes point at the trash strip */
#define SKIP3_512_BUCKETS(vij) \
	_mm512_mask_mov_epi32((vij), skip3_mask512((vij), vni_m1, vskip_add_i, vskip_add_j, skip_enable), vskip_trash)
#define SKIP3_512_SETUP \
	__m512i vskip_add_i = _mm512_set1_epi32(lasched_skip3.add_i); \
	__m512i vskip_add_j = _mm512_set1_epi32(lasched_skip3.add_j); \
	__m512i vskip_trash = _mm512_set1_epi32(lasched_skip3.trash_strip << L1_BITS); \
	__mmask16 skip_enable = lasched_skip3.enable ? 0xffff : 0;
#endif
#if defined(AVX2_LASCHED)
static inline __m256i
skip3_mask256(__m256i vij, __m256i vni_m1, __m256i vadd_i, __m256i vadd_j, __m256i venable)
{
	__m256i vinv3 = _mm256_set1_epi32(SKIP3_INV3), vthird = _mm256_set1_epi32(SKIP3_THIRD);
	__m256i vi = _mm256_add_epi32(_mm256_and_si256(vij, vni_m1), vadd_i);
	__m256i vj = _mm256_add_epi32(_mm256_srli_epi32(vij, i_bits), vadd_j);
	__m256i m = _mm256_and_si256(sched_avx2_le_epu32(_mm256_mullo_epi32(vi, vinv3), vthird),
		sched_avx2_le_epu32(_mm256_mullo_epi32(vj, vinv3), vthird));
	return _mm256_and_si256(m, venable);
}
#define SKIP3_256_BUCKETS(vij) \
	_mm256_blendv_epi8((vij), vskip_trash, skip3_mask256((vij), vni_m1, vskip_add_i, vskip_add_j, vskip_enable))
#define SKIP3_256_SETUP \
	const __m256i vskip_add_i = _mm256_set1_epi32(lasched_skip3.add_i); \
	const __m256i vskip_add_j = _mm256_set1_epi32(lasched_skip3.add_j); \
	const __m256i vskip_trash = _mm256_set1_epi32(lasched_skip3.trash_strip << L1_BITS); \
	const __m256i vskip_enable = _mm256_set1_epi32(lasched_skip3.enable ? -1 : 0);
#endif
/* rewind the trash bucket after the stores of a step */
#define SKIP3_RESET() (sched_ptr[lasched_skip3.trash_strip] = lasched_trash)
#else
#define SKIP3_512_BUCKETS(vij) (vij)
#define SKIP3_256_BUCKETS(vij) (vij)
#define SKIP3_512_SETUP
#define SKIP3_256_SETUP
#define SKIP3_RESET() ((void)0)
#endif

#ifndef LASCHED_LANES
#define LASCHED_LANES 3   /* fastest on an M3: I14 14.3 s with 2, 14.1 s with 3, 14.6 s with 4 */
#endif

#ifdef CONTIGUOUS_RI
#define RI_OFFSET FBsize
#define RI_OFFSET1 FBsize
#define RI_INCR 1
#else
#define RI_OFFSET 16
#define RI_OFFSET1 1
#define RI_INCR 2
#endif

#ifdef _MSC_VER
// so that I can read the code in MSVC without it being grayed out.
// It will not build in Visual studio.
#define AVX512_LASCHED
#endif


u32_t*ASM_ATTR lasched0(u32_t*,u32_t*,u32_t*,u32_t,u32_t**,u32_t);
u32_t*ASM_ATTR lasched1(u32_t*,u32_t*,u32_t*,u32_t,u32_t**,u32_t);
u32_t*ASM_ATTR lasched2(u32_t*,u32_t*,u32_t*,u32_t,u32_t**,u32_t);
u32_t*ASM_ATTR lasched3(u32_t*,u32_t*,u32_t*,u32_t,u32_t**,u32_t);
u32_t*ASM_ATTR lasched0nt(u32_t*,u32_t*,u32_t*,u32_t,u32_t**,u32_t);
u32_t*ASM_ATTR lasched1nt(u32_t*,u32_t*,u32_t*,u32_t,u32_t**,u32_t);
u32_t*ASM_ATTR lasched2nt(u32_t*,u32_t*,u32_t*,u32_t,u32_t**,u32_t);
u32_t*ASM_ATTR lasched3nt(u32_t*,u32_t*,u32_t*,u32_t,u32_t**,u32_t);

u32_t*ASM_ATTR lasched0_1(u32_t*,u32_t*,u32_t*,u32_t,u32_t**,u32_t);
u32_t*ASM_ATTR lasched1_1(u32_t*,u32_t*,u32_t*,u32_t,u32_t**,u32_t);
u32_t*ASM_ATTR lasched2_1(u32_t*,u32_t*,u32_t*,u32_t,u32_t**,u32_t);
u32_t*ASM_ATTR lasched3_1(u32_t*,u32_t*,u32_t*,u32_t,u32_t**,u32_t);

#if !defined(LASIEVE_X86_ASM) && LASCHED_LANES > 1
/* the first ij of a prime for oddness type ot != 0, as in lasched below */
static inline u32_t
lasched_first_ij(u32_t r0, u32_t r1, u32_t ot, u32_t ot_mask, u32_t ot_tester)
{
	u64_t ij0 = 0;
	if ((r0 & ot_mask) == ot_tester)ij0 = r0;
	else {
		if ((r1 & ot_mask) == (ot_tester ^ n_i))ij0 = r1;
		else {
			if ((r0 & (n_i - 1)) <= (r1 & (n_i - 1)) && r0 <= r1) {
				if ((r0 & (n_i - 1)) == (r1 & (n_i - 1)))ij0 = r1 - r0;
				else ij0 = n_i;
				if (ot != 2)
					Schlendrian("Exceptional situation for oddness type %u ?\n",
						ot);
			}
			else ij0 = (u64_t)r0 + r1;
		}
	}
	return (u32_t)((ij0 + ((~ot_tester) & n_i)) / 2);
}

/* Without x86 assembly (arm64): schedule LASCHED_LANES primes side by side,
   as many groups as fit before ij_ptr_ub; the caller does the rest.  Each
   walk is a short chain with an unpredictable end, and its stores go to
   scattered buckets; several at once overlap both.  ot == 0 continues from
   *ij_ptr, otherwise the first ij comes from the roots. */
static inline void
lasched_lanes(u32_t** ri_p, u32_t** ij_ptr_p, u32_t* ij_ptr_ub, u32_t ij_ub,
	u32_t** sched_ptr, u32_t* fbi_offs_p, u32_t ot, u32_t ot_mask, u32_t ot_tester)
{
	enum { L = LASCHED_LANES };
	u32_t* ri = *ri_p, * ij_ptr = *ij_ptr_p, fbi_offs = *fbi_offs_p;

	while (ij_ptr + L <= ij_ptr_ub) {
		u32_t r0[L], r1[L], a[L], b[L], ijl[L], tag[L];
		int l, all;

		for (l = 0; l < L; l++) {
			r0[l] = ri[l * RI_INCR];
			r1[l] = ri[l * RI_INCR + RI_OFFSET1];
			a[l] = n_i - (r0[l] & (n_i - 1));
			b[l] = n_i - (r1[l] & (n_i - 1));
			ijl[l] = ot == 0 ? ij_ptr[l] : lasched_first_ij(r0[l], r1[l], ot, ot_mask, ot_tester);
			tag[l] = (fbi_offs + l) << U16_SHIFT;
		}
		for (;;) {
			all = 1;
			for (l = 0; l < L; l++) all &= ijl[l] < ij_ub;
			if (!all) break;
			for (l = 0; l < L; l++) {
				u32_t i = ijl[l] & (n_i - 1);
				*(sched_ptr[ijl[l] >> L1_BITS]++) = tag[l] | (ijl[l] & (L1_SIZE - 1));
				ijl[l] += (i < b[l] ? r0[l] : 0) + (i >= a[l] ? r1[l] : 0);
			}
		}
		for (l = 0; l < L; l++) {
			u32_t x = ijl[l];
			while (x < ij_ub) {
				u32_t i = x & (n_i - 1);
				*(sched_ptr[x >> L1_BITS]++) = tag[l] | (x & (L1_SIZE - 1));
				x += (i < b[l] ? r0[l] : 0) + (i >= a[l] ? r1[l] : 0);
			}
			ij_ptr[l] = x - ij_ub;
		}
		ij_ptr += L;
		ri += L * RI_INCR;
		fbi_offs += L;
	}
	*ri_p = ri; *ij_ptr_p = ij_ptr; *fbi_offs_p = fbi_offs;
}
#endif

u32_t*
lasched_1(ri,ij_ptr,ij_ptr_ub,n1_j,sched_ptr,fbi_offs,ot)
u32_t*ri,*ij_ptr,*ij_ptr_ub,n1_j,**sched_ptr,fbi_offs,ot;
{
u32_t ij,ij_ub;
u32_t ot_mask,ot_tester;

ij_ub= n1_j<<i_bits;

printf("does this get called?\n");

#ifndef LASIEVE_X86_ASM
/* never used, and has no C version */
abort();
#else
switch(ot){
case 0:
return lasched0_1(ri,ij_ptr,ij_ptr_ub,n1_j,sched_ptr,fbi_offs);
case 1:
return lasched1_1(ri,ij_ptr,ij_ptr_ub,n1_j,sched_ptr,fbi_offs);
case 2:
return lasched2_1(ri,ij_ptr,ij_ptr_ub,n1_j,sched_ptr,fbi_offs);
default:
return lasched3_1(ri,ij_ptr,ij_ptr_ub,n1_j,sched_ptr,fbi_offs);
}
#endif


/*
10/20/22, brb: after studying the assembly, 
this appears to be exactly the same as lasched, except, 
instead of this:
*(sched_ptr[ij >> L1_BITS]++) = (fbi_offs << U16_SHIFT) | (ij & (L1_SIZE - 1));

we are doing this:
*(sched_ptr[ij >> L1_BITS]++) = (ij & (L1_SIZE - 1));
where sched_ptr[ij >> L1_BITS] is a u16_t pointer, not u32_t.  
It gets incremented by 2 bytes instead of 4 and we only store
the 2-byte masked ij instead of the 32-bit OR'd value above.

for now we will leave it alone because it doesn't ever seem
to get used.

*/


return NULL;
}






u32_t*
lasched(ri,ij_ptr,ij_ptr_ub,n1_j,sched_ptr,fbi_offs,ot,FBsize)
u32_t*ri,*ij_ptr,*ij_ptr_ub,n1_j,**sched_ptr,fbi_offs,ot,FBsize;
{
	u32_t ij, ij_ub;
	u32_t ot_mask, ot_tester;

	ij_ub = n1_j << i_bits;

#ifdef SCHED_NT_BOUND
	if (ij_ub > SCHED_NT_BOUND)
		switch (ot) {
		case 0:
			return lasched0nt(ri, ij_ptr, ij_ptr_ub, n1_j, sched_ptr, fbi_offs);
		case 1:
			return lasched1nt(ri, ij_ptr, ij_ptr_ub, n1_j, sched_ptr, fbi_offs);
		case 2:
			return lasched2nt(ri, ij_ptr, ij_ptr_ub, n1_j, sched_ptr, fbi_offs);
		default:
			return lasched3nt(ri, ij_ptr, ij_ptr_ub, n1_j, sched_ptr, fbi_offs);
		}
#endif
#line 95 "lasched.w"


/* without x86 assembly (arm64) the C loops below do the work */
#if !defined(AVX512_LASCHED) && !defined(AVX2_LASCHED) && defined(LASIEVE_X86_ASM)
	switch (ot) {
	case 0:
		return lasched0(ri, ij_ptr, ij_ptr_ub, n1_j, sched_ptr, fbi_offs);
	case 1:
		return lasched1(ri, ij_ptr, ij_ptr_ub, n1_j, sched_ptr, fbi_offs);
	case 2:
		return lasched2(ri, ij_ptr, ij_ptr_ub, n1_j, sched_ptr, fbi_offs);
	default:
		return lasched3(ri, ij_ptr, ij_ptr_ub, n1_j, sched_ptr, fbi_offs);
	}
#endif


	if (ot == 0)
	{

#if defined(AVX2_LASCHED)
		/* AVX2: 8 primes side by side, the 8-lane form of the AVX-512 fill
		   below (helpers in sched-avx2.h).  A lane whose walk has left the
		   strip (ij >= ij_ub) is frozen by vdone; the group ends when every
		   lane is done.  The scalar loop after the vector blocks handles the
		   fewer than 8 primes that remain. */
		{
			const __m256i vni = _mm256_set1_epi32(n_i);
			const __m256i vni_m1 = _mm256_set1_epi32(n_i - 1);
			const __m256i vL1m1 = _mm256_set1_epi32(L1_SIZE - 1);
			const __m256i vub = _mm256_set1_epi32(ij_ub);
			const __m256i vlane = _mm256_set_epi32(7, 6, 5, 4, 3, 2, 1, 0);
			SKIP3_256_SETUP
			u32_t memsched[8], memij[8];

			while (ij_ptr + 8 <= ij_ptr_ub) {
				__m256i vri1, vri2, va, vb, vij, vtag, vdone;
				u32_t mij;

				sched_avx2_load_ri(ri, RI_OFFSET, &vri1, &vri2);
				va = _mm256_sub_epi32(vni, _mm256_and_si256(vri1, vni_m1));
				vb = _mm256_sub_epi32(vni, _mm256_and_si256(vri2, vni_m1));
				vij = _mm256_loadu_si256((const __m256i*)ij_ptr);
				vtag = _mm256_slli_epi32(_mm256_add_epi32(_mm256_set1_epi32(fbi_offs), vlane), U16_SHIFT);
				vdone = sched_avx2_ge_epu32(vij, vub);
				mij = sched_avx2_movemask(vdone) ^ 0xff;

				/* all 8 lanes still in the strip: unrolled stores */
				while (mij == 0xff) {
					_mm256_storeu_si256((__m256i*)memsched,
						_mm256_or_si256(vtag, _mm256_and_si256(vij, vL1m1)));
					_mm256_storeu_si256((__m256i*)memij, SKIP3_256_BUCKETS(vij));
					*(sched_ptr[memij[0] >> L1_BITS]++) = memsched[0];
					*(sched_ptr[memij[1] >> L1_BITS]++) = memsched[1];
					*(sched_ptr[memij[2] >> L1_BITS]++) = memsched[2];
					*(sched_ptr[memij[3] >> L1_BITS]++) = memsched[3];
					*(sched_ptr[memij[4] >> L1_BITS]++) = memsched[4];
					*(sched_ptr[memij[5] >> L1_BITS]++) = memsched[5];
					*(sched_ptr[memij[6] >> L1_BITS]++) = memsched[6];
					*(sched_ptr[memij[7] >> L1_BITS]++) = memsched[7];
					SKIP3_RESET();
					vij = sched_avx2_step(vij, vdone, vni_m1, va, vb, vri1, vri2);
					vdone = sched_avx2_ge_epu32(vij, vub);
					mij = sched_avx2_movemask(vdone) ^ 0xff;
				}
				/* some lanes done: store only the active ones */
				while (mij) {
					u32_t m = mij;
					_mm256_storeu_si256((__m256i*)memsched,
						_mm256_or_si256(vtag, _mm256_and_si256(vij, vL1m1)));
					_mm256_storeu_si256((__m256i*)memij, SKIP3_256_BUCKETS(vij));
					while (m) {
						int id = _tzcnt_u32(m);
						*(sched_ptr[memij[id] >> L1_BITS]++) = memsched[id];
						m = _blsr_u32(m);
					}
					SKIP3_RESET();
					vij = sched_avx2_step(vij, vdone, vni_m1, va, vb, vri1, vri2);
					vdone = sched_avx2_ge_epu32(vij, vub);
					mij = sched_avx2_movemask(vdone) ^ 0xff;
				}
				ri += RI_INCR * 8;
				_mm256_storeu_si256((__m256i*)ij_ptr, _mm256_sub_epi32(vij, vub));
				ij_ptr += 8;
				fbi_offs += 8;
			}
		}
#endif
#if defined(AVX512_LASCHED)
		__m512i zero = _mm512_set1_epi32(0);
		__m512i vni = _mm512_set1_epi32(n_i);
		__m512i vni_m1 = _mm512_set1_epi32(n_i - 1);
		__m512i vL1m1 = _mm512_set1_epi32((L1_SIZE)-1);
		__m512i vfbi_offs = _mm512_set1_epi32(fbi_offs);
		__m512i vfbi_incr = _mm512_set_epi32(15, 14, 13, 12, 11, 10, 9, 8, 7, 6, 5, 4, 3, 2, 1, 0);
		SKIP3_512_SETUP
		vfbi_offs = _mm512_add_epi32(vfbi_offs, vfbi_incr);
		vfbi_offs = _mm512_slli_epi32(vfbi_offs, U16_SHIFT);

		while (ij_ptr + 16 < ij_ptr_ub) {

			__m512i vri1 = _mm512_loadu_si512(ri);
			__m512i vri2 = _mm512_loadu_si512(ri + RI_OFFSET);
#ifndef CONTIGUOUS_RI
			// the compress/align is only necessary because ri is not
			// arranged well for this type of processing.  Next thing
			// to do might be to fix that.
			// After fixing it, it turns out not to matter.  The compresses/aligns
			// are apparently not a bottleneck.  In fact it is maybe slightly
			// slower this way... maybe because of the distance between ri
			// and ri+FBsize
			__m512i vri1a = _mm512_mask_compress_epi32(zero, 0x5555, vri1);
			__m512i vri1b = _mm512_mask_compress_epi32(zero, 0xaaaa, vri1);
			__m512i vri2a = _mm512_mask_compress_epi32(zero, 0x5555, vri2);
			__m512i vri2b = _mm512_mask_compress_epi32(zero, 0xaaaa, vri2);
			vri1 = _mm512_mask_alignr_epi32(vri1a, 0xff00, vri2a, zero, 8);
			vri2 = _mm512_mask_alignr_epi32(vri1b, 0xff00, vri2b, zero, 8);
#endif

			__m512i va = _mm512_sub_epi32(vni, _mm512_and_epi32(vri1, vni_m1));
			__m512i vb = _mm512_sub_epi32(vni, _mm512_and_epi32(vri2, vni_m1));
			__m512i vij = _mm512_loadu_si512(ij_ptr);

			__mmask16 mij = _mm512_cmplt_epu32_mask(vij, _mm512_set1_epi32(ij_ub));
			u32_t memsched[16];
			u32_t memij[16];

#if 1
			while (mij == 0xffff) {

				__m512i vsched = _mm512_or_epi32(vfbi_offs, _mm512_and_epi32(vij, vL1m1));

				_mm512_storeu_si512(memsched, vsched);
				_mm512_storeu_si512(memij, SKIP3_512_BUCKETS(vij));

				*(sched_ptr[memij[0] >> L1_BITS]++) = memsched[0];
				*(sched_ptr[memij[1] >> L1_BITS]++) = memsched[1];
				*(sched_ptr[memij[2] >> L1_BITS]++) = memsched[2];
				*(sched_ptr[memij[3] >> L1_BITS]++) = memsched[3];
				*(sched_ptr[memij[4] >> L1_BITS]++) = memsched[4];
				*(sched_ptr[memij[5] >> L1_BITS]++) = memsched[5];
				*(sched_ptr[memij[6] >> L1_BITS]++) = memsched[6];
				*(sched_ptr[memij[7] >> L1_BITS]++) = memsched[7];
				*(sched_ptr[memij[8] >> L1_BITS]++) = memsched[8];
				*(sched_ptr[memij[9] >> L1_BITS]++) = memsched[9];
				*(sched_ptr[memij[10] >> L1_BITS]++) = memsched[10];
				*(sched_ptr[memij[11] >> L1_BITS]++) = memsched[11];
				*(sched_ptr[memij[12] >> L1_BITS]++) = memsched[12];
				*(sched_ptr[memij[13] >> L1_BITS]++) = memsched[13];
				*(sched_ptr[memij[14] >> L1_BITS]++) = memsched[14];
				*(sched_ptr[memij[15] >> L1_BITS]++) = memsched[15];

				SKIP3_RESET();
				__m512i vi = _mm512_and_epi32(vij, vni_m1);
				__mmask16 mib = _mm512_mask_cmplt_epu32_mask(mij, vi, vb);
				__mmask16 mia = _mm512_mask_cmpge_epu32_mask(mij, vi, va);

				vij = _mm512_mask_add_epi32(vij, mib, vij, vri1);
				vij = _mm512_mask_add_epi32(vij, mia, vij, vri2);
				mij = _mm512_cmplt_epu32_mask(vij, _mm512_set1_epi32(ij_ub));
			}
#endif
			while (mij > 0) {

				__m512i vsched = _mm512_or_epi32(vfbi_offs, _mm512_and_epi32(vij, vL1m1));

				_mm512_storeu_si512(memsched, vsched);
				_mm512_storeu_si512(memij, SKIP3_512_BUCKETS(vij));

				u32_t m = mij;
				while (m > 0)
				{
					int id = _tzcnt_u32(m);
					*(sched_ptr[memij[id] >> L1_BITS]++) = memsched[id];
					m = _blsr_u32(m);
				}

				SKIP3_RESET();
				__m512i vi = _mm512_and_epi32(vij, vni_m1);
				__mmask16 mib = _mm512_mask_cmplt_epu32_mask(mij, vi, vb);
				__mmask16 mia = _mm512_mask_cmpge_epu32_mask(mij, vi, va);

				vij = _mm512_mask_add_epi32(vij, mib, vij, vri1);
				vij = _mm512_mask_add_epi32(vij, mia, vij, vri2);
				mij = _mm512_cmplt_epu32_mask(vij, _mm512_set1_epi32(ij_ub));
			}

			ri += (RI_INCR * 16);
			_mm512_storeu_si512(ij_ptr, _mm512_sub_epi32(vij, _mm512_set1_epi32(ij_ub)));
			ij_ptr += 16;
			fbi_offs += 16;

			vfbi_offs = _mm512_set1_epi32(fbi_offs);
			vfbi_offs = _mm512_add_epi32(vfbi_offs, vfbi_incr);
			vfbi_offs = _mm512_slli_epi32(vfbi_offs, U16_SHIFT);
		}
#endif

#if !defined(LASIEVE_X86_ASM) && LASCHED_LANES > 1
		lasched_lanes(&ri, &ij_ptr, ij_ptr_ub, ij_ub, sched_ptr, &fbi_offs, 0, 0, 0);
#endif
		while (ij_ptr < ij_ptr_ub) {
			u16_t a, b;

			a = n_i - (ri[0] & (n_i - 1));
			b = n_i - (ri[RI_OFFSET1] & (n_i - 1));

			ij = *ij_ptr;

			/* the two steps in locals and without branches: they are close
			   to random, and the stores through sched might alias ri */
			u32_t r0 = ri[0], r1 = ri[RI_OFFSET1];
			while (ij < ij_ub) {
				u16_t i;

				*(sched_ptr[ij >> L1_BITS]++) = (fbi_offs << U16_SHIFT) | (ij & (L1_SIZE - 1));
				i = ij & (n_i - 1);
				ij += (i < b ? r0 : 0) + (i >= a ? r1 : 0);
			}
			ri += RI_INCR;
			*(ij_ptr++) = ij - ij_ub;
			fbi_offs++;
		}

	}
	else
	{
		ot_tester = (ot & 1) | ((ot & 2) << (i_bits - 1));
		ot_mask = n_i | 1;

#if defined(AVX2_LASCHED)
		/* AVX2: 8 primes side by side, the 8-lane form of the AVX-512 fill
		   below (helpers in sched-avx2.h).  A lane whose walk has left the
		   strip (ij >= ij_ub) is frozen by vdone; the group ends when every
		   lane is done.  The scalar loop after the vector blocks handles the
		   fewer than 8 primes that remain. */
		{
			const __m256i vni = _mm256_set1_epi32(n_i);
			const __m256i vni_m1 = _mm256_set1_epi32(n_i - 1);
			const __m256i vL1m1 = _mm256_set1_epi32(L1_SIZE - 1);
			const __m256i vub = _mm256_set1_epi32(ij_ub);
			const __m256i vlane = _mm256_set_epi32(7, 6, 5, 4, 3, 2, 1, 0);
			SKIP3_256_SETUP
			const __m256i vot_tester = _mm256_set1_epi32(ot_tester);
			const __m256i vot_mask = _mm256_set1_epi32(ot_mask);
			u32_t memsched[8], memij[8];

			while (ij_ptr + 8 <= ij_ptr_ub) {
				__m256i vri1, vri2, va, vb, vij, vtag, vdone;
				u32_t mij;

				sched_avx2_load_ri(ri, RI_OFFSET, &vri1, &vri2);
				va = _mm256_sub_epi32(vni, _mm256_and_si256(vri1, vni_m1));
				vb = _mm256_sub_epi32(vni, _mm256_and_si256(vri2, vni_m1));
				vij = sched_avx2_first_ij(vri1, vri2, vni, vni_m1, vot_mask, vot_tester);
				vtag = _mm256_slli_epi32(_mm256_add_epi32(_mm256_set1_epi32(fbi_offs), vlane), U16_SHIFT);
				vdone = sched_avx2_ge_epu32(vij, vub);
				mij = sched_avx2_movemask(vdone) ^ 0xff;

				/* all 8 lanes still in the strip: unrolled stores */
				while (mij == 0xff) {
					_mm256_storeu_si256((__m256i*)memsched,
						_mm256_or_si256(vtag, _mm256_and_si256(vij, vL1m1)));
					_mm256_storeu_si256((__m256i*)memij, SKIP3_256_BUCKETS(vij));
					*(sched_ptr[memij[0] >> L1_BITS]++) = memsched[0];
					*(sched_ptr[memij[1] >> L1_BITS]++) = memsched[1];
					*(sched_ptr[memij[2] >> L1_BITS]++) = memsched[2];
					*(sched_ptr[memij[3] >> L1_BITS]++) = memsched[3];
					*(sched_ptr[memij[4] >> L1_BITS]++) = memsched[4];
					*(sched_ptr[memij[5] >> L1_BITS]++) = memsched[5];
					*(sched_ptr[memij[6] >> L1_BITS]++) = memsched[6];
					*(sched_ptr[memij[7] >> L1_BITS]++) = memsched[7];
					SKIP3_RESET();
					vij = sched_avx2_step(vij, vdone, vni_m1, va, vb, vri1, vri2);
					vdone = sched_avx2_ge_epu32(vij, vub);
					mij = sched_avx2_movemask(vdone) ^ 0xff;
				}
				/* some lanes done: store only the active ones */
				while (mij) {
					u32_t m = mij;
					_mm256_storeu_si256((__m256i*)memsched,
						_mm256_or_si256(vtag, _mm256_and_si256(vij, vL1m1)));
					_mm256_storeu_si256((__m256i*)memij, SKIP3_256_BUCKETS(vij));
					while (m) {
						int id = _tzcnt_u32(m);
						*(sched_ptr[memij[id] >> L1_BITS]++) = memsched[id];
						m = _blsr_u32(m);
					}
					SKIP3_RESET();
					vij = sched_avx2_step(vij, vdone, vni_m1, va, vb, vri1, vri2);
					vdone = sched_avx2_ge_epu32(vij, vub);
					mij = sched_avx2_movemask(vdone) ^ 0xff;
				}
				ri += RI_INCR * 8;
				_mm256_storeu_si256((__m256i*)ij_ptr, _mm256_sub_epi32(vij, vub));
				ij_ptr += 8;
				fbi_offs += 8;
			}
		}
#endif
#if defined(AVX512_LASCHED)
		__m512i vot_tester = _mm512_set1_epi32(ot_tester);
		__m512i vot_mask = _mm512_set1_epi32(ot_mask);
		__m512i zero = _mm512_set1_epi32(0);
		__m512i vni = _mm512_set1_epi32(n_i);
		__m512i vni_m1 = _mm512_set1_epi32(n_i - 1);
		__m512i vL1m1 = _mm512_set1_epi32(L1_SIZE - 1);
		__m512i vfbi_offs = _mm512_set1_epi32(fbi_offs);
		__m512i vfbi_incr = _mm512_set_epi32(15, 14, 13, 12, 11, 10, 9, 8, 7, 6, 5, 4, 3, 2, 1, 0);
		SKIP3_512_SETUP
		vfbi_offs = _mm512_add_epi32(vfbi_offs, vfbi_incr);
		vfbi_offs = _mm512_slli_epi32(vfbi_offs, U16_SHIFT);

		while (ij_ptr + 16 < ij_ptr_ub) {

			__m512i vri1 = _mm512_loadu_si512(ri);
			__m512i vri2 = _mm512_loadu_si512(ri + RI_OFFSET);
#ifndef CONTIGUOUS_RI
			__m512i vri1a = _mm512_mask_compress_epi32(zero, 0x5555, vri1);
			__m512i vri1b = _mm512_mask_compress_epi32(zero, 0xaaaa, vri1);
			__m512i vri2a = _mm512_mask_compress_epi32(zero, 0x5555, vri2);
			__m512i vri2b = _mm512_mask_compress_epi32(zero, 0xaaaa, vri2);
			vri1 = _mm512_mask_alignr_epi32(vri1a, 0xff00, vri2a, zero, 8);
			vri2 = _mm512_mask_alignr_epi32(vri1b, 0xff00, vri2b, zero, 8);
#endif
			__m512i va = _mm512_sub_epi32(vni, _mm512_and_epi32(vri1, vni_m1));
			__m512i vb = _mm512_sub_epi32(vni, _mm512_and_epi32(vri2, vni_m1));
			u32_t memsched[16];
			u32_t memij[16];
			__m512i vij = zero;

			__mmask16 mri0 = _mm512_cmpeq_epu32_mask(vot_tester, _mm512_and_epi32(vri1, vot_mask));
			__mmask16 mri1 = _mm512_cmpeq_epu32_mask(
				_mm512_xor_epi32(vot_tester, vni), _mm512_and_epi32(vri2, vot_mask));
			__mmask16 mri2 = _mm512_cmple_epu32_mask(_mm512_and_epi32(vri1, vni_m1),
				_mm512_and_epi32(vri2, vni_m1));
			__mmask16 mri3 = _mm512_cmple_epu32_mask(vri1, vri2);
			__mmask16 mri4 = _mm512_cmpeq_epu32_mask(_mm512_and_epi32(vri1, vni_m1),
				_mm512_and_epi32(vri2, vni_m1));

			vij = _mm512_mask_mov_epi32(vij, mri0, vri1);
			vij = _mm512_mask_mov_epi32(vij, (~mri0) & mri1, vri2);
			vij = _mm512_mask_mov_epi32(vij, (~mri0) & (~mri1) & mri2 & mri3 & mri4, _mm512_sub_epi32(vri2, vri1));
			vij = _mm512_mask_mov_epi32(vij, (~mri0) & (~mri1) & mri2 & mri3 & (~mri4), vni);
			vij = _mm512_mask_mov_epi32(vij, (~mri0) & (~mri1) & ((~mri2) | (~mri3)), _mm512_add_epi32(vri2, vri1));
			vij = _mm512_srli_epi32(_mm512_add_epi32(vij, _mm512_andnot_epi32(vot_tester, vni)), 1);

			// Case D above is ij = ri[0]+ri[1].  With -J 16 both recurrence
			// vectors can be "tall" (s,t ~ 2^16), so that u32 sum can exceed
			// 2^32 and wrap, giving a bogus in-range ij and a phantom sieve hit
			// (the source of the "td" warnings).  The halved value (ij+e)/2
			// still fits in u32, so recompute the Case D lanes overflow-free
			// via the average (a+b)/2 = (a&b)+((a^b)>>1), plus e/2 (e is even).
			{
				__mmask16 mD = (~mri0) & (~mri1) & ((~mri2) | (~mri3));
				__m512i ve = _mm512_andnot_epi32(vot_tester, vni);
				__m512i vijD = _mm512_add_epi32(
					_mm512_add_epi32(_mm512_and_epi32(vri1, vri2),
						_mm512_srli_epi32(_mm512_xor_epi32(vri1, vri2), 1)),
					_mm512_srli_epi32(ve, 1));
				vij = _mm512_mask_mov_epi32(vij, mD, vijD);
			}

			__mmask16 mij = _mm512_cmplt_epu32_mask(vij, _mm512_set1_epi32(ij_ub));

#if 1
			while (mij == 0xffff) {
				__m512i vsched = _mm512_or_epi32(vfbi_offs, _mm512_and_epi32(vij, vL1m1));

				_mm512_storeu_si512(memsched, vsched);
				_mm512_storeu_si512(memij, SKIP3_512_BUCKETS(vij));

				*(sched_ptr[memij[0] >> L1_BITS]++) = memsched[0];
				*(sched_ptr[memij[1] >> L1_BITS]++) = memsched[1];
				*(sched_ptr[memij[2] >> L1_BITS]++) = memsched[2];
				*(sched_ptr[memij[3] >> L1_BITS]++) = memsched[3];
				*(sched_ptr[memij[4] >> L1_BITS]++) = memsched[4];
				*(sched_ptr[memij[5] >> L1_BITS]++) = memsched[5];
				*(sched_ptr[memij[6] >> L1_BITS]++) = memsched[6];
				*(sched_ptr[memij[7] >> L1_BITS]++) = memsched[7];
				*(sched_ptr[memij[8] >> L1_BITS]++) = memsched[8];
				*(sched_ptr[memij[9] >> L1_BITS]++) = memsched[9];
				*(sched_ptr[memij[10] >> L1_BITS]++) = memsched[10];
				*(sched_ptr[memij[11] >> L1_BITS]++) = memsched[11];
				*(sched_ptr[memij[12] >> L1_BITS]++) = memsched[12];
				*(sched_ptr[memij[13] >> L1_BITS]++) = memsched[13];
				*(sched_ptr[memij[14] >> L1_BITS]++) = memsched[14];
				*(sched_ptr[memij[15] >> L1_BITS]++) = memsched[15];

				SKIP3_RESET();
				__m512i vi = _mm512_and_epi32(vij, vni_m1);
				__mmask16 mib = _mm512_mask_cmplt_epu32_mask(mij, vi, vb);
				__mmask16 mia = _mm512_mask_cmpge_epu32_mask(mij, vi, va);

				vij = _mm512_mask_add_epi32(vij, mib, vij, vri1);
				vij = _mm512_mask_add_epi32(vij, mia, vij, vri2);
				mij = _mm512_cmplt_epu32_mask(vij, _mm512_set1_epi32(ij_ub));
			}
#endif
			while (mij > 0) {
				__m512i vsched = _mm512_or_epi32(vfbi_offs, _mm512_and_epi32(vij, vL1m1));

				_mm512_storeu_si512(memsched, vsched);
				_mm512_storeu_si512(memij, SKIP3_512_BUCKETS(vij));

				u32_t m = mij;
				while (m > 0)
				{
					int id = _tzcnt_u32(m);
					*(sched_ptr[memij[id] >> L1_BITS]++) = memsched[id];

					// attempt to store directly from the vector.  slower.
					//u32_t* ptr = sched_ptr[memij[id] >> L1_BITS]++;
					//_mm512_mask_storeu_epi32(ptr - id, 1<<id, vsched);
					m = _blsr_u32(m);
				}

				SKIP3_RESET();
				__m512i vi = _mm512_and_epi32(vij, vni_m1);
				__mmask16 mib = _mm512_mask_cmplt_epu32_mask(mij, vi, vb);
				__mmask16 mia = _mm512_mask_cmpge_epu32_mask(mij, vi, va);

				vij = _mm512_mask_add_epi32(vij, mib, vij, vri1);
				vij = _mm512_mask_add_epi32(vij, mia, vij, vri2);
				mij = _mm512_cmplt_epu32_mask(vij, _mm512_set1_epi32(ij_ub));
			}

			ri += (RI_INCR * 16);
			_mm512_storeu_si512(ij_ptr, _mm512_sub_epi32(vij, _mm512_set1_epi32(ij_ub)));
			ij_ptr += 16;
			fbi_offs += 16;

			vfbi_offs = _mm512_set1_epi32(fbi_offs);
			vfbi_offs = _mm512_add_epi32(vfbi_offs, vfbi_incr);
			vfbi_offs = _mm512_slli_epi32(vfbi_offs, U16_SHIFT);
		}
#endif

#if !defined(LASIEVE_X86_ASM) && LASCHED_LANES > 1
		lasched_lanes(&ri, &ij_ptr, ij_ptr_ub, ij_ub, sched_ptr, &fbi_offs, ot, ot_mask, ot_tester);
#endif
		while (ij_ptr < ij_ptr_ub) {
			u16_t a, b;

			a = n_i - (ri[0] & (n_i - 1));
			b = n_i - (ri[RI_OFFSET1] & (n_i - 1));

#line 102 "lasched.w"

			{
				// ij0 holds the pre-halving value in 64 bits: the Case D
				// branch (ri[0]+ri[1]) can exceed 2^32 with -J 16, and halving
				// in u32 after a wrap yields a bogus in-range ij (phantom hit /
				// "td" warning).  The halved result still fits in u32.
				u64_t ij0 = 0;
				if ((ri[0] & ot_mask) == ot_tester)ij0 = ri[0];
				else {
					if ((ri[RI_OFFSET1] & ot_mask) == (ot_tester ^ n_i))ij0 = ri[RI_OFFSET1];
					else {
						if ((ri[0] & (n_i - 1)) <= (ri[RI_OFFSET1] & (n_i - 1)) && ri[0] <= ri[RI_OFFSET1]) {


							if ((ri[0] & (n_i - 1)) == (ri[RI_OFFSET1] & (n_i - 1)))ij0 = ri[RI_OFFSET1] - ri[0];
							else ij0 = n_i;
							if (ot != 2)
								Schlendrian("Exceptional situation for oddness type %u ?\n",
									ot);
						}
						else ij0 = (u64_t)ri[0] + ri[RI_OFFSET1];
					}
				}
				ij = (u32_t)((ij0 + ((~ot_tester) & n_i)) / 2);
			}/*:3*/
#line 85 "lasched.w"

			/* the two steps in locals and without branches: they are close
			   to random, and the stores through sched might alias ri */
			u32_t r0 = ri[0], r1 = ri[RI_OFFSET1];
			while (ij < ij_ub) {
				u16_t i;

				*(sched_ptr[ij >> L1_BITS]++) = (fbi_offs << U16_SHIFT) | (ij & (L1_SIZE - 1));
				i = ij & (n_i - 1);
				ij += (i < b ? r0 : 0) + (i >= a ? r1 : 0);
			}
			ri += RI_INCR;
			*(ij_ptr++) = ij - ij_ub;
			fbi_offs++;
		}

	}
	return ri;
}

/*:2*/
