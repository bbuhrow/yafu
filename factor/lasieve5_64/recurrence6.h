/*8:*/
#line 126 "recurrence6.w"

#include "asm/siever-config.h"
#include "x86-intrin-compat.h"

void rec_info_init(u32_t A, u32_t ub);
u32_t get_recurrence_info(u32_t* res_ptr, u32_t p, u32_t r, u32_t FBsize);
/* lanes of the lockstep lattice setup (lasieve-prepn.c, recurrence6.c) */
#ifndef SETUP_LANES
#define SETUP_LANES 8
#endif
u32_t get_recurrence_info_n(u32_t* res_ptr, const u32_t* p, const u32_t* r, u32_t FBsize);

//ASM_ATTR

#ifdef AVX512_LASIEVE_SETUP
u32_t get_recurrence_info_16(u32_t* res_ptr, __m512i p, __m512i r, u32_t FBsize);
#endif
#ifdef AVX2_LASIEVE_SETUP
/* SETUP_AVX2_LANES primes at once (asm/setup-avx2.h) */
u32_t get_recurrence_info_avx2(u32_t* res_ptr, const u32_t* p, const u32_t* x, u32_t FBsize);
#endif

/*:8*/
