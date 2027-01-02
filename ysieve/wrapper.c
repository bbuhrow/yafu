/*
MIT License

Copyright (c) 2021 Ben Buhrow

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
*/

#include <stdio.h>		// must be above gmp.h (and thus also soe.h) for it to have gmp_fprintf
#include <inttypes.h>
#include "soe.h"
#include "soe_impl.h"
#include "gmp.h"
#include "ytools.h"
#include <stdint.h>
#include <stdlib.h>
#include <errno.h>
#include <string.h>
#include <math.h>
#include "threadpool.h"
#if 1 //USE_AVX512F
#include "tinyprp.h"
#endif
#include "gmp_u64_xface.h"
#include "mpz_aprcl.h"

// known issues:
// sieve_to_depth crashes with offsets too big (somewhere above 2^80)
// sieve_to_depth with analysis=2, numclasses=480 and computing PRPs is *way* too slow,
//      something is wrong.  compared to numclasses=48, which seems normal.  same
//		number of candidates in both cases... weird.  Could be a threading thing; 
//		computing PRPs with one thread seems about the same speed for each numclasses.
//		"2^70" "2^70+10^11" -v -v -v -t 8 -p 1000000000 -w 1 -c 480 -b 131072 -a 2
//		"2^70" "2^70+10^11" -v -v -v -t 8 -p 1000000000 -w 1 -c 48 -b 131072 -a 2





void compute_prps_dispatch(void *vptr)
{
    tpool_t *tdata = (tpool_t *)vptr;
    soe_userdata_t *t = (soe_userdata_t *)tdata->user_data;
    soe_staticdata_t *sdata = t->sdata;

    if (sdata->sync_count < sdata->THREADS)
    {
        tdata->work_fcn_id = 0;
        sdata->sync_count++;
    }
    else
    {
        tdata->work_fcn_id = tdata->num_work_fcn;
    }

    return;
}

void compute_prps_work_fcn(void *vptr)
{
    tpool_t *tdata = (tpool_t *)vptr;
    soe_userdata_t *udata = (soe_userdata_t *)tdata->user_data;
    soe_staticdata_t *sdata = udata->sdata;
    thread_soedata_t *t = &udata->ddata[tdata->tindex];
    uint64_t i;

	t->linecount = 0;

#if USE_AVX512F
	// if we have avx512 functions
	mpz_add_u64(t->tmpz, t->offset, t->ddata.primes[t->stopid - t->startid - 1]);

	// and maximum value is less than 104 bits,
	// and standard prime detection is requested (not gaps or twins)
	if ((mpz_sizeinbase(t->tmpz, 2) < 104) && (sdata->analysis == 1))
	{
		// use fast sprp functions
		t->linecount = 0;
		for (i = t->startid; i < t->stopid - 8; i += 8)
		{
			if ((((i - t->startid) & 8191) == 0) && (sdata->VFLAG > 0))
			{
				printf("thread %d progress: %d%%\r", tdata->tindex,
					(int)((double)(i - t->startid) / (double)(t->stopid - t->startid) * 100.0));
				fflush(stdout);
			}

			ALIGNED_MEM uint64_t n8[16];
			int j;
			uint8_t valid_msk = 0;

			for (j = 0; j < 8; j++)
			{
				mpz_add_u64(t->tmpz, t->offset, t->ddata.primes[i + (uint64_t)j - t->startid]);

				if ((mpz_cmp(t->tmpz, t->lowlimit) >= 0) && (mpz_cmp(t->highlimit, t->tmpz) >= 0))
				{
					n8[j] = gmp2uint64(t->tmpz) & 0xfffffffffffffull;
					mpz_tdiv_q_2exp(t->tmpz, t->tmpz, 52);
					n8[j + 8] = gmp2uint64(t->tmpz) & 0xfffffffffffffull;
					valid_msk |= (1 << j);
				}
			}

			uint8_t prpmask = valid_msk & MR_2sprp_104x8(n8);
			t->linecount += (uint64_t)_mm_popcnt_u32(prpmask);

			for (j = 0; j < 8; j++)
			{


			}
		}
	}
	else
	{
		// use GMP
		i = t->startid;
	}

	for ( ; i < t->stopid; i++)
#else
	for (i = t->startid; i < t->stopid; i++)
#endif
    {
        if (((i & 8191) == 0) && (sdata->VFLAG > 0))
        {
            printf("thread %d progress: %d%%\r", tdata->tindex, 
                (int)((double)(i - t->startid) / (double)(t->stopid - t->startid) * 100.0));
            fflush(stdout);
        }

		if (mpz_sizeinbase(t->tmpz, 2) < 128)
		{
			mpz_add_u64(t->tmpz, t->offset, t->ddata.primes[i - t->startid]);
			if ((mpz_cmp(t->tmpz, t->lowlimit) >= 0) && (mpz_cmp(t->highlimit, t->tmpz) >= 0))
			{
				//gmp_printf("candidate %Zd... ", t->tmpz);
				//if (mpz_extrastrongbpsw_prp(t->tmpz))

				uint64_t n64[2];
				n64[0] = gmp2uint64(t->tmpz);
				mpz_tdiv_q_2exp(t->tmpz, t->tmpz, 64);
				n64[1] = gmp2uint64(t->tmpz);

				if (MR_2sprp_128x1(n64)) // bpsw_prp_128x1 fermat_prp_128x1  (mpz_bpsw_prp(t->tmpz))
				{
					if (sdata->analysis == 2)
					{
						// also need to check the twin
						if (n64[0] < 0xfffffffffffffffeull)
						{
							n64[0] += 2;
						}
						else
						{
							n64[0] += 2;
							n64[1]++;
						}

						//mpz_add_ui(t->tmpz, t->tmpz, 2);
						//if (mpz_bpsw_prp(t->tmpz)) // //MR_2sprp_128x1
						if (MR_2sprp_128x1(n64))
						{
							t->ddata.primes[t->linecount++] = t->ddata.primes[i - t->startid];
							//printf("prime!\n");
						}
					}
					else
					{
						t->ddata.primes[t->linecount] = t->ddata.primes[i - t->startid];
						t->linecount++;
					}
				}
			}
		}
		else
		{
			mpz_add_u64(t->tmpz, t->offset, t->ddata.primes[i - t->startid]);
			if ((mpz_cmp(t->tmpz, t->lowlimit) >= 0) && (mpz_cmp(t->highlimit, t->tmpz) >= 0))
			{
				//gmp_printf("candidate %Zd = offset %Zd + idx %lu (witnesses: %d) is \n", 
				//	t->tmpz, t->offset, t->ddata.primes[i - t->startid], sdata->witnesses);
				//if (mpz_extrastrongbpsw_prp(t->tmpz))

				if (mpz_bpsw_prp(t->tmpz))
				{
					if (sdata->analysis == 2)
					{
						// also need to check the twin
						//gmp_printf("and twin %Zd is...", t->tmpz);
						mpz_add_ui(t->tmpz, t->tmpz, 2);
						if (mpz_bpsw_prp(t->tmpz))
						{
							t->ddata.primes[t->linecount++] = t->ddata.primes[i - t->startid];
							//printf("prime!\n");
						}
					}
					else
					{
						t->ddata.primes[t->linecount] = t->ddata.primes[i - t->startid];
						t->linecount++;
					}
				}
			}
		}
    }

    return;
}

soe_staticdata_t* soe_init(int vflag, int threads, int blocksize)
{
    soe_staticdata_t* sdata;

    sdata = (soe_staticdata_t*)malloc(sizeof(soe_staticdata_t));

	//int i;
	//int pn = 2310 * 13;
	//int nc = 0;
	//for (i = 1; i < pn; i++)
	//{
	//	if (gcd_1(i, pn) == 1)
	//	{
	//		printf("class: %d, inv: %d\n", i,
	//			pn - modinv1(i, pn));
	//		nc++;
	//	}		
	//}
	//printf("found %d classes\n", nc);
	//exit(1);

    // bootstrap the sieve
    sdata->sieve_p = (uint32_t*)xmalloc(65536 * sizeof(uint32_t));
    sdata->num_sp = tiny_soe(66000, sdata->sieve_p);

	// default settings: compute primes with default number of classes
	sdata->witnesses = 0;
	sdata->userclasses = 0;
	sdata->analysis = 1;
	sdata->gapmin = 0;

    sdata->VFLAG = vflag;
    sdata->THREADS = threads;
    if (blocksize > 1024)
    {
        sdata->SOEBLOCKSIZE = (uint32_t)blocksize;
    }
    else
    {
        sdata->SOEBLOCKSIZE = (uint32_t)(blocksize << 10);
    }

	mpz_init(sdata->offset);

    return sdata;
}

void soe_finalize(soe_staticdata_t* sdata)
{
    free(sdata->sieve_p);
	mpz_clear(sdata->offset);
	free(sdata);
    return;
}

uint64_t *GetPRIMESRange(soe_staticdata_t* sdata, 
	mpz_t offset, uint64_t lowlimit, uint64_t highlimit, uint64_t *num_p)
{
	uint64_t i;
	uint64_t maxrange = 10000000000ULL;
	uint64_t *primes = NULL;
	
	//reallocate output array based on conservative estimate of the number of 
	//primes in the interval
	if (mpz_cmp_ui(offset, 0) > 0)
	{
		mpz_t a, b;
		mpz_init(a);
		mpz_init(b);
		uint64_2gmp(lowlimit, a);
		uint64_2gmp(highlimit, b);
		mpz_add(a, a, offset);
		mpz_add(b, b, offset);
		i = mpz_estimate_primes_in_range(a, b);
		mpz_clear(a);
		mpz_clear(b);
		primes = (uint64_t *)realloc(primes, (size_t) (i * sizeof(uint64_t)));

		printf("allocating space for an estimated %"PRIu64" primes in requested range\n", i);

		if (primes == NULL)
		{
            if (mpz_cmp_ui(offset, 0) > 0)
            {
                printf("unable to allocate %" PRIu64 " bytes for range %" PRIu64 " to %" PRIu64 "\n",
                    (uint64_t)(i * sizeof(uint64_t)), lowlimit, highlimit);
            }
            else
            {
                printf("unable to allocate %" PRIu64 " bytes \n",
                    (uint64_t)(i * sizeof(uint64_t)));
            }
			exit(1);
		}
	}
	else
	{
		i = estimate_primes_in_range(lowlimit, highlimit);
		primes = (uint64_t *)xrealloc(primes, (size_t) (i * sizeof(uint64_t)));
	}

	//check for really big ranges ('big' is different here than when we are counting
	//primes because there are higher memory demands when computing primes)
	if (0) //((highlimit - lowlimit) > maxrange)
	{
		uint64_t tmpl, tmph, tmpcount = 0;
		uint32_t num_ranges = (uint32_t)((highlimit - lowlimit) / maxrange);
		uint64_t remainder = (highlimit - lowlimit) % maxrange;
		uint32_t j;
				
		sdata->GLOBAL_OFFSET = 0;
		tmpl = lowlimit;
        // maxrange - 1, so that we don't count the upper
        // limit twice (again on the next iteration's lower bound).
		tmph = lowlimit + maxrange - 1;
		for (j = 0; j < num_ranges; j++)
		{
			tmpcount += spSOE(sdata, offset, tmpl, &tmph, 0, primes);
			tmpl += maxrange;
			tmph = tmpl + maxrange - 1;
            sdata->GLOBAL_OFFSET = tmpcount;
		}
				
		tmph = tmpl + remainder;
		tmpcount += spSOE(sdata, offset, tmpl, &tmph, 0, primes);
		*num_p = tmpcount;
	}
	else
	{
		//find the primes in the interval
        sdata->GLOBAL_OFFSET = 0;
        if (sdata->VFLAG > 1)
        {
            printf("generating primes in range %" PRIu64 " : %" PRIu64 "\n", 
                lowlimit, highlimit);
        }
		*num_p = spSOE(sdata, offset, lowlimit, &highlimit, 0, primes);
	}

	return primes;
}

uint64_t *soe_wrapper(soe_staticdata_t* sdata, uint64_t lowlimit, uint64_t highlimit, 
    int count, uint64_t* num_p, int PRIMES_TO_FILE, int PRIMES_TO_SCREEN)
{
	//public interface to the sieve.  
	uint64_t retval, i;
	uint32_t max_p;	
	mpz_t offset;
	uint64_t *primes = NULL;

    sdata->only_count = count;
	//if (count)
	//{
	//	sdata->analysis = 0;
	//}

    if (highlimit < lowlimit)
    {
        printf("error: lowlimit must be less than highlimit\n");
        *num_p = 0;
        return primes;
    }

	mpz_t a, b;
	mpz_init(a);
	mpz_init(b);
	mpz_init(offset);
	mpz_set_ui(offset, 0);
	uint64_2gmp(highlimit, a);
	mpz_set_ui(b, sdata->sieve_p[sdata->num_sp - 1]);
	mpz_mul_ui(b, b, sdata->sieve_p[sdata->num_sp - 1]);
	retval = (mpz_cmp(a, b) > 0);
	

	//printf("highlimit = %lu, num_sp = %u, spmax = %u\n",
	//	highlimit, sdata->num_sp, sdata->sieve_p[sdata->num_sp - 1]);

	//if (highlimit > (sdata->sieve_p[sdata->num_sp-1] * sdata->sieve_p[sdata->num_sp-1]))
	if (retval)
	{
		//then we need to generate more sieving primes
		uint32_t range_est;

		//allocate array based on conservative estimate of the number of 
		//primes in the interval	
		mpz_sqrt(b, a);
		max_p = (uint32_t)gmp2uint64(b) + 65536;
		range_est = (uint32_t)estimate_primes_in_range(0, (uint64_t)max_p);

        if (sdata->VFLAG > 1)
        {
            printf("generating more sieving primes in range 0 : %u \n", max_p);
            printf("allocating %u bytes \n", range_est);
        }

        sdata->sieve_p = (uint32_t *)xrealloc(sdata->sieve_p, 
            (size_t) (range_est * sizeof(uint32_t)));

		//find the sieving primes using the seed primes
        sdata->NO_STORE = 0;
		sdata->is_main_sieve = 0;
		primes = GetPRIMESRange(sdata, offset, 0, max_p, &retval);

        if (sdata->VFLAG > 1)
        {
            printf("found %u sieving primes\n", (uint32_t)retval);
        }

        for (i = 0; i < retval; i++)
        {
            sdata->sieve_p[i] = (uint32_t)primes[i];
        }

        sdata->num_sp = (uint32_t)retval;
		free(primes);
		primes = NULL;
	}

	mpz_clear(a);
	mpz_clear(b);

	if (count)
	{
		sdata->is_main_sieve = 1;
		*num_p = spSOE(sdata, offset, lowlimit, &highlimit, count, NULL);
	}
	else
	{
		sdata->is_main_sieve = 1;
		primes = GetPRIMESRange(sdata, offset, lowlimit, highlimit, num_p);

		// now dump the requested range of primes to a file, or the
		// screen, both, or neither, depending on the state of a couple
		// global configuration variables
		if (PRIMES_TO_FILE)
		{
			FILE *out;
			out = fopen("primes.dat","w");
			if (out == NULL)
			{
				printf("fopen error: %s\n", strerror(errno));
				printf("can't open primes.dat for writing\n");
			}
			else
			{
				for (i = 0; i < *num_p; i++)
				{
					if (sdata->analysis == 1)
					{
						if ((primes[i] >= lowlimit) && (primes[i] <= highlimit))
						{
							fprintf(out, "%" PRIu64 "\n", primes[i]);
						}
					}
					else if (sdata->analysis == 2)
					{
						if ((primes[i] >= lowlimit) && (primes[i] <= highlimit))
						{
							fprintf(out, "(%" PRIu64 ", %" PRIu64 ")\n", 
								primes[i], primes[i] + 2);
						}
						else
						{
							printf("out of bounds prime %"PRIu64" found in list\n", primes[i]);
						}
					}
				}
				fclose(out);
			}
		}

		if (PRIMES_TO_SCREEN)
		{
			for (i = 0; i < *num_p; i++)
			{
                if ((primes[i] >= lowlimit) && (primes[i] <= highlimit))
                {
                    printf("%" PRIu64 " ", primes[i]);
                }
			}
			printf("\n");
		}			
	}

	mpz_clear(offset);
	return primes;
}

uint64_t *sieve_to_depth(soe_staticdata_t* sdata,
	mpz_t lowlimit, mpz_t highlimit, int count, int num_witnesses, 
    uint64_t sieve_limit, uint64_t *num_p,
    int PRIMES_TO_FILE, int PRIMES_TO_SCREEN)
{
	// public interface to a routine which will sieve a range of integers
	// with the supplied primes and either count or compute the values
	// that survive.  Basically, it is just the sieve, but with no
	// guareentees that what survives the sieving is prime.  The idea is to 
	// remove cheap composites.
	uint64_t retval, i, range, num_sp_needed;
	uint64_t *values = NULL;
	mpz_t tmpz;
	mpz_t offset;

	printf("sizeof(long int) = %"PRIu64", sizeof(long) = %"PRIu64"\n",
		sizeof(long int), sizeof(long));

	if (mpz_cmp(highlimit, lowlimit) <= 0)
	{
		printf("error: lowlimit must be less than highlimit\n");
		*num_p = 0;
		return values;
	}	

	mpz_init(tmpz);
	mpz_init(offset);
	mpz_set(offset, lowlimit);
	mpz_sub(tmpz, highlimit, lowlimit);
	range = gmp2uint64(tmpz);
	sdata->witnesses = num_witnesses;

	if (sdata->VFLAG > 0)
	{
		if (sdata->analysis == 1)
		{
			gmp_printf("commencing big prime finding from %Zd over range ", offset);
			printf("%"PRIu64"\n", range);
		}
		else if (sdata->analysis == 2)
		{
			gmp_printf("commencing big twin-prime finding from %Zd over range ", offset);
			printf("%"PRIu64"\n", range);
		}
	}

	// sieve with the range requested, down to a minimum of 1000.
	// (so that we don't run into issues with the presieve.)
	if ((sieve_limit + 10000) < sdata->sieve_p[sdata->num_sp - 1])
	{
		// if the seed primes we were provided are enough then
		// just use them
	}
	else
	{
		// then we need to generate more sieving primes
		uint32_t range_est;

		// allocate array based on conservative estimate of the number of 
		// primes in the interval	
		range_est = (uint32_t)estimate_primes_in_range(0, sieve_limit + 10000);

		if (sdata->VFLAG > 1)
		{
			printf("generating more sieving primes in range 0 : %" PRIu64 " \n", sieve_limit);
			printf("allocating %u bytes \n", range_est);
		}

		sdata->sieve_p = (uint32_t*)xrealloc(sdata->sieve_p,
			(size_t)(range_est * sizeof(uint32_t)));

		// find the sieving primes using the seed primes.
		// we find slightly more than we have been requested to use,
		// because the vector routines in the sieve may want to slightly 
		// increase the number that we sieve with in order to work
		// with full vectors.
		mpz_t tmp_offset;
		mpz_init(tmp_offset);
		mpz_set_ui(tmp_offset, 0);

		sdata->NO_STORE = 0;
		sdata->is_main_sieve = 0;
		uint64_t *primes = GetPRIMESRange(sdata, tmp_offset, 0, sieve_limit + 10000, &retval);

		// from the oversieved list of primes, find how many will satisfy the 
		// requested sieve_primes limit.
		num_sp_needed = retval - 1;
		while (primes[num_sp_needed] > sieve_limit)
		{
			num_sp_needed--;
		}
#ifdef USE_AVX2
		num_sp_needed += 8;
#else
		num_sp_needed++;
#endif

		if (sdata->VFLAG > 1)
		{
			printf("found %u sieving primes, max prime = %" PRIu64 "\n", 
				(uint32_t)num_sp_needed, primes[num_sp_needed - 1]);
		}

		// copy over all the primes
		sdata->sieve_p = (uint32_t*)xrealloc(sdata->sieve_p, retval * sizeof(uint32_t));
		for (i = 0; i < retval; i++)
		{
			sdata->sieve_p[i] = (uint32_t)primes[i];
		}

		// but list the number needed, which should be slightly smaller than those found.
		sdata->num_sp = (uint32_t)num_sp_needed;
		sdata->alloc_sp = (uint32_t)retval;
		free(primes);
		mpz_clear(tmp_offset);
		primes = NULL;
	}

	if (count)
	{
		gmp_printf("commencing sieve over interval %Zd ", offset);
		printf("+ (%" PRIu64 ": %" PRIu64 ") with %u sieve primes\n",
			(uint64_t)0, range, sdata->num_sp);

		if (num_witnesses > 0)
		{
			sdata->witnesses = num_witnesses;
#if 0
			switch (num_witnesses)
			{
			case 1: printf("verifying candidates with base-2 Fermat PRP check\n"); break;
			default: printf("verifying candidates with base-2 strong PRP (MR) check\n"); break;
			}
#endif
			
		}
	}
	else
	{
		gmp_printf("generating primes in interval %Zd ", offset);
		printf("+ (%" PRIu64 ": %" PRIu64 ") with %u sieve primes\n",
			(uint64_t)0, range, sdata->num_sp);
	}

	if (count)
	{
		sdata->is_main_sieve = 1;
		*num_p = spSOE(sdata, offset, 0, &range, 1, NULL);
	}
	else
	{
		sdata->is_main_sieve = 1;
		values = GetPRIMESRange(sdata, offset, 0, range, num_p);

		if (num_witnesses > 0)
		{
			thread_soedata_t *thread_data;
			uint64_t lastid;
			int j;

            // threading structures
            tpool_t *tpool_data;
            soe_userdata_t udata;

			// allocate thread data structure
			thread_data = (thread_soedata_t *)malloc((size_t)sdata->THREADS * sizeof(thread_soedata_t));
			
			// conduct PRP tests on all surviving values
            if (sdata->VFLAG > 0)
            {
                printf("starting PRP tests with %d witnesses on "
                    "%" PRIu64 " surviving candidates using %d threads\n",
                    num_witnesses, *num_p, sdata->THREADS);
				fflush(stdout);
            }

			range = *num_p / (uint64_t)sdata->THREADS;
			lastid = 0;

			// divvy up the range
			for (j = 0; j < sdata->THREADS; j++)
			{
				thread_soedata_t *t = thread_data + j;
				
				t->startid = lastid;
				t->stopid = t->startid + range;
				lastid = t->stopid;
			}

			// the last one gets any leftover
            thread_data[sdata->THREADS - 1].stopid = *num_p;

			if (sdata->THREADS == 1)
			{
				mpz_t tmpz_local;
				mpz_init(tmpz_local);

				retval = 0;

#if USE_AVX512F
				// if we have avx512 functions
				uint64_2gmp(values[range - 1], tmpz_local);
				mpz_add(tmpz_local, offset, tmpz_local);

				// and maximum value is less than 104 bits
				// and standard prime detection is requested (not gaps or twins)
				if ((mpz_sizeinbase(tmpz_local, 2) < 104) && (sdata->analysis == 1))
				{
					// use fast sprp function
					for (i = 0; i < range - 8; i += 8)
					{
						if (((i & 8191) == 0) && (sdata->VFLAG > 0))
						{
							printf("progress: %d%%\r",
								(int)((double)(i) / (double)(range) * 100.0));
							fflush(stdout);
						}

						ALIGNED_MEM uint64_t n8[16];
						int j;

						for (j = 0; j < 8; j++)
						{
							uint64_2gmp(values[i + (uint64_t)j], tmpz_local);
							mpz_add(tmpz_local, offset, tmpz_local);

							n8[j] = gmp2uint64(tmpz_local) & 0xfffffffffffffull;
							mpz_tdiv_q_2exp(tmpz_local, tmpz_local, 52);
							n8[j + 8] = gmp2uint64(tmpz_local) & 0xfffffffffffffull;

						}

						uint8_t prpmask = MR_2sprp_104x8(n8);
						retval += (uint64_t)_mm_popcnt_u32(prpmask);
					}
				}
				else
				{
					// use GMP
					i = 0;
				}

				for ( ; i < range; i++)
#else
				// use GMP
				for (i = 0; i < range; i++)
#endif
				{
					if (((i & 8191) == 0) && (sdata->VFLAG > 0))
					{
					    printf("progress: %d%%\r", 
					        (int)((double)(i) / (double)(range) * 100.0));
					    fflush(stdout);
					}

					// max value to check
					uint64_2gmp(values[range - 1], tmpz_local);
					mpz_add(tmpz_local, offset, tmpz_local);

					// can we use 128-bit functions?
					if (mpz_sizeinbase(tmpz_local, 2) < 128)
					{
						uint64_2gmp(values[i], tmpz_local);
						mpz_add(tmpz_local, offset, tmpz_local);

						if ((mpz_cmp(tmpz_local, lowlimit) >= 0) && 
							(mpz_cmp(highlimit, tmpz_local) >= 0))
						{
							//gmp_printf("candidate %Zd... ", tmpz_local);
							//if (mpz_extrastrongbpsw_prp(t->tmpz))
							uint64_t n64[2];
							mpz_set(tmpz, tmpz_local);
							
							//int mpzresult = mpz_bpsw_prp(tmpz_local);
							//printf("result = %d\n", mpzresult);

							n64[0] = gmp2uint64(tmpz_local);
							mpz_tdiv_q_2exp(tmpz_local, tmpz_local, 64);
							n64[1] = gmp2uint64(tmpz_local);

							if (MR_2sprp_128x1(n64)) //bpsw_prp_128x1 (mpzresult) //
							{
								if (sdata->analysis == 2)
								{
									// also need to check the twin
									if (n64[0] < 0xfffffffffffffffeull)
									{
										n64[0] += 2;
									}
									else
									{
										n64[0] += 2;
										n64[1]++;
									}

									//mpz_add_ui(tmpz_local, tmpz_local, 2);
									//mpzresult = mpz_bpsw_prp(tmpz_local);
									
									if (MR_2sprp_128x1(n64)) //bpsw_prp_128x1 (mpzresult) //
									{
										values[retval++] = values[i];
									}
								}
								else
								{
									values[retval++] = values[i];
								}
							}
						}
					}
					else
					{
						uint64_2gmp(values[i], tmpz_local);
						mpz_add(tmpz_local, offset, tmpz_local);

						if ((mpz_cmp(tmpz_local, lowlimit) >= 0) && 
							(mpz_cmp(highlimit, tmpz_local) >= 0))
						{
							//gmp_printf("candidate %Zd is...", tmpz);
							//if (mpz_extrastrongbpsw_prp(t->tmpz))
							if (mpz_bpsw_prp(tmpz_local))
							{
								if (sdata->analysis == 2)
								{
									// also need to check the twin
									mpz_add_ui(tmpz_local, tmpz_local, 2);
									if (mpz_bpsw_prp(tmpz_local))
									{
										values[retval++] = values[i];
									}
								}
								else
								{
									values[retval++] = values[i];
								}
							}
						}
					}
				}
				mpz_clear(tmpz_local);
				*num_p = retval;
			}
			else
			{
				// allocate space for stuff in the threads
				for (j = 0; j < sdata->THREADS; j++)
				{
					thread_soedata_t* t = thread_data + j;

					mpz_init(t->tmpz);
					mpz_init(t->offset);
					mpz_init(t->lowlimit);
					mpz_init(t->highlimit);
					mpz_set(t->offset, offset);
					mpz_set(t->lowlimit, lowlimit);
					mpz_set(t->highlimit, highlimit);
					t->current_line = (uint32_t)(uint64_t)num_witnesses;

					if (sdata->VFLAG > 2)
					{
						printf("thread %d computing PRPs from %"PRIu64" to %"PRIu64"\n",
							(int)j, t->startid, t->stopid);
						fflush(stdout);
					}

					t->ddata.primes = (uint64_t*)malloc((t->stopid - t->startid) * sizeof(uint64_t));
					for (i = t->startid; i < t->stopid; i++)
					{
						t->ddata.primes[i - t->startid] = values[i];
					}
				}

				// now run with the threads.  don't really need the 
				// threadpool since we are statically dividing up the range
				// to test, but it is easy so we use it.
				udata.sdata = sdata; // &thread_data->sdata;
				udata.ddata = thread_data;
				tpool_data = tpool_setup(sdata->THREADS, NULL, NULL, NULL,
					&compute_prps_dispatch, &udata);

				//thread_data->sdata.sync_count = 0;
				sdata->sync_count = 0;
				tpool_add_work_fcn(tpool_data, &compute_prps_work_fcn);
				tpool_go(tpool_data);

				free(tpool_data);

				// combine results and free stuff
				retval = 0;
				for (i = 0; i < sdata->THREADS; i++)
				{
					thread_soedata_t* t = thread_data + i;

					if (sdata->VFLAG > 0)
					{
						if (sdata->analysis == 1)
							printf("adding %" PRIu64 " PRPs found in thread %" PRIu64 "\n",
								t->linecount, i);
						else if (sdata->analysis == 2)
							printf("adding %" PRIu64 " twin PRPs found in thread %" PRIu64 "\n",
								t->linecount, i);
					}

					for (j = 0; j < t->linecount; j++)
					{
						values[retval++] = t->ddata.primes[j];
					}

					free(t->ddata.primes);
					mpz_clear(t->tmpz);
					mpz_clear(t->offset);
					mpz_clear(t->lowlimit);
					mpz_clear(t->highlimit);
				}

				free(thread_data);

				*num_p = retval;
			}
			
            if (sdata->VFLAG > 0)
            {
				if (sdata->analysis == 1)
					printf("found %" PRIu64 " PRPs\n", *num_p);
				else if (sdata->analysis == 2)
					printf("found %" PRIu64 " twin PRPs\n", *num_p);
            }
			
		}

		if (mpz_cmp(offset, lowlimit) != 0)
		{
			// sieving needed to change the lower sieve limit.  adjust the returned
			// values accordingly.
			uint64_t a_local;
			mpz_sub(tmpz, lowlimit, offset);
			a_local = gmp2uint64(tmpz);

            for (i = 0; i < *num_p; i++)
            {
                values[i] -= a_local;
            }
		}

		// now dump the requested range of primes to a file, or the
		// screen, both, or neither, depending on the state of a couple
		// global configuration variables
		if (PRIMES_TO_FILE)
		{
			FILE *out;
			if (num_witnesses > 0)
				out = fopen("prp_values.dat", "w");
			else
				out = fopen("sieved_values.dat","w");

			if (out == NULL)
			{
				printf("fopen error: %s\n", strerror(errno));
				printf("can't open file for writing\n");
			}
			else
			{
				for (i = 0; i < *num_p; i++)
				{
					uint64_2gmp(values[i], tmpz);
					mpz_add(tmpz, lowlimit, tmpz);

                    if ((mpz_cmp(tmpz, lowlimit) >= 0) && (mpz_cmp(highlimit, tmpz) >= 0))
                    {
                        char* buf = mpz_get_str(NULL, 10, tmpz);
                        fprintf(out, "%s\n", buf);
                        free(buf);

						if (sdata->analysis == 2)
						{
							mpz_add_ui(tmpz, tmpz, 2);
							char* buf_in = mpz_get_str(NULL, 10, tmpz);
							fprintf(out, "%s\n", buf_in);
							free(buf_in);
						}
                    }
				}
				fclose(out);
			}
		}

		if (PRIMES_TO_SCREEN)
		{
			for (i = 0; i < *num_p; i++)
			{
				uint64_2gmp(values[i], tmpz);
				mpz_add(tmpz, lowlimit, tmpz);

                if ((mpz_cmp(tmpz, lowlimit) >= 0) && (mpz_cmp(highlimit, tmpz) >= 0))
                {
                    gmp_printf("%Zd\n", tmpz);
                }
			}
			printf("\n");
		}			
	}

	mpz_clear(tmpz);
	mpz_clear(offset);

	return values;
}

/* ============================================================================
 * bigprime_gaps
 * ============================================================================
 *
 * Search [lowlimit, highlimit] for prime gaps of merit >= M, where
 * merit(p,q) = (q - p) / ln(p) for consecutive primes p < q.
 *
 * The interval is first sieved with primes up to sieve_limit (sieve_to_depth
 * with no PRP verification).  Every prime in the interval survives the sieve,
 * so the primes are a subset of the sorted survivor list v[].  Instead of PRP
 * testing every survivor, each gap start candidate is handled with a
 * "jump" strategy:
 *
 *    G = minimum gap length that could have merit >= M (M * ln(p_low)).
 *    anchor p (a known PRP):
 *      BACK:  test the survivors in (p, p+G) from the TOP down.  The first
 *             PRP r found proves that no gap >= G can start at any prime in
 *             [p, r), since every such prime is followed by a prime <= r and
 *             r - p < G.  All survivors in (p, r) are skipped untested.
 *             Set p = r and repeat.
 *      FWD:   if every survivor in (p, p+G) is composite then p starts a gap
 *             of length >= G.  Test survivors >= p+G upward until the next
 *             PRP q.  Record (p, q), set p = q and repeat.
 *
 *    On average each jump advances ~G - ln(p) and costs only ~1/rho tests,
 *    where rho = (fraction of survivors that are prime) ~= e^gamma ln(B)/ln(p).
 *    For merits of interest (M >= ~5) this skips the large majority of
 *    survivors.  Survivors that are tested composite in a reported gap are
 *    proven composite (an SPRP "composite" verdict is definitive), and
 *    non-survivors have a factor <= sieve_limit, so a reported gap is exact
 *    provided its endpoints are prime; endpoints are confirmed with BPSW.
 *
 * Vectorization: the survivor index range is cut into segments.  Each thread
 * runs GAP_LANES independent walkers ("lanes"), each working its own segment
 * with the state machine above.  Every step gathers exactly one candidate
 * from each lane into one 8-wide PRP call (MR_2sprp_52x8 / MR_2sprp_104x8
 * with AVX512), so lanes stay full without speculative testing.  A lane
 * that finishes a segment picks up the next one assigned to its thread.
 * Without AVX512, or for inputs >= 104 bits, the same batches are tested
 * lane by lane with the 64/128-bit scalar routines or GMP.
 *
 * Segment ownership: a lane owns the gaps whose *starting* prime has index
 * in [seg_lo, seg_hi).  It starts at the first PRP >= seg_lo and may read
 * past seg_hi to close its last gap, so every gap is found exactly once.
 *
 * Witnesses: with sdata->witnesses <= 1 (default) the base-2 SPRP is used
 * for screening and only the reported gap endpoints are confirmed with BPSW.
 * With witnesses >= 2 every anchor the walk relies on is also confirmed with
 * BPSW, which guards against a base-2 strong pseudoprime splitting a real gap
 * (astronomically rare above 2^64, but cheap insurance for small inputs).
 *
 * Returns an array of 2*num_gaps uint64's: {start offset from lowlimit,
 * gap length} for each gap, sorted by start.  Caller frees.
 */

#define GAP_LANES 8                 // walkers per thread == vector width
#define GAP_SEGS_PER_LANE 8         // segments per lane (load balance)
#define GAP_MIN_SEG_WINDOWS 64      // min segment length in units of G-windows
#define GAP_SCALAR_THRESH 2         // use scalar tests if <= this many lanes active
#define GAP_PAD_WINDOWS 8           // sieve this many G-windows past highlimit

enum gap_prp_mode
{
	GAP_PRP_VEC52 = 0,
	GAP_PRP_VEC104,
	GAP_PRP_SCALAR64,
	GAP_PRP_SCALAR128,
	GAP_PRP_GMP
};

enum gap_phase
{
	GAP_IDLE = 0,		// needs a new segment
	GAP_INIT,			// testing upward for the first PRP in the segment
	GAP_JUMP,			// anchor known; compute the next window (no test)
	GAP_BACK,			// testing the window (p, p+G) from the top down
	GAP_FWD,			// gap >= G found; testing upward for its end
	GAP_DONE			// no work remains for this lane
};

typedef struct
{
	uint64_t p;			// gap start, offset from lowlimit
	uint64_t q;			// gap end, offset from lowlimit
} gap_rec_t;

typedef struct
{
	uint64_t p;			// last known PRP (offset), where the array ran out
	uint64_t stop;		// gaps starting at offsets < stop are owned
} gap_tail_t;

typedef struct
{
	const uint64_t* v;	// sorted survivor offsets from base
	uint64_t nv;		// number of survivors (including padding)
	uint64_t own_end;	// gaps must start at index < own_end
	uint64_t own_vmax;	// largest owned offset (highlimit - lowlimit)
	uint64_t vmax;		// largest sieved offset
	uint64_t seg_size;
	uint64_t num_seg;
	mpz_t base;			// lowlimit
	uint64_t base_lo;	// base, as 128 bits when it fits
	uint64_t base_hi;
	double base_mant;	// base = base_mant * 2^base_exp
	long base_exp;
	double merit;
	int mode;
	int verify;			// BPSW-confirm anchors
	int nthreads;
	int vflag;
} gap_shared_t;

typedef struct
{
	int phase;
	uint64_t seg_lo;	// owned anchor index range
	uint64_t seg_hi;
	uint64_t a;			// anchor index (known PRP)
	uint64_t c;			// current test index
	uint64_t t;			// top index of the current window
	uint64_t G;			// minimum gap length for this segment
	int open;			// window runs past the end of the sieved data
} gap_lane_t;

typedef struct
{
	gap_shared_t* sh;
	int tid;
	uint64_t next_seg;

	gap_rec_t* gaps;
	uint64_t ngaps, agaps;
	gap_tail_t* tails;
	uint64_t ntails, atails;

	uint64_t num_tests;		// candidate PRP tests
	uint64_t num_batches;	// batched calls
	uint64_t num_verify;	// BPSW confirmations of anchors
	uint64_t segs_done;

	mpz_t t1, t2, t3;
} gap_thread_t;

typedef struct
{
	gap_shared_t* sh;
	gap_thread_t* th;
	int sync_count;
} gap_udata_t;

// ln(base + v), in double precision
static double gap_ln(gap_shared_t* sh, uint64_t v)
{
	double l = log(sh->base_mant) + (double)sh->base_exp * 0.69314718055994530942;
	if (sh->base_exp < 900)
	{
		double b = ldexp(sh->base_mant, (int)sh->base_exp);
		l += log1p((double)v / b);
	}
	return l;
}

static uint64_t gap_min_len(gap_shared_t* sh, uint64_t v)
{
	// conservative: a gap starting at offset >= v has merit >= M only
	// if its length is at least M * ln(base + v).  Round down slightly
	// so floating point error can never exclude a qualifying gap.
	double g = sh->merit * gap_ln(sh, v) * (1.0 - 1e-12);
	if (g < 2.0)
		return 2;
	return (uint64_t)floor(g);
}

// base-2 strong probable prime test with GMP, for inputs >= 128 bits
static int gap_mpz_sprp2(mpz_t n, mpz_t d, mpz_t x)
{
	mp_bitcnt_t s, r;

	mpz_sub_ui(d, n, 1);
	s = mpz_scan1(d, 0);
	mpz_tdiv_q_2exp(d, d, s);
	mpz_set_ui(x, 2);
	mpz_powm(x, x, d, n);

	if (mpz_cmp_ui(x, 1) == 0)
		return 1;

	mpz_sub_ui(d, n, 1);
	for (r = 0; r < s; r++)
	{
		if (mpz_cmp(x, d) == 0)
			return 1;
		mpz_mul(x, x, x);
		mpz_mod(x, x, n);
	}
	return 0;
}

static void gap_set_mpz(gap_thread_t* th, mpz_t dest, uint64_t v)
{
	uint64_2gmp(v, dest);
	mpz_add(dest, th->sh->base, dest);
}

static void gap_add_128(gap_shared_t* sh, uint64_t v, uint64_t* lo, uint64_t* hi)
{
	*lo = sh->base_lo + v;
	*hi = sh->base_hi + (*lo < v);
}

static int gap_test_one(gap_thread_t* th, uint64_t v)
{
	gap_shared_t* sh = th->sh;
	uint64_t n64[2];

	switch (sh->mode)
	{
	case GAP_PRP_VEC52:
	case GAP_PRP_SCALAR64:
		return MR_2sprp_64x1(sh->base_lo + v);

	case GAP_PRP_VEC104:
	case GAP_PRP_SCALAR128:
		gap_add_128(sh, v, &n64[0], &n64[1]);
		if (n64[1] == 0)
			return MR_2sprp_64x1(n64[0]);
		return MR_2sprp_128x1(n64);

	default:
		gap_set_mpz(th, th->t1, v);
		return gap_mpz_sprp2(th->t1, th->t2, th->t3);
	}
}

// base-2 SPRP test on up to GAP_LANES candidates at once.
// returns a bitmask of PRP results, restricted to 'mask'.
static uint32_t gap_test_batch(gap_thread_t* th, uint64_t* vals, uint32_t mask)
{
	gap_shared_t* sh = th->sh;
	uint32_t result = 0;
	int j;

	th->num_batches++;

#ifdef USE_AVX512F
	if (((sh->mode == GAP_PRP_VEC52) || (sh->mode == GAP_PRP_VEC104)) &&
		(_mm_popcnt_u32(mask) > GAP_SCALAR_THRESH))
	{
		ALIGNED_MEM uint64_t n8[16];
		int first = 0;

		while (!(mask & (1u << first)))
			first++;

		for (j = 0; j < GAP_LANES; j++)
		{
			// inactive lanes test a copy of an active one
			uint64_t v = (mask & (1u << j)) ? vals[j] : vals[first];
			uint64_t lo, hi;

			gap_add_128(sh, v, &lo, &hi);
			n8[j] = lo & 0xfffffffffffffull;
			n8[j + 8] = ((lo >> 52) | (hi << 12)) & 0xfffffffffffffull;
		}

		th->num_tests += _mm_popcnt_u32(mask);
		if (sh->mode == GAP_PRP_VEC52)
			return (uint32_t)MR_2sprp_52x8(n8) & mask;
		else
			return (uint32_t)MR_2sprp_104x8(n8) & mask;
	}
#endif

	for (j = 0; j < GAP_LANES; j++)
	{
		if (mask & (1u << j))
		{
			th->num_tests++;
			if (gap_test_one(th, vals[j]))
				result |= (1u << j);
		}
	}
	return result;
}

// confirm an anchor with BPSW (only when sh->verify is set)
static int gap_confirm(gap_thread_t* th, uint64_t v)
{
	if (!th->sh->verify)
		return 1;
	th->num_verify++;
	gap_set_mpz(th, th->t1, v);
	return mpz_bpsw_prp(th->t1) != PRP_COMPOSITE;
}

static void gap_record(gap_thread_t* th, uint64_t p, uint64_t q)
{
	if (th->ngaps == th->agaps)
	{
		th->agaps = th->agaps ? 2 * th->agaps : 64;
		th->gaps = (gap_rec_t*)xrealloc(th->gaps, th->agaps * sizeof(gap_rec_t));
	}
	th->gaps[th->ngaps].p = p;
	th->gaps[th->ngaps].q = q;
	th->ngaps++;
}

// the sieved data ran out before anchor a's gap could be resolved.
// hand the rest of this lane's segment to the GMP fallback.
static void gap_tail(gap_thread_t* th, gap_lane_t* L)
{
	gap_shared_t* sh = th->sh;

	if (th->ntails == th->atails)
	{
		th->atails = th->atails ? 2 * th->atails : 8;
		th->tails = (gap_tail_t*)xrealloc(th->tails, th->atails * sizeof(gap_tail_t));
	}
	th->tails[th->ntails].p = sh->v[L->a];
	th->tails[th->ntails].stop = (L->seg_hi < sh->nv) ? sh->v[L->seg_hi] : sh->own_vmax + 1;
	th->ntails++;
	L->phase = GAP_IDLE;
}

static int gap_is_test_phase(int phase)
{
	return (phase == GAP_INIT) || (phase == GAP_BACK) || (phase == GAP_FWD);
}

// advance a lane through non-test states until it needs a PRP test
// (or has no more work).
static void gap_settle(gap_thread_t* th, gap_lane_t* L)
{
	gap_shared_t* sh = th->sh;
	const uint64_t* v = sh->v;

	for (;;)
	{
		if (L->phase == GAP_IDLE)
		{
			uint64_t s = th->next_seg;

			if (s >= sh->num_seg)
			{
				L->phase = GAP_DONE;
				return;
			}
			th->next_seg += sh->nthreads;
			th->segs_done++;

			L->seg_lo = s * sh->seg_size;
			L->seg_hi = L->seg_lo + sh->seg_size;
			if (L->seg_hi > sh->own_end)
				L->seg_hi = sh->own_end;
			if (L->seg_lo >= L->seg_hi)
				continue;

			L->G = gap_min_len(sh, v[L->seg_lo]);
			L->c = L->seg_lo;
			L->t = L->seg_lo;
			L->phase = GAP_INIT;
			return;
		}
		else if (L->phase == GAP_JUMP)
		{
			uint64_t lim;

			if (L->a >= L->seg_hi)
			{
				L->phase = GAP_IDLE;
				continue;
			}

			// window is (v[a], v[a] + G): find its top survivor index t.
			// anchors only move forward, so t moves forward too.
			lim = v[L->a] + L->G;
			if (lim < v[L->a]) lim = UINT64_MAX;
			if (L->t < L->a)
				L->t = L->a;
			while ((L->t + 1 < sh->nv) && (v[L->t + 1] < lim))
				L->t++;
			L->open = ((lim - 1) > sh->vmax);

			if (L->t == L->a)
			{
				// no survivors in the window at all
				if (L->open)
				{
					gap_tail(th, L);
					continue;
				}
				L->c = L->a + 1;
				if (L->c >= sh->nv)
				{
					gap_tail(th, L);
					continue;
				}
				L->phase = GAP_FWD;
				return;
			}

			L->c = L->t;
			L->phase = GAP_BACK;
			return;
		}
		else
		{
			return;
		}
	}
}

// apply one PRP result to a lane
static void gap_update(gap_thread_t* th, gap_lane_t* L, int isprp)
{
	gap_shared_t* sh = th->sh;

	if (isprp && !gap_confirm(th, sh->v[L->c]))
		isprp = 0;

	switch (L->phase)
	{
	case GAP_INIT:
		if (isprp)
		{
			L->a = L->c;
			L->phase = GAP_JUMP;
		}
		else if (++L->c >= L->seg_hi)
		{
			// no prime starts a gap in this segment; any gap spanning it
			// belongs to an earlier segment.
			L->phase = GAP_IDLE;
		}
		break;

	case GAP_BACK:
		if (isprp)
		{
			L->a = L->c;
			L->phase = GAP_JUMP;
		}
		else if (L->c == L->a + 1)
		{
			// whole window composite: a gap of length >= G starts at a
			if (L->open)
			{
				gap_tail(th, L);
				break;
			}
			L->c = L->t + 1;
			if (L->c >= sh->nv)
			{
				gap_tail(th, L);
				break;
			}
			L->phase = GAP_FWD;
		}
		else
		{
			L->c--;
		}
		break;

	case GAP_FWD:
		if (isprp)
		{
			gap_record(th, sh->v[L->a], sh->v[L->c]);
			L->a = L->c;
			L->phase = GAP_JUMP;
		}
		else if (++L->c >= sh->nv)
		{
			gap_tail(th, L);
		}
		break;
	}

	gap_settle(th, L);
}

static void gap_search_thread(gap_thread_t* th)
{
	gap_lane_t lanes[GAP_LANES];
	uint64_t vals[GAP_LANES];
	int j;

	for (j = 0; j < GAP_LANES; j++)
	{
		lanes[j].phase = GAP_IDLE;
		gap_settle(th, &lanes[j]);
	}

	for (;;)
	{
		uint32_t mask = 0, prp;

		for (j = 0; j < GAP_LANES; j++)
		{
			if (gap_is_test_phase(lanes[j].phase))
			{
				vals[j] = th->sh->v[lanes[j].c];
				mask |= (1u << j);
			}
		}

		if (mask == 0)
			break;

		prp = gap_test_batch(th, vals, mask);

		for (j = 0; j < GAP_LANES; j++)
		{
			if (mask & (1u << j))
				gap_update(th, &lanes[j], (prp >> j) & 1);
		}

		if ((th->tid == 0) && (th->sh->vflag > 0) && ((th->num_batches & 0xffff) == 0))
		{
			printf("gap search progress: ~%d%%\r", (int)(100.0 *
				(double)(th->segs_done * th->sh->nthreads) / (double)th->sh->num_seg));
			fflush(stdout);
		}
	}
}

static void gap_dispatch(void* vptr)
{
	tpool_t* tdata = (tpool_t*)vptr;
	gap_udata_t* u = (gap_udata_t*)tdata->user_data;

	if (u->sync_count < u->sh->nthreads)
	{
		tdata->work_fcn_id = 0;
		u->sync_count++;
	}
	else
	{
		tdata->work_fcn_id = tdata->num_work_fcn;
	}
}

static void gap_work_fcn(void* vptr)
{
	tpool_t* tdata = (tpool_t*)vptr;
	gap_udata_t* u = (gap_udata_t*)tdata->user_data;
	gap_search_thread(&u->th[tdata->tindex]);
}

typedef struct
{
	uint64_t p;			// start offset from lowlimit
	uint64_t g;			// gap length
	double merit;
} gap_out_t;

static int gap_out_cmp(const void* x, const void* y)
{
	const gap_out_t* a = (const gap_out_t*)x;
	const gap_out_t* b = (const gap_out_t*)y;
	if (a->p < b->p) return -1;
	if (a->p > b->p) return 1;
	return 0;
}

static int gap_u64_cmp(const void* x, const void* y)
{
	uint64_t a = *(const uint64_t*)x;
	uint64_t b = *(const uint64_t*)y;
	return (a > b) - (a < b);
}

static double gap_mpz_ln(mpz_t n)
{
	long e;
	double d = mpz_get_d_2exp(&e, n);
	return log(d) + (double)e * 0.69314718055994530942;
}

// largest probable prime < n (n > 3)
static void gap_prevprime(mpz_t r, mpz_t n)
{
	mpz_sub_ui(r, n, 1);
	if (mpz_even_p(r))
		mpz_sub_ui(r, r, 1);
	while (mpz_bpsw_prp(r) == PRP_COMPOSITE)
		mpz_sub_ui(r, r, 2);
}

uint64_t* bigprime_gaps(soe_staticdata_t* sdata,
	mpz_t lowlimit, mpz_t highlimit, double merit,
	uint64_t sieve_limit, uint64_t* num_gaps,
	int PRIMES_TO_FILE, int PRIMES_TO_SCREEN)
{
	gap_shared_t sh;
	gap_thread_t* th;
	gap_out_t* out = NULL;
	uint64_t nout = 0, aout = 0;
	uint64_t* values;
	uint64_t* result = NULL;
	uint64_t nv, i, range, pad, G0, num_own;
	uint64_t tot_tests = 0, tot_batches = 0, tot_verify = 0;
	mpz_t hiext, p, q, r;
	int j, save_analysis, save_gapmin;
	struct timeval tstart, tstop;

	*num_gaps = 0;

	if (mpz_cmp(highlimit, lowlimit) <= 0)
	{
		printf("error: lowlimit must be less than highlimit\n");
		return NULL;
	}

	if (merit <= 0.0)
	{
		printf("error: merit must be positive\n");
		return NULL;
	}

	// every prime in the interval must survive the sieve, so lowlimit must
	// exceed the largest sieving prime.  sieve_to_depth may use the seed
	// primes or a few primes beyond sieve_limit, so leave some margin.
	{
		uint64_t eff = sieve_limit + 10000;
		if (eff < sdata->sieve_p[sdata->num_sp - 1])
			eff = sdata->sieve_p[sdata->num_sp - 1];

		if (mpz_cmp_ui(lowlimit, eff) <= 0)
		{
			if (mpz_cmp_ui(lowlimit, 1000000) <= 0)
			{
				printf("error: bigprime_gaps requires lowlimit > 1000000; "
					"use the standard sieve for small ranges\n");
				return NULL;
			}
			sieve_limit = mpz_get_u64(lowlimit) - 20000;
			printf("reducing sieve limit to %" PRIu64 " (must be < lowlimit)\n", sieve_limit);
		}
	}

	mpz_init(hiext);
	mpz_init(p);
	mpz_init(q);
	mpz_init(r);

	mpz_init_set(sh.base, lowlimit);
	sh.base_mant = mpz_get_d_2exp(&sh.base_exp, lowlimit);
	sh.merit = merit;
	sh.nthreads = sdata->THREADS;
	sh.vflag = sdata->VFLAG;
	sh.verify = (sdata->witnesses >= 2);

	mpz_sub(hiext, highlimit, lowlimit);
	if (mpz_sizeinbase(hiext, 2) > 63)
	{
		printf("error: range too large\n");
		mpz_clear(sh.base);
		mpz_clear(hiext); mpz_clear(p); mpz_clear(q); mpz_clear(r);
		return NULL;
	}
	range = mpz_get_u64(hiext);
	sh.own_vmax = range;

	// sieve a little past highlimit so gaps starting near the top
	// can (usually) be closed without falling back to GMP.
	G0 = gap_min_len(&sh, range);
	pad = GAP_PAD_WINDOWS * G0;
	{
		mpz_t tmp;
		mpz_init(tmp);
		uint64_2gmp(pad, tmp);
		mpz_add(hiext, highlimit, tmp);
		mpz_clear(tmp);
	}

	if (sdata->VFLAG > 0)
	{
		gmp_printf("commencing prime gap search with merit >= %.4f from %Zd over range %" PRIu64 "\n",
			merit, lowlimit, range);
		printf("minimum gap length at lowlimit = %" PRIu64 ", sieve limit = %" PRIu64 "\n",
			gap_min_len(&sh, 0), sieve_limit);
	}

	gettimeofday(&tstart, NULL);

	// sieve only: no PRP tests, plain (non-twin, non-gap) survivor output
	save_analysis = sdata->analysis;
	save_gapmin = sdata->gapmin;
	sdata->analysis = 1;
	sdata->gapmin = 0;
	values = sieve_to_depth(sdata, lowlimit, hiext, 0, 0, sieve_limit, &nv, 0, 0);
	sdata->analysis = save_analysis;
	sdata->gapmin = save_gapmin;

	mpz_sub(hiext, hiext, lowlimit);
	sh.vmax = mpz_get_u64(hiext);

	// sieve_to_depth returns offsets from lowlimit.  drop anything outside
	// [0, vmax] (e.g. values below lowlimit if the sieve start was moved).
	{
		uint64_t k = 0;
		int sorted = 1;
		for (i = 0; i < nv; i++)
		{
			if (values[i] <= sh.vmax)
			{
				if ((k > 0) && (values[i] <= values[k - 1]))
					sorted = 0;
				values[k++] = values[i];
			}
		}
		nv = k;
		if (!sorted)
		{
			qsort(values, nv, sizeof(uint64_t), gap_u64_cmp);
		}
	}

	gettimeofday(&tstop, NULL);
	if (sdata->VFLAG > 0)
	{
		printf("sieving found %" PRIu64 " survivors in %1.4f sec\n",
			nv, ytools_difftime(&tstart, &tstop));
	}

	if (nv == 0)
	{
		printf("no sieve survivors\n");
		free(values);
		mpz_clear(sh.base);
		mpz_clear(hiext); mpz_clear(p); mpz_clear(q); mpz_clear(r);
		return NULL;
	}

	sh.v = values;
	sh.nv = nv;

	// first index whose offset is beyond highlimit
	{
		uint64_t lo = 0, hi = nv;
		while (lo < hi)
		{
			uint64_t mid = lo + (hi - lo) / 2;
			if (values[mid] <= range) lo = mid + 1; else hi = mid;
		}
		sh.own_end = lo;
	}
	num_own = sh.own_end;

	// PRP routine selection, by the largest value we may test
	mpz_add(hiext, lowlimit, hiext);
	{
		int bits = (int)mpz_sizeinbase(hiext, 2);
		mpz_t tmp;
		mpz_init(tmp);

		mpz_tdiv_q_2exp(tmp, lowlimit, 64);
		sh.base_lo = mpz_get_u64(lowlimit);		// low 64 bits
		sh.base_hi = (bits < 128) ? mpz_get_u64(tmp) : 0;
		mpz_clear(tmp);

#ifdef USE_AVX512F
		if (bits < 52)
			sh.mode = GAP_PRP_VEC52;
		else if (bits < 104)
			sh.mode = GAP_PRP_VEC104;
		else
#endif
		if (bits < 64)
			sh.mode = GAP_PRP_SCALAR64;
		else if (bits < 128)
			sh.mode = GAP_PRP_SCALAR128;
		else
			sh.mode = GAP_PRP_GMP;
	}

	// segments: enough for every lane of every thread to have several,
	// but each long compared to a gap window so boundary overhead is small.
	{
		double win = (double)G0 * (double)nv / (double)(sh.vmax + 1);
		uint64_t minseg = (uint64_t)(GAP_MIN_SEG_WINDOWS * win) + 256;
		uint64_t target = sh.own_end / ((uint64_t)sh.nthreads * GAP_LANES * GAP_SEGS_PER_LANE) + 1;

		sh.seg_size = (target > minseg) ? target : minseg;
		sh.num_seg = (sh.own_end + sh.seg_size - 1) / sh.seg_size;
	}

	if (sdata->VFLAG > 0)
	{
		const char* mstr[] = { "base-2 SPRP 52x8", "base-2 SPRP 104x8",
			"base-2 SPRP 64x1", "base-2 SPRP 128x1", "GMP base-2 SPRP" };
		printf("searching %" PRIu64 " candidates in %" PRIu64 " segments of %" PRIu64
			" with %d threads x %d lanes, using %s%s\n",
			num_own, sh.num_seg, sh.seg_size, sh.nthreads, GAP_LANES,
			mstr[sh.mode], sh.verify ? " + BPSW anchors" : "");
		fflush(stdout);
	}

	gettimeofday(&tstart, NULL);

	th = (gap_thread_t*)xmalloc(sh.nthreads * sizeof(gap_thread_t));
	for (j = 0; j < sh.nthreads; j++)
	{
		memset(&th[j], 0, sizeof(gap_thread_t));
		th[j].sh = &sh;
		th[j].tid = j;
		th[j].next_seg = j;
		mpz_init(th[j].t1);
		mpz_init(th[j].t2);
		mpz_init(th[j].t3);
	}

	if (sh.nthreads == 1)
	{
		gap_search_thread(&th[0]);
	}
	else
	{
		gap_udata_t udata;
		tpool_t* tpool_data;

		udata.sh = &sh;
		udata.th = th;
		udata.sync_count = 0;

		tpool_data = tpool_setup(sh.nthreads, NULL, NULL, NULL, &gap_dispatch, &udata);
		tpool_add_work_fcn(tpool_data, &gap_work_fcn);
		tpool_go(tpool_data);
		free(tpool_data);
	}

	if (sdata->VFLAG > 0)
		printf("\n");

	// collect, close tails with GMP, confirm endpoints, compute merits
	for (j = 0; j < sh.nthreads; j++)
	{
		gap_thread_t* t = &th[j];
		uint64_t k;

		tot_tests += t->num_tests;
		tot_batches += t->num_batches;
		tot_verify += t->num_verify;

		// tails: anchors whose gap ran past the sieved data
		for (k = 0; k < t->ntails; k++)
		{
			gap_set_mpz(t, p, t->tails[k].p);
			for (;;)
			{
				uint64_t po, qo;

				mpz_nextprime(q, p);
				mpz_sub(r, p, lowlimit);
				po = mpz_get_u64(r);
				mpz_sub(r, q, lowlimit);
				qo = mpz_get_u64(r);

				// merit is checked below with the others
				if ((qo - po) >= gap_min_len(&sh, po))
					gap_record(t, po, qo);

				mpz_set(p, q);
				if (qo >= t->tails[k].stop)
					break;
			}
		}

		for (k = 0; k < t->ngaps; k++)
		{
			uint64_t g;
			double lnp, m;

			gap_set_mpz(t, p, t->gaps[k].p);
			gap_set_mpz(t, q, t->gaps[k].q);

			// endpoints were found with a base-2 SPRP; confirm with BPSW.
			// a pseudoprime endpoint only means the true gap is longer.
			if (mpz_bpsw_prp(q) == PRP_COMPOSITE)
			{
				mpz_set(r, q);
				mpz_nextprime(q, r);
			}
			if (mpz_bpsw_prp(p) == PRP_COMPOSITE)
			{
				mpz_set(r, p);
				gap_prevprime(p, r);
				if (mpz_cmp(p, lowlimit) < 0)
					continue;
			}

			mpz_sub(r, q, p);
			if (mpz_sizeinbase(r, 2) > 63)
				continue;
			g = mpz_get_u64(r);
			lnp = gap_mpz_ln(p);
			m = (double)g / lnp;

			if (m < merit)
				continue;

			mpz_sub(r, p, lowlimit);
			if (mpz_get_u64(r) > range)
				continue;

			if (nout == aout)
			{
				aout = aout ? 2 * aout : 64;
				out = (gap_out_t*)xrealloc(out, aout * sizeof(gap_out_t));
			}
			out[nout].p = mpz_get_u64(r);
			out[nout].g = g;
			out[nout].merit = m;
			nout++;
		}

		free(t->gaps);
		free(t->tails);
		mpz_clear(t->t1);
		mpz_clear(t->t2);
		mpz_clear(t->t3);
	}
	free(th);

	// sort and drop duplicates (possible only after endpoint corrections)
	if (nout > 0)
	{
		uint64_t k = 0;
		qsort(out, nout, sizeof(gap_out_t), gap_out_cmp);
		for (i = 0; i < nout; i++)
		{
			if ((k == 0) || (out[i].p != out[k - 1].p))
				out[k++] = out[i];
		}
		nout = k;
	}

	gettimeofday(&tstop, NULL);

	if (sdata->VFLAG > 0)
	{
		printf("gap search: %" PRIu64 " PRP tests on %" PRIu64 " candidates (%1.2f%%)"
			" in %" PRIu64 " batches (%1.2f lanes/batch)",
			tot_tests, num_own, num_own ? 100.0 * (double)tot_tests / (double)num_own : 0.0,
			tot_batches, tot_batches ? (double)tot_tests / (double)tot_batches : 0.0);
		if (tot_verify > 0)
			printf(", %" PRIu64 " BPSW anchor checks", tot_verify);
		printf(", %1.4f sec\n", ytools_difftime(&tstart, &tstop));
		printf("found %" PRIu64 " gaps with merit >= %1.4f\n", nout, merit);
	}

	result = (uint64_t*)xmalloc((2 * nout + 1) * sizeof(uint64_t));
	for (i = 0; i < nout; i++)
	{
		result[2 * i + 0] = out[i].p;
		result[2 * i + 1] = out[i].g;
	}
	*num_gaps = nout;

	if (PRIMES_TO_FILE && (nout > 0))
	{
		FILE* fid = fopen("prime_gaps.dat", "a");
		if (fid == NULL)
		{
			printf("fopen error: %s\n", strerror(errno));
			printf("can't open prime_gaps.dat for writing\n");
		}
		else
		{
			for (i = 0; i < nout; i++)
			{
				uint64_2gmp(out[i].p, r);
				mpz_add(p, lowlimit, r);
				gmp_fprintf(fid, "%" PRIu64 " %1.4f %Zd\n", out[i].g, out[i].merit, p);
			}
			fclose(fid);
		}
	}

	if (PRIMES_TO_SCREEN || ((sdata->VFLAG > 0) && (nout <= 100)))
	{
		for (i = 0; i < nout; i++)
		{
			uint64_2gmp(out[i].p, r);
			mpz_add(p, lowlimit, r);
			gmp_printf("gap %" PRIu64 ", merit %1.4f, from %Zd\n", out[i].g, out[i].merit, p);
		}
	}

	free(out);
	free(values);
	mpz_clear(sh.base);
	mpz_clear(hiext);
	mpz_clear(p);
	mpz_clear(q);
	mpz_clear(r);

	return result;
}
