/*----------------------------------------------------------------------
This source distribution is placed in the public domain by its author,
Ben Buhrow. You may use it for any purpose, free of charge,
without having to notify anyone. I disclaim any responsibility for any
errors.

Optionally, please be nice and tell me if you find this source to be
useful. Again optionally, if you add to the functionality present here
please consider making those additions public too, so that others may 
benefit from your work.	

Some parts of the code (and also this header), included in this 
distribution have been reused from other sources. In particular I 
have benefitted greatly from the work of Jason Papadopoulos's msieve @ 
www.boo.net/~jasonp, Scott Contini's mpqs implementation, and Tom St. 
Denis Tom's Fast Math library.  Many thanks to their kind donation of 
code to the public domain.
       				   --bbuhrow@gmail.com 11/2/10
----------------------------------------------------------------------*/

#include <inttypes.h>
#include "yafu_ecm.h"
#include "soe.h"
#include "factor.h"
#include "ytools.h"
#include <gmp_xface.h>
#include <signal.h>
#include <math.h>

#ifdef __MINGW32__
#include <sys/time.h>
#endif

// these are used by the top level function, so both YAFU and GMP-ECM
// paths must use these prototypes
void pm1_init(fact_obj_t *fobj);
void pm1_finalize(fact_obj_t *fobj);
void pm1exit(int sig);
int pm1_wrapper(fact_obj_t *fobj);
void pm1_print_B1_B2(fact_obj_t *fobj);

int PM1_ABORT;
uint64_t PM1_TMP_STG2_MAX;

#ifdef HAVE_GMP_ECM
#include <ecm.h>

typedef struct
{
	mpz_t gmp_n, gmp_factor;
	ecm_params params;
	uint32_t sigma;
	int stagefound;

} ecm_pm1_data_t;

ecm_pm1_data_t pm1_data;

void pm1_init(fact_obj_t *fobj)
{
	mpz_init(pm1_data.gmp_n);
	mpz_init(pm1_data.gmp_factor);
	ecm_init(pm1_data.params);
	pm1_data.params->method = ECM_PM1;
	PM1_TMP_STG2_MAX = fobj->pm1_obj.B2;

	return;
}

void pm1_finalize(fact_obj_t *fobj)
{
	ecm_clear(pm1_data.params);
	mpz_clear(pm1_data.gmp_n);
	mpz_clear(pm1_data.gmp_factor);
	fobj->pm1_obj.B2 = PM1_TMP_STG2_MAX;
	
	return;
}

int pm1_wrapper(fact_obj_t *fobj)
{
	int status;

    // timing variables
    struct timeval stopt;	// stop time of this job
    struct timeval startt;	// start time of this job
    double t_time;

    gettimeofday(&startt, NULL);

	mpz_set(pm1_data.gmp_n, fobj->pm1_obj.gmp_n);

	pm1_data.params->B1done = 1.0 + floor (1 * 128.) / 134217728.;
	if (fobj->VFLAG >= 3)
		pm1_data.params->verbose = fobj->VFLAG - 2;		

	if (fobj->pm1_obj.stg2_is_default == 0)
	{
		//not default, tell gmp-ecm to use the requested B2
		//printf("using requested B2 value\n");
		uint64_2gmp(fobj->pm1_obj.B2, pm1_data.params->B2);
	}

	status = ecm_factor(pm1_data.gmp_factor, pm1_data.gmp_n,
			(double)fobj->pm1_obj.B1, pm1_data.params);

	mpz_set(fobj->pm1_obj.gmp_n, pm1_data.gmp_n);

	//NOTE: this required a modification to the GMP-ECM source code in pp1.c
	//in order to get the automatically computed B2 value out of the
	//library
	//gmp2mp(pp1_data.params->B2,f);
	//WILL_STG2_MAX = z264(f);

	mpz_set(fobj->pm1_obj.gmp_f, pm1_data.gmp_factor);

	//the return value is the stage the factor was found in, if no error
	pm1_data.stagefound = status;


    gettimeofday(&stopt, NULL);
    t_time = ytools_difftime(&startt, &stopt);
	fobj->pm1_obj.ttime = t_time;

    if (fobj->VFLAG > 0)
    {
        printf("pm1: Process took %1.4f seconds.\n", t_time);
    }

	return status;
}


// top level routine: the only one visible to the rest of the program
#if defined(USE_AVX512F)
// use the vectorized P+/-1 (avxppm1.c) in place of GMP-ECM's P-1?
static int pm1_use_vecppm1(fact_obj_t* fobj)
{
	return (fobj->pm1_obj.use_vecppm1 &&
		!fobj->ecm_obj.prefer_gmpecm &&
		fobj->HAS_AVX512F &&
		(mpz_sizeinbase(fobj->pm1_obj.gmp_n, 2) >= 64));
}
#endif

void pollard_loop(fact_obj_t *fobj)
{
	//run pollard's p-1 algorithm once on the input, using a 
	//32 bit random base
	//expects the input in pm1_obj->gmp_n
	mpz_t d,t;
	clock_t start, stop;
	UNUSED_VAR double tt;

	// nothing run yet (the work model reads these after the call)
	fobj->pm1_obj.last_valid = 0;

	//check for trivial cases
	if ((mpz_cmp_ui(fobj->pm1_obj.gmp_n, 1) == 0) || (mpz_cmp_ui(fobj->pm1_obj.gmp_n, 0) == 0))
		return;

	if (mpz_cmp_ui(fobj->pm1_obj.gmp_n, 2) == 0)
		return;
		
	start = clock();

	if (is_mpz_prp(fobj->pm1_obj.gmp_n, fobj->NUM_WITNESSES))
	{
        char* s = mpz_get_str(NULL, 10, fobj->pm1_obj.gmp_n);
		logprint_oc(fobj->flogname, "a","prp%d = %s\n", gmp_base10(fobj->pm1_obj.gmp_n), s);
        free(s);

		add_to_factor_list(fobj->factors, fobj->pm1_obj.gmp_n,
            fobj->VFLAG, fobj->NUM_WITNESSES, 0);

		stop = clock();
        tt = (double)(stop - start) / (double)CLOCKS_PER_SEC;
		mpz_set_ui(fobj->pm1_obj.gmp_n, 1);
		return;
	}

#if defined(USE_AVX512F)
	// vectorized P+/-1: VECLEN P+1 bases at once, about half of which are
	// P-1 tests for any given factor, so both are covered for little more
	// than the price of one GMP-ECM P-1.
	if (pm1_use_vecppm1(fobj))
	{
		pm1_print_B1_B2(fobj);
		if (fobj->VFLAG >= 0)
		{
			if (fobj->pm1_obj.vec_stg2_fft)
				printf("pm1: using vec P+/-1 with 8 bases, FFT stage 2 on all lanes (%s B2)\n",
					(fobj->pm1_obj.vec_stg2_fft == 2) ? "automatic" : "GMP-ECM-sized");
			else
				printf("pm1: using vec P+/-1 with 8 bases, GMP-ECM stage 2 on %d lanes\n",
					fobj->pm1_obj.vec_stg2_lanes);
		}
		vecPPM1_1N_core(fobj, fobj->pm1_obj.gmp_n, fobj->pm1_obj.B1,
			fobj->pm1_obj.B2, fobj->pm1_obj.stg2_is_default,
			fobj->pm1_obj.vec_stg2_lanes, &fobj->pp1_obj.lcg_state);
		return;
	}
#endif

	//initialize the flag to watch for interrupts, and set the
	//pointer to the function to call if we see a user interrupt
	PM1_ABORT = 0;
	signal(SIGINT,pm1exit);

	//initialize some local args
	mpz_init(d);
	mpz_init(t);	

	pm1_init(fobj);
		
	pm1_print_B1_B2(fobj);
	pm1_wrapper(fobj);

	// what this run covered: one side (p - 1), the B2 GMP-ECM chose (it
	// writes its default back into params->B2; if not, a fit of its default)
	fobj->pm1_obj.last_B1 = (double)fobj->pm1_obj.B1;
	if (mpz_sgn(pm1_data.params->B2) > 0)
		fobj->pm1_obj.last_B2 = mpz_get_d(pm1_data.params->B2);
	else if (fobj->pm1_obj.stg2_is_default == 0)
		fobj->pm1_obj.last_B2 = (double)fobj->pm1_obj.B2;
	else
		fobj->pm1_obj.last_B2 = 1.75e9 * pow((double)fobj->pm1_obj.B1 / 1e6, 1.74);
	fobj->pm1_obj.last_sides = 1;
	fobj->pm1_obj.last_c1 = 1.0;
	fobj->pm1_obj.last_c2 = 1.0;
	fobj->pm1_obj.last_valid = 1;
	if (fobj->VFLAG > 1)
		printf("pm1: GMP-ECM P-1 covered B1 = %1.0f, B2 = %1.4g\n",
			fobj->pm1_obj.last_B1, fobj->pm1_obj.last_B2);

	//check to see if 'f' is non-trivial
	if ((mpz_cmp_ui(fobj->pm1_obj.gmp_f, 1) > 0)
		&& (mpz_cmp(fobj->pm1_obj.gmp_f, fobj->pm1_obj.gmp_n) < 0))
	{				
		//non-trivial factor found
		stop = clock();
		tt = (double)(stop - start)/(double)CLOCKS_PER_SEC;
		
        char* s = mpz_get_str(NULL, 10, fobj->pm1_obj.gmp_f);
        //check if the factor is prime
		if (is_mpz_prp(fobj->pm1_obj.gmp_f, fobj->NUM_WITNESSES))
		{
			add_to_factor_list(fobj->factors, fobj->pm1_obj.gmp_f,
                fobj->VFLAG, fobj->NUM_WITNESSES, 0);

			if (fobj->VFLAG >= 0)
				gmp_printf("pm1: found prp%d factor = %Zd\n",
				gmp_base10(fobj->pm1_obj.gmp_f), fobj->pm1_obj.gmp_f);

			logprint_oc(fobj->flogname, "a","prp%d = %s\n",
				gmp_base10(fobj->pm1_obj.gmp_f), s);
		}
		else
		{
			add_to_factor_list(fobj->factors, fobj->pm1_obj.gmp_f,
                fobj->VFLAG, fobj->NUM_WITNESSES, 0);

			if (fobj->VFLAG >= 0)
				gmp_printf("pm1: found c%d factor = %Zd\n",
				gmp_base10(fobj->pm1_obj.gmp_f), fobj->pm1_obj.gmp_f);

			logprint_oc(fobj->flogname, "a","c%d = %s\n",
				gmp_base10(fobj->pm1_obj.gmp_f), s);
		}
        free(s);
		start = clock();

		//reduce input
		mpz_tdiv_q(fobj->pm1_obj.gmp_n, fobj->pm1_obj.gmp_n, fobj->pm1_obj.gmp_f);
	}

	pm1_finalize(fobj);

	//watch for an abort
	if (PM1_ABORT)
	{
		print_factors(fobj);
		exit(1);
	}

	signal(SIGINT,NULL);
	mpz_clear(d);
	mpz_clear(t);

	return;
}

void pm1_print_B1_B2(fact_obj_t *fobj)
{
	char suffix;
	char stg1str[20];
	char stg2str[20];

	if (fobj->pm1_obj.B1 % 1000000000 == 0)
	{
		suffix = 'B';
		sprintf(stg1str,"%" PRIu64 "%c",fobj->pm1_obj.B1 / 1000000000, suffix);
	}
	else if (fobj->pm1_obj.B1 % 1000000 == 0)
	{
		suffix = 'M';
		sprintf(stg1str,"%" PRIu64 "%c",fobj->pm1_obj.B1 / 1000000, suffix);
	}
	else if (fobj->pm1_obj.B1 % 1000 == 0)
	{
		suffix = 'K';
		sprintf(stg1str,"%" PRIu64 "%c",fobj->pm1_obj.B1 / 1000, suffix);
	}
	else
	{
		sprintf(stg1str,"%" PRIu64,fobj->pm1_obj.B1);
	}

	if (fobj->pm1_obj.stg2_is_default == 0)
	{
		if (fobj->pm1_obj.B2 % 1000000000 == 0)
		{
			suffix = 'B';
			sprintf(stg2str,"%" PRIu64 "%c",fobj->pm1_obj.B2 / 1000000000, suffix);
		}
		else if (fobj->pm1_obj.B2 % 1000000 == 0)
		{
			suffix = 'M';
			sprintf(stg2str,"%" PRIu64 "%c",fobj->pm1_obj.B2 / 1000000, suffix);
		}
		else if (fobj->pm1_obj.B2 % 1000 == 0)
		{
			suffix = 'K';
			sprintf(stg2str,"%" PRIu64 "%c",fobj->pm1_obj.B2 / 1000, suffix);
		}
		else
		{
			sprintf(stg2str,"%" PRIu64 "",fobj->pm1_obj.B2);
		}
	}
	else
		sprintf(stg2str, "gmp-ecm default");

	if (fobj->VFLAG >= 0)
	{
		printf("pm1: starting B1 = %s, B2 = %s on C%d",
			stg1str,stg2str, (int)gmp_base10(fobj->pm1_obj.gmp_n));
		fflush(stdout);	
	}

	logprint_oc(fobj->flogname, "a", "pm1: starting B1 = %s, B2 = %s on C%d\n",
		stg1str,stg2str, (int)gmp_base10(fobj->pm1_obj.gmp_n));

		//need a new line to make screen output look right, when
		//using GMP-ECM, because the "processed" status is not printed
	if (fobj->VFLAG >= 0)
		printf("\n");

	return;
}

void pm1exit(int sig)
{
	printf("\nAborting...\n");
	PM1_ABORT = 1;
	return;
}

#else

void pm1_init(fact_obj_t* fobj)
{

}
void pm1_finalize(fact_obj_t* fobj)
{

}
void pm1exit(int sig)
{

}
int pm1_wrapper(fact_obj_t* fobj)
{

}
void pm1_print_B1_B2(fact_obj_t* fobj)
{

}

// external entry point
void pollard_loop(fact_obj_t* fobj)
{

}

#endif
