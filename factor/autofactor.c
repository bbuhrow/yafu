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
       				   --bbuhrow@gmail.com 3/26/10
----------------------------------------------------------------------*/

#include <inttypes.h>
#include <stdio.h>
#include "yafu.h"
#include "soe.h"
#include "factor.h"
#include "qs.h"
#include "nfs.h"
#include "nfs_impl.h"
#include "yafu_ecm.h"
#include "ecm_bayes.h"
#include "ytools.h"
#include "mpz_aprcl.h"
#include "cmdOptions.h"
#include <stdint.h>
#include <errno.h>
#include <string.h>
#include <sys/stat.h>
#include "autofactor.h"
#include "gmp.h"
#ifdef HAVE_GMP_ECM
#include "ecm.h"
#endif
#include "microecm.h"
#include "microecm_edw.h"
#include "tinyecm_edw.h"
#include "kmpqs/kmpqs.h"

#ifdef __MINGW32__
#include <sys/time.h>
#endif

#include <math.h>

#include "autofactor_priv.h"

// -plan bayesian cost estimates supplied by bayessim() (NULL: the tune data)
bayes_cost_hook_t *bayes_cost_hook = NULL;

// local functions to do state based factorization
double get_qs_time_estimate(fact_obj_t *fobj, mpz_t b);
double get_gnfs_time_estimate(fact_obj_t *fobj, mpz_t b);
void do_work(enum factorization_state method, factor_work_t *fwork, mpz_t b, fact_obj_t *fobj);
enum factorization_state schedule_work(factor_work_t *fwork, mpz_t b, fact_obj_t *fobj);
int check_if_done(fact_obj_t *fobj, factor_work_t* fwork, mpz_t N);
uint32_t  get_ecm_curves_done(factor_work_t *fwork, enum factorization_state state);
uint32_t  set_ecm_curves_done(factor_work_t *fwork, enum factorization_state state, uint32_t  curves_done);
//uint32_t  get_max_ecm_curves(factor_work_t *fwork, enum factorization_state state);
void set_work_params(factor_work_t *fwork, enum factorization_state state);
int check_tune_params(fact_obj_t *fobj);
enum factorization_state get_next_state(factor_work_t *fwork, fact_obj_t *fobj);
//double compute_ecm_work_done(factor_work_t *fwork, int disp, FILE *log, int VFLAG, int LOGFLAG);
void init_factor_work(factor_work_t *fwork, fact_obj_t *fobj);
void interp_and_set_curves(factor_work_t *fwork, fact_obj_t *fobj, 
	enum factorization_state state, double work_done,
	double target_digits, int log_results);
void write_factor_json(fact_obj_t* fobj, factor_work_t* fwork,
	struct timeval* start, struct timeval* stop);

double get_qs_time_estimate(fact_obj_t *fobj, mpz_t b)
{
	//using rough empirical scaling equations, number size, information
	//on cpu type, architecture, speed, and compilation options, 
	//compute how long we think siqs would take to finish a factorization
	enum cpu_type cpu;
	double estimate;
	int digits = gmp_base10(b);

	cpu = ytools_get_cpu_type();
	estimate = fobj->qs_obj.qs_multiplier * exp(fobj->qs_obj.qs_exponent * digits);

	//adjust for multi-threaded qs
	//if we assume threading is perfect, we'll get a smaller estimate for
	//qs than we can really achieve, resulting in less ECM, so fudge it a bit
	if (fobj->THREADS > 1)
	{
		switch (cpu)
		{
		case 0:
		case 1:
		case 2:	
		case 3:
		case 4:
		case 5:			
		case 6:
		case 7:
		case 8:
			estimate = estimate / ((double)fobj->THREADS * 0.75);
			break;
		case 9:
		case 10:
			estimate = estimate / ((double)fobj->THREADS * 0.90);
			break;

		default:
			estimate = estimate / ((double)fobj->THREADS * 0.75);
			break;
		}
	}

	if (fobj->VFLAG >= 2)
		printf("fac: QS time estimation from tune data = %1.2f sec\n", estimate);

	return estimate;
}

double get_gnfs_time_estimate(fact_obj_t *fobj, mpz_t b)
{
	// using rough empirical scaling equations, number size, information
	// on cpu type, architecture, speed, and compilation options, 
	// compute how long we think gnfs would take to finish a factorization
	enum cpu_type cpu;
	double estimate;
	int digits = gmp_base10(b);

	cpu = ytools_get_cpu_type();
	estimate = fobj->nfs_obj.gnfs_multiplier * exp(fobj->nfs_obj.gnfs_exponent * digits);

	// adjust for multi-threaded nfs
	// if we assume threading is perfect, we'll get a smaller estimate for
	// nfs than we can really achieve, resulting in less ECM, so fudge it a bit
	if (fobj->THREADS > 1)
	{
		switch (cpu)
		{
		case 0:
		case 1:
		case 2:	
		case 3:
		case 4:
		case 5:			
		case 6:
		case 7:
		case 8:
			estimate = estimate / ((double)fobj->THREADS * 0.75);
			break;
		case 9:
		case 10:
			estimate = estimate / ((double)fobj->THREADS * 0.90);
			break;

		default:
			estimate = estimate / ((double)fobj->THREADS * 0.75);
			break;
		}
	}

	if (fobj->VFLAG >= 2)
		printf("fac: GNFS time estimation from tune data = %1.2f sec\n", estimate);

	return estimate;
}

enum job_type_e determine_job_type(fact_obj_t* fobj, int* snfs_equiv_size)
{
	// intended to be called during autofactorization jobs.
	// for the given input and user options, determine the appropriate
	// end goal: snfs, gnfs, siqs, or none of these.
	enum job_type_e target_job_type = job_unknown;
	int numdigits = gmp_base10(fobj->N);
	int lindep_form = 0;
	snfs_t* poly;

	// equivalent gnfs size of the snfs job, if snfs is chosen (else 0)
	*snfs_equiv_size = 0;

#ifdef USE_NFS

	if ((fobj->nfs_obj.skip_snfs_check) || (numdigits < 60))
	{
		poly = NULL;
	}
	else
	{
		// this is a factor() run: restore the original input.  More
		// forms are likely to be detected if small factors haven't been removed.
		// snfs_find_form is an nfs function, so we first need to put the current input
		// into nfs_obj's copy of the current input.
		mpz_set(fobj->nfs_obj.gmp_n, fobj->N);

		// now find the form
		poly = snfs_find_form(fobj, fobj->input_N);

		// snfs_find_form can discover factors!  if it did, it will reduce nfs's copy of 
		// the current input, so copy that back to autofactor's current input.
		mpz_set(fobj->N, fobj->nfs_obj.gmp_n);
	}

	if (poly == NULL && fobj->nfs_obj.lindep_poly_search > 0 &&
		!fobj->nfs_obj.skip_snfs_check && numdigits >= 60)
	{
		poly = (snfs_t*)malloc(sizeof(snfs_t));
		if (poly != NULL)
		{
			snfs_init(poly);
			poly->form_type = SNFS_LUCAS;
			poly->coeff1 = 1;
			poly->coeff2 = -1;
			mpz_set(poly->n, fobj->N);
			lindep_form = 1;
			if (fobj->VFLAG >= 0)
				printf("fac: trying Fibonacci LLL form detection\n");
		}
		else if (fobj->VFLAG >= 0)
		{
			printf("fac: unable to allocate Fibonacci LLL form marker\n");
		}
	}

	if (poly == NULL)
	{
		// change this to reflect the fact that we tried and failed to find
		// a SNFS polynomial for this input. (or the user wants to skip
		// the poly check and ignore any snfs-able inputs).
		fobj->autofact_obj.has_snfs_form = 0;

		if (fobj->autofact_obj.only_pretest > 1)
		{
			target_job_type = job_ecm;	// ecm only
		}
		else if (fobj->nfs_obj.gnfs == 1)
		{
			// user specifically requested gnfs
			target_job_type = job_gnfs;
		}
		else if (fobj->nfs_obj.snfs == 1)
		{
			// user specifically requested snfs... but we found no snfs form.
			// the .snfs flag is only set if the snfs() function is used,
			// so we should never get here.  print a warning if we do.
			printf("fac: should not see .snfs flag in autofactor\n");
			target_job_type = job_snfs;
		}
		else
		{
			if (numdigits < fobj->autofact_obj.qs_gnfs_xover)
			{
				target_job_type = job_siqs;
			}
			else
			{
				target_job_type = job_gnfs;
			}
		}
	}
	else
	{
		nfs_job_t job;
		int snfs_status = 0;
		int gnfs_size;

		// we found a SNFS form, which is now stored in poly->n.  Remember this
		// so we don't have to keep finding it.
		fobj->autofact_obj.has_snfs_form = (int)poly->form_type;

		// the fact that it has a SNFS form doesn't mean we will do snfs on it though.
		// that depends on the quality of the snfs polynomial, the size of the
		// input itself, and several user options.  To begin sorting it out, we
		// first need to generate an actual polynomial for the form.  
		mpz_set(fobj->nfs_obj.gmp_n, fobj->N);

		snfs_status = snfs_choose_poly(fobj, &job, poly, 0);
		if (snfs_status == 0)
			fobj->autofact_obj.has_snfs_form = 0;

		// snfs_choose_poly can discover factors!  if it did, it will reduce nfs's copy of 
		// the current input, so copy that back to autofactor's current input.
		mpz_set(fobj->N, fobj->nfs_obj.gmp_n);

		// the gnfs size of the current input
		gnfs_size = (int)mpz_sizeinbase(fobj->N, 10);

		// the equivalent gnfs size of the current best snfs poly found for this input
		int equiv_gnfs_size = 999999;

		if (snfs_status > 0)
		{
			// figure out the best method to use based on input size,
			// poly quality, user options, and tune parameters
			equiv_gnfs_size = est_gnfs_size_via_poly(job.snfs);

			printf("fac: gnfs size is %d, equivalent gnfs size of snfs poly is %d\n",
				gnfs_size, equiv_gnfs_size);

			// a user-specified crossover (-xover / -snfs_xover) trumps tune
			// data, here and in schedule_work, so both agree on the method.
			int have_tune = check_tune_params(fobj) && !fobj->autofact_obj.prefer_xover;

			double qs_time_est = 9999999.0;
			double gnfs_time_est = 9999999.0;
			double snfs_time_est = 9999999.0;
			if (have_tune)
			{
				qs_time_est = get_qs_time_estimate(fobj, fobj->N);
				gnfs_time_est = get_gnfs_time_estimate(fobj, fobj->N);
				mpz_t b;
				mpz_init(b);
				mpz_set_ui(b, 10);
				mpz_pow_ui(b, b, (unsigned long)equiv_gnfs_size);
				snfs_time_est = get_gnfs_time_estimate(fobj, b);
				mpz_clear(b);

				printf("fac: tune estimates: siqs = %1.2f, gnfs = %1.2f, snfs = %1.2f\n",
					qs_time_est, gnfs_time_est, snfs_time_est);
			}

			// choose between snfs, gnfs, and siqs based on their sizes and user options
			if (fobj->autofact_obj.only_pretest > 1)
			{
				target_job_type = job_ecm;	// ecm only
				printf("chosing ecm based on pretest option\n");
				logprint_oc(fobj->flogname, "a", "gnfs size: %d, equivalent gnfs size of snfs poly: %d, "
					"chosing ecm based on pretest option\n", gnfs_size, equiv_gnfs_size);
			}
			else if (fobj->nfs_obj.gnfs == 1)
			{
				// user specifically requested gnfs
				target_job_type = job_gnfs;
				printf("chosing gnfs based on user selection\n");
				logprint_oc(fobj->flogname, "a",  "gnfs size: %d, equivalent gnfs size of snfs poly: %d, "
					"chosing gnfs based on user selection\n", gnfs_size, equiv_gnfs_size);
			}
			else if (fobj->nfs_obj.snfs == 1)
			{
				// user specifically requested snfs
				//printf("fac: should not see .snfs flag in autofactor\n");
				target_job_type = job_snfs;
				printf("chosing snfs based on user selection\n");
				logprint_oc(fobj->flogname, "a",  "gnfs size: %d, equivalent gnfs size of snfs poly: %d, "
					"chosing snfs based on user selection\n", gnfs_size, equiv_gnfs_size);
			}
			else if (lindep_form && equiv_gnfs_size < gnfs_size)
			{
				target_job_type = job_snfs;
				printf("fac: choosing SNFS: LLL polynomial estimate %d digits is smaller than GNFS size %d\n",
					equiv_gnfs_size, gnfs_size);
				logprint_oc(fobj->flogname, "a",
					"choosing SNFS: LLL polynomial estimate %d digits is smaller than GNFS size %d\n",
					equiv_gnfs_size, gnfs_size);
			}
			else if (have_tune)
			{
				// if we have tune data, use it to determine best method
				if (qs_time_est < gnfs_time_est)
				{
					if (qs_time_est < snfs_time_est)
					{
						target_job_type = job_siqs;
					}
					else if (gnfs_time_est < snfs_time_est)
					{
						target_job_type = job_gnfs;
					}
					else
					{
						target_job_type = job_snfs;
					}
				}
				else if (qs_time_est < snfs_time_est)
				{
					if (qs_time_est < gnfs_time_est)
					{
						target_job_type = job_siqs;
					}
					else if (gnfs_time_est < snfs_time_est)
					{
						target_job_type = job_gnfs;
					}
					else
					{
						target_job_type = job_snfs;
					}
				}
				else if (gnfs_time_est < snfs_time_est)
				{
					target_job_type = job_gnfs;
				}
				else
				{
					target_job_type = job_snfs;
				}

				char jobtype[32];
				switch (target_job_type)
				{
				case 0: strcpy(jobtype, "snfs"); break;
				case 1: strcpy(jobtype, "gnfs"); break;
				case 2: strcpy(jobtype, "siqs"); break;
				case 3: strcpy(jobtype, "ecm"); break;
				case 4: strcpy(jobtype, "unknown"); break;
				}

				printf("fac: chosing %s based on tune estimates\n", jobtype);
				logprint_oc(fobj->flogname, "a", "gnfs size: %d, equivalent gnfs size of snfs poly: %d\n",
					gnfs_size, equiv_gnfs_size);
				logprint_oc(fobj->flogname, "a", "chosing %s based on tune estimates: "
					"siqs = %1.2f, gnfs = %1.2f, snfs = %1.2f\n",
					jobtype, qs_time_est, gnfs_time_est, snfs_time_est);
			}
			// otherwise look at crossovers
			else if ((equiv_gnfs_size <= (gnfs_size + 3)) &&
				(gnfs_size < fobj->autofact_obj.qs_snfs_xover))
			{
				// snfs easier than gnfs but siqs size below siqs xover
				target_job_type = job_siqs;
				printf("chosing siqs based on qs/snfs crossover %1.2f\n",
					fobj->autofact_obj.qs_snfs_xover);
				logprint_oc(fobj->flogname, "a", "gnfs size: %d, equivalent gnfs size of snfs poly: %d, "
					"chosing siqs based on qs/snfs crossover %1.2f\n",
					gnfs_size, equiv_gnfs_size, fobj->autofact_obj.qs_snfs_xover);
			}
			else if ((equiv_gnfs_size <= (gnfs_size + 3)) &&
				(gnfs_size >= fobj->autofact_obj.qs_snfs_xover))
			{
				// snfs easier than gnfs and siqs
				target_job_type = job_snfs;
				printf("chosing snfs based on qs/snfs crossover %1.2f\n",
					fobj->autofact_obj.qs_snfs_xover);
				logprint_oc(fobj->flogname, "a", "gnfs size: %d, equivalent gnfs size of snfs poly: %d, "
					"chosing snfs based on qs/snfs crossover %1.2f\n",
					gnfs_size, equiv_gnfs_size, fobj->autofact_obj.qs_snfs_xover);
			}
			else
			{
				if (gnfs_size < fobj->autofact_obj.qs_gnfs_xover)
				{
					// gnfs but below this crossover
					target_job_type = job_siqs;
					printf("chosing siqs based on qs/gnfs crossover %1.2f\n",
						fobj->autofact_obj.qs_gnfs_xover);
					logprint_oc(fobj->flogname, "a",  "gnfs size: %d, equivalent gnfs size of snfs poly: %d, "
						"chosing siqs based on qs/gnfs crossover %1.2f\n",
						gnfs_size, equiv_gnfs_size, fobj->autofact_obj.qs_gnfs_xover);
				}
				else
				{
					// if none of the above, target gnfs on this input.
					target_job_type = job_gnfs;
					printf("chosing gnfs based on qs/gnfs crossover %1.2f\n",
						fobj->autofact_obj.qs_gnfs_xover);
					logprint_oc(fobj->flogname, "a",  "gnfs size: %d, equivalent gnfs size of snfs poly: %d, "
						"chosing gnfs based on qs/gnfs crossover %1.2f\n",
						gnfs_size, equiv_gnfs_size, fobj->autofact_obj.qs_gnfs_xover);
				}
			}
		}
		else if (snfs_status < 0)
		{
			// choose poly made our decision
			if (gnfs_size < fobj->autofact_obj.qs_gnfs_xover)
			{
				// gnfs but below this crossover
				target_job_type = job_siqs;
				printf("gnfs size: %d, snfs job flagged as better by gnfs, "
					"chosing siqs based on qs/gnfs crossover %1.2f\n",
					gnfs_size, fobj->autofact_obj.qs_gnfs_xover);
				logprint_oc(fobj->flogname, "a",  "gnfs size: %d, snfs job flagged as better by gnfs, "
					"chosing siqs based on qs/gnfs crossover %1.2f\n",
					gnfs_size, fobj->autofact_obj.qs_gnfs_xover);
			}
			else
			{
				// if none of the above, target gnfs on this input.
				target_job_type = job_gnfs;
				printf("gnfs size: %d, snfs job flagged as better by gnfs, "
					"chosing gnfs\n", gnfs_size);
				logprint_oc(fobj->flogname, "a",  "gnfs size: %d, snfs job flagged as better by gnfs, "
					"chosing gnfs\n", gnfs_size);
			}
		}
		else if (snfs_status == 0)
		{
			printf("fac: unexpectedly found no SNFS polynomials\n");
			// choose between snfs, gnfs, and siqs based on their sizes and user options
			if (fobj->autofact_obj.only_pretest > 1)
			{
				target_job_type = job_ecm;	// ecm only
				logprint_oc(fobj->flogname, "a",  "gnfs size: %d, unexpectedly found no SNFS polynomials, "
					"chosing ecm based on pretest option\n", gnfs_size);
			}
			else if (fobj->nfs_obj.gnfs == 1)
			{
				// user specifically requested gnfs
				target_job_type = job_gnfs;
				logprint_oc(fobj->flogname, "a",  "gnfs size: %d, unexpectedly found no SNFS polynomials, "
					"chosing gnfs based on user selection\n", gnfs_size);
			}
			else if (fobj->nfs_obj.snfs == 1)
			{
				// user specifically requested snfs... but we found no snfs form.
				printf("fac: should not see .snfs flag in autofactor\n");
				target_job_type = job_snfs;
				logprint_oc(fobj->flogname, "a",  "gnfs size: %d, unexpectedly found no SNFS polynomials, "
					"chosing snfs based on user selection\n", gnfs_size);
			}
			else
			{
				if (gnfs_size < fobj->autofact_obj.qs_gnfs_xover)
				{
					// gnfs but below this crossover
					target_job_type = job_siqs;
					logprint_oc(fobj->flogname, "a",  "gnfs size: %d, unexpectedly found no SNFS polynomials, "
						"chosing siqs based on qs/gnfs crossover %1.2f\n",
						gnfs_size, fobj->autofact_obj.qs_gnfs_xover);
				}
				else
				{
					// if none of the above, target gnfs on this input.
					target_job_type = job_gnfs;
					logprint_oc(fobj->flogname, "a",  "gnfs size: %d, unexpectedly found no SNFS polynomials, "
						"chosing gnfs based on qs/gnfs crossover %1.2f\n",
						gnfs_size, fobj->autofact_obj.qs_gnfs_xover);
				}
			}
		}

		if (snfs_status > 0)
		{
			*snfs_equiv_size = equiv_gnfs_size;
		}

		// don't need the poly anymore.  If this ends up actually going
		// to snfs, the cached form/lindep results are reused there.
		if ((snfs_status > 0) && (job.snfs != NULL))
		{
			snfs_clear(job.snfs);
			free(job.snfs);
			job.snfs = NULL;
		}
		snfs_clear(poly);
		free(poly);
	}

	// below 75 digits nfs is not competitive (and the nfs parameter tables
	// start at 75 digits): use siqs unless gnfs was explicitly requested.
	if (((target_job_type == job_snfs) || (target_job_type == job_gnfs)) &&
		(gmp_base10(fobj->N) < 75) && (fobj->nfs_obj.gnfs == 0) && (fobj->nfs_obj.snfs == 0))
	{
		if (fobj->VFLAG > 0)
			printf("fac: input below 75 digits, using siqs instead of nfs\n");
		target_job_type = job_siqs;
		*snfs_equiv_size = 0;
	}

#else
	fobj->autofact_obj.has_snfs_form = 0;
	if (fobj->autofact_obj.only_pretest > 1)
	{
		target_job_type = job_ecm;	// ecm only
	}
	else
	{
		target_job_type = job_siqs;		// only choice if we have no NFS
	}
#endif

#ifdef USE_NFS
	if (target_job_type == job_siqs)
		snfs_clear_detection_cache(fobj);
#endif

	return target_job_type;
}

void do_work(enum factorization_state method, factor_work_t *fwork, 
	mpz_t b, fact_obj_t *fobj)
{
	uint32_t  tmp1;
	uint64_t  tmp2;	
	struct timeval tstart, tstop;
	double t_time;
	uint32_t  curves_done;
	
	mpz_set(fobj->N, b);

	if (0) //mpz_cmp_ui(b, 1) <= 0)
	{
		gmp_printf("asked to do work on input = %Zd\n", b);
		printf("here are the factors I know about:\n");
		print_factors(fobj);
		gmp_printf("here was the original input: %Zd\n", fobj->N);
		printf("please report this bug\n");
		exit(1);
	}

	gettimeofday(&tstart, NULL);

	switch (method)
	{
	case state_trialdiv:

        // if larger than a small bound, do a perfect power check
        fobj->prime_threshold = fwork->tdiv_max_limit * fwork->tdiv_max_limit;
        
        if ((mpz_cmp_u64(b, fobj->prime_threshold) > 0) &&
            mpz_perfect_power_p(b))
        {
            if (fobj->VFLAG > 0)
            {
                printf("fac: input is a perfect power\n");
            }

            logprint_oc(fobj->flogname, "a", "input is a perfect power\n");
            factor_perfect_power(fobj, b);
            break;
        }

        // then do all of the tdiv work requested
        if (fobj->VFLAG >= 0)
            printf("div: primes less than %d\n", fwork->tdiv_max_limit);
        
        mpz_set(fobj->div_obj.gmp_n, b);
        fobj->div_obj.print = 1;
        fobj->div_obj.limit = fwork->tdiv_max_limit;
        zTrial(fobj);
        mpz_set(b, fobj->div_obj.gmp_n);

        // record the work done
        fwork->tdiv_limit = fwork->tdiv_max_limit;

        // measure time for this completed work
        gettimeofday(&tstop, NULL);
        t_time = ytools_difftime(&tstart, &tstop);

        fwork->trialdiv_time = t_time;
        fwork->total_time += t_time;

		break;

	case state_rho:

		if (mpz_perfect_square_p(b))
		{
			if (fobj->VFLAG > 0)
				printf("fac: input is a perfect square\n");

			mpz_sqrt(b, b);

			add_to_factor_list(fobj->factors, b,
				fobj->VFLAG, fobj->NUM_WITNESSES, 0);

			mpz_set_ui(b, 1);

			// measure time for this completed work
			gettimeofday(&tstop, NULL);
			t_time = ytools_difftime(&tstart, &tstop);

			fwork->rho_bases = fwork->rho_max_bases;
			fwork->rho_iterations = fwork->rho_max_iterations;
			fwork->rho_time = t_time;
			fwork->total_time += t_time;
			break;
		}

		if (mpz_perfect_power_p(b))
		{
			if (fobj->VFLAG > 0)
				printf("fac: input is a perfect power\n");

			factor_perfect_power(fobj, b);

			// measure time for this completed work
			gettimeofday(&tstop, NULL);
			t_time = ytools_difftime(&tstart, &tstop);

			fwork->rho_bases = fwork->rho_max_bases;
			fwork->rho_iterations = fwork->rho_max_iterations;
			fwork->rho_time = t_time;
			fwork->total_time += t_time;
			break;
		}

		// do all of the rho work requested
		mpz_set(fobj->rho_obj.gmp_n,b);
		brent_loop(fobj);
		mpz_set(b,fobj->rho_obj.gmp_n);

		// record the work done
		fwork->rho_bases = fwork->rho_max_bases;
		fwork->rho_iterations = fwork->rho_max_iterations;

		// measure time for this completed work
		gettimeofday (&tstop, NULL);
        t_time = ytools_difftime(&tstart, &tstop);

		fwork->rho_time = t_time;
		fwork->total_time += t_time;
		break;

	case state_fermat:
		// do all of the fermat work requested
		if (fobj->VFLAG >= 0)
			printf("fmt: %d iterations\n", fwork->fermat_max_iterations);
		mpz_set(fobj->div_obj.gmp_n,b);
		zFermat(fwork->fermat_max_iterations, 1, fobj);
		mpz_set(b,fobj->div_obj.gmp_n);

		// record the work done
		fwork->fermat_iterations = fwork->fermat_max_iterations;

		// measure time for this completed work
		gettimeofday (&tstop, NULL);
        t_time = ytools_difftime(&tstart, &tstop);

		fwork->fermat_time = t_time;
		fwork->total_time += t_time;

		break;

	case state_ecm_15digit:
	case state_ecm_20digit:
	case state_ecm_25digit:
	case state_ecm_30digit:
	case state_ecm_35digit:
	case state_ecm_40digit:
	case state_ecm_45digit:
	case state_ecm_50digit:
	case state_ecm_55digit:
	case state_ecm_60digit:
	case state_ecm_65digit:
		tmp1 = (uint32_t)fobj->ecm_obj.B1;
		tmp2 = fobj->ecm_obj.B2;
		fobj->ecm_obj.B1 = fwork->B1;
		fobj->ecm_obj.B2 = fwork->B2;
		fobj->ecm_obj.num_curves = fwork->curves;
		mpz_set(fobj->ecm_obj.gmp_n, b);
		curves_done = (uint32_t)ecm_loop(fobj);
		mpz_set(b, fobj->ecm_obj.gmp_n);
		fobj->ecm_obj.B1 = tmp1;
		fobj->ecm_obj.B2 = tmp2;

		// record the work done
		set_ecm_curves_done(fwork, method, 
			get_ecm_curves_done(fwork, method) + curves_done);
		
		// measure time for this completed work
		gettimeofday (&tstop, NULL);
        t_time = ytools_difftime(&tstart, &tstop);

		fwork->ecm_time += t_time;
		fwork->total_time += t_time;
		break;

	case state_pp1_lvl1:
	case state_pp1_lvl2:
	case state_pp1_lvl3:
		tmp1 = (uint32_t)fobj->pp1_obj.B1;
		tmp2 = fobj->pp1_obj.B2;
		fobj->pp1_obj.B1 = fwork->B1;
		fobj->pp1_obj.B2 = fwork->B2;
		mpz_set(fobj->pp1_obj.gmp_n,b);
		fobj->pp1_obj.numbases = fwork->curves;
		williams_loop(fobj);
		mpz_set(b,fobj->pp1_obj.gmp_n);
		fobj->pp1_obj.B1 = tmp1;
		fobj->pp1_obj.B2 = tmp2;

		// record the work done
		if (method == state_pp1_lvl1)
			fwork->pp1_lvl1_curves = fwork->curves;
		else if (method == state_pp1_lvl2)
			fwork->pp1_lvl2_curves = fwork->curves;
		else if (method == state_pp1_lvl3)
			fwork->pp1_lvl3_curves = fwork->curves;

		// measure time for this completed work
		gettimeofday (&tstop, NULL);
        t_time = ytools_difftime(&tstart, &tstop);

		fwork->pp1_time += t_time;
		fwork->total_time += t_time;
		break;

	case state_pm1_lvl1:
	case state_pm1_lvl2:
	case state_pm1_lvl3:
		tmp1 = (uint32_t)fobj->pm1_obj.B1;
		tmp2 = fobj->pm1_obj.B2;
		fobj->pm1_obj.B1 = fwork->B1;
		fobj->pm1_obj.B2 = fwork->B2;
		mpz_set(fobj->pm1_obj.gmp_n,b);
		pollard_loop(fobj);
		mpz_set(b,fobj->pm1_obj.gmp_n);

		// what the run covered, as evidence for -plan bayesian: the
		// maximum over the runs (a larger B1 contains a smaller one)
		if (fobj->pm1_obj.last_valid)
		{
			double w[ECMPROB_NDIG];
			int k;
			ecmprob_ppm1_work(w, fobj->pm1_obj.last_B1, fobj->pm1_obj.last_B2,
				fobj->pm1_obj.last_sides, fobj->pm1_obj.last_c1, fobj->pm1_obj.last_c2);
			for (k = 0; k < ECMPROB_NDIG; k++)
				if (w[k] > fobj->ecm_obj.pm1work[k])
					fobj->ecm_obj.pm1work[k] = w[k];
		}
		fobj->pm1_obj.B1 = tmp1;
		fobj->pm1_obj.B2 = tmp2;

		// record the work done
		if (method == state_pm1_lvl1)
			fwork->pm1_lvl1_curves = fwork->curves;
		else if (method == state_pm1_lvl2)
			fwork->pm1_lvl2_curves = fwork->curves;
		else if (method == state_pm1_lvl3)
			fwork->pm1_lvl3_curves = fwork->curves;
		
		// measure time for this completed work
		gettimeofday (&tstop, NULL);
        t_time = ytools_difftime(&tstart, &tstop);

		fwork->pm1_time += t_time;
		fwork->total_time += t_time;
		break;

	case state_qs:
		mpz_set(fobj->qs_obj.gmp_n,b);
		SIQS(fobj);
		mpz_set(b,fobj->qs_obj.gmp_n);

		// measure time for this completed work
		gettimeofday (&tstop, NULL);
        t_time = ytools_difftime(&tstart, &tstop);

		fwork->qs_time = t_time;
		if (fobj->VFLAG > 0)
			printf("fac: pretesting / qs ratio was %1.2f\n", 
				fwork->total_time / t_time); 
		break;

	case state_nfs:
		
		mpz_set(fobj->nfs_obj.gmp_n, b);
		nfs(fobj);
		mpz_set(b, fobj->nfs_obj.gmp_n);

		// measure time for this completed work
		gettimeofday (&tstop, NULL);
        t_time = ytools_difftime(&tstart, &tstop);

		fwork->nfs_time = t_time;
		if (fobj->VFLAG > 0)
			printf("fac: pretesting / nfs ratio was %1.2f\n", 
				fwork->total_time / t_time); 

		break;

	default:
		printf("fac: pretest active or max sieve method size exceeded, job finished.\n");
		break;
	}

	mpz_set(fobj->N, b);


	return;
}

int check_if_done(fact_obj_t *fobj, factor_work_t* fwork, mpz_t N)
{
	int i, done = 0;
	mpz_t tmp;

	mpz_init(tmp);
	mpz_set_ui(tmp, 1);

	/* if the user only wants to find one factor, check for that here... */
	if (fobj->autofact_obj.want_only_1_factor && (fobj->factors->num_factors >= 1))
	{
		done = 1;
		mpz_clear(tmp);
		return done;
	}

	// more generally, stop after finding k factors
	if ((fobj->autofact_obj.stopk > 0) &&
		(fobj->factors->total_factors >= fobj->autofact_obj.stopk))
	{
		done = 1;
		mpz_clear(tmp);
		return done;
	}

	// check if the number is completely factorized and if all factors are PRP or PRIME
	get_prod_of_factors(fobj->factors, tmp);
#if 0
	
#else
	// start on an alternate to recursive calls to factor...
	done = 1;
	for (i = 0; i < fobj->factors->num_factors; i++)
	{
		if (fobj->factors->factors[i].type == UNKNOWN)
		{
			int status = is_mpz_prp(fobj->factors->factors[i].factor, fobj->NUM_WITNESSES);
			if (status)
			{
				fobj->factors->factors[i].type = PRP;
			}
			else
			{
				fobj->factors->factors[i].type = COMPOSITE;
				done = 0;
			}
		}
		else if (fobj->factors->factors[i].type == COMPOSITE)
		{
			done = 0;
		}
	}

	if (done == 0)
	{
		// composite factor found.
		if (fobj->autofact_obj.only_pretest > 1)
		{
			if (fobj->autofact_obj.ecm_total_work_performed >= fobj->autofact_obj.only_pretest)
			{
				printf("fac: completed work %1.2f > %d, composite refactorization skipped\n",
					fobj->autofact_obj.ecm_total_work_performed, fobj->autofact_obj.only_pretest);
				// if we are pretesting and have already done all of
				// the ecm work specified then we are done.
				done = 1;
				mpz_clear(tmp);
				return done;
			}
		}
	}

	if (done)
	{
		//printf("everything is prime or prp\n");
		// everything is prime or PRP.
		if (mpz_cmp_ui(N, 1) > 0)
		{
			// input still has work to be done
			//gmp_printf("still have work to do on input %Zd\n", N);
			done = 0;
		}
	}

	//printf("check if done returning %d\n", done);
	mpz_clear(tmp);
	return done;
#endif

	if (mpz_cmp(N,tmp) == 0)
	{		
		// yes, they are equal.  make sure everything is prp or prime.
		done = 0;
		while (!done)
		{
			done = 1;
			for (i=0; i<fobj->factors->num_factors; i++)
			{
				if (is_mpz_prp(fobj->factors->factors[i].factor, fobj->NUM_WITNESSES) == 0)
				{	
					// can still do pretesting on composite factors, for instance
					// if primitive factor detection found a large composite factor.
					// 
					if (fobj->autofact_obj.only_pretest > 1)
					{
						if (fobj->autofact_obj.ecm_total_work_performed >= fobj->autofact_obj.only_pretest)
						{
							printf("fac: completed work %1.2f > %d, composite refactorization skipped\n",
								fobj->autofact_obj.ecm_total_work_performed, fobj->autofact_obj.only_pretest);
							// if we are pretesting and have already done all of
							// the ecm work specified then we are done.
							done = 1;
							break;
						}
						else
						{
							printf("fac: completed work %1.2f of %d, attempting composite refactorization\n",
								fobj->autofact_obj.ecm_total_work_performed, fobj->autofact_obj.only_pretest);
						}
					}
					
					if (fobj->refactor_depth > 3)
					{
						printf("too many refactorization attempts, aborting\n");
						done = 1;
						break;
					}
					else
					{
						fact_obj_t *fobj_refactor;
						int j;

						if (fobj->VFLAG > 0)
							printf("\nComposite result found, starting re-factorization\n");

						// load the new fobj with this number
						fobj_refactor = (fact_obj_t *)malloc(sizeof(fact_obj_t));
						init_factobj(fobj_refactor);
                        copy_factobj(fobj_refactor, fobj, 0);

						mpz_set(fobj_refactor->N, fobj->factors->factors[i].factor);
                        fobj_refactor->refactor_depth = fobj->refactor_depth + 1;
						fobj_refactor->autofact_obj.initial_work = 
							fobj->autofact_obj.ecm_total_work_performed;
						
						// these will get recombined in the original fobj; 
						// no need to output them twice.
						fobj_refactor->autofact_obj.want_output_factors = 0;
						fobj_refactor->autofact_obj.want_output_primes = 0;
						fobj_refactor->autofact_obj.want_output_unfactored = 0;
						factor(fobj_refactor);

						// remember the ecm work we performed
						fobj->autofact_obj.ecm_total_work_performed =
							fobj->autofact_obj.initial_work =
							fobj_refactor->autofact_obj.ecm_total_work_performed;

						// original count: if > 1, need to add multiples of
						// each factor found.
						int ocount = fobj->factors->factors[i].count;

						// remove the factor from the original list
						delete_from_factor_list(fobj->factors, fobj->factors->factors[i].factor);

						// add all factors found during the refactorization.
						// The original entry was deleted, so these are new
						// multiplicative pieces: force them in (with force == 0
						// repeats of an existing factor are ignored).
						for (j=0; j< fobj_refactor->factors->num_factors; j++)
						{
							int k;
							for (k=0; k < fobj_refactor->factors->factors[j].count * ocount; k++)
								add_to_factor_list(fobj->factors,
                                    fobj_refactor->factors->factors[j].factor,
                                    fobj->VFLAG, fobj->NUM_WITNESSES, 1);
						}

						// free temps
						free_factobj(fobj_refactor);
						free(fobj_refactor);

						// check again, since this factorization could have added new
						// composite factors
						done = 0;
					}
				}
			}
		}
	}

	mpz_clear(tmp);
	return done;
}

// The maximum curves at each ECM level (one full t-level at its B1, with the
// curves that B1 would run) cost a stage 2 plan each, so they are computed
// when a level is first reached rather than for all levels up front: lists of
// small inputs never get near the high levels.
#define ECM_MAX_UNKNOWN 0xFFFFFFFFu

static uint32_t *ecm_max_field(factor_work_t *fwork, int lvl)
{
	switch (lvl)
	{
	case 0: return &fwork->ecm_max_15digit_curves;
	case 1: return &fwork->ecm_max_20digit_curves;
	case 2: return &fwork->ecm_max_25digit_curves;
	case 3: return &fwork->ecm_max_30digit_curves;
	case 4: return &fwork->ecm_max_35digit_curves;
	case 5: return &fwork->ecm_max_40digit_curves;
	case 6: return &fwork->ecm_max_45digit_curves;
	case 7: return &fwork->ecm_max_50digit_curves;
	case 8: return &fwork->ecm_max_55digit_curves;
	case 9: return &fwork->ecm_max_60digit_curves;
	default: return &fwork->ecm_max_65digit_curves;
	}
}

// the maximum curves at ECM level lvl (0 = 15 digits), computed on first use
static uint32_t ecm_level_max(factor_work_t *fwork, fact_obj_t *fobj, int lvl)
{
	uint32_t *m = ecm_max_field(fwork, lvl);
	if (*m == ECM_MAX_UNKNOWN)
	{
		ecm_curve_param_t cp;
		ecm_plan_curve_params(fobj, ecm_std_b1[lvl], &cp);
		*m = get_curves_for_tlevel(lvl, &cp);
	}
	return *m;
}

static enum factorization_state get_next_state_raw(factor_work_t *fwork, fact_obj_t *fobj);

enum factorization_state get_next_state(factor_work_t *fwork, fact_obj_t *fobj)
{
	// an ECM level whose maximum isn't known yet counts as not complete;
	// when one comes up, compute its maximum and look again
	for (;;)
	{
		enum factorization_state s = get_next_state_raw(fwork, fobj);
		int lvl = (int)s - (int)state_ecm_15digit;
		if ((lvl >= 0) && (lvl <= (int)(state_ecm_65digit - state_ecm_15digit)) &&
			(*ecm_max_field(fwork, lvl) == ECM_MAX_UNKNOWN))
		{
			ecm_level_max(fwork, fobj, lvl);
			continue;
		}
		return s;
	}
}

static enum factorization_state get_next_state_raw(factor_work_t *fwork, fact_obj_t *fobj)
{
	enum factorization_state next_state;

	// check each state's completed work against the maximum.
	// return the first one not complete.
	if (fwork->tdiv_limit < fwork->tdiv_max_limit)
		return state_trialdiv;	// always do this state if not done
	else if (fwork->fermat_iterations < fwork->fermat_max_iterations)
		return state_fermat;	// always do this state if not done
	else if (fwork->rho_bases < fwork->rho_max_bases)
		return state_rho;		// always do this state if not done
	else if (fwork->pp1_lvl1_curves < fwork->pp1_max_lvl1_curves)
		next_state = state_pp1_lvl1;
	else if (fwork->pm1_lvl1_curves < fwork->pm1_max_lvl1_curves)
		next_state = state_pm1_lvl1;
	else if (fwork->ecm_15digit_curves < fwork->ecm_max_15digit_curves)
		next_state = state_ecm_15digit;
	else if (fwork->ecm_20digit_curves < fwork->ecm_max_20digit_curves)
		next_state = state_ecm_20digit;
	else if (fwork->ecm_25digit_curves < fwork->ecm_max_25digit_curves)
		next_state = state_ecm_25digit;
	else if (fwork->pp1_lvl2_curves < fwork->pp1_max_lvl2_curves)
		next_state = state_pp1_lvl2;
	else if (fwork->pm1_lvl2_curves < fwork->pm1_max_lvl2_curves)
		next_state = state_pm1_lvl2;
	else if (fwork->ecm_30digit_curves < fwork->ecm_max_30digit_curves)
		next_state = state_ecm_30digit;
	else if (fwork->pp1_lvl3_curves < fwork->pp1_max_lvl3_curves)
		next_state = state_pp1_lvl3;
	else if (fwork->pm1_lvl3_curves < fwork->pm1_max_lvl3_curves)
		next_state = state_pm1_lvl3;
	else if (fwork->ecm_35digit_curves < fwork->ecm_max_35digit_curves)
		next_state = state_ecm_35digit;
	else if (fwork->ecm_40digit_curves < fwork->ecm_max_40digit_curves)
		next_state = state_ecm_40digit;
	else if (fwork->ecm_45digit_curves < fwork->ecm_max_45digit_curves)
		next_state = state_ecm_45digit;
	else if (fwork->ecm_50digit_curves < fwork->ecm_max_50digit_curves)
		next_state = state_ecm_50digit;
    else if (fwork->ecm_55digit_curves < fwork->ecm_max_55digit_curves)
        next_state = state_ecm_55digit;
    else if (fwork->ecm_60digit_curves < fwork->ecm_max_60digit_curves)
        next_state = state_ecm_60digit;
    else if (fwork->ecm_65digit_curves < fwork->ecm_max_65digit_curves)
        next_state = state_ecm_65digit;
	else
		next_state = state_nfs;

	// modify according to user preferences if necessary
	switch (next_state)
	{
		case state_ecm_15digit:
		case state_ecm_20digit:
		case state_ecm_25digit:
		case state_ecm_30digit:
		case state_ecm_35digit:
		case state_ecm_40digit:
		case state_ecm_45digit:
		case state_ecm_50digit:
		case state_ecm_55digit:
		case state_ecm_60digit:
		case state_ecm_65digit:
			if (fobj->autofact_obj.yafu_pretest_plan == PRETEST_NOECM)
				next_state = state_nfs;
			break;
			
		default:

			break;
	}

	if (fobj->autofact_obj.yafu_pretest_plan == PRETEST_NONE)
		next_state = state_nfs;

	return next_state;
}

void set_work_params(factor_work_t *fwork, enum factorization_state state)
{
    switch (state)
	{
	case state_pp1_lvl1:
        fwork->B1 = 25000;
		fwork->B2 = 0;	//gmp-ecm default
		fwork->curves = 0;
		break;

	case state_pp1_lvl2:
        fwork->B1 = 750000;
		fwork->B2 = 0;	//gmp-ecm default
		fwork->curves = 0;
		break;

	case state_pp1_lvl3:
        fwork->B1 = 2500000;
		fwork->B2 = 0;	//gmp-ecm default
		fwork->curves = 0;
		break;

	case state_pm1_lvl1:
		fwork->B1 = 150000;
		fwork->B2 = 0;	//gmp-ecm default
		fwork->curves = 1;
		break;

	case state_pm1_lvl2:
		fwork->B1 = 3750000;
		fwork->B2 = 0;	//gmp-ecm default
		fwork->curves = 1;
		break;

	case state_pm1_lvl3:
		fwork->B1 = 15000000;
		fwork->B2 = 0;	//gmp-ecm default
		fwork->curves = 1;
		break;

	case state_ecm_15digit:
		fwork->B1 = 2000;
		fwork->B2 = 0;	//gmp-ecm default
		fwork->curves = fwork->ecm_max_15digit_curves;
		break;

	case state_ecm_20digit:
		fwork->B1 = 11000;
		fwork->B2 = 0;	//gmp-ecm default
		fwork->curves = fwork->ecm_max_20digit_curves;
		break;

	case state_ecm_25digit:
		fwork->B1 = 50000;
		fwork->B2 = 0;	//gmp-ecm default
		fwork->curves = fwork->ecm_max_25digit_curves;
		break;

	case state_ecm_30digit:
		fwork->B1 = 250000;
		fwork->B2 = 0;	//gmp-ecm default
		fwork->curves = fwork->ecm_max_30digit_curves;
		break;

	case state_ecm_35digit:
		fwork->B1 = 1000000;
		fwork->B2 = 0;	//gmp-ecm default
		fwork->curves = fwork->ecm_max_35digit_curves;
		break;

	case state_ecm_40digit:
		fwork->B1 = 3000000;
		fwork->B2 = 0;	//gmp-ecm default
		fwork->curves = fwork->ecm_max_40digit_curves;
		break;

	case state_ecm_45digit:
		fwork->B1 = 11000000;
		fwork->B2 = 0;	//gmp-ecm default
		fwork->curves = fwork->ecm_max_45digit_curves;
		break;

	case state_ecm_50digit:
		fwork->B1 = 43000000;
		fwork->B2 = 0;	//gmp-ecm default
		fwork->curves = fwork->ecm_max_50digit_curves;
		break;

	case state_ecm_55digit:
		fwork->B1 = 110000000;
		fwork->B2 = 0;	//gmp-ecm default
		fwork->curves = fwork->ecm_max_55digit_curves;
		break;

	case state_ecm_60digit:
		fwork->B1 = 260000000;
		fwork->B2 = 0;	//gmp-ecm default
		fwork->curves = fwork->ecm_max_60digit_curves;
		break;

	case state_ecm_65digit:
		fwork->B1 = 850000000;
		fwork->B2 = 0;	//gmp-ecm default
		fwork->curves = fwork->ecm_max_65digit_curves;
		break;

	default:
		fwork->B1 = 0;	//error condition
		fwork->B2 = 0;
		fwork->curves = 0;
		break;

	}

	return;
}

uint32_t  get_ecm_curves_done(factor_work_t *fwork, enum factorization_state state)
{
	uint32_t  curves_done;

	switch (state)
	{
	case state_ecm_15digit:
		curves_done = fwork->ecm_15digit_curves;
		break;
	case state_ecm_20digit:
		curves_done = fwork->ecm_20digit_curves;
		break;
	case state_ecm_25digit:
		curves_done = fwork->ecm_25digit_curves;
		break;
	case state_ecm_30digit:
		curves_done = fwork->ecm_30digit_curves;
		break;
	case state_ecm_35digit:
		curves_done = fwork->ecm_35digit_curves;
		break;
	case state_ecm_40digit:
		curves_done = fwork->ecm_40digit_curves;
		break;
	case state_ecm_45digit:
		curves_done = fwork->ecm_45digit_curves;
		break;
	case state_ecm_50digit:
		curves_done = fwork->ecm_50digit_curves;
		break;
	case state_ecm_55digit:
		curves_done = fwork->ecm_55digit_curves;
		break;
	case state_ecm_60digit:
		curves_done = fwork->ecm_60digit_curves;
		break;
	case state_ecm_65digit:
		curves_done = fwork->ecm_65digit_curves;
		break;
	default:
		curves_done = 0;
		break;
	}

	return curves_done;
}

uint32_t  set_ecm_curves_done(factor_work_t *fwork, enum factorization_state state, uint32_t  curves_done)
{
	switch (state)
	{
	case state_ecm_15digit:
		fwork->ecm_15digit_curves = curves_done;
		break;
	case state_ecm_20digit:
		fwork->ecm_20digit_curves = curves_done;
		break;
	case state_ecm_25digit:
		fwork->ecm_25digit_curves = curves_done;
		break;
	case state_ecm_30digit:
		fwork->ecm_30digit_curves = curves_done;
		break;
	case state_ecm_35digit:
		fwork->ecm_35digit_curves = curves_done;
		break;
	case state_ecm_40digit:
		fwork->ecm_40digit_curves = curves_done;
		break;
	case state_ecm_45digit:
		fwork->ecm_45digit_curves = curves_done;
		break;
	case state_ecm_50digit:
		fwork->ecm_50digit_curves = curves_done;
		break;
	case state_ecm_55digit:
		fwork->ecm_55digit_curves = curves_done;
		break;
	case state_ecm_60digit:
		fwork->ecm_60digit_curves = curves_done;
		break;
	case state_ecm_65digit:
		fwork->ecm_65digit_curves = curves_done;
		break;
	default:
		printf("don't know how to set curves for state %d\n", state);
		exit(1);
		break;
	}

	return curves_done;
}

#if 0
uint32_t  get_max_ecm_curves(factor_work_t *fwork, enum factorization_state state)
{
	uint32_t  max_curves;

	switch (state)
	{
	case state_ecm_15digit:
		max_curves = fwork->ecm_max_15digit_curves;
		break;
	case state_ecm_20digit:
		max_curves = fwork->ecm_max_20digit_curves;
		break;
	case state_ecm_25digit:
		max_curves = fwork->ecm_max_25digit_curves;
		break;
	case state_ecm_30digit:
		max_curves = fwork->ecm_max_30digit_curves;
		break;
	case state_ecm_35digit:
		max_curves = fwork->ecm_max_35digit_curves;
		break;
	case state_ecm_40digit:
		max_curves = fwork->ecm_max_40digit_curves;
		break;
	case state_ecm_45digit:
		max_curves = fwork->ecm_max_45digit_curves;
		break;
	case state_ecm_50digit:
		max_curves = fwork->ecm_max_50digit_curves;
		break;
	case state_ecm_55digit:
		max_curves = fwork->ecm_max_55digit_curves;
		break;
	case state_ecm_60digit:
		max_curves = fwork->ecm_max_60digit_curves;
		break;
	case state_ecm_65digit:
		max_curves = fwork->ecm_max_65digit_curves;
		break;
	default:
		max_curves = 0;
		break;
	}

	return max_curves;
}
#endif

// ---------------------------------------------------------------------------
// -plan bayesian (docs/ecm_bayes.md): run the ECM step with the best expected
// saving in sieve time per second while that saving exceeds its cost.
// ECM costs come from bayes_tune.txt (bayestune()), sieve times from the
// tune() fits in yafu.ini.
// ---------------------------------------------------------------------------
typedef struct
{
	fact_obj_t *fobj;
	double D;		// input digits
	double D_time;	// digits to time the input's own sieve job at (snfs: its
					// equivalent gnfs size)
} bayes_ctx_t;

static double bayes_thread_div(fact_obj_t *fobj)
{
	// same threading allowance as get_qs/gnfs_time_estimate
	int cpu = (int)ytools_get_cpu_type();
	double eff = ((cpu == 9) || (cpu == 10)) ? 0.90 : 0.75;
	if (fobj->THREADS <= 1)
		return 1.0;
	return (double)fobj->THREADS * eff;
}

static double bayes_sieve_time(double digits, void *vctx)
{
	bayes_ctx_t *c = (bayes_ctx_t *)vctx;
	fact_obj_t *fobj = c->fobj;
	double q, g;

	if (digits < 1.0)
		return 0.0;
	if (fabs(digits - c->D) < 1e-9)
		digits = c->D_time;
	if (bayes_cost_hook != NULL)
		return bayes_cost_hook->sieve_sec(bayes_cost_hook->ctx, digits);
	// measured whole-job times (bayes_tune.txt siqs/nfs lines) when present,
	// else the tune() fits with the usual threading allowance
	q = bayes_sieve_sec(fobj, 0, digits);
	if (q < 0)
		q = fobj->qs_obj.qs_multiplier * exp(fobj->qs_obj.qs_exponent * digits) /
			bayes_thread_div(fobj);
	g = bayes_sieve_sec(fobj, 1, digits);
	if (g < 0)
		g = fobj->nfs_obj.gnfs_multiplier * exp(fobj->nfs_obj.gnfs_exponent * digits) /
			bayes_thread_div(fobj);
	return MIN(q, g);
}

// 1 if the data -plan bayesian needs are present (else, once, say so)
static int bayes_data_ok(fact_obj_t *fobj, int numdigits)
{
	static int warned = 0;
	if (bayes_cost_hook != NULL)
		return 1;
	if (check_tune_params(fobj) &&
		(bayes_ecm_sec_per_curve(fobj, (double)numdigits, 1e6) >= 0))
	{
		// the measured times assume the options the tune ran with
		bayes_tune_check_options(fobj);
		return 1;
	}
	if (!warned && (fobj->VFLAG >= 0))
		printf("fac: -plan bayesian needs tune() and bayestune() data; "
			"following the normal plan\n");
	warned = 1;
	return 0;
}

// The P-1 / P+1 level 'lvl' (0..2) as a one-shot step option, if it has not
// run and bayes_tune.txt has a time for its B1: its work is what it adds to
// the P-1 / P+1 runs made so far (pm1work, the maximum over the runs: a run
// at a larger B1 contains a smaller one), with the B2, sides and coverage
// the tune measured with this run's options.  Returns 0 if unavailable.
static int bayes_pm1_option(factor_work_t *fwork, fact_obj_t *fobj, int numdigits,
	int lvl, ecmbayes_option_t *opt, enum factorization_state *state)
{
	static const enum factorization_state st[3] = { state_pm1_lvl1,
		state_pm1_lvl2, state_pm1_lvl3 };
	uint32_t done, maxc;
	factor_work_t tmp;
	double sec, B2, c1, c2, w[ECMPROB_NDIG];
	int sides, i;

	if (bayes_cost_hook != NULL)
		return 0;			// the bayessim() replay models P-1 itself
	if (lvl == 0) { done = fwork->pm1_lvl1_curves; maxc = fwork->pm1_max_lvl1_curves; }
	else if (lvl == 1) { done = fwork->pm1_lvl2_curves; maxc = fwork->pm1_max_lvl2_curves; }
	else { done = fwork->pm1_lvl3_curves; maxc = fwork->pm1_max_lvl3_curves; }
	if (done >= maxc)
		return 0;

	tmp = *fwork;
	set_work_params(&tmp, st[lvl]);
	if (!bayes_ppm1_cost(fobj, (double)numdigits, (double)tmp.B1, &sec, &B2, &sides,
		&c1, &c2) || (sec <= 0))
		return 0;

	memset(opt, 0, sizeof(*opt));
	opt->cp.B1 = (double)tmp.B1;
	opt->cp.B2 = B2;
	opt->cp.family = ECMPROB_FAM_PM1;
	opt->sec_per_curve = sec;
	opt->min_curves = 1.0;
	opt->max_curves = 1.0;
	ecmprob_ppm1_work(w, (double)tmp.B1, B2, sides, c1, c2);
	for (i = 0; i < ECMPROB_NDIG; i++)
	{
		double d = w[i] - fobj->ecm_obj.pm1work[i];
		opt->w1[i] = (d > 0.0) ? d : 0.0;
	}
	*state = st[lvl];
	return 1;
}

// 1 if the Bayesian rule can decide P-1 / P+1 level 'state' (it has a time)
static int bayes_pm1_decidable(factor_work_t *fwork, fact_obj_t *fobj, int numdigits,
	enum factorization_state state)
{
	ecmbayes_option_t o;
	enum factorization_state s;
	int lvl = (state == state_pm1_lvl1) ? 0 : (state == state_pm1_lvl2) ? 1 :
		(state == state_pm1_lvl3) ? 2 : -1;
	return (lvl >= 0) && bayes_pm1_option(fwork, fobj, numdigits, lvl, &o, &s);
}

// Decide the next step.  Returns 0 if the data it needs are missing (the
// caller then follows the normal plan); otherwise 1, with *state_out the ECM
// level to run (*curves_out curves at its B1), a P-1 / P+1 level (one run),
// or state_nfs to stop pretesting.

static int bayes_schedule(factor_work_t *fwork, fact_obj_t *fobj, int numdigits,
	enum factorization_state first, enum factorization_state *state_out,
	uint32_t *curves_out)
{
	// the options (curve parameters, cost and one curve's work grid) depend
	// only on the input size and the options, so keep them between calls,
	// one set per size (cofactors and replays revisit sizes): computing the
	// work grids for every level is slow
#define BAYES_CACHE_MAXD 400
	static ecmbayes_option_t *caches[BAYES_CACHE_MAXD + 1];
	static int cache_digits[BAYES_CACHE_MAXD + 1];
	static int cache_threads[BAYES_CACHE_MAXD + 1];
	static int cache_gen[BAYES_CACHE_MAXD + 1];
	int ci = MIN(numdigits, BAYES_CACHE_MAXD);
	int gen = (bayes_cost_hook != NULL) ? bayes_cost_hook->gen : 0;
	ecmbayes_option_t *cache;
	// the ECM levels, then up to three P-1 / P+1 levels
	ecmbayes_option_t optv[NUM_ECM_LEVELS + 3];
	enum factorization_state ostate[NUM_ECM_LEVELS + 3];
	uint32_t oleft[NUM_ECM_LEVELS + 3];
	double W[ECMPROB_NDIG];
	int is_pm1;
	double lambda[ECMBAYES_NLAM];
	ecmbayes_decision_t dec;
	bayes_ctx_t ctx;
	int nopt = 0, lvl;
	double min_curves = 8.0 * (double)(fobj->THREADS > 0 ? fobj->THREADS : 1);

	if (!bayes_data_ok(fobj, numdigits))
		return 0;

	ecmprob_init();
	if (ci < 0)
		ci = 0;
	if (caches[ci] == NULL)
	{
		caches[ci] = (ecmbayes_option_t *)xmalloc(NUM_ECM_LEVELS * sizeof(ecmbayes_option_t));
		cache_digits[ci] = -1;
	}
	cache = caches[ci];
	if ((cache_digits[ci] != numdigits) || (cache_threads[ci] != fobj->THREADS) ||
		(cache_gen[ci] != gen))
	{
		for (lvl = 0; lvl < NUM_ECM_LEVELS; lvl++)
			cache[lvl].sec_per_curve = 0.0;		// not computed yet
		cache_digits[ci] = numdigits;
		cache_threads[ci] = fobj->THREADS;
		cache_gen[ci] = gen;
	}
	for (lvl = (int)(first - state_ecm_15digit);
		lvl <= (int)(state_ecm_65digit - state_ecm_15digit); lvl++)
	{
		enum factorization_state s = (enum factorization_state)(state_ecm_15digit + lvl);
		uint64_t b1 = ecm_std_b1[lvl];
		ecm_curve_param_t cp;
		uint32_t done = get_ecm_curves_done(fwork, s), maxc;

		if (cache[lvl].sec_per_curve == 0.0)
		{
			double spc = (bayes_cost_hook != NULL) ?
				bayes_cost_hook->ecm_sec_per_curve(bayes_cost_hook->ctx, (double)numdigits,
					(double)b1) :
				bayes_ecm_sec_per_curve(fobj, (double)numdigits, (double)b1);
			ecm_plan_curve_params(fobj, b1, &cp);
			if (spc > 0)
				ecmbayes_option_init(&cache[lvl], &cp, spc, min_curves);
			else
				cache[lvl].sec_per_curve = -1.0;	// no timing: never use
		}
		if (cache[lvl].sec_per_curve < 0.0)
			continue;
		cp = cache[lvl].cp;
		maxc = ecm_level_max(fwork, fobj, lvl);
		if (done >= maxc)
			continue;
		optv[nopt] = cache[lvl];
		// evaluate the step that would actually run: no more than the curves
		// left at this level.  Without this, an input far beyond the tune
		// data (sieve time extrapolated to ~1e14 s) has every level evaluated
		// at T/1000 worth of curves (billions), where every small B1 is
		// saturated, so the largest B1 always won; the step was then cut to
		// the level's maximum, which is not the step the ratio described.
		optv[nopt].max_curves = (double)(maxc - done);
		ostate[nopt] = s;
		oleft[nopt] = maxc - done;
		nopt++;
	}

	// P-1 / P+1 levels not yet run compete with the ECM steps on saving per
	// second (one run each)
	for (lvl = 0; lvl < 3; lvl++)
	{
		if (bayes_pm1_option(fwork, fobj, numdigits, lvl, &optv[nopt], &ostate[nopt]))
		{
			oleft[nopt] = 1;
			nopt++;
		}
	}

	// the evidence: every ECM curve and P-1 / P+1 run that failed so far
	for (lvl = 0; lvl < ECMPROB_NDIG; lvl++)
		W[lvl] = fobj->ecm_obj.twork[lvl] + fobj->ecm_obj.pm1work[lvl];

	ctx.fobj = fobj;
	ctx.D = (double)numdigits;
	ctx.D_time = (double)numdigits;
	if ((fwork->target_job_type == job_snfs) && (fwork->snfs_equiv_size > 0))
		ctx.D_time = (double)MIN(fwork->snfs_equiv_size, numdigits);

	// hard: a balanced semiprime, its smaller factor within 5 digits of half
	// the size (ECM is then hardly ever worth running)
	ecmbayes_prior(lambda, (fobj->autofact_obj.bayes_prior == 1) ?
		ECMBAYES_PRIOR_HARD : ECMBAYES_PRIOR_RANDOM, (double)numdigits, 0.0, 5.0);
	ecmbayes_decide(lambda, W, (double)numdigits,
		bayes_sieve_time, &ctx, optv, nopt, 0.0, &dec);
	is_pm1 = (dec.best >= 0) && (optv[dec.best].cp.family == ECMPROB_FAM_PM1);

	// the P-1 / P+1 options' own figures, to see how close they came
	if (fobj->VFLAG >= 2)
	{
		for (lvl = 0; lvl < nopt; lvl++)
		{
			double pf, sv;
			if (optv[lvl].cp.family != ECMPROB_FAM_PM1)
				continue;
			pf = ecmbayes_pfind(lambda, W, optv[lvl].w1);
			sv = ecmbayes_saving(lambda, W, optv[lvl].w1, (double)numdigits,
				bayes_sieve_time, &ctx);
			printf("fac: bayes:   option P-1/P+1 at B1=%1.0f, B2=%1.3g: %1.4g s, "
				"P(factor) %1.4g, saving/cost %1.3f\n", optv[lvl].cp.B1, optv[lvl].cp.B2,
				optv[lvl].sec_per_curve, pf, pf * sv / optv[lvl].sec_per_curve);
		}
	}

	if (dec.stop)
	{
		*state_out = state_nfs;
		*curves_out = 0;
	}
	else
	{
		double c = ceil(dec.curves);
		if (c > (double)oleft[dec.best])
			c = (double)oleft[dec.best];
		*state_out = ostate[dec.best];
		*curves_out = (uint32_t)c;
	}

	if (fobj->VFLAG >= 1)
	{
		if (dec.best >= 0)
		{
			if (is_pm1)
				printf("fac: bayes: sieve time %1.4g s; best step P-1/P+1 at B1=%" PRIu64
					", B2=%1.3g (%1.4g s), P(factor) %1.4g, saving/cost %1.3f -> %s\n",
					dec.tsieve, (uint64_t)optv[dec.best].cp.B1, optv[dec.best].cp.B2,
					dec.cost, dec.pfind, dec.ratio, dec.stop ? "stop ECM" : "run it");
			else
				printf("fac: bayes: sieve time %1.4g s; best step %1.0f curves at B1=%" PRIu64
					" (%1.4g s), P(factor) %1.4g, saving/cost %1.3f -> %s\n",
					dec.tsieve, dec.curves, (uint64_t)optv[dec.best].cp.B1, dec.cost,
					dec.pfind, dec.ratio, dec.stop ? "stop ECM" : "run it");
		}
		else
			printf("fac: bayes: no ECM step left -> stop ECM\n");
	}
	else if (fobj->VFLAG == 0)
	{
		if (dec.best >= 0)
			printf("fac: bayes: best step %1.0f %s at B1=%" PRIu64
				", P(factor) %1.4g, saving/cost %1.3f -> %s\n",
				dec.curves, is_pm1 ? "P-1/P+1 run" : "curves",
				(uint64_t)optv[dec.best].cp.B1,
				dec.pfind, dec.ratio, dec.stop ? "stop ECM" : "run it");
		else
			printf("fac: bayes: no ECM step left -> stop ECM\n");
	}
	if (fobj->LOGFLAG && (dec.best >= 0))
	{
		FILE *flog = fopen(fobj->flogname, "a");
		if (flog != NULL)
		{
			logprint(flog, "bayes: t%1.2f, sieve %1.4g s, best %1.0f %s at B1=%"
				PRIu64 " (%1.4g s) P(factor) %1.4g ratio %1.3f: %s\n",
				fobj->ecm_obj.total_work, dec.tsieve, dec.curves,
				is_pm1 ? "P-1/P+1 run" : "curves",
				(uint64_t)optv[dec.best].cp.B1, dec.cost, dec.pfind, dec.ratio,
				dec.stop ? "stop" : "run");
			fclose(flog);
		}
	}
	return 1;
}

enum factorization_state schedule_work(factor_work_t *fwork, mpz_t b, fact_obj_t *fobj)
{
	int have_tune;
	enum factorization_state next_state;
	int numdigits = gmp_base10(b);
	double target_digits;

	// get the next factorization state that hasn't been completed
	next_state = get_next_state(fwork, fobj);

	// make sure a minimum amount of work is done
	if (next_state == state_trialdiv ||
		next_state == state_fermat ||
		next_state == state_rho)
	{
		return next_state;
	}

	// check to see if 'tune' has been run or not
	have_tune = check_tune_params(fobj);		

	// determine the terminating job type
	if (fwork->target_job_type == job_unknown)
	{
		mpz_set(fobj->N, b);
		fwork->target_job_type = determine_job_type(fobj, &fwork->snfs_equiv_size);
		mpz_set(b, fobj->N);

		if (fobj->VFLAG >= 0)
		{
			char jobtype[32];
			switch (fwork->target_job_type)
			{
			case 0: strcpy(jobtype, "snfs"); break;
			case 1: strcpy(jobtype, "gnfs"); break;
			case 2: strcpy(jobtype, "siqs"); break;
			case 3: strcpy(jobtype, "ecm"); break;
			case 4: strcpy(jobtype, "unknown"); break;
			}
			printf("fac: job type determined to be %s\n", jobtype);
		}
	}
	numdigits = gmp_base10(b);

	// set an initial ECM target depth based on any user-supplied plan
	double plan_ratio;
	if (fobj->autofact_obj.yafu_pretest_plan == PRETEST_DEEP)
	{
		plan_ratio = 1. / 3.;
	}
	else if (fobj->autofact_obj.yafu_pretest_plan == PRETEST_LIGHT)
	{
		plan_ratio = 2. / 9.;
	}
	else if (fobj->autofact_obj.yafu_pretest_plan == PRETEST_CUSTOM)
	{
		plan_ratio = fobj->autofact_obj.target_pretest_ratio;
	}
	else
	{
		plan_ratio = 4. / 13.;
	}

    if (fobj->autofact_obj.only_pretest > 1)
    {
        target_digits = fobj->autofact_obj.only_pretest;
    }
    else
    {
        target_digits = plan_ratio * (double)numdigits;
    }

	// if this will be an SNFS factorization, the ECM depth should track the
	// difficulty of the SNFS job, not the size of the input: use the
	// equivalent GNFS size of the chosen SNFS polynomial.  (Scaling the input
	// size by a constant under-ECMs SNFS jobs on large cofactors and over-ECMs
	// them on small ones.)
	if ((fwork->target_job_type == job_snfs) && (fwork->snfs_equiv_size > 0))
	{
		double snfs_target = plan_ratio * (double)MIN(fwork->snfs_equiv_size, numdigits);

		if (fobj->VFLAG >= 0)
		{
			if (fobj->autofact_obj.only_pretest > 1)
			{
				printf("fac: input has usable snfs form\n");
				printf("fac: ecm effort maintained at %1.2f due to pretest condition\n",
					target_digits);
			}
			else
			{
				printf("fac: ecm effort set from %1.2f to %1.2f: input has usable snfs form "
					"(equivalent gnfs size %d)\n",
					target_digits, snfs_target, fwork->snfs_equiv_size);
			}
		}

		if (fobj->autofact_obj.only_pretest <= 1)
		{
			target_digits = snfs_target;
		}
	}

	// -plan bayesian: the stopping rule replaces the t-level target (which
	// stays as computed above, the normal plan's, for the trivial-input check
	// and as the fallback without tune data)
	int bayes_active = (fobj->autofact_obj.yafu_pretest_plan == PRETEST_BAYES) &&
		(fobj->autofact_obj.only_pretest <= 1) && bayes_data_ok(fobj, numdigits);
	uint32_t bayes_curves = 0;
	double trivial_target = target_digits;

	// the Bayesian rule decides when to stop, not the t-level (also in the
	// P-1 / P+1 states between ECM levels)
	if (bayes_active)
		target_digits = 1e9;

	// get the current amount of work done - only print status prior to
	// ecm steps
	uint32_t curves;
	ecm_curve_param_t cp;

	switch (next_state)
	{
		case state_ecm_15digit:
		case state_ecm_20digit:
		case state_ecm_25digit:
		case state_ecm_30digit:
		case state_ecm_35digit:
		case state_ecm_40digit:
		case state_ecm_45digit:
		case state_ecm_50digit:
		case state_ecm_55digit:
		case state_ecm_60digit:
		case state_ecm_65digit:
			if ((fobj->VFLAG >= 1) && !bayes_active)
				printf("fac: setting target pretesting digits to %1.6f\n", target_digits);
			
			print_std_ecm_work_done(&fobj->ecm_obj, 1, NULL, fobj->VFLAG, fobj->LOGFLAG);
			fobj->autofact_obj.ecm_total_work_performed = fobj->ecm_obj.total_work;
			
			if (fobj->VFLAG >= 1)
				printf("fac: estimated sum of completed work is t%1.6f\n", fobj->ecm_obj.total_work);

			if (bayes_active)
			{
				enum factorization_state bs;
				if (bayes_schedule(fwork, fobj, numdigits, next_state, &bs, &bayes_curves))
				{
					next_state = bs;
					break;
				}
				bayes_active = 0;
			}

			ecm_plan_curve_params(fobj, ecm_std_b1[next_state - state_ecm_15digit], &cp);
			curves = get_curves_required(&fobj->ecm_obj, target_digits, &cp);

			if ((fobj->ecm_obj.total_work > target_digits) ||
				(curves == 0))
			{
				next_state = state_nfs;
			}

			break;

		case state_pm1_lvl1:
		case state_pm1_lvl2:
		case state_pm1_lvl3:
			print_std_ecm_work_done(&fobj->ecm_obj, 0, NULL, fobj->VFLAG, fobj->LOGFLAG);
			fobj->autofact_obj.ecm_total_work_performed = fobj->ecm_obj.total_work;

			// -plan bayesian: a P-1 / P+1 level with a measured time is one of
			// the rule's options (it may run another step first, or stop);
			// without one it runs as in the normal plan
			if (bayes_active && bayes_pm1_decidable(fwork, fobj, numdigits, next_state))
			{
				enum factorization_state bs;
				if (bayes_schedule(fwork, fobj, numdigits, state_ecm_15digit, &bs,
					&bayes_curves))
					next_state = bs;
			}
			break;

		default:
			print_std_ecm_work_done(&fobj->ecm_obj, 0, NULL, fobj->VFLAG, fobj->LOGFLAG);
			fobj->autofact_obj.ecm_total_work_performed = fobj->ecm_obj.total_work;
			break;
	}

	

	if (mpz_cmp_ui(b, 1) == 0)
	{
		if (fobj->VFLAG > 0)
			printf("fac: factorization completed while analyzing input\n");
		return state_idle;
	}

	// if there is a trivial amount of ecm to do, skip directly to a sieve method
	int is_trivial = 0;
	if ((trivial_target < 15) && (numdigits <= 45))
	{
		if (fobj->VFLAG > 0)
			printf("fac: trivial ECM work to do... skipping to sieve method\n");
		next_state = state_nfs;
		is_trivial = 1;
	}

	// handle the case where the next state is a sieve method
	if ((next_state == state_nfs) || (fobj->ecm_obj.total_work > target_digits) ||
		((fobj->ecm_obj.total_work > fobj->autofact_obj.only_pretest) &&
		(fobj->autofact_obj.only_pretest > 1)) ||
		is_trivial)
	{
		logprint_oc(fobj->flogname, "a", "final ECM pretested depth: %1.6f\n", fobj->ecm_obj.total_work);

		// if the user specified -pretest, with or without arguments,
		// we should stop factoring now that ecm is done.  this covers the
		// case where the user specified a pretest work amount that was
		// too large as determined by factor
		if ((fobj->autofact_obj.only_pretest) && !is_trivial)
		{
			logprint_oc(fobj->flogname, "a", "scheduler: pretesting active, now finishing\n");
			return state_done;
		}

		logprint_oc(fobj->flogname, "a", "scheduler: switching to sieve method\n");

		// determine_job_type() has already weighed the input size, any snfs
		// polynomial and its quality, the crossovers or tune data (a user
		// crossover trumps tune data) and user flags such as -gnfs.  Use its
		// decision so that the ECM depth and the sieve method always agree.
		(void)have_tune;
		switch (fwork->target_job_type)
		{
		case job_snfs:
		case job_gnfs:
			next_state = state_nfs;
			break;
		case job_siqs:
			next_state = state_qs;
			break;
		default:
			// ecm-only or unknown: fall back on the crossover
			if ((numdigits > fobj->autofact_obj.qs_gnfs_xover) && (numdigits >= 75))
				next_state = state_nfs;
			else
				next_state = state_qs;
			break;
		}
	}

	if (next_state == state_nfs) 
	{
		if ((fobj->autofact_obj.max_nfs > 0) && (gmp_base10(b) > fobj->autofact_obj.max_nfs))
		{
			if (fobj->VFLAG > 0)
			{
				printf("fac: NFS job size larger than specified maximum, finishing\n");
			}
			return state_done;
		}
		else
		{
			return next_state;
		}
	}

	if (next_state == state_qs)
	{
		if ((fobj->autofact_obj.max_siqs > 0) && (gmp_base10(b) > fobj->autofact_obj.max_siqs))
		{
			if (fobj->VFLAG > 0)
			{
				printf("fac: SIQS job size larger than specified maximum, finishing\n");
			}
			return state_done;
		}
		else
		{
			return next_state;
		}
	}

	// set the work parameters for the current state
	set_work_params(fwork, next_state);

	switch (next_state)
	{
		case state_ecm_15digit:
		case state_ecm_20digit:
		case state_ecm_25digit:
		case state_ecm_30digit:
		case state_ecm_35digit:
		case state_ecm_40digit:
		case state_ecm_45digit:
		case state_ecm_50digit:
		case state_ecm_55digit:
		case state_ecm_60digit:
		case state_ecm_65digit:
			if (bayes_active && (bayes_curves > 0))
			{
				// curves chosen by the Bayesian rule (already capped at
				// this level's maximum)
				fwork->curves = bayes_curves;
				break;
			}

			// figure out how many curves at this level need to be done
			// to get to the target level
			interp_and_set_curves(fwork, fobj, next_state, fobj->ecm_obj.total_work,
				target_digits, fobj->LOGFLAG);

			break;

		default:
			// non-ecm curves are set with set_work_params above
			break;
	}

	return next_state;
}

void interp_and_set_curves(factor_work_t *fwork, fact_obj_t *fobj, 
	enum factorization_state state, double work_done,
	double target_digits, int log_results)
{
	// do a binary search on the target state's amount of work.
	// probably there is a more elegant way to compute this, but this seems
	// to work.
	uint32_t work_low, work_high, work;
	ecm_curve_param_t cp;
	uint64_t b1 = ecm_std_b1[state - state_ecm_15digit];

	// if there is a user specified pretest value, use it, regardless if it
    // means over or under ecm'ing something.
    if (fobj->autofact_obj.only_pretest > 1)
    {
        target_digits = fobj->autofact_obj.only_pretest;
    }

	work_low = get_ecm_curves_done(fwork, state);
	ecm_plan_curve_params(fobj, b1, &cp);
	work_high = get_curves_for_tlevel((int)(state - state_ecm_15digit), &cp);

	if (fobj->VFLAG >= 2)
	{
		printf("fac: curves at B1=%" PRIu64 ": %s, B2=%1.4g, Brent-Suyama %d, %1.4g pairs, "
			"%1.4g curves per t%d\n", b1, ecmprob_family_name(cp.family), cp.B2, cp.S, cp.nr,
			ecmprob_curves(&cp, (double)ecm_levels[state - state_ecm_15digit]),
			ecm_levels[state - state_ecm_15digit]);
	}

    if (fobj->VFLAG >= 1)
    {
        printf("fac: work done at B1=%u: %u curves, max work = %u curves\n",
            fwork->B1, work_low, work_high);
    }

	work = get_curves_required(&fobj->ecm_obj, target_digits, &cp);

	set_ecm_curves_done(fwork, state, work_low);
	fwork->curves = (uint32_t)ceil(work);

	if ((work_low + fwork->curves) > work_high)
	{
		fwork->curves = work_high - work_low;
	}

    if ((fobj->VFLAG >= 1) && fobj->LOGFLAG)
    {
        printf("fac: %u more curves at B1=%u needed to get to t%1.6f\n",
            fwork->curves, fwork->B1, target_digits);
    }

    if (fobj->LOGFLAG)
	{
		FILE *flog;
		flog = fopen(fobj->flogname,"a");
		if (flog != NULL)
		{
			logprint(flog, "current ECM pretesting depth: %1.6f\n", work_done);
			logprint(flog, "scheduled %u curves at B1=%u toward target "
				"pretesting depth of %1.6f\n", fwork->curves, fwork->B1, target_digits);
			fclose(flog);
		}
	}

	return;
}

void init_factor_work(factor_work_t *fwork, fact_obj_t *fobj)
{
	int tlevel;
	ecm_curve_param_t cp;

	fwork->target_job_type = job_unknown;
	fwork->snfs_equiv_size = 0;

	// max allowed work at each ECM level: computed when the level is first
	// reached (ecm_level_max)
	for (tlevel = 0; tlevel < NUM_ECM_LEVELS - 1; tlevel++)
		*ecm_max_field(fwork, tlevel) = ECM_MAX_UNKNOWN;

	fwork->tdiv_limit = 0;
	fwork->tdiv_max_limit = fobj->div_obj.limit;
    fwork->fermat_iterations = 0;
	fwork->fermat_max_iterations = fobj->div_obj.fmtlimit;
	fwork->rho_max_bases = 3;
	fwork->rho_bases = 0;
	fwork->rho_max_iterations = fobj->rho_obj.iterations;
	fwork->pp1_max_lvl1_curves = 0;
	fwork->pp1_max_lvl2_curves = 0;
	fwork->pp1_max_lvl3_curves = 0;
	fwork->pm1_max_lvl1_curves = 1;
	fwork->pm1_max_lvl2_curves = 1;
	fwork->pm1_max_lvl3_curves = 1;	
	fwork->total_time = 0;	
	fwork->trialdiv_time = 0;
	fwork->rho_time = 0;
	fwork->pp1_time = 0;
	fwork->pm1_time = 0;
	fwork->ecm_time = 0;
	fwork->qs_time = 0;
	fwork->nfs_time = 0;

	fwork->rho_bases = 0;

	fwork->pp1_lvl1_curves = 0;
	fwork->pp1_lvl2_curves = 0;
	fwork->pp1_lvl3_curves = 0;

	fwork->pm1_lvl1_curves = 0;
	fwork->pm1_lvl2_curves = 0;
	fwork->pm1_lvl3_curves = 0;

	fwork->ecm_15digit_curves = 0;
	fwork->ecm_20digit_curves = 0;
	fwork->ecm_25digit_curves = 0;
	fwork->ecm_30digit_curves = 0;
	fwork->ecm_35digit_curves = 0;
	fwork->ecm_40digit_curves = 0;
	fwork->ecm_45digit_curves = 0;
	fwork->ecm_50digit_curves = 0;
	fwork->ecm_55digit_curves = 0;
	fwork->ecm_60digit_curves = 0;
	fwork->ecm_65digit_curves = 0;

	// preload work structure with curves appropriate to the amount
	// of specified initial work
	if (fwork->initial_work > 0.0)
	{
		tlevel = 0;
		while ((fobj->ecm_obj.total_work < fwork->initial_work) && (tlevel < (NUM_ECM_LEVELS - 1)))
		{
			uint64_t b1 = ecm_std_b1[tlevel];
			ecm_plan_curve_params(fobj, b1, &cp);
			uint32_t curves = get_curves_required(&fobj->ecm_obj, fwork->initial_work, &cp) + 1;
			curves = MIN(curves, ecm_level_max(fwork, fobj, tlevel));
			record_curves_completed(&fobj->ecm_obj, (int)curves, &cp);
			//printf("total work is now %1.4lf\n", fobj->ecm_obj.total_work);

			switch (tlevel)
			{
			case 0: fwork->ecm_15digit_curves = curves; fwork->pm1_lvl1_curves = 1; break;
			case 1: fwork->ecm_20digit_curves = curves; break;
			case 2: fwork->ecm_25digit_curves = curves; break;
			case 3: fwork->ecm_30digit_curves = curves; fwork->pm1_lvl2_curves = 1; break;
			case 4: fwork->ecm_35digit_curves = curves; fwork->pm1_lvl3_curves = 1; break;
			case 5: fwork->ecm_40digit_curves = curves; break;
			case 6: fwork->ecm_45digit_curves = curves; break;
			case 7: fwork->ecm_50digit_curves = curves; break;
			case 8: fwork->ecm_55digit_curves = curves; break;
			case 9: fwork->ecm_60digit_curves = curves; break;
			case 10: fwork->ecm_65digit_curves = curves; break;
			}

			tlevel++;
		}

		print_std_ecm_work_done(&fobj->ecm_obj, 1, NULL, fobj->VFLAG, 0);
	}
	
	return;
}

int check_for_exit_on_factor(fact_obj_t* fobj)
{
	// request: https://www.mersenneforum.org/showpost.php?p=624156&postcount=262
	// -stoplt n : Stop after finding a factor with Less than n digits
	// -stople n : Stop after finding a factor with Less than or Equal to n digits
	// -stopeq n : Stop after finding a factor with n digits
	// -stopge n : Stop after finding a factor with Greater than or Equal to n digits
	// -stopgt n : Stop after finding a factor with Greater than n digits
	// -stopbase b : Base to use for stopXY options(default 10, range: 2 <= b <= 62)
	// -stopprime  : add constraint that number is also prime
	// ie : the bases supported by "mpz_get_str"

	yfactor_list_t* factors = fobj->factors;
	int base = fobj->autofact_obj.stopbase;
	int i;

	if (fobj->autofact_obj.check_stop_conditions == 0)
		return 0;

	for (i = 0; i < factors->num_factors; i++)
	{
		int sz = (int)mpz_sizeinbase(factors->factors[i].factor, base);

		if (fobj->autofact_obj.stopprime && (factors->factors[i].type != PRP) &&
			(factors->factors[i].type != PRIME))
		{
			// We require the factor to be prime and it's not, so don't need
			// to check the other conditions.
			continue;
		}

		if ((sz == fobj->autofact_obj.stopeq) && (fobj->autofact_obj.stopeq > 0))
		{
			if (fobj->VFLAG > 0)
			{
				printf("fac: found factor == %d digits in base %d, stopping.\n", 
					fobj->autofact_obj.stopeq, base);
			}
			logprint_oc(fobj->flogname, "a", "found factor == %d digits in base %d, stopping.",
				sz, base);
			return 1;
		}
		
		if ((sz <= fobj->autofact_obj.stople) && (fobj->autofact_obj.stople > 0))
		{
			if (fobj->VFLAG > 0)
			{
				printf("fac: found factor <= %d digits in base %d, stopping.\n", 
					fobj->autofact_obj.stople, base);
			}
			logprint_oc(fobj->flogname, "a", "found factor <= %d digits in base %d, stopping.",
				sz, base);
			return 1;
		}

		if ((sz >= fobj->autofact_obj.stopge) && (fobj->autofact_obj.stopge > 0))
		{
			if (fobj->VFLAG > 0)
			{
				printf("fac: found factor >= %d digits in base %d, stopping.\n", 
					fobj->autofact_obj.stopge, base);
			}
			logprint_oc(fobj->flogname, "a", "found factor >= %d digits in base %d, stopping.",
				sz, base);
			return 1;
		}

		if ((sz < fobj->autofact_obj.stoplt) && (fobj->autofact_obj.stoplt > 0))
		{
			if (fobj->VFLAG > 0)
			{
				printf("fac: found factor < %d digits in base %d, stopping.\n", 
					fobj->autofact_obj.stoplt, base);
			}
			logprint_oc(fobj->flogname, "a", "found factor < %d digits in base %d, stopping.",
				sz, base);
			return 1;
		}

		if ((sz > fobj->autofact_obj.stopgt) && (fobj->autofact_obj.stopgt > 0))
		{
			if (fobj->VFLAG > 0)
			{
				printf("fac: found factor > %d digits in base %d, stopping.\n", 
					fobj->autofact_obj.stopgt, base);
			}
			logprint_oc(fobj->flogname, "a", "found factor > %d digits in base %d, stopping.",
				sz, base);
			return 1;
		}
	}
	
	return 0;
}

// saved per-composite work state for factor()
typedef struct
{
	mpz_t n;
	factor_work_t fwork;
	double twork[ECMPROB_NDIG];
	double pm1work[ECMPROB_NDIG];
	double tlevels[NUM_ECM_LEVELS];
	double total_work;
} work_snap_t;

typedef struct
{
	work_snap_t* s;
	int num;
	int alloc;
} work_snap_list_t;

static void work_snaps_init(work_snap_list_t* L)
{
	L->num = 0;
	L->alloc = 0;
	L->s = NULL;
}

static void work_snaps_free(work_snap_list_t* L)
{
	int i;
	for (i = 0; i < L->num; i++)
		mpz_clear(L->s[i].n);
	free(L->s);
	work_snaps_init(L);
}

static int work_snaps_find(work_snap_list_t* L, mpz_t n)
{
	int i;
	for (i = 0; i < L->num; i++)
		if (mpz_cmp(L->s[i].n, n) == 0)
			return i;
	return -1;
}

static void work_snaps_switch(work_snap_list_t* L, fact_obj_t* fobj,
	factor_work_t* fwork, mpz_t prev, mpz_t next)
{
	yfactor_list_t* flist = fobj->factors;
	int i, id;

	// every composite piece of the number just worked on inherits the work
	// done on it so far (unless it already has a saved state).
	for (i = 0; i < flist->num_factors; i++)
	{
		work_snap_t* w;

		if ((flist->factors[i].type == PRP) || (flist->factors[i].type == PRIME))
			continue;
		if (!mpz_divisible_p(prev, flist->factors[i].factor))
			continue;
		if (work_snaps_find(L, flist->factors[i].factor) >= 0)
			continue;

		if (L->num >= L->alloc)
		{
			L->alloc = (L->alloc == 0) ? 8 : 2 * L->alloc;
			L->s = (work_snap_t*)xrealloc(L->s, (size_t)L->alloc * sizeof(work_snap_t));
		}
		w = &L->s[L->num++];
		mpz_init_set(w->n, flist->factors[i].factor);
		w->fwork = *fwork;
		memcpy(w->twork, fobj->ecm_obj.twork, sizeof(w->twork));
		memcpy(w->pm1work, fobj->ecm_obj.pm1work, sizeof(w->pm1work));
		memcpy(w->tlevels, fobj->ecm_obj.tlevels, sizeof(w->tlevels));
		w->total_work = fobj->ecm_obj.total_work;
	}

	// load the next composite's state, if we have one
	id = work_snaps_find(L, next);
	if (id >= 0)
	{
		enum job_type_e saved_job_type = fwork->target_job_type;
		int saved_snfs_equiv = fwork->snfs_equiv_size;

		*fwork = L->s[id].fwork;
		memcpy(fobj->ecm_obj.twork, L->s[id].twork, sizeof(L->s[id].twork));
		memcpy(fobj->ecm_obj.pm1work, L->s[id].pm1work, sizeof(L->s[id].pm1work));
		memcpy(fobj->ecm_obj.tlevels, L->s[id].tlevels, sizeof(L->s[id].tlevels));
		fobj->ecm_obj.total_work = L->s[id].total_work;
		fobj->autofact_obj.ecm_total_work_performed = L->s[id].total_work;

		/* SNFS detection is performed once (following rho); keep that decision. */
		fwork->target_job_type = saved_job_type;
		fwork->snfs_equiv_size = saved_snfs_equiv;

		mpz_clear(L->s[id].n);
		L->s[id] = L->s[L->num - 1];
		L->num--;

		if (fobj->VFLAG > 0)
		{
			gmp_printf("fac: switching to c%d, resuming its pretesting at t%1.2f\n",
				gmp_base10(next), fobj->ecm_obj.total_work);
		}
	}

	return;
}


void factor(fact_obj_t *fobj)
{
	//run a varity of factoring algorithms on b.
	//return any composite number left over.
	//the factoring routines will build up a list of factors.

	mpz_t b, origN, copyN;
	enum factorization_state fact_state;
	factor_work_t fwork;
	FILE *flog;
	struct timeval start, stop;
	double t_time;
	int user_defined_ecm_b2 = fobj->ecm_obj.stg2_is_default;
	int user_defined_pp1_b2 = fobj->pp1_obj.stg2_is_default;
	int user_defined_pm1_b2 = fobj->pm1_obj.stg2_is_default;
	FILE *data;
	char tmpstr[GSTR_MAXSIZE];
	int quit_after_sieve_method = 0;
    double initial_work = fobj->autofact_obj.initial_work;
	int override_fact_state = 0;

	//factor() always ignores user specified B2 values
	fobj->ecm_obj.stg2_is_default = 1;
	fobj->pp1_obj.stg2_is_default = 1;
	fobj->pm1_obj.stg2_is_default = 1;

	mpz_init(origN);
	mpz_init(copyN);
	mpz_init(b);

	mpz_set(origN, fobj->N);
	mpz_set(copyN, origN);
	mpz_set(b, origN);

	if (mpz_cmp_ui(b,1) <= 0)
	{
		mpz_clear(copyN);
		mpz_clear(origN);
		mpz_clear(b);
		return;
	}	
	
	gettimeofday(&start, NULL);

    if (fobj->LOGFLAG)
    {
        flog = fopen(fobj->flogname, "a");
        if (flog == NULL)
        {
            printf("could not open %s to append\n", fobj->flogname);
            flog = NULL;
        }
        else
        {
            logprint(flog, "\n");
            logprint(flog, "****************************\n");
        }

		char *s;
		s = mpz_get_str(NULL, 10, b);
		// use ... when we have very big numbers?
		logprint(flog,"Starting factorization of %s\n", s);
		free(s);
	}
    else
    {
        // calls to logprint won't use this because they
        // are also protected by LOGFLAG
        flog = NULL;
    }

	logprint(flog,"using pretesting plan: %s\n",fobj->autofact_obj.plan_str);
    if (fobj->autofact_obj.yafu_pretest_plan == PRETEST_CUSTOM)
    {
        logprint(flog, "custom pretest ratio is: %1.4f\n",
            fobj->autofact_obj.target_pretest_ratio);
    }
    if (fobj->autofact_obj.only_pretest > 1)
    {
        logprint(flog, "custom pretesting limit is: %d\n",
            fobj->autofact_obj.only_pretest);
    }

	if (check_tune_params(fobj))
	{
        if (fobj->autofact_obj.prefer_xover)
        {
            logprint(flog, "using specified qs/gnfs crossover of %1.0f digits\n",
                fobj->autofact_obj.qs_gnfs_xover);
            logprint(flog, "using specified qs/snfs crossover of %1.0f digits\n",
                fobj->autofact_obj.qs_snfs_xover);
        }
        else
        {
            logprint(flog, "using tune info for qs/gnfs crossover\n");
        }
	}
    else
    {
        logprint(flog, "no tune info: using qs/gnfs crossover of %1.0f digits\n",
            fobj->autofact_obj.qs_gnfs_xover);
        logprint(flog, "no tune info: using qs/snfs crossover of %1.0f digits\n",
            fobj->autofact_obj.qs_snfs_xover);
    }

    // if the user input a scaling factor rather than a digit level
    // then compute the effective digit number for this input.
    if (fobj->autofact_obj.initial_work < 1.0)
    {
        initial_work = fobj->autofact_obj.initial_work * (double)mpz_sizeinbase(fobj->N, 10);
    }

    // put the initial work done into the work structure.  It's important
    // to not modify the autofact_obj.initial_work element because if it was
    // input as a scaling factor then modifying it would destroy the scaling
    // factor for other inputs on this run (potentially a batch job).
    fwork.initial_work = initial_work;

    if (initial_work > 0.0)
    {       
        logprint(flog, "input indicated to have been pretested to t%1.2f\n",
            initial_work);
    }

	logprint(flog,"****************************\n");
	if (flog != NULL) fclose(flog);

	fobj->autofact_obj.autofact_active = 1;

	if (fobj->VFLAG >= 0)
	{
		gmp_printf("fac: factoring %Zd\n",b);
		printf("fac: using pretesting plan: %s\n",fobj->autofact_obj.plan_str);
		if (fobj->autofact_obj.yafu_pretest_plan == PRETEST_CUSTOM)
			printf("fac: custom pretest ratio is: %1.4f\n",fobj->autofact_obj.target_pretest_ratio);
		if (fobj->autofact_obj.only_pretest > 1)
			printf("fac: custom pretesting limit is: %d\n",fobj->autofact_obj.only_pretest);
		if (check_tune_params(fobj))
		{
            if (fobj->autofact_obj.prefer_xover)
            {
                printf("fac: using specified qs/gnfs crossover of %1.0f digits\n",
                    fobj->autofact_obj.qs_gnfs_xover);
                printf("fac: using specified qs/snfs crossover of %1.0f digits\n",
                    fobj->autofact_obj.qs_snfs_xover);
            }
            else
            {
                printf("fac: using tune info for qs/gnfs crossover\n");
            }
		}
        else
        {
            printf("fac: no tune info: using qs/gnfs crossover of %1.0f digits\n",
                fobj->autofact_obj.qs_gnfs_xover);
            printf("fac: no tune info: using qs/snfs crossover of %1.0f digits\n",
                fobj->autofact_obj.qs_snfs_xover);
        }

        if (initial_work > 0.0)
        {
            printf("fac: input indicated to have been pretested to t%1.2f\n",
                initial_work);
        }

	}	

	init_factor_work(&fwork, fobj);

	// starting point of factorization effort
	fact_state = state_idle;

	// check to see if a siqs savefile exists for this input	
	data = fopen(fobj->qs_obj.siqs_savefile,"r");

	if (data != NULL)
	{	
		char *substr;
		mpz_t tmpz;
		mpz_t g;

		//read in the number from the savefile
		mpz_init(tmpz);
		mpz_init(g);

		if (fgets(tmpstr,1024,data) == NULL)
			strcpy(tmpstr, "N 0");	// empty savefile: matches no input
		substr = tmpstr + 2;
		mpz_set_str(tmpz, substr, 0);	//auto detect the base

		if (resume_check_input_match(tmpz, b, g, fobj->VFLAG))
		{
			if (fobj->VFLAG > 0)
				printf("fac: found siqs savefile, resuming siqs\n");

            // if the inputs don't match exactly, resume siqs on the exact
            // number in the savefile and put the cofactor (prime or composite)
            // into the factor list.  If composite it will get refactored.
            add_to_factor_list(fobj->factors, g, fobj->VFLAG, fobj->NUM_WITNESSES, 0);

            mpz_set(b, tmpz);

			// override starting point
			fact_state = state_qs;
			override_fact_state = 1;

			// if for some reason qs doesn't find factors (such as
			// a user specified time out), don't continue ecm-ing, etc.
			quit_after_sieve_method = 1;
		}
		mpz_clear(tmpz);
		mpz_clear(g);
		fclose(data);
	}

	// check to see if a nfs job file exists for this input	
	fobj->nfs_obj.cado_poly_import = 0;
	int ignore_nfs_job = 0;
	if (fobj->nfs_obj.cadoMsieve)
	{
		struct stat cado_workdir_stat;
		fobj->nfs_obj.cado_prefix[0] = '\0';
		if (stat("cadoWorkdir", &cado_workdir_stat) == 0)
		{
			ignore_nfs_job = 1;
			if (fobj->VFLAG > 0)
				printf("fac: found CADO work directory, ignoring nfs job file\n");
			
			mpz_t g;
			mpz_init_set(g, b);
			char* candidate_path = NULL;
			if (check_cadoWorkdir(g, &candidate_path)) { // match
				mpz_set(b, g);
				mpz_set(fobj->N, b);
				mpz_set(origN, b);
				mpz_set(copyN, b);
				nfs_cache_cado_prefix(fobj, candidate_path);
				if (nfs_poly_file_is_snfs(candidate_path, g, NULL)) {
					fobj->nfs_obj.snfs = 1;
					fobj->nfs_obj.gnfs = 0;
				}
				copy_file(candidate_path, "nfs.poly"); // so cado can import
				copy_file(candidate_path, "nfs.job"); // so parse_job_file inside nfs_run succeeds
				fobj->nfs_obj.cado_poly_import = 1;
				fobj->nfs_obj.cado_poly_sqside = NEITHER_SPQ;

				// override starting point
				fact_state = state_nfs;
				override_fact_state = 1;

				// if for some reason nfs doesn't find factors (such as
				// a user specified time out or -ns, -nc, etc.), 
				// don't continue ecm-ing, etc.
				quit_after_sieve_method = 1;
				free(candidate_path);
			}
			else ignore_nfs_job = 0;
			mpz_clear(g);
		}
		else if (errno != ENOENT)
		{
			ignore_nfs_job = 1;
			printf("fac: unable to check CADO work directory: %s; ignoring nfs job file\n",
				strerror(errno));
		}
	}

	data = ignore_nfs_job ? (FILE*)-1 : fopen(fobj->nfs_obj.job_infile,"r");

	if (data != NULL && data != (FILE*)-1)
	{	
		char *substr;
		mpz_t tmpz;
		mpz_t g;

		//read in the number from the job file
		mpz_init(tmpz);
		mpz_init(g);

		// may not be sufficient, in extreme cases...
		if (fgets(tmpstr,1024,data) == NULL)
			strcpy(tmpstr, "N 0");	// empty savefile: matches no input
		substr = tmpstr + 2;
		mpz_set_str(tmpz, substr, 0);	//auto detect the base

		if (resume_check_input_match(tmpz, b, g, fobj->VFLAG))
		{
            if (fobj->VFLAG > 0)
                printf("fac: found nfs job file, resuming nfs\n");

			if (fobj->nfs_obj.cadoMsieve)
			{
				int sqside;
				if (ggnfs_to_cado(fobj, tmpz, &sqside))
				{
					fobj->nfs_obj.cado_poly_import = 1;
					fobj->nfs_obj.cado_poly_sqside = sqside;
					if (nfs_poly_file_is_snfs("nfs.poly", tmpz, NULL)) {
						fobj->nfs_obj.snfs = 1;
						fobj->nfs_obj.gnfs = 0;
					}
				}
				else
				{
					printf("fac: could not import the saved polynomial; CADO-NFS will select one\n");
				}
			}

			// remove any common factor so the input exactly matches
			// the file
			mpz_tdiv_q(b, b, g);
			mpz_set(fobj->N, b);
			mpz_set(origN, b);
			mpz_set(copyN, b);

			// override starting point
			fact_state = state_nfs;
			override_fact_state = 1;

			// if for some reason nfs doesn't find factors (such as
			// a user specified time out or -ns, -nc, etc.), 
			// don't continue ecm-ing, etc.
			quit_after_sieve_method = 1;
		}
		mpz_clear(tmpz);
		mpz_clear(g);
		fclose(data);
	}
	else if (data == NULL) {
		data = fopen("nfs.poly", "r");
		if (data != NULL) {
			char *substr;
			mpz_t tmpz;
			mpz_t g;

			//read in the number from the job file
			mpz_init(tmpz);
			mpz_init(g);

			// may not be sufficient, in extreme cases...
			if (fgets(tmpstr,1024,data) == NULL)
				strcpy(tmpstr, "n: 0");	// empty savefile: matches no input
			substr = tmpstr + 2;
			mpz_set_str(tmpz, substr, 0);	//auto detect the base

			if (resume_check_input_match(tmpz, b, g, fobj->VFLAG))
			{
				if (fobj->VFLAG > 0)
					printf("fac: found nfs.poly file, resuming nfs\n");

				if (fobj->nfs_obj.cadoMsieve)
				{
					fobj->nfs_obj.cado_poly_import = 1;
					fobj->nfs_obj.cado_poly_sqside = NEITHER_SPQ;
				}
				if (nfs_poly_file_is_snfs("nfs.poly", tmpz, NULL)) {
					fobj->nfs_obj.snfs = 1;
					fobj->nfs_obj.gnfs = 0;
				}

				// remove any common factor so the input exactly matches
				// the file
				mpz_tdiv_q(b, b, g);
				mpz_set(fobj->N, b);
				mpz_set(origN, b);
				mpz_set(copyN, b);

				// override starting point
				fact_state = state_nfs;
				override_fact_state = 1;

				// if for some reason nfs doesn't find factors (such as
				// a user specified time out or -ns, -nc, etc.), 
				// don't continue ecm-ing, etc.
				quit_after_sieve_method = 1;
			}
			mpz_clear(tmpz);
			mpz_clear(g);
			fclose(data);
		}
	}

	// Work done (trial division, rho, ECM curves, ...) applies to the number it
	// was done on and to all of its divisors, but not to unrelated composites.
	// When the composite being worked on splits, every composite piece
	// inherits the work state as of that moment; work done afterwards on one
	// piece must not be credited to its siblings (e.g., ECM run on a c9 found
	// by rho must not count as pretesting of the c111 it was split from).
	work_snap_list_t snaps;
	mpz_t cur_in;
	mpz_init(cur_in);
	work_snaps_init(&snaps);

	// state machine to factor the number using a variety of methods
	while (fact_state != state_done)
	{
		// record the number before scheduling: schedule_work can already
		// split it (snfs form detection removes algebraic factors), and those
		// pieces must inherit the work done so far.
		mpz_set(cur_in, b);

		if (!override_fact_state)
		{
			// schedule work to be done on this input
			fact_state = schedule_work(&fwork, b, fobj);
		}

		//gmp_printf("fac: commencing state %d on current work item %Zd\n", fact_state, b);

		{
			mpz_t before_work;
			mpz_init_set(before_work, b);

			// do the scheduled work
			do_work(fact_state, &fwork, b, fobj);

			/* A new factor found during factor() should trigger a comparison
			 * between current size (qs/gnfs) and stored SNFS polynomial
			 * difficulty.  If qs/gnfs wins for the first time, discard all
			 * stored SNFS information.  (SNFS form detection itself is done
			 * only once, at the beginning.) */
			if ((mpz_cmp(b, before_work) != 0) && (fwork.snfs_equiv_size > 0) &&
				(fobj->autofact_obj.has_snfs_form > 0) && (fobj->nfs_obj.snfs == 0))
			{
				int gnfs_size = gmp_base10(b);
				int qs_wins = 0;
				int gnfs_wins = 0;
				int have_tune = check_tune_params(fobj) && !fobj->autofact_obj.prefer_xover;

				if (have_tune)
				{
					double qs_time_est = get_qs_time_estimate(fobj, b);
					double gnfs_time_est = get_gnfs_time_estimate(fobj, b);
					mpz_t sb;
					double snfs_time_est;
					mpz_init(sb);
					mpz_set_ui(sb, 10);
					mpz_pow_ui(sb, sb, (unsigned long)fwork.snfs_equiv_size);
					snfs_time_est = get_gnfs_time_estimate(fobj, sb);
					mpz_clear(sb);
					qs_wins = (qs_time_est < snfs_time_est) && (qs_time_est <= gnfs_time_est);
					gnfs_wins = (gnfs_time_est < snfs_time_est) && (gnfs_time_est < qs_time_est);
				}
				else
				{
					qs_wins = ((fwork.snfs_equiv_size <= (gnfs_size + 3)) &&
						(gnfs_size < fobj->autofact_obj.qs_snfs_xover)) ||
						((fwork.snfs_equiv_size > (gnfs_size + 3)) &&
						(gnfs_size < fobj->autofact_obj.qs_gnfs_xover));
					gnfs_wins = !qs_wins && (fwork.snfs_equiv_size > (gnfs_size + 3));
				}

				if (qs_wins || gnfs_wins)
				{
					if (fobj->VFLAG >= 0)
						printf("fac: qs/gnfs now preferred after factor found, discarding stored snfs information\n");
					fobj->autofact_obj.has_snfs_form = 0;
					fwork.snfs_equiv_size = 0;
					fobj->nfs_obj.snfs = 0;
					fwork.target_job_type = qs_wins ? job_siqs : job_gnfs;
#ifdef USE_NFS
					if (qs_wins)
						snfs_clear_detection_cache(fobj);
#endif
					if (fobj->VFLAG >= 0)
						printf("fac: job type determined to be %s\n",
							qs_wins ? "siqs" : "gnfs");
				}
			}

			mpz_clear(before_work);
		}

		// get the next item of work
		int more_work = get_composite(fobj->factors, b);

		if (more_work)
		{
			if (mpz_cmp(b, cur_in) != 0)
			{
				// switching composites: save the current state for all composite
				// divisors of the number just worked on, then load the state of
				// the next one.
				work_snaps_switch(&snaps, fobj, &fwork, cur_in, b);
			}

			//mpz_set(fobj->input_N, b);
			mpz_set(fobj->N, b);
			//gmp_printf("fac: next item of work is %Zd\n", b);
		}

        // check if we are done:
        // * number is completely factored
        // * sieve method was performed and either finished or was interrupted.
		// * one of the exit-on-factor-found conditions is met
        if (check_if_done(fobj, &fwork, b) || check_for_exit_on_factor(fobj) ||
            (quit_after_sieve_method &&
            ((fact_state == state_qs) ||
            (fact_state == state_nfs))) ||
            (((fact_state == state_nfs) || (fact_state == state_qs)) &&
            (fobj->flags == FACTOR_INTERRUPT)))
        {
            fact_state = state_done;
        }
        else if ((fact_state >= state_ecm_15digit) && (fact_state <= state_ecm_65digit))
        {
            // if we ran ecm, check the ecm exit code and
            // handle appropriately.
            if (fobj->ecm_obj.exit_cond == ECM_EXIT_ABORT)
            {
                FILE *flog_in = NULL;

                if (fobj->LOGFLAG)
                {
                    flog_in = fopen(fobj->flogname, "a");
                }
				print_std_ecm_work_done(&fobj->ecm_obj, 1, flog_in, fobj->VFLAG, fobj->LOGFLAG);
				fobj->autofact_obj.ecm_total_work_performed = fobj->ecm_obj.total_work;
                if (fobj->LOGFLAG)
                {
                    logprint(flog_in, "\testimated sum of completed work is t%1.2f\n", fobj->ecm_obj.total_work);
                    if (flog_in != NULL) fclose(flog_in);
                }
                fact_state = state_done;
            }
        }
	}

	work_snaps_free(&snaps);
	mpz_clear(cur_in);

	// optionally record output in one or more file formats
	if (fobj->factors->num_factors >= 1)
	{
		// If the only factor in our array == N, then N is prime or prp...
		if (fobj->autofact_obj.want_output_primes && 
            (mpz_cmp(fobj->factors->factors[0].factor,origN) == 0))
		{
			if ((fobj->autofact_obj.op_file = fopen(fobj->autofact_obj.op_str, "a")) == NULL)
				printf(" ***Error: unable to open %s\n", fobj->autofact_obj.op_str);
			else
			{
				if (fobj->autofact_obj.want_output_expressions)
					gmp_fprintf(fobj->autofact_obj.op_file, "%Zd\n", fobj->N);
				else
					gmp_fprintf(fobj->autofact_obj.op_file, "%Zd\n", origN);
				if (fclose(fobj->autofact_obj.op_file) != 0)
					printf(" ***Error: problem closing file %s\n", fobj->autofact_obj.op_str);
			}
		}

		// If the first factor in the array != N, then is composite and we have factors...
		if (fobj->autofact_obj.want_output_factors &&
            (mpz_cmp(fobj->factors->factors[0].factor,origN) != 0))
		{
			if ((fobj->autofact_obj.of_file = fopen(fobj->autofact_obj.of_str, "a")) == NULL)
				printf(" ***Error: unable to open %s\n", fobj->autofact_obj.of_str);
			else
			{
				int i;
				//fprintf(fobj->autofact_obj.of_file, "%s\n", z2decstr(&origN,&gstr1));
				if (fobj->autofact_obj.want_output_expressions)
					gmp_fprintf(fobj->autofact_obj.of_file, "(%Zd)", fobj->N);
				else
					gmp_fprintf(fobj->autofact_obj.of_file, "%Zd", origN);
				for (i=0; i<fobj->factors->num_factors; i++)
				{
					gmp_fprintf(fobj->autofact_obj.of_file, "/%Zd", 
                        fobj->factors->factors[i].factor);
					if (fobj->factors->factors[i].count > 1)
						fprintf(fobj->autofact_obj.of_file, "^%d", 
                            fobj->factors->factors[i].count);
					//fprintf(fobj->autofact_obj.of_file, "\n");
				}
				fprintf(fobj->autofact_obj.of_file,"\n");
				if (fclose(fobj->autofact_obj.of_file) != 0)
					printf(" ***Error: problem closing file %s\n", fobj->autofact_obj.of_str);
			}
		}
	}
	else //assume: composite with no known factors... (need to clarify)
	{
		if (fobj->autofact_obj.want_output_unfactored)
		{
			if ((fobj->autofact_obj.ou_file = fopen(fobj->autofact_obj.ou_str, "a")) == NULL)
				printf(" ***Error: unable to open %s\n", fobj->autofact_obj.ou_str);
			else
			{
				if (fobj->autofact_obj.want_output_expressions)
					gmp_fprintf(fobj->autofact_obj.ou_file, "%Zd\n", fobj->N);
				else
					gmp_fprintf(fobj->autofact_obj.ou_file, "%Zd\n", origN);
				if (fclose(fobj->autofact_obj.ou_file) != 0)
					printf(" ***Error: problem closing file %s\n", fobj->autofact_obj.ou_str);
			}
		}
	}

	if (mpz_cmp_ui(b, 1) != 0)
	{
		add_to_factor_list(fobj->factors, b, fobj->VFLAG, fobj->NUM_WITNESSES, 0);

		int fid = find_in_factor_list(fobj->factors, b);

		if (fid >= 0)
		{
			char* s = mpz_get_str(NULL, 10, b);
			char prefix[10];

			switch (fobj->factors->factors[fid].type)
			{
			case PRIME:
				sprintf(prefix, "P");
				break;
			case PRP:
				sprintf(prefix, "prp");
				break;
			case COMPOSITE:
				sprintf(prefix, "c");
				break;
			case UNKNOWN:
				sprintf(prefix, "U");
				break;
			default:
				sprintf(prefix, "U");
				break;
			}

			logprint_oc(fobj->flogname, "a", "%s%d cofactor = %s\n", prefix, gmp_base10(b), s);
			free(s);
		}
		else
		{
			printf("failed to find cofactor in factor list!\n");
		}
	}
    
	mpz_set(fobj->N, b);

	gettimeofday (&stop, NULL);
    t_time = ytools_difftime(&start, &stop);
	fobj->autofact_obj.ttime = t_time;

	if (fobj->VFLAG >= 0)
		printf("Total factoring time = %6.4f seconds\n",t_time);

	logprint_oc(fobj->flogname, "a", "Total factoring time = %6.4f seconds\n",t_time);

	fobj->autofact_obj.autofact_active=0;

	if (fobj->refactor_depth == 0)
	{
#ifdef USE_NFS
		snfs_clear_detection_cache(fobj);
#endif
		write_factor_json(fobj, &fwork, &start, &stop);
	}

	//restore flags
	fobj->ecm_obj.stg2_is_default = user_defined_ecm_b2;
	fobj->pp1_obj.stg2_is_default = user_defined_pp1_b2;
	fobj->pm1_obj.stg2_is_default = user_defined_pm1_b2;    

	mpz_clear(origN);
	mpz_clear(copyN);
	mpz_clear(b);
	return;
}

#if 1
int factor_tiny(mpz_t in, mpz_t* out,
	uint64_t* primes, uint64_t nump, uint64_t* prng)
{
	// factor input 'in', which is assumed to be <= 128 bits in size.
	// avoid the overhead associated with the main factor() routine.
	// utilize an input list of primes for trial division.
	// also accept a 64-bit PRNG seed for LCG-RNG
	mpz_t gmpf;
	mpz_init(gmpf);

	// first a bit of trial division.
	int k = 0;
	int numout = 0;
	while ((mpz_cmp_ui(in, 1) > 0) && (primes[k] < 10000) && (k < nump))
	{
		uint64_t q = primes[k];
		uint64_t r = mpz_tdiv_u64(in, q);

		if (r != 0)
		{
			k++;
		}
		else
		{
			mpz_tdiv_q_u64(in, in, q);
			mpz_init(out[numout]);
			mpz_set_64(out[numout], q);
			numout++;
		}
	}

	// survived TD, proceed to ECM
	// this is the lasieve5 cofactorization strategy, modified
	// to handle an arbitrary number of small factors.
	while (mpz_cmp_ui(in, 1) > 0)
	{
		if (mpz_probab_prime_p(in, 1) > 0)
		{
			// prime residue
			mpz_init(out[numout]);
			mpz_set(out[numout], in);
			numout++;
			break;
		}

		if (mpz_sizeinbase(in, 2) <= 64) {
			uint64_t n64 = mpz_get_u64(in);
			uint64_t f = getfactor_uecm_edw(n64, 1, prng);
			if (f > 1)
			{
				mpz_init(out[numout]);
				mpz_set_u64(out[numout], f);
				numout++;
				mpz_tdiv_q_u64(in, in, f);
				continue;
			}
			else
			{
				mpz_t* kf;
				int nf, i;
				nf = kmpqs_factor(in, 1000, &kf);
				if (nf < 2)
				{
					gmp_printf("failed to find factor of %Zd\n", in);
					break;
				}
				for (i = 0; i < nf; i++)
				{
					mpz_init(out[numout]);
					mpz_set(out[numout], kf[i]);
					numout++;
				}
				mpz_set_ui(in, 1);
			}
		}
		else
		{
			// > 64 bits: ECM for a small factor first, then kmpqs
			// (lasieve's MPQS) for whatever is left.
			mpz_t* kf;
			int nf, i;

			if ((getfactor_tecm_edw(in, gmpf, (int)(mpz_sizeinbase(in, 2) / 3 - 2), prng) > 0) &&
				(mpz_cmp_ui(gmpf, 1) > 0) && (mpz_cmp(gmpf, in) < 0) &&
				mpz_divisible_p(in, gmpf) && (mpz_probab_prime_p(gmpf, 1) > 0))
			{
				mpz_init(out[numout]);
				mpz_set(out[numout], gmpf);
				numout++;
				mpz_tdiv_q(in, in, gmpf);
				continue;
			}

			nf = kmpqs_factor(in, 1000, &kf);
			if (nf < 2)
			{
				gmp_printf("failed to find factor of %Zd\n", in);
				break;
			}
			for (i = 0; i < nf; i++)
			{
				mpz_init(out[numout]);
				mpz_set(out[numout], kf[i]);
				numout++;
			}
			mpz_set_ui(in, 1);
		}
	}

	mpz_clear(gmpf);
	return numout;
}

int factor64(uint64_t in, uint64_t* out,
	uint64_t* primes, uint64_t nump, uint64_t* prng)
{
	// factor input 'in', which is assumed to be <= 64 bits in size.
	// avoid the overhead associated with the main factor() routine.
	// utilize an input list of primes for trial division.
	// also accept a 64-bit PRNG seed for LCG-RNG
	// first a bit of trial division.
	int k = 0;
	int numout = 0;
	while ((in > 1) && (primes[k] < 10000) && (k < nump))
	{
		uint64_t q = primes[k];
		uint64_t r = in %q;

		if (r != 0)
		{
			k++;
		}
		else
		{
			in /= q;
			out[numout++] = q;
		}
	}

	while (in > 1)
	{
		if (prp_uecm(in))
		{
			// prime residue
			out[numout++] = in;
			break;
		}

		uint64_t f = getfactor_uecm_edw(in, 1, prng);
		if (f > 1)
		{
			if (prp_uecm(f) == 0)
			{
				// found a composite factor.  try P-1 and rho on the factor.
				uint64_t f1 = getfactor_upm1(f, 33);
				if (f1 > 1) {
					if (prp_uecm(f1) == 1)
					{
						out[numout++] = f1;
						in /= f1;
						if (prp_uecm(f / f1) == 1)
						{
							out[numout++] = f / f1;
							in /= (f / f1);
						}
						continue;
					}
				}
				f1 = getfactor_upm1(f, 100);
				if (f1 > 1) {
					if (prp_uecm(f1) == 1)
					{
						out[numout++] = f1;
						in /= f1;
						if (prp_uecm(f / f1) == 1)
						{
							out[numout++] = f / f1;
							in /= (f / f1);
						}
						continue;
					}
				}
				f1 = getfactor_upm1(f, 333);
				if (f1 > 1) {
					if (prp_uecm(f1) == 1)
					{
						out[numout++] = f1;
						in /= f1;
						if (prp_uecm(f / f1) == 1)
						{
							out[numout++] = f / f1;
							in /= (f / f1);
						}
						continue;
					}
				}
				int imax = 64;
				for (; imax < 8192; imax *= 2)
				{
					f1 = spbrent64(f, imax);
					if (f1 > 1) {
						if (prp_uecm(f1) == 1)
						{
							out[numout++] = f1;
							in /= f1;
							if (prp_uecm(f / f1) == 1)
							{
								out[numout++] = f / f1;
								in /= (f / f1);
							}
							break;
						}
					}
				}
			}
			else
			{
				out[numout++] = f;
				in /= f;
			}
		}
		else
		{
			// uecm failed. try PM1, rho, then MPQS.
			f = getfactor_upm1(in, 33);
			if (f > 1) {
				if (prp_uecm(f) == 1)
				{
					out[numout++] = f;
					in /= f;
					continue;
				}
			}
			f = getfactor_upm1(in, 100);
			if (f > 1) {
				if (prp_uecm(f) == 1)
				{
					out[numout++] = f;
					in /= f;
					continue;
				}
			}
			f = getfactor_upm1(in, 333);
			if (f > 1) {
				if (prp_uecm(f) == 1)
				{
					out[numout++] = f;
					in /= f;
					continue;
				}
			}
			int imax = 64;
			for (; imax < 8192; imax *= 2)
			{
				f = spbrent64(in, imax);
				if (f > 1) {
					if (prp_uecm(f) == 1)
					{
						out[numout++] = f;
						in /= f;
						break;
					}
				}
			}

			break;
		}
	}

	return numout;
}
#endif

void write_factor_json(fact_obj_t* fobj, factor_work_t *fwork,
	struct timeval *start, struct timeval *stop)
{
	FILE* fid = fopen(fobj->factor_json_name, "a");
	yfactor_list_t* flist = fobj->factors;
	int i;
	int j;
	int nump = 0;
	int numprp = 0;
	int numc = 0;
	int printedp = 0;
	int printedprp = 0;
	int printedc = 0;
	char lf = '\n';

	if (fobj->autofact_obj.json_pretty)
		lf = '\n';
	else
		lf = ' ';

	if (fid != NULL)
	{
		fprintf(fid, "{%c", lf);
		fprintf(fid, "\t\"input-expression\":\"%s\",%c", fobj->input_str, lf);
		gmp_fprintf(fid, "\t\"input-decimal\":\"%Zd\",%c", fobj->input_N, lf);

		if (fobj->argc > 1)
		{
			fprintf(fid, "\t\"input-argument-string\":\"");
			for (i = 1; i < fobj->argc; i++)
			{
				if (i == (fobj->argc - 1))
					fprintf(fid, "%s", fobj->argv[i]);
				else
					fprintf(fid, "%s ", fobj->argv[i]);
			}
			fprintf(fid, "\",%c", lf);
		}

		for (i = 0; i < flist->num_factors; i++)
		{
			if (flist->factors[i].type == PRIME)
				nump++;
		}
		for (i = 0; i < flist->num_factors; i++)
		{
			if (flist->factors[i].type == PRP)
				numprp++;
		}
		for (i = 0; i < flist->num_factors; i++)
		{
			if (flist->factors[i].type == COMPOSITE)
				numc++;
		}

		if (nump > 0)
		{
			int* printed = (int*)xmalloc((size_t)flist->num_factors * sizeof(int));
			for (i = 0; i < flist->num_factors; i++)
			{
				printed[i] = 0;
			}

			fprintf(fid, "\t\"factors-prime\":[");
			for (i = 0; i < flist->num_factors; i++)
			{
				// if already printed, move on
				if (printed[i])
					continue;

				int k;
				if (flist->factors[i].type == PRIME)
				{
					// if there is a smaller number than this one, print it first (sorts prime factors)
					k = i;
					for (j = i+1; j < flist->num_factors; j++)
					{
						if ((mpz_cmp(flist->factors[j].factor, flist->factors[i].factor) < 0) &&
							(printed[j] == 0))
						{
							k = j;		// set next index to print
							i = i - 1;	// consider this number again on the next iteration
							break;
						}
					}

					// don't redo APR-CL calculations already performed by add_to_factor_list
					for (j = 0; j < flist->factors[k].count - 1; j++)
					{
						gmp_fprintf(fid, "\"%Zd\",", flist->factors[k].factor);
					}

					if (printedp == (nump - 1))
					{
						gmp_fprintf(fid, "\"%Zd\"],%c", flist->factors[k].factor, lf);
					}
					else
					{
						gmp_fprintf(fid, "\"%Zd\",", flist->factors[k].factor);
					}
					printedp++;
					printed[k] = 1;
				}
			}
			free(printed);
		}

		if (numprp > 0)
		{
			fprintf(fid, "\t\"factors-prp\":[");
			for (i = 0; i < flist->num_factors; i++)
			{
				if (flist->factors[i].type == PRP)
				{
					for (j = 0; j < flist->factors[i].count - 1; j++)
					{
						gmp_fprintf(fid, "\"%Zd\",", flist->factors[i].factor);
					}
					if (printedprp == (numprp - 1))
					{
						gmp_fprintf(fid, "\"%Zd\"],%c", flist->factors[i].factor, lf);
					}
					else
					{
						gmp_fprintf(fid, "\"%Zd\",", flist->factors[i].factor);
					}
					printedprp++;
				}
			}
		}

		if (numc > 0)
		{
			fprintf(fid, "\t\"factors-composite\":[");
			for (i = 0; i < flist->num_factors; i++)
			{
				if (flist->factors[i].type == COMPOSITE)
				{
					for (j = 0; j < flist->factors[i].count - 1; j++)
					{
						gmp_fprintf(fid, "\"%Zd\",", flist->factors[i].factor);
					}
					if (printedc == (numc - 1))
					{
						gmp_fprintf(fid, "\"%Zd\"],%c", flist->factors[i].factor, lf);
					}
					else
					{
						gmp_fprintf(fid, "\"%Zd\",", flist->factors[i].factor);
					}
					printedc++;
				}
			}
		}

		if (fwork->pm1_lvl1_curves > 0)
		{
			fprintf(fid, "\t\"pm1-curves\" : {\"150000\":%d", fwork->pm1_lvl1_curves);
		}
		if (fwork->pm1_lvl2_curves > 0)
		{
			fprintf(fid, ",\"3750000\":%d", fwork->pm1_lvl2_curves);
		}
		if (fwork->pm1_lvl3_curves > 0)
		{
			fprintf(fid, ",\"15000000\":%d", fwork->pm1_lvl3_curves);
		}
		if (fwork->pm1_lvl1_curves > 0) fprintf(fid, "},%c", lf);

		if (fwork->pp1_lvl1_curves > 0)
		{
			fprintf(fid, "\t\"pp1-curves\" : {\"25000\":%d", fwork->pp1_lvl1_curves);
		}
		if (fwork->pp1_lvl2_curves > 0)
		{
			fprintf(fid, ",\"750000\":%d", fwork->pp1_lvl2_curves);
		}
		if (fwork->pp1_lvl3_curves > 0)
		{
			fprintf(fid, ",\"2500000\":%d", fwork->pp1_lvl3_curves);
		}
		if (fwork->pp1_lvl1_curves > 0) fprintf(fid, "},%c", lf);


		if (fobj->ecm_obj.tlevels[0] > 0.01)
		{
			fprintf(fid, "\t\"ecm-curves\" : {");

			for (i = 0; i < fobj->ecm_obj.num_records-1; i++)
			{
				fprintf(fid, "\"%"PRIu64"\":%d,", 
					fobj->ecm_obj.curve_b1_rec[i], fobj->ecm_obj.num_rec[i]);
			}
			if (fobj->ecm_obj.num_records > 0)
			{
				fprintf(fid, "\"%"PRIu64"\":%d",
					fobj->ecm_obj.curve_b1_rec[i], fobj->ecm_obj.num_rec[i]);
			}

			fprintf(fid, "},%c", lf);

			fprintf(fid, "\t\"ecm-levels\" : {");

			int level = 15;
			for (i = 0; i < NUM_ECM_LEVELS - 1; i++)
			{
				if ((fobj->ecm_obj.tlevels[i] > 0.01) && (fobj->ecm_obj.tlevels[i + 1] > 0.01))
				{
					fprintf(fid, "\"t%d\":%1.2f,", level, fobj->ecm_obj.tlevels[i]);
				}
				else if (fobj->ecm_obj.tlevels[i] > 0.01)
				{
					fprintf(fid, "\"t%d\":%1.2f},%c", level, fobj->ecm_obj.tlevels[i], lf);
					break;
				}
				level += 5;
			}

			if (fobj->ecm_obj.total_work > 0.0)
			{
				fprintf(fid, "\t\"ecm-sum\":%1.2f,%c", fobj->ecm_obj.total_work, lf);
			}
		}

		fprintf(fid, "\t\"runtime\" : {\"total\":%1.4f", fobj->autofact_obj.ttime);
		if (fobj->ecm_obj.ttime > 0.00001) fprintf(fid, ", \"ecm\":%1.4f", fobj->ecm_obj.ttime);
		if (fobj->pm1_obj.ttime > 0.00001) fprintf(fid, ", \"pm1\":%1.4f", fobj->pm1_obj.ttime);
		if (fobj->pp1_obj.ttime > 0.00001) fprintf(fid, ", \"pp1\":%1.4f", fobj->pp1_obj.ttime);
		if (fobj->qs_obj.total_time > 0.00001) fprintf(fid, ", \"siqs\":%1.4f", fobj->qs_obj.total_time);
		if (fobj->nfs_obj.ttime > 0.00001) fprintf(fid, ", \"nfs-total\":%1.4f", fobj->nfs_obj.ttime);
		if (fobj->nfs_obj.poly_time > 0.00001) fprintf(fid, ", \"nfs-poly\":%1.4f", fobj->nfs_obj.poly_time);
		if (fobj->nfs_obj.sieve_time > 0.00001) fprintf(fid, ", \"nfs-sieve\":%1.4f", fobj->nfs_obj.sieve_time);
		if (fobj->nfs_obj.filter_time > 0.00001) fprintf(fid, ", \"nfs-filter\":%1.4f", fobj->nfs_obj.filter_time);
		if (fobj->nfs_obj.la_time > 0.00001) fprintf(fid, ", \"nfs-la\":%1.4f", fobj->nfs_obj.la_time);
		if (fobj->nfs_obj.sqrt_time > 0.00001) fprintf(fid, ", \"nfs-sqrt\":%1.4f", fobj->nfs_obj.sqrt_time);
		//if (fobj->nfs_obj.poly_time > 0.0) fprintf(fid, ", \"nfs-poly-score\":%1.4f", fobj->nfs_obj.sqrt_time);
		fprintf(fid, "},%c", lf);

		char buffer[30];
		time_t curtime;

		curtime = start->tv_sec;
		strftime(buffer, 30, "%Y-%m-%d  %T", localtime(&curtime));
		fprintf(fid, "\t\"time-start\" : \"%s\",%c", buffer, lf);
		curtime = stop->tv_sec;
		strftime(buffer, 30, "%Y-%m-%d  %T", localtime(&curtime));
		fprintf(fid, "\t\"time-end\" : \"%s\",%c", buffer, lf);


		fprintf(fid, "\t\"info\":{");

#if defined(_MSC_VER) && defined(__clang_version__)
		fprintf(fid, "\"compiler\":\"MSVC %d, %s\",", _MSC_VER, __clang_version__);
#elif defined(_MSC_VER)
		fprintf(fid, "\"compiler\":\"MSVC %d\",", _MSC_VER);
#elif defined (__INTEL_COMPILER)
		fprintf(fid, "\"compiler\":\"INTEL %d\",", __INTEL_COMPILER);
#elif defined(__clang_version__)
		fprintf(fid, "\"compiler\":\"%s\",", __clang_version__);
#elif defined (__GNUC__)
		fprintf(fid, "\"compiler\":\"GNUC %d\",", __GNUC__);
#endif

#ifdef _MSC_MPIR_VERSION
#ifdef ECM_VERSION
		fprintf(fid, "\"ECM-version\":\"%s\",\"MPIR-version\":\"%s\",", ECM_VERSION,
			_MSC_MPIR_VERSION);
#elif defined(VERSION)

		fprintf(fid, "\"ECM-version\":\"%s\",\"MPIR-version\":\"%s\",", VERSION,
			_MSC_MPIR_VERSION);
#endif
#else
#ifdef ECM_VERSION
		fprintf(fid, "\"ECM-version\":\"%s\",\"GMP-version\":\"%d.%d.%d\",", ECM_VERSION,
			__GNU_MP_VERSION, __GNU_MP_VERSION_MINOR, __GNU_MP_VERSION_PATCHLEVEL);
#endif

#endif
		fprintf(fid, "\"yafu-version\":\"%s\"}%c}\n", YAFU_VERSION_STRING, lf);

		fclose(fid);
	}
	else
	{
		printf("could not open %s to append\n", fobj->factor_json_name);
		exit(1);
	}

	return;
}
