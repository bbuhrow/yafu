/*----------------------------------------------------------------------
This source distribution is placed in the public domain by its author,
Ben Buhrow. You may use it for any purpose, free of charge,
without having to notify anyone. I disclaim any responsibility for any
errors.

Optionally, please be nice and tell me if you find this source to be
useful. Again optionally, if you add to the functionality present here
please consider making those additions public too, so that others may 
benefit from your work.	

       				   --bbuhrow@gmail.com 12/6/2012
----------------------------------------------------------------------*/

#include <inttypes.h>
#include <stdio.h>
#include <gmp.h>
#include "nfs_impl.h"
#include "threadpool.h"
#include "factor.h"
#include <math.h>

#ifdef __MINGW32__
#include <sys/time.h>
#endif

#ifdef USE_NFS

static int snfs_totient(int n)
{
	int result = n, p;

	for (p = 2; p * p <= n; p++)
	{
		if ((n % p) == 0)
		{
			result -= result / p;
			do
			{
				n /= p;
			} while ((n % p) == 0);
		}
	}
	if (n > 1)
		result -= result / n;
	return result;
}

static int xyyxf_to_hcunningham(snfs_t* poly)
{
	int gcd, a, b, d, best_d = 0, best_phi = 0;
	mpz_t positive_base, negative_base;

	if ((poly->form_type != SNFS_XYYXF) ||
		(abs(poly->coeff1) != 1) || (abs(poly->coeff2) != 1) ||
		(poly->coeff1 == poly->coeff2))
		return 0;

	a = poly->exp1;
	b = poly->exp2;
	while (b != 0)
	{
		int r = a % b;
		a = b;
		b = r;
	}
	gcd = a;

	for (d = 2; d <= gcd; d++)
	{
		int phi;
		if ((gcd % d) != 0)
			continue;
		phi = snfs_totient(d);
		if ((phi >= 4) && (phi <= 12) && (phi > best_phi))
		{
			best_d = d;
			best_phi = phi;
		}
	}
	if (best_d == 0)
		return 0;

	mpz_init(positive_base);
	mpz_init(negative_base);
	if (poly->coeff1 > 0)
	{
		mpz_set(positive_base, poly->base1);
		mpz_pow_ui(positive_base, positive_base, (unsigned long)(poly->exp1 / best_d));
		mpz_set(negative_base, poly->base2);
		mpz_pow_ui(negative_base, negative_base, (unsigned long)(poly->exp2 / best_d));
	}
	else
	{
		mpz_set(positive_base, poly->base2);
		mpz_pow_ui(positive_base, positive_base, (unsigned long)(poly->exp2 / best_d));
		mpz_set(negative_base, poly->base1);
		mpz_pow_ui(negative_base, negative_base, (unsigned long)(poly->exp1 / best_d));
	}

	mpz_set(poly->base1, positive_base);
	mpz_set(poly->base2, negative_base);
	poly->exp1 = best_d;
	poly->exp2 = 0;
	poly->coeff1 = 1;
	poly->coeff2 = -1;
	poly->form_type = SNFS_H_CUNNINGHAM;

	mpz_clear(positive_base);
	mpz_clear(negative_base);
	return 1;
}


/* parameters */
typedef struct {
	double digits;
	double stage1_norm;
	double stage2_norm;
	double final_norm;
	uint32_t deadline;
} poly_params_t;

UNUSED_VAR static const poly_deadline_t time_limits[] = {
	//  bits, seconds
		{248, 15},		    // 74 digits 1
		{264, 30},		    // 80 digits 2
		{304, 60},		    // 92 digits 6
		{320, 3 * 60},		// 97 digits 15
		{348, 9 * 60},		// 105 digits 30
		{365, 1 * 3600},	// 110 digits
		{383, 2 * 3600},	// 116 digits
		{399, 4 * 3600},	// 120 digits
		{416, 8 * 3600},	// 126 digits
		{433, 16 * 3600},	// 131 digits
		{449, 32 * 3600},	// 135 digits
		{466, 64 * 3600},	// 140 digits
		{482, 100 * 3600},	// 146 digits
		{498, 200 * 3600},	// 150 digits
		{514, 300 * 3600},	// 155 digits
};

// until we can integrate the codebases its easier to just 
// copy this from poly_params.c
static const int num_params_deg4 = 11;
static const poly_params_t params_deg4[] = {

	{ 80, 3.00E+013, 2.00E+013, 1.00E-007,  1 * 60},
	{ 85, 3.00E+014, 4.00E+013, 6.50E-008,  1 * 60},
	{ 90, 2.50E+015, 5.00E+014, 3.80E-008,  3 * 60},
	{ 92, 9.96E+015, 4.87E+013, 2.80E-008,  4 * 60},
	{ 95, 2.92E+016, 1.75E+014, 1.85E-008,  6 * 60},
	{100, 1.52E+017, 1.13E+015, 8.75E-009, 12 * 60},
	{105, 8.97E+017, 7.44E+015, 4.40E-009, 23 * 60},
	{110, 6.60E+018, 3.00E+016, 1.40E-009, 45 * 60},
	{115, 1.00E+019, 1.00E+017, 4.09E-010, 90 * 60},
	{120, 3.00E+020, 5.00E+017, 2.14E-010, 180 * 60},
	{125, 1.00E+022, 1.00E+099, 1.12E-010, 8 * 3600},
};

static const int num_params_deg5 = 24;
static const poly_params_t params_deg5[] = {

	{100, 9.89E+015, 4.00E+012, 2.95E-009,   12 * 60},
	{105, 4.60E+016, 1.56E+013, 1.60E-009,   23 * 60},
	{110, 2.63E+017, 9.80E+013, 8.76E-010,   45 * 60},
	{115, 1.50E+018, 5.37E+014, 4.87E-010,   90 * 60},
	{120, 8.75E+018, 2.96E+015, 2.61E-010,  180 * 60},
	{125, 4.99E+019, 1.57E+016, 1.32E-010,  360 * 60},
	{130, 2.62E+020, 8.24E+016, 6.57E-011,  720 * 60},
	{135, 1.04E+021, 3.90E+017, 3.59E-011, 1320 * 60},
	{140, 4.43E+021, 2.02E+018, 1.75E-011, 2520 * 60},
	{145, 1.77E+022, 1.03E+019, 8.70E-012, 4900 * 60},
	{150, 7.09E+022, 5.25E+019, 4.35E-012, 9000 * 60},
	{159, 2.00E+024, 2.00E+022, 1.00E-012, 300 * 3600},
	{165, 8.00E+024, 2.00E+023, 5.00E-013, 300 * 3600},
	{170, 5.00E+025, 1.58E+024, 1.50E-013, 300 * 3600},
	{175, 3.00E+026, 1.00E+025, 1.00E-013, 300 * 3600},
	{180, 1.80E+027, 5.36E+025, 7.00E-014, 300 * 3600},
	{185, 1.00E+028, 3.12E+026, 2.00E-014, 300 * 3600},
	{190, 6.00E+028, 1.82E+027, 4.00E-015, 300 * 3600},
	{197, 1.00E+030, 1.00E+029, 2.00E-015, 300 * 3600},
	{200, 3.10E+030, 1.10E+029, 1.50E-015, 300 * 3600},
	{205, 2.00E+031, 5.70E+029, 5.50E-016, 300 * 3600},
	{210, 1.00E+032, 3.00E+030, 1.90E-016, 300 * 3600},
	{215, 6.00E+032, 1.50E+031, 7.00E-017, 300 * 3600},
	{220, 2.40E+033, 7.70E+031, 3.00E-017, 300 * 3600},
};

static const int num_params_deg6 = 6;
static const poly_params_t params_deg6[] = {

	{200, 1.00E+026, 1.00E+025, 8.0e-018, 300 * 3600},
	{205, 1.00E+027, 1.00E+026, 6.0e-019, 300 * 3600},
	{230, 3.00E+029, 3.00E+029, 6.0e-019, 300 * 3600},
	{235, 1.50E+030, 8.00E+029, 6.0e-019, 300 * 3600},

	/* better than nothing (marginally) */

	{305, 1.00E+040, 1.00E+041, 0, 300 * 3600},
	{310, 1.00E+042, 1.00E+043, 0, 300 * 3600},
};

/*--------------------------------------------------------------------*/
static void get_default_params(double digits, poly_params_t* params,
	const poly_params_t* defaults,
	uint32_t num_default_entries) {

	uint32_t i;
	const poly_params_t* low, * high;
	double j, k, dist;
	double max_digits;

	/* if the input is too small (large), give up */

	if (digits < defaults[0].digits)
		return;

	max_digits = defaults[num_default_entries - 1].digits;
	if (digits >= max_digits)
		return;

	/* Otherwise the parameters to use are a weighted average
	   of the two table entries the input falls between */

	for (i = 0; i < num_default_entries - 1; i++) {
		if (digits < defaults[i + 1].digits)
			break;
	}

	low = &defaults[i];
	high = &defaults[i + 1];
	dist = high->digits - low->digits;
	j = digits - low->digits;
	k = high->digits - digits;

	/* use exponential interpolation */

	params->digits = digits;
	params->stage1_norm = exp((log(low->stage1_norm) * k +
		log(high->stage1_norm) * j) / dist);
	params->stage2_norm = exp((log(low->stage2_norm) * k +
		log(high->stage2_norm) * j) / dist);
	params->final_norm = exp((log(low->final_norm) * k +
		log(high->final_norm) * j) / dist);
	params->deadline = (uint32_t)exp((log(low->deadline) * k +
		log(high->deadline) * j) / dist);
}


#define NUM_TIME_LIMITS sizeof(time_limits)/sizeof(time_limits[0])

typedef struct
{
	mpz_t n;
	snfs_t** forms;
	int nforms;
	int cap;
	int normal_checked;
	int power_checked;
	snfs_t* power_form;
	int lindep_checked;
	mpz_t lindep_scan_n;
	mpz_t lindep_form_n;
	snfs_t** lindep_polys;
	int lindep_npolys;
} snfs_detect_cache_t;

static snfs_t* snfs_clone_form(const snfs_t* src)
{
	snfs_t* dst = (snfs_t*)malloc(sizeof(snfs_t));
	if (dst == NULL)
	{
		printf("out of memory\n");
		exit(-1);
	}
	snfs_init(dst);
	snfs_copy_poly((snfs_t*)src, dst);
	dst->valid = src->valid;
	dst->rank = src->rank;
	return dst;
}

static void snfs_lindep_cache_clear(snfs_detect_cache_t* cache)
{
	int i;

	if (cache->lindep_polys != NULL)
	{
		for (i = 0; i < cache->lindep_npolys; i++)
		{
			if (cache->lindep_polys[i] != NULL)
			{
				snfs_clear(cache->lindep_polys[i]);
				free(cache->lindep_polys[i]);
			}
		}
		free(cache->lindep_polys);
		cache->lindep_polys = NULL;
	}
	cache->lindep_npolys = 0;
	cache->lindep_checked = 0;
	mpz_set_ui(cache->lindep_scan_n, 0);
	mpz_set_ui(cache->lindep_form_n, 0);
}

void snfs_clear_detection_cache(fact_obj_t* fobj)
{
	snfs_detect_cache_t* cache;
	int i;

	if (fobj == NULL)
		return;
	cache = (snfs_detect_cache_t*)fobj->nfs_obj.snfs_detection_cache;
	if (cache == NULL)
		return;

	if (cache->forms != NULL)
	{
		for (i = 0; i < cache->nforms; i++)
		{
			if (cache->forms[i] != NULL)
			{
				snfs_clear(cache->forms[i]);
				free(cache->forms[i]);
			}
		}
		free(cache->forms);
	}
	if (cache->power_form != NULL)
	{
		snfs_clear(cache->power_form);
		free(cache->power_form);
	}
	snfs_lindep_cache_clear(cache);
	mpz_clear(cache->lindep_scan_n);
	mpz_clear(cache->lindep_form_n);
	mpz_clear(cache->n);
	free(cache);
	fobj->nfs_obj.snfs_detection_cache = NULL;
}

static snfs_detect_cache_t* snfs_get_detection_cache(fact_obj_t* fobj, mpz_t n)
{
	snfs_detect_cache_t* cache =
		(snfs_detect_cache_t*)fobj->nfs_obj.snfs_detection_cache;

	if ((cache != NULL) && (mpz_cmp(cache->n, n) == 0))
		return cache;

	snfs_clear_detection_cache(fobj);
	cache = (snfs_detect_cache_t*)calloc(1, sizeof(snfs_detect_cache_t));
	if (cache == NULL)
	{
		printf("out of memory\n");
		exit(-1);
	}
	mpz_init_set(cache->n, n);
	mpz_init(cache->lindep_scan_n);
	mpz_init(cache->lindep_form_n);
	fobj->nfs_obj.snfs_detection_cache = cache;
	return cache;
}

static int snfs_lindep_cache_matches(snfs_detect_cache_t* cache,
	mpz_t scan_n, mpz_t form_n)
{
	return (cache != NULL) && cache->lindep_checked &&
		(mpz_cmp(cache->lindep_scan_n, scan_n) == 0) &&
		(mpz_cmp(cache->lindep_form_n, form_n) == 0);
}

static int snfs_lindep_cache_has(fact_obj_t* fobj, mpz_t form_n)
{
	snfs_detect_cache_t* cache =
		(snfs_detect_cache_t*)fobj->nfs_obj.snfs_detection_cache;
	mpz_t scan_n;
	int hit;

	mpz_init(scan_n);
	if (fobj->autofact_obj.autofact_active)
		mpz_set(scan_n, fobj->input_N);
	else
		mpz_set(scan_n, form_n);
	hit = snfs_lindep_cache_matches(cache, scan_n, form_n);
	mpz_clear(scan_n);
	return hit;
}

int snfs_lindep_cache_lookup(fact_obj_t* fobj, mpz_t scan_n, mpz_t form_n,
	snfs_t** polys_out, int* npolys_out)
{
	snfs_detect_cache_t* cache =
		(snfs_detect_cache_t*)fobj->nfs_obj.snfs_detection_cache;
	snfs_t* copies;
	int i;

	*polys_out = NULL;
	*npolys_out = 0;
	if (!snfs_lindep_cache_matches(cache, scan_n, form_n))
		return 0;

	if (cache->lindep_npolys > 0)
	{
		copies = (snfs_t*)malloc((size_t)cache->lindep_npolys *
			sizeof(snfs_t));
		if (copies == NULL)
		{
			printf("out of memory\n");
			exit(-1);
		}
		for (i = 0; i < cache->lindep_npolys; i++)
		{
			snfs_init(&copies[i]);
			snfs_copy_poly(cache->lindep_polys[i], &copies[i]);
			copies[i].valid = cache->lindep_polys[i]->valid;
			copies[i].rank = cache->lindep_polys[i]->rank;
		}
		*polys_out = copies;
		*npolys_out = cache->lindep_npolys;
	}
	return 1;
}

void snfs_lindep_cache_store(fact_obj_t* fobj, mpz_t scan_n, mpz_t form_n,
	snfs_t* polys, int npolys)
{
	snfs_detect_cache_t* cache =
		(snfs_detect_cache_t*)fobj->nfs_obj.snfs_detection_cache;
	int i;

	if (cache == NULL)
		cache = snfs_get_detection_cache(fobj, scan_n);

	snfs_lindep_cache_clear(cache);
	mpz_set(cache->lindep_scan_n, scan_n);
	mpz_set(cache->lindep_form_n, form_n);
	if ((npolys <= 0) || (polys == NULL))
	{
		cache->lindep_checked = 1;
		return;
	}

	cache->lindep_polys = (snfs_t**)calloc((size_t)npolys,
		sizeof(snfs_t*));
	if (cache->lindep_polys == NULL)
	{
		printf("out of memory\n");
		exit(-1);
	}
	for (i = 0; i < npolys; i++)
		cache->lindep_polys[i] = snfs_clone_form(&polys[i]);
	cache->lindep_npolys = npolys;
	cache->lindep_checked = 1;
}

static void snfs_detect_normal_forms_cached(fact_obj_t* fobj, mpz_t n,
	snfs_detect_cache_t* cache);
static void snfs_detect_power_form_cached(fact_obj_t* fobj, mpz_t n,
	snfs_detect_cache_t* cache);

snfs_t * snfs_find_form(fact_obj_t *fobj, mpz_t n)
{
	snfs_t* poly = NULL;
	snfs_detect_cache_t* cache;
    struct timeval stopt;	// stop time of this job
    struct timeval startt;	// start time of this job
    double t_time;

    gettimeofday(&startt, NULL);

	cache = snfs_get_detection_cache(fobj, n);
	snfs_detect_normal_forms_cached(fobj, n, cache);

	if (cache->nforms > 0)
	{
		poly = snfs_clone_form(cache->forms[0]);
	}
	else
	{
		snfs_detect_power_form_cached(fobj, n, cache);
		if (cache->power_form != NULL)
			poly = snfs_clone_form(cache->power_form);
	}

    gettimeofday(&stopt, NULL);
    t_time = ytools_difftime(&startt, &stopt);
	if (fobj->VFLAG >= 0) printf("nfs: snfs form detection took %lf seconds\n", t_time);

	if (poly == NULL)
	{
		if (fobj->VFLAG >= 0) printf("nfs: no built-in special form found\n");
		return NULL;
	}

	poly->detected_form = 1;
	return poly;
}

typedef struct
{
	mpz_t gmp_n;
	mpz_t div_n;
	yfactor_list_t factors;
	int pref_degree;
	int alt_degree;
	int valid;
} snfs_fobj_state_t;

static void snfs_state_init(snfs_fobj_state_t* st)
{
	mpz_inits(st->gmp_n, st->div_n, NULL);
	memset(&st->factors, 0, sizeof(st->factors));
	st->pref_degree = 0;
	st->alt_degree = 0;
	st->valid = 0;
}

static void snfs_factor_list_clone(yfactor_list_t* dst, yfactor_list_t* src)
{
	int i;

	memset(dst, 0, sizeof(*dst));
	mpz_init_set(dst->N, src->N);
	dst->alloc_factors = (src->alloc_factors > src->num_factors) ?
		src->alloc_factors : src->num_factors;
	if (dst->alloc_factors < 1)
		dst->alloc_factors = 1;
	dst->num_factors = src->num_factors;
	dst->total_factors = src->total_factors;
	dst->aprcl_prove_cutoff = src->aprcl_prove_cutoff;
	dst->aprcl_display_cutoff = src->aprcl_display_cutoff;
	dst->factors = (yfactor_t*)xmalloc((size_t)dst->alloc_factors * sizeof(yfactor_t));
	for (i = 0; i < src->num_factors; i++)
	{
		mpz_init_set(dst->factors[i].factor, src->factors[i].factor);
		dst->factors[i].count = src->factors[i].count;
		dst->factors[i].type = src->factors[i].type;
		dst->factors[i].method = src->factors[i].method;
		dst->factors[i].curve_num = src->factors[i].curve_num;
		dst->factors[i].sigma = src->factors[i].sigma;
		dst->factors[i].tid = src->factors[i].tid;
		dst->factors[i].vid = src->factors[i].vid;
	}
	if ((src->factorization_str != NULL) && (src->str_alloc > 0))
	{
		dst->str_alloc = src->str_alloc;
		dst->factorization_str = (char*)xmalloc((size_t)src->str_alloc);
		memcpy(dst->factorization_str, src->factorization_str, (size_t)src->str_alloc);
	}
	else
	{
		dst->factorization_str = NULL;
		dst->str_alloc = 0;
	}
}

static void snfs_state_save(snfs_fobj_state_t* st, fact_obj_t* fobj)
{
	if (st->valid)
	{
		clear_factor_list(&st->factors);
		st->valid = 0;
	}
	mpz_set(st->gmp_n, fobj->nfs_obj.gmp_n);
	mpz_set(st->div_n, fobj->div_obj.gmp_n);
	snfs_factor_list_clone(&st->factors, fobj->factors);
	st->pref_degree = fobj->nfs_obj.pref_degree;
	st->alt_degree = fobj->nfs_obj.alt_degree;
	st->valid = 1;
}

static void snfs_state_restore(fact_obj_t* fobj, snfs_fobj_state_t* st)
{
	yfactor_list_t tmp;

	if (!st->valid)
		return;
	mpz_set(fobj->nfs_obj.gmp_n, st->gmp_n);
	mpz_set(fobj->div_obj.gmp_n, st->div_n);
	snfs_factor_list_clone(&tmp, &st->factors);
	clear_factor_list(fobj->factors);
	*fobj->factors = tmp;
	fobj->nfs_obj.pref_degree = st->pref_degree;
	fobj->nfs_obj.alt_degree = st->alt_degree;
}

static void snfs_state_clear(snfs_fobj_state_t* st)
{
	if (st->valid)
	{
		clear_factor_list(&st->factors);
		st->valid = 0;
	}
	mpz_clear(st->gmp_n);
	mpz_clear(st->div_n);
}

static void snfs_release_states(snfs_fobj_state_t* states, int nstates,
	snfs_fobj_state_t* initial, int have_initial)
{
	int i;
	if (states != NULL)
	{
		for (i = 0; i < nstates; i++)
			snfs_state_clear(&states[i]);
		free(states);
	}
	if (have_initial)
		snfs_state_clear(initial);
}

static int snfs_forms_equal(const snfs_t* a, const snfs_t* b)
{
	return (a->form_type == b->form_type) &&
		(a->exp1 == b->exp1) && (a->exp2 == b->exp2) &&
		(a->coeff1 == b->coeff1) && (a->coeff2 == b->coeff2) &&
		(a->cyclo_form == b->cyclo_form) && (a->LM == b->LM) &&
		(mpz_cmp(a->base1, b->base1) == 0) &&
		(mpz_cmp(a->base2, b->base2) == 0) &&
		(mpz_cmp(a->n, b->n) == 0);
}

static void snfs_add_forms_result(snfs_t*** forms, int* nforms, int* cap,
	snfs_t* f, int verbose)
{
	int i;
	if (f == NULL)
		return;
	if (f->form_type != SNFS_NONE)
	{
		for (i = 0; i < *nforms; i++)
		{
			if (snfs_forms_equal(f, (*forms)[i]))
			{
				snfs_clear(f);
				free(f);
				return;
			}
		}
		if (*nforms >= *cap)
		{
			int newcap = (*cap == 0) ? 8 : (*cap * 2);
			snfs_t** grown = (snfs_t**)realloc(*forms,
				(size_t)newcap * sizeof(snfs_t*));
			if (grown == NULL)
			{
				printf("out of memory\n");
				exit(-1);
			}
			*forms = grown;
			*cap = newcap;
		}
		(*forms)[(*nforms)++] = f;
		if (verbose > 2)
		{
			printf("nfs: collected special form type %d exponent %d\\n",
				(int)f->form_type, f->exp1);
		}
	}
	else
	{
		snfs_clear(f);
		free(f);
	}
}

static void snfs_detect_normal_forms_cached(fact_obj_t* fobj, mpz_t n,
	snfs_detect_cache_t* cache)
{
	snfs_t* f;

	if (cache->normal_checked)
		return;
	cache->normal_checked = 1;

	if (fobj->VFLAG >= 0) printf("nfs: searching for brent special forms...\n");
	f = (snfs_t*)malloc(sizeof(snfs_t));
	snfs_init(f);
	find_brent_form(n, f, fobj->VFLAG, fobj->flogname);
	snfs_add_forms_result(&cache->forms, &cache->nforms, &cache->cap, f, fobj->VFLAG);

	if (fobj->VFLAG >= 0) printf("nfs: searching for homogeneous cunningham special forms...\n");
	f = (snfs_t*)malloc(sizeof(snfs_t));
	snfs_init(f);
	find_hcunn_form(n, f, fobj->VFLAG, fobj->flogname);
	snfs_add_forms_result(&cache->forms, &cache->nforms, &cache->cap, f, fobj->VFLAG);

	if (fobj->VFLAG >= 0) printf("nfs: searching for XYYXF special forms...\n");
	f = (snfs_t*)malloc(sizeof(snfs_t));
	snfs_init(f);
	find_xyyxf_form(n, f, fobj->VFLAG, fobj->flogname);
	snfs_add_forms_result(&cache->forms, &cache->nforms, &cache->cap, f, fobj->VFLAG);

	if (fobj->VFLAG >= 0) printf("nfs: searching for direct special forms...\n");
	f = (snfs_t*)malloc(sizeof(snfs_t));
	snfs_init(f);
	find_direct_form(n, f, fobj->VFLAG, fobj->flogname);
	snfs_add_forms_result(&cache->forms, &cache->nforms, &cache->cap, f, fobj->VFLAG);

	if (fobj->VFLAG >= 0) printf("nfs: searching for lucas/fibonacci special forms...\n");
	f = (snfs_t*)malloc(sizeof(snfs_t));
	snfs_init(f);
	find_lucas_form(n, f, fobj->VFLAG, fobj->flogname);
	snfs_add_forms_result(&cache->forms, &cache->nforms, &cache->cap, f, fobj->VFLAG);
}

static void snfs_detect_power_form_cached(fact_obj_t* fobj, mpz_t n,
	snfs_detect_cache_t* cache)
{
	snfs_t* f;

	if (cache->power_checked)
		return;
	cache->power_checked = 1;

	if (fobj->VFLAG >= 0) printf("nfs: searching for brent perfect-power special forms...\n");
	f = (snfs_t*)malloc(sizeof(snfs_t));
	snfs_init(f);
	find_brent_power_form(n, f, fobj->VFLAG, fobj->flogname);
	if (f->form_type != SNFS_NONE)
		cache->power_form = f;
	else
	{
		snfs_clear(f);
		free(f);
	}
}

static int snfs_collect_forms(fact_obj_t* fobj, mpz_t n, snfs_t*** out_forms)
{
	snfs_detect_cache_t* cache;
	snfs_t** forms = NULL;
	int i;

	*out_forms = NULL;
	cache = snfs_get_detection_cache(fobj, n);
	snfs_detect_normal_forms_cached(fobj, n, cache);
	if (cache->nforms == 0)
		return 0;

	forms = (snfs_t**)malloc((size_t)cache->nforms * sizeof(snfs_t*));
	if (forms == NULL)
	{
		printf("out of memory\n");
		exit(-1);
	}
	for (i = 0; i < cache->nforms; i++)
		forms[i] = snfs_clone_form(cache->forms[i]);
	*out_forms = forms;
	return cache->nforms;
}

// Perfect-power residual detection is deliberately deferred until after the
// algebraic forms above have been processed: processing those forms triggers
// cyclotomic algebraic factorization and Aurifeuillian splitting first.
static int snfs_append_power_form(fact_obj_t* fobj, mpz_t n,
	snfs_t*** forms, int* nforms, int verbose)
{
	snfs_detect_cache_t* cache;
	snfs_t* f;
	snfs_t** grown;
	int i;

	(void)verbose;
	cache = snfs_get_detection_cache(fobj, n);
	snfs_detect_power_form_cached(fobj, n, cache);
	if (cache->power_form == NULL)
		return 0;

	f = snfs_clone_form(cache->power_form);
	for (i = 0; i < *nforms; i++)
	{
		if (snfs_forms_equal(f, (*forms)[i]))
		{
			snfs_clear(f);
			free(f);
			return 0;
		}
	}
	grown = (snfs_t**)realloc(*forms, (size_t)(*nforms + 1) * sizeof(snfs_t*));
	if (grown == NULL)
	{
		printf("out of memory\n");
		exit(-1);
	}
	*forms = grown;
	(*forms)[(*nforms)++] = f;
	return 1;
}

typedef struct
{
	mpz_t base;
	int alpha;
	int beta;
	int r;
	int nopts;
	int t_opt[2];
	mpz_t w_opt[2];
} binomial_atom_t;

static void binomial_atom_add(binomial_atom_t** atoms, int* natoms, int* cap,
	mpz_t base, int exp, int side)
{
	int i;
	binomial_atom_t* grown;

	if (exp <= 0)
		return;

	for (i = 0; i < *natoms; i++)
	{
		if (mpz_cmp((*atoms)[i].base, base) == 0)
		{
			if (side == 0)
				(*atoms)[i].alpha += exp;
			else
				(*atoms)[i].beta += exp;
			return;
		}
	}

	if (*natoms >= *cap)
	{
		int newcap = (*cap == 0) ? 8 : (*cap * 2);
		grown = (binomial_atom_t*)realloc(*atoms,
			(size_t)newcap * sizeof(binomial_atom_t));
		if (grown == NULL)
		{
			printf("out of memory\n");
			exit(-1);
		}
		*atoms = grown;
		*cap = newcap;
	}

	i = (*natoms)++;
	mpz_init_set((*atoms)[i].base, base);
	(*atoms)[i].alpha = (side == 0) ? exp : 0;
	(*atoms)[i].beta = (side == 1) ? exp : 0;
	(*atoms)[i].r = 0;
	(*atoms)[i].nopts = 1;
	(*atoms)[i].t_opt[0] = 0;
	(*atoms)[i].t_opt[1] = 0;
	mpz_init_set_ui((*atoms)[i].w_opt[0], 1);
	mpz_init_set_ui((*atoms)[i].w_opt[1], 1);
}

static void binomial_factor_remaining(mpz_t rem, int side, int mult,
	binomial_atom_t** atoms, int* natoms, int* cap)
{
	int k, maxk;
	mpz_t root;

	if (mpz_cmp_ui(rem, 1) <= 0)
		return;

	if (mpz_probab_prime_p(rem, 15))
	{
		binomial_atom_add(atoms, natoms, cap, rem, mult, side);
		return;
	}

	if (mpz_perfect_power_p(rem))
	{
		maxk = (int)mpz_sizeinbase(rem, 2);
		if (maxk > 128)
			maxk = 128;
		mpz_init(root);
		for (k = 2; k <= maxk; k++)
		{
			if (mpz_root(root, rem, (unsigned long)k))
			{
				binomial_factor_remaining(root, side, mult * k,
					atoms, natoms, cap);
				mpz_clear(root);
				return;
			}
		}
		mpz_clear(root);
	}

	binomial_atom_add(atoms, natoms, cap, rem, mult, side);
}

static void binomial_factor_mpz(fact_obj_t* fobj, mpz_t n, int side,
	binomial_atom_t** atoms, int* natoms, int* cap)
{
	uint64_t i;
	mpz_t rem, p;

	if (mpz_cmp_ui(n, 1) <= 0)
		return;

	mpz_init_set(rem, n);
	mpz_abs(rem, rem);
	mpz_init(p);

	for (i = 0; i < fobj->num_p; i++)
	{
		uint64_t pv = fobj->primes[i];
		int e = 0;

		if (pv > 1000000ULL)
			break;
		if (mpz_cmp_ui(rem, 1) <= 0)
			break;

		mpz_set_ui(p, (unsigned long)pv);
		while (mpz_divisible_p(rem, p))
		{
			mpz_divexact(rem, rem, p);
			e++;
		}
		if (e > 0)
			binomial_atom_add(atoms, natoms, cap, p, e, side);
	}

	if (mpz_cmp_ui(rem, 1) > 0)
		binomial_factor_remaining(rem, side, 1, atoms, natoms, cap);

	mpz_clear(p);
	mpz_clear(rem);
}

typedef struct
{
	int natoms;
	binomial_atom_t* atoms;
	int* order;
	char* choice;
	char* best_choice;
	mpz_t best_a;
	mpz_t best_b;
	mpz_t best_obj;
	int found;
} binomial_search_t;

static void binomial_search_dfs(binomial_search_t* s, int pos,
	mpz_t cur_a, mpz_t cur_b)
{
	int opt;
	int idx;

	if (pos >= s->natoms)
	{
		mpz_t obj;
		mpz_init(obj);
		mpz_mul(obj, cur_a, cur_a);
		mpz_addmul(obj, cur_b, cur_b);
		if (!s->found || (mpz_cmp(obj, s->best_obj) < 0))
		{
			s->found = 1;
			mpz_set(s->best_a, cur_a);
			mpz_set(s->best_b, cur_b);
			mpz_set(s->best_obj, obj);
			memcpy(s->best_choice, s->choice,
				(size_t)s->natoms * sizeof(char));
		}
		mpz_clear(obj);
		return;
	}

	idx = s->order[pos];
	for (opt = 0; opt < s->atoms[idx].nopts; opt++)
	{
		mpz_t next_a, next_b, obj;
		mpz_inits(next_a, next_b, obj, NULL);
		mpz_set(next_a, cur_a);
		mpz_set(next_b, cur_b);

		if (opt == 0)
			mpz_mul(next_a, next_a, s->atoms[idx].w_opt[0]);
		else
			mpz_mul(next_b, next_b, s->atoms[idx].w_opt[1]);

		mpz_mul(obj, next_a, next_a);
		mpz_addmul(obj, next_b, next_b);
		if (!s->found || (mpz_cmp(obj, s->best_obj) < 0))
		{
			s->choice[idx] = (char)opt;
			binomial_search_dfs(s, pos + 1, next_a, next_b);
		}
		mpz_clears(next_a, next_b, obj, NULL);
	}
}

void snfs_optimize_binomial_poly(fact_obj_t* fobj, snfs_t* poly)
{
	int d = (int)poly->poly->alg.degree;
	int i, natoms = 0, cap = 0;
	int opt, t;
	mpz_t a, b, common, a0, b0, c_num, c_den, inv, y, tmp;
	mpz_t g1, g0, gg, skew_num, skew_den;
	mpz_t old_obj;
	binomial_atom_t* atoms = NULL;
	binomial_search_t search;
	int* order = NULL;
	char* choice = NULL;
	char* best_choice = NULL;
	snfs_t cand;
	int sign_b;

	if ((d < 2) || (poly->poly->rat.degree != 1) ||
		(mpz_sgn(poly->poly->rat.coeff[1]) == 0))
		return;

	if ((mpz_sgn(poly->c[d]) == 0) || (mpz_sgn(poly->c[0]) == 0))
		return;
	for (i = 1; i < d; i++)
		if (mpz_sgn(poly->c[i]) != 0)
			return;

	if ((mpz_sgn(poly->poly->rat.coeff[1]) == 0) ||
		(mpz_sgn(poly->poly->rat.coeff[0]) == 0))
		return;

	mpz_inits(a, b, common, a0, b0, c_num, c_den, inv, y, tmp,
		g1, g0, gg, skew_num, skew_den, old_obj, NULL);

	mpz_set(a, poly->c[d]);
	mpz_set(b, poly->c[0]);
	sign_b = (mpz_sgn(a) < 0) ? -1 : 1;
	if (mpz_sgn(b) < 0)
		sign_b = -sign_b;
	mpz_abs(a, a);
	mpz_abs(b, b);

	mpz_gcd(common, a, b);
	mpz_divexact(a0, a, common);
	mpz_divexact(b0, b, common);

	binomial_factor_mpz(fobj, a0, 0, &atoms, &natoms, &cap);
	binomial_factor_mpz(fobj, b0, 1, &atoms, &natoms, &cap);

	for (i = 0; i < natoms; i++)
	{
		int diff = atoms[i].alpha - atoms[i].beta;
		int r = diff % d;
		if (r < 0)
			r += d;
		atoms[i].r = r;
		if (r == 0)
		{
			atoms[i].nopts = 1;
			atoms[i].t_opt[0] = (0 - atoms[i].alpha + atoms[i].beta) / d;
			atoms[i].t_opt[1] = atoms[i].t_opt[0];
			mpz_set_ui(atoms[i].w_opt[0], 1);
			mpz_set_ui(atoms[i].w_opt[1], 1);
		}
		else
		{
			atoms[i].nopts = 2;
			mpz_pow_ui(atoms[i].w_opt[0], atoms[i].base, (unsigned long)r);
			mpz_pow_ui(atoms[i].w_opt[1], atoms[i].base, (unsigned long)(d - r));
			atoms[i].t_opt[0] = (r - atoms[i].alpha + atoms[i].beta) / d;
			atoms[i].t_opt[1] = atoms[i].t_opt[0] - 1;
		}
	}

	order = (int*)malloc((size_t)(natoms > 0 ? natoms : 1) * sizeof(int));
	choice = (char*)calloc((size_t)(natoms > 0 ? natoms : 1), sizeof(char));
	best_choice = (char*)calloc((size_t)(natoms > 0 ? natoms : 1), sizeof(char));
	if ((order == NULL) || (choice == NULL) || (best_choice == NULL))
	{
		printf("out of memory\n");
		exit(-1);
	}
	for (i = 0; i < natoms; i++)
		order[i] = i;
	for (i = 0; i < natoms; i++)
	{
		int j, bestj = i;
		size_t bestbits = 0;
		for (j = i; j < natoms; j++)
		{
			size_t bits = mpz_sizeinbase(atoms[order[j]].w_opt[0], 2);
			size_t bits2 = mpz_sizeinbase(atoms[order[j]].w_opt[1], 2);
			if (bits2 > bits)
				bits = bits2;
			if ((j == i) || (bits > bestbits))
			{
				bestbits = bits;
				bestj = j;
			}
		}
		if (bestj != i)
		{
			int tmpidx = order[i];
			order[i] = order[bestj];
			order[bestj] = tmpidx;
		}
	}

	search.natoms = natoms;
	search.atoms = atoms;
	search.order = order;
	search.choice = choice;
	search.best_choice = best_choice;
	mpz_inits(search.best_a, search.best_b, search.best_obj, NULL);
	search.found = 0;

	mpz_set_ui(a, 1);
	mpz_set_ui(b, 1);
	binomial_search_dfs(&search, 0, a, b);

	mpz_set_ui(c_num, 1);
	mpz_set_ui(c_den, 1);
	for (i = 0; i < natoms; i++)
	{
		opt = (int)best_choice[i];
		t = atoms[i].t_opt[opt];
		if (t > 0)
		{
			mpz_pow_ui(tmp, atoms[i].base, (unsigned long)t);
			mpz_mul(c_num, c_num, tmp);
		}
		else if (t < 0)
		{
			mpz_pow_ui(tmp, atoms[i].base, (unsigned long)(-t));
			mpz_mul(c_den, c_den, tmp);
		}
	}

	// Can we take c = c_num/c_den modulo the input?
	mpz_gcd(gg, c_num, poly->n);
	if (mpz_cmp_ui(gg, 1) != 0)
		goto cleanup;

	mpz_invert(inv, c_num, poly->n);
	mpz_mul(y, poly->poly->m, c_den);
	mpz_mod(y, y, poly->n);
	mpz_mul(y, y, inv);
	mpz_mod(y, y, poly->n);

	mpz_mul(g1, poly->poly->rat.coeff[1], c_num);
	mpz_mul(g0, poly->poly->rat.coeff[0], c_den);
	mpz_gcd(gg, g1, g0);
	mpz_abs(gg, gg);
	if (mpz_cmp_ui(gg, 1) > 0)
	{
		mpz_divexact(g1, g1, gg);
		mpz_divexact(g0, g0, gg);
	}
	if (mpz_sgn(g1) < 0)
	{
		mpz_neg(g1, g1);
		mpz_neg(g0, g0);
	}

	mpz_mul(old_obj, poly->c[d], poly->c[d]);
	mpz_addmul(old_obj, poly->c[0], poly->c[0]);
	if (mpz_cmp(search.best_obj, old_obj) > 0)
		goto cleanup;

	snfs_init(&cand);
	snfs_copy_poly(poly, &cand);
	for (i = 0; i <= MAX_POLY_DEGREE; i++)
		mpz_set_ui(cand.c[i], 0);
	mpz_set(cand.c[d], search.best_a);
	mpz_set(cand.c[0], search.best_b);
	if (sign_b < 0)
		mpz_neg(cand.c[0], cand.c[0]);

	mpz_set(cand.poly->rat.coeff[1], g1);
	mpz_set(cand.poly->rat.coeff[0], g0);
	cand.poly->rat.degree = 1;
	mpz_set(cand.poly->m, y);
	mpz_set(skew_num, search.best_b);
	mpz_set(skew_den, search.best_a);
	cand.poly->skew = pow(fabs(mpz_get_d(skew_num)) /
		fabs(mpz_get_d(skew_den)), 1.0 / (double)d);

	check_poly(&cand, 999);
	if (cand.valid)
	{
		approx_norms(&cand);
		if (cand.valid)
		{
			snfs_copy_poly(&cand, poly);
			poly->valid = 1;
		}
	}
	snfs_clear(&cand);

cleanup:
	for (i = 0; i < natoms; i++)
	{
		mpz_clear(atoms[i].base);
		mpz_clear(atoms[i].w_opt[0]);
		mpz_clear(atoms[i].w_opt[1]);
	}
	free(atoms);
	free(order);
	free(choice);
	free(best_choice);
	mpz_clears(search.best_a, search.best_b, search.best_obj, NULL);
	mpz_clears(a, b, common, a0, b0, c_num, c_den, inv, y, tmp,
		g1, g0, gg, skew_num, skew_den, old_obj, NULL);
}

static snfs_t* snfs_generate_form_polys(fact_obj_t* fobj, snfs_t* form_in,
	int fibonacci_fallback, int* npolys_out, int* special_done, int* converted_out)
{
	snfs_t* poly;
	snfs_t* polys = NULL;
	int npoly = 0;
	int converted = 0;
	int i;

	*npolys_out = 0;
	*special_done = 0;
	*converted_out = 0;

	poly = (snfs_t*)malloc(sizeof(snfs_t));
	if (poly == NULL)
	{
		printf("out of memory\n");
		exit(-1);
	}
	snfs_init(poly);
	snfs_copy_poly(form_in, poly);

	if (!fibonacci_fallback)
	{
		xyyxf_to_cyclo_form(fobj, poly);
		converted = xyyxf_to_hcunningham(poly);

		// Homogeneous binomial forms carry two bases with the same exponent.
		// Remove a common factor so the rational polynomial is primitive.
		if ((poly->form_type == SNFS_H_CUNNINGHAM) &&
			(mpz_cmp_ui(poly->base2, 1) > 0))
		{
			mpz_t common;
			mpz_init(common);
			mpz_gcd(common, poly->base1, poly->base2);
			if (mpz_cmp_ui(common, 1) > 0)
			{
				mpz_divexact(poly->base1, poly->base1, common);
				mpz_divexact(poly->base2, poly->base2, common);
			}
			mpz_clear(common);
		}

		// todo: move this and subsequent dealing with primitive factors out of here.
		// if the user is calling snfs or nfs and we find primitive factors we should maybe
		// just report them and exit; ask them to restart with the primitive portion.
		// if the user is calling factor() then we are in a better position to remove factors
		// we find and continue down the best path.
		// AVX-ECM also uses this to help determine if it is better to do special reductions when possible.
		if (!poly->cyclo_form && remove_binomial_power_factors(fobj, poly, fobj->VFLAG))
		{
			// a sum/difference of powers split the input; check what is left
			if (nfs_check_special_case(fobj) == 1)
			{
				snfs_clear(poly);
				free(poly);
				*special_done = 1;
				return NULL;
			}
		}

		if (!poly->cyclo_form && (poly->form_type != SNFS_DIRECT) &&
			(poly->form_type != SNFS_XYYXF) &&
			(poly->coeff1 == 1) && (abs(poly->coeff2) == 1))
		{
			// see if there are algebraic factors we can remove from the input nfs_obj.gmp_n
			remove_algebraic_factors(fobj, poly, fobj->primes, fobj->num_p, fobj->VFLAG);

			// check if what we have left still qualifies as NFS
			if (nfs_check_special_case(fobj) == 1)
			{
				snfs_clear(poly);
				free(poly);
				*special_done = 1;
				return NULL;
			}
		}
	}

	// with the form detected and algebraic factors removed,
	// create a good polynomial.  start by making sure the input number
	// is the one with any previously found factors removed.
	mpz_gcd(poly->n, poly->n, fobj->nfs_obj.gmp_n);

	// the polynomial must be built for (and validated against) the number we
	// are actually factoring.  If the form's n and the input disagree, the
	// form detection went wrong somewhere; never hand a job with a different
	// n (or n = 1) to the siever.
	if (mpz_cmp(poly->n, fobj->nfs_obj.gmp_n) != 0)
	{
		if (fobj->VFLAG > 0)
		{
			gmp_printf("gen: warning: form cofactor %Zd differs from input, using input\n", poly->n);
		}
		mpz_set(poly->n, fobj->nfs_obj.gmp_n);
	}

	if (mpz_cmp_ui(poly->n, 1) <= 0)
	{
		snfs_clear(poly);
		free(poly);
		*special_done = 1;
		return NULL;
	}

	if (fibonacci_fallback || poly->form_type == SNFS_LUCAS)
	{
		polys = gen_lucas_poly(fobj, poly, &npoly);
	}
	else if (poly->form_type == SNFS_XYYXF)
	{
		polys = gen_xyyxf_poly(fobj, poly, &npoly);
	}
	else
	{
		polys = gen_brent_poly(fobj, poly, &npoly);
	}

	if (converted)
	{
		// The H-Cunningham difficulty heuristic assumes small bases.  A converted
		// XYYXF form can have a large second base, so keep its estimate at least
		// as large as the actual cofactor size.
		double input_digits = (double)gmp_base10(poly->n);
		for (i = 0; i < npoly; i++)
		{
			if (polys[i].difficulty < input_digits)
				polys[i].difficulty = input_digits;
		}
	}

	if (polys != NULL)
	{
		for (i = 0; i < npoly; i++)
			snfs_optimize_binomial_poly(fobj, &polys[i]);
	}

	snfs_clear(poly);
	free(poly);

	if ((npoly == 0) && (polys != NULL))
	{
		free(polys);
		polys = NULL;
	}

	*npolys_out = npoly;
	*converted_out = converted;
	return polys;
}

int snfs_choose_poly(fact_obj_t* fobj, nfs_job_t* job, snfs_t* polyin, int optimize_poly)
{
	snfs_t *poly = NULL, *polys = NULL;
	int i, npoly = 0, npoly_gen = 0, fibonacci_fallback = 0;
	FILE *f;
	nfs_job_t *jobs = NULL, *best;
	snfs_fobj_state_t* states = NULL;
	int nstates = 0;
	snfs_fobj_state_t initial_state;
	int have_initial_state = 0;
	snfs_t** forms = NULL;
	int nforms = 0;
	int power_done = 0;
	mpz_t detect_n;

	mpz_init(detect_n);
	snfs_state_init(&initial_state);

	if (polyin == NULL)
	{
		if (fobj->autofact_obj.autofact_active)
		{
			// if this is a factor() run, restore the original input.  More
			// forms are likely to be detected if small factors haven't been removed.
			mpz_set(detect_n, fobj->input_N);
		}
		else if (fobj->nfs_obj.snfs)
		{
			// this input has been user specified as SNFS
			mpz_set(detect_n, fobj->nfs_obj.snfs_fullinput);
		}
		else
		{
			mpz_set(detect_n, fobj->nfs_obj.gmp_n);
		}

		nforms = snfs_collect_forms(fobj, detect_n, &forms);
		if (nforms == 0)
		{
			snfs_append_power_form(fobj, detect_n, &forms, &nforms, fobj->VFLAG);
			power_done = 1;
		}

		if (nforms == 0)
		{
			if (fobj->nfs_obj.lindep_poly_search <= 0 ||
				(fobj->autofact_obj.autofact_active &&
				 fobj->autofact_obj.has_snfs_form != SNFS_LUCAS))
			{
				mpz_clear(detect_n);
				job->snfs = NULL;
				return 0;
			}

			// Try the general Fibonacci polynomial search only after all existing
			// special-form detectors have failed.
			poly = (snfs_t*)malloc(sizeof(snfs_t));
			if (poly == NULL)
			{
				mpz_clear(detect_n);
				job->snfs = NULL;
				return 0;
			}
			snfs_init(poly);
			poly->form_type = SNFS_LUCAS;
			poly->coeff1 = 1;
			poly->coeff2 = -1;
			mpz_set(poly->n, fobj->nfs_obj.gmp_n);
			fibonacci_fallback = 1;
			if ((fobj->VFLAG >= 0) &&
				!snfs_lindep_cache_has(fobj, fobj->nfs_obj.gmp_n))
				printf("nfs: trying Fibonacci LLL polynomial search\n");
		}
	}
	else if (polyin->detected_form)
	{
		// Re-run all available detectors so that polynomials from every form can
		// be generated and compared.
		mpz_set(detect_n, polyin->n);
		nforms = snfs_collect_forms(fobj, detect_n, &forms);
		if (nforms == 0)
		{
			snfs_append_power_form(fobj, detect_n, &forms, &nforms, fobj->VFLAG);
			power_done = 1;
		}
		if (nforms == 0)
		{
			poly = (snfs_t*)malloc(sizeof(snfs_t));
			snfs_init(poly);
			snfs_copy_poly(polyin, poly);
			fibonacci_fallback = 0;
		}
	}
	else
	{
		poly = (snfs_t*)malloc(sizeof(snfs_t));
		snfs_init(poly);
		snfs_copy_poly(polyin, poly);
		fibonacci_fallback = polyin->form_type == SNFS_LUCAS &&
			polyin->exp1 == 0 && polyin->coeff1 == 1 &&
			polyin->coeff2 == -1;
		if (fibonacci_fallback && fobj->nfs_obj.lindep_poly_search <= 0)
		{
			mpz_clear(detect_n);
			snfs_clear(poly);
			free(poly);
			job->snfs = NULL;
			return 0;
		}
	}

	if (nforms > 0)
	{
		int fi;
		if (fobj->VFLAG >= 0 && nforms > 1)
			printf("nfs: comparing %d special forms\n", nforms);

		snfs_state_save(&initial_state, fobj);
		have_initial_state = 1;
		nstates = nforms + 1; // one extra slot for the deferred perfect-power form
		states = (snfs_fobj_state_t*)calloc((size_t)nstates, sizeof(snfs_fobj_state_t));
		if (states == NULL)
		{
			printf("out of memory\n");
			exit(-1);
		}
		for (i = 0; i < nstates; i++)
			snfs_state_init(&states[i]);

		fi = 0;
		while (fi < nforms || !power_done)
		{
			if (!power_done && (fi >= nforms))
			{
				power_done = 1;
				snfs_append_power_form(fobj, detect_n, &forms, &nforms, fobj->VFLAG);
				if (fi >= nforms)
					break;
			}
			if (fi >= nforms)
				break;
			int special_done = 0, converted = 0, f_npoly = 0;
			snfs_t* f_polys;

			snfs_state_restore(fobj, &initial_state);
			f_polys = snfs_generate_form_polys(fobj, forms[fi], 0, &f_npoly,
				&special_done, &converted);
			snfs_state_save(&states[fi], fobj);

			if (special_done)
			{
				snfs_state_restore(fobj, &states[fi]);
				if (f_polys != NULL)
					free(f_polys);
				for (i = 0; i < nforms; i++)
				{
					if (forms[i] != NULL)
					{
						snfs_clear(forms[i]);
						free(forms[i]);
					}
				}
				free(forms);
				snfs_release_states(states, nstates, &initial_state, have_initial_state);
				mpz_clear(detect_n);
				job->snfs = NULL;
				return -2;
			}

			if ((f_npoly > 0) && (f_polys != NULL))
			{
				snfs_t* grown = (snfs_t*)realloc(polys,
					(size_t)(npoly + f_npoly) * sizeof(snfs_t));
				if (grown == NULL)
				{
					printf("out of memory\n");
					exit(-1);
				}
				polys = grown;
				for (i = 0; i < f_npoly; i++)
				{
					polys[npoly + i] = f_polys[i];
					polys[npoly + i].source_id = fi;
				}
				npoly += f_npoly;
				free(f_polys);
			}
			else if (f_polys != NULL)
			{
				free(f_polys);
			}
			fi++;
		}

		for (i = 0; i < nforms; i++)
		{
			if (forms[i] != NULL)
			{
				snfs_clear(forms[i]);
				free(forms[i]);
			}
		}
		free(forms);
		forms = NULL;
		nforms = 0;

		if (npoly == 0)
		{
			snfs_state_restore(fobj, &initial_state);
			snfs_release_states(states, nstates, &initial_state, have_initial_state);
			states = NULL;
			have_initial_state = 0;
			mpz_clear(detect_n);
			job->snfs = NULL;
			if (fobj->VFLAG >= 0)
				printf("nfs: no snfs polynomial with small coefficients found\n");
			return 0;
		}
	}
	else
	{
		int special_done = 0, converted = 0;
		polys = snfs_generate_form_polys(fobj, poly, fibonacci_fallback,
			&npoly, &special_done, &converted);
		if (special_done)
		{
			if (poly != NULL)
			{
				snfs_clear(poly);
				free(poly);
			}
			mpz_clear(detect_n);
			job->snfs = NULL;
			return -2;
		}
		if (poly != NULL)
		{
			snfs_clear(poly);
			free(poly);
			poly = NULL;
		}
		if (npoly == 0)
		{
			if (polys != NULL)
				free(polys);
			mpz_clear(detect_n);
			job->snfs = NULL;
			if (fobj->VFLAG >= 0)
				printf("nfs: no snfs polynomial with small coefficients found\n");
			return 0;
		}
	}
	poly = NULL;
	mpz_clear(detect_n);

	// everything generated is cleared at the end, whatever survives the
	// degree filter and the ranking.
	npoly_gen = npoly;

	// -degree / -mindegree / -maxdegree: drop polys of unwanted degree
	npoly = snfs_filter_degree(fobj, polys, npoly);

	if ((npoly == 0) && (npoly_gen > 0))
	{
		// polys were found, but none of an allowed degree
		for (i = 0; i < npoly_gen; i++)
		{
			snfs_clear(&polys[i]);
		}
		free(polys);
		polys = NULL;
	}

	if (npoly == 0)
	{
		job->snfs = NULL;
		if (poly != NULL)
		{
			snfs_clear(poly);
			free(poly);
		}
		if (have_initial_state)
			snfs_state_restore(fobj, &initial_state);
		snfs_release_states(states, nstates, &initial_state, have_initial_state);
		states = NULL;
		have_initial_state = 0;

		if (fobj->VFLAG >= 0)
		{
			printf("nfs: no snfs polynomial with small coefficients found\n");
		}
		
		// unable to construct a snfs poly.
		return 0;
	}
    else if (npoly == 1)
    {
		if (fobj->VFLAG >= 0)
		{
			printf("nfs: found %d polynomial\n", npoly);
		}
    }
    else if (npoly > 1)
    {
		if (fobj->VFLAG >= 0)
		{
			printf("nfs: found %d polynomials, selecting best\n", npoly);
		}
    }

	// we've now measured the difficulty for poly's of all common degrees possibly formed
	// in several different ways.  now we have a decision to make based largely on difficulty and 
	// degree.  We want to pick low difficulty, but only if the degree allows the norms on 
	// both sides to be approximately equal.  Sometimes multiple degrees satisfy this requirement
	// approximately equally in which case only test-sieving can really resolve the difference.
	snfs_scale_difficulty(polys, npoly, fobj->VFLAG);
    if (npoly > 1)
    {
        npoly = snfs_rank_polys(fobj, polys, npoly);
    }

	if (states != NULL)
	{
		snfs_state_restore(fobj, &states[polys[0].source_id]);
	}

	if (!optimize_poly)
	{
		// autofactor sometimes just wants to know if this could be an snfs job,
		// i.e., we don't need to fully optimize and output the best poly.
		if (fobj->VFLAG >= 0)
		{
			printf("nfs: best MurphyE is %1.4e\n", polys[0].poly->murphy);
		}

		job->snfs = (snfs_t*)malloc(sizeof(snfs_t));
		snfs_init(job->snfs);
		snfs_copy_poly(&polys[0], job->snfs);

		for (i = 0; i < npoly_gen; i++)
		{
			snfs_clear(&polys[i]);
		}
		if (poly != NULL)
		{
			snfs_clear(poly);
			free(poly);
		}
		free(polys);
		snfs_release_states(states, nstates, &initial_state, have_initial_state);
		states = NULL;
		have_initial_state = 0;

		return 1;
	}

	// print the best polys
	if (fobj->VFLAG > 0 && npoly > 1)
	{		
		int np = npoly;		// the polys kept by snfs_rank_polys (-keeppoly)

        if (fobj->LOGFLAG)
        {
            f = fopen(fobj->flogname, "a");
        }
        else
        {
            f = NULL;
        }
		
		printf("\ngen: ========================================================\n"
			"gen: best %d polynomials:\n"
			"gen: ========================================================\n\n", np);
		
		if (f != NULL) logprint(f, "gen: best %d polynomials:\n", np);

		for (i=0; i<np; i++)
		{
			print_snfs(&polys[i], stdout);
			if (f != NULL) print_snfs(&polys[i], f);
		}

		if (f != NULL) fclose(f);
	}

	// initialize job structures to pass into test sieving.  test sieving may modify parameters
	// of the job to optimize rels/q.
	jobs = (nfs_job_t*)malloc((size_t)npoly * sizeof(nfs_job_t));
	if( !jobs )
	{
		printf("out of memory\n");
		exit(-1);
	}
	memset(jobs, 0, (size_t)npoly * sizeof(nfs_job_t));
	
	// assign initial parameters
	for (i=0; i<npoly; i++)
	{
		jobs[i].poly = polys[i].poly;
		jobs[i].snfs = &polys[i];

		get_ggnfs_params(fobj, &jobs[i]);
		// so that any parameter optimization applied in skew_snfs_params
		// will actually update min_rels.  Thanks MarkW!
		jobs[i].min_rels = 0;		
		skew_snfs_params(fobj, &jobs[i]);

		nfs_set_min_rels(&jobs[i]);

		// command line switch override
		if (fobj->nfs_obj.minrels > 0)
		{
			if (fobj->VFLAG > 0)
			{
				logprint_oc(fobj->flogname, "a",
					"nfs: overriding default min_rels = %u with user supplied min_rels = %u\n",
					jobs[i].min_rels, fobj->nfs_obj.minrels);
				printf("nfs: overriding default min_rels = %u with user supplied min_rels = %u\n",
					jobs[i].min_rels, fobj->nfs_obj.minrels);
			}
			jobs[i].min_rels = fobj->nfs_obj.minrels;
		}

		// command line switch override
		if (fobj->nfs_obj.startq > 0)
		{
			// user specified startq, either by itself or as part of
			// a custom range.  override the table start-q
			if (fobj->VFLAG > 0)
			{
				logprint_oc(fobj->flogname, "a",
					"nfs: overriding default startq = %u with user supplied startq = %u\n",
					jobs[i].startq, fobj->nfs_obj.startq);
				printf("nfs: overriding default startq = %u with user supplied startq = %u\n",
					jobs[i].startq, fobj->nfs_obj.startq);
			}
			jobs[i].startq = fobj->nfs_obj.startq;
		}

		// use fill_job_file to select the side
		fill_job_file(fobj, &jobs[i], PARAM_FLAG_INFO1);
	}

    //printf("gnfs size = %d, size n + 3 = %d, snfs = %d\n", est_gnfs_size(&jobs[0]),
    //    (mpz_sizeinbase(fobj->nfs_obj.gmp_n, 10) + 3), fobj->nfs_obj.snfs);

	if ((est_gnfs_size(&jobs[0]) > (mpz_sizeinbase(fobj->nfs_obj.gmp_n, 10) + 3)))
	{
        if (fobj->nfs_obj.snfs)
        {
            // the input is probably faster by gnfs, and the user hasn't specifically chosen
            // snfs, so don't trial sieve and return the gnfs preference
            printf("gen: WARNING: input probably faster by gnfs but proceeding with snfs-specified job\n");
        }
        else
        {
            // faster by gnfs despite found snfs form, skip to gnfs processing.
            copy_job(&jobs[0], job);

			for (i = 0; i < npoly_gen; i++)
			{
				snfs_clear(&polys[i]);
			}
			if (poly != NULL)
			{
				snfs_clear(poly);
				free(poly);
			}
			free(polys);
			free(jobs);
			snfs_release_states(states, nstates, &initial_state, have_initial_state);
			states = NULL;
			have_initial_state = 0;

            return -1;
        }
	}

	// return best job, which contains the best poly
	best = snfs_test_sieve(fobj, polys, npoly, jobs, 0);

	if ((states != NULL) && (best != NULL) && (best->snfs != NULL))
	{
		snfs_state_restore(fobj, &states[best->snfs->source_id]);
	}

	if (fobj->VFLAG > 0)
	{
        if (fobj->LOGFLAG)
        {
            f = fopen(fobj->flogname, "a");
        }
        else
        {
            f = NULL;
        }

		printf("\ngen: ========================================================\n");
		printf("gen: selected polynomial:\n");
		printf("gen: ========================================================\n\n");

		if (f != NULL) logprint(f, "gen: selected polynomial:\n");

		print_snfs(best->snfs, stdout);
		if (f != NULL) print_snfs(best->snfs, f);
		if (f != NULL) fclose(f);
	}

	// if the norms are close, also check both sides of the selected poly
	if (fabs(log10(best->snfs->rnorm) - log10(best->snfs->anorm)) < 5.0)
	{
		enum special_q_e side = best->poly->side;
		double score = best->test_score;

		best->poly->side = best->poly->side == RATIONAL_SPQ ? ALGEBRAIC_SPQ : RATIONAL_SPQ;

		printf("gen: selected polynomial has close norms (rat=%1.2e, alg=%1.2e)\ngen: testing opposite side\n",
			best->snfs->rnorm, best->snfs->anorm);

		best = snfs_test_sieve(fobj, best->snfs, 1, best, 1);

		if (best->test_score >= score)
		{
			// wasn't better, keep original side.
			best->poly->side = side;
		}
	}

    int do_skew_opt = 0;
    if (do_skew_opt)
    {
        // if requested, dither the skew to attempt to find 
        // a higher score.
        double bestmurph = best->poly->murphy;
        double bestskew = best->poly->skew;
        double origskew = best->poly->skew;

        for (i = 0; i < 100; i++)
        {
            best->poly->skew = origskew * (1 + (0.4 * (rand() / RAND_MAX) - 0.2));
            //printf("on iteration %d trying skew %lf: ", i, best->poly->skew);
            analyze_one_poly_xface(best->snfs);
            if (best->poly->murphy > bestmurph)
            {
                bestskew = best->poly->skew;
                bestmurph = best->poly->murphy;
                printf("on iteration %d found better skew: %lf with murphy score %le\n", 
                    i, bestskew, bestmurph);
            }
        }

        best->poly->skew = bestskew;
    }

	// copy the best job to the object that will be returned from this function
	copy_job(best, job);

	// re-compute the min_rels, in case LPB's changed
	nfs_set_min_rels(job);

	// make the file and fill it
	snfs_make_job_file(fobj, job);
	fill_job_file(fobj, job, PARAM_FLAG_ALL & (~PARAM_FLAG_INFO1));

	// also create a .fb file
	ggnfs_to_msieve(fobj, job);

    for (i = 0; i < npoly_gen; i++)
    {
        snfs_clear(&polys[i]);
    }
	if (poly != NULL)
	{
		snfs_clear(poly);
		free(poly);
	}
	free(polys);
	free(jobs);
	snfs_release_states(states, nstates, &initial_state, have_initial_state);
	states = NULL;
	have_initial_state = 0;

	return npoly;
}

void split_file(int nthreads, char* base_filename, const char* file_extension)
{
	// split a file into N files, with each file getting 1/Nth the lines
	int i, j;
	char line[8192];
	int count = 0;
	int lines_per_file = 0;
	char fname[80];
	char* strptr;

	sprintf(fname, "%s.%s", base_filename, file_extension);
	FILE* fid = fopen(fname, "r");
	if (fid != NULL)
	{
		// count the lines in the file
		while (!feof(fid))
		{
			strptr = fgets(line, 8192, fid);
			if (strptr == NULL)
			{
				break;
			}
			count++;
		}
		fclose(fid);
	}

	printf("nfs: Found %d lines in %s\n", count, fname);
	if (nthreads == 0)
	{
		printf("invalid number of threads, must be > 0\n");
		exit(1);
	}
	lines_per_file = count / nthreads;

	fid = fopen(fname, "r");
	if (fid != NULL)
	{
		for (i = 0; i < nthreads - 1; i++)
		{
			// note, dealing the lines out like cards, one at
			// a time to N files, will balance the load better.
			// but it requires having N files open at once.  Maybe 
			// it's not a big deal but that makes me nervous somehow.
			// so we do it one file at a time with a good-enough
			// load balancing.
			sprintf(fname, "%s.%d.%s", base_filename, i, file_extension);
			FILE* fid_out = fopen(fname, "w");
			if (fid_out != NULL)
			{
				for (j = 0; j < lines_per_file; j++)
				{
					// need the ability to parse an arbitrary length line
					char line_in[8192];
					strptr = fgets(line_in, 8192, fid);
					if (strptr == NULL)
					{
						break;
					}
					fputs(line_in, fid_out);
					if (feof(fid))
					{
						break;
					}
				}
				fclose(fid_out);
			}
			else
			{
				printf("could not open %s to write\n", fname);
			}

		}
		sprintf(fname, "%s.%d.%s", base_filename, i, file_extension);
		FILE* fid_out = fopen(fname, "w");
		if (fid_out != NULL)
		{
			for (j = 0; j < lines_per_file; j++)
			{
				// need the ability to parse an arbitrary length line
				char line_in[8192];
				strptr = fgets(line_in, 8192, fid);
				if (strptr == NULL)
				{
					break;
				}
				fputs(line_in, fid_out);
				if (feof(fid))
				{
					break;
				}
			}
			fclose(fid_out);
		}
		else
		{
			printf("could not open %s to write\n", fname);
		}
	}


	return;
}

void do_msieve_polyselect(fact_obj_t *fobj, msieve_obj *obj, nfs_job_t *job, 
	mp_t *mpN, factor_list_t *factor_list)
{
	FILE *logfile;
	uint32_t flags;
	double oldbest = 0.;
    double bestscore = 0.;
    double quality_mult = 1.;
    char quality[8];
	int have_new_best = 0;
	int poly_time_exceeded = 0;
	int poly_owns_threading = !fobj->nfs_obj.nps && !fobj->nfs_obj.npr;
	int saved_threads = fobj->THREADS;

	if (poly_owns_threading)
		fobj->THREADS = 1;          /* -np / -np1: one worker, msieve threads internally */
	/* else -nps/-npr: leave THREADS alone so split_file + the spawn loop stay N-way */

	//an array of thread data objects
	nfs_threaddata_t *thread_data;

	// thread work-queue controls
	int threads_working = 0;
	int *thread_queue, *threads_waiting;
#if defined(WIN32) || defined(_WIN64)
	HANDLE queue_lock = NULL;
	HANDLE *queue_events = NULL;
#else
	pthread_mutex_t queue_lock;
	pthread_cond_t queue_cond;
#endif

	int special_polyfind = 0;		// if user has specified np1, nps, or npr
	UNUSED_VAR int i,j,is_startup;
	char syscmd[GSTR_MAXSIZE + 4];
	char master_polyfile[GSTR_MAXSIZE + 2];
	char polyfile_extension[8];
	uint64_t start = 0, range = 0;
	UNUSED_VAR uint32_t deadline, estimated_range_time, this_range_time, total_time, num_ranges;
	struct timeval stopt;	// stop time of this job
	struct timeval startt;	// start time of this job
	double t_time;
    double e0;
    UNUSED_VAR int sysreturn;

	//file into which we will combine all of the thread results
	strcpy(polyfile_extension, "p");
	snprintf(master_polyfile, GSTR_MAXSIZE + 2, "%s.p",fobj->nfs_obj.outputfile);

	if (job->last_leading_coeff == 0)
	{
		//make sure we are starting from scratch
		remove(master_polyfile);
	}

	// figure out how long poly selection should take
	i = (int)mpz_sizeinbase(fobj->nfs_obj.gmp_n, 2);
	// compute digits the same way msieve does.
	double digits = log(mpz_get_d(fobj->nfs_obj.gmp_n)) / log(10.0);

	poly_params_t params = { 0 };

	// the degree msieve will search: forced by -degree, otherwise msieve's
	// own size-based choice.  msieve only has parameters for degrees 4, 5
	// and 6, each over a limited size range (the tables above, which match
	// msieve's), and it exits when handed none.  So a forced degree is used
	// only where its table covers the input; otherwise we warn and fall back.
	if (digits < 108.0) 		/* <= 110 digits */
		fobj->nfs_obj.pref_degree = 4;
	else if (digits < 220.0) 	/* 110-220 digits */
		fobj->nfs_obj.pref_degree = 5;
	else						/* 220+ digits */
		fobj->nfs_obj.pref_degree = 6;

	if (fobj->nfs_obj.user_degree != 0)
	{
		int ud = fobj->nfs_obj.user_degree;

		if ((ud >= 4) && (ud <= 6))
		{
			if (ud == 4)
				get_default_params(digits, &params, params_deg4, num_params_deg4);
			else if (ud == 5)
				get_default_params(digits, &params, params_deg5, num_params_deg5);
			else
				get_default_params(digits, &params, params_deg6, num_params_deg6);
		}

		if (params.stage2_norm != 0.0)
		{
			fobj->nfs_obj.pref_degree = ud;
			if (fobj->VFLAG >= 0)
				printf("nfs: forcing gnfs polynomial degree %d\n", ud);
		}
		else if (fobj->VFLAG >= 0)
		{
			if ((ud >= 4) && (ud <= 6))
				printf("nfs: no degree-%d poly select parameters for a %1.2f-digit input; "
					"ignoring -degree %d\n", ud, digits, ud);
			else
				printf("nfs: gnfs poly select supports degree 4, 5 or 6; ignoring -degree %d\n", ud);
		}
	}

	if (params.stage2_norm == 0.0)
	{
		memset(&params, 0, sizeof(params));
		if (fobj->nfs_obj.pref_degree == 4)
			get_default_params(digits, &params, params_deg4, num_params_deg4);
		else if (fobj->nfs_obj.pref_degree == 5)
			get_default_params(digits, &params, params_deg5, num_params_deg5);
		else
			get_default_params(digits, &params, params_deg6, num_params_deg6);
	}

	//for (j = 0; j < NUM_TIME_LIMITS; j++) 
    //{
    //    if (i < time_limits[j].bits)
    //    {
    //        break;
    //    }
	//}
	//
    //if (j == NUM_TIME_LIMITS) 
    //{
	//	deadline = time_limits[j-1].seconds;
	//}
	//else 
    //{
	//	const poly_deadline_t *low = &time_limits[j-1];
	//	const poly_deadline_t *high = &time_limits[j];
	//	uint32_t dist = high->bits - low->bits;
	//	deadline = (uint32_t)(
	//		 ((double)low->seconds * (high->bits - i) +
	//		  (double)high->seconds * (i - low->bits)) / dist);
	//}    

	// get_default_params() fills in nothing when the input falls outside the
	// table's span (below 80 digits, or above the largest entry).  A zero norm
	// bound means the search has nothing to work with, and the msieve code
	// underneath calls exit(-1) when it is handed one ("error: stage 2 size
	// bound not provided").  Report it and return; the caller then treats this
	// as "no polynomial found".
	if ((params.stage2_norm == 0.0) || (params.deadline == 0))
	{
		/* report the table that was actually consulted, not always deg4 */
		const poly_params_t *used_table;
		double used_min_digits;

		if (fobj->nfs_obj.pref_degree == 6)
			used_table = params_deg6;
		else if (fobj->nfs_obj.pref_degree == 5)
			used_table = params_deg5;
		else
			used_table = params_deg4;
		used_min_digits = used_table[0].digits;

		printf("nfs: no polynomial-search parameters for a %1.2f-digit input "
			"(degree-%d table starts at %.0f digits) - input too small for GNFS\n",
			digits, fobj->nfs_obj.pref_degree, used_min_digits);
		logprint_oc(fobj->flogname, "a",
			"nfs: no polynomial-search parameters for a %1.2f-digit input\n", digits);
		return;
	}

	// the overall deadline for poly-select.
	// gets divided into coefficient deadlines by init_poly_threaddata
	deadline = params.deadline;

	// initialize the variable tracking the total time spent (over all threads)
	// so far in the polynomial selection phase
	total_time = 0;

	// if we're resuming a job in this phase, this will be non-zero
	if (job->poly_time > 0)
	{
		if (job->poly_time >= deadline)
		{
			// we've already spent as much time as we need.  
			// parse the master .p file and find the best poly	
			find_best_msieve_poly(fobj, job, fobj->nfs_obj.job_infile, 1);
			//also create a .fb file
			ggnfs_to_msieve(fobj, job);

			if (poly_owns_threading)
				fobj->THREADS = saved_threads;
			return;
		}
		else
		{
			if (fobj->VFLAG > 0)
				printf("nfs: resuming poly search: reducing deadline by %u seconds\n",
					job->poly_time);

            if (fobj->LOGFLAG)
            {
                logfile = fopen(fobj->flogname, "a");
                if (logfile == NULL)
                {
                    printf("could not open yafu logfile for appending\n");
                    printf("fopen error: %s\n", strerror(errno));
                }
                else
                {
                    logprint(logfile, "nfs: resuming poly search, reducing deadline by %u seconds\n",
                        job->poly_time);
                    logprint(logfile, "nfs: resuming poly search, starting at last coefficient %u\n",
                        job->last_leading_coeff);
                    fclose(logfile);
                }
            }

			// pick up where we left off.
			total_time = job->poly_time;

			// also need to pro-rate the deadline, since that is what is used
			// to determine when to stop
			deadline -= job->poly_time;
		}
	}		

	if ((fobj->nfs_obj.timeout < deadline) && (fobj->nfs_obj.timeout > 1.0))
	{
		deadline = fobj->nfs_obj.timeout;
		if (fobj->VFLAG > 0)
		{
			printf("nfs: reducing poly deadline to specified gnfs timeout of %u seconds\n",
				deadline);
		}
	}

    // if a command line option 'min', 'avg', or 'good' is
    // specified, then allow early abort of poly search when
    // a polynomial of corresponding quality is found, according
    // to this heuristic:
	
#if 0
	// from:
    // http://www.mersenneforum.org/showthread.php?t=16994
    { /* SB: tried L[1/3,c] fit; it is no better than this */
        int digits = mpz_sizeinbase(fobj->nfs_obj.gmp_n, 10);
        int degree = fobj->nfs_obj.pref_degree;

        e0 = (digits >= 121) ? (0.0607 * digits + 2.25) :
            (0.0526 * digits + 3.23);

        if (degree == 4) e0 = 0.0625 * digits + 1.69;
        e0 = exp(-log(10) * e0);
#ifdef HAVE_CUDA
        e0 *= 1.15;
#endif

#elif 0
	{ /* SB: tried L[1/3,c] fit; it is no better than this */
		// from msieve source...
		int digits = gmp_base10(fobj->nfs_obj.gmp_n); // mpz_sizeinbase(fobj->nfs_obj.gmp_n, 10);
		int degree = fobj->nfs_obj.pref_degree;

		e0 = 0.0625 * digits + 1.69;
		if (degree > 4)
		{
			e0 = (digits >= 121) ?
				(0.0635 * digits + 1.608) :
				(0.0526 * digits + 3.23);
		}
		e0 = exp(-log(10) * e0);
	#ifdef HAVE_CUDA
		e0 *= 1.15;
	#endif

#else

		{ /* BB: adjusted deg5 crossover and intercept for more realistic
		  Murphy-E goals below crossover, blending into good trendline above crossover */
			// from msieve source...
			int digits_in = gmp_base10(fobj->nfs_obj.gmp_n); // mpz_sizeinbase(fobj->nfs_obj.gmp_n, 10);
			int degree = fobj->nfs_obj.pref_degree;

			e0 = 0.0625 * digits_in + 1.69;
			if (degree > 4)
			{
				// the two curves cross at c149, not c121
				// this led to the range c121 - c149 having unrealistically
				// large Murphy-E
				e0 = (digits_in >= 144) ?
					(0.0635 * digits_in + 1.608) :
					(0.0526 * digits_in + 3.178);
			}
			e0 = exp(-log(10) * e0);
#if 0 //def HAVE_CUDA
			e0 *= 1.15;
#endif


#endif
        /* seen exceptional polys with +40% but that's */
        /* rare. The fit is good for 88..232 digits */

		// best msieve poly scores on mersenneforum
		// https://www.mersenneforum.org/node/15489?p=875709#post875709
		// Once again Batalov found some nice trendlines :
		// 
		// Score_deg5 = 10 ^ (-0.06248 * d - 1.75205) R² = 0.99911
		// 
		// Score_deg6 = 10 ^ (-0.05828 * d - 2.54967) R² = 0.99604


    }

    if (fobj->VFLAG >= 0)
    {
        printf("nfs: setting deadline of %u seconds\n", deadline);
        printf("nfs: expecting degree %d poly E from %.2le to > %.2le\n",
            fobj->nfs_obj.pref_degree, e0, 1.15 * e0);
    }

    if (fobj->nfs_obj.poly_option < 3)
    {
        // if we want to use the full time, set the 
        // quality mulitplier really high.  If we find
        // one above this value surely it is ok to stop,
        // even if e.g., 'deep' was specified.
		
		// this sets the murphy_e_heuristic negative which is ignored by msieve.
		quality_mult = -1; // 1.4;
        strcpy(quality, "awesome");

        fobj->nfs_obj.poly_option = 4;
        printf("psearch options deep, fast, and wide are deprecated, using psearch=avg\n");
    }

    if (fobj->nfs_obj.poly_option == 3)
    {
        quality_mult = 1.0;
        strcpy(quality, "min");
    }
    else if (fobj->nfs_obj.poly_option == 5)
    {
        quality_mult = 1.072;
        strcpy(quality, "good");        
    }
    else
    {
        quality_mult = 1.036;
        strcpy(quality, "avg");
    }

	// an early abort for msieve polyselect
	fobj->nfs_obj.murphy_e_heuristic = e0 * quality_mult;
	if (fobj->VFLAG >= 0)
		printf("nfs: accepting Murphy-E quality above %1.4e\n", fobj->nfs_obj.murphy_e_heuristic);

	// print an estimate for time we should spend
	int have_tune = check_tune_params(fobj);
	if (have_tune)
	{
		double gnfs_time_est = fobj->nfs_obj.gnfs_multiplier * exp(
			fobj->nfs_obj.gnfs_exponent * (double)mpz_sizeinbase(fobj->nfs_obj.gmp_n, 10));

		gnfs_time_est /= saved_threads;

		if (fobj->VFLAG >= 0)
			printf("nfs: estimated total time from tune params with %u threads = %u sec\n",
				saved_threads, (uint32_t)gnfs_time_est);

		if (fobj->nfs_obj.poly_percent_max > 0)
		{
			deadline = (uint32_t)(gnfs_time_est / (double)100. * (double)fobj->nfs_obj.poly_percent_max);

			if (fobj->VFLAG >= 0)
				printf("nfs: estimated total polyselect time (%u%% of total) = %u sec\n", 
					fobj->nfs_obj.poly_percent_max, deadline);
		}
	}

	//start a counter for the poly selection
	gettimeofday(&startt, NULL);

	//init each thread data structure with info needed to do poly search on a range
	thread_data = (nfs_threaddata_t *)malloc((size_t)fobj->THREADS * sizeof(nfs_threaddata_t));

	// allocate the queue of threads waiting for work
	thread_queue = (int *)malloc((size_t)fobj->THREADS * sizeof(int));
	threads_waiting = (int *)malloc(sizeof(int));

	if (fobj->THREADS > 1)
	{
#if defined(WIN32) || defined(_WIN64)
		queue_lock = CreateMutex( 
			NULL,              // default security attributes
			FALSE,             // initially not owned
			NULL);             // unnamed mutex
		queue_events = (HANDLE *)malloc(fobj->THREADS * sizeof(HANDLE));
#else
		pthread_mutex_init(&queue_lock, NULL);
		pthread_cond_init(&queue_cond, NULL);
#endif
	}


	//set flags to do poly selection
	flags = 0;
	if (fobj->VFLAG > 0)
		flags = flags | MSIEVE_FLAG_LOG_TO_STDOUT;

	if (fobj->nfs_obj.np1)
	{
		flags = flags | MSIEVE_FLAG_NFS_POLY1;
		strcpy(polyfile_extension, "m");
		snprintf(master_polyfile, GSTR_MAXSIZE + 2, "%s.m", fobj->nfs_obj.outputfile);
		special_polyfind = 1;
	}
	
	if (fobj->nfs_obj.nps)
	{
		flags = flags | MSIEVE_FLAG_NFS_POLYSIZE;
		strcpy(polyfile_extension, "ms");
		snprintf(master_polyfile, GSTR_MAXSIZE + 2, "%s.ms", fobj->nfs_obj.outputfile);
		special_polyfind = 1;
		// split the main .m file into N parts
		if (fobj->VFLAG > 0 ) 
			printf("nfs: splitting file: %s.m into %d piece(s)\n",
				fobj->nfs_obj.outputfile, fobj->THREADS);
		split_file(fobj->THREADS, fobj->nfs_obj.outputfile, "m");
	}

	if (fobj->nfs_obj.npr)
	{
		flags = flags | MSIEVE_FLAG_NFS_POLYROOT;
		strcpy(polyfile_extension, "p");
		snprintf(master_polyfile, GSTR_MAXSIZE + 2, "%s.p", fobj->nfs_obj.outputfile);
		special_polyfind = 1;
		// split the main .ms file into N parts
		split_file(fobj->THREADS, fobj->nfs_obj.outputfile, "ms");
	}

	if ((fobj->nfs_obj.np1 == 0) && (fobj->nfs_obj.nps == 0) && (fobj->nfs_obj.npr == 0))
	{
		// no special stages selected for polyselect
		flags = flags | MSIEVE_FLAG_NFS_POLY1;
		flags = flags | MSIEVE_FLAG_NFS_POLYSIZE;
		flags = flags | MSIEVE_FLAG_NFS_POLYROOT;
		strcpy(polyfile_extension, "p");
		snprintf(master_polyfile, GSTR_MAXSIZE + 2, "%s.p", fobj->nfs_obj.outputfile);
		special_polyfind = 0;
	}

	if (job->last_leading_coeff == 0)
	{
		//make sure we are starting from scratch
		remove(master_polyfile);
	}


	for (i = 0; i < fobj->THREADS; i++)
	{
		nfs_threaddata_t *t = thread_data + i;		
		t->fobj = fobj;
		t->task = TASK_POLY;

#ifdef HAVE_CUDA_POLY
		if (special_polyfind == 0)
		{
			if (fobj->THREADS > 1)
			{
				// if this is a normal multithreaded polyfind but we are using a gpu for stage 1,
				// then split the threads into different tasks.
				// one thread runs the gpu and stores results into files by leading coefficient.
				// the other threads run nps and npr on those files as they become available.


			}
		}
#endif

		// create thread data with dummy range for now
		init_poly_threaddata(t, obj, mpN, factor_list, i, flags,
			deadline, (uint64_t)1, (uint64_t)1001, saved_threads);

		//give this thread a unique index
		t->tindex = i;
		t->is_poly_select = 1;

		t->thread_queue = thread_queue;
        t->threads_waiting = threads_waiting;

		if (fobj->THREADS > 1)
		{
#if defined(WIN32) || defined(_WIN64)
			// assign a pointer to the mutex
			t->queue_lock = &queue_lock;
			t->queue_event = &queue_events[i];
#else
			t->queue_lock = &queue_lock;
			t->queue_cond = &queue_cond;
#endif
		}

	}

	// log that we are starting
    if (fobj->LOGFLAG)
    {
        logfile = fopen(fobj->flogname, "a");
        if (logfile == NULL)
        {
            printf("fopen error: %s\n", strerror(errno));
            printf("could not open yafu logfile for appending\n");
        }
        else
        {
            logprint(logfile, "nfs: commencing poly selection with %d threads\n", fobj->THREADS);
            logprint(logfile, "nfs: setting deadline of %u seconds\n", deadline);
            logprint(logfile, "nfs: expecting degree %d poly E from %.2le to > %.2le\n",
                fobj->nfs_obj.pref_degree, e0, 1.15 * e0);
            if (fobj->nfs_obj.poly_option > 2)
            {
                logprint(logfile, "nfs: searching for %s quality poly E > %.2le\n",
                    quality, e0 * quality_mult);
            }
            fclose(logfile);
        }
    }

	// determine the start and range values
	get_polysearch_params(fobj, &start, &range);	

	if (fobj->THREADS > 1)
	{
		// Activate the worker threads one at a time. 
		// Initialize the work queue to say all threads are waiting for work
		for (i = 0; i < fobj->THREADS; i++)
		{
			nfs_start_worker_thread(thread_data + i, 2);
			thread_queue[i] = i;
		}
	}
	*threads_waiting = fobj->THREADS;

	if (fobj->THREADS > 1)
	{
#if defined(WIN32) || defined(_WIN64)
		// nothing
#else
		pthread_mutex_lock(&queue_lock);
#endif
	}	

    //printf("============= starting %d thread poly search with option %d  =================\n", 
    //    fobj->THREADS, fobj->nfs_obj.poly_option);

	char tmpoutfile[80];
	double total_est_sec = 1e20;
	estimated_range_time = 0;
	is_startup = 1;	
	num_ranges = 0;
	while (1)
	{

		// Process threads until there are no more waiting for their results to be collected
		while (*threads_waiting > 0)
		{
			// one or more threads have just finished 
			// (or, on first loop, nothing has started yet)
			int tid;
			nfs_threaddata_t *t;	

			// this thread is done, so decrement the count of working threads
			if (!is_startup)
				threads_working--;

			if (fobj->THREADS > 1)
			{
				// Pop a waiting thread off the queue (OK, it's stack not a queue)
#if defined(WIN32) || defined(_WIN64)

				WaitForSingleObject( 
					queue_lock,    // handle to mutex
					INFINITE);  // no time-out interval
#endif
  
				tid = thread_queue[--(*threads_waiting)];

#if defined(WIN32) || defined(_WIN64)
				ReleaseMutex(queue_lock);
#endif
			}
			else
			{
				tid = 0;
			}

            //printf("syncing poly from thread %d, %d threads waiting, %d threads working\n", 
            //    tid, *threads_waiting, threads_working);

			// pointer to this thread's data
			t = thread_data + tid;

			// regardless of the task we finished, reset whether or
			// not we found a new best poly. we will check the
			// status below if applicable for this thread's finished task.
			have_new_best = 0;

			// syncronize based on the task we just finished
			switch (t->task)
			{
			case TASK_POLY:
			{
				// check the total time spent so far
				gettimeofday(&stopt, NULL);
				t_time = ytools_difftime(&startt, &stopt);

				// update the estimated range time			
				this_range_time = (uint32_t)ytools_difftime(&t->thread_start_time, &stopt);

				if (!is_startup)
				{
					total_time += this_range_time;
					num_ranges++;
					estimated_range_time = this_range_time;
				}

				if (!is_startup)
				{
					FILE* fid;

					// if the main poly file doesn't exist yet, put the input number
					// at the top.  this is used to help restart jobs in the polyfind phase
					fid = fopen(master_polyfile, "r");
					if (fid == NULL)

					{
						fid = fopen(master_polyfile, "w");
						gmp_fprintf(fid, "n: %Zd\n", fobj->nfs_obj.gmp_n);
						fclose(fid);
					}
					else
						fclose(fid);

					// combine thread's output with main file
#if defined(WIN32)
					{
						int a;

						// test for cat
						sprintf(syscmd, "cat %s.%s >> %s 2> nul",
							t->polyfilename, polyfile_extension, master_polyfile);
						a = system(syscmd);

						if (a)
						{
							char tmp[80];
							sprintf(tmp, "%s.%s", t->polyfilename, polyfile_extension);
							win_file_concat(tmp, master_polyfile);
						}
					}

#else
					sprintf(syscmd, "cat %s.%s >> %s",
						t->polyfilename, polyfile_extension, master_polyfile);
					sysreturn = system(syscmd);
#endif
					// then stick on the current total elasped time
					// this is used to help restart jobs in the polyfind phase
					if (!special_polyfind)
					{
						fid = fopen(master_polyfile, "a");
						fprintf(fid, "time: %u\n", total_time);
						fclose(fid);
					}

					if (fobj->nfs_obj.nps)
					{
						// remove this threads' portion of the .m file
						snprintf(syscmd, GSTR_MAXSIZE + 4, "%s.%s", t->polyfilename, "m");
						remove(syscmd);
					}
				}

				// remove each thread's .p file after it's copied
				snprintf(syscmd, GSTR_MAXSIZE + 4, "%s.%s", t->polyfilename, polyfile_extension);
				remove(syscmd);

				// also remove the temporary log file
				snprintf(syscmd, GSTR_MAXSIZE + 4, "%s.%d", fobj->nfs_obj.logfile, tid);
				remove(syscmd);

				// and the temporary fb file
				snprintf(syscmd, GSTR_MAXSIZE + 4, "%s.%d", fobj->nfs_obj.fbfile, tid);
				remove(syscmd);

				// free data
				free(t->logfilename);
				free(t->polyfilename);
				msieve_obj_free(t->obj);
				t->obj = NULL;

				if (fobj->VFLAG >= 0)
					printf("nfs: polyselect elasped time/deadline: %u/%u \n",
						total_time, deadline);

				if (fobj->VFLAG >= 0)
					printf("nfs: accepting Murphy-E quality above %1.4e\n", 
						fobj->nfs_obj.murphy_e_heuristic);

				// if user has specified "good enough" option then check if
				// we've found one and stop if so
				if ((!is_startup) && (!special_polyfind))
				{
					bestscore = find_best_msieve_poly(fobj, job, fobj->nfs_obj.job_infile, 0);
					if ((bestscore > oldbest) && (oldbest > 1e-30))
					{
						if (fobj->VFLAG >= 0)
							printf("nfs: === new best score %1.4e > old best score %1.4e\n",
								bestscore, oldbest);
						oldbest = bestscore;
						have_new_best = 1;
					}
					else if (oldbest < 1e-30)
					{
						// do at least one round of searching before test
						// sieving, if applicable for this input.
						oldbest = bestscore;
					}
				}
			}
			break;

			case TASK_POLY_TEST_SIEVE:
			{
				// the estimated (single-threaded) total time:
				total_est_sec = ((double)t->job.min_rels / t->test_time) / fobj->THREADS;

				logprint_oc(fobj->flogname, "a", "thread %d test sieve estimating %1.2f seconds to find "
					" %u rels with %d threads at avg rate %1.2f/sec\n",
					t->tindex, total_est_sec, t->job.min_rels, fobj->THREADS, t->test_time);

				remove(t->outfilename);
				remove(t->job_infile_name);
				strncpy(t->outfilename, tmpoutfile, 80);
				sprintf(t->job_infile_name, "%s", fobj->nfs_obj.job_infile);
			}
			break;

			default:
				break;
			}

			// exit the loop without restarting the thread if abort is asserted.
			if (NFS_ABORT)
			{
				break;
			}

			// now decide what to do next.  If we haven't found a good enough
			// poly yet then go in here.
            if (bestscore < (e0 * quality_mult))
            {
                // if we can re-start the thread such that it is likely to finish before the
                // deadline, go ahead and do so.  Also make sure we at least have
                // one poly before quitting.
                if (1) // (((uint32_t)t_time + estimated_range_time <= deadline) || (bestscore < 1e-30)) 
                {
					// we have time to run a new range or we haven't found 
					// a poly yet.  First check a couple special conditions before
					// restarting on a new range.
                    if ((fobj->nfs_obj.polyrange > 0) && !is_startup)
                    {
						// unless the user has specified a custom range search, in which case
						// this thread is done
                        printf("nfs: thread %d finished custom range search\n", tid);
						t->task = TASK_DONE;
                    }
					else if ((special_polyfind) && !is_startup)
					{
						// or if we are doing -np1, -nps, or -npr
						printf("nfs: thread %d finished special polyfind\n", tid);
						t->task = TASK_DONE;
					}
                    else
                    {
						// almost ready to restart this thread on a new range.
						// 
						// one last thing to check:
						// if we just found a new best score and the size of this 
						// job is such that substantial poly-select is involved,
						// do a test sieve of the new best polynomial.
						struct timeval teststop;

						if (have_new_best && (!poly_time_exceeded) && 
							(mpz_sizeinbase(fobj->nfs_obj.gmp_n, 2) > fobj->nfs_obj.poly_testsieve))
						{
							// generate a job file for the new best scoring poly
							int tmplogflag = fobj->LOGFLAG;
							fobj->LOGFLAG = 0;
							sprintf(t->job_infile_name, "poly_test_sieve.%d.job", tid);
							bestscore = find_best_msieve_poly(fobj, job, t->job_infile_name, 1);
							fobj->LOGFLAG = tmplogflag;

							if (fobj->VFLAG >= 0)
							{
								printf("nfs: thread %d running test sieve of new best "
									"poly with score %1.4e\n",
									tid, bestscore);
							}
							logprint_oc(fobj->flogname, "a", 
								"nfs: thread %d running test sieve of new best poly "
								"with score %1.4e\n",
								tid, bestscore);

							// restart this thread running a test sieve to a temp data file
							strncpy(tmpoutfile, t->outfilename, 79);
							tmpoutfile[79] = '\0';
							sprintf(t->outfilename, "poly_test_sieve.%d.dat", tid);

							t->job.poly = NULL;			// NULL poly will get initialized by copy_job
							copy_job(job, &t->job);
							t->task = TASK_POLY_TEST_SIEVE;
						}
						else
						{
							// prepare for a standard restart of this thread with a 
							// new set of leading coefficients.
							gettimeofday(&teststop, NULL);
							t->task = TASK_POLY;
						}

						// if we've used less than X% of the estimated sieve time, continue
						// with polyselect.
						double curr_poly_time = ytools_difftime(&startt, &teststop);
						double est_percent_poly = (curr_poly_time / total_est_sec) * 100;

						if (curr_poly_time < (double)deadline) //est_percent_poly < fobj->nfs_obj.poly_percent_max)
						{
							if (t->task == TASK_POLY)
							{
								// initialize the thread for poly select on
								// a new range of coefficients.
								init_poly_threaddata(t, obj, mpN, factor_list, tid, flags,
									deadline, start, start + range, saved_threads);

								if (fobj->nfs_obj.poly_option == 2)
								{
									// 'deep' searching assigns all threads to the same range
									start = start;
								}
								else
								{
									// 'fast' and 'wide' searches aim to cover more ground with extra threads.
									// assign next range
									start += range;
								}
							}

							// signal the job to start
							if (fobj->THREADS > 1)
							{
								// send the thread a signal to start processing the poly we just generated for it
#if defined(WIN32) || defined(_WIN64)
								thread_data[tid].command = NFS_COMMAND_RUN_POLY;
								SetEvent(thread_data[tid].run_event);
#else
								pthread_mutex_lock(&thread_data[tid].run_lock);
								thread_data[tid].command = NFS_COMMAND_RUN_POLY;
								pthread_cond_signal(&thread_data[tid].run_cond);
								pthread_mutex_unlock(&thread_data[tid].run_lock);
#endif
							}

							// this thread is now busy, so increment the count of working threads
							threads_working++;
						}
						else
						{
							if (fobj->VFLAG >= 0)
							{
								//printf("nfs: current poly select time of %1.2f sec is %1.2f%% of estimated "
								//	"sieve time (> %d%%), stopping polyselect\n",
								//	curr_poly_time, est_percent_poly, 
								//	fobj->nfs_obj.poly_percent_max);
								printf("nfs: current poly select time exceeds deadline (%1.2f, %u), "
									"stopping polyselect\n",
									curr_poly_time, deadline);
							}
							logprint_oc(fobj->flogname, "a",
								"nfs: current poly select time of %1.2f sec is %1.2f%% of estimated "
								"sieve time (> %d%%), stopping polyselect\n",
								curr_poly_time, est_percent_poly,
								fobj->nfs_obj.poly_percent_max);

							poly_time_exceeded = 1;
							//deadline = 0;

							// send a stop signal to all active threads doing standard polyselect.
							for (i = 0; i < fobj->THREADS; i++)
							{
								if ((thread_data[i].obj != NULL) && (!special_polyfind))
								{
									thread_data[i].obj->flags |= MSIEVE_FLAG_STOP_SIEVING;
								}
							}
						}
                    }
                }
				else
				{
					if ((fobj->VFLAG > 0) && (!special_polyfind))
					{
						printf("nfs: range will not finish before deadline, "
							"thread stopping with bestscore = %1.4e\n", bestscore);
					}
					t->task = TASK_DONE;
				}
            }
            else
            {
				// otherwise this thread is done and we send a stop signal 
				// to all active threads doing standard polyselect.
				for (i = 0; i < fobj->THREADS; i++)
				{
					if ((thread_data[i].obj != NULL) && (!special_polyfind))
					{
						thread_data[i].obj->flags |= MSIEVE_FLAG_STOP_SIEVING;
					}
				}
				
                // announce we are finishing and don't restart the thread.
				if ((fobj->VFLAG > 0) && (!special_polyfind))
                {
                    printf("nfs: found poly better than %s quality (e = %1.4e > %1.4e)\n", 
						quality, bestscore, e0 * quality_mult);
                }
            }

			if (fobj->THREADS == 1)
				*threads_waiting = 0;

		}

		// after starting all ranges for the first time, reset this flag
        if (is_startup)
        {
            is_startup = 0;
        }

		// if all threads are done, break out
		if (threads_working == 0)
			break;

		if (fobj->THREADS > 1)
		{
			// wait for a thread to finish and put itself in the waiting queue
#if defined(WIN32) || defined(_WIN64)
			j = WaitForMultipleObjects(
                fobj->THREADS,
				queue_events,
				FALSE,
				INFINITE);
#else
			pthread_cond_wait(&queue_cond, &queue_lock);
#endif
		}
		else
		{
			//do some work
			nfs_threaddata_t *t = thread_data + 0;

			polyfind_launcher(t);
			*threads_waiting = 1;
		}

	}	

	gettimeofday(&stopt, NULL);
    t_time = ytools_difftime(&startt, &stopt);

	if (fobj->nfs_obj.polyrange > 0)
	{		
		printf("custom range search complete in %6.4f seconds\n",t_time);
	}
    else if (fobj->VFLAG >= 0)
    {
        printf("elapsed time: %6.4f seconds (%u second deadline); poly select done\n",
            t_time, deadline);
    }
	
    if (fobj->LOGFLAG)
    {
        logfile = fopen(fobj->flogname, "a");
        if (logfile == NULL)
        {
            printf("fopen error: %s\n", strerror(errno));
            printf("could not open yafu logfile for appending\n");
        }
        else
        {
            logprint(logfile, "nfs: completed %u ranges of size %" PRIu64 " in %6.4f seconds\n",
                num_ranges, range, t_time);
            fclose(logfile);
        }
    }

	//stop worker threads
	for (i = 0; i < fobj->THREADS; i++)
	{
		//static_conf->tot_poly += thread_data[i].dconf->tot_poly;
		if (fobj->THREADS > 1)
			nfs_stop_worker_thread(thread_data + i, 2);
	}

	//free the thread structure
	free(thread_data);		
	free(thread_queue);
	free(threads_waiting);

#if defined(WIN32) || defined(_WIN64)
	if (fobj->THREADS > 1)
		free(queue_events);
#endif

	if (!NFS_ABORT)
	{
		// parse the master .p file and find the best poly	
		find_best_msieve_poly(fobj, job, fobj->nfs_obj.job_infile, 1);
		
		// also create a .fb file
		ggnfs_to_msieve(fobj, job);
	}

	if (poly_owns_threading)
		fobj->THREADS = saved_threads;
	return;
}

#if 0
void get_default_poly4_norms(double digits, double *norm1, double *norm2, double *min_e) {

    uint32_t i;
    uint32_t num_default_entries = 11;
    const double* low, * high;
    double j, k, dist;
    double max_digits;

    /* if the input is too small (large), give up with an answer that will
     be increasingly wrong the further from the ends of the table it gets */

    if (digits < params_deg4[0][0])
    {
        *norm1 = params_deg4[0][1];
        *norm2 = params_deg4[0][2];
        *min_e = params_deg4[0][3];
        return;
    }

    max_digits = params_deg4[num_default_entries - 1][0];
    if (digits >= max_digits)
    {
        *norm1 = params_deg4[num_default_entries - 1][1];
        *norm2 = params_deg4[num_default_entries - 1][2];
        *min_e = params_deg4[num_default_entries - 1][3];
        return;
    }

    /* Otherwise the parameters to use are a weighted average
       of the two table entries the input falls between */

    for (i = 0; i < num_default_entries - 1; i++) {
        if (digits < params_deg4[i + 1][0])
            break;
    }

    low = params_deg4[i];
    high = params_deg4[i + 1];
    dist = high[0] - low[0];
    j = digits - low[0];
    k = high[0] - digits;

    /* use exponential interpolation */
    *norm1 = exp((log(low[1]) * k +
        log(high[1]) * j) / dist);
    *norm2 = exp((log(low[2]) * k +
        log(high[2]) * j) / dist);
    *min_e = exp((log(low[3]) * k +
        log(high[3]) * j) / dist);
}

void get_default_poly5_norms(double digits, double* norm1, double* norm2, double* min_e) {

	uint32_t i;
	uint32_t num_default_entries = 24;
	const double* low, * high;
	double j, k, dist;
	double max_digits;

	/* if the input is too small (large), give up with an answer that will
	 be increasingly wrong the further from the ends of the table it gets */

	if (digits < params_deg5[0][0])
	{
		*norm1 = params_deg5[0][1];
		*norm2 = params_deg5[0][2];
		*min_e = params_deg5[0][3];
		return;
	}

	max_digits = params_deg5[num_default_entries - 1][0];
	if (digits >= max_digits)
	{
		*norm1 = params_deg5[num_default_entries - 1][1];
		*norm2 = params_deg5[num_default_entries - 1][2];
		*min_e = params_deg5[num_default_entries - 1][3];
		return;
	}

	/* Otherwise the parameters to use are a weighted average
	   of the two table entries the input falls between */

	for (i = 0; i < num_default_entries - 1; i++) {
		if (digits < params_deg5[i + 1][0])
			break;
	}

	low = params_deg5[i];
	high = params_deg5[i + 1];
	dist = high[0] - low[0];
	j = digits - low[0];
	k = high[0] - digits;

	//printf("poly-parmas lo entry: %1.4f\n", low[0]);
	//printf("poly-parmas hi entry: %1.4f\n", high[0]);
	//printf("dist, j-weight, k-weight: %1.4f, %1.4f, %1.4f\n", dist, j, k);

	/* use exponential interpolation */
	*norm1 = exp((log(low[1]) * k +
		log(high[1]) * j) / dist);
	*norm2 = exp((log(low[2]) * k +
		log(high[2]) * j) / dist);
	*min_e = exp((log(low[3]) * k +
		log(high[3]) * j) / dist);

	//printf("norm1 lo,hi,interp = %1.4e, %1.4e, %1.4e\n", low[1], high[1], *norm1);
	//printf("norm2 lo,hi,interp = %1.4e, %1.4e, %1.4e\n", low[2], high[2], *norm2);
	//printf("min_e lo,hi,interp = %1.4e, %1.4e, %1.4e\n", low[3], high[3], *min_e);

}
#endif

void init_poly_threaddata(nfs_threaddata_t *t, msieve_obj *obj, 
	mp_t *mpN, factor_list_t *factor_list, int tid, uint32_t flags,
	uint32_t deadline, uint64_t start, uint64_t stop, int num_msieve_threads)
{
	fact_obj_t *fobj = t->fobj;
	char *nfs_args = (char *)xmalloc(1024 * sizeof(char));
	// compute digits the same way msieve does.
    UNUSED_VAR double digits = log(mpz_get_d(t->fobj->nfs_obj.gmp_n)) / log(10.0); //gmp_base10(t->fobj->nfs_obj.gmp_n);
    int deadline_per_coeff;

	// deadline is an overall job deadline... reduce it now that msieve enforces coefficient deadlines
	// deadline_per_coeff = deadline;
	// this gets us at least 4 new sets of a_d throughout the run
	deadline_per_coeff = (int)(deadline / 1);
	if (deadline_per_coeff == 0)
		deadline_per_coeff = 1;

	t->logfilename = (char *)malloc(80 * sizeof(char));
	t->polyfilename = (char *)malloc(80 * sizeof(char));
	t->fbfilename = (char *)malloc(80 * sizeof(char));

	// use any user parameters first
	strcpy(nfs_args, fobj->nfs_obj.stage1_args);

	sprintf(nfs_args + strlen(nfs_args), " poly_verbose=%d",
		t->fobj->VFLAG);

	// tell msieve the degree chosen in do_msieve_polyselect (forced by -degree
	// or the size default); a polydegree= in the user's stage1 args comes
	// first and so still wins.
	if ((fobj->nfs_obj.pref_degree >= 4) && (fobj->nfs_obj.pref_degree <= 6))
	{
		sprintf(nfs_args + strlen(nfs_args), " polydegree=%d",
			fobj->nfs_obj.pref_degree);
	}

	// if there is a heuristic early abort, pass it in.
	if (fobj->nfs_obj.murphy_e_heuristic > 0.0) {
		sprintf(nfs_args + strlen(nfs_args), " murphy_e_threshold=%.4e",
			fobj->nfs_obj.murphy_e_heuristic);
	}

	// if any of these are specifed by the user in fobj->nfs_obj.stage1_args, then
	// the user ones will take precedence (msieve will ignore a second instance
	// of the arg).
	{
		sprintf(nfs_args + strlen(nfs_args), " min_coeff=%" PRIu64 " max_coeff=%" PRIu64 ""
			" coeff_deadline=%d poly_deadline=%d",
			start, stop, deadline_per_coeff, deadline);
	}

	if (fobj->VFLAG > 1)
		printf("nfs: polyselect args: %s\n", nfs_args);

	sprintf(t->polyfilename,"%s.%d",fobj->nfs_obj.outputfile,tid);
	sprintf(t->logfilename,"%s.%d",fobj->nfs_obj.logfile,tid);
	sprintf(t->fbfilename,"%s.%d",fobj->nfs_obj.fbfile,tid);

	// make sure there isn't a preexisting fb file
	remove(t->fbfilename);

	// create an msieve_obj.  for poly select, the intermediate output file should be specified in
	// the savefile field
	t->obj = msieve_obj_new(obj->input, flags, t->polyfilename, t->logfilename, t->fbfilename, 
		fobj->seed1, fobj->seed2, (uint32_t)0,
		9, (uint32_t)fobj->L1CACHE, (uint32_t)fobj->L2CACHE,
        (uint32_t)num_msieve_threads, (uint32_t)0, nfs_args);	// fobj->THREADS

	// pointers to things that are static during poly select
	t->mpN = mpN;
	t->factor_list = factor_list;
	gettimeofday(&t->thread_start_time, NULL);

	return;
}

void get_polysearch_params(fact_obj_t *fobj, uint64_t*start, uint64_t*range)
{
	//search smallish chunks of the space in parallel until we've hit our deadline
	if (fobj->nfs_obj.polystart > 0)
		*start = fobj->nfs_obj.polystart;
	else //if (gmp_base10(fobj->nfs_obj.gmp_n) <= 120)
		*start = 120ULL;		// default leading coefficient
	//else
	//	*start = 2048ULL;		// default leading coefficient
	
	if (fobj->nfs_obj.polyrange > 0)
	{
		// search custom range of leading coefficient.  This effectively ignores the deadline
		// because the deadline is only checked after each range is done.  if we assign the
		// entire range up front, the deadline is never checked before polysearch finishes.
		*range = fobj->nfs_obj.polyrange / (uint32_t)fobj->THREADS;

		// sanity check
		if (*range == 0) *range = 1;
	}
	else
	{
		// loop on a default range until the time deadline is reached
		*range = (uint64_t)fobj->nfs_obj.polybatch;
	}

	return;
}

void *polyfind_launcher(void *ptr)
{
	// top level function which performs poly search on a range of leading A coefficient values.
	// has pthread calling conventions, meant to be used in a multi-threaded environment
	nfs_threaddata_t *t = (nfs_threaddata_t *)ptr;
	fact_obj_t* fobj = t->fobj;

	switch (t->task)
	{
	case TASK_POLY:
		// remove any temporary relation files
		remove(t->polyfilename);
		MySleep(100);

		if (t->fobj->VFLAG >= 0)
		{
			if (t->obj->nfs_args != NULL)
			{
				//if (strlen(t->obj->nfs_args) > 10)
				//{
				//	sscanf(t->obj->nfs_args, "min_coeff=%" PRIu64 " max_coeff=%" PRIu64, &start, &stop);
				//	printf("nfs: thread %d commencing polynomial search over range: %" PRIu64 " - %" PRIu64"\n",
				//		t->tindex, start, stop);
				//	fflush(stdout);
				//}
			}
		}

		// start polyfind
		factor_gnfs(t->obj, t->mpN, t->factor_list);
		break;

	case TASK_POLY_TEST_SIEVE:
		
		{
			struct timeval stopt;	// stop time of this job
			struct timeval startt;	// start time of this job
			double rels_per_sec[3];
			double this_time;
			uint32_t num_ranges;

			// to get here, poly select found a new best poly, which means
			// that find_best_msieve_poly() was run, which means that 
			// get_ggnfs_params() was called, which filled the job with
			// default/specified parameters, including startq and min_rels.
			// the test sieve runs 3 intervals of 1000 special-q (scale
			// as a function of size?) and finds the area under the
			// rels/sec graph formed by those data points to estimate
			// the total time needed to sieve with this polynomial.
			t->test_time = 0;
			t->job.qrange = 1000;

			// run with default startq
			gettimeofday(&startt, NULL);
			lasieve_launcher_tdata((void*)t);
			remove(t->outfilename);
			gettimeofday(&stopt, NULL);

			this_time = ytools_difftime(&startt, &stopt);
			rels_per_sec[0] = t->job.current_rels / this_time;

			// how many 1k ranges would be needed assuming 
			// production is constant at this rate?
			num_ranges = (t->job.min_rels / t->job.current_rels) + 1;

			// note: don't write the logfile here because we're in a thread.
			if (fobj->VFLAG > 0)
			{
				printf("nfs: thread %d test sieve found %1.2f rels/sec at q = %u\n",
					t->tindex, rels_per_sec[0], t->job.startq);
				printf("nfs: estimated total q-range needed is: %u-%u\n",
					t->job.startq, num_ranges * 1000 + t->job.startq);
			}

			// now test at num_ranges/2 and num_ranges to estimate 
			// the changing production rate.
			t->job.startq += num_ranges / 2 * 1000;
			t->job.current_rels = 0;
			gettimeofday(&startt, NULL);
			lasieve_launcher_tdata((void*)t);
			remove(t->outfilename);
			gettimeofday(&stopt, NULL);

			this_time = ytools_difftime(&startt, &stopt);
			rels_per_sec[1] = t->job.current_rels / this_time;
			if (fobj->VFLAG > 0)
			{
				printf("nfs: thread %d test sieve found %1.2f rels/sec at q = %u\n",
					t->tindex, rels_per_sec[1], t->job.startq);
			}

			t->job.startq += num_ranges / 2 * 1000;
			t->job.current_rels = 0;
			gettimeofday(&startt, NULL);
			lasieve_launcher_tdata((void*)t);
			remove(t->outfilename);
			gettimeofday(&stopt, NULL);

			this_time = ytools_difftime(&startt, &stopt);
			rels_per_sec[2] = t->job.current_rels / this_time;
			if (fobj->VFLAG > 0)
			{
				printf("nfs: thread %d test sieve found %1.2f rels/sec at q = %u\n",
					t->tindex, rels_per_sec[2], t->job.startq);
			}

			// could find the slopes between these points but there
			// is likely so much noise between 1k ranges that we'd
			// probably be fooling ourselves that the slopes are real.
			// find the average rels/sec
			rels_per_sec[0] = (rels_per_sec[0] + rels_per_sec[1] + rels_per_sec[2]) / 3.0;

			// and the estimated (single-threaded) total time:
			t->test_time = (double)t->job.min_rels / rels_per_sec[0];

			if (fobj->VFLAG > 0)
			{
				printf("nfs: thread %d test sieve estimating %1.2f seconds to find "
					" %u rels at avg rate %1.2f/sec\n",
					t->tindex, t->test_time, t->job.min_rels, rels_per_sec[0]);
			}

			// store the average rate, so the main thread can print the above
			// information to the logfile.
			t->test_time = rels_per_sec[0];
		}

		break;

	default:
		break;
	}

    //printf("**** finished poly work in thread %d\n", t->tindex);

	return 0;
}

#endif
