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

#include <stdio.h>
#include "nfs_impl.h"
#include "ytools.h"
#include "gmp_xface.h"
#include <math.h>

void snfs_init(snfs_t* poly)
{	
	int i;
	memset(poly, 0, sizeof(snfs_t));
	poly->form_type = SNFS_NONE;
	poly->LM = 0;		// neither type (1: M, -1: L)
	poly->siever = 0;
	poly->poly = (mpz_polys_t*)malloc(sizeof(mpz_polys_t));
	if( !poly->poly )
	{
		printf("couldn't malloc!\n");
		exit(-1);
	}
	mpz_polys_init(poly->poly);
	poly->poly->side = RATIONAL_SPQ;
	poly->poly->rat.degree = 1;
	mpz_init(poly->n);
	mpz_init(poly->primitive);
	for (i=0; i<MAX_POLY_DEGREE + 1; i++)
		mpz_init(poly->c[i]);
	mpz_init(poly->base1);
	mpz_init(poly->base2);
}

void snfs_clear(snfs_t* poly)
{
	int i;
	mpz_clear(poly->n);
	mpz_clear(poly->primitive);
	mpz_polys_free(poly->poly);
	free(poly->poly);
	for (i=0; i<MAX_POLY_DEGREE + 1; i++)
		mpz_clear(poly->c[i]);
	mpz_clear(poly->base1);
	mpz_clear(poly->base2);
}

void snfs_copy_poly(snfs_t *src, snfs_t *dest)
{
	int i;
	mpz_set(dest->n, src->n);
	mpz_set(dest->primitive, src->primitive);

	mpz_set(dest->base1, src->base1);
	mpz_set(dest->base2, src->base2);

	dest->exp1 = src->exp1;
	dest->exp2 = src->exp2;
	dest->coeff1 = src->coeff1;
	dest->coeff2 = src->coeff2;
	dest->form_type = src->form_type;
	dest->LM = src->LM;
	dest->cyclo_form = src->cyclo_form;
	dest->detected_form = src->detected_form;
	dest->source_id = src->source_id;
	dest->siever = src->siever;

	for (i=0; i<MAX_POLY_DEGREE + 1; i++)
		mpz_set(dest->c[i], src->c[i]);

	dest->poly->rat.degree = src->poly->rat.degree;
	for(i = 0; i <= src->poly->rat.degree; i++)
		mpz_set(dest->poly->rat.coeff[i], src->poly->rat.coeff[i]);
	dest->poly->alg.degree = src->poly->alg.degree;
	for(i = 0; i <= src->poly->alg.degree; i++)
		mpz_set(dest->poly->alg.coeff[i], src->poly->alg.coeff[i]);
	dest->poly->skew = src->poly->skew;
	dest->poly->murphy = src->poly->murphy;
	dest->poly->size = src->poly->size;
	dest->poly->rroots = src->poly->rroots;
	mpz_set(dest->poly->m, src->poly->m);
	dest->poly->side = src->poly->side;
	dest->poly->alpha = src->poly->alpha;

	dest->difficulty = src->difficulty;
	dest->sdifficulty = src->sdifficulty;
	dest->anorm = src->anorm;
	dest->rnorm = src->rnorm;
}

void check_poly(snfs_t *poly, int VFLAG)
{
	// make sure the generated poly is correct.  For instance if
	// the coefficents overflow an int the poly will be invalid, which
	// is fine since we wouldn't want to use coefficients that large anyway.
	// check that each polynomial mod n at m is zero
	mpz_t t;
	int i;
	mpz_init(t);

	poly->valid = 1;
	mpz_set_ui(t, 0);
	for (i = (int)poly->poly->alg.degree; i >= 0; i--)
	{
		mpz_mul(t, t, poly->poly->m);
		mpz_add(t, t, poly->c[i]);
		mpz_mod(t, t, poly->n);
	}

	// set mpz_poly_t alg appropriately
	for (i = (int)poly->poly->alg.degree; i >= 0; i--)
	{
		//gmp_printf("c%d: %Zd\n", i, poly->c[i]);
		mpz_set(poly->poly->alg.coeff[i], poly->c[i]);
	}

	mpz_mod(t, t, poly->n);
	if (mpz_cmp_ui(t,0) != 0)
	{
		poly->valid = 0;

		// should probably always print invalid polys.
		// unless we know they could be wrong and the caller
		// is requesting we not shout about it.
		if (VFLAG != 999)
		{
			printf("nfs: checking degree %d poly\n", poly->poly->alg.degree);
			gmp_printf("Error: M=%Zd is not a root of f(x) mod N\n"
				"n = %Zd\n", poly->poly->m, poly->n);
			printf("f(x) = ");
			for (i = (int)poly->poly->alg.degree; i >= 0; i--)
				gmp_printf ("%c %Zd*x^%d ",
				(mpz_cmp_ui(poly->c[i],0) < 0) ? '-' : '+', poly->poly->alg.coeff[i], i);
			gmp_printf ("\n""Remainder is %Zd\n\n", t);
		}
	}
	
	mpz_mul(t, poly->poly->rat.coeff[1], poly->poly->m);
	mpz_add(t, t, poly->poly->rat.coeff[0]);
	mpz_mod(t, t, poly->n);
	if (mpz_cmp_ui(t,0) != 0)
	{
		poly->valid = 0;
		//if (VFLAG > 0)
		gmp_fprintf (stderr, "n = %Zd\n" "Error: M=%Zd is not a root of g(x) mod N\n" "Remainder is %Zd\n\n",
			poly->n, poly->poly->m, t);
	}

	if (((poly->poly->skew > 0.0) && (poly->poly->skew < 1e-15)) ||
		(poly->poly->skew > 1e15))
	{
		poly->valid = 0;
		// should probably always print invalid polys.
		// unless we know they could be wrong and the caller
		// is requesting we not shout about it.
		if (VFLAG != 999)
		{
			printf("nfs: poly has extremely skewed coefficients (skew = %1.6e), marking as invalid\n",
				poly->poly->skew);
		}
	}
	
	//if (!isnormal(poly->anorm) || !isnormal(poly->rnorm)) // can they be negative?
	//{
	//	poly->valid = 0;
	//	if (fobj->VFLAG > 0)
	//		fprintf(stderr, "Error: invalid norms\n");
	//}
	//
	//if (!isnormal(poly->sdifficulty) || poly->sdifficulty <= 0 || !isnormal(poly->difficulty) || poly->difficulty <= 0)
	//{
	//	poly->valid = 0;
	//	if (fobj->VFLAG > 0)
	//		fprintf(stderr, "Error: invalid difficulties\n");
	//}

	mpz_clear(t);

	return;
}

void print_snfs(snfs_t *poly, FILE *out)
{
	// print the poly to stdout
	char c, side[80];
	int d = (int)poly->difficulty; // round double to int

	if (poly->coeff2 < 0)
		c = '-';
	else
		c = '+';

	if (poly->poly->side == RATIONAL_SPQ)
		sprintf(side, "rational");
	else
		sprintf(side, "algebraic");

	gmp_fprintf(out, "n: %Zd\n", poly->n);

	if (poly->form_type == SNFS_H_CUNNINGHAM)
	{
		char auri_str[80];
		switch (poly->LM)
		{
		case 1: strcpy(auri_str, " Aurifeuillian M"); break;
		case -1: strcpy(auri_str, " Aurifeuillian L"); break;
		case 0:
		default: strcpy(auri_str, ""); break;
		}

		gmp_fprintf(out, "# %Zd^%d%c%Zd^%d%s, difficulty: %1.2f, anorm: %1.2e, rnorm: %1.2e\n", 
			poly->base1, poly->exp1, c, poly->base2, poly->exp1, auri_str, poly->difficulty,
			poly->anorm, poly->rnorm);
	}
	else if (poly->form_type == SNFS_XYYXF)
	{
		gmp_fprintf(out, "# %Zd^%d+%Zd^%d, difficulty: %1.2f, anorm: %1.2e, rnorm: %1.2e\n", 
			poly->base1, poly->exp1, poly->base2, poly->exp2, poly->difficulty,
			poly->anorm, poly->rnorm);
	}
    else if (poly->form_type == SNFS_DIRECT)
    {
        gmp_fprintf(out, "# m=%Zd^%d, difficulty: %1.2f, anorm: %1.2e, rnorm: %1.2e\n",
            poly->base1, poly->exp1, poly->difficulty,
            poly->anorm, poly->rnorm);
    }
	else if (poly->form_type == SNFS_LUCAS)
	{
		gmp_fprintf(out, "# %c(%d)%s, difficulty: %1.2f, anorm: %1.2e, rnorm: %1.2e\n",
			(poly->coeff2 > 0) ? 'L' : 'F', poly->exp1,
			(poly->LM == 1) ? " Aurifeuillian M" : (poly->LM == -1) ? " Aurifeuillian L" : "",
			poly->difficulty, poly->anorm, poly->rnorm);
	}
	else if (poly->form_type == SNFS_BRENT)
	{
		char auri_str[80];
		if (poly->cyclo_form)
		{
			gmp_fprintf(out, "# Phi_%d(%Zd,%Zd), difficulty: %1.2f, anorm: %1.2e, rnorm: %1.2e\n",
				poly->exp1, poly->base1, poly->base2, poly->difficulty,
				poly->anorm, poly->rnorm);
		}
		else
		{
			switch (poly->LM)
			{
			case 1: strcpy(auri_str, " Aurifeuillian M"); break;
			case -1: strcpy(auri_str, " Aurifeuillian L"); break;
			case 0:
			default: strcpy(auri_str, ""); break;
			}

			if (poly->coeff1 == 1)
				gmp_fprintf(out, "# %Zd^%d%c%d%s, difficulty: %1.2f, anorm: %1.2e, rnorm: %1.2e\n",
					poly->base1, poly->exp1, c, abs(poly->coeff2), auri_str, poly->difficulty,
					poly->anorm, poly->rnorm);
			else
				gmp_fprintf(out, "# %d*%Zd^%d%c%d%s, difficulty: %1.2f, anorm: %1.2e, rnorm: %1.2e\n",
					abs(poly->coeff1), poly->base1, poly->exp1, c, abs(poly->coeff2), auri_str, poly->difficulty,
					poly->anorm, poly->rnorm);
		}
	}
    else
    {
        gmp_fprintf(out, "# difficulty: %1.2f, anorm: %1.2e, rnorm: %1.2e\n",
            poly->difficulty, poly->anorm, poly->rnorm);
    }

	if (poly->sdifficulty > 0)
		fprintf(out, "# scaled difficulty: %1.2f, suggest sieving %s side\n", poly->sdifficulty, side);

	// print recommended siever version, if known
	if (poly->siever > 0)
		fprintf(out, "# siever: %u\n", poly->siever);

	// msieve "analyze_one_poly" output, if known
    if (poly->poly->size > 0)
    {
        fprintf(out, "# size = %1.3le, alpha = %1.3lf, combined = %1.3le, rroots = %d\n",
            poly->poly->size, poly->poly->alpha, poly->poly->murphy, poly->poly->rroots);
    }

	fprintf(out, "type: snfs\nsize: %d\n", d);

	print_poly(poly->poly, out);
}

void approx_norms(snfs_t *poly)
{
	// anorm ~= b^d * f(a/b) where f = the algebraic poly
	// rnorm ~= b * g(a/b) where g is the linear poly
	// a,b depend on the siever used.  according to the rsa768 paper, 
	// a,b were respectively about 3e9*sqrt(skew), 3e9/sqrt(skew).
	// here we use 1e6 instead of 3e9... it might not matter so much as
	// long as it is consistent between a/rnorm
	//int i;
	double a, b;
    int i;
    UNUSED_VAR int found;
    UNUSED_VAR double scale;
    double d = poly->difficulty;
    // pick an average size if for some reason we don't find one.
    int siever = 13;
	mpz_t res, tmp; // should be floats not ints perhaps

	// be sure poly->poly->alg is set properly
	if( !poly->valid )
		return; 

    // thanks to charybdis for suggesting that norms scale, 
    // at least with siever area.  Ideally Q would scale too; here
    // we just go with 1e6.  We approximate the norms during poly
    // generation, so we haven't picked a siever yet.  Siever selection
    // is based on difficulty, which we *have* computed, so run this
    // to pick up a siever estimate (scaling difficulty may later change 
    // it (rare) but this is an estimate anyway).
    for (i = 0; i < snfs_table_rows - 1; i++)
    {
        if (d > snfs_table[i][0] && d <= snfs_table[i + 1][0])
        {
            scale = (double)(snfs_table[i + 1][0] - d) /
                (double)(snfs_table[i + 1][0] - snfs_table[i][0]);

            // pick closest entry
            if ((d - snfs_table[i][0]) < (snfs_table[i + 1][0] - d))
                siever = (int)snfs_table[i][9];
            else
                siever = (int)snfs_table[i + 1][9];

            found = 1;
        }
    }

	if (siever < 11) siever = 11;
    
    // https://www.mersenneforum.org/showpost.php?p=571762&postcount=3
	// https://www.mersenneforum.org/node/1087593?p=1088338#post1088338
	double q = 10000.0 * pow(10.0, (double)(siever - 11));
	a = sqrt((double)(1ULL << (2 * siever - 1)) * q * poly->poly->skew);
    b = sqrt((double)(1ULL << (2 * siever - 1)) * q / poly->poly->skew);

    //printf("skew = %lf, difficulty = %lf, a = %lf, b = %lf\n", poly->poly->skew, d, a, b);

	mpz_init(tmp);
	mpz_init(res);

	// use msieve functions to compute the norm size on each side.
	// these are used to skew the polynomial parameters, if the norms
	// are disparate enough
    //printf("alg degree: %d\n", poly->poly->alg.degree);
    //for (i = 0; i < 9; i++)
    //    gmp_printf("%Zd\n", poly->poly->alg.coeff[i]);
	//
    //printf("rat degree: %d\n", poly->poly->rat.degree);
    //for (i = 0; i < 9; i++)
    //    gmp_printf("%Zd\n", poly->poly->rat.coeff[i]);

	eval_poly(res, (int64_t)a, (uint32_t)b, &poly->poly->alg);
	poly->anorm = mpz_get_d(res);

	eval_poly(res, (int64_t)a, (uint32_t)b, &poly->poly->rat);
	poly->rnorm = mpz_get_d(res);

    //printf("anorm = %le, bnorm = %le\n", poly->anorm, poly->rnorm);

	// extract from msieve (in a convoluted way) the Murphy score of the polynomial
	// along with several other values.  This will be used to rank the polynomials generated.
	analyze_one_poly_xface(poly);

	mpz_clear(tmp);
	mpz_clear(res);
	return;
}

void skew_snfs_params(fact_obj_t *fobj, nfs_job_t *job)
{
	// examine the difference between scaled difficulty and difficulty for snfs jobs
	// and skew the r/a parameters accordingly.
	// the input job struct should have already been filled in by get_ggnfs_params()	
	double oom_skew;
	double percent_skew;		
	if (job->snfs == NULL)
		return;

	// sdiff gets incremented by 1 for every 6 orders of magnitude difference
	// between the r/a norms. 
	oom_skew = job->snfs->sdifficulty - job->snfs->difficulty;

	if (job->snfs->poly->side == RATIONAL_SPQ)
	{
		// sieving on rational side means that side's norm is the bigger one
		if (oom_skew >= 4)
		{
			// for really big skew, increment the large prime bound as well
			job->lpbr++;
			job->mfbr += 2;
			// 5% for every 6 orders of magnitude difference between the norms	
			percent_skew = oom_skew * 0.05;
			job->alim = (uint32_t)(job->alim - percent_skew*job->alim/5);
			job->rlim = (uint32_t)(job->rlim + percent_skew*job->rlim);
		}

		if (oom_skew >= 5)
		{
			// for really big skew, increment the large prime bound as well
			job->lpbr++;
			job->mfbr += 2;
		}

		if (oom_skew >= 6)
		{
			// for really really big skew, use 3 large primes
			job->mfbr = (uint32_t)(job->lpbr*2.9);
			job->rlambda = 3.6;
		}

		// this *should* just change min_rels based on the new lpbr/a value
        if (oom_skew >= 4)
        {
            //get_ggnfs_params(fobj, job);
            nfs_set_min_rels(job);
        }

	}
	else
	{
		// sieving on algebraic side means that side's norm is the bigger one
		if (oom_skew >= 4)
		{
			// for really big skew, increment the large prime bound as well
			job->lpba++;
			job->mfba += 2;
			// 5% for every 6 orders of magnitude difference between the norms	
			percent_skew = oom_skew * 0.05;
			job->alim = (uint32_t)(job->alim + percent_skew*job->alim);
			job->rlim = (uint32_t)(job->rlim - percent_skew*job->rlim/5);
		}

		if (oom_skew >= 5)
		{
			// for really big skew, increment the large prime bound as well
			job->lpba++;
			job->mfba += 2;
		}

		if (oom_skew >= 6)
		{
			// for really really big skew, use 3 large primes
			job->mfba = (uint32_t)(job->lpba*2.9);
			job->alambda = 3.6;
		}

		// this *should* just change min_rels based on the new lpbr/a value
        if (oom_skew >= 4)
        {
            //get_ggnfs_params(fobj, job);
            nfs_set_min_rels(job);
        }
	}

	return;
}

// we've now measured the difficulty for poly's of all common degrees possibly formed
// in several different ways.  now we have a decision to make based largely on difficulty and 
// degree.  We want to pick low difficulty, but only if the degree allows the norms on 
// both sides to be approximately equal.  Sometimes multiple degrees satisfy this requirement
// approximately equally in which case only test-sieving can really resolve the difference.
// if the difficulty is below a threshold, just pick one, else, do some test sieving.

// not only can test sieving pick the best poly, but it can reveal optimizations
// to the job file, such as adjustments to the siever version or lpb values
// to get  rels/q into the desired range (somewhere around 2-4 rels/q).
// Therefore, pass in job structures to be modified rather than using throwaway
// objects during the test sieving.
nfs_job_t* snfs_test_sieve(fact_obj_t *fobj, snfs_t *polys, int npoly, nfs_job_t* jobs, int force_test)
{
	int i, dotest, minscore_id;	
	double normdiff = fabs(log10(jobs[0].snfs->rnorm) - log10(jobs[0].snfs->anorm));

	// only one poly - don't bother test sieving it :)
	if ((npoly < 2) && (normdiff >= 5.0) && (!force_test))
		return &jobs[0];

	// see if any poly is big enough to justify test sieving
	for (i=0, dotest = 0; i<npoly; i++)
		if (polys[i].sdifficulty > fobj->nfs_obj.snfs_testsieve_threshold) 
			dotest = 1;

	// input too small - test sieving not justified
	if( !dotest )
		return &jobs[0];

	// we don't want canceled test sieves to impact the overall nfs job...
	IGNORE_NFS_ABORT = 1;
	minscore_id = test_sieve(fobj, jobs, npoly, 0);
	IGNORE_NFS_ABORT = 0;

	if( minscore_id < 0 )
	{
		printf("gen: warning: test sieving failed, reverting to top ranked poly");
		minscore_id = 0;
	}

	return &jobs[minscore_id];
}

void snfs_make_job_file(fact_obj_t *fobj, nfs_job_t *job)
{
	FILE *out;
	snfs_t *poly = job->snfs;

	out = fopen(fobj->nfs_obj.job_infile, "w");
	if (out == NULL)
	{
		printf("could not create %s for writing\n", fobj->nfs_obj.job_infile);
		exit(0);
	}

	// print the header stuff and the poly
	print_snfs(poly, out);

	fclose(out);

	return;
}

void snfs_scale_difficulty(snfs_t *polys, int npoly, int VFLAG)
{
	// poly degrees yielding very unbalanced norms are less desireable for sieving.
	// reflect this by scaling the difficulty of these polys.  Since special-q can
	// bring the norm down on one side or another (at the expense of the other side),
	// we add one to the difficulty for every X orders of magnitude imbalance beyond 
	// between the two sides (until we figure out something more accurate)
	int i;
    double magic = 5.0;

	for (i=0; i<npoly; i++)
	{
		double ratio, absa = fabs(polys[i].anorm), absr = fabs(polys[i].rnorm);

		// slight preference to sieve on the algebraic side...
		if ((log10(absr) - magic) > log10(absa))
		{
			ratio = absr / absa;
			polys[i].poly->side = RATIONAL_SPQ;
		}
		else
		{
			ratio = absa / absr;
			polys[i].poly->side = ALGEBRAIC_SPQ;			
		}

		if (VFLAG > 1)
			printf("gen: anorm: %1.2e, rnorm: %1.2e, ratio: %1.2e, log10(ratio) = %1.2f\n",
				polys[i].anorm, polys[i].rnorm, ratio, log10(ratio));
		ratio = log10(ratio) / magic;

		if (ratio < 0.)
			ratio = 0.;
		
		polys[i].sdifficulty = polys[i].difficulty + ratio;
	}
	
	return;
}

void analyze_one_poly_xface(snfs_t *poly)
{
	char line[1024], *ptr;
	FILE *in;
	msieve_obj *obj;
	char outfile[80];

	sprintf(outfile, "YAFU_get_poly_score.out");

	obj = msieve_obj_new("", MSIEVE_FLAG_USE_LOGFILE, NULL, outfile,
		NULL, 0, 0, (uint32_t)0, (enum cpu_type)9, 0, 0, 0, (uint32_t)0, "");

	remove(outfile);
	poly->poly->murphy = 1e-99;
	analyze_one_poly(obj, &poly->poly->rat, &poly->poly->alg, poly->poly->skew);
	in = fopen(outfile, "r");
	if (in != NULL)
	{
		while (!feof(in))
		{
			ptr = fgets(line, 1024, in);
			if (ptr == NULL)
				break;

			ptr = strstr(line, "size");
			if (ptr == NULL)
				continue;

			poly->poly->size = strtod(ptr + 5, NULL);

			ptr = strstr(ptr, "alpha");
			if (ptr == NULL)
				continue;

			poly->poly->alpha = strtod(ptr + 6, NULL);

			ptr = strstr(ptr, "combined");
			if (ptr == NULL)
				continue;

			poly->poly->murphy = strtod(ptr + 11, NULL);

			ptr = strstr(ptr, "rroots");
			if (ptr == NULL)
				continue;

			sscanf(ptr + 8, "%d", &poly->poly->rroots);
		}
		fclose(in);			
	}
	msieve_obj_free(obj);

	return;
}

int qcomp_snfs_murphy(const void *x, const void *y)
{
	snfs_t *xx = (snfs_t *)x;
	snfs_t *yy = (snfs_t *)y;

	// sort descending
	if ((*xx).poly->murphy > (*yy).poly->murphy)
		return -1;
	else if ((*xx).poly->murphy == (*yy).poly->murphy)
		return 0;
	else
		return 1; 
	
	// this sometimes doesn't work right... double/int conversion?
	//return ((snfs_t*)x)->sdifficulty - ((snfs_t*)y)->sdifficulty;
}

int qcomp_snfs_sdifficulty(const void *x, const void *y)
{
	snfs_t *xx = (snfs_t *)x;
	snfs_t *yy = (snfs_t *)y;

	if ((*xx).sdifficulty > (*yy).sdifficulty)
		return 1;
	else if ((*xx).sdifficulty == (*yy).sdifficulty)
		return 0;
	else
		return -1; 
	
	// this sometimes doesn't work right... double/int conversion?
	//return ((snfs_t*)x)->sdifficulty - ((snfs_t*)y)->sdifficulty;
}

// apply -degree / -mindegree / -maxdegree to the generated polys.  The
// polys whose algebraic degree is allowed are moved to the front of the
// array (relative order kept) and their count is returned; the rest are left
// behind them, still allocated, so the caller clears all of the generated
// polys as before.
int snfs_filter_degree(fact_obj_t *fobj, snfs_t *polys, int npoly)
{
	int lo = fobj->nfs_obj.min_degree;
	int hi = fobj->nfs_obj.max_degree;
	int i, k;

	if (fobj->nfs_obj.user_degree > 0)
	{
		lo = hi = fobj->nfs_obj.user_degree;
	}

	if ((lo <= 0) && (hi <= 0))
		return npoly;

	for (i = 0, k = 0; i < npoly; i++)
	{
		int deg = (int)polys[i].poly->alg.degree;

		if (((lo > 0) && (deg < lo)) || ((hi > 0) && (deg > hi)))
			continue;

		if (i != k)
		{
			snfs_t tmp = polys[k];
			polys[k] = polys[i];
			polys[i] = tmp;
		}
		k++;
	}

	if (fobj->VFLAG >= 0)
	{
		if (lo == hi)
			printf("nfs: kept %d of %d snfs polys with degree %d\n", k, npoly, lo);
		else if (hi <= 0)
			printf("nfs: kept %d of %d snfs polys with degree >= %d\n", k, npoly, lo);
		else if (lo <= 0)
			printf("nfs: kept %d of %d snfs polys with degree <= %d\n", k, npoly, hi);
		else
			printf("nfs: kept %d of %d snfs polys with degree %d..%d\n", k, npoly, lo, hi);
	}

	return k;
}

int snfs_rank_polys(fact_obj_t *fobj, snfs_t *polys, int npoly)
{
	// rank by scaled difficulty
	int i, j, k;

	// first eliminate duplicate 
	for (i=0, k=0; i<npoly; i++)
	{
		for (j=i+1; j<npoly; j++)
		{
			if ((mpz_cmp(polys[i].poly->m, polys[j].poly->m) == 0) &&
				(polys[i].poly->alg.degree == polys[j].poly->alg.degree))
			{
				//polys[i].sdifficulty = 99999999.;
				polys[i].poly->murphy = 1e-99;
				k++;
				break;
			}
		}
	}
	if (fobj->VFLAG > 0 && k > 0)
		printf("nfs: rejected %d duplicate polys out of %d\n", k, npoly);

	// then sort
	qsort(polys, (size_t)npoly, sizeof(snfs_t), &qcomp_snfs_murphy);

	// keep the best few (-keeppoly, default 3) for printing and test sieving
	return MIN(MAX(fobj->nfs_obj.keep_polys, 1), npoly);
}

int tdiv_int(int x, int *factors, uint64_t* primes, uint64_t num_p)
{
	int numf = 0;
	int xx = x;
	int i;

	i=0;
	while ((xx > 1) && (primes[i] < 1000))
	{
		int q = (int)primes[i];
		
		if (xx%q != 0)
			i++;
		else
		{			
			xx /= q;
			factors[numf++] = q;
		}
	}

	return numf;
}

int tdiv_mpz(mpz_t x, int *factors, uint64_t* primes, uint64_t num_p)
{
	int numf = 0;
	mpz_t xx;
	int i, r;

	mpz_init(xx);
	mpz_set(xx, x);

	i=0;
	while ((mpz_cmp_ui(xx,1) > 0) && (primes[i] < 1000))
	{
		int q = (int)primes[i];
		
		r = (int)mpz_tdiv_ui(xx, (unsigned long)q);
		
		if (r != 0)
			i++;
		else
		{			
			mpz_tdiv_q_ui(xx, xx, (unsigned long)q);
			factors[numf++] = q;
		}
	}

	if (mpz_cmp_ui(xx, 1) > 0)
	{
		if (mpz_probab_prime_p(xx, 1))
			factors[numf++] = (int)mpz_get_u64(xx);
		else
			numf = 0;
	}

	return numf;
}
