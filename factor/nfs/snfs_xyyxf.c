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

int xyyxf_to_cyclo_form(fact_obj_t *fobj, snfs_t *form)
{
	int e1, e2, d, q, best_q = 0, best_degree = 0;
	int a_exp, b_exp;
	mpz_t a, b, common, value, candidate, best, cofactor;

	if (form->form_type != SNFS_XYYXF || form->coeff1 != 1 ||
		form->coeff2 != 1 || form->exp1 <= 0 || form->exp2 <= 0)
		return 0;

	e1 = form->exp1;
	e2 = form->exp2;
	while (e2 != 0)
	{
		int remainder = e1 % e2;
		e1 = e2;
		e2 = remainder;
	}
	d = e1;
	if (d < 5 || (d & 1) == 0)
		return 0;

	mpz_inits(a, b, common, value, candidate, best, cofactor, NULL);
	a_exp = form->exp1 / d;
	b_exp = form->exp2 / d;
	mpz_pow_ui(a, form->base1, (unsigned long)a_exp);
	mpz_pow_ui(b, form->base2, (unsigned long)b_exp);
	mpz_gcd(common, a, b);
	mpz_divexact(a, a, common);
	mpz_divexact(b, b, common);

	for (q = d; q >= 3; q -= 2)
	{
		int degree;
		if ((d % q) != 0)
			continue;
		degree = cyclo_phi(q);
		if (degree < 4 || degree > 2 * MAX_POLY_DEGREE ||
			degree <= best_degree)
			continue;
		if (!cyclo_eval_homogeneous(value, 2 * q, a, b))
			continue;
		mpz_gcd(candidate, fobj->nfs_obj.gmp_n, value);
		if (mpz_cmp_ui(candidate, 1) <= 0)
			continue;
		mpz_set(best, candidate);
		best_q = q;
		best_degree = degree;
	}

	if (best_q == 0 ||
		!cyclo_build_homogeneous_pair(best, 2 * best_q, a, b, form))
	{
		mpz_clears(a, b, common, value, candidate, best, cofactor, NULL);
		return 0;
	}

	mpz_divexact(cofactor, fobj->nfs_obj.gmp_n, best);
	if (mpz_cmp_ui(cofactor, 1) > 0)
	{
		if (fobj->VFLAG >= 0)
		{
			gmp_printf("nfs: splitting XYYXF input; using cyclotomic factor "
				"Phi_%d(%Zd,%Zd), cofactor %Zd\n",
				2 * best_q, a, b, best);
		}
		logprint_oc(fobj->flogname, "a",
			"nfs: extracting homogeneous cyclotomic factor Phi_%d\n", 2 * best_q);
		add_to_factor_list(fobj->factors, cofactor, fobj->VFLAG,
			fobj->NUM_WITNESSES, 0);
		mpz_set(fobj->nfs_obj.gmp_n, best);
	}
	else if (fobj->VFLAG >= 0)
	{
		gmp_printf("nfs: XYYXF cofactor has cyclotomic form Phi_%d(%Zd,%Zd)\n",
			2 * best_q, a, b);
	}

	mpz_clears(a, b, common, value, candidate, best, cofactor, NULL);
	return 1;
}

void find_xyyxf_form(mpz_t n, snfs_t *form, int verbose, char *flogname)
{
	int x,y,maxx;
	mpz_t xy, yx, r, g;

	// xyyxf numbers take the form x^y + y^x, where 1<y<x<151
	// this routine finds inputs of the xyyxf form, and considers
	// inputs up to MAX_SNFS_BITS bits in size.
	// once we have the form, we can create a polynomial for it for snfs processing.

	maxx = 201;

	mpz_init(xy);
	mpz_init(yx);
	mpz_init(g);
	mpz_init(r);

	for (x=3; x<maxx; x++)
	{
		mpz_set_ui(xy, (unsigned long)x);
		if (verbose > 3)
			printf("nfs: checking %d^y + y^%d\n", x, x);

		for (y=2; y<x; y++)
		{
			// with x fixed, we have computed x^y0.  successively multiply in x to this term
			// to avoid powering.
			// y^x we compute by powering.  we could probably create a 151x151 table of all powers of 
			// x and y without powering and then combine terms to check all possible x^y+y^x, but 
			// that is overkill for this routine that takes no noticable time anyway.
			mpz_mul_ui(xy, xy, (unsigned long)x);
			mpz_set_ui(yx, (unsigned long)y);
			mpz_pow_ui(yx, yx, (unsigned long)x);

			mpz_add(g, xy, yx);
			mpz_mod(r, g, n);
			if (mpz_cmp_ui(r, 0) == 0)
			{
				if (verbose >= 0) printf("nfs: input divides %d^%d + %d^%d\n", x, y, y, x);
				logprint_oc(flogname, "a", "nfs: input divides %d^%d + %d^%d\n", x, y, y, x);
				form->form_type = SNFS_XYYXF;
				mpz_set_ui(form->base1, (unsigned long)x);
				mpz_set_ui(form->base2, (unsigned long)y);
				form->exp1 = y;
				form->exp2 = x;
				form->coeff1 = 1;
				form->coeff2 = 1;
				mpz_set(form->n, n);
				goto done;
			}

		}
	}

	for (x=3; x<maxx; x++)
	{
		mpz_set_ui(xy, (unsigned long)x);
		for (y=2; y<x; y++)
		{
			mpz_mul_ui(xy, xy, (unsigned long)x);
			mpz_set_ui(yx, (unsigned long)y);
			mpz_pow_ui(yx, yx, (unsigned long)x);

			mpz_sub(g, xy, yx);
			if (mpz_cmpabs(g, n) == 0)
			{
				if (verbose >= 0) printf("nfs: input divides %d^%d - %d^%d\n", x, y, y, x);
				logprint_oc(flogname, "a", "nfs: input divides %d^%d - %d^%d\n", x, y, y, x);
				form->form_type = SNFS_XYYXF;
				mpz_set_ui(form->base1, (unsigned long)x);
				mpz_set_ui(form->base2, (unsigned long)y);
				form->exp1 = y;
				form->exp2 = x;
				form->coeff1 = 1;
				form->coeff2 = -1;
				mpz_set(form->n, n);
				goto done;
			}
		}
	}

done:
	mpz_clear(xy);
	mpz_clear(yx);
	mpz_clear(g);
	mpz_clear(r);
	return;
}
snfs_t* gen_xyyxf_poly(fact_obj_t* fobj, snfs_t* poly, int* npolys)
{
	int deg, i, j, nump1, nump2, me, base, e, b;
	// xyyxf bases never exceed a small number, by definition
	int x = (int)mpz_get_ui(poly->base1), y = (int)mpz_get_ui(poly->base2);
	mpz_t n, m, cd, c0, gtmp;
	double d, skew;
	int f1[100];
	int numf1 = 0;
	int f2[100];
	int numf2 = 0;
	snfs_t* polys, * final_polys;
	int npoly = 0;
	int apoly;
	int alloc_base_poly;
	FILE* f;
	double avg_diff;

	mpz_init(n);
	mpz_init(m);
	mpz_init(cd);
	mpz_init(c0);
	mpz_init(gtmp);

	// xyyxf numbers take the form x^y + y^x, where 1<y<x<151
	// as far as I know there are no simple algebraic reductions of these types of polynomials.
	// The strategy for generating polynomials for them is therefore the following:
	// for each of the two terms, x^y and y^x, raise and lower the exponents to multiples of 
	// each of degrees 4, 5, and 6 (as in brent poly generation).  keep track of the coefficients
	// these actions create for each of the two terms.  Each can be raised/lowered independently,
	// so there will be quite a few possible polynomials.  We also work with composite bases
	// similarly to brent poly generation.  
	// Once we have a suitable degree, the polynomial will look like this:
	// a*(x^yd)^d + b*(y^xd)^d, where xd and yd are x and y reduced by a factor of d, 
	// and a,b are coefficients arising from adjusting x,y to multiples of d.
	// the algebraic poly f(z) is then a*z^d + b, where z = x^yd/y^xd
	// the rational poly g(z) is then -(y^xd)*z + (x^yd)
	// To handle the case where, with composite bases, we
	// have common factors, reduce Y1 and Y0 by GCD(Y1, Y0) and reduce cx, c0 by gcd(cx, c0).

	mpz_set_ui(m, (unsigned long)x);
	if (!mpz_probab_prime_p(m, 10))
		numf1 = tdiv_int(x, f1, fobj->primes, fobj->num_p);

	mpz_set_ui(m, (unsigned long)y);
	if (!mpz_probab_prime_p(m, 10))
		numf2 = tdiv_int(y, f2, fobj->primes, fobj->num_p);

	// initialize candidate polynomials now that we know how many we'll need.
	// each factor of the base generates two, plus 2 for
	// the whole base raised and lowered, for each degree, for each base
	nump1 = (numf1 * 2 + 2) * 3;
	nump2 = (numf2 * 2 + 2) * 3;
	apoly = nump1 + nump2;

	// so we can free it later.  apoly gets reused.
	alloc_base_poly = apoly;

	if (fobj->VFLAG > 1)
	{
		printf("gen: number of factors: %d, %d, total polys = %d\n", numf1, numf2, apoly);
	}

	polys = (snfs_t*)malloc((size_t)apoly * sizeof(snfs_t));
	for (i = 0; i < apoly; i++)
	{
		snfs_init(&polys[i]);
		polys[i].valid = 0;
	}

	if (fobj->LOGFLAG)
	{
		f = fopen(fobj->flogname, "a");
		if (f != NULL)
		{
			logprint(f, "nfs: commencing xyyx poly select on c%d: ", gmp_base10(poly->n));
			gmp_fprintf(f, "%Zd\n", poly->n);
			fclose(f);
		}
	}

	if (fobj->VFLAG > 0)
	{
		printf("nfs: commencing xyyx poly select on c%d: ", gmp_base10(poly->n));
		gmp_printf("%Zd\n", poly->n);
	}

	npoly = 0;
	// form all polys for x^y + 1 and 1 + y^x separately.  Then combine them later.
	for (base = 0; base < 2; base++)
	{
		int* f_in, b2, numf;
		// set the exponent/base.  on the first pass 
		// we process x^y and the next we process y^x
		e = base == 0 ? y : x;
		b = base == 0 ? x : y;
		f_in = base == 0 ? f1 : f2;
		numf = base == 0 ? numf1 : numf2;
		b2 = 1;

		for (deg = 4; deg < 7; deg++)
		{
			if (e % deg == 0)
			{
				// the degree divides the exponent - resulting polynomial is straightforward
				me = e / deg;
				mpz_set_si(m, b);
				mpz_pow_ui(m, m, (unsigned long)me);
				// remember the base and exponent
				mpz_set_si(polys[npoly].base1, b);
				polys[npoly].exp1 = me;
				mpz_set_si(polys[npoly].base2, 1);
				polys[npoly].exp2 = 1;
				d = mpz_get_d(m);
				d = log10(d) * (double)deg;
				mpz_set(polys[npoly].n, poly->n);
				polys[npoly].difficulty = d;
				polys[npoly].poly->skew = 1.0;
				mpz_set_si(polys[npoly].c[deg], poly->coeff1);
				mpz_set_si(polys[npoly].c[0], poly->coeff2);
				polys[npoly].poly->alg.degree = (uint32_t)deg;
				npoly++;
			}
			else
			{
				// degree does not divide the exponent, try increasing the exponent
				int inc = (deg - e % deg);
				me = (e + inc) / deg;
				mpz_set_si(m, b);
				mpz_pow_ui(m, m, (unsigned long)me);
				// remember the base and exponent
				mpz_set_si(polys[npoly].base1, b);
				polys[npoly].exp1 = me;
				mpz_set_si(polys[npoly].base2, 1);
				polys[npoly].exp2 = 1;
				d = mpz_get_d(m);
				d = log10(d) * (double)deg;
				mpz_set_si(cd, b2);
				mpz_pow_ui(cd, cd, (unsigned long)inc);
				mpz_mul_si(cd, cd, poly->coeff1);
				mpz_set_si(c0, b);
				mpz_pow_ui(c0, c0, (unsigned long)inc);
				mpz_mul_si(c0, c0, poly->coeff2);
				//cd = (int64_t)pow((double)b2, inc) * poly->coeff1;
				//c0 = (int64_t)pow((double)b, inc) * poly->coeff2;
				skew = pow(fabs(mpz_get_d(c0)) / mpz_get_d(cd), 1. / (double)deg);
				mpz_set(polys[npoly].n, poly->n);
				polys[npoly].difficulty = d;
				polys[npoly].poly->skew = skew;
				mpz_set(polys[npoly].c[deg], cd);
				mpz_set(polys[npoly].c[0], c0);
				polys[npoly].poly->alg.degree = (uint32_t)deg;
				npoly++;

				//gmp_printf("increase %d: %ld*(%d^%d)^%d + %ld (m = %Zd)\n", 
				//	e, cd, b, me, deg, c0, m);

				// and decreasing the exponent
				inc = e % deg;
				me = (e - inc) / deg;
				mpz_set_si(m, b);
				mpz_pow_ui(m, m, (unsigned long)me);
				// remember the base and exponent
				mpz_set_si(polys[npoly].base1, b);
				polys[npoly].exp1 = me;
				mpz_set_si(polys[npoly].base2, 1);
				polys[npoly].exp2 = 1;
				d = mpz_get_d(m);
				d = log10(d) * (double)deg + log10(pow((double)b, inc));
				mpz_set_si(cd, b);
				mpz_pow_ui(cd, cd, (unsigned long)inc);
				mpz_mul_si(cd, cd, poly->coeff1);
				mpz_set_si(c0, b2);
				mpz_pow_ui(c0, c0, (unsigned long)inc);
				mpz_mul_si(c0, c0, poly->coeff2);
				//cd = (int64_t)pow((double)b, inc) * poly->coeff1;
				//c0 = (int64_t)pow((double)b2, inc) * poly->coeff2;
				skew = pow(fabs(mpz_get_d(c0)) / mpz_get_d(cd), 1. / (double)deg);
				// leading coefficient contributes to the difficulty
				//d += log10((double)cd);
				mpz_set(polys[npoly].n, poly->n);
				polys[npoly].difficulty = d;
				polys[npoly].poly->skew = skew;
				mpz_set(polys[npoly].c[deg], cd);
				mpz_set(polys[npoly].c[0], c0);
				polys[npoly].poly->alg.degree = (uint32_t)deg;
				npoly++;

				//gmp_printf("decrease %d: %ld*(%d^%d)^%d + %ld (m = %Zd)\n", 
				//	e, cd, b, me, deg, c0, m);

				// and playing with composite bases
				if (numf > 1)
				{
					int j;

					// multiply by powers of each factor individually to get that 
					// factor to a multiple of degree
					for (j = 0; j < numf; j++)
					{
						int k, i1, i2, bb;

						// unique factors...
						if (j > 0)
							if (f_in[j] == f_in[j - 1])
								continue;

						// move it up
						i1 = (deg - e % deg);
						mpz_set_si(c0, f_in[j]);
						mpz_pow_ui(c0, c0, (unsigned long)i1);
						mpz_mul_si(c0, c0, poly->coeff2);
						//c0 = pow((double)f[j], i1) * poly->coeff2;
						// since we moved the current factor up, move the other factors down
						// otherwise this would be the same as moving the whole composite base up.
						// also move the second term up...
						//cd = pow((double)b2, i1) * poly->coeff1;
						mpz_set_si(cd, b2);
						mpz_pow_ui(cd, cd, (unsigned long)i1);
						mpz_mul_si(cd, cd, poly->coeff1);
						
						bb = 1;
						i2 = e % deg;
						for (k = 0; k < numf; k++)
						{
							if (k == j) continue;
							//cd *= pow((double)f[k], i2);
							mpz_set_ui(gtmp, (unsigned long)f_in[k]);
							mpz_pow_ui(gtmp, gtmp, (unsigned long)i2);
							mpz_mul(cd, cd, gtmp);
							bb *= f_in[k];
						}
						// m is now a mix of powers of factors of b.
						// here is the contribution of the factor we increased
						me = (e + i1) / deg;
						mpz_set_si(m, f_in[j]);
						mpz_pow_ui(m, m, (unsigned long)me);
						// remember the base and exponent
						mpz_set_si(polys[npoly].base1, f_in[j]);
						polys[npoly].exp1 = me;
						// here is the contribution of the factors we decreased
						me = (e - i2) / deg;
						mpz_set_si(n, bb);
						mpz_pow_ui(n, n, (unsigned long)me);
						// remember the base and exponent
						mpz_set_si(polys[npoly].base2, bb);
						polys[npoly].exp2 = me;
						// combine them and compute the base difficulty
						mpz_mul(m, m, n);
						d = mpz_get_d(m);
						d = log10(d) * (double)deg;
						// the power we moved up appears in the constant term and the powers we moved 
						// down appear as a coefficient to the high order term and thus contribute
						// to the difficulty.
						d += log10(mpz_get_d(cd));
						skew = pow(fabs(mpz_get_d(c0)) / mpz_get_d(cd), 1. / (double)deg);
						mpz_set(polys[npoly].n, poly->n);
						polys[npoly].difficulty = d;
						polys[npoly].poly->skew = skew;
						mpz_set(polys[npoly].c[deg], cd);
						mpz_set(polys[npoly].c[0], c0);
						mpz_set(polys[npoly].poly->m, m);
						polys[npoly].poly->alg.degree = (uint32_t)deg;
						npoly++;

						// move it down
						i1 = e % deg;
						mpz_set_si(cd, f_in[j]);
						mpz_pow_ui(cd, cd, (unsigned long)i1);
						mpz_mul_si(cd, cd, poly->coeff1);
						//cd = pow((double)f[j], i1) * poly->coeff1;
						// since we moved the current factor down, move the other factors up
						// otherwise this would be the same as moving the whole composite base down.
						//c0 = pow((double)b2, i1) * poly->coeff2;
						mpz_set_si(c0, b2);
						mpz_pow_ui(c0, c0, (unsigned long)i1);
						mpz_mul_si(c0, c0, poly->coeff2);

						bb = 1;
						i2 = (deg - e % deg);
						for (k = 0; k < numf; k++)
						{
							if (k == j) continue;
							//c0 *= pow((double)f[k], i2);
							mpz_set_ui(gtmp, (unsigned long)f_in[k]);
							mpz_pow_ui(gtmp, gtmp, (unsigned long)i2);
							mpz_mul(c0, c0, gtmp);
							bb *= f_in[k];
						}
						// m is now a mix of powers of factors of b.
						// here is the contribution of the factor we increased
						me = (e - i1) / deg;
						mpz_set_si(m, f_in[j]);
						mpz_pow_ui(m, m, (unsigned long)me);
						// remember the base and exponent
						mpz_set_si(polys[npoly].base1, f_in[j]);
						polys[npoly].exp1 = me;
						// here is the contribution of the factors we decreased
						me = (e + i2) / deg;
						mpz_set_si(n, bb);
						mpz_pow_ui(n, n, (unsigned long)me);
						// remember the base and exponent
						mpz_set_si(polys[npoly].base2, bb);
						polys[npoly].exp2 = me;
						// combine them and compute the base difficulty
						mpz_mul(m, m, n);
						d = mpz_get_d(m);
						d = log10(d) * (double)deg;
						// the power we moved up appears in the constant term and the powers we moved 
						// down appear as a coefficient to the high order term and thus contribute
						// to the difficulty.
						d += log10(mpz_get_d(cd));
						skew = pow(fabs(mpz_get_d(c0)) / mpz_get_d(cd), 1. / (double)deg);
						mpz_set(polys[npoly].n, poly->n);
						polys[npoly].difficulty = d;
						polys[npoly].poly->skew = skew;
						mpz_set(polys[npoly].c[deg], cd);
						mpz_set(polys[npoly].c[0], c0);
						mpz_set(polys[npoly].poly->m, m);
						polys[npoly].poly->alg.degree = (uint32_t)deg;
						npoly++;
					} // loop over factors of base
				} // composite base?
			} // degree divides exponent?
		} // for each degree

		// record how many polys this base actually generated (depends on whether the exp
		// is divisible by any of the various degrees or not)
		// this matters because we need the actual number of polys for this base
		// to use as an offset into the other base's polynomials below...
		if (base == 0)
			nump1 = npoly;
		else
			nump2 = npoly - nump1;
	} // for each base (x, y)

	apoly = nump1 * nump2;

	if (fobj->VFLAG > 1)
	{
		printf("gen: actual polys = %d, %d, total actual polys = %d\n", nump1, nump2, apoly);
	}

	final_polys = (snfs_t*)malloc((size_t)apoly * sizeof(snfs_t));
	for (i = 0; i < apoly; i++)
	{
		snfs_init(&final_polys[i]);
	}

	if (fobj->VFLAG > 1)
	{
		printf("\ngen: ========================================================\n"
			"gen: considering the following polynomials:\n"
			"gen: ========================================================\n\n");
	}

	// now mix together the possible forms of x^y + 1 and 1 + y^x	
	npoly = 0;
	avg_diff = 0.;
	for (i = 0; i < nump1; i++)
	{
		snfs_t* p1, * p2;

		p1 = &polys[i];
		for (j = 0; j < nump2; j++)
		{
			p2 = &polys[nump1 + j];

			// don't mix degrees.
			if (p1->poly->alg.degree != p2->poly->alg.degree)
				continue;

			deg = (int)p1->poly->alg.degree;

			//cd = mpz_get_si(p1->c[deg]) * mpz_get_si(p2->c[0]);
			//c0 = mpz_get_si(p1->c[0]) * mpz_get_si(p2->c[deg]);
			mpz_mul(cd, p1->c[deg], p2->c[0]);
			mpz_mul(c0, p1->c[0], p2->c[deg]);

			// whichever of these is smaller can be the leading coefficient
			if (mpz_cmp(c0, cd) > 0) //(c0 > cd)
			{
				//gmp_printf("combined: %ld*x^%d + %ld\n", cd, deg, c0);
				//gmp_printf("poly->n: %Zd\n", poly->n);
				mpz_set(final_polys[npoly].n, poly->n);
				mpz_gcd(n, c0, cd);
				//mpz_set_si(final_polys[npoly].c[deg], cd / spGCD(c0, cd));
				//mpz_set_si(final_polys[npoly].c[0], c0 / spGCD(c0, cd));
				mpz_tdiv_q(cd, cd, n);
				mpz_tdiv_q(c0, c0, n);
				mpz_set(final_polys[npoly].c[deg], cd);
				mpz_set(final_polys[npoly].c[0], c0);

				final_polys[npoly].poly->skew = pow(
					fabs(mpz_get_d(final_polys[npoly].c[0])) / 
					mpz_get_d(final_polys[npoly].c[deg]), 1. / (double)deg);

				final_polys[npoly].poly->alg.degree = (uint32_t)deg;
				final_polys[npoly].difficulty = log(pow(2.71828, p1->difficulty) +
					pow(2.71828, p2->difficulty));

				// the algebraic poly f(z) is then cd*z^d + c0, where z = x^yd/y^xd
				// the rational poly g(z) is then -(y^xd)*z + (x^yd)
				// to handle composite bases, the first loop records the part that was raised and 
				// the part that was lowered separately
				mpz_set(final_polys[npoly].poly->rat.coeff[1], p2->base1);
				mpz_pow_ui(final_polys[npoly].poly->rat.coeff[1],
					final_polys[npoly].poly->rat.coeff[1], (unsigned long)p2->exp1);
				mpz_set(n, p2->base2);
				mpz_pow_ui(n, n, (unsigned long)p2->exp2);
				mpz_mul(final_polys[npoly].poly->rat.coeff[1], 
					final_polys[npoly].poly->rat.coeff[1], n);
				//gmp_printf("r[1]: %Zd^%d*%Zd^%d\n", p2->base1, p2->exp1, p2->base2, p2->exp2);

				mpz_set(final_polys[npoly].poly->rat.coeff[0], p1->base1);
				mpz_pow_ui(final_polys[npoly].poly->rat.coeff[0],
					final_polys[npoly].poly->rat.coeff[0], (unsigned long)p1->exp1);
				mpz_set(n, p1->base2);
				mpz_pow_ui(n, n, (unsigned long)p1->exp2);
				mpz_mul(final_polys[npoly].poly->rat.coeff[0], 
					final_polys[npoly].poly->rat.coeff[0], n);
				//gmp_printf("r[0]: %Zd^%d*%Zd^%d\n", p1->base1, p1->exp1, p1->base2, p1->exp2);

				mpz_gcd(n, final_polys[npoly].poly->rat.coeff[0], 
					final_polys[npoly].poly->rat.coeff[1]);
				//gmp_printf("gcd(r[0],r[1]) = %Zd\n", n);
				final_polys[npoly].difficulty -= log10(mpz_get_d(n)) * deg;
				mpz_tdiv_q(final_polys[npoly].poly->rat.coeff[0], 
					final_polys[npoly].poly->rat.coeff[0], n);
				mpz_tdiv_q(final_polys[npoly].poly->rat.coeff[1], 
					final_polys[npoly].poly->rat.coeff[1], n);

				mpz_set(final_polys[npoly].poly->m, final_polys[npoly].poly->rat.coeff[0]);
				mpz_invert(n, final_polys[npoly].poly->rat.coeff[1], final_polys[npoly].n);
				mpz_mul(final_polys[npoly].poly->m, final_polys[npoly].poly->m, n);
				mpz_mod(final_polys[npoly].poly->m, final_polys[npoly].poly->m, final_polys[npoly].n);
				//gmp_printf("m = (%Zd^-1 * %Zd) = %Zd\n", final_polys[npoly].poly->rat.coeff[1],
				//	final_polys[npoly].poly->rat.coeff[0], final_polys[npoly].poly->m);
				mpz_neg(final_polys[npoly].poly->rat.coeff[1], final_polys[npoly].poly->rat.coeff[1]);
				//gmp_printf("r: %Zd * x + %Zd\n", final_polys[npoly].poly->rat.coeff[1],
				//	final_polys[npoly].poly->rat.coeff[0]);
			}
			else
			{
				//gmp_printf("combined: %ld*x^%d + %ld\n", c0, deg, cd);
				//gmp_printf("poly->n: %Zd\n", poly->n);
				mpz_set(final_polys[npoly].n, poly->n);
				mpz_gcd(gtmp, c0, cd);
				mpz_tdiv_q(cd, cd, gtmp);
				mpz_tdiv_q(c0, c0, gtmp);
				mpz_set(final_polys[npoly].c[deg], c0);
				mpz_set(final_polys[npoly].c[0], cd);
				//mpz_set_si(final_polys[npoly].c[deg], c0 / spGCD(c0, cd));
				//mpz_set_si(final_polys[npoly].c[0], cd / spGCD(c0, cd));
				final_polys[npoly].poly->skew = pow(
					fabs(mpz_get_d(final_polys[npoly].c[0])) / mpz_get_d(final_polys[npoly].c[deg]), 1. / (double)deg);
				final_polys[npoly].poly->alg.degree = (uint32_t)deg;
				final_polys[npoly].difficulty = log(pow(2.71828, p1->difficulty) + pow(2.71828, p2->difficulty));

				// the algebraic poly f(z) is then cd*z^d + c0, where z = y^xd/x^yd
				// the rational poly g(z) is then -(x^yd)*z + (y^xd)
				// to handle composite bases, the first loop records the part that was raised and 
				// the part that was lowered separately
				mpz_set(final_polys[npoly].poly->rat.coeff[1], p1->base1);
				mpz_pow_ui(final_polys[npoly].poly->rat.coeff[1],
					final_polys[npoly].poly->rat.coeff[1], (unsigned long)p1->exp1);
				mpz_set(n, p1->base2);
				mpz_pow_ui(n, n, (unsigned long)p1->exp2);
				mpz_mul(final_polys[npoly].poly->rat.coeff[1], final_polys[npoly].poly->rat.coeff[1], n);
				//gmp_printf("r[1]: %Zd^%d*%Zd^%d\n", p1->base1, p1->exp1, p1->base2, p1->exp2);

				mpz_set(final_polys[npoly].poly->rat.coeff[0], p2->base1);
				mpz_pow_ui(final_polys[npoly].poly->rat.coeff[0],
					final_polys[npoly].poly->rat.coeff[0], (unsigned long)p2->exp1);
				mpz_set(n, p2->base2);
				mpz_pow_ui(n, n, (unsigned long)p2->exp2);
				mpz_mul(final_polys[npoly].poly->rat.coeff[0], final_polys[npoly].poly->rat.coeff[0], n);
				//gmp_printf("r[0]: %Zd^%d*%Zd^%d\n", p2->base1, p2->exp1, p2->base2, p2->exp2);

				mpz_gcd(n, final_polys[npoly].poly->rat.coeff[0], final_polys[npoly].poly->rat.coeff[1]);
				final_polys[npoly].difficulty -= log10(mpz_get_d(n)) * deg;
				mpz_tdiv_q(final_polys[npoly].poly->rat.coeff[0], final_polys[npoly].poly->rat.coeff[0], n);
				mpz_tdiv_q(final_polys[npoly].poly->rat.coeff[1], final_polys[npoly].poly->rat.coeff[1], n);
				
				mpz_set(final_polys[npoly].poly->m, final_polys[npoly].poly->rat.coeff[0]);
				mpz_invert(n, final_polys[npoly].poly->rat.coeff[1], final_polys[npoly].n);
				mpz_mul(final_polys[npoly].poly->m, final_polys[npoly].poly->m, n);
				mpz_mod(final_polys[npoly].poly->m, final_polys[npoly].poly->m, final_polys[npoly].n);
				//gmp_printf("m = (%Zd^-1 * %Zd) = %Zd\n", final_polys[npoly].poly->rat.coeff[1],
				//	final_polys[npoly].poly->rat.coeff[0], final_polys[npoly].poly->m);
				mpz_neg(final_polys[npoly].poly->rat.coeff[1], final_polys[npoly].poly->rat.coeff[1]);
				//gmp_printf("r: %Zd * x + %Zd\n", final_polys[npoly].poly->rat.coeff[1],
				//	final_polys[npoly].poly->rat.coeff[0]);
			}

			final_polys[npoly].difficulty += log10(mpz_get_d(final_polys[npoly].c[deg]));

			// copy algebraic form
			mpz_set_si(final_polys[npoly].base1, x); final_polys[npoly].exp1 = y;
			mpz_set_si(final_polys[npoly].base2, y); final_polys[npoly].exp2 = x;
			final_polys[npoly].form_type = SNFS_XYYXF;

			// check correctness and evaluate
			check_poly(&final_polys[npoly], fobj->VFLAG);
			approx_norms(&final_polys[npoly]);

			// be a little smarter about what degrees we consider
			if (final_polys[npoly].difficulty < 120)
			{
				if (deg == 6)
					final_polys[npoly].valid = 0;
				else
					avg_diff += final_polys[npoly].difficulty;
			}
			else if (final_polys[npoly].difficulty < 170)
			{
				if (deg == 6)
					final_polys[npoly].valid = 0;
				else
					avg_diff += final_polys[npoly].difficulty;
			}
			else if (final_polys[npoly].difficulty < 220)
			{
				if (deg == 4)
					final_polys[npoly].valid = 0;
				else
					avg_diff += final_polys[npoly].difficulty;
			}
			else
			{
				if (deg == 4)
					final_polys[npoly].valid = 0;
				else
					avg_diff += final_polys[npoly].difficulty;
			}

			if (final_polys[npoly].valid)
			{
				if (fobj->VFLAG > 1) print_snfs(&final_polys[npoly], stdout);
				npoly++;
			}
			else
			{
				snfs_clear(&final_polys[npoly]);
				snfs_init(&final_polys[npoly]);
			}
		}
	}

	// be a little smarter about what degrees we consider
	avg_diff /= (double)npoly;
	if (avg_diff < 120)
	{
		if (deg == 6)
			final_polys[npoly].valid = 0;
		fobj->nfs_obj.pref_degree = 4;
		fobj->nfs_obj.alt_degree = 5;
	}
	else if (avg_diff < 170)
	{
		if (deg == 6)
			final_polys[npoly].valid = 0;
		fobj->nfs_obj.pref_degree = 5;
		fobj->nfs_obj.alt_degree = 4;
	}
	else if (avg_diff < 220)
	{
		if (deg == 4)
			final_polys[npoly].valid = 0;
		fobj->nfs_obj.pref_degree = 5;
		fobj->nfs_obj.alt_degree = 6;
	}
	else
	{
		if (deg == 4)
			final_polys[npoly].valid = 0;
		fobj->nfs_obj.pref_degree = 6;
		fobj->nfs_obj.alt_degree = 5;
	}

	if (fobj->VFLAG > 0)
	{
		printf("gen: generated %d polynomials: average difficulty = %1.2f, preferred degree = %d, alternate degree = %d\n",
			npoly, avg_diff, fobj->nfs_obj.pref_degree, fobj->nfs_obj.alt_degree);
		fflush(stdout);
	}

	// clean up
	for (i = 0; i < alloc_base_poly; i++)
	{
		snfs_clear(&polys[i]);
	}
	free(polys);

	for (i = npoly; i < apoly; i++)
	{
		snfs_clear(&final_polys[i]);
	}

	mpz_clear(n);
	mpz_clear(m);
	mpz_clear(c0);
	mpz_clear(cd);
	mpz_clear(gtmp);

	*npolys = npoly;
	return final_polys;
}
