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
#include "arith/lll.h"
#include <limits.h>
#include <math.h>

// ---------------------------------------------------------------------------
// SNFS polynomials for Lucas and Fibonacci numbers.
//
// Notation: phi, psi = (1 +/- sqrt(5))/2, phi*psi = -1,
//   L(n) = phi^n + psi^n,  F(n) = (phi^n - psi^n)/sqrt(5).
// The target is L(j) (form coeff2 > 0) or F(j) (coeff2 < 0), j = exp1, after
// remove_algebraic_factors() has reduced the input to the primitive piece
// Phi_2j(phi,psi) (Lucas) or Phi_j(phi,psi) (Fibonacci) and canonicalized j.
//
// Family A, j = m*k (the L(mk) construction).  With x = phi^k, Q = (-1)^k:
//   x + Q/x = L(k), so  L(mk) = D_m(L(k), Q)  and  F(mk)/F(k) = U_m(L(k), Q),
// where D_m, U_m are the Dickson polynomials of the first and second kind:
//   D_0 = 2, D_1 = y;  U_0 = 0, U_1 = 1;  X_{m+1} = y X_m - Q X_{m-1}.
// Their coefficients are small and the root L(k) is an integer, so
//   f(y) = G_m(y),  g(y) = y - L(k)
// is an SNFS pair.  The algebraic factors L(mk/t) (t odd) resp. F(mk/t) are
// removed exactly as for b^n +/- 1:
//   Lucas:     G_m = prod_{t | rad_odd(m)} D_{m/t}^mu(t),  deg = m prod_{p|m, p odd}(1 - 1/p)
//   Fibonacci: G_m = prod_{t | rad(m)}     U_{m/t}^mu(t),  deg = phi(m)
// G_m is even in y (for m > 1 with an odd prime, and for all even m), so it is
// also a polynomial of half the degree in z = y^2 with root L(k)^2.
// Every divisor m of j gives candidates of degree 4..8 in y or z.
//
// Family B, any j = m*k + r (small r != 0, m = 4, 5, 6): with A = L(k), B = F(k),
// phi^k = (A + B sqrt5)/2 and phi^r = (L(r) + F(r) sqrt5)/2, so
//   2^m L(j) = rational part of    (L(r) + F(r) s)(A + B s)^m,   s = sqrt(5)
//   2^m F(j) = coefficient of s in (L(r) + F(r) s)(A + B s)^m
// which is a homogeneous form in (A, B).  Substituting A = 2C - B with
// C = F(k+1) and removing the content (2^m) gives a degree-m polynomial
// with small coefficients and root F(k+1)/F(k):
//   f(X) = sum_e G_e X^e,  g(X) = F(k) X - F(k+1).
// This works for prime j, where family A has nothing.  (For F(5k+r), r = 1 it
// is the quintic x^5 + 10x^3 - 10x^2 + 10x - 3 used before.)
// ---------------------------------------------------------------------------

typedef struct { int deg; int alloc; mpz_t* c; } lpoly_t;     // c[i]: coeff of y^i

void find_lucas_form(mpz_t n, snfs_t* form, int verbose, char* flogname)
{
	// detect if the input divides a Lucas number L(i) or a Fibonacci number
	// F(i), for i < 1500 (about 1040 bits).  Run the recurrence mod n and take
	// the smallest i with L(i) == 0 or F(i) == 0 mod n.  (n | L(j) implies
	// n | F(2j), so scanning i upward finds the Lucas form first; n | F(i)
	// with i even and n | L(i/2) is likewise found as L(i/2).)
	//
	// Encoding of the form, chosen so that the cyclotomic machinery for
	// x^e +/- 1 applies (L(e) ~ "+", F(e) ~ "-", see remove_algebraic_factors):
	//   form_type = SNFS_LUCAS, exp1 = i, coeff1 = 1,
	//   coeff2 = +1 for L(i), -1 for F(i), base1 = base2 = 1.
	mpz_t F0, F1, t;
	int i;

	if (mpz_cmp_ui(n, 1000) <= 0)
		return;

	mpz_init(F0);		// F(i) mod n
	mpz_init(F1);		// F(i+1) mod n
	mpz_init(t);

	mpz_set_ui(F0, 1);	// F(1)
	mpz_set_ui(F1, 1);	// F(2)

	for (i = 1; i < 1500; i++)
	{
		// L(i) = 2*F(i+1) - F(i)
		mpz_mul_2exp(t, F1, 1);
		mpz_sub(t, t, F0);
		mpz_mod(t, t, n);

		if (mpz_sgn(t) == 0)
		{
			if (verbose >= 0) printf("nfs: input divides L(%d)\n", i);
			logprint_oc(flogname, "a", "nfs: input divides L(%d)\n", i);
			form->coeff2 = 1;
			break;
		}

		if ((mpz_sgn(F0) == 0) && (i > 2))
		{
			if (verbose >= 0) printf("nfs: input divides F(%d)\n", i);
			logprint_oc(flogname, "a", "nfs: input divides F(%d)\n", i);
			form->coeff2 = -1;
			break;
		}

		// advance: F(i+2) = F(i+1) + F(i)
		mpz_add(t, F0, F1);
		mpz_mod(t, t, n);
		mpz_set(F0, F1);
		mpz_set(F1, t);
	}

	if (i < 1500)
	{
		form->form_type = SNFS_LUCAS;
		form->coeff1 = 1;
		form->exp1 = i;
		form->exp2 = 0;
		mpz_set_ui(form->base1, 1);
		mpz_set_ui(form->base2, 1);
		mpz_set(form->n, n);
	}

	mpz_clear(F0);
	mpz_clear(F1);
	mpz_clear(t);

	return;
}


// ****************************************************************************************
// The next set of functions are from Phi version 1.0
// ****************************************************************************************
void find_primitive_factor_lucas(fact_obj_t* fobj, snfs_t* poly, uint64_t* primes, uint64_t num_p, int VFLAG)
{
	// factor the exponent.  The algebraic reductions yafu knows how to handle are
	// for cunningham and homogenous cunningham inputs where the exponent is in
	// the exp1 field.
	int e = poly->exp1;
	int f[32];
	int nf, i, j, k, m, mult;
	// ranks of factors - we support up to 3 distinct odd factors of e
	int franks[4][32];		// and beans
	// and counts of the factors in each rank
	int cranks[4];			// doesn't that make you happy?   <-- bonus points if you get this...
	int nr, mrank;
	mpz_t n, term, t;

	mpz_set_ui(poly->primitive, 1);

	nf = tdiv_int(e, f, primes, num_p);

	for (i = 0; i < 4; i++)
		cranks[i] = 0;

	// now arrange the factors into ranks of combinations of unique, distinct, and odd factors.
	// rank 0 is always 1
	franks[0][0] = 1;
	cranks[0] = 1;

	if (VFLAG > 2) printf("gen: finding primitive factor of exponent %d\n", e);
	// rank 1 is a list of the distinct odd factors.
	j = 0;
	if (VFLAG > 2) printf("gen: rank 1 terms: ");
	for (i = 0; i < nf; i++)
	{
		if (f[i] & 0x1)
		{
			// odd
			if (j == 0 || f[i] != franks[1][j - 1])
			{
				// distinct
				franks[1][j++] = f[i];
				if (VFLAG > 2) printf("%d ", f[i]);
			}
		}
	}
	if (VFLAG > 2) printf("\n");
	cranks[1] = j;
	nr = j + 1;

	if (j > 3)
	{
		printf("gen: too many distinct odd factors in exponent!\n");
		exit(1);
	}

	// ranks 2...nf build on the first rank combinatorially.
	// knuth, of course, has a lot to say on enumerating combinations:
	// http://www.cs.utsa.edu/~wagner/knuth/fasc3a.pdf
	// in which algorithm T might be sufficient since e shouldn't have too many
	// factors.
	// but since e shouldn't have too many factors and I don't feel like implementing
	// algorithm T from that reference right now, I will proceed to hardcode a bunch of
	// simple loops.
	// here is the second rank, if necessary
	if (cranks[1] == 2)
	{
		franks[2][0] = franks[1][0] * franks[1][1];
		cranks[2] = 1;
		if (VFLAG > 2) printf("gen: rank 2 term: %d\n", franks[2][0]);
	}
	else if (cranks[1] == 3)
	{
		// combinations of 2 primes
		m = 0;
		if (VFLAG > 2) printf("gen: rank 2 terms: ");
		for (j = 0; j < cranks[1] - 1; j++)
		{
			for (k = j + 1; k < cranks[1]; k++)
			{
				franks[2][m++] = franks[1][j] * franks[1][k];
				if (VFLAG > 2) printf("%d ", franks[2][m - 1]);
			}
		}
		cranks[2] = m;
		if (VFLAG > 2) printf("\n");

		// combinations of 3 primes
		franks[3][0] = franks[1][0] * franks[1][1] * franks[1][2];
		cranks[3] = 1;
		if (VFLAG > 2) printf("gen: rank 3 term: %d\n", franks[3][0]);
	}

	// for exponents with repeated or even factors, find the multiplier
	mult = e;
	for (i = 0; i < cranks[1]; i++)
		mult /= franks[1][i];
	if (VFLAG > 2) printf("gen: base exponent multiplier: %d\n", mult);

	// form the primitive factor, following the rank system of
	// http://home.earthlink.net/~elevensmooth/MathFAQ.html#PrimDistinct
	mpz_init(n);
	mpz_set_ui(n, 1);
	mpz_init(term);
	mpz_init(t);
	if ((nr & 0x1) == 1)
		mrank = 0;
	else
		mrank = 1;
	for (i = nr - 1; i >= 0; i--)
	{
		char c;
		if ((i & 0x1) == mrank)
		{
			// multiply by every other rank - do this before the division
			for (j = 0; j < cranks[i]; j++)
			{
				if (poly->form_type == SNFS_H_CUNNINGHAM)
				{
					mpz_set(term, poly->base1);
					mpz_pow_ui(term, term, (unsigned long)(franks[i][j] * mult));
					mpz_set(t, poly->base2);
					mpz_pow_ui(t, t, (unsigned long)(franks[i][j] * mult));
					if (poly->coeff2 < 0) {
						mpz_sub(term, term, t); c = '-';
					}
					else {
						mpz_add(term, term, t); c = '+';
					}
					if (VFLAG > 2) gmp_printf("gen: multiplying by %Zd^%d %c %Zd^%d = %Zd\n",
						poly->base1, franks[i][j] * mult, c, poly->base2, franks[i][j] * mult, term);

				}
				else
				{
					mpz_set(term, poly->base1);
					mpz_pow_ui(term, term, (unsigned long)(franks[i][j] * mult));
					if (poly->coeff2 < 0) {
						mpz_sub_ui(term, term, 1); c = '-';
					}
					else {
						mpz_add_ui(term, term, 1); c = '+';
					}
					if (VFLAG > 2) gmp_printf("gen: multiplying by %Zd^%d %c 1 = %Zd\n",
						poly->base1, franks[i][j] * mult, c, term);
				}
				mpz_mul(n, n, term);
			}
		}
	}
	for (i = nr - 1; i >= 0; i--)
	{
		char c;
		if ((i & 0x1) == (!mrank))
		{
			// divide by every other rank
			for (j = 0; j < cranks[i]; j++)
			{
				if (poly->form_type == SNFS_H_CUNNINGHAM)
				{
					mpz_set(term, poly->base1);
					mpz_pow_ui(term, term, (unsigned long)(franks[i][j] * mult));
					mpz_set(t, poly->base2);
					mpz_pow_ui(t, t, (unsigned long)(franks[i][j] * mult));
					if (poly->coeff2 < 0) {
						mpz_sub(term, term, t); c = '-';
					}
					else {
						mpz_add(term, term, t); c = '+';
					}
					if (VFLAG > 2) gmp_printf("gen: dividing by %Zd^%d %c %Zd^%d = %Zd\n",
						poly->base1, franks[i][j] * mult, c, poly->base2, franks[i][j] * mult, term);
				}
				else
				{
					mpz_set(term, poly->base1);
					mpz_pow_ui(term, term, (unsigned long)(franks[i][j] * mult));
					if (poly->coeff2 < 0) {
						mpz_sub_ui(term, term, 1); c = '-';
					}
					else {
						mpz_add_ui(term, term, 1); c = '+';
					}
					if (VFLAG > 2) gmp_printf("gen: dividing by %Zd^%d %c 1 = %Zd\n",
						poly->base1, franks[i][j] * mult, c, term);
				}
				mpz_mod(t, n, term);
				if (mpz_cmp_ui(t, 0) != 0) printf("gen: error, term doesn't divide n!\n");
				mpz_tdiv_q(n, n, term);

				if (fobj->autofact_obj.autofact_active)
				{
					// does this term divide the input we are trying to autofactor?
					mpz_gcd(t, fobj->nfs_obj.gmp_n, term);
					if ((mpz_cmp_ui(t, 1) > 0) && (mpz_cmp(t, fobj->nfs_obj.gmp_n) < 0))
					{
						if (VFLAG > 2)
						{
							gmp_printf("gen: adding factor %Zd of autofactor input %Zd to factor list (gcd of term %Zd)\n",
								t, fobj->nfs_obj.gmp_n, term);
						}
						add_to_factor_list(fobj->factors, t, fobj->VFLAG, fobj->NUM_WITNESSES, 0);
						mpz_tdiv_q(fobj->nfs_obj.gmp_n, fobj->nfs_obj.gmp_n, t);
					}
				}
			}
		}
	}

	mpz_tdiv_r(poly->primitive, poly->n, n);
	if (mpz_cmp_ui(poly->primitive, 0) != 0)
	{
		// we found a primitive factor that doesn't divide our
		// input cofactor.  This primitive factor is therefore 
		// a factor of some larger power of the target polynomial
		// that we were supplied a smaller cofactor of.
		// see if any part of the discovered primitive factor can 
		// be used
		mpz_gcd(t, poly->n, n);
		if ((mpz_cmp_ui(t, 1) > 0) && (mpz_cmp(t, fobj->nfs_obj.gmp_n) < 0))
		{
			// GCD of the primitive factor we discovered and our input discovered
			// a divisor.  Is it ever possible that this divisor is not useful?
			// i.e., that if we divide it out, what we are left with is a no-longer-snfsable
			// number that is more difficult than the original SNFS-able input?
			// we can't know unless we *don't* divide it out and continue with SNFS
			// poly generation, and then later compare everything.  
			if (VFLAG > 0) gmp_printf("gen: found primitive cofactor %Zd \n", n);
			if (VFLAG > 0) gmp_printf("gen: found factor of input with GCD: %Zd\n", t);
			// keep the discovered factor
			mpz_set(poly->primitive, t);
			// and don't reduce the input polynomial.
			// this will cause gen_brent_poly (if that is our caller)
			// to deal with the factor
		}
		else
		{
			mpz_set(poly->primitive, t);
		}
	}
	else
	{
		mpz_set(poly->primitive, n);

		if (mpz_cmp(n, poly->n) < 0)
		{
			if (VFLAG > 0) gmp_printf("gen: found primitive cofactor < input number:\ngen: %Zd\n", n);
			mpz_set(poly->n, n);
		}
	}

	if (fobj->autofact_obj.autofact_active)
	{
		// does this term divide the input we are trying to autofactor?
		mpz_mod(t, fobj->nfs_obj.gmp_n, poly->primitive);
		if ((mpz_cmp_ui(t, 0) == 0) &&
			(mpz_cmp(poly->primitive, fobj->nfs_obj.gmp_n) < 0) &&
			(mpz_cmp_ui(poly->primitive, 1) > 0))
		{
			if (VFLAG > 2)
			{
				gmp_printf("gen: adding primitive factor %Zd of autofactor input %Zd to factor list\n",
					poly->primitive, fobj->nfs_obj.gmp_n);
			}
			add_to_factor_list(fobj->factors, poly->primitive, fobj->VFLAG, fobj->NUM_WITNESSES, 0);
			mpz_tdiv_q(fobj->nfs_obj.gmp_n, fobj->nfs_obj.gmp_n, poly->primitive);

		}
	}

	if (VFLAG > 2)
	{
		gmp_printf("gen: after find_primitive_factor, nfs_obj.gmp_n is now %Zd\n", fobj->nfs_obj.gmp_n);
	}

	// finally, if the base and exponent admit an Aurifeuillian form, add the two
	// factors if they divide the input.  We don't have code to build SNFS polys for
	// these, yet, but can still halve the size of the input and do qs/gnfs on those.
#undef NAURI
#define NAURI 10
	int auri_bases[NAURI] = { 2, 3, 6, 7, 10, 11, 12, 14, 15, 18 };
	int auri_m[NAURI] = { 4, 6, 12, 14, 20, 22, 6, 28, 30, 4 };
	int auri_c[NAURI] = { 2, 3, 6, 7, 10, 11, 3, 14, 15, 2 };
	int fterm_em[NAURI] = { 0, 2, 4, 2, 4, 2, 2, 4, 0, 0 };
	int fterm_ec[NAURI] = { 0, 1, 2, 1, 2, 1, 1, 2, 0, 0 };
	int c_num_terms[NAURI] = { 2, 2, 3, 4, 5, 6, 2, 7, 5, 2 };
	int d_num_terms[NAURI] = { 1, 1, 2, 3, 4, 5, 1, 6, 4, 1 };
	int cterm_em[NAURI][7] = {
		{ 2, 0, 0, 0, 0, 0, 0 },			// base 2
		{ 2, 0, 0, 0, 0, 0, 0 },			// base 3
		{ 4, 2, 0, 0, 0, 0, 0 },			// base 6
		{ 6, 4, 2, 0, 0, 0, 0 },			// base 7
		{ 8, 6, 4, 2, 0, 0, 0 },			// base 10
		{ 10, 8, 6, 4, 2, 0, 0 },			// base 11
		{ 2, 0, 0, 0, 0, 0, 0 },			// base 12
		{ 12, 10, 8, 6, 4, 2, 0 },	 		// base 14
		{ 8, 6, 4, 2, 0 },
		{ 2, 0 } };
	int cterm_ec[NAURI][7] = {
		{ 1, 0, 0, 0, 0, 0, 0 },
		{ 1, 0, 0, 0, 0, 0, 0 },
		{ 2, 1, 0, 0, 0, 0, 0 },
		{ 3, 2, 1, 0, 0, 0, 0 },
		{ 4, 3, 2, 1, 0, 0, 0 },
		{ 5, 4, 3, 2, 1, 0, 0 },
		{ 1, 0, 0, 0, 0, 0, 0 },
		{ 6, 5, 4, 3, 2, 1, 0 },
		{ 4, 3, 2, 1, 0 },
		{ 1, 0 } };
	int cterm_m[NAURI][7] = {
		{ 1, 1, 0, 0, 0, 0, 0 },
		{ 1, 1, 0, 0, 0, 0, 0 },
		{ 1, 3, 1, 0, 0, 0, 0 },
		{ 1, 3, 3, 1, 0, 0, 0 },
		{ 1, 5, 7, 5, 1, 0, 0 },
		{ 1, 5, -1, -1, 5, 1, 0 },
		{ 1, 1, 0, 0, 0, 0, 0 },
		{ 1, 7, 3, -7, 3, 7, 1 },
		{ 1, 8, 13, 8, 1 },
		{ 1, 1 } };
	int dterm_em[NAURI][6] = {
		{ 1, 0, 0, 0, 0, 0 },
		{ 1, 0, 0, 0, 0, 0 },
		{ 3, 1, 0, 0, 0, 0 },
		{ 5, 3, 1, 0, 0, 0 },
		{ 7, 5, 3, 1, 0, 0 },
		{ 9, 7, 5, 3, 1, 0 },
		{ 1, 0, 0, 0, 0, 0 },
		{ 11, 9, 7, 5, 3, 1 },
		{ 7, 5, 3, 1 },
		{ 1 } };
	int dterm_ec[NAURI][6] = {
		{ 1, 0, 0, 0, 0, 0 },
		{ 1, 0, 0, 0, 0, 0 },
		{ 2, 1, 0, 0, 0, 0 },
		{ 3, 2, 1, 0, 0, 0 },
		{ 4, 3, 2, 1, 0, 0 },
		{ 5, 4, 3, 2, 1, 0 },
		{ 0, 0, 0, 0, 0, 0 },
		{ 6, 5, 4, 3, 2, 1 },
		{ 4, 3, 2, 1 },
		{ 0 } };
	int dterm_m[NAURI][6] = {
		{ 1, 0, 0, 0, 0, 0 },
		{ 1, 0, 0, 0, 0, 0 },
		{ 1, 1, 0, 0, 0, 0 },
		{ 1, 1, 1, 0, 0, 0 },
		{ 1, 2, 2, 1, 0, 0 },
		{ 1, 1, -1, 1, 1, 0 },
		{ 6, 0, 0, 0, 0, 0 },
		{ 1, 2, -1, -1, 2, 1 },
		{ 1, 3, 3, 1 },
		{ 6 } };

	int base;
	int do_check = 0;
	mpz_t F, L, M, C, D;
	mpz_init(F);
	mpz_init(L);
	mpz_init(M);
	mpz_init(C);
	mpz_init(D);

	for (i = 0; i < NAURI; i++)
	{
		base = auri_bases[i];
		// printf("checking form %d^(%dk + %d)+1\n", base, auri_m[i], auri_c[i]);
		if (mpz_cmp_ui(poly->base1, (unsigned long)base) == 0)
		{
			if (((poly->exp1 - auri_c[i]) % auri_m[i]) == 0)
			{
				k = (poly->exp1 - auri_c[i]) / auri_m[i];
				mpz_set_ui(term, (unsigned long)base);
				mpz_pow_ui(F, term, (unsigned long)(fterm_em[i] * k + fterm_ec[i]));
				mpz_add_ui(F, F, 1);

				// build F, L, and M factors from the table here:
				// https://en.wikipedia.org/wiki/Aurifeuillean_factorization
				mpz_set_ui(C, 0);
				for (j = 0; j < c_num_terms[i]; j++)
				{
					mpz_set_ui(term, (unsigned long)base);
					mpz_pow_ui(term, term, (unsigned long)(cterm_em[i][j] * k + cterm_ec[i][j]));
					mpz_mul_si(term, term, cterm_m[i][j]);
					mpz_add(C, C, term);
				}
				mpz_set_ui(D, 0);
				for (j = 0; j < d_num_terms[i]; j++)
				{
					mpz_set_ui(term, (unsigned long)base);
					mpz_pow_ui(term, term, (unsigned long)(dterm_em[i][j] * k + dterm_ec[i][j]));
					mpz_mul_si(term, term, dterm_m[i][j]);
					mpz_add(D, D, term);
				}
				mpz_add(M, C, D);
				mpz_sub(L, C, D);
				do_check = 1;
				break;
			}
		}
	}

	if (do_check)
	{
		if (VFLAG > 2)
		{
			gmp_printf("gen: checking F-factor %Zd\n", F);
		}

		if (mpz_cmp_ui(F, 1) > 0)
		{
			mpz_gcd(t, fobj->nfs_obj.gmp_n, F);
			if ((mpz_cmp_ui(t, 1) > 0) &&
				(mpz_cmp(t, fobj->nfs_obj.gmp_n) < 0))
			{
				if (VFLAG > 2)
				{
					gmp_printf("gen: adding Aurifeuillian F-factor %Zd of autofactor input %Zd to factor list\n",
						t, fobj->nfs_obj.gmp_n);
				}
				else if (VFLAG >= 0)
				{
					gmp_printf("gen: found Aurifeuillian F-factor %Zd\n", t);
				}
				add_to_factor_list(fobj->factors, t, fobj->VFLAG, fobj->NUM_WITNESSES, 0);
				mpz_tdiv_q(fobj->nfs_obj.gmp_n, fobj->nfs_obj.gmp_n, t);
			}
		}

		if (VFLAG > 2)
		{
			gmp_printf("gen: checking M-factor %Zd\n", M);
		}

		mpz_gcd(t, fobj->nfs_obj.gmp_n, M);
		if ((mpz_cmp_ui(t, 1) > 0) &&
			(mpz_cmp(t, fobj->nfs_obj.gmp_n) < 0))
		{
			if (VFLAG > 2)
			{
				gmp_printf("gen: adding Aurifeuillian M-factor %Zd of autofactor input %Zd to factor list\n",
					t, fobj->nfs_obj.gmp_n);
			}
			else if (VFLAG >= 0)
			{
				gmp_printf("gen: found Aurifeuillian M-factor %Zd\n", t);
			}
			add_to_factor_list(fobj->factors, t, fobj->VFLAG, fobj->NUM_WITNESSES, 0);
			mpz_tdiv_q(fobj->nfs_obj.gmp_n, fobj->nfs_obj.gmp_n, t);
		}

		if (VFLAG > 2)
		{
			gmp_printf("gen: checking L-factor %Zd\n", L);
		}

		mpz_gcd(t, fobj->nfs_obj.gmp_n, L);
		if ((mpz_cmp_ui(t, 1) > 0) &&
			(mpz_cmp(t, fobj->nfs_obj.gmp_n) < 0))
		{
			if (VFLAG > 2)
			{
				gmp_printf("gen: adding Aurifeuillian L-factor %Zd of autofactor input %Zd to factor list\n",
					t, fobj->nfs_obj.gmp_n);
			}
			else if (VFLAG >= 0)
			{
				gmp_printf("gen: found Aurifeuillian l-factor %Zd\n", t);
			}
			add_to_factor_list(fobj->factors, t, fobj->VFLAG, fobj->NUM_WITNESSES, 0);
			mpz_tdiv_q(fobj->nfs_obj.gmp_n, fobj->nfs_obj.gmp_n, t);
		}

	}

	mpz_clear(F);
	mpz_clear(L);
	mpz_clear(M);
	mpz_clear(C);
	mpz_clear(D);
	mpz_clear(n);
	mpz_clear(term);
	mpz_clear(t);
	return;
}

static void lp_init(lpoly_t* p, int alloc)
{
	int i;
	p->alloc = alloc;
	p->deg = -1;
	p->c = (mpz_t*)malloc((size_t)alloc * sizeof(mpz_t));
	for (i = 0; i < alloc; i++)
		mpz_init(p->c[i]);
}

static void lp_clear(lpoly_t* p)
{
	int i;
	for (i = 0; i < p->alloc; i++)
		mpz_clear(p->c[i]);
	free(p->c);
	p->alloc = 0;
	p->deg = -1;
}

static void lp_norm(lpoly_t* p)
{
	while ((p->deg >= 0) && (mpz_sgn(p->c[p->deg]) == 0))
		p->deg--;
}

static void lp_set(lpoly_t* d, lpoly_t* s)
{
	int i;
	for (i = 0; i < d->alloc; i++)
	{
		if (i <= s->deg)
			mpz_set(d->c[i], s->c[i]);
		else
			mpz_set_ui(d->c[i], 0);
	}
	d->deg = s->deg;
}

// r = a * b (r must not alias a or b)
static void lp_mul(lpoly_t* r, lpoly_t* a, lpoly_t* b)
{
	int i, j;
	for (i = 0; i < r->alloc; i++)
		mpz_set_ui(r->c[i], 0);
	r->deg = -1;
	if ((a->deg < 0) || (b->deg < 0))
		return;
	for (i = 0; i <= a->deg; i++)
		for (j = 0; j <= b->deg; j++)
			mpz_addmul(r->c[i + j], a->c[i], b->c[j]);
	r->deg = a->deg + b->deg;
	lp_norm(r);
}

// q = a / b, exact, b monic or at least dividing exactly.  Returns 0 if inexact.
static int lp_divexact(lpoly_t* q, lpoly_t* a, lpoly_t* b)
{
	lpoly_t rem;
	int i, j, ok = 1;

	lp_init(&rem, a->alloc);
	lp_set(&rem, a);
	for (i = 0; i < q->alloc; i++)
		mpz_set_ui(q->c[i], 0);
	q->deg = a->deg - b->deg;

	for (i = a->deg - b->deg; i >= 0; i--)
	{
		if (!mpz_divisible_p(rem.c[i + b->deg], b->c[b->deg]))
		{
			ok = 0;
			break;
		}
		mpz_divexact(q->c[i], rem.c[i + b->deg], b->c[b->deg]);
		for (j = 0; j <= b->deg; j++)
			mpz_submul(rem.c[i + j], q->c[i], b->c[j]);
	}
	for (i = 0; ok && (i < rem.alloc); i++)
		if (mpz_sgn(rem.c[i]) != 0)
			ok = 0;

	lp_clear(&rem);
	lp_norm(q);
	return ok;
}

// Dickson polynomial of the first (kind 1, D_m) or second (kind 2, U_m) kind
// with parameter a = +/-1.  out must have alloc >= m + 2.
static void lp_dickson(lpoly_t* out, int m, int a, int kind)
{
	lpoly_t x0, x1, x2;
	int i, s;

	lp_init(&x0, m + 2);
	lp_init(&x1, m + 2);
	lp_init(&x2, m + 2);

	if (kind == 1)
	{
		mpz_set_ui(x0.c[0], 2); x0.deg = 0;
		mpz_set_ui(x1.c[1], 1); x1.deg = 1;
	}
	else
	{
		x0.deg = -1;
		mpz_set_ui(x1.c[0], 1); x1.deg = 0;
	}

	if (m == 0)
		lp_set(out, &x0);
	else
	{
		for (s = 1; s < m; s++)
		{
			// x2 = y*x1 - a*x0
			for (i = 0; i < x2.alloc; i++)
				mpz_set_ui(x2.c[i], 0);
			for (i = 0; i <= x1.deg; i++)
				mpz_set(x2.c[i + 1], x1.c[i]);
			for (i = 0; i <= x0.deg; i++)
			{
				if (a > 0)
					mpz_sub(x2.c[i], x2.c[i], x0.c[i]);
				else
					mpz_add(x2.c[i], x2.c[i], x0.c[i]);
			}
			x2.deg = x1.deg + 1;
			lp_norm(&x2);
			lp_set(&x0, &x1);
			lp_set(&x1, &x2);
		}
		lp_set(out, &x1);
	}

	lp_clear(&x0);
	lp_clear(&x1);
	lp_clear(&x2);
}

// distinct prime factors of m (odd ones only if odd_only); returns the count
static int luc_primes(int m, int* p, int odd_only)
{
	int q, np = 0;
	for (q = 2; q * q <= m; q++)
	{
		if ((m % q) == 0)
		{
			if (!(odd_only && (q == 2)))
				p[np++] = q;
			while ((m % q) == 0)
				m /= q;
		}
	}
	if ((m > 1) && !(odd_only && (m == 2)))
		p[np++] = m;
	return np;
}

// the primitive Dickson polynomial G_m (see above); returns its degree or -1
static int luc_prim_poly(lpoly_t* out, int m, int a, int lucas)
{
	int p[8], np, sub, i, t, ok;
	lpoly_t num, den, tmp, dk;
	int alloc = 2 * m + 4;

	np = luc_primes(m, p, lucas);

	lp_init(&num, alloc);
	lp_init(&den, alloc);
	lp_init(&tmp, alloc);
	lp_init(&dk, alloc);
	mpz_set_ui(num.c[0], 1); num.deg = 0;
	mpz_set_ui(den.c[0], 1); den.deg = 0;

	for (sub = 0; sub < (1 << np); sub++)
	{
		int bits = 0;
		t = 1;
		for (i = 0; i < np; i++)
		{
			if (sub & (1 << i))
			{
				t *= p[i];
				bits++;
			}
		}

		lp_dickson(&dk, m / t, a, lucas ? 1 : 2);
		if (dk.deg < 0)
			continue;			// U_0 = 0 never occurs here (m/t >= 1)

		if (bits & 1)
		{
			lp_mul(&tmp, &den, &dk);
			lp_set(&den, &tmp);
		}
		else
		{
			lp_mul(&tmp, &num, &dk);
			lp_set(&num, &tmp);
		}
	}

	ok = lp_divexact(out, &num, &den);

	lp_clear(&num);
	lp_clear(&den);
	lp_clear(&tmp);
	lp_clear(&dk);

	return ok ? out->deg : -1;
}

// degree of G_m without building it
static int luc_prim_degree(int m, int lucas)
{
	int p[8], np, i, d = m;
	np = luc_primes(m, p, lucas);
	for (i = 0; i < np; i++)
		d = d / p[i] * (p[i] - 1);
	return d;
}

// small signed Lucas / Fibonacci numbers (|r| <= 40 fits an int):
// L(-r) = (-1)^r L(r),  F(-r) = (-1)^(r+1) F(r)
static int luc_small(int r)
{
	int a = abs(r), i, l0 = 2, l1 = 1, t;
	for (i = 0; i < a; i++) { t = l0 + l1; l0 = l1; l1 = t; }
	return ((r < 0) && (a & 1)) ? -l0 : l0;
}

static int fib_small(int r)
{
	int a = abs(r), i, f0 = 0, f1 = 1, t;
	for (i = 0; i < a; i++) { t = f0 + f1; f0 = f1; f1 = t; }
	return ((r < 0) && !(a & 1)) ? -f0 : f0;
}

// finish one candidate: validate, measure norms, keep if valid
static int luc_keep(fact_obj_t* fobj, snfs_t* p)
{
	check_poly(p, fobj->VFLAG);
	approx_norms(p);
	if (p->valid)
	{
		if (fobj->VFLAG > 1)
			print_snfs(p, stdout);
		return 1;
	}
	snfs_clear(p);
	snfs_init(p);
	return 0;
}

static int luc_lll_irreducible(mpz_t* coefficients, int degree)
{
	static const uint32_t primes[] = {
		2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53
	};
	mpz_poly_t test;
	mpz_t content;
	int i, irreducible = 0;

	mpz_poly_init(&test);
	test.degree = (uint32_t)degree;
	mpz_init_set_ui(content, 0);
	for (i = 0; i <= degree; i++)
	{
		mpz_set(test.coeff[i], coefficients[degree - i]);
		mpz_gcd(content, content, test.coeff[i]);
	}

	if (mpz_cmp_ui(content, 1) == 0)
	{
		for (i = 0; i < (int)(sizeof(primes) / sizeof(primes[0])); i++)
		{
			if (mpz_divisible_ui_p(test.coeff[degree], primes[i]))
				continue;
			if (is_irreducible(&test, primes[i]))
			{
				irreducible = 1;
				break;
			}
		}
	}

	mpz_clear(content);
	mpz_poly_free(&test);
	return irreducible;
}

static double luc_lll_log_mpz(mpz_t value)
{
	long exponent;
	double fraction = mpz_get_d_2exp(&exponent, value);
	return log(fabs(fraction)) + (double)exponent * log(2.0);
}

static int luc_lll_candidate(fact_obj_t* fobj, snfs_t* form, mpz_t search_n,
	int degree, int index, snfs_t* candidate, mpz_t norm,
	mpz_t relation_coeff)
{
	int rows = degree + 2;
	int cols = rows + 1;
	int i, r, found = 0;
	size_t max_bits = mpz_sizeinbase(search_n, 2);
	mpz_t* basis;
	mpz_t* values;
	mpz_t a, b, power_a, power_b, gcd, relation_norm, norm_limit;
	mpz_t inverse, root;

	basis = (mpz_t*)malloc((size_t)rows * (size_t)cols * sizeof(mpz_t));
	values = (mpz_t*)malloc((size_t)rows * sizeof(mpz_t));
	if (basis == NULL || values == NULL)
	{
		free(basis);
		free(values);
		return 0;
	}
	for (i = 0; i < rows * cols; i++)
		mpz_init(basis[i]);
	for (i = 0; i < rows; i++)
		mpz_init(values[i]);
	mpz_inits(a, b, power_a, power_b, gcd, relation_norm, norm_limit,
		inverse, root, NULL);

	mpz_set(values[0], search_n);
	mpz_fib_ui(a, (unsigned long)index);
	mpz_fib_ui(b, (unsigned long)(index + 1));
	for (i = 0; i <= degree; i++)
	{
		mpz_pow_ui(power_a, a, (unsigned long)(degree - i));
		mpz_pow_ui(power_b, b, (unsigned long)i);
		mpz_mul(values[i + 1], power_a, power_b);
		if (mpz_sizeinbase(values[i + 1], 2) > max_bits)
			max_bits = mpz_sizeinbase(values[i + 1], 2);
	}

	for (i = 0; i < rows; i++)
	{
		mpz_set_ui(basis[(size_t)i * (size_t)cols + (size_t)i], 1);
		mpz_mul_2exp(basis[(size_t)i * (size_t)cols + (size_t)rows],
			values[i], (mp_bitcnt_t)(max_bits + 32));
	}

	if (mpz_lll_reduce(basis, (size_t)rows, (size_t)cols) != 0)
		goto cleanup;

	for (r = 0; r < rows; r++)
	{
		mpz_t* row = basis + (size_t)r * (size_t)cols;
		if (mpz_sgn(row[rows]) != 0 || mpz_sgn(row[0]) == 0)
			continue;
		mpz_gcd(gcd, search_n, row[0]);
		if (mpz_cmp_ui(gcd, 1) != 0)
			continue;

		mpz_set_ui(relation_norm, 0);
		for (i = 1; i < rows; i++)
			mpz_addmul(relation_norm, row[i], row[i]);
		if (mpz_sgn(relation_norm) == 0)
			continue;
		if (mpz_cmp_ui(relation_norm, (degree + 1) * (uint64_t)pow(mpz_sizeinbase(form->n, 2), 2)) > 0)
			continue;
		if (!luc_lll_irreducible(row + 1, degree) ||
			!mpz_invert(inverse, b, search_n))
			continue;

		snfs_copy_poly(form, candidate);
		candidate->form_type = SNFS_LUCAS;
		candidate->exp1 = index;
		candidate->exp2 = 0;
		candidate->coeff1 = 1;
		candidate->coeff2 = -1;
		mpz_set(candidate->n, form->n);
		for (i = 0; i <= MAX_POLY_DEGREE; i++)
			mpz_set_ui(candidate->c[i], 0);
		for (i = 0; i <= degree; i++)
			mpz_set(candidate->c[i], row[degree + 1 - i]);
		candidate->poly->alg.degree = (uint32_t)degree;
		candidate->poly->rat.degree = 1;
		mpz_neg(candidate->poly->rat.coeff[0], a);
		mpz_set(candidate->poly->rat.coeff[1], b);
		mpz_mul(root, inverse, a);
		mpz_mod(candidate->poly->m, root, form->n);
		candidate->difficulty = (double)degree *
			(luc_lll_log_mpz(b) / log(10.0)) +
			luc_lll_log_mpz(candidate->c[degree]) / log(10.0);
		candidate->poly->skew = exp((luc_lll_log_mpz(candidate->c[0]) -
			luc_lll_log_mpz(candidate->c[degree])) / (double)degree);
		mpz_set(norm, relation_norm);
		if (luc_keep(fobj, candidate))
		{
			mpz_abs(relation_coeff, row[0]);
			found = 1;
		}
		if (found)
			break;
	}

cleanup:
	mpz_clears(a, b, power_a, power_b, gcd, relation_norm,
		norm_limit, inverse, root, NULL);
	for (i = 0; i < rows; i++)
		mpz_clear(values[i]);
	for (i = 0; i < rows * cols; i++)
		mpz_clear(basis[i]);
	free(values);
	free(basis);
	return found;
}

// Both Lucas generators return an owned array with *npolys initialized
// entries; callers clear those entries and free the array.
static snfs_t* gen_lucas_lll_poly_internal(fact_obj_t* fobj, snfs_t* form,
	mpz_t search_n, int* npolys, int allow_rerun)
{
	snfs_t* candidates;
	snfs_t* polys;
	mpz_t best_norm[25], norm;
	mpz_t degree4_relation;
	mpz_t scan_n;
	int kept[5] = { 0, 0, 0, 0, 0 };
	int degree, slot, out_count = 0, i;
	double index_estimate;

	*npolys = 0;
	mpz_init(scan_n);
	if (allow_rerun && fobj->autofact_obj.autofact_active)
		mpz_set(scan_n, fobj->input_N);
	else
		mpz_set(scan_n, search_n);
	index_estimate = (double)mpz_sizeinbase(scan_n, 2) * log(2.0) /
		log((1.0 + sqrt(5.0)) / 2.0);
	if (index_estimate / 3.0 > (double)INT_MAX - 4.0)
	{
		mpz_clear(scan_n);
		return NULL;
	}

	candidates = (snfs_t*)malloc(25 * sizeof(snfs_t));
	polys = (snfs_t*)malloc(10 * sizeof(snfs_t));
	if (candidates == NULL || polys == NULL)
	{
		free(candidates);
		free(polys);
		return NULL;
	}
	for (i = 0; i < 25; i++)
	{
		snfs_init(&candidates[i]);
		mpz_init(best_norm[i]);
	}
	for (i = 0; i < 10; i++)
		snfs_init(&polys[i]);
	mpz_init(norm);
	mpz_init(degree4_relation);

	for (degree = 4; degree <= 8 &&
		(!allow_rerun || mpz_sgn(degree4_relation) == 0); degree++)
	{
		int first;
		int last;
		int degree_slot = degree - 4;
		int center = (int)llround(index_estimate / (double)degree);

		if (allow_rerun && degree == 4)
		{
			first = (int)floor(index_estimate / (double)degree);
			last = (int)ceil(index_estimate / (double)(degree - 1)) + 1;
		}
		else
		{
			first = center - 2;
			last = center + 3;
		}

		for (slot = first; slot < last &&
			(!allow_rerun || mpz_sgn(degree4_relation) == 0); slot++)
		{
			snfs_t candidate;
			mpz_t relation_coeff;
			int base = degree_slot * 5;
			int insert = 0, shift, new_kept;

			if (slot < 2)
				continue;
			snfs_init(&candidate);
			mpz_init(relation_coeff);
			if (!luc_lll_candidate(fobj, form, scan_n, degree, slot, &candidate,
				norm, relation_coeff))
			{
				mpz_clear(relation_coeff);
				snfs_clear(&candidate);
				continue;
			}
			if (degree == 4 && mpz_cmp_ui(relation_coeff, 1) > 0 &&
				mpz_sgn(degree4_relation) == 0)
				mpz_set(degree4_relation, relation_coeff);
			mpz_clear(relation_coeff);

			while (insert < kept[degree_slot] &&
				mpz_cmp(norm, best_norm[base + insert]) >= 0)
				insert++;
			if (insert < 5)
			{
				new_kept = MIN(kept[degree_slot] + 1, 5);
				for (shift = new_kept - 1; shift > insert; shift--)
				{
					snfs_copy_poly(&candidates[base + shift - 1],
						&candidates[base + shift]);
					candidates[base + shift].valid =
						candidates[base + shift - 1].valid;
					mpz_set(best_norm[base + shift],
						best_norm[base + shift - 1]);
				}
				snfs_copy_poly(&candidate, &candidates[base + insert]);
				candidates[base + insert].valid = candidate.valid;
				mpz_set(best_norm[base + insert], norm);
				kept[degree_slot] = new_kept;
			}
			snfs_clear(&candidate);
		}

		if (allow_rerun && degree == 4 && kept[0] == 0)
		{
			for (i = 0; i < 25; i++)
			{
				snfs_clear(&candidates[i]);
				mpz_clear(best_norm[i]);
			}
			for (i = 0; i < 10; i++)
				snfs_clear(&polys[i]);
			free(candidates);
			free(polys);
			mpz_clear(norm);
			mpz_clear(degree4_relation);
			mpz_clear(scan_n);
			*npolys = 0;
			return NULL;
		}
	}

	if (allow_rerun && mpz_cmp_ui(degree4_relation, 1) > 0)
	{
		snfs_t* rerun_polys;
		mpz_t rerun_n;

		mpz_init(rerun_n);
		mpz_mul(rerun_n, scan_n, degree4_relation);
		if (fobj->VFLAG > 0)
			gmp_printf("gen: rerunning Fibonacci LLL with non-unit N coefficient %Zd\n",
				degree4_relation);

		for (i = 0; i < 25; i++)
		{
			snfs_clear(&candidates[i]);
			mpz_clear(best_norm[i]);
		}
		for (i = 0; i < 10; i++)
			snfs_clear(&polys[i]);
		free(candidates);
		free(polys);
		mpz_clear(norm);
		mpz_clear(degree4_relation);
		mpz_clear(scan_n);

		rerun_polys = gen_lucas_lll_poly_internal(fobj, form, rerun_n,
			npolys, 0);
		mpz_clear(rerun_n);
		return rerun_polys;
	}

	for (degree = 0; degree < 5; degree++)
	{
		int base = degree * 5;
		int first = -1, second = -1;
		for (slot = 0; slot < kept[degree]; slot++)
		{
			analyze_one_poly_xface(&candidates[base + slot]);
			if (first < 0 ||
				candidates[base + slot].poly->murphy >
					candidates[base + first].poly->murphy)
			{
				second = first;
				first = slot;
			}
			else if (second < 0 ||
				candidates[base + slot].poly->murphy >
					candidates[base + second].poly->murphy)
			{
				second = slot;
			}
		}
		if (first >= 0)
		{
			snfs_copy_poly(&candidates[base + first], &polys[out_count]);
			polys[out_count].valid = candidates[base + first].valid;
			out_count++;
		}
		if (second >= 0)
		{
			snfs_copy_poly(&candidates[base + second], &polys[out_count]);
			polys[out_count].valid = candidates[base + second].valid;
			out_count++;
		}
	}
	for (i = 0; i < 25; i++)
	{
		snfs_clear(&candidates[i]);
		mpz_clear(best_norm[i]);
	}
	for (i = out_count; i < 10; i++)
		snfs_clear(&polys[i]);
	free(candidates);
	mpz_clear(norm);
	mpz_clear(degree4_relation);
	mpz_clear(scan_n);
	*npolys = out_count;
	if (out_count == 0)
	{
		free(polys);
		return NULL;
	}
	return polys;
}

static snfs_t* gen_lucas_lll_poly(fact_obj_t* fobj, snfs_t* form,
	int* npolys)
{
	return gen_lucas_lll_poly_internal(fobj, form, form->n, npolys, 1);
}

// Polynomial for one Aurifeuillian half of L(5k), k odd (see luc_aurif_split):
//   half = 5F(k)^2 + sign*5F(k) + 1 = L(2k) + 3 + sign*5F(k)
// With k = m*k' + r (m even, r odd), X = L(k'), Y = F(k'), s = sqrt(5):
//   P   = (L(r) + F(r) s)(X + Y s)^m    = 2^(m+1) phi^k        (degree m)
//   2^m F(k)       = Irr(P)        (coefficient of s)
//   2^(2m+1) L(2k) = Rat(P^2)
//   X^2 - 5Y^2     = 4(-1)^k'  homogenizes the remaining terms, giving
//   2^(2m+1) half  = Rat(P^2) + 6 (X^2-5Y^2)^m + 10 sign (-1)^(k'm/2) (X^2-5Y^2)^(m/2) Irr(P)
// a degree-2m form whose value is exactly the half (no extra factors).
// Substituting X = 2C - Y, C = F(k'+1), and removing the content 2^(2m+1)
// leaves small coefficients and the root C/Y = F(k'+1)/F(k').
// m = 2 gives quartics, m = 4 octics.  Returns 1 if a valid poly was made.
static int luc_aurif_poly(fact_obj_t* fobj, snfs_t* poly, snfs_t* p, int m, int r, int sign)
{
	int j = poly->exp1;
	int k = j / 5;
	int kp, d = 2 * m, i, e, ok = 0;
	int Lr = luc_small(r), Fr = fib_small(r);
	int sk = 1;
	mpz_t pr[5], pi[5], H[9], N1[9], N2[9], tmp[9], G[9], t, b, Fk, Fk1, root;

	if (((k - r) % m) != 0)
		return 0;
	kp = (k - r) / m;
	if (kp < 2)
		return 0;
	if (((kp * m) / 2) & 1)
		sk = -1;			// (-1)^(k' m/2)

	for (i = 0; i < 5; i++) { mpz_init(pr[i]); mpz_init(pi[i]); }
	for (i = 0; i < 9; i++) { mpz_init(H[i]); mpz_init(N1[i]); mpz_init(N2[i]); mpz_init(tmp[i]); mpz_init(G[i]); }
	mpz_init(t); mpz_init(b); mpz_init(Fk); mpz_init(Fk1); mpz_init(root);

	// (X + Y s)^m, then times (L(r) + F(r) s); index i = coeff of X^(m-i) Y^i
	for (i = 0; i <= m; i++)
	{
		mpz_bin_uiui(b, (unsigned long)m, (unsigned long)i);
		mpz_ui_pow_ui(t, 5, (unsigned long)(i / 2));
		mpz_mul(b, b, t);
		// rational part if i even, irrational if odd
		if ((i & 1) == 0)
		{
			mpz_mul_si(pr[i], b, Lr);		// Lr * a
			mpz_mul_si(pi[i], b, Fr);		// Fr * a
		}
		else
		{
			mpz_mul_si(pr[i], b, 5 * Fr);	// 5 Fr * b
			mpz_mul_si(pi[i], b, Lr);		// Lr * b
		}
	}

	// Rat(P^2)
	for (i = 0; i <= m; i++)
	{
		for (e = 0; e <= m; e++)
		{
			mpz_addmul(H[i + e], pr[i], pr[e]);
			mpz_mul(t, pi[i], pi[e]);
			mpz_addmul_ui(H[i + e], t, 5);
		}
	}

	// N1 = (X^2 - 5Y^2)^(m/2), N2 = (X^2 - 5Y^2)^m
	mpz_set_ui(N1[0], 1);
	for (e = 0; e < m / 2; e++)
	{
		for (i = 0; i < 9; i++) mpz_set_ui(tmp[i], 0);
		for (i = 0; i <= 2 * e; i++)
		{
			mpz_add(tmp[i], tmp[i], N1[i]);
			mpz_submul_ui(tmp[i + 2], N1[i], 5);
		}
		for (i = 0; i < 9; i++) mpz_set(N1[i], tmp[i]);
	}
	for (i = 0; i < 9; i++) mpz_set_ui(N2[i], 0);
	for (i = 0; i <= m; i++)
		for (e = 0; e <= m; e++)
			mpz_addmul(N2[i + e], N1[i], N1[e]);

	// + 6 N2 + 10 sign sk N1 * Irr(P)
	for (i = 0; i <= d; i++)
		mpz_addmul_ui(H[i], N2[i], 6);
	for (i = 0; i <= m; i++)
	{
		for (e = 0; e <= m; e++)
		{
			mpz_mul(t, N1[i], pi[e]);
			mpz_mul_si(t, t, 10 * sign * sk);
			mpz_add(H[i + e], H[i + e], t);
		}
	}

	// X = 2C - Y:  G_e = sum_i H_i binom(d-i, e) 2^e (-1)^(d-i-e)
	for (e = 0; e <= d; e++)
	{
		for (i = 0; i <= d - e; i++)
		{
			mpz_bin_uiui(b, (unsigned long)(d - i), (unsigned long)e);
			mpz_mul_2exp(b, b, (unsigned long)e);
			mpz_mul(b, b, H[i]);
			if ((d - i - e) & 1)
				mpz_sub(G[e], G[e], b);
			else
				mpz_add(G[e], G[e], b);
		}
	}
	mpz_set_ui(t, 0);
	for (e = 0; e <= d; e++)
		mpz_gcd(t, t, G[e]);

	mpz_fib_ui(Fk, (unsigned long)kp);
	mpz_fib_ui(Fk1, (unsigned long)(kp + 1));

	if ((mpz_sgn(t) != 0) && (mpz_sgn(G[0]) != 0) && (mpz_sgn(G[d]) != 0) &&
		mpz_invert(root, Fk, poly->n))
	{
		for (e = 0; e <= d; e++)
			mpz_divexact(G[e], G[e], t);

		snfs_copy_poly(poly, p);
		for (i = 0; i <= MAX_POLY_DEGREE; i++)
			mpz_set_ui(p->c[i], 0);
		for (e = 0; e <= d; e++)
			mpz_set(p->c[e], G[e]);
		p->poly->alg.degree = (uint32_t)d;
		p->poly->rat.degree = 1;
		mpz_set(p->poly->rat.coeff[1], Fk);
		mpz_neg(p->poly->rat.coeff[0], Fk1);
		mpz_mul(root, root, Fk1);
		mpz_mod(root, root, poly->n);
		mpz_set(p->poly->m, root);
		p->difficulty = (double)d * log10(mpz_get_d(Fk1)) + log10(fabs(mpz_get_d(G[d])));
		p->poly->skew = pow(fabs(mpz_get_d(G[0])) / fabs(mpz_get_d(G[d])), 1.0 / (double)d);

		if (fobj->VFLAG > 1)
		{
			printf("gen: Aurifeuillian %c half of L(%d): k = %d*%d%+d, degree %d in F(k+1)/F(k)\n",
				sign < 0 ? 'L' : 'M', j, m, kp, r, d);
		}
		ok = luc_keep(fobj, p);
	}

	for (i = 0; i < 5; i++) { mpz_clear(pr[i]); mpz_clear(pi[i]); }
	for (i = 0; i < 9; i++) { mpz_clear(H[i]); mpz_clear(N1[i]); mpz_clear(N2[i]); mpz_clear(tmp[i]); mpz_clear(G[i]); }
	mpz_clear(t); mpz_clear(b); mpz_clear(Fk); mpz_clear(Fk1); mpz_clear(root);
	return ok;
}

snfs_t* gen_lucas_poly(fact_obj_t* fobj, snfs_t* poly, int* npolys)
{
	int j = poly->exp1;
	int lucas = (poly->coeff2 > 0);
	snfs_t* polys;
	int npoly = 0, apoly = 24, m, i;
	mpz_t root, t, Fk, Fk1;

	*npolys = 0;
	if (j == 0)
		return gen_lucas_lll_poly(fobj, poly, npolys);
	if (j < 2)
		return NULL;

	// the input is one Aurifeuillian half of L(5k), k odd: polynomials for
	// that half alone have half the difficulty of anything built for L(5k)
	if (lucas && (poly->LM != 0) && ((j % 5) == 0) && (((j / 5) & 1) == 1))
	{
		// r and the index k' = (k - r)/m trade off: each r step of m shifts k'
		// by one, which is the substitution x -> 1 + 1/x on the polynomial
		// (F(k'+1)/F(k') = 1 + F(k'-1)/F(k')).  Same field and root, different
		// coefficients and skew, so the Murphy ranking gets to choose.
		static const int rs[8] = { 1, -1, 3, -3, 5, -5, 7, -7 };
		polys = (snfs_t*)malloc(16 * sizeof(snfs_t));
		for (i = 0; i < 16; i++)
			snfs_init(&polys[i]);

		if (fobj->VFLAG > 0)
		{
			printf("gen: building polynomials for the Aurifeuillian %c half of L(%d)\n",
				poly->LM < 0 ? 'L' : 'M', j);
		}

		for (m = 2; m <= 4; m += 2)
			for (i = 0; i < 8; i++)
				if (npoly < 16)
					npoly += luc_aurif_poly(fobj, poly, &polys[npoly], m, rs[i], poly->LM < 0 ? -1 : 1);

		for (i = npoly; i < 16; i++)
			snfs_clear(&polys[i]);

		*npolys = npoly;
		if (npoly == 0)
		{
			free(polys);
			return NULL;
		}
		return polys;
	}

	// room for two family-A candidates per divisor of j and 20 from family B
	for (m = 1; m <= j; m++)
		if ((j % m) == 0)
			apoly += 2;

	polys = (snfs_t*)malloc((size_t)apoly * sizeof(snfs_t));
	for (i = 0; i < apoly; i++)
		snfs_init(&polys[i]);

	mpz_init(root);
	mpz_init(t);
	mpz_init(Fk);
	mpz_init(Fk1);

	if (fobj->VFLAG > 0)
	{
		printf("gen: building polynomials for %c(%d)\n", lucas ? 'L' : 'F', j);
	}

	// ---- family A: j = m*k, primitive Dickson polynomial in L(k) or L(k)^2 ----
	for (m = 2; m <= j; m++)
	{
		int k, a, deg, form;
		lpoly_t G;

		if ((j % m) != 0)
			continue;

		deg = luc_prim_degree(m, lucas);
		if ((deg < 4) || (deg > 16))
			continue;

		k = j / m;
		if (k < 2)
			continue;
		a = (k & 1) ? -1 : 1;

		lp_init(&G, 2 * m + 4);
		if (luc_prim_poly(&G, m, a, lucas) != deg)
		{
			lp_clear(&G);
			continue;
		}

		for (form = 0; form < 2; form++)
		{
			// form 0: in y = L(k); form 1: in z = L(k)^2 (G even)
			int d = (form == 0) ? deg : deg / 2;
			int step = (form == 0) ? 1 : 2;
			snfs_t* p;

			if ((d < 4) || (d > 8))
				continue;
			if (form == 1)
			{
				int even = (deg % 2) == 0;
				for (i = 1; even && (i <= deg); i += 2)
					if (mpz_sgn(G.c[i]) != 0)
						even = 0;
				if (!even)
					continue;
			}

			mpz_lucnum_ui(root, (unsigned long)k);
			if (form == 1)
				mpz_mul(root, root, root);

			p = &polys[npoly];
			snfs_copy_poly(poly, p);
			for (i = 0; i <= MAX_POLY_DEGREE; i++)
				mpz_set_ui(p->c[i], 0);
			for (i = 0; i <= d; i++)
				mpz_set(p->c[i], G.c[i * step]);
			p->poly->alg.degree = (uint32_t)d;
			p->poly->rat.degree = 1;
			mpz_set_si(p->poly->rat.coeff[1], -1);
			mpz_set(p->poly->rat.coeff[0], root);
			mpz_set(p->poly->m, root);
			p->difficulty = (double)d * log10(mpz_get_d(root));
			p->poly->skew = pow(fabs(mpz_get_d(p->c[0])) / fabs(mpz_get_d(p->c[d])), 1.0 / (double)d);

			if (fobj->VFLAG > 1)
			{
				printf("gen: %c(%d) = %c(%d*%d): degree %d in %s\n", lucas ? 'L' : 'F', j,
					lucas ? 'L' : 'F', m, k, d, (form == 0) ? "L(k)" : "L(k)^2");
			}

			if (luc_keep(fobj, p))
				npoly++;
		}
		lp_clear(&G);
	}

	// ---- family B: j = m*k + r, homogeneous form in (F(k+1), F(k)) ----
	// degrees 4..8.  For each degree, four neighboring choices of the index
	// k (r = j mod m, shifted by -2m, -m, 0, +m): moving k by one is the
	// substitution x -> 1 + 1/x on the polynomial (F(k+1)/F(k) =
	// 1 + F(k-1)/F(k)), giving the same field and root with different
	// coefficients and skew; the Murphy ranking picks among them.  When m
	// divides j the whole set is skipped (reducible / covered by family A).
	for (m = 4; m <= 8; m++)
	{
		int ri;
		if ((j % m) == 0)
			continue;
		for (ri = 0; ri < 4; ri++)
		{
			int r = (j % m) + (ri - 2) * m;
			int k = (j - r) / m;
			int Lr = luc_small(r), Fr = fib_small(r);
			mpz_t c[MAX_POLY_DEGREE + 1], G[MAX_POLY_DEGREE + 1], b1, b2;
			snfs_t* p;
			int e, valid_g = 1;

			if ((r == 0) || (k < 2))
				continue;

			mpz_init(b1);
			mpz_init(b2);
			for (i = 0; i <= m; i++)
			{
				mpz_init(c[i]);
				mpz_init(G[i]);
			}

			// c_i: coefficient of A^(m-i) B^i
			for (i = 0; i <= m; i++)
			{
				mpz_bin_uiui(c[i], (unsigned long)m, (unsigned long)i);
				if (lucas)
				{
					if ((i & 1) == 0)
					{
						mpz_ui_pow_ui(t, 5, (unsigned long)(i / 2));
						mpz_mul_si(t, t, Lr);
					}
					else
					{
						mpz_ui_pow_ui(t, 5, (unsigned long)((i + 1) / 2));
						mpz_mul_si(t, t, Fr);
					}
				}
				else
				{
					if ((i & 1) == 0)
					{
						mpz_ui_pow_ui(t, 5, (unsigned long)(i / 2));
						mpz_mul_si(t, t, Fr);
					}
					else
					{
						mpz_ui_pow_ui(t, 5, (unsigned long)((i - 1) / 2));
						mpz_mul_si(t, t, Lr);
					}
				}
				mpz_mul(c[i], c[i], t);
			}

			// A = 2C - B:  G_e = sum_i c_i binom(m-i, e) 2^e (-1)^(m-i-e)
			for (e = 0; e <= m; e++)
			{
				for (i = 0; i <= m - e; i++)
				{
					mpz_bin_uiui(b1, (unsigned long)(m - i), (unsigned long)e);
					mpz_mul_2exp(b1, b1, (unsigned long)e);
					mpz_mul(b1, b1, c[i]);
					if ((m - i - e) & 1)
						mpz_sub(G[e], G[e], b1);
					else
						mpz_add(G[e], G[e], b1);
				}
			}

			// remove the content (2^m)
			mpz_set_ui(b2, 0);
			for (e = 0; e <= m; e++)
				mpz_gcd(b2, b2, G[e]);
			if ((mpz_sgn(b2) == 0) || (mpz_sgn(G[0]) == 0) || (mpz_sgn(G[m]) == 0))
				valid_g = 0;
			for (e = 0; valid_g && (e <= m); e++)
				mpz_divexact(G[e], G[e], b2);

			mpz_fib_ui(Fk, (unsigned long)k);
			mpz_fib_ui(Fk1, (unsigned long)(k + 1));
			if (valid_g && !mpz_invert(root, Fk, poly->n))
				valid_g = 0;

			if (valid_g)
			{
				p = &polys[npoly];
				snfs_copy_poly(poly, p);
				for (i = 0; i <= MAX_POLY_DEGREE; i++)
					mpz_set_ui(p->c[i], 0);
				for (e = 0; e <= m; e++)
					mpz_set(p->c[e], G[e]);
				p->poly->alg.degree = (uint32_t)m;
				p->poly->rat.degree = 1;
				mpz_set(p->poly->rat.coeff[1], Fk);
				mpz_neg(p->poly->rat.coeff[0], Fk1);
				mpz_mul(root, root, Fk1);
				mpz_mod(root, root, poly->n);
				mpz_set(p->poly->m, root);
				p->difficulty = (double)m * log10(mpz_get_d(Fk1)) + log10(fabs(mpz_get_d(G[m])));
				p->poly->skew = pow(fabs(mpz_get_d(G[0])) / fabs(mpz_get_d(G[m])), 1.0 / (double)m);

				if (fobj->VFLAG > 1)
				{
					printf("gen: %c(%d) = %c(%d*%d%+d): degree %d in F(k+1)/F(k)\n", lucas ? 'L' : 'F',
						j, lucas ? 'L' : 'F', m, k, r, m);
				}

				if (luc_keep(fobj, p))
					npoly++;
			}

			for (i = 0; i <= m; i++)
			{
				mpz_clear(c[i]);
				mpz_clear(G[i]);
			}
			mpz_clear(b1);
			mpz_clear(b2);
		}
	}

	// unused slots
	for (i = npoly; i < apoly; i++)
		snfs_clear(&polys[i]);

	mpz_clear(root);
	mpz_clear(t);
	mpz_clear(Fk);
	mpz_clear(Fk1);

	*npolys = npoly;
	if (npoly == 0)
	{
		free(polys);
		return NULL;
	}
	return polys;
}
