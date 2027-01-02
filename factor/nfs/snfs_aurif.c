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

#define MAXAURIFDEGREE 8

static int gAurifCoeffs2_3[] = { 1, 1, 1 };
static int gAurifCoeffs5_6[] = { 1, 3, 1, 1, 1 };
static int gAurifCoeffs7[] = { 1, 3, 3, 1, 1, 1, 1 };
static int gAurifCoeffs10[] = { 1, 5, 7, 5, 1, 1, 2, 2, 1 };
static int gAurifCoeffs11[] = { 1, 5, -1, -1, 5, 1, 1, 1, -1, 1, 1 };
static int gAurifCoeffs13[] = { 1, 7, 15, 19, 15, 7, 1, 1, 3, 5, 5, 3, 1 };
static int gAurifCoeffs14[] = { 1, 7, 3, -7, 3, 7, 1, 1, 2, -1, -1, 2,
				1 };
static int gAurifCoeffs15[] = { 1, 8, 13, 8, 1, 1, 3, 3, 1 };
static int gAurifCoeffs17[] = { 1, 9, 11, -5, -15, -5, 11, 9, 1, 1, 3, 1,
				-3, -3, 1, 3, 1 };
static int gAurifCoeffs21[] = { 1, 10, 13, 7, 13, 10, 1, 1, 3, 2, 2, 3,
				1 };
static int gAurifCoeffs30[] = { 1, 15, 38, 45, 43, 45, 38, 15, 1, 1, 5, 8,
				8, 8, 8, 5, 1 };
static int ipwr(int base, int exp)
{
	int i;
	int n = 1;

	for (i = 0; i < exp; i++) {
		n *= base;
	}
	return n;
}

/* Compute p[0]^v[0] * ... * p[k-1]^v[k-1] */

UNUSED_FUNC static void mpz_mul_list(mpz_t e, int* p, int* v, uint32_t k)
{
	int i;
	uint32_t j;

	mpz_set_ui(e, 1);
	for (j = 0; j < k; j++)
		for (i = 0; i < v[j]; i++)
			mpz_mul_ui(e, e, (unsigned long)p[j]);
}

/* Find prime factors < maxp of R. Cofactor is put in R,
 the i-th prime factor in p_i with exponent v_i.
 Returns number of distinct prime factors found. */

static uint32_t trialdiv(mpz_t R, int* p, int* v, uint32_t maxp, uint32_t flen)
{
	uint32_t i, k = 0;

#ifdef DEBUG
	printf("trialdiv: ");
#endif

	for (i = 2; i < maxp && k < flen; i = (i + 1) | 1)	/* 2 3 5 7 9... */
		if (mpz_divisible_ui_p(R, i)) {
			p[k] = (int)i;
			v[k] = 0;
			do {
				v[k]++;
				mpz_divexact_ui(R, R, i);
			} while (mpz_divisible_ui_p(R, i));
#ifdef DEBUG
			printf("%d^%d ", i, v[k]);
#endif
			k++;
		}
#ifdef DEBUG
	printf("\n");
#endif

	return k;
}

static int find_aurifeuillian(mpz_t N, mpz_t x, mpz_t y, int n, int sbp, int sp)
{
	int h;
	int* highCoeffs = NULL;
	int* lowCoeffs;
	int degree = 0;
	mpz_t x_powers[MAXAURIFDEGREE + 1];
	mpz_t y_powers[MAXAURIFDEGREE + 1];
	int i;
	mpz_t high;
	mpz_t low;
	mpz_t prod;
	mpz_t num;
	int sign;

	h = n / sbp;
	switch (sbp) {
	case 2:
	case 3:
		highCoeffs = gAurifCoeffs2_3;
		degree = 1;
		break;
	case 5:
	case 6:
		highCoeffs = gAurifCoeffs5_6;
		degree = 2;
		break;
	case 7:
		highCoeffs = gAurifCoeffs7;
		degree = 3;
		break;
	case 10:
		highCoeffs = gAurifCoeffs10;
		degree = 4;
		break;
	case 11:
		highCoeffs = gAurifCoeffs11;
		degree = 5;
		break;
	case 13:
		highCoeffs = gAurifCoeffs13;
		degree = 6;
		break;
	case 14:
		highCoeffs = gAurifCoeffs14;
		degree = 6;
		break;
	case 15:
		highCoeffs = gAurifCoeffs15;
		degree = 4;
		break;
	case 17:
		highCoeffs = gAurifCoeffs17;
		degree = 8;
		break;
	case 21:
		highCoeffs = gAurifCoeffs21;
		degree = 6;
		break;
	case 30:
		highCoeffs = gAurifCoeffs30;
		degree = 8;
		break;
	default:
		return 0;
	}
	lowCoeffs = highCoeffs + (degree + 1);
	mpz_init_set_ui(x_powers[0], 1);
	mpz_init_set_ui(y_powers[0], 1);
	mpz_init(x_powers[1]);
	mpz_pow_ui(x_powers[1], x, (unsigned long)h);
	mpz_init(y_powers[1]);
	mpz_pow_ui(y_powers[1], y, (unsigned long)h);
	for (i = 2; i <= degree; i++) {
		mpz_init(x_powers[i]);
		mpz_mul(x_powers[i], x_powers[i - 1], x_powers[1]);
		mpz_init(y_powers[i]);
		mpz_mul(y_powers[i], y_powers[i - 1], y_powers[1]);
	}
	mpz_init(prod);

	// Calculate the high half
	mpz_init_set_ui(high, 0);
	for (i = 0; i <= degree; i++) {
		mpz_set(prod, x_powers[degree - i]);
		mpz_mul(prod, prod, y_powers[i]);
		mpz_mul_si(prod, prod, highCoeffs[i]);
		mpz_add(high, high, prod);
	}

	// Now do the low half
	mpz_init_set_ui(low, 0);
	for (i = 0; i < degree; i++) {
		mpz_set(prod, x_powers[degree - 1 - i]);
		mpz_mul(prod, prod, y_powers[i]);
		mpz_mul_si(prod, prod, lowCoeffs[i]);
		mpz_add(low, low, prod);
	}
	mpz_pow_ui(prod, x, (unsigned long)((h - 1) / 2));
	mpz_mul(low, low, prod);
	mpz_pow_ui(prod, y, (unsigned long)((h - 1) / 2));
	mpz_mul(low, low, prod);
	mpz_mul_ui(low, low, (unsigned long)(sbp * sp));

	mpz_init(num);
	mpz_sub(num, high, low);
	if (mpz_divisible_p(num, N)) {
		sign = -1;
	}
	else {
		mpz_add(num, high, low);
		if (mpz_divisible_p(num, N)) {
			sign = 1;
		}
		else {
			sign = 0;
		}
	}
	for (i = 0; i <= degree; i++) {
		mpz_clear(x_powers[i]);
		mpz_clear(y_powers[i]);
	}
	mpz_clear(prod);
	mpz_clear(high);
	mpz_clear(low);
	mpz_clear(num);
	return sign;
}

int generate_aurif(mpz_t N, mpz_t x, mpz_t y, int n, int sign, int* degree,
	mpz_t f[], mpz_t g[], double* difficulty, double* skewness, int* lm)
{
	int sbp;
	int a, b;
	int xsqr;
	int ysqr;
	int i;
	int d = *degree;
	mpz_t r;
	int primes[6];
	int exps[6];
	int nprimes;
	int success = 0;
	int h;
	int k;
	int LM;  /* -1 for L, 1 for M, 0 for error */
	double dx;			/* x as a double */
	double dy;			/* y as a double */
	enum { MODE_HALF, MODE_NATURAL, MODE_EXPAND };
	int mode;
	int exp_factor = 2;
	int exp_offset = 1;

	dx = mpz_get_d(x);
	dy = mpz_get_d(y);
	mpz_init(r);

	/* Find the squarefree base product (sbp) and extract the square parts */
	mpz_set(r, x);
	nprimes = (int)trialdiv(r, primes, exps, 31, 6);
	if (mpz_cmp_ui(r, 1) != 0) {
		/* Too many prime factors of bases.  Bailing out. */
		goto exit;
	}
	a = b = xsqr = ysqr = 1;
	for (i = 0; i < nprimes; i++) {
		if (exps[i] % 2 == 1) {
			a *= primes[i];
		}
		xsqr *= ipwr(primes[i], exps[i] / 2);	/* May truncate */
	}
	mpz_set(r, y);
	nprimes = (int)trialdiv(r, primes, exps, 31, 6);
	if (mpz_cmp_ui(r, 1) != 0) {
		/* Too many prime factors of bases.  Bailing out. */
		goto exit;
	}
	for (i = 0; i < nprimes; i++) {
		if (exps[i] % 2 == 1) {
			b *= primes[i];
		}
		ysqr *= ipwr(primes[i], exps[i] / 2);	/* May truncate */
	}
	sbp = a * b;

	/* Got the SBP.  Is there an Aurifeuillian factorization? */
	if ((sbp % 4 == 1 && sign > 0) || (sbp % 4 != 1 && sign < 0)) {
		/* We're on the wrong side. */
		goto exit;
	}
	if (n % sbp != 0 || (n / sbp) % 2 != 1) {
		/* Exponent isn't an odd multiple of SBP. */
		goto exit;
	}
	if (sbp <= 1 || sbp == 19 || sbp == 22 || sbp == 23 || sbp == 26 ||
		sbp == 29 || sbp > 30) {
		/* We can't make a polynomial with a reasonable degree. */
		goto exit;
	}

	/*
	 * We now know there should be an Aurifeuillian factorization.
	 * Let's see if we can use it.
	 */
	LM = find_aurifeuillian(N, x, y, n, sbp, xsqr * ysqr);
	if (LM == 0) {
		/* N didn't divide either form, bail out. */
		goto exit;
	}
	h = n / sbp;
	k = h;
	/* There are 52 distinct cases, separated by SBP */
	switch (sbp) {
	case 2:
		/* 17 cases */
		if (h % 15 == 0 && (d == 0 || d == 8)) {
			/* Case 1: Use algebraic factors for both 3 and 5 */
			d = 8;
			k = h / 15;
			mpz_set_si(f[8], 1);
			mpz_set_si(f[7], LM * 2);
			mpz_set_si(f[6], -14);
			mpz_set_si(f[5], -LM * 24);
			mpz_set_si(f[4], 64);
			mpz_set_si(f[3], LM * 88);
			mpz_set_si(f[2], -96);
			mpz_set_si(f[1], -LM * 96);
			mpz_set_si(f[0], 16);
			mode = MODE_HALF;
		}
		else if (h % 9 == 0 && (d == 0 || d == 6)) {
			/*
			 * Case 2: Use algebraic factor of 3, and play
			 * tricks to make it a sextic.
			 */
			d = 6;
			k = h / 9;
			mpz_set_si(f[6], 1);
			mpz_set_si(f[4], -12);
			mpz_set_si(f[3], LM * 4);
			mpz_set_si(f[2], 36);
			mpz_set_si(f[1], -LM * 24);
			mpz_set_si(f[0], -8);
			mode = MODE_HALF;
		}
		else if (h % 3 == 0 && (d == 0 || d == 4 || d == 8)) {
			/* Algebraic factor for 3 */
			k = h / 3;
			if (d == 0 || d == 4) {
				/* Case 3: quartic */
				d = 4;
				mpz_set_si(f[4], a * a);
				mpz_set_si(f[3], LM * 2 * a);
				mpz_set_si(f[2], 2);
				mpz_set_si(f[1], LM * 2 * b);
				mpz_set_si(f[0], b * b);
				mode = MODE_NATURAL;
			}
			else {
				/* Cases 4, 5: Need to expand it to an octic */
				if (k % 4 == 1) {
					mpz_set(f[8], x);
					mpz_mul(f[8], f[8], x);
					mpz_set(f[6], x);
					mpz_set(f[2], y);
					mpz_set(f[0], y);
					mpz_mul(f[0], f[0], y);
					exp_offset = -1;
				}
				else {
					mpz_set(f[8], y);
					mpz_mul(f[8], f[8], y);
					mpz_set(f[6], y);
					mpz_set(f[2], x);
					mpz_set(f[0], x);
					mpz_mul(f[0], f[0], x);
					exp_offset = 1;
				}
				mpz_mul_si(f[6], f[6], LM * 2 * xsqr * ysqr);
				mpz_set(f[4], x);
				mpz_mul(f[4], f[4], y);
				mpz_mul_si(f[2], f[2], LM * 2 * xsqr * ysqr);
				exp_factor = 2;
				mode = MODE_EXPAND;
			}
		}
		else if (h % 5 == 0 && (d == 0 || d == 4 || d == 8)) {
			/* Algebraic factor for 5 */
			k = h / 5;
			if (d == 0 || d == 4) {
				/* Case 6: quartic */
				d = 4;
				mpz_set_si(f[4], 1);
				mpz_set_si(f[3], LM * 2);
				mpz_set_si(f[2], -6);
				mpz_set_si(f[1], -LM * 12);
				mpz_set_si(f[0], -4);
				mode = MODE_HALF;
			}
			else {
				/* Case 7: octic */
				mpz_set_si(f[8], a * a * a * a);
				mpz_set_si(f[7], LM * 2 * a * a * a);
				mpz_set_si(f[6], 2 * a * a);
				mpz_set_si(f[4], -4);
				mpz_set_si(f[2], 2 * b * b);
				mpz_set_si(f[1], LM * 2 * b * b * b);
				mpz_set_si(f[0], b * b * b * b);
				mode = MODE_NATURAL;
			}
		}
		else if (h % 7 == 0 && (d == 0 || d == 6)) {
			/* Case 8: algebraic factor for 7 */
			d = 6;
			k = h / 7;
			mpz_set_si(f[6], 1);
			mpz_set_si(f[5], -LM * 2);
			mpz_set_si(f[4], -10);
			mpz_set_si(f[3], LM * 20);
			mpz_set_si(f[2], 16);
			mpz_set_si(f[1], -LM * 32);
			mpz_set_si(f[0], 8);
			mode = MODE_HALF;
		}
		else {
			/* Can't use algebraic factors.  What degree shall we use? */
			if (d == 4) {
				/* Cases 9, 10: quartic */
				if (h % 4 == 1) {
					mpz_set(f[4], x);
					mpz_set(f[0], y);
					exp_offset = -1;
				}
				else {
					mpz_set(f[4], y);
					mpz_set(f[0], x);
					exp_offset = 1;
				}
				mpz_set_si(f[2], LM * 2 * xsqr * ysqr);
				exp_factor = 2;
				mode = MODE_EXPAND;
			}
			else if (d == 0 || d == 6) {
				d = 6;
				if (h % 6 == 1 || h % 6 == 5) {
					if (h % 6 == 1) {
						/*
						 * Cases 11, 12: sextic. These two
						 * cases have a lot in common, unlike when
						 * h == 3 (mod 6).
						 */
						mpz_set(f[6], x);
						mpz_set(f[0], y);
						exp_offset = -1;
					}
					else {
						mpz_set(f[6], y);
						mpz_set(f[0], x);
						exp_offset = 1;
					}
					mpz_set_si(f[3], LM * 2 * xsqr * ysqr);
					exp_factor = 3;
					mode = MODE_EXPAND;
				}
				else {
					/*
					 * Case 13: sextic.
					 * This really shouldn't happen. It would mean that
					 * h is a multiple of 3, so we should be using
					 * the algebraic factor here, which we want to catch
					 * above.  But if h is not a multiple of 9 and the
					 * user is demanding a sextic anyway, then we will
					 * end up here.  It also has unusual algebraic
					 * properties: we're expanding, but this behaves more
					 * like a natural sextic with k = h/3, so we use
					 * that mode.
					 */
					k = h / 3;
					mpz_set_si(f[6], a * a * a);
					mpz_set_si(f[3], LM * 4);
					mpz_set_si(f[0], b * b * b);
					mode = MODE_NATURAL;
				}
			}
			else if (d == 8) {
				/* Cases 14-17: octic */
				if (h % 8 == 1) {
					mpz_set(f[8], x);
					mpz_set_si(f[4], 1);
					mpz_set(f[0], y);
					exp_offset = -1;
				}
				else if (h % 8 == 3) {
					mpz_set(f[8], x);
					mpz_mul(f[8], f[8], x);
					mpz_mul(f[8], f[8], x);
					mpz_set(f[4], x);
					mpz_mul(f[4], f[4], y);
					mpz_set(f[0], y);
					mpz_mul(f[0], f[0], y);
					mpz_mul(f[0], f[0], y);
					exp_offset = -3;
				}
				else if (h % 8 == 5) {
					mpz_set(f[8], y);
					mpz_mul(f[8], f[8], y);
					mpz_mul(f[8], f[8], y);
					mpz_set(f[4], x);
					mpz_mul(f[4], f[4], y);
					mpz_set(f[0], x);
					mpz_mul(f[0], f[0], x);
					mpz_mul(f[0], f[0], x);
					exp_offset = 3;
				}
				else {
					mpz_set(f[8], y);
					mpz_set_si(f[4], 1);
					mpz_set(f[0], x);
					exp_offset = 1;
				}
				mpz_mul_si(f[4], f[4], LM * 2 * xsqr * ysqr);
				exp_factor = 4;
				mode = MODE_EXPAND;
			}
			else {
				goto exit;
			}
		}
		break;
	case 3:
		/* 12 cases */
		if (h % 5 == 0 && (d == 0 || d == 4)) {
			/* Case 1: quartic with algebraic factor of 5 */
			d = 4;
			k = h / 5;
			mpz_set_si(f[4], 1);
			mpz_set_si(f[3], LM * 3);
			mpz_set_si(f[2], -6);
			mpz_set_si(f[1], -LM * 18);
			mpz_set_si(f[0], -9);
			mode = MODE_HALF;
		}
		else if (h % 5 == 0 && d == 8) {
			/* Case 2: octic with algebraic factor of 5 */
			k = h / 5;
			mpz_set_si(f[8], a * a * a * a);
			mpz_set_si(f[7], LM * 3 * a * a * a);
			mpz_set_si(f[6], 6 * a * a);
			mpz_set_si(f[5], LM * 9 * a);
			mpz_set_si(f[4], 9);
			mpz_set_si(f[3], LM * 9 * b);
			mpz_set_si(f[2], 6 * b * b);
			mpz_set_si(f[1], LM * 3 * b * b * b);
			mpz_set_si(f[0], b * b * b * b);
			mode = MODE_NATURAL;
		}
		else if (h % 7 == 0 && (d == 0 || d == 6)) {
			/* Case 3: sextic with algebraic factor of 7 */
			d = 6;
			k = h / 7;
			mpz_set_si(f[6], 1);
			mpz_set_si(f[5], LM * 3);
			mpz_set_si(f[4], -12);
			mpz_set_si(f[3], -LM * 36);
			mpz_set_si(f[2], 18);
			mpz_set_si(f[1], LM * 54);
			mpz_set_si(f[0], -27);
			mode = MODE_HALF;
		}
		else {
			/* Can't use algebraic factor.  What degree? */
			if (d == 4) {
				/* Cases 4, 5: quartic */
				if (h % 4 == 1) {
					mpz_set(f[4], x);
					mpz_set(f[0], y);
					exp_offset = -1;
				}
				else {
					mpz_set(f[4], y);
					mpz_set(f[0], x);
					exp_offset = 1;
				}
				mpz_set_si(f[2], LM * 3 * xsqr * ysqr);
				exp_factor = 2;
				mode = MODE_EXPAND;
			}
			else if (d == 0 || d == 6) {
				d = 6;
				if (h % 6 == 1 || h % 6 == 5) {
					/*
					 * Cases 6, 7: sextic.  These cases share some
					 * features.  See comments above for cases 11, 12
					 * with SBP = 2.
					 */
					if (h % 6 == 1) {
						mpz_set(f[6], x);
						mpz_set(f[0], y);
						exp_offset = -1;
					}
					else {
						mpz_set(f[6], y);
						mpz_set(f[0], x);
						exp_offset = 1;
					}
					mpz_set_si(f[3], LM * 3 * xsqr * ysqr);
					exp_factor = 3;
					mode = MODE_EXPAND;
				}
				else {
					/*
					 * Case 8: sextic.  Unlike with SBP = 2, this
					 * is a perfectly reasonable case, since there can't
					 * be an algebraic factor of 3 when SBP = 3.  However
					 * the comment for that case about the unusual
					 * properties that make it more like a natural
					 * sextic do apply here as well.
					 */
					k = h / 3;
					mpz_set_si(f[6], a * a * a);
					mpz_set_si(f[3], LM * 9);
					mpz_set_si(f[0], b * b * b);
					mode = MODE_NATURAL;
				}
			}
			else if (d == 8) {
				/* Cases 9-12: octic */
				if (h % 8 == 1) {
					mpz_set(f[8], x);
					mpz_set_si(f[4], 1);
					mpz_set(f[0], y);
					exp_offset = -1;
				}
				else if (h % 8 == 3) {
					mpz_set(f[8], x);
					mpz_mul(f[8], f[8], x);
					mpz_mul(f[8], f[8], x);
					mpz_set(f[4], x);
					mpz_mul(f[4], f[4], y);
					mpz_set(f[0], y);
					mpz_mul(f[0], f[0], y);
					mpz_mul(f[0], f[0], y);
					exp_offset = -3;
				}
				else if (h % 8 == 5) {
					mpz_set(f[8], y);
					mpz_mul(f[8], f[8], y);
					mpz_mul(f[8], f[8], y);
					mpz_set(f[4], x);
					mpz_mul(f[4], f[4], y);
					mpz_set(f[0], x);
					mpz_mul(f[0], f[0], x);
					mpz_mul(f[0], f[0], x);
					exp_offset = 3;
				}
				else {
					mpz_set(f[8], y);
					mpz_set_si(f[4], 1);
					mpz_set(f[0], x);
					exp_offset = 1;
				}
				mpz_mul_si(f[4], f[4], LM * 3 * xsqr * ysqr);
				exp_factor = 4;
				mode = MODE_EXPAND;
			}
			else {
				goto exit;
			}
		}
		break;
	case 5:
		/* 5 cases */
		if (d != 0 && d != 4 && d != 8) goto exit;
		if (h % 3 == 0) {
			/* Use the algebraic factor.  Octic or quartic? */
			k = h / 3;
			if (d == 0 || d == 4) {
				/* Case 1: quartic with algebraic factor of 3 */
				d = 4;
				mpz_set_si(f[4], 1);
				mpz_set_si(f[3], LM * 5);
				mpz_set_si(f[2], -10);
				mpz_set_si(f[1], -LM * 50);
				mpz_set_si(f[0], 25);
				mode = MODE_HALF;
			}
			else {
				/* Case 2: octic with algebraic factor of 3 */
				mpz_set_si(f[8], a * a * a * a);
				mpz_set_si(f[7], LM * 5 * a * a * a);
				mpz_set_si(f[6], 10 * a * a);
				mpz_set_si(f[5], LM * 25 * a);
				mpz_set_si(f[4], 75);
				mpz_set_si(f[3], LM * 25 * b);
				mpz_set_si(f[2], 10 * b * b);
				mpz_set_si(f[1], LM * 5 * b * b * b);
				mpz_set_si(f[0], b * b * b * b);
				mode = MODE_NATURAL;
			}
		}
		else {
			/* No algebraic factor.  Octic or quartic? */
			if (d == 0 || d == 4) {
				/* Case 3: quartic */
				d = 4;
				mpz_set_si(f[4], a * a);
				mpz_set_si(f[3], LM * 5 * a);
				mpz_set_si(f[2], 15);
				mpz_set_si(f[1], LM * 5 * b);
				mpz_set_si(f[0], b * b);
				mode = MODE_NATURAL;
			}
			else {
				/* Cases 4, 5: octic */
				if (h % 4 == 1) {
					mpz_set(f[8], x);
					mpz_mul(f[8], f[8], x);
					mpz_set(f[6], x);
					mpz_set(f[2], y);
					mpz_set(f[0], y);
					mpz_mul(f[0], f[0], y);
					exp_offset = -1;
				}
				else {
					mpz_set(f[8], y);
					mpz_mul(f[8], f[8], y);
					mpz_set(f[6], y);
					mpz_set(f[2], x);
					mpz_set(f[0], x);
					mpz_mul(f[0], f[0], x);
					exp_offset = 1;
				}
				mpz_mul_si(f[6], f[6], LM * 5 * xsqr * ysqr);
				mpz_set_si(f[4], 3);
				mpz_mul(f[4], f[4], x);
				mpz_mul(f[4], f[4], y);
				mpz_mul_si(f[2], f[2], LM * 5 * xsqr * ysqr);
				exp_factor = 2;
				mode = MODE_EXPAND;
			}
		}
		break;
	case 6:
		/* 5 cases */
		if (h % 5 == 0 && (d == 0 || d == 8)) {
			/* Case 1: octic with algebraic factor of 5 */
			d = 8;
			k = h / 5;
			mpz_set_si(f[8], 1);
			mpz_set_si(f[7], -LM * 6);
			mpz_set_si(f[6], -30);
			mpz_set_si(f[5], LM * 216);
			mpz_set_si(f[4], 144);
			mpz_set_si(f[3], -LM * 1944);
			mpz_set_si(f[2], 0);
			mpz_set_si(f[1], LM * 5184);
			mpz_set_si(f[0], 1296);
			mode = MODE_HALF;
		}
		else if (h % 3 == 0 && (d == 0 || d == 6)) {
			/*
			 * Case 2: no algebraic factor here, but when h is a multiple
			 * of 3 there's a trick we can use to make a sextic.
			 */
			d = 6;
			k = h / 3;
			mpz_set_si(f[6], 1);
			mpz_set_si(f[4], -36);
			mpz_set_si(f[3], LM * 36);
			mpz_set_si(f[2], 324);
			mpz_set_si(f[1], -LM * 648);
			mpz_set_si(f[0], 216);
			mode = MODE_HALF;
		}
		else {
			/* No algebraic, or sextic was not allowed. Octic or quartic? */
			if (d == 0 || d == 4) {
				/* Case 3: quartic */
				d = 4;
				mpz_set_si(f[4], a * a);
				mpz_set_si(f[3], LM * 6 * a);
				mpz_set_si(f[2], 18);
				mpz_set_si(f[1], LM * 6 * b);
				mpz_set_si(f[0], b * b);
				mode = MODE_NATURAL;
			}
			else if (d == 8) {
				/* Cases 4, 5: octic, expanded from quartic */
				if (h % 4 == 1) {
					mpz_set(f[8], x);
					mpz_mul(f[8], f[8], x);
					mpz_set(f[6], x);
					mpz_set_si(f[4], 3);
					mpz_mul(f[4], f[4], x);
					mpz_mul(f[4], f[4], y);
					mpz_set(f[2], y);
					mpz_set(f[0], y);
					mpz_mul(f[0], f[0], y);
					exp_offset = -1;
				}
				else {
					mpz_set(f[8], y);
					mpz_mul(f[8], f[8], y);
					mpz_set(f[6], y);
					mpz_set_si(f[4], 3);
					mpz_mul(f[4], f[4], x);
					mpz_mul(f[4], f[4], y);
					mpz_set(f[2], x);
					mpz_set(f[0], x);
					mpz_mul(f[0], f[0], x);
					exp_offset = 1;
				}
				mpz_mul_si(f[6], f[6], LM * 6 * xsqr * ysqr);
				mpz_mul_si(f[2], f[2], LM * 6 * xsqr * ysqr);
				exp_factor = 2;
				mode = MODE_EXPAND;
			}
			else {
				goto exit;
			}
		}
		break;
	case 7:
		/* 2 cases */
		if (d != 0 && d != 6) goto exit;
		d = 6;
		if (h % 3 == 0) {
			k = h / 3;
			mpz_set_si(f[6], 1);
			mpz_set_si(f[5], -LM * 7);
			mpz_set_si(f[4], -14);
			mpz_set_si(f[3], LM * 196);
			mpz_set_si(f[2], -392);
			mpz_set_si(f[0], 343);
			mode = MODE_HALF;
		}
		else {
			mpz_set_si(f[6], a * a * a);
			mpz_set_si(f[5], LM * 7 * a * a);
			mpz_set_si(f[4], 21 * a);
			mpz_set_si(f[3], LM * 49);
			mpz_set_si(f[2], 21 * b);
			mpz_set_si(f[1], LM * 7 * b * b);
			mpz_set_si(f[0], b * b * b);
			mode = MODE_NATURAL;
		}
		break;
	case 10:
		/* 3 cases */
		if ((d == 0 || d == 8) && h % 3 == 0) {
			/* Use the algebraic factor */
			if (d != 0 && d != 8) goto exit;
			d = 8;
			k = h / 3;
			mpz_set_si(f[8], 1);
			mpz_set_si(f[7], -LM * 10);
			mpz_set_si(f[6], -30);
			mpz_set_si(f[5], LM * 600);
			mpz_set_si(f[4], -1200);
			mpz_set_si(f[3], -LM * 7000);
			mpz_set_si(f[2], 32000);
			mpz_set_si(f[1], -LM * 40000);
			mpz_set_si(f[0], 10000);
			mode = MODE_HALF;
		}
		else {
			/*
			 * No algebraic factors, or a non-octic was requested.
			 * Octic or quartic?
			 */
			if (d == 0 || d == 4) {
				d = 4;
				mpz_set_si(f[4], 1);
				mpz_set_si(f[3], LM * 10);
				mpz_set_si(f[2], 10);
				mpz_set_si(f[1], -LM * 100);
				mpz_set_si(f[0], -100);
				mode = MODE_HALF;
			}
			else if (d == 8) {
				d = 8;
				mpz_set_si(f[8], a * a * a * a);
				mpz_set_si(f[7], LM * 10 * a * a * a);
				mpz_set_si(f[6], 50 * a * a);
				mpz_set_si(f[5], LM * 200 * a);
				mpz_set_si(f[4], 700);
				mpz_set_si(f[3], LM * 200 * b);
				mpz_set_si(f[2], 50 * b * b);
				mpz_set_si(f[1], LM * 10 * b * b * b);
				mpz_set_si(f[0], b * b * b * b);
				mode = MODE_NATURAL;
			}
			else {
				goto exit;
			}
		}
		break;
	case 11:
		/* Single case, no algebraic factors */
		if (d != 0 && d != 5) goto exit;
		d = 5;
		mpz_set_si(f[5], 1);
		mpz_set_si(f[4], LM * 11);
		mpz_set_si(f[2], -LM * 363);
		mpz_set_si(f[1], -1331);
		mpz_set_si(f[0], -LM * 1331);
		mode = MODE_HALF;
		break;
	case 13:
		/* Single case, no algebraic factors */
		if (d != 0 && d != 6) goto exit;
		d = 6;
		mpz_set_si(f[6], 1);
		mpz_set_si(f[5], LM * 13);
		mpz_set_si(f[4], 13);
		mpz_set_si(f[3], -LM * 338);
		mpz_set_si(f[2], -676);
		mpz_set_si(f[1], LM * 2197);
		mpz_set_si(f[0], 2197);
		mode = MODE_HALF;
		break;
	case 14:
		/* Single case, no algebraic factors */
		if (d != 0 && d != 6) goto exit;
		d = 6;
		mpz_set_si(f[6], 1);
		mpz_set_si(f[5], LM * 14);
		mpz_set_si(f[4], 14);
		mpz_set_si(f[3], -LM * 588);
		mpz_set_si(f[2], -3136);
		mpz_set_si(f[1], -LM * 5488);
		mpz_set_si(f[0], -2744);
		mode = MODE_HALF;
		break;
	case 15:
		/* 2 cases.  Octic or quartic (default to quartic) */
		if (d == 0 || d == 4) {
			d = 4;
			mpz_set_si(f[4], 1);
			mpz_set_si(f[3], LM * 15);
			mpz_set_si(f[2], 60);
			mpz_set_si(f[0], -225);
			mode = MODE_HALF;
		}
		else if (d == 8) {
			mpz_set_si(f[8], a * a * a * a);
			mpz_set_si(f[7], LM * 15 * a * a * a);
			mpz_set_si(f[6], 120 * a * a);
			mpz_set_si(f[5], LM * 675 * a);
			mpz_set_si(f[4], 2925);
			mpz_set_si(f[3], LM * 675 * b);
			mpz_set_si(f[2], 120 * b * b);
			mpz_set_si(f[1], LM * 15 * b * b * b);
			mpz_set_si(f[0], b * b * b * b);
			mode = MODE_NATURAL;
		}
		else {
			goto exit;
		}
		break;
	case 17:
		/* Single case, no algebraic factors */
		if (d != 0 && d != 8) goto exit;
		d = 8;
		mpz_set_si(f[8], 1);
		mpz_set_si(f[7], LM * 17);
		mpz_set_si(f[6], 17);
		mpz_set_si(f[5], -LM * 1156);
		mpz_set_si(f[4], -6647);
		mpz_set_si(f[2], 78608);
		mpz_set_si(f[1], LM * 167042);
		mpz_set_si(f[0], 83521);
		mode = MODE_HALF;
		break;
	case 21:
		/* Single case, no algebraic factors */
		if (d != 0 && d != 6) goto exit;
		d = 6;
		mpz_set_si(f[6], 1);
		mpz_set_si(f[5], LM * 21);
		mpz_set_si(f[4], 84);
		mpz_set_si(f[3], -LM * 882);
		mpz_set_si(f[2], -7938);
		mpz_set_si(f[1], -LM * 18522);
		mpz_set_si(f[0], -9261);
		mode = MODE_HALF;
		break;
	case 30:
		/* Single case, no algebraic factors */
		if (d != 0 && d != 8) goto exit;
		d = 8;
		mpz_set_si(f[8], 1);
		mpz_set_si(f[7], LM * 30);
		mpz_set_si(f[6], 210);
		mpz_set_si(f[5], -LM * 1800);
		mpz_set_si(f[4], -28800);
		mpz_set_si(f[3], -LM * 81000);
		mpz_set_si(f[2], 324000);
		mpz_set_si(f[1], LM * 1620000);
		mpz_set_si(f[0], 810000);
		mode = MODE_HALF;
		break;
	default:
		goto exit;
	}

	switch (mode) {
	case MODE_HALF:
		mpz_pow_ui(g[0], x, (unsigned long)k);
		mpz_pow_ui(r, y, (unsigned long)k);
		mpz_add(g[0], g[0], r);
		mpz_pow_ui(g[1], x, (unsigned long)((k - 1) / 2));
		mpz_pow_ui(r, y, (unsigned long)((k - 1) / 2));
		mpz_mul(g[1], g[1], r);
		mpz_mul_ui(g[1], g[1], (unsigned long)(xsqr * ysqr));
		/*
		 * Note the integer division here.  Usually d is even,
		 * in which case (d+1)/2 is just d/2, so we're just
		 * taking the square root of sbp.  But if d is odd
		 * (currently only when sbp is 11), then the correct
		 * exponent depends on d.
		 */
		*skewness = pow((double)sbp, (double)((d + 1) / 2) / d);
		*difficulty = log10(dx) * d * k;
		break;
	case MODE_NATURAL:
		mpz_pow_ui(g[0], x, (unsigned long)((k - 1) / 2));
		mpz_mul_ui(g[0], g[0], (unsigned long)xsqr);
		mpz_pow_ui(g[1], y, (unsigned long)((k - 1) / 2));
		mpz_mul_ui(g[1], g[1], (unsigned long)ysqr);
		*skewness = pow((double)b / a, 0.5);
		*difficulty = log10(dx) * d / 2 * k;
		break;
	case MODE_EXPAND:
		mpz_pow_ui(g[0], x, (unsigned long)((k + exp_offset) / (2 * exp_factor)));
		mpz_pow_ui(g[1], y, (unsigned long)((k + exp_offset) / (2 * exp_factor)));
		*skewness = pow(dy / dx, (double)(-exp_offset) / (2 * exp_factor));
		if (exp_offset < 0) {
			*difficulty = log10(dx) * (double)(d / (2 * exp_factor)) * k;
		}
		else {
			*difficulty = (double)(d / (2 * exp_factor)) *
				(log10(dx) * (k + exp_offset) + log10(dy) * exp_offset);
		}
		break;
	}
	mpz_neg(g[1], g[1]);
	*degree = d;
	*lm = LM;
	success = 1;

exit:
	mpz_clear(r);
	return success;
}


// ****************************************************************************************
// end Phi functions
// ****************************************************************************************

int check_aurif(mpz_t N, mpz_t x, mpz_t y, int n, int sign, int verbose)
{
	// do the beginning part of generate_aurif to see if 
	// an Aurifeuillian poly is possible.
	int sbp;
	int a, b;
	int xsqr;
	int ysqr;
	int i;
	mpz_t r;
	int primes[6];
	int exps[6];
	int nprimes;
	int success = 1;
	int LM;  /* -1 for L, 1 for M, 0 for error */

	mpz_init(r);

	/* Find the squarefree base product (sbp) and extract the square parts */
	mpz_set(r, x);
	nprimes = (int)trialdiv(r, primes, exps, 31, 6);
	if (mpz_cmp_ui(r, 1) != 0) {
		/* Too many prime factors of bases.  Bailing out. */
		success = 0;
		goto exit;
	}
	a = b = xsqr = ysqr = 1;
	for (i = 0; i < nprimes; i++) {
		if (exps[i] % 2 == 1) {
			a *= primes[i];
		}
		xsqr *= ipwr(primes[i], exps[i] / 2);	/* May truncate */
	}
	mpz_set(r, y);
	nprimes = (int)trialdiv(r, primes, exps, 31, 6);
	if (mpz_cmp_ui(r, 1) != 0) {
		/* Too many prime factors of bases.  Bailing out. */
		success = 0;
		goto exit;
	}
	for (i = 0; i < nprimes; i++) {
		if (exps[i] % 2 == 1) {
			b *= primes[i];
		}
		ysqr *= ipwr(primes[i], exps[i] / 2);	/* May truncate */
	}
	sbp = a * b;
	//printf("sbp = %d, ", sbp);

	/* Got the SBP.  Is there an Aurifeuillian factorization? */
	if ((sbp % 4 == 1 && sign > 0) || (sbp % 4 != 1 && sign < 0)) {
		/* We're on the wrong side. */
		success = 0;
		goto exit;
	}
	if (n % sbp != 0 || (n / sbp) % 2 != 1) {
		/* Exponent isn't an odd multiple of SBP. */
		success = 0;
		goto exit;
	}
	if (sbp == 19 || sbp == 22 || sbp == 23 || sbp == 26 || sbp == 29 || sbp > 30) {
		/* We can't make a polynomial with a reasonable degree. */
		success = 0;
		goto exit;
	}

	/*
	 * We now know there should be an Aurifeuillian factorization.
	 * Let's see if we can use it.
	 */
	LM = find_aurifeuillian(N, x, y, n, sbp, xsqr * ysqr);
	if (LM == 0) {
		/* N didn't divide either form, bail out. */
		success = 0;
		goto exit;
	}

exit:
	if (success && (verbose >= 0))
	{
		gmp_printf("gen: Aurifeuillian %c-polynomial is possible for input %Zd^%d %c %Zd^%d\n",
			LM > 0 ? 'M' : 'L', x, n, sign > 0 ? '+' : '-', y, n);
	}
	mpz_clear(r);

	return success;
}

void find_aurifeuillian_form(fact_obj_t* fobj, snfs_t* poly)
{
	int VFLAG = fobj->VFLAG;
	int i, j, k;
	mpz_t term, t, n;
	
	mpz_init(t);
	mpz_init(term);
	mpz_init(n);

	// use the full input to check for aurifeullian forms.
	// we check for divisibility with the cofactor, if any are found.
	//mpz_set(n, fobj->nfs_obj.gmp_n);
	mpz_set(n, poly->n);


	// if the base and exponent admit an Aurifeuillian form, add the two
	// factors if they divide the input.  We don't have code to build SNFS polys for
	// these, yet, but can still halve the size of the input and do qs/gnfs on those.
#define NAURI 12
	int auri_bases[NAURI] = { 2, 3, 5, 6, 7, 10, 11, 12, 13, 14, 15, 18 };
	int auri_m[NAURI] = { 4, 6, 10, 12, 14, 20, 22, 6, 26, 28, 30, 4 };	// exponent multiplier
	int auri_c[NAURI] = { 2, 3, 5, 6, 7, 10, 11, 3, 13, 14, 15, 2 };	// exponent constant
	int auri_0[NAURI] = { 1, 1, -1, 1, 1, 1, 1, 1, -1, 1, 1, 1 };		// 0th order term
	int base;
	int do_check = 0;
	mpz_t F, L, M, C, D, a, b;

	mpz_init(F);
	mpz_init(L);
	mpz_init(M);
	mpz_init(C);
	mpz_init(D);
	mpz_init(a);
	mpz_init(b);

	if (poly->form_type == SNFS_H_CUNNINGHAM)
	{

	//factor(a ^ 4 + 2 ^ 2 * b ^ 4)			2^(4k+2)+1
	//	[a ^ 2 - 2 * b * a + 2 * b ^ 2 1]
	//
	//	[a ^ 2 + 2 * b * a + 2 * b ^ 2 1]
	//
	//factor(a ^ 6 + 3 ^ 3 * b ^ 6)			3^(6k+3)+1
	//	[a ^ 2 + 3 * b ^ 2 1]
	//
	//	[a ^ 2 - 3 * b * a + 3 * b ^ 2 1]
	//
	//	[a ^ 2 + 3 * b * a + 3 * b ^ 2 1]
	//
	//factor(a ^ 10 - 5 ^ 5 * b ^ 10)		5^(10k+5)-1
	//	[a ^ 2 - 5 * b ^ 2 1]
	//
	//	[a ^ 4 - 5 * b * a ^ 3 + 15 * b ^ 2 * a ^ 2 - 25 * b ^ 3 * a + 25 * b ^ 4 1]
	//
	//	[a ^ 4 + 5 * b * a ^ 3 + 15 * b ^ 2 * a ^ 2 + 25 * b ^ 3 * a + 25 * b ^ 4 1]
	//
	//factor(a^12+6^6*b^12)		6^(12k+6)+1
	//	[a ^ 4 + 36 * b ^ 4 1]
	//
	//	[a ^ 4 - 6 * b * a ^ 3 + 18 * b ^ 2 * a ^ 2 - 36 * b ^ 3 * a + 36 * b ^ 4 1]
	//
	//	[a ^ 4 + 6 * b * a ^ 3 + 18 * b ^ 2 * a ^ 2 + 36 * b ^ 3 * a + 36 * b ^ 4 1]
	//
	//factor(a ^ 14 + 7 ^ 7 * b ^ 14)	7^(14k+7)+1
	//	[a ^ 2 + 7 * b ^ 2 1]
	//
	//	[a ^ 6 - 7 * b * a ^ 5 + 21 * b ^ 2 * a ^ 4 - 49 * b ^ 3 * a ^ 3 + 147 * b ^ 4 * a ^ 2 - 343 * b ^ 5 * a + 343 * b ^ 6 1]
	//
	//	[a ^ 6 + 7 * b * a ^ 5 + 21 * b ^ 2 * a ^ 4 + 49 * b ^ 3 * a ^ 3 + 147 * b ^ 4 * a ^ 2 + 343 * b ^ 5 * a + 343 * b ^ 6 1]
	//
	//factor(a ^ 20 + 10 ^ 10 * b ^ 20)		10^(20k+10)+1
	//	[a ^ 4 + 100 * b ^ 4 1]
	//
	//	[a ^ 8 - 10 * b * a ^ 7 + 50 * b ^ 2 * a ^ 6 - 200 * b ^ 3 * a ^ 5 + 700 * b ^ 4 * a ^ 4 - 2000 * b ^ 5 * a ^ 3 + 5000 * b ^ 6 * a ^ 2 - 10000 * b ^ 7 * a + 10000 * b ^ 8 1]
	//
	//	[a ^ 8 + 10 * b * a ^ 7 + 50 * b ^ 2 * a ^ 6 + 200 * b ^ 3 * a ^ 5 + 700 * b ^ 4 * a ^ 4 + 2000 * b ^ 5 * a ^ 3 + 5000 * b ^ 6 * a ^ 2 + 10000 * b ^ 7 * a + 10000 * b ^ 8 1]
	//
	//factor(a ^ 22 + 11 ^ 11 * b ^ 22)		11^(22k+11)+1
	//	[a ^ 2 + 11 * b ^ 2 1]
	//
	//	[a ^ 10 - 11 * b * a ^ 9 + 55 * b ^ 2 * a ^ 8 - 121 * b ^ 3 * a ^ 7 - 121 * b ^ 4 * a ^ 6 + 1331 * b ^ 5 * a ^ 5 - 1331 * b ^ 6 * a ^ 4 - 14641 * b ^ 7 * a ^ 3 + 73205 * b ^ 8 * a ^ 2 - 161051 * b ^ 9 * a + 161051 * b ^ 10 1]
	//
	//	[a ^ 10 + 11 * b * a ^ 9 + 55 * b ^ 2 * a ^ 8 + 121 * b ^ 3 * a ^ 7 - 121 * b ^ 4 * a ^ 6 - 1331 * b ^ 5 * a ^ 5 - 1331 * b ^ 6 * a ^ 4 + 14641 * b ^ 7 * a ^ 3 + 73205 * b ^ 8 * a ^ 2 + 161051 * b ^ 9 * a + 161051 * b ^ 10 1]
	//
	//factor(a ^ 12 + 3 ^ 3 * b ^ 12)		12^(6k+3)+1
	//	[a ^ 4 + 3 * b ^ 4 1]
	//
	//	[a ^ 4 - 3 * b ^ 2 * a ^ 2 + 3 * b ^ 4 1]
	//
	//	[a ^ 4 + 3 * b ^ 2 * a ^ 2 + 3 * b ^ 4 1]

#define NUM_AURI_H_BASE 8
#define NUM_AURI_H_TERMS 11
		// up to 10th power terms
		int num_fterms_h[NUM_AURI_H_BASE] = { 1, 3, 3, 5, 3, 5, 3, 5 };
		int num_lterms_h[NUM_AURI_H_BASE] = { 3, 3, 5, 5, 7, 9, 11, 5 };
		int num_mterms_h[NUM_AURI_H_BASE] = { 3, 3, 5, 5, 7, 9, 11, 5 };
		int fcoeffs_h[NUM_AURI_H_BASE][NUM_AURI_H_TERMS] = {
			{0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},			 // base 2
			{3, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0},			 // base 3
			{-5, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0},			 // base 5
			{36, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0},			 // base 6
			{7, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0},			 // base 7
			{100, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0},		 // base 10
			{11, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0},			 // base 11
			{3, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0} };		 // base 12
		int lcoeffs_h[NUM_AURI_H_BASE][NUM_AURI_H_TERMS] = {
			{2, -2, 1, 0, 0, 0, 0, 0, 0, 0, 0},
			{3, -3, 1, 0, 0, 0, 0, 0, 0, 0, 0},
			{25, -25, 15, -5, 1, 0, 0, 0, 0, 0, 0},
			{36, -36, 18, -6, 1, 0, 0, 0, 0, 0, 0},
			{343, -343, 147, -49, 21, -7, 1, 0, 0, 0, 0},
			{10000, -10000, 5000, -2000, 700, -200, 50, -10, 1, 0, 0},
			{161051, -161051, 73205, -14641, -1331, 1331, -121, -121, 55, -11, 1},
			{3, 0, -3, 0, 1, 0, 0, 0, 0, 0, 0} };
		int mcoeffs_h[NUM_AURI_H_BASE][NUM_AURI_H_TERMS] = {
			{2, 2, 1, 0, 0, 0, 0, 0, 0, 0, 0},
			{3, 3, 1, 0, 0, 0, 0, 0, 0, 0, 0},
			{25, 25, 15, 5, 1, 0, 0, 0, 0, 0, 0},
			{36, 36, 18, 6, 1, 0, 0, 0, 0, 0, 0},
			{343, 343, 147, 49, 21, 7, 1, 0, 0, 0, 0},
			{10000, 10000, 5000, 2000, 700, 200, 50, 10, 1, 0, 0},
			{161051, 161051, 73205, 14641, -1331, -1331, -121, 121, 55, 11, 1},
			{3, 0, 3, 0, 1, 0, 0, 0, 0, 0, 0} };

		// Aurifeuillian forms for Cunningham numbers are usually p^(p*(2k+1)) +/- 1, 
		// i.e., 2^(4k+2)+1 or 3^(6k+3)+1.
		// For homogeneous Aurifeuillian forms, the same algebraic identities can be used if
		// either base has additional square factors. 
		// For example, form 2^(4k+2)+1 can become (2a^2)^(4k+2) + (b^2)^(4k+2), and,
		// 3^(6k+3)+1 can become (3a^2)^(6k+3) + (b^2)^(6k+3), and so on.
		// When the squarefree part of the base, p, and exponent satisfy p^(p*(2k+1)), then
		// the sum of terms A^(2p) +/- p^p*B^(2p) will have the same Aurifeuillian factorization
		// as the non-homogeneous form, with 
		// A = (a*(p*a^2)^k) and
		// B = (b*(b^2)^k)
		// These factorizations up to squarefree part <= 12 were generated with pari-gp
		// and the coefficients listed above.  run through and check if our input matches
		// any of these forms, and if so, if it contains any factors in common with L or M.

		for (i = 0; i < NUM_AURI_H_BASE; i++)
		{
			base = auri_bases[i];

			if (((mpz_tdiv_ui(poly->base1, (unsigned long)base) == 0) ||
				(mpz_tdiv_ui(poly->base2, (unsigned long)base) == 0)) &&
				(poly->coeff2 == auri_0[i]))
			{
				UNUSED_VAR int coeff1, coeff2;
				if (mpz_tdiv_ui(poly->base1, (unsigned long)base) == 0)
				{
					coeff1 = poly->coeff1;
					coeff2 = poly->coeff2;
					mpz_set(a, poly->base1);
					mpz_set(b, poly->base2);
					mpz_tdiv_q_ui(C, poly->base1, (unsigned long)base);
					mpz_set(D, poly->base2);
				}
				else
				{
					coeff1 = poly->coeff2;
					coeff2 = poly->coeff1;
					mpz_set(a, poly->base2);
					mpz_set(b, poly->base1);
					mpz_tdiv_q_ui(C, poly->base2, (unsigned long)base);
					mpz_set(D, poly->base1);
				}

				if (mpz_perfect_square_p(C) && mpz_perfect_square_p(D))
				{
					if (((poly->exp1 - auri_c[i]) % auri_m[i]) == 0)
					{
						uint64_t sq1, sq2;

						mpz_sqrt(C, C);
						sq1 = mpz_get_u64(C);
						mpz_sqrt(D, D);
						sq2 = mpz_get_u64(D);

						// all constraints have been met, build F, L, and M factors from the table here:
						// https://en.wikipedia.org/wiki/Aurifeuillean_factorization
						k = (poly->exp1 - auri_c[i]) / auri_m[i];

						// check that we're on the right track
						mpz_pow_ui(C, a, (unsigned long)k);
						mpz_pow_ui(D, b, (unsigned long)k);
						mpz_mul_u64(a, C, sq1);
						mpz_mul_u64(b, D, sq2);
						mpz_pow_ui(C, a, (unsigned long)auri_m[i]);
						mpz_pow_ui(D, b, (unsigned long)auri_m[i]);
						// c^c is 10^10 or 11^11 for some bases: exceeds a 32-bit unsigned long on LLP64
						mpz_mul_u64(C, C, (uint64_t)pow(auri_c[i], auri_c[i]));
						if (coeff2 < 0)
							mpz_sub(term, C, D);
						else
							mpz_add(term, C, D);

						mpz_mod(term, term, n);
						if (mpz_cmp_ui(term, 0) != 0)
						{
							if (VFLAG > 0)
							{
								gmp_printf("gen: term unexpected does not divide form: "
									"exp = %u, c = %d, m = %d, "
									"k = %d, sq1 = %llu, sq2 = %llu, "
									"b1 = %Zd, b2 = %Zd, n = %Zd\na = %Zd\nb = %Zd\ncofactor %Zd\n",
									poly->exp1, auri_c[i], auri_m[i], k, (unsigned long long)sq1,
									(unsigned long long)sq2, poly->base1, poly->base2,
									n, C, D);
							}
							break;
						}
						else
						{
							if (VFLAG > 0)
							{
								gmp_printf("gen: full input has factor %Zd in common with form a^%d + %d^%d*b^%d\n",
									term, auri_m[i], auri_c[i], auri_c[i], auri_m[i]);
							}
						}

						mpz_set_ui(F, 0);
						for (j = 0; j < num_fterms_h[i]; j++)
						{
							mpz_pow_ui(D, a, (unsigned long)(num_fterms_h[i] - 1 - j));
							mpz_pow_ui(C, b, (unsigned long)j);
							mpz_mul(term, C, D);
							mpz_mul_si(term, term, fcoeffs_h[i][j]);
							mpz_add(F, F, term);
						}

						mpz_set_ui(L, 0);
						for (j = 0; j < num_lterms_h[i]; j++)
						{
							mpz_pow_ui(D, a, (unsigned long)(num_lterms_h[i] - 1 - j));
							mpz_pow_ui(C, b, (unsigned long)j);
							mpz_mul(term, C, D);
							mpz_mul_si(term, term, lcoeffs_h[i][j]);
							mpz_add(L, L, term);
						}
						mpz_set_ui(M, 0);
						for (j = 0; j < num_mterms_h[i]; j++)
						{
							mpz_pow_ui(D, a, (unsigned long)(num_mterms_h[i] - 1 - j));
							mpz_pow_ui(C, b, (unsigned long)j);
							mpz_mul(term, C, D);
							mpz_mul_si(term, term, mcoeffs_h[i][j]);
							mpz_add(M, M, term);
						}

						do_check = 1;
						break;
					}
				}
			}
		}
	}
	else
	{
		int fterm_em[NAURI] = { 0, 2, 2, 4, 2, 4, 2, 2, 2, 4, 0, 0 };		// f-term exponent multiplier
		int fterm_ec[NAURI] = { 0, 1, 1, 2, 1, 2, 1, 1, 1, 2, 0, 0 };		// f-term exponent constant
		int c_num_terms[NAURI] = { 2, 2, 3, 3, 4, 5, 6, 2, 7, 7, 5, 2 };	// number of C-terms
		int d_num_terms[NAURI] = { 1, 1, 2, 2, 3, 4, 5, 1, 6, 6, 4, 1 };	// number of D-terms
		int cterm_em[NAURI][7] = {				// C-term exponent multipliers
			{ 2, 0, 0, 0, 0, 0, 0 },			// base 2
			{ 2, 0, 0, 0, 0, 0, 0 },			// base 3
			{ 4, 2, 0, 0, 0, 0, 0 },			// base 5
			{ 4, 2, 0, 0, 0, 0, 0 },			// base 6
			{ 6, 4, 2, 0, 0, 0, 0 },			// base 7
			{ 8, 6, 4, 2, 0, 0, 0 },			// base 10
			{ 10, 8, 6, 4, 2, 0, 0 },			// base 11
			{ 2, 0, 0, 0, 0, 0, 0 },			// base 12
			{ 12, 10, 8, 6, 4, 2, 0 },	 		// base 13
			{ 12, 10, 8, 6, 4, 2, 0 },	 		// base 14
			{ 8, 6, 4, 2, 0 },					// base 15
			{ 2, 0 } };							// base 18
		int cterm_ec[NAURI][7] = {				// C-term exponent constants
			{ 1, 0, 0, 0, 0, 0, 0 },
			{ 1, 0, 0, 0, 0, 0, 0 },
			{ 2, 1, 0, 0, 0, 0, 0 },
			{ 2, 1, 0, 0, 0, 0, 0 },
			{ 3, 2, 1, 0, 0, 0, 0 },
			{ 4, 3, 2, 1, 0, 0, 0 },
			{ 5, 4, 3, 2, 1, 0, 0 },
			{ 1, 0, 0, 0, 0, 0, 0 },
			{ 6, 5, 4, 3, 2, 1, 0 },
			{ 6, 5, 4, 3, 2, 1, 0 },
			{ 4, 3, 2, 1, 0 },
			{ 1, 0 } };
		int cterm_m[NAURI][7] = {				// C-term constant coefficients
			{ 1, 1, 0, 0, 0, 0, 0 },
			{ 1, 1, 0, 0, 0, 0, 0 },
			{ 1, 3, 1, 0, 0, 0, 0 },
			{ 1, 3, 1, 0, 0, 0, 0 },
			{ 1, 3, 3, 1, 0, 0, 0 },
			{ 1, 5, 7, 5, 1, 0, 0 },
			{ 1, 5, -1, -1, 5, 1, 0 },
			{ 1, 1, 0, 0, 0, 0, 0 },
			{ 1, 7, 15, 19, 15, 7, 1 },
			{ 1, 7, 3, -7, 3, 7, 1 },
			{ 1, 8, 13, 8, 1 },
			{ 1, 1 } };
		int dterm_em[NAURI][6] = {				// D-term exponent multipliers
			{ 1, 0, 0, 0, 0, 0 },
			{ 1, 0, 0, 0, 0, 0 },
			{ 3, 1, 0, 0, 0, 0 },
			{ 3, 1, 0, 0, 0, 0 },
			{ 5, 3, 1, 0, 0, 0 },
			{ 7, 5, 3, 1, 0, 0 },
			{ 9, 7, 5, 3, 1, 0 },
			{ 1, 0, 0, 0, 0, 0 },
			{ 11, 9, 7, 5, 3, 1 },
			{ 11, 9, 7, 5, 3, 1 },
			{ 7, 5, 3, 1 },
			{ 1 } };
		int dterm_ec[NAURI][6] = {				// D-term exponent constants
			{ 1, 0, 0, 0, 0, 0 },
			{ 1, 0, 0, 0, 0, 0 },
			{ 2, 1, 0, 0, 0, 0 },
			{ 2, 1, 0, 0, 0, 0 },
			{ 3, 2, 1, 0, 0, 0 },
			{ 4, 3, 2, 1, 0, 0 },
			{ 5, 4, 3, 2, 1, 0 },
			{ 0, 0, 0, 0, 0, 0 },
			{ 6, 5, 4, 3, 2, 1 },
			{ 6, 5, 4, 3, 2, 1 },
			{ 4, 3, 2, 1 },
			{ 0 } };
		int dterm_m[NAURI][6] = {				// D-term constant coefficients
			{ 1, 0, 0, 0, 0, 0 },
			{ 1, 0, 0, 0, 0, 0 },
			{ 1, 1, 0, 0, 0, 0 },
			{ 1, 1, 0, 0, 0, 0 },
			{ 1, 1, 1, 0, 0, 0 },
			{ 1, 2, 2, 1, 0, 0 },
			{ 1, 1, -1, 1, 1, 0 },
			{ 6, 0, 0, 0, 0, 0 },
			{ 1, 3, 5, 5, 3, 1 },
			{ 1, 2, -1, -1, 2, 1 },
			{ 1, 3, 3, 1 },
			{ 6 } };

		for (i = 0; i < NAURI; i++)
		{
			base = auri_bases[i];
			// printf("checking form %d^(%dk + %d)+1\n", base, auri_m[i], auri_c[i]);
			if ((mpz_cmp_ui(poly->base1, (unsigned long)base) == 0) && (poly->coeff2 == auri_0[i]))
			{
				if (((poly->exp1 - auri_c[i]) % auri_m[i]) == 0)
				{
					k = (poly->exp1 - auri_c[i]) / auri_m[i];
					mpz_set_ui(term, (unsigned long)base);
					mpz_pow_ui(F, term, (unsigned long)(fterm_em[i] * k + fterm_ec[i]));
					if (poly->coeff2 < 0)
						mpz_sub_ui(F, F, 1);
					else
						mpz_add_ui(F, F, 1);

					// build F, L, and M factors from the table here:
					// https://en.wikipedia.org/wiki/Aurifeuillean_factorization
					mpz_set_ui(C, 0);
					//printf("Auri base: %d, %d C terms:\n", base, c_num_terms[i]);
					for (j = 0; j < c_num_terms[i]; j++)
					{
						//if (cterm_m[i][j] > 0)
						//{
						//	printf("%d*%d^(%d*%d+%d)\n", cterm_m[i][j], base, cterm_em[i][j], k, cterm_ec[i][j]);
						//}
						mpz_set_ui(term, (unsigned long)base);
						mpz_pow_ui(term, term, (unsigned long)(cterm_em[i][j] * k + cterm_ec[i][j]));
						mpz_mul_si(term, term, cterm_m[i][j]);
						mpz_add(C, C, term);
					}
					mpz_set_ui(D, 0);
					//printf("Auri base: %d, %d D terms:\n", base, c_num_terms[i]);
					for (j = 0; j < d_num_terms[i]; j++)
					{
						//if (dterm_m[i][j] > 0)
						//{
						//	printf("%d*%d^(%d*%d+%d)\n", dterm_m[i][j], base, dterm_em[i][j], k, dterm_ec[i][j]);
						//}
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
					gmp_printf("gen: found %d-digit Aurifeuillian F-factor\n", gmp_base10(t));
				}
				logprint_oc(fobj->flogname, "a", "gen: found %d-digit Aurifeuillian F-factor\n", gmp_base10(t));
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
				gmp_printf("gen: found %d-digit Aurifeuillian M-factor\n", gmp_base10(t));
			}
			logprint_oc(fobj->flogname, "a", "gen: found %d-digit Aurifeuillian M-factor\n", gmp_base10(t));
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
				gmp_printf("gen: found %d-digit Aurifeuillian L-factor\n", gmp_base10(t));
			}
			logprint_oc(fobj->flogname, "a", "gen: found %d-digit Aurifeuillian L-factor\n", gmp_base10(t));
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
	mpz_clear(a);
	mpz_clear(b);
	mpz_clear(t);
	mpz_clear(term);

	return;
}

// Algebraic factor removal for binomial forms x^e +/- y^e (Brent forms have
// y = 1, homogeneous Cunninghams have y = base2), with unit coefficients.
//
// Write the form as a divisor of x^E - y^E, with E = e for the '-' case and
// E = 2e for the '+' case (x^e + y^e = (x^2e - y^2e) / (x^e - y^e)).  Then
//
//     x^E - y^E = prod_{d | E} Phi_d(x, y)
//
// where Phi_d is the homogenized cyclotomic polynomial.  For the '+' case only
// the d with d | 2e and d !| e appear.  The input n (fobj->nfs_obj.gmp_n)
// divides the form, so it splits along these pieces: n = prod_d gcd(n, Phi_d).
// Every nontrivial piece except the largest is added to the factor list, n is
// reduced to the largest piece, and the form in 'poly' is rewritten to the
// smallest binomial that piece divides:
//     d odd:  x^d - y^d          d even:  x^(d/2) + y^(d/2)
// This handles even exponents with a '-' sign (which were previously halved
// blindly), exponents with any number of distinct prime factors, and inputs
// that mix factors of several algebraic pieces.
//
// On return poly->primitive holds Phi_E(x, y) of the form as passed in (used
// by AVX-ECM callers), poly->n holds the reduced n.
#define RAF_MAX_DIVS 512

static int raf_moebius(int n)
{
	int r = 1, p;
	for (p = 2; p * p <= n; p++)
	{
		if (n % p == 0)
		{
			n /= p;
			if (n % p == 0)
				return 0;
			r = -r;
		}
	}
	if (n > 1)
		r = -r;
	return r;
}

static int raf_divisors(int n, int* divs, int maxd)
{
	int d, nd = 0;
	for (d = 1; d <= n; d++)
	{
		if ((n % d) == 0)
		{
			if (nd >= maxd)
				return -1;
			divs[nd++] = d;		// ascending
		}
	}
	return nd;
}

// Aurifeuillian factorization of Lucas numbers: for odd k,
//   L(5k) = L(k) * A * B,  A = 5F(k)^2 - 5F(k) + 1,  B = 5F(k)^2 + 5F(k) + 1
// (from L(k)^2 = 5F(k)^2 - 4 for odd k:  L(5k)/L(k) = L(k)^4 + 5L(k)^2 + 5
//  = (L(k)^2 + 5)^2 - 25F(k)^2).  A and B are coprime.  Fibonacci numbers
// have no such factorization (F(5k)/F(k), k even, is just the F/L split).
// Called with the form canonicalized to L(j); splits nfs_obj.gmp_n along A
// and B, keeps the larger part, records the other in the factor list, and
// marks which half is kept in poly->LM (-1: A, "L"; 1: B, "M").
static void luc_aurif_split(fact_obj_t* fobj, snfs_t* poly, int VFLAG)
{
	int j = poly->exp1;
	int k, h;
	mpz_t F, half, g, co;

	if ((poly->coeff2 <= 0) || ((j % 5) != 0) || (((j / 5) & 1) == 0))
		return;
	k = j / 5;

	mpz_init(F);
	mpz_init(half);
	mpz_init(g);
	mpz_init(co);

	mpz_fib_ui(F, (unsigned long)k);

	for (h = 0; h < 2; h++)
	{
		// half = 5F^2 -/+ 5F + 1
		mpz_mul(half, F, F);
		mpz_mul_ui(half, half, 5);
		if (h == 0)
			mpz_submul_ui(half, F, 5);
		else
			mpz_addmul_ui(half, F, 5);
		mpz_add_ui(half, half, 1);

		mpz_gcd(g, fobj->nfs_obj.gmp_n, half);
		if (mpz_cmp_ui(g, 1) == 0)
		{
			// the input lies entirely in the other half
			poly->LM = (h == 0) ? 1 : -1;
			continue;
		}
		if (mpz_cmp(g, fobj->nfs_obj.gmp_n) == 0)
		{
			poly->LM = (h == 0) ? -1 : 1;
			continue;
		}

		mpz_divexact(co, fobj->nfs_obj.gmp_n, g);

		if (VFLAG >= 0)
		{
			// the smaller part is the one recorded; g lies in half h (A or B)
			int g_smaller = (mpz_cmp(g, co) < 0);
			int removed_is_A = g_smaller ? (h == 0) : (h != 0);
			printf("gen: found %d-digit Aurifeuillian %c-factor of L(%d)\n",
				gmp_base10(g_smaller ? g : co), removed_is_A ? 'L' : 'M', j);
		}
		logprint_oc(fobj->flogname, "a", "gen: found Aurifeuillian factor of L(%d)\n", j);

		// keep the larger part as the input, record the smaller
		if (mpz_cmp(g, co) >= 0)
		{
			add_to_factor_list(fobj->factors, co, fobj->VFLAG, fobj->NUM_WITNESSES, 0);
			mpz_set(fobj->nfs_obj.gmp_n, g);
			poly->LM = (h == 0) ? -1 : 1;
		}
		else
		{
			add_to_factor_list(fobj->factors, g, fobj->VFLAG, fobj->NUM_WITNESSES, 0);
			mpz_set(fobj->nfs_obj.gmp_n, co);
			poly->LM = (h == 0) ? 1 : -1;
		}
	}

	mpz_set(poly->n, fobj->nfs_obj.gmp_n);

	mpz_clear(F);
	mpz_clear(half);
	mpz_clear(g);
	mpz_clear(co);
	return;
}

void remove_algebraic_factors(fact_obj_t* fobj, snfs_t* poly, uint64_t* primes, uint64_t num_p, int VFLAG)
{
	int e = poly->exp1;
	int plus = (poly->coeff2 > 0);
	int E = plus ? 2 * e : e;
	int is_h = (poly->form_type == SNFS_H_CUNNINGHAM);
	// Lucas / Fibonacci forms: L(e) ~ "+", F(e) ~ "-" with (x, y) = (phi, psi).
	// phi^k - psi^k = sqrt(5) F(k), and the sqrt(5)'s cancel in every
	// Phi_d(phi, psi) with d > 1, so use x^k - y^k -> F(k) (Phi_1 -> 1).
	int is_luc = (poly->form_type == SNFS_LUCAS);
	int* divs;
	int nd, i, j;
	int target = -1;
	mpz_t* fk;			// fk[i] = x^divs[i] - y^divs[i]
	mpz_t* piece;		// piece[i] = part of n dividing Phi_divs[i]
	mpz_t phi, num, den, r, t, y;

	(void)primes;
	(void)num_p;

	mpz_set_ui(poly->primitive, 1);

	if ((e <= 0) || (poly->coeff1 != 1) || (abs(poly->coeff2) != 1))
		return;

	divs = (int*)malloc(RAF_MAX_DIVS * sizeof(int));
	nd = raf_divisors(E, divs, RAF_MAX_DIVS);
	if (nd <= 0)
	{
		free(divs);
		return;
	}

	if (VFLAG > 0)
	{
		if (is_luc)
			printf("gen: searching for algebraic factors of %c(%d)\n", plus ? 'L' : 'F', e);
		else
			gmp_printf("gen: searching for algebraic factors of exponent %d, bases %Zd, %Zd, coeffs %d, %d\n",
				e, poly->base1, poly->base2, poly->coeff1, poly->coeff2);
	}

	mpz_init(phi);
	mpz_init(num);
	mpz_init(den);
	mpz_init(r);
	mpz_init(t);
	mpz_init(y);

	if (is_h)
		mpz_set(y, poly->base2);
	else
		mpz_set_ui(y, 1);

	fk = (mpz_t*)malloc((size_t)nd * sizeof(mpz_t));
	piece = (mpz_t*)malloc((size_t)nd * sizeof(mpz_t));
	for (i = 0; i < nd; i++)
	{
		mpz_init(fk[i]);
		mpz_init_set_ui(piece[i], 1);
		if (is_luc)
		{
			mpz_fib_ui(fk[i], (unsigned long)divs[i]);
			continue;
		}
		mpz_pow_ui(fk[i], poly->base1, (unsigned long)divs[i]);
		mpz_pow_ui(t, y, (unsigned long)divs[i]);
		mpz_sub(fk[i], fk[i], t);
	}

	// remaining part of the input not yet assigned to a piece
	mpz_set(r, fobj->nfs_obj.gmp_n);

	for (i = 0; i < nd; i++)
	{
		int d = divs[i];

		// for the '+' case only d with d !| e are factors of x^e + y^e
		if (plus && ((e % d) == 0))
			continue;

		// Phi_d(x,y) = prod_{k | d} (x^k - y^k)^mu(d/k)
		mpz_set_ui(num, 1);
		mpz_set_ui(den, 1);
		for (j = 0; j <= i; j++)
		{
			int k = divs[j];
			int mu;
			if ((d % k) != 0)
				continue;
			mu = raf_moebius(d / k);
			if (mu > 0)
				mpz_mul(num, num, fk[j]);
			else if (mu < 0)
				mpz_mul(den, den, fk[j]);
		}
		mpz_divexact(phi, num, den);

		if (d == E)
			mpz_set(poly->primitive, phi);

		// collect the part of the input dividing this cyclotomic piece.
		// pieces are processed in ascending d, so intrinsic primes shared
		// with a smaller piece are assigned to the smaller piece.
		if (mpz_cmp_ui(r, 1) > 0)
		{
			mpz_gcd(t, r, phi);
			while (mpz_cmp_ui(t, 1) > 0)
			{
				mpz_mul(piece[i], piece[i], t);
				mpz_divexact(r, r, t);
				mpz_gcd(t, r, phi);
			}
		}

		if ((target < 0) || (mpz_cmp(piece[i], piece[target]) > 0))
			target = i;
	}

	if (mpz_cmp_ui(r, 1) > 0)
	{
		// should not happen if gmp_n divides the form; keep it with the input
		if (VFLAG > 0)
			gmp_printf("gen: warning: part of the input does not divide the form: %Zd\n", r);
	}

	if ((target >= 0) && (mpz_cmp_ui(piece[target], 1) > 0) && (mpz_cmp_ui(r, 1) == 0))
	{
		int d = divs[target];

		// report and remove every other nontrivial piece
		for (i = 0; i < nd; i++)
		{
			if ((i == target) || (mpz_cmp_ui(piece[i], 1) <= 0))
				continue;

			if (VFLAG > 0)
			{
				gmp_printf("gen: removing algebraic factor %Zd (from Phi_%d)\n", piece[i], divs[i]);
			}
			else if (VFLAG >= 0)
			{
				printf("gen: removing %d-digit algebraic factor (from Phi_%d)\n",
					gmp_base10(piece[i]), divs[i]);
			}
			logprint_oc(fobj->flogname, "a", "gen: removing %d-digit algebraic factor (from Phi_%d)\n",
				gmp_base10(piece[i]), divs[i]);

			add_to_factor_list(fobj->factors, piece[i], fobj->VFLAG, fobj->NUM_WITNESSES, 0);
			mpz_divexact(fobj->nfs_obj.gmp_n, fobj->nfs_obj.gmp_n, piece[i]);
		}

		// rewrite the form as the smallest binomial the remaining piece divides
		if (d & 1)
		{
			poly->exp1 = d;
			poly->coeff2 = -1;
		}
		else
		{
			poly->exp1 = d / 2;
			poly->coeff2 = 1;
		}

		if ((VFLAG > 0) && ((poly->exp1 != e) || ((poly->coeff2 > 0) != plus)))
		{
			if (is_luc)
				printf("gen: input divides primitive part of %c(%d)\n",
					poly->coeff2 > 0 ? 'L' : 'F', poly->exp1);
			else
				gmp_printf("gen: input divides primitive part of %Zd^%d %c %Zd^%d\n",
					poly->base1, poly->exp1, poly->coeff2 > 0 ? '+' : '-', y, poly->exp1);
		}
	}

	mpz_set(poly->n, fobj->nfs_obj.gmp_n);

	if (VFLAG > 2)
	{
		gmp_printf("gen: after remove_algebraic_factors()\n\tnfs_obj.gmp_n = %Zd\n", fobj->nfs_obj.gmp_n);
		gmp_printf("\tpoly->primitive = %Zd\n", poly->primitive);
	}

	for (i = 0; i < nd; i++)
	{
		mpz_clear(fk[i]);
		mpz_clear(piece[i]);
	}
	free(fk);
	free(piece);
	free(divs);
	mpz_clear(phi);
	mpz_clear(num);
	mpz_clear(den);
	mpz_clear(r);
	mpz_clear(t);
	mpz_clear(y);

	// with the form canonicalized, look for Aurifeuillian splits of what remains
	if (mpz_cmp_ui(poly->n, 1) > 0)
	{
		if (is_luc)
			luc_aurif_split(fobj, poly, VFLAG);
		else
			find_aurifeuillian_form(fobj, poly);
	}

	return;
}

// Brent forms c1*b^e + c2 with non-unit coefficients can still be a sum or
// difference of k-th powers: if c1*b^e = X^k and |c2| = Y^k, then the form has
// the algebraic factor X - Y (c2 < 0) or X + Y (c2 > 0, k odd).
// For example 30^74 - 50625 = (30^37 - 225)(30^37 + 225).
// Splits nfs_obj.gmp_n accordingly, keeping the larger piece and rewriting the
// form when the kept piece divides the smaller binomial X +/- Y.
// Returns 1 if gmp_n or the form changed.
int remove_binomial_power_factors(fact_obj_t* fobj, snfs_t* poly, int VFLAG)
{
	static const int kp[] = { 2, 3, 5, 7, 11, 13 };
	int changed = 0, again = 1, i;
	mpz_t c1r, c2r, X, t, g, co;

	if (poly->cyclo_form || (poly->form_type != SNFS_BRENT) || (mpz_cmp_ui(poly->base2, 1) != 0) ||
		(poly->coeff1 <= 0) || (poly->coeff2 == 0) || (poly->exp1 <= 1))
		return 0;

	mpz_init(c1r);
	mpz_init(c2r);
	mpz_init(X);
	mpz_init(t);
	mpz_init(g);
	mpz_init(co);

	while (again)
	{
		again = 0;

		if ((poly->coeff1 == 1) && (abs(poly->coeff2) == 1))
			break;		// pure cyclotomic: handled by remove_algebraic_factors

		for (i = 0; i < (int)(sizeof(kp) / sizeof(kp[0])); i++)
		{
			int k = kp[i];
			int c2 = abs(poly->coeff2);

			if ((poly->exp1 % k) != 0)
				continue;
			if ((poly->coeff2 > 0) && ((k & 1) == 0))
				continue;		// X^k + Y^k has no X + Y factor for even k

			mpz_set_ui(t, (unsigned long)poly->coeff1);
			if (!mpz_root(c1r, t, (unsigned long)k))
				continue;
			mpz_set_ui(t, (unsigned long)c2);
			if (!mpz_root(c2r, t, (unsigned long)k))
				continue;

			mpz_pow_ui(X, poly->base1, (unsigned long)(poly->exp1 / k));
			mpz_mul(X, X, c1r);
			if (poly->coeff2 < 0)
				mpz_sub(t, X, c2r);
			else
				mpz_add(t, X, c2r);

			mpz_gcd(g, fobj->nfs_obj.gmp_n, t);
			if (mpz_cmp_ui(g, 1) == 0)
				continue;		// input lies entirely in the other algebraic piece

			mpz_divexact(co, fobj->nfs_obj.gmp_n, g);

			if (mpz_cmp_ui(co, 1) > 0)
			{
				// both pieces nontrivial: keep the larger, record the smaller
				mpz_t* keep = (mpz_cmp(g, co) >= 0) ? &g : &co;
				mpz_t* drop = (keep == &g) ? &co : &g;

				if (VFLAG >= 0)
				{
					printf("gen: removing %d-digit algebraic factor of %d*%d^%d %c %d "
						"(difference of %d-th powers)\n", gmp_base10(*drop), poly->coeff1,
						(int)mpz_get_ui(poly->base1), poly->exp1, poly->coeff2 < 0 ? '-' : '+', c2, k);
				}
				logprint_oc(fobj->flogname, "a", "gen: removing %d-digit algebraic factor "
					"(difference of %d-th powers)\n", gmp_base10(*drop), k);

				add_to_factor_list(fobj->factors, *drop, fobj->VFLAG, fobj->NUM_WITNESSES, 0);
				mpz_set(fobj->nfs_obj.gmp_n, *keep);
				changed = 1;

				if (keep != &g)
				{
					// kept piece is the primitive cofactor: the form stays as is
					break;
				}
			}

			// the input divides X +/- Y: use that smaller binomial
			if (mpz_fits_sint_p(c1r) && mpz_fits_sint_p(c2r))
			{
				poly->coeff1 = (int)mpz_get_si(c1r);
				poly->coeff2 = (poly->coeff2 < 0) ? -(int)mpz_get_si(c2r) : (int)mpz_get_si(c2r);
				poly->exp1 = poly->exp1 / k;
				changed = 1;
				again = 1;

				if (VFLAG > 0)
				{
					gmp_printf("gen: input divides %d*%Zd^%d %c %d\n", poly->coeff1, poly->base1,
						poly->exp1, poly->coeff2 < 0 ? '-' : '+', abs(poly->coeff2));
				}
			}
			break;
		}
	}

	if (changed)
		mpz_set(poly->n, fobj->nfs_obj.gmp_n);

	mpz_clear(c1r);
	mpz_clear(c2r);
	mpz_clear(X);
	mpz_clear(t);
	mpz_clear(g);
	mpz_clear(co);
	return changed;
}
