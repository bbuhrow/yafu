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

// license for the cyclotomic portion of SNFS polynomial generation:

/* Make SNFS polynomials for cyclotomic numbers.

  Copyright 2005 Alexander Kruppa.
			2022 Jon Becker

  This program is free software; you can redistribute it and/or modify it
  under the terms of the GNU General Public License as published by the
  Free Software Foundation; either version 2 of the License, or (at your
  option) any later version.

  This program is distributed in the hope that it will be useful, but WITHOUT
  ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
  FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License for
  more details.

  You should have received a copy of the GNU General Public License along
  with this program; see the file COPYING.  If not, write to the Free
  Software Foundation, Inc., 59 Temple Place - Suite 330, Boston, MA
  02111-1307, USA.
*/

#include <stdio.h>
#include "nfs_impl.h"
#include "ytools.h"
#include "gmp_xface.h"
#include <math.h>

#undef POSITIVE
#define POSITIVE 1
#undef NEGATIVE
#define NEGATIVE 0

static int try_homogeneous_binomial_form(mpz_t base, int exponent, int leading_coeff,
	mpz_t subtrahend, mpz_t n, snfs_t* form)
{
	int degree, max_degree;
	mpz_t root, coeff_root, coeff;

	if (leading_coeff <= 0 ||
		((leading_coeff > 1) && (mpz_cmpabs_ui(subtrahend, 1) != 0)) ||
		((leading_coeff == 1) && (mpz_cmpabs_ui(subtrahend, 2) < 0)))
		return 0;

	max_degree = exponent;
	mpz_init_set_ui(coeff, (unsigned long)leading_coeff);
	if (leading_coeff > 1)
	{
		int coeff_max_degree = (int)mpz_sizeinbase(coeff, 2) - 1;
		if (coeff_max_degree < max_degree)
			max_degree = coeff_max_degree;
	}
	if (mpz_cmpabs_ui(subtrahend, 1) > 0)
	{
		int subtrahend_max_degree = (int)mpz_sizeinbase(subtrahend, 2) - 1;
		if (subtrahend_max_degree < max_degree)
			max_degree = subtrahend_max_degree;
	}

	mpz_init(root);
	mpz_init(coeff_root);
	for (degree = 4; degree <= max_degree; degree++)
	{
		if ((exponent % degree) != 0)
			continue;
		if ((mpz_sgn(subtrahend) < 0) && ((degree & 1) == 0))
			continue;
		if (!mpz_root(coeff_root, coeff, (unsigned long)degree))
			continue;
		if (!mpz_root(root, subtrahend, (unsigned long)degree))
			continue;

		form->form_type = SNFS_H_CUNNINGHAM;
		form->coeff1 = 1;
		form->coeff2 = (mpz_sgn(root) < 0) ? 1 : -1;
		form->exp1 = degree;
		mpz_pow_ui(form->base1, base, (unsigned long)(exponent / degree));
		mpz_mul(form->base1, form->base1, coeff_root);
		mpz_abs(form->base2, root);
		{
			mpz_t common;
			mpz_init(common);
			mpz_gcd(common, form->base1, form->base2);
			if (mpz_cmp_ui(common, 1) > 0)
			{
				mpz_divexact(form->base1, form->base1, common);
				mpz_divexact(form->base2, form->base2, common);
			}
			mpz_clear(common);
		}
		mpz_set(form->n, n);

		mpz_clear(root);
		mpz_clear(coeff_root);
		mpz_clear(coeff);
		return 1;
	}

	mpz_clear(root);
	mpz_clear(coeff_root);
	mpz_clear(coeff);
	return 0;
}

// The divisors d of an exponent that give a polynomial degree phi(d) in
// [4, 12].  Together with a cheap modular residue filter, a perfect d-th
// power residue of i^j (mod n) gives a homogeneous binomial form just like
// the d-th power +/- 1 Brent case.
typedef struct
{
	int d;
	unsigned long prime;
	uint64_t mask;
} power_divisor_t;

static const power_divisor_t power_divisors[] = {
	{  5, 41, 0x1410800420bULL },
	{  7, 43, 0x430000000c3ULL },
	{  8, 41, 0x2000050403ULL },
	{  9, 37, 0x1080000043ULL },
	{ 10, 41, 0x10100000203ULL },
	{ 11, 23, 0x400003ULL },
	{ 12, 37, 0x4000403ULL },
	{ 13, 53, 0x10000040800003ULL },
	{ 14, 43, 0x1000000043ULL },
	{ 15, 31, 0x40000003ULL },
	{ 16, 17, 0x3ULL },
	{ 18, 37, 0x1000000003ULL },
	{ 20, 41, 0x10000000003ULL },
	{ 21, 43, 0x40000000003ULL },
	{ 22, 23, 0x3ULL },
	{ 24, 37, 0x4000403ULL },
	{ 26, 53, 0x10000000000003ULL },
	{ 28, 29, 0x3ULL },
	{ 30, 31, 0x3ULL },
	{ 36, 37, 0x3ULL },
	{ 42, 43, 0x3ULL }
};

static int try_power_residue_form(mpz_t base, int exponent, mpz_t residue,
	int sign, mpz_t n, snfs_t* form, int verbose, char* flogname)
{
	int i;
	mpz_t root, base1, common;

	if (mpz_sgn(residue) <= 0)
		return 0;

	mpz_inits(root, base1, common, NULL);
	for (i = 0; i < (int)(sizeof(power_divisors) / sizeof(power_divisors[0])); i++)
	{
		const power_divisor_t* pd = &power_divisors[i];
		unsigned long rem;

		if (pd->d > exponent)
			break;
		if ((exponent % pd->d) != 0)
			continue;

		rem = mpz_fdiv_ui(residue, pd->prime);
		if (((pd->mask >> rem) & 1ULL) == 0)
			continue;
		if (!mpz_root(root, residue, (unsigned long)pd->d))
			continue;

		mpz_pow_ui(base1, base, (unsigned long)(exponent / pd->d));
		mpz_gcd(common, base1, root);
		if (mpz_cmp_ui(common, 1) > 0)
		{
			mpz_divexact(base1, base1, common);
			mpz_divexact(root, root, common);
		}
		if (mpz_cmp_ui(root, 1) <= 0)
			continue;

		// If both terms are squares, this is really a difference/sum of
		// (2d)-th powers.  Expose the larger cyclotomic exponent so the
		// algebraic-factor splitter handles it, rather than handing a
		// non-primitive odd-power form to the Aurifeuillian code.
		{
			int form_exp = pd->d;
			while (mpz_perfect_square_p(base1) && mpz_perfect_square_p(root))
			{
				mpz_sqrt(base1, base1);
				mpz_sqrt(root, root);
				form_exp *= 2;
			}

			form->form_type = SNFS_H_CUNNINGHAM;
			form->coeff1 = 1;
			form->coeff2 = sign;
			form->exp1 = form_exp;
			mpz_set(form->base1, base1);
			mpz_set(form->base2, root);
			mpz_set(form->n, n);

			if (verbose >= 0)
				gmp_printf("nfs: input divides %Zd^%d %c %Zd^%d\n",
					form->base1, form_exp, (sign < 0) ? '-' : '+', root, form_exp);
			{
				char* s1 = mpz_get_str(NULL, 10, form->base1);
				char* s2 = mpz_get_str(NULL, 10, root);
				logprint_oc(flogname, "a", "nfs: input divides %s^%d %c %s^%d\n",
					s1, form_exp, (sign < 0) ? '-' : '+', s2, form_exp);
				free(s1);
				free(s2);
			}
		}

		mpz_clears(root, base1, common, NULL);
		return 1;
	}

	mpz_clears(root, base1, common, NULL);
	return 0;
}

#define CYCLO_N_BOUND 2000
/* The supplied reference cases call detect_cyclo_snfs(..., 1000000). */
#define CYCLO_K_MAX 1000000
#define CYCLO_X_MAX 4294967296.0L
#define CYCLO_TOL 1e-4L

typedef struct
{
	int phi;
	int n;
	int m;
	int sign;
	int scale;
	double shift;
} cyclo_entry_t;

int cyclo_phi(int n)
{
	int p, result = n, value = n;
	for (p = 2; p * p <= value; p++)
	{
		if ((value % p) == 0)
		{
			result = result / p * (p - 1);
			while ((value % p) == 0)
				value /= p;
		}
	}
	if (value > 1)
		result = result / value * (value - 1);
	return result;
}

static int cyclo_mobius(int n)
{
	int p, count = 0, value = n;
	for (p = 2; p * p <= value; p++)
	{
		if ((value % p) == 0)
		{
			value /= p;
			count++;
			if ((value % p) == 0)
				return 0;
			while ((value % p) == 0)
				value /= p;
		}
	}
	if (value > 1)
		count++;
	return (count & 1) ? -1 : 1;
}

static int cyclo_entry_cmp(const void *va, const void *vb)
{
	const cyclo_entry_t *a = (const cyclo_entry_t*)va;
	const cyclo_entry_t *b = (const cyclo_entry_t*)vb;
	if (a->phi != b->phi)
		return (a->phi < b->phi) ? -1 : 1;
	return (a->n < b->n) ? -1 : (a->n > b->n);
}

static int cyclo_kernel_supported(int m)
{
	static const int kernels[] = { 1, 3, 5, 7, 11, 13, 15, 21 };
	int i;
	for (i = 0; i < (int)(sizeof(kernels) / sizeof(kernels[0])); i++)
		if (kernels[i] == m)
			return 1;
	return 0;
}

static int cyclo_build_table(cyclo_entry_t *table, int bound)
{
	int n, count = 0;
	for (n = 2; n <= bound; n++)
	{
		int value = n, m = 1, scale = 1, sign = 1;
		int phi = cyclo_phi(n);
		if (phi < 4)
			continue;
		while ((value % 2) == 0)
		{
			int power = 1;
			sign = -1;
			value /= 2;
			while ((value % 2) == 0)
			{
				value /= 2;
				power *= 2;
			}
			scale *= power;
		}
		{
			int p;
			for (p = 3; p * p <= value; p += 2)
			{
				if ((value % p) == 0)
				{
					int power = 1;
					m *= p;
					value /= p;
					while ((value % p) == 0)
					{
						value /= p;
						power *= p;
					}
					scale *= power;
				}
			}
			if (value > 1)
				m *= value;
		}
		if (m == 1)
			sign = -1;
		if (!cyclo_kernel_supported(m))
			continue;
		table[count].phi = phi;
		table[count].n = n;
		table[count].m = m;
		table[count].sign = sign;
		table[count].scale = scale;
		table[count].shift = (scale == 1) ?
			(double)(sign * cyclo_mobius(m)) / (double)phi : 0.0;
		count++;
	}
	qsort(table, (size_t)count, sizeof(table[0]), cyclo_entry_cmp);
	return count;
}

static void cyclo_smooth_part(mpz_t result, mpz_t n, int bound)
{
	static const unsigned long primes[] = { 2, 3, 5, 7, 11, 13 };
	mpz_t nm1, pk, g;
	int i;
	mpz_inits(nm1, pk, g, NULL);
	mpz_sub_ui(nm1, n, 1);
	mpz_set_ui(result, 1);
	for (i = 0; i < (int)(sizeof(primes) / sizeof(primes[0])); i++)
	{
		unsigned long power = primes[i];
		while (power <= (unsigned long)bound)
			power *= primes[i];
		mpz_set_ui(pk, power);
		mpz_gcd(g, nm1, pk);
		mpz_mul(result, result, g);
	}
	mpz_clears(nm1, pk, g, NULL);
}

static int cyclo_valid_residues(mpz_t n, int index, unsigned long *residues)
{
	int primes[16], num_primes = 0, value = index, p, mask, count = 0;
	unsigned long n_mod = mpz_fdiv_ui(n, (unsigned long)index);
	mpz_t nmod, modulus, inverse;
	int gcd = index, other = (int)n_mod;
	while (other != 0)
	{
		int remainder = gcd % other;
		gcd = other;
		other = remainder;
	}
	if (gcd != 1)
		return 0;
	for (p = 2; p * p <= value; p++)
	{
		if ((value % p) == 0)
		{
			primes[num_primes++] = p;
			do { value /= p; } while ((value % p) == 0);
		}
	}
	if (value > 1)
		primes[num_primes++] = value;
	mpz_inits(nmod, modulus, inverse, NULL);
	for (mask = 0; mask < (1 << num_primes); mask++)
	{
		unsigned long d = 1, residue;
		int i, rem;
		for (i = 0; i < num_primes; i++)
			if (mask & (1 << i))
				d *= (unsigned long)primes[i];
		rem = index / (int)d;
		if (rem == 1)
		{
			residues[count++] = (unsigned long)index;
			continue;
		}
		mpz_set_ui(nmod, n_mod % (unsigned long)rem);
		mpz_set_ui(modulus, (unsigned long)rem);
		if (mpz_invert(inverse, nmod, modulus) == 0)
			continue;
		residue = (d * mpz_get_ui(inverse)) % (unsigned long)index;
		residues[count++] = (residue == 0) ? (unsigned long)index : residue;
	}
	mpz_clears(nmod, modulus, inverse, NULL);
	return count;
}

static long double cyclo_log_mpz(mpz_t value)
{
	signed long exponent;
	double mantissa = mpz_get_d_2exp(&exponent, value);
	return logl((long double)mantissa) + (long double)exponent * logl(2.0L);
}

static void cyclo_eval_kernel(mpz_t result, int m, mpz_t y)
{
	static const int c1[] = { 1, -1 };
	static const int c3[] = { 1, 1, 1 };
	static const int c5[] = { 1, 1, 1, 1, 1 };
	static const int c7[] = { 1, 1, 1, 1, 1, 1, 1 };
	static const int c11[] = { 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1 };
	static const int c13[] = { 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1 };
	static const int c15[] = { 1, -1, 0, 1, -1, 1, 0, -1, 1 };
	static const int c21[] = { 1, -1, 0, 1, -1, 0, 1, 0, -1, 1, 0, -1, 1 };
	const int *coeff = NULL;
	int degree, i;
	switch (m)
	{
	case 1: coeff = c1; degree = 1; break;
	case 3: coeff = c3; degree = 2; break;
	case 5: coeff = c5; degree = 4; break;
	case 7: coeff = c7; degree = 6; break;
	case 11: coeff = c11; degree = 10; break;
	case 13: coeff = c13; degree = 12; break;
	case 15: coeff = c15; degree = 8; break;
	default: coeff = c21; degree = 12; break;
	}
	mpz_set_si(result, coeff[degree]);
	for (i = degree - 1; i >= 0; i--)
	{
		mpz_mul(result, result, y);
		if (coeff[i] > 0)
			mpz_add_ui(result, result, (unsigned long)coeff[i]);
		else if (coeff[i] < 0)
			mpz_sub_ui(result, result, (unsigned long)(-coeff[i]));
	}
}

static mpz_t *cyclo_mpz_array(int length)
{
	mpz_t *array = (mpz_t*)malloc((size_t)length * sizeof(mpz_t));
	int i;
	if (array == NULL)
		return NULL;
	for (i = 0; i < length; i++)
		mpz_init(array[i]);
	return array;
}

static void cyclo_mpz_array_free(mpz_t *array, int length)
{
	int i;
	if (array == NULL)
		return;
	for (i = 0; i < length; i++)
		mpz_clear(array[i]);
	free(array);
}

static int cyclo_make_poly(int n, mpz_t *result)
{
	mpz_t *remainder, *quotient;
	int degree = n, divisor, i, j, ok = 1;
	if (n == 1)
	{
		mpz_set_si(result[0], -1);
		mpz_set_ui(result[1], 1);
		return 1;
	}
	remainder = cyclo_mpz_array(n + 1);
	quotient = cyclo_mpz_array(n + 1);
	if (remainder == NULL || quotient == NULL)
	{
		cyclo_mpz_array_free(remainder, n + 1);
		cyclo_mpz_array_free(quotient, n + 1);
		return 0;
	}
	mpz_set_si(remainder[0], -1);
	mpz_set_ui(remainder[n], 1);
	for (divisor = 1; divisor < n && ok; divisor++)
	{
		mpz_t *factor;
		int factor_degree;
		if ((n % divisor) != 0)
			continue;
		factor_degree = cyclo_phi(divisor);
		factor = cyclo_mpz_array(divisor + 1);
		if (factor == NULL || !cyclo_make_poly(divisor, factor))
		{
			cyclo_mpz_array_free(factor, divisor + 1);
			ok = 0;
			break;
		}
		for (i = 0; i <= n; i++)
			mpz_set_ui(quotient[i], 0);
		for (i = degree; i >= factor_degree; i--)
		{
			int qindex = i - factor_degree;
			mpz_set(quotient[qindex], remainder[i]);
			for (j = 0; j <= factor_degree; j++)
				mpz_submul(remainder[qindex + j], quotient[qindex], factor[j]);
		}
		for (i = 0; i <= n; i++)
			mpz_set(remainder[i], quotient[i]);
		degree -= factor_degree;
		cyclo_mpz_array_free(factor, divisor + 1);
	}
	if (ok)
	{
		for (i = degree + 1; i <= n; i++)
			if (mpz_sgn(remainder[i]) != 0)
				ok = 0;
		for (i = 0; i <= degree && ok; i++)
			mpz_set(result[i], remainder[i]);
	}
	cyclo_mpz_array_free(remainder, n + 1);
	cyclo_mpz_array_free(quotient, n + 1);
	return ok;
}

static int cyclo_build_pair(mpz_t n, const cyclo_entry_t *entry,
	unsigned long x0, int k, snfs_t *form)
{
	int nred = entry->n, scale = 1, degree, half, j, i;
	mpz_t *p, *t, *psi;
	mpz_t z0, z02, inverse, root;
	int valid = 0;
	while ((nred % 4) == 0 && cyclo_phi(nred) > 12)
	{
		nred /= 2;
		scale *= 2;
	}
	degree = cyclo_phi(nred);
	/* Reciprocal substitution halves even-degree cyclotomic polynomials. */
	if (degree > 2 * MAX_POLY_DEGREE || degree <= 0)
		return 0;
	p = cyclo_mpz_array(nred + 1);
	if (p == NULL || !cyclo_make_poly(nred, p))
	{
		cyclo_mpz_array_free(p, nred + 1);
		return 0;
	}
	mpz_inits(z0, z02, inverse, root, NULL);
	mpz_set_ui(z0, x0);
	mpz_pow_ui(z0, z0, (unsigned long)scale);
	if (degree == 1)
	{
		mpz_set(form->c[0], p[0]);
		mpz_set(form->c[1], p[1]);
		form->poly->alg.degree = 1;
		mpz_neg(form->poly->rat.coeff[0], z0);
		mpz_set_ui(form->poly->rat.coeff[1], 1);
		mpz_set(root, z0);
	}
	else
	{
		if ((degree & 1) != 0)
			goto cleanup;
		half = degree / 2;
		t = cyclo_mpz_array((size_t)(half + 1) * (size_t)(half + 1));
		psi = cyclo_mpz_array(half + 1);
		if (t == NULL || psi == NULL)
		{
			cyclo_mpz_array_free(t, (half + 1) * (half + 1));
			cyclo_mpz_array_free(psi, half + 1);
			goto cleanup;
		}
		mpz_set_ui(t[0], 2);
		mpz_set_ui(t[(size_t)(half + 1) + 1], 1);
		for (j = 2; j <= half; j++)
			for (i = 0; i <= j; i++)
			{
				size_t stride = (size_t)(half + 1);
				size_t index = (size_t)j * stride + (size_t)i;
				mpz_t *cur = &t[index];
				if (i > 0)
					mpz_add(*cur, *cur,
						t[(size_t)(j - 1) * stride + (size_t)(i - 1)]);
				mpz_sub(*cur, *cur,
					t[(size_t)(j - 2) * stride + (size_t)i]);
			}
		mpz_set(psi[0], p[half]);
		for (j = 1; j <= half; j++)
			for (i = 0; i <= j; i++)
				mpz_addmul(psi[i], p[half + j],
					t[(size_t)j * (size_t)(half + 1) + (size_t)i]);
		for (i = 0; i <= half; i++)
			mpz_set(form->c[i], psi[i]);
		form->poly->alg.degree = (uint32_t)half;
		mpz_mul(z02, z0, z0);
		mpz_add_ui(z02, z02, 1);
		mpz_neg(form->poly->rat.coeff[0], z02);
		mpz_set(form->poly->rat.coeff[1], z0);
		if (mpz_invert(inverse, z0, n) == 0)
		{
			cyclo_mpz_array_free(t, (half + 1) * (half + 1));
			cyclo_mpz_array_free(psi, half + 1);
			goto cleanup;
		}
		mpz_mul(root, z02, inverse);
		mpz_mod(root, root, n);
		cyclo_mpz_array_free(t, (half + 1) * (half + 1));
		cyclo_mpz_array_free(psi, half + 1);
	}
	form->poly->rat.degree = 1;
	mpz_set(form->poly->m, root);
	form->poly->skew = 1.0;
	form->form_type = SNFS_BRENT;
	form->cyclo_form = 1;
	form->exp1 = entry->n;
	form->coeff1 = k;
	form->coeff2 = 1;
	mpz_set_ui(form->base1, x0);
	mpz_set_ui(form->base2, 1);
	mpz_set(form->n, n);
	/* Keep the original cyclotomic degree here: reciprocal degree halving
	   reduces the polynomial degree, not the special-form difficulty. */
	form->difficulty = (double)(logl((long double)x0) / logl(10.0L) *
		(long double)entry->phi);
	valid = 1;
cleanup:
	mpz_clears(z0, z02, inverse, root, NULL);
	cyclo_mpz_array_free(p, nred + 1);
	return valid;
}

static int find_cyclo_form(mpz_t n, snfs_t *form)
{
	cyclo_entry_t table[CYCLO_N_BOUND];
	mpz_t smooth, y, value, target;
	long double logn, max_log_k, root, rounded;
	int table_size, i, k_limit;
	mpz_inits(smooth, y, value, target, NULL);
	table_size = cyclo_build_table(table, CYCLO_N_BOUND);
	cyclo_smooth_part(smooth, n, CYCLO_N_BOUND);
	logn = cyclo_log_mpz(n);
	max_log_k = (0.42L * logn / logl(10.0L) - 30.0L) / 0.58L;
	if (max_log_k < 0.0L)
		goto no_form;
	if (max_log_k >= 5.0L)
		k_limit = CYCLO_K_MAX;
	else
	{
		k_limit = (int)floorl(powl(10.0L, max_log_k));
		if (k_limit > CYCLO_K_MAX)
			k_limit = CYCLO_K_MAX;
	}
	if (k_limit < 1)
		goto no_form;
	for (i = 0; i < table_size; i++)
	{
		unsigned long residues[256];
		int num_residues, ri;
		cyclo_entry_t *entry = &table[i];
		if (mpz_fdiv_ui(smooth, (unsigned long)entry->n) != 0)
			continue;
		if (logn / (long double)entry->phi > logl(CYCLO_X_MAX))
			continue;
		num_residues = cyclo_valid_residues(n, entry->n, residues);
		for (ri = 0; ri < num_residues; ri++)
		{
			unsigned long kval;
			for (kval = residues[ri]; kval <= (unsigned long)k_limit;
				kval += (unsigned long)entry->n)
			{
				unsigned long x0;
				long double shift = entry->shift;
				root = expl((logn + logl((long double)kval)) /
					(long double)entry->phi) + shift;
				if (root < 1.5L || root > CYCLO_X_MAX)
					continue;
				rounded = floorl(root + 0.5L);
				if (fabsl(root - rounded) >= CYCLO_TOL)
					continue;
				x0 = (unsigned long)rounded;
				if (x0 < 2 || x0 > (unsigned long)CYCLO_X_MAX)
					continue;
				mpz_set_ui(y, x0);
				mpz_pow_ui(y, y, (unsigned long)entry->scale);
				if (entry->sign < 0)
					mpz_neg(y, y);
				cyclo_eval_kernel(value, entry->m, y);
				mpz_mul_ui(target, n, kval);
				if (mpz_cmp(value, target) != 0)
					continue;
				if (!cyclo_build_pair(n, entry, x0, (int)kval, form))
					continue;
				mpz_clears(smooth, y, value, target, NULL);
				return 1;
			}
		}
	}
no_form:
	mpz_clears(smooth, y, value, target, NULL);
	return 0;
}

int cyclo_eval_homogeneous(mpz_t result, int index, mpz_t a, mpz_t b)
{
	mpz_t *coeff;
	mpz_t apow, bpow, term;
	int degree, i, ok = 0;

	degree = cyclo_phi(index);
	coeff = cyclo_mpz_array(index + 1);
	if (coeff == NULL || !cyclo_make_poly(index, coeff))
	{
		cyclo_mpz_array_free(coeff, index + 1);
		return 0;
	}

	mpz_inits(apow, bpow, term, NULL);
	mpz_set_ui(result, 0);
	for (i = 0; i <= degree; i++)
	{
		mpz_pow_ui(apow, a, (unsigned long)i);
		mpz_pow_ui(bpow, b, (unsigned long)(degree - i));
		mpz_mul(term, apow, bpow);
		mpz_mul(term, term, coeff[i]);
		mpz_add(result, result, term);
	}
	ok = 1;
	mpz_clears(apow, bpow, term, NULL);
	cyclo_mpz_array_free(coeff, index + 1);
	return ok;
}

int cyclo_build_homogeneous_pair(mpz_t n, int index, mpz_t a,
	mpz_t b, snfs_t *form)
{
	mpz_t *p, *t, *psi;
	mpz_t ab, a2b2, inverse, root;
	int degree = cyclo_phi(index), half, j, i, ok = 0;
	size_t stride;

	if (degree < 2 || (degree & 1) || degree > 2 * MAX_POLY_DEGREE)
		return 0;
	p = cyclo_mpz_array(index + 1);
	if (p == NULL || !cyclo_make_poly(index, p))
	{
		cyclo_mpz_array_free(p, index + 1);
		return 0;
	}

	half = degree / 2;
	stride = (size_t)half + 1;
	t = cyclo_mpz_array((half + 1) * (half + 1));
	psi = cyclo_mpz_array(half + 1);
	if (t == NULL || psi == NULL)
	{
		cyclo_mpz_array_free(t, (half + 1) * (half + 1));
		cyclo_mpz_array_free(psi, half + 1);
		cyclo_mpz_array_free(p, index + 1);
		return 0;
	}

	mpz_set_ui(t[0], 2);
	mpz_set_ui(t[stride + 1], 1);
	for (j = 2; j <= half; j++)
	{
		for (i = 0; i <= j; i++)
		{
			size_t pos = (size_t)j * stride + (size_t)i;
			if (i > 0)
				mpz_add(t[pos], t[pos],
					t[(size_t)(j - 1) * stride + (size_t)(i - 1)]);
			mpz_sub(t[pos], t[pos],
				t[(size_t)(j - 2) * stride + (size_t)i]);
		}
	}

	mpz_set(psi[0], p[half]);
	for (j = 1; j <= half; j++)
	{
		for (i = 0; i <= j; i++)
			mpz_addmul(psi[i], p[half + j],
				t[(size_t)j * stride + (size_t)i]);
	}
	for (i = 0; i <= half; i++)
		mpz_set(form->c[i], psi[i]);

	mpz_inits(ab, a2b2, inverse, root, NULL);
	mpz_mul(ab, a, b);
	mpz_mul(a2b2, a, a);
	mpz_mul(root, b, b);
	mpz_add(a2b2, a2b2, root);
	if (mpz_invert(inverse, ab, n) == 0)
		goto cleanup;
	mpz_mul(root, a2b2, inverse);
	mpz_mod(root, root, n);

	mpz_set(form->poly->rat.coeff[0], a2b2);
	mpz_neg(form->poly->rat.coeff[0], form->poly->rat.coeff[0]);
	mpz_set(form->poly->rat.coeff[1], ab);
	form->poly->rat.degree = 1;
	form->poly->alg.degree = (uint32_t)half;
	form->poly->skew = 1.0;
	mpz_set(form->poly->m, root);

	form->form_type = SNFS_BRENT;
	form->cyclo_form = 1;
	form->exp1 = index;
	form->exp2 = 0;
	form->coeff1 = 1;
	form->coeff2 = 1;
	mpz_set(form->base1, a);
	mpz_set(form->base2, b);
	mpz_set(form->n, n);
	form->difficulty = (double)degree *
		(double)(fmaxl(cyclo_log_mpz(a), cyclo_log_mpz(b)) / logl(10.0L));
	ok = 1;

cleanup:
	mpz_clears(ab, a2b2, inverse, root, NULL);
	cyclo_mpz_array_free(t, (half + 1) * (half + 1));
	cyclo_mpz_array_free(psi, half + 1);
	cyclo_mpz_array_free(p, index + 1);
	return ok;
}

static int find_brent_form_internal(mpz_t n, snfs_t* form, int verbose,
	char* flogname, int power_search)
{
	int i,j,maxa,maxb,startb;
	mpz_t p, a, b, r, q;
	uint32_t inc = 1<<30;
	int returncode = 0;

	// cunningham numbers take the form a^n +- 1 with with a=2, 3, 5, 6, 7, 10, 11, 12
	// brent numbers take the form a^n +/- 1.  The classic range is 13<=a<=99,
	// but larger bases also occur in cyclotomic quotients, so scan bases up to 1000.
	// generallized cullen/woodall numbers take the form a*b^a +/- 1
	// many oddperfect proof terms take the form a^n-1 for very large a
	// others of interest include k*2^n +/- 1, repunits, mersenne plus 2, etc.
	// All of the above forms (and more) can be represented by the generic form a*b^n +/- c
	// This routine will quickly discover any such generic form less than MAX_SNFS_BITS bits in size.

	maxa = 10000;
	maxb = 100;
    startb = 31;

	mpz_init(p);
	mpz_init(a);
	mpz_init(b);
	mpz_init(r);
	mpz_init(q);

	// gmp_printf("find_brent_form on %Zd, form->n = %Zd\n", n, form->n);

	for (i=2; i<maxa; i++)
	{
		// ignore prime power bases... because e.g. 9^n == 3^(2*n) and thus
		// will have already been tested.
		if ((i==4) || (i==9) || (i==16) || (i==25) || (i==36) || (i==49) ||
			(i==64) || (i==81) || (i==8) || (i==27) || (i==32))
			continue;

		mpz_set_ui(b, (unsigned long)i);
		mpz_pow_ui(p, b, (unsigned long)(startb-1)); // p = i^31

		// limit the exponent so that the number is less than MAX_SNFS_BITS bits
		maxb = (int)(MAX_SNFS_BITS / log((double)i) + 1);

		if (verbose > 3)
			printf("nfs: checking a*b^x +/- c for b = %d and 32 <= x <= %d\n", i, maxb);

		for (j=startb; j<maxb; j++)
		{
			// find any n = a*i^j + c, where a is arbitrary and c < 2^32
			mpz_mul(p, p, b);		// p = i^j
			if (power_search)
			{
				mpz_mod(r, p, n);
				mpz_sub(q, n, r);
				if (mpz_cmp_ui(r, 0) > 0)
				{
					if ((mpz_cmp(r, p) != 0) &&
						try_power_residue_form(b, j, r, -1, n, form, verbose, flogname))
						goto done;
					if ((mpz_cmp(q, n) != 0) &&
						try_power_residue_form(b, j, q, 1, n, form, verbose, flogname))
						goto done;
				}
				continue;
			}
			mpz_add_ui(r, n, inc);	// r = n + 2^30
			mpz_mod(r, r, p);		// r = (n + 2^30) % i^j
			//gmp_printf("base = %d, exp = %d, p = %Zd, r = %Zd, size(r) = %d\n", i, j, p, r, mpz_sizeinbase(r, 2));

			// now, if r is a single limb, then the input has a small coefficient
			if ((mpz_cmp_ui(r, 0) > 0) && (mpz_sizeinbase(r, 2) <= 31))
			{
				// get the second coefficient first
				int sign, c1, c2;
			
				c2 = (int)mpz_get_ui(r);
				if (c2 > inc)
				{
					c2 = (int)((uint32_t)c2 - inc);
					sign = POSITIVE;
				}
				else
				{
					c2 = (int)(inc - (uint32_t)c2);
					sign = NEGATIVE;
				}

				// now get any leading coefficient
				if (sign == POSITIVE)
					mpz_sub_ui(r, n, (unsigned long)c2);	// r = n - c2
				else
					mpz_add_ui(r, n, (unsigned long)c2);	// r = n + c2

				mpz_tdiv_qr(a, r, r, p);
				if (mpz_cmp_ui(r,0) != 0)
					continue;		// didn't divide, something's wrong

				if (mpz_sizeinbase(a,2) >= 31)
					continue;		// leading coefficient too big for an int

				if (c2 == 0)
					continue;		// n = c1 * i^j exactly: not a binomial form

				c1 = (int)mpz_get_ui(a);


				// if the base divides the leading coefficient then we've just detected a 
				// degenerate form
				if (c1 % i == 0)
					continue;
				
				if (c1 > 1)
				{
					if (sign == POSITIVE)
					{
						if (verbose >= 0) printf("nfs: input divides %d*%d^%d + %d\n", c1, i, j, c2);
						logprint_oc(flogname, "a", "nfs: input divides %d*%d^%d + %d\n", c1, i, j, c2);
					}
					else
					{
						if (verbose >= 0) printf("nfs: input divides %d*%d^%d - %d\n", c1, i, j, c2);
						logprint_oc(flogname, "a", "nfs: input divides %d*%d^%d - %d\n", c1, i, j, c2);
					}
				}
				else
				{
					if (sign == POSITIVE)
					{
						if (verbose >= 0) printf("nfs: input divides %d^%d + %d\n", i, j, c2);
						logprint_oc(flogname, "a", "nfs: input divides %d^%d + %d\n", i, j, c2);
					}
					else
					{
						if (verbose >= 0) printf("nfs: input divides %d^%d - %d\n", i, j, c2);
						logprint_oc(flogname, "a", "nfs: input divides %d^%d - %d\n", i, j, c2);
					}
				}

				//printf("c1 = %d, i = %d, j = %d, c2 = %d\n", c1, i, j, c2);

				mpz_set_si(q, c2);
				if (sign == POSITIVE)
					mpz_neg(q, q);
				if (try_homogeneous_binomial_form(b, j, c1, q, n, form))
					goto done;

				// note: an even exponent with a -1 constant term is NOT halved
				// here.  b^(2k) - 1 = (b^k - 1)(b^k + 1) and n may draw factors
				// from either half; remove_algebraic_factors() splits n along
				// its cyclotomic pieces and picks the right (smaller) form.

				form->form_type = SNFS_BRENT;
				form->coeff1 = c1;
				mpz_set_ui(form->base1, (unsigned long)i);
				mpz_set_ui(form->base2, 1);
				form->exp1 = j;
				form->coeff2 = sign ? c2 : -c2;
				mpz_set(form->n, n);

				//printf("form brent: %d, %d, %d, %d, %d\n", c1, form->coeff2, i, 1, j);

				goto done;
			}

			// now find any *divisors* of n = i^j + c, where c < 2^32
			mpz_mod(r, p, n);
			mpz_sub(q, n, r);

			//gmp_printf("r = %Zd, q = %Zd\n", r, q);

			// now, if r is a single limb, then the input has a small coefficient
			if ((mpz_cmp_ui(r, 0) > 0) && ((mpz_sizeinbase(r,2) <= 31) || (mpz_sizeinbase(q,2) <= 31)))
			{
				// get the second coefficient first
				int sign, c1, c2;
				
				// if q is smaller, use it
				if (mpz_cmp(q, r) < 0)
				{
					//printf("n-(i^j) mod n is small: %d\n", mpz_get_ui(q));
					mpz_set(r, q);
					sign = POSITIVE;
				}
				else
					sign = NEGATIVE;

				c2 = (int)mpz_get_ui(r);

				// this method doesn't detect a leading coefficient...
				c1 = 1;

				// if the base divides the leading coefficient then we've just detected a 
				// degenerate form
				if (c1 % i == 0)
					continue;
				
				if (c1 > 1)
				{
					if (sign == POSITIVE)
					{
						if (verbose >= 0) printf("nfs: input divides %d*%d^%d + %d\n", c1, i, j, c2);
						logprint_oc(flogname, "a", "nfs: input divides %d*%d^%d + %d\n", c1, i, j, c2);
					}
					else
					{
						if (verbose >= 0) printf("nfs: input divides %d*%d^%d - %d\n", c1, i, j, c2);
						logprint_oc(flogname, "a", "nfs: input divides %d*%d^%d - %d\n", c1, i, j, c2);
					}
				}
				else
				{
					if (sign == POSITIVE)
					{
						if (verbose >= 0) printf("nfs: input divides %d^%d + %d\n", i, j, c2);
						logprint_oc(flogname, "a", "nfs: input divides %d^%d + %d\n", i, j, c2);
					}
					else
					{
						if (verbose >= 0) printf("nfs: input divides %d^%d - %d\n", i, j, c2);
						logprint_oc(flogname, "a", "nfs: input divides %d^%d - %d\n", i, j, c2);
					}
				}

				mpz_set_ui(q, (unsigned long)c2);
				if (sign == POSITIVE)
					mpz_neg(q, q);
				if (try_homogeneous_binomial_form(b, j, 1, q, n, form))
					goto done;

				// j is the smallest exponent with n | i^j +/- c2, so for
				// c2 == 1 and even j, n does not divide i^(j/2) +/- 1: never
				// halve here (see remove_algebraic_factors for the split).

				form->form_type = SNFS_BRENT;
				form->coeff1 = c1;
				mpz_set_ui(form->base1, (unsigned long)i);
				mpz_set_ui(form->base2, 1);
				form->exp1 = j;
				form->coeff2 = sign ? c2 : -c2;
				mpz_set(form->n, n);

				//printf("form brent: %d, %d, %d, %d, %d\n", c1, form->coeff2, i, 1, j);

				goto done;
			}

		}
	}

	if (power_search)
		goto done;

	// this checks x^n +- p, p small, up to a larger exponent value
	maxb = 1000;
	//gmp_printf("checking input %Zd for forms x^n +- p, p small\n", n);

	if (mpz_cmp_ui(n, 1) <= 0)
	{
		gmp_printf("nfs: input %Zd too small in find_brent_form\n", n);
		exit(1);
	}
		

	for (i = maxb; i>2; i--)
	{
		// now that we've reduced the exponent considerably, check for 
		// large bases by looking at the remaining possible exponents.
        if (verbose > 3)
        {
            printf("nfs: checking x^%d +/- 1\n", i);
        }
		
		// check -1 case:
		mpz_add_ui(a, n, 1);
		mpz_root(b, a, (unsigned long)i);
		mpz_pow_ui(p, b, (unsigned long)i);
		if ((mpz_cmp(p, a) == 0) && (mpz_cmp_ui(b, 1) > 0))
		{
			char s[2048];

			if (verbose >= 0) gmp_printf("nfs: input divides %Zd^%d - 1\n", b, i);
			logprint_oc(flogname, "a", "nfs: input divides %s^%d - 1\n", mpz_get_str(s, 10, b), i);
			form->form_type = SNFS_BRENT;
			form->coeff1 = 1;
			mpz_set(form->base1, b);
			form->exp1 = i;
			mpz_set_ui(form->base2, 1);
			form->coeff2 = -1;
			// an even exponent is handled by remove_algebraic_factors, which
			// splits b^(2n) - 1 = (b^n + 1)(b^n - 1) and picks the right half.
			mpz_set(form->n, n);
			goto done;
		}

		// check +1 case:
		mpz_sub_ui(a, n, 1);
		mpz_root(b, a, (unsigned long)i);
		mpz_pow_ui(p, b, (unsigned long)i);
		if ((mpz_cmp(p, a) == 0) && (mpz_cmp_ui(b, 1) > 0))
		{
			char s[2048];

			if (verbose >= 0) gmp_printf("nfs: input divides %Zd^%d + 1\n", b, i);
			logprint_oc(flogname, "a", "nfs: input divides %s^%d + 1\n", mpz_get_str(s, 10, b), i);
			form->form_type = SNFS_BRENT;
			form->coeff1 = 1;
			mpz_set(form->base1, b);
			form->exp1 = i;
			mpz_set_ui(form->base2, 1);
			form->coeff2 = 1;
			mpz_set(form->n, n);
			goto done;
		}

        // check other "+" cases:
        mpz_root(b, n, (unsigned long)i);      // find b^i
        mpz_pow_ui(p, b, (unsigned long)i);
        mpz_sub(p, n, p);       // and see if n - b^i is "small"

        if ((mpz_cmp_ui(p, 0) > 0) && (mpz_sizeinbase(p, 2) < 31) && (mpz_cmp_ui(b, 1) > 0))
        {
			char* s = NULL; // [2048] ;
			char* s2 = NULL; // [2048] ;
			if (verbose >= 0)
				gmp_printf("nfs: input divides %Zd^%d + %Zd\n", b, i, p);

            logprint_oc(flogname, "a", "nfs: input divides %s^%d + %s\n",
                mpz_get_str(s, 10, b), i, mpz_get_str(s2, 10, p));

			mpz_neg(q, p);
			if (try_homogeneous_binomial_form(b, i, 1, q, n, form))
			{
				free(s);
				free(s2);
				goto done;
			}

            form->form_type = SNFS_BRENT;
            form->coeff1 = 1;
            mpz_set(form->base1, b);
            form->exp1 = i;
            mpz_set_ui(form->base2, 1);
            form->coeff2 = (int)mpz_get_ui(p);
            form->exp2 = 1;
			mpz_set(form->n, n);

			free(s);
			free(s2);
            goto done;
        }

        // check other "-" cases:
        mpz_add_ui(b, b, 1);
        mpz_pow_ui(p, b, (unsigned long)i);
        mpz_sub(p, p, n);       // and see if (b+1)^i - n is "small"

        if ((mpz_cmp_ui(p, 0) > 0) && (mpz_sizeinbase(p, 2) < 31) && (mpz_cmp_ui(b, 1) > 0))
        {
			char* s = NULL; // [2048] ;
			char* s2 = NULL; // [2048] ;
			if (verbose >= 0)
				gmp_printf("nfs: input divides %Zd^%d - %Zd\n", b, i, p);

            logprint_oc(flogname, "a", "nfs: input divides %s^%d - %s\n", 
                mpz_get_str(s, 10, b), i, mpz_get_str(s2, 10, p));
            
			if (try_homogeneous_binomial_form(b, i, 1, p, n, form))
			{
				free(s);
				free(s2);
				goto done;
			}

			form->form_type = SNFS_BRENT;
			form->coeff1 = 1;
			mpz_set(form->base1, b);
			form->exp1 = i;
			mpz_set_ui(form->base2, 1);
			form->coeff2 = -(int)mpz_get_ui(p);
			form->exp2 = 1;
			mpz_set(form->n, n);

			free(s);
			free(s2);
            goto done;
        }

	}

	if (form->form_type == SNFS_NONE && find_cyclo_form(n, form))
	{
		if (verbose >= 0)
			gmp_printf("nfs: input has cyclotomic SNFS form Phi_%d(%Zd)/k, k=%d\n",
				form->exp1, form->base1, form->coeff1);
		logprint_oc(flogname, "a", "nfs: input has cyclotomic SNFS form Phi_%d\n",
			form->exp1);
	}

done:

	mpz_clear(p);
	mpz_clear(a);
	mpz_clear(b);
	mpz_clear(r);
	mpz_clear(q);

	return returncode;
}

int find_brent_form(mpz_t n, snfs_t* form, int verbose, char* flogname)
{
	return find_brent_form_internal(n, form, verbose, flogname, 0);
}

int find_brent_power_form(mpz_t n, snfs_t* form, int verbose, char* flogname)
{
	return find_brent_form_internal(n, form, verbose, flogname, 1);
}

void find_hcunn_form(mpz_t n, snfs_t* form, int verbose, char* flogname)
{
	int i,j,k,maxa,kmax;
	mpz_t pa, pb, a, b, r, g;

	// homogeneous cunninghams take the form a^n +/- b^n, where a,b <= 12 and gcd(a,b) == 1.
	// this routine finds inputs of the hcunninghams form, and considers
	// inputs up to MAX_SNFS_BITS bits in size.
	// once we have the form, we can create a polynomial for it for snfs processing.

	maxa = 51;

	mpz_init(pa);
	mpz_init(pb);
	mpz_init(a);
	mpz_init(g);
	mpz_init(b);
	mpz_init(r);

	for (i=3; i<maxa; i++)
	{
		for (j=2; j<i; j++)
		{
			if (spGCD((uint64_t)i,(uint64_t)j) != 1)
				continue;

			mpz_set_ui(a, (unsigned long)i);
			mpz_pow_ui(pa, a, 19);
			mpz_set_ui(b, (unsigned long)j);
			mpz_pow_ui(pb, b, 19);			

			// limit the exponent so that the number is less than MAX_SNFS_BITS bits
			kmax = (int)(MAX_SNFS_BITS / log((double)i) + 1);
			if (verbose > 3)
				printf("nfs: checking %d^x +/- %d^x for 20 <= x <= %d\n", i, j, kmax);

			for (k=20; k<kmax; k++)
			{
				mpz_mul(pa, pa, a);
				mpz_mul(pb, pb, b);

				mpz_add(g, pa, pb);
				mpz_mod(r, g, n);
				if (mpz_cmp_ui(r, 0) == 0)
				{
					if (verbose >= 0) printf("nfs: input divides %d^%d + %d^%d\n", i, k, j, k);
					logprint_oc(flogname, "a", "nfs: input divides %d^%d + %d^%d\n", i, k, j, k);
					form->form_type = SNFS_H_CUNNINGHAM;
					mpz_set_ui(form->base1, (unsigned long)i);
					mpz_set_ui(form->base2, (unsigned long)j);
					form->exp1 = k;
					form->coeff1 = 1;
					form->coeff2 = 1;
					mpz_set(form->n, n);
					goto done;
				}

				mpz_sub(g, pa, pb);
				mpz_mod(r, g, n);
				if (mpz_cmp_ui(r, 0) == 0)
				{
					if (verbose >= 0) printf("nfs: input divides %d^%d - %d^%d\n", i, k, j, k);
					logprint_oc(flogname, "a", "nfs: input divides %d^%d - %d^%d\n", i, k, j, k);
					form->form_type = SNFS_H_CUNNINGHAM;
					mpz_set_ui(form->base1, (unsigned long)i);
					mpz_set_ui(form->base2, (unsigned long)j);
					form->exp1 = k;
					form->coeff1 = 1;
					form->coeff2 = -1;
					mpz_set(form->n, n);
					goto done;
				}

			}
		}
	}

done:
	mpz_clear(pa);
	mpz_clear(pb);
	mpz_clear(g);
	mpz_clear(a);
	mpz_clear(b);
	mpz_clear(r);
	return;
}

static void brent_update_difficulty(snfs_t* p)
{
	int d;
	double y0, y1, mscale;

	if ((p->form_type != SNFS_H_CUNNINGHAM) || (p->exp1 != 1))
		return;
	d = (int)p->poly->alg.degree;
	if ((d <= 0) || (mpz_sgn(p->c[d]) == 0))
		return;
	y0 = fabs(mpz_get_d(p->poly->rat.coeff[0]));
	y1 = fabs(mpz_get_d(p->poly->rat.coeff[1]));
	mscale = (y0 > y1) ? y0 : y1;
	if (mscale <= 0.0)
		return;
	p->difficulty = (double)d * log10(mscale) +
		log10(fabs(mpz_get_d(p->c[d])));
}

// thanks to Alex Kruppa for his phi program, on which a lot
// of this routine is based.
snfs_t* gen_brent_poly(fact_obj_t *fobj, snfs_t *poly, int* npolys)
{
	int i, me;
	int e = poly->exp1;
	mpz_t b, b2;
	mpz_t n, m, t;
	double d, skew, k;
	int* f = NULL;
	int numf = 0;
	snfs_t *polys = NULL;
	int npoly = 0;
	int apoly = 0;		// slots initialized in polys (multi-poly path only)
	int algebraic = 0, halved = 0;

	mpz_init(n);
	mpz_init(m);
	mpz_init(t);

	mpz_init(b);
	mpz_init(b2);

	mpz_set(b, poly->base1);
	mpz_set(b2, poly->base2);

	if (poly->cyclo_form)
	{
		polys = (snfs_t*)malloc(sizeof(snfs_t));
		if (polys == NULL)
			goto done;
		snfs_init(polys);
		snfs_copy_poly(poly, polys);
		npoly = 1;
		mpz_set(polys->n, fobj->nfs_obj.gmp_n);
		fobj->nfs_obj.pref_degree = (int)polys->poly->alg.degree;
		polys->poly->skew = 1.0;
		snfs_optimize_binomial_poly(fobj, polys);
		brent_update_difficulty(polys);
		check_poly(polys, fobj->VFLAG);
		if (polys->valid)
			approx_norms(polys);
		else
		{
			snfs_clear(polys);
			free(polys);
			polys = NULL;
			npoly = 0;
		}
		goto done;
	}

	if (fobj->VFLAG > 0)
	{
		gmp_printf("gen: building brent poly for exponent %d, bases %Zd, %Zd, coeffs %d, %d\n",
			e, poly->base1, poly->base2, poly->coeff1, poly->coeff2);
	}

	// cunningham numbers take the form a^n +- 1 with with a=2, 3, 5, 6, 7, 10, 11, 12
	// brent numbers take the form a^n +/- 1, where 13<=a<=99 and the product is less than 10^255.
	// generallized cullen/woodall numbers take the form a*b^a +/- 1
	// many oddperfect proof terms take the form a^n-1 for very large a
	// others of interest include k*2^n +/- 1, repunits, mersenne plus 2, etc.
	// All of the above forms (and more) can be represented by the generic form a*b^n +/- c
	// This routine generates polynomials suitable for input into the gnfs lattice sievers from
	// kleinjung/franke and considers simple reductions by algebraic factors where possible.
	// Further, homogeneous cunninghams take the form a^n +/- b^n, where a,b <= 12 and gcd(a,b) == 1.
	// These can be rearranged to resemble the generic form by dividing through by b^n, so that
	// we have (a/b)^n +/- 1.  This requires straightforward modifications to the polynomial 
	// generation

	// look for algebraic factors - we look for several specific but common forms:
	// 21*k, 15*k, 13*k, 11*k, 7*k, 5*k, 3*k
	// if any of these are available we immediately use them, because dividing out an algebraic factor
	// will always be lower difficulty then playing with exponents only, even if the degree
	// is sub-optimal.  The possibility of simple algebraic reduction occurs only when the a,c 
	// coefficients are 1.  
	int is_aurif = 0;

	if (!(poly->form_type == SNFS_DIRECT) &&
		check_aurif(fobj->nfs_obj.gmp_n, poly->base1, poly->base2, poly->exp1, poly->coeff2, fobj->VFLAG))
	{
		polys = (snfs_t*)malloc(sizeof(snfs_t));
		snfs_init(polys);
		npoly = 1;
		snfs_copy_poly(poly, polys);		// copy algebraic form

		mpz_set(polys->n, fobj->nfs_obj.gmp_n);
		is_aurif = generate_aurif(fobj->nfs_obj.gmp_n, polys->base1, polys->base2,
			polys->exp1, polys->coeff2, (int*)&polys->poly->alg.degree, polys->c,
			polys->poly->rat.coeff, &polys->difficulty, &polys->poly->skew, &polys->LM);

		if (!is_aurif)
		{
			printf("gen: unexpectedly failed to generate Aurifeuillian polynomial\n");
			snfs_clear(polys);
			npoly = 0;
			goto done;
		}

		fobj->nfs_obj.pref_degree = (int)polys->poly->alg.degree;
		polys->poly->rat.degree = 1;

		mpz_neg(polys->poly->m, polys->poly->rat.coeff[1]);
		mpz_invert(polys->poly->m, polys->poly->m, fobj->nfs_obj.gmp_n);
		mpz_mul(polys->poly->m, polys->poly->m, polys->poly->rat.coeff[0]);
		mpz_mod(polys->poly->m, polys->poly->m, fobj->nfs_obj.gmp_n);

		snfs_optimize_binomial_poly(fobj, &polys[0]);
		brent_update_difficulty(&polys[0]);
		check_poly(&polys[0], fobj->VFLAG);
		approx_norms(&polys[0]);

		if (fobj->VFLAG > 0) print_snfs(&polys[0], stdout);

		if (!polys->valid)
		{
			snfs_clear(polys);
			npoly = 0;
		}

		goto done;

	}
	else if ((poly->exp1 % 15 == 0) && (poly->coeff1 == 1) && (abs(poly->coeff2) == 1))
	{
		polys = (snfs_t *)malloc(sizeof(snfs_t));
		snfs_init(polys);
		npoly = 1;
		snfs_copy_poly(poly, polys);		// copy algebraic form

		// a^(15k) +/- 1 has an algebraic factor which is an 8th degree symmetric polynomial.
		// check for this case before a^(3k) or a^(5k) since the algbraic reduction is greater.
		// the 8th degree poly can be halved as in the 11*k and 13*k cases, resulting in 
		// the following quartic:
		polys->poly->alg.degree = 4;
		fobj->nfs_obj.pref_degree = 4;
		k = poly->exp1 / 15;		
		mpz_set_ui(polys->c[4], 1);
		mpz_set_si(polys->c[3], poly->coeff2);
		mpz_set_si(polys->c[2], -4);
		mpz_set_si(polys->c[1], -poly->coeff2 * 4);
		mpz_set_ui(polys->c[0], 1);
		mpz_set(m, poly->base1);
		polys->difficulty = log10(mpz_get_d(m)) * 8. * k;
		mpz_pow_ui(polys->poly->m, m, (unsigned long)k);
		polys->poly->skew = 1.;

		algebraic = 1;
		halved = 1;
	}
	else if ((poly->exp1 % 21 == 0) && (poly->coeff1 == 1) && (abs(poly->coeff2) == 1))
	{
		polys = (snfs_t *)malloc(sizeof(snfs_t));
		snfs_init(polys);
		npoly = 1;
		snfs_copy_poly(poly, polys);		// copy algebraic form

		// a^(21k) +/- 1 has an algebraic factor which is a 12th degree symmetric polynomial.
		// check for this case before a^(3k) or a^(7k) since the algbraic reduction is greater.
		// the 12th degree poly can be halved as in the 11*k and 13*k cases, resulting in 
		// the following sextic:
		polys->poly->alg.degree = 6;
		fobj->nfs_obj.pref_degree = 6;
		k = poly->exp1 / 21;
		mpz_set_ui(polys->c[6], 1);
		mpz_set_si(polys->c[5], poly->coeff2);
		mpz_set_si(polys->c[4], -6);
		mpz_set_si(polys->c[3], -poly->coeff2 * 6);
		mpz_set_ui(polys->c[2], 8);
		mpz_set_si(polys->c[1], poly->coeff2 * 8);
		mpz_set_ui(polys->c[0], 1);
		mpz_set(m, poly->base1);
		polys->difficulty = log10(mpz_get_d(m)) * 12. * k;
		mpz_pow_ui(polys->poly->m, m, (unsigned long)k);
		polys->poly->skew = 1.;
		
		algebraic = 1;
		halved = 1;
	}
    else if ((poly->exp1 % 3 == 0) && (poly->coeff1 == 1) && (abs(poly->coeff2) == 1))
    {
        // todo:
        // one case that looks to see if exponent is divisible by 3.
        // then handle conversion to a quartic or sextic depending on input difficulty.
        double d4;
        double d6;
        int degree;

        mpz_set(m, poly->base1);

        if (poly->exp1 % 6 == 0)
        {
            k = (poly->exp1 / 6);
            d4 = log10(mpz_get_d(m)) * 4. * k;
        }
        else
        {
            k = (poly->exp1 - 3) / 6;
            d4 = log10(mpz_get_d(m)) * (4. * k + 2);
        }

        if (poly->exp1 % 9 == 0)
        {
            k = (poly->exp1 / 9);
            d6 = log10(mpz_get_d(m)) * 6. * k;
        }
        else if (poly->exp1 % 9 == 3)
        {
            k = (poly->exp1 - 3) / 9;
            d6 = log10(mpz_get_d(m)) * (6. * k + 2);
        }
        else
        {
            k = (poly->exp1 + 3) / 9;
            d6 = log10(mpz_get_d(m)) * (6. * k);
        }

        poly->poly->rat.degree = 1;
        if (d4 < 160)
        {
            poly->poly->alg.degree = 4;
            fobj->nfs_obj.pref_degree = 4;
            degree = 4;
        }
        else
        {
            poly->poly->alg.degree = 6;
            fobj->nfs_obj.pref_degree = 6;
            degree = 6;
        }

		if (fobj->VFLAG > 0)
		{
			printf("nfs: degree 4 difficulty = %1.2f, degree 6 difficulty = %1.2f\n", d4, d6);
			printf("nfs: choosing degree %d\n", degree);
		}

        if ((poly->exp1 % 6 == 0) && (poly->coeff1 == 1) && (abs(poly->coeff2) == 1) && (degree == 4))
        {
            polys = (snfs_t *)malloc(sizeof(snfs_t));
            snfs_init(polys);
            npoly = 1;
            snfs_copy_poly(poly, polys);		// copy algebraic form

            // a^(3k) +/- 1, k even, is divisible by (a^k +/- 1) giving a quadratic in a^k.
            // the quadratic can be converted into a quartic...
            // see: http://www.mersennewiki.org/index.php/SNFS_Polynomial_Selection
            // todo: look into making degree 6 based on difficulty
            k = poly->exp1 / 6;
            mpz_set_ui(polys->c[4], 1);
            mpz_set_si(polys->c[2], -poly->coeff2);
            mpz_set_ui(polys->c[0], 1);
            mpz_set(m, poly->base1);
            polys->difficulty = log10(mpz_get_d(m)) * 4. * k;
            mpz_pow_ui(polys->poly->m, m, (unsigned long)k);
            polys->poly->skew = 1.;
        }
        else if ((poly->exp1 % 6 == 3) && (poly->coeff1 == 1) && (abs(poly->coeff2) == 1) && (degree == 4))
        {
            polys = (snfs_t *)malloc(sizeof(snfs_t));
            snfs_init(polys);
            npoly = 1;
            snfs_copy_poly(poly, polys);		// copy algebraic form

            // a^(3k) +/- 1, k odd, is divisible by (a^k +/- 1) giving a quadratic in a^k.
            // the quadratic can be converted into a quartic...
            // see: http://www.mersennewiki.org/index.php/SNFS_Polynomial_Selection
            // todo: look into making degree 6 based on difficulty
            k = (poly->exp1 - 3) / 6;
            mpz_mul(polys->c[4], poly->base1, poly->base1);
            mpz_set_si(polys->c[2], -poly->coeff2);
            mpz_mul(polys->c[2], polys->c[2], poly->base1);
            mpz_mul(polys->c[2], polys->c[2], poly->base2);
            mpz_mul(polys->c[0], poly->base2, poly->base2);

            mpz_set(m, poly->base1);
            polys->poly->skew = pow(mpz_get_d(poly->base1) / mpz_get_d(poly->base2), -0.5);
            polys->difficulty = log10(mpz_get_d(m)) * (4. * k + 2);
            mpz_pow_ui(polys->poly->m, m, (unsigned long)k);
        }
        else if ((poly->exp1 % 9 == 0) && (poly->coeff1 == 1) && (abs(poly->coeff2) == 1) && (degree == 6))
        {            
            polys = (snfs_t *)malloc(sizeof(snfs_t));
            snfs_init(polys);
            npoly = 1;
            snfs_copy_poly(poly, polys);		// copy algebraic form

            // a^(3k) +/- 1, k odd, is divisible by (a^k +/- 1) giving a quadratic in a^k.
            // the quadratic can be converted into a sextic...
            // see: http://www.mersennewiki.org/index.php/SNFS_Polynomial_Selection            
            k = (poly->exp1 / 9);

            mpz_set_ui(polys->c[6], 1);
            mpz_set_si(polys->c[3], -poly->coeff2);
            mpz_set_ui(polys->c[0], 1);

            polys->poly->skew = 1.;
            polys->difficulty = log10(mpz_get_d(m)) * 6. * k;
            mpz_pow_ui(polys->poly->m, m, (unsigned long)k);

        }
        else if ((poly->exp1 % 9 == 3) && (poly->coeff1 == 1) && (abs(poly->coeff2) == 1) && (degree == 6))
        {
            polys = (snfs_t *)malloc(sizeof(snfs_t));
            snfs_init(polys);
            npoly = 1;
            snfs_copy_poly(poly, polys);		// copy algebraic form

            // a^(3k) +/- 1, k odd, is divisible by (a^k +/- 1) giving a quadratic in a^k.
            // the quadratic can be converted into a sextic in q with k = 3q + 1.
            // (this brings in factors of base2 in hcunn forms).
            k = (poly->exp1 - 3) / 9;

            mpz_set(polys->c[6], poly->base1);
            mpz_mul(polys->c[6], polys->c[6], poly->base1);
            mpz_set_si(polys->c[3], -poly->coeff2);
            mpz_mul(polys->c[3], polys->c[3], poly->base1);
            mpz_mul(polys->c[3], polys->c[3], poly->base2);
            mpz_mul(polys->c[0], poly->base2, poly->base2);

            polys->poly->skew = pow(mpz_get_d(poly->base1) / mpz_get_d(poly->base2), -1. / 3.);
            polys->difficulty = log10(mpz_get_d(m)) * (6. * k + 2);
            mpz_pow_ui(polys->poly->m, m, (unsigned long)k);
        }
        else if ((poly->exp1 % 9 == 6) && (poly->coeff1 == 1) && (abs(poly->coeff2) == 1) && (degree == 6))
        {
            polys = (snfs_t *)malloc(sizeof(snfs_t));
            snfs_init(polys);
            npoly = 1;
            snfs_copy_poly(poly, polys);		// copy algebraic form

            // a^(3k) +/- 1, k odd, is divisible by (a^k +/- 1) giving a quadratic in a^k.
            // the quadratic can be converted into a sextic in q with k = 3q - 1.
            // (this brings in factors of base2 in hcunn forms).
            k = (poly->exp1 + 3) / 9;

            mpz_mul(polys->c[6], poly->base2, poly->base2);
            mpz_set_si(polys->c[3], -poly->coeff2);
            mpz_mul(polys->c[3], polys->c[3], poly->base1);
            mpz_mul(polys->c[3], polys->c[3], poly->base2);
            mpz_mul(polys->c[0], poly->base1, poly->base1);

            //polys->poly->skew = pow(mpz_get_d(poly->base1) / mpz_get_d(poly->base2), 1./3.);
            polys->poly->skew = pow(mpz_get_d(poly->base1), 1. / 3.);
            polys->difficulty = log10(mpz_get_d(m)) * (6. * k);
            mpz_pow_ui(polys->poly->m, m, (unsigned long)k);
        }

        algebraic = 1;

    }
    else if ((poly->exp1 % 35 == 0) && (poly->coeff1 == 1) && (abs(poly->coeff2) == 1))
    {
        // a^(35k) +/- 1 is divisible by (a^k +/- 1) giving 
        // either a quartic or sextic in a^k.  Choose which one based on difficulty.
        double d4;
        double d6;
        double ratio;
        int degree;

        mpz_set(m, poly->base1);
        k = poly->exp1 / 5;
        d4 = log10(mpz_get_d(m)) * 4. * k;

        k = poly->exp1 / 7;
        d6 = log10(mpz_get_d(m)) * 6. * k;

        // compare and choose one or the other based on difficulty.
        // if d4 is over ~160 then d6 may be the way to go unless d6
        // is much larger.  The ratio d6/d4 that is acceptable probably
        // grows with increasing d4, because degree 4 becomes more and
        // more undesirable with increasing size.  For now use this ad-hoc
        // table:
        ratio = d6 / d4;

		if (fobj->VFLAG > 0)
			printf("gen: d4 difficulty = %1.4f, d6 difficult = %1.4f, ratio = %1.4f\n", d4, d6, ratio);

        if (d4 > 220)
        {
            if (ratio < 1.2)
            {
				if (fobj->VFLAG > 0) printf("gen: d4 cutoff = 1.2: choosing degree 6\n");
                degree = 6;
            }
            else
            {
				if (fobj->VFLAG > 0) printf("gen: d4 cutoff = 1.2: choosing degree 4\n");
                degree = 4;
            }
        }
        else if (d4 > 200)
        {
            if (ratio < 1.15)
            {
				if (fobj->VFLAG > 0) printf("gen: d4 cutoff = 1.15: choosing degree 6\n");
                degree = 6;
            }
            else
            {
				if (fobj->VFLAG > 0) printf("gen: d4 cutoff = 1.15: choosing degree 4\n");
                degree = 4;
            }
        }
        else if (d4 > 180)
        {
            if (ratio < 1.1)
            {
				if (fobj->VFLAG > 0) printf("gen: d4 cutoff = 1.1: choosing degree 6\n");
                degree = 6;
            }
            else
            {
				if (fobj->VFLAG > 0) printf("gen: d4 cutoff = 1.1: choosing degree 4\n");
                degree = 4;
            }
        }
        else if (d4 > 160)
        {
            if (ratio < 1.05)
            {
				if (fobj->VFLAG > 0) printf("gen: d4 cutoff = 1.05: choosing degree 6\n");
                degree = 6;
            }
            else
            {
				if (fobj->VFLAG > 0) printf("gen: d4 cutoff = 1.05: choosing degree 4\n");
                degree = 4;
            }
        }
        else
        {
            degree = 4;
        }

        if (degree == 4)
        {
            polys = (snfs_t *)malloc(sizeof(snfs_t));
            snfs_init(polys);
            npoly = 1;
            snfs_copy_poly(poly, polys);		// copy algebraic form

            // a^(5k) +/- 1 is divisible by (a^k +/- 1) giving a quartic in a^k
            polys->poly->alg.degree = 4;
            fobj->nfs_obj.pref_degree = 4;
            k = poly->exp1 / 5;
            mpz_set_ui(polys->c[4], 1);
            mpz_set_si(polys->c[3], -poly->coeff2);
            mpz_set_ui(polys->c[2], 1);
            mpz_set_si(polys->c[1], -poly->coeff2);
            mpz_set_ui(polys->c[0], 1);
            mpz_set(m, poly->base1);
            polys->difficulty = log10(mpz_get_d(m)) * 4. * k;
            mpz_pow_ui(polys->poly->m, m, (unsigned long)k);
            polys->poly->skew = 1.;

            algebraic = 1;
        }
        else
        {
            polys = (snfs_t *)malloc(sizeof(snfs_t));
            snfs_init(polys);
            npoly = 1;
            snfs_copy_poly(poly, polys);		// copy algebraic form

            // a^(7k) +/- 1 is divisible by (a^k +/- 1) giving a sextic in a^k
            polys->poly->alg.degree = 6;
            fobj->nfs_obj.pref_degree = 6;
            k = poly->exp1 / 7;
            mpz_set_ui(polys->c[6], 1);
            mpz_set_si(polys->c[5], -poly->coeff2);
            mpz_set_ui(polys->c[4], 1);
            mpz_set_si(polys->c[3], -poly->coeff2);
            mpz_set_ui(polys->c[2], 1);
            mpz_set_si(polys->c[1], -poly->coeff2);
            mpz_set_ui(polys->c[0], 1);
            mpz_set(m, poly->base1);
            polys->difficulty = log10(mpz_get_d(m)) * 6. * k;
            mpz_pow_ui(polys->poly->m, m, (unsigned long)k);
            polys->poly->skew = 1.;

            algebraic = 1;
        }

    }
	else if ((poly->exp1 % 5 == 0) && (poly->coeff1 == 1) && (abs(poly->coeff2) == 1))
	{
		polys = (snfs_t *)malloc(sizeof(snfs_t));
		snfs_init(polys);
		npoly = 1;
		snfs_copy_poly(poly, polys);		// copy algebraic form

		// a^(5k) +/- 1 is divisible by (a^k +/- 1) giving a quartic in a^k
		polys->poly->alg.degree = 4;
		fobj->nfs_obj.pref_degree = 4;
		k = poly->exp1 / 5;
		mpz_set_ui(polys->c[4], 1);
		mpz_set_si(polys->c[3], -poly->coeff2);
		mpz_set_ui(polys->c[2], 1);
		mpz_set_si(polys->c[1], -poly->coeff2);
		mpz_set_ui(polys->c[0], 1);
		mpz_set(m, poly->base1);
		polys->difficulty = log10(mpz_get_d(m)) * 4. * k;
		mpz_pow_ui(polys->poly->m, m, (unsigned long)k);
		polys->poly->skew = 1.;		

		algebraic = 1;
	}
	else if ((poly->exp1 % 7 == 0) && (poly->coeff1 == 1) && (abs(poly->coeff2) == 1) && 
        (mpz_sizeinbase(fobj->nfs_obj.gmp_n, 10) > 90))
	{
		polys = (snfs_t *)malloc(sizeof(snfs_t));
		snfs_init(polys);
		npoly = 1;
		snfs_copy_poly(poly, polys);		// copy algebraic form

		// a^(7k) +/- 1 is divisible by (a^k +/- 1) giving a sextic in a^k
		polys->poly->alg.degree = 6;
		fobj->nfs_obj.pref_degree = 6;
		k = poly->exp1 / 7;
		mpz_set_ui(polys->c[6], 1);
		mpz_set_si(polys->c[5], -poly->coeff2);
		mpz_set_ui(polys->c[4], 1);
		mpz_set_si(polys->c[3], -poly->coeff2);
		mpz_set_ui(polys->c[2], 1);
		mpz_set_si(polys->c[1], -poly->coeff2);
		mpz_set_ui(polys->c[0], 1);
		mpz_set(m, poly->base1);
		polys->difficulty = log10(mpz_get_d(m)) * 6. * k;
		mpz_pow_ui(polys->poly->m, m, (unsigned long)k);
		polys->poly->skew = 1.;		

		algebraic = 1;
	}
	else if ((poly->exp1 % 11 == 0) && (poly->coeff1 == 1) && (abs(poly->coeff2) == 1))
	{
		polys = (snfs_t *)malloc(sizeof(snfs_t));
		snfs_init(polys);
		npoly = 1;
		snfs_copy_poly(poly, polys);		// copy algebraic form

		// a^(11k) +/- 1 is divisible by (a^k +/- 1) giving a poly in a^k of degree 10.
		// but the poly is symmetric and can be halved to degree 5... 
		// see https://www.rieselprime.de/ziki/SNFS_polynomial_selection
		polys->poly->alg.degree = 5;
		fobj->nfs_obj.pref_degree = 5;
		k = poly->exp1 / 11;
		mpz_set_ui(polys->c[5], 1);
		mpz_set_si(polys->c[4], -poly->coeff2*1);
		mpz_set_si(polys->c[3], -4);
		mpz_set_si(polys->c[2], poly->coeff2*3);
		mpz_set_ui(polys->c[1], 3);
		mpz_set_si(polys->c[0], -poly->coeff2);
		mpz_set(m, poly->base1);
		polys->difficulty = log10(mpz_get_d(m)) * 10. * k;
		mpz_pow_ui(polys->poly->m, m, (unsigned long)k);
		polys->poly->skew = 1.; // is this right? c[0]/c[6] != 1	
				
		algebraic = 1;
		halved = 1;
	}
	else if ((poly->exp1 % 13 == 0) && (poly->coeff1 == 1) && (abs(poly->coeff2) == 1))
	{
		polys = (snfs_t *)malloc(sizeof(snfs_t));
		snfs_init(polys);
		npoly = 1;
		snfs_copy_poly(poly, polys);		// copy algebraic form

		// a^(13k) +/- 1 is divisible by (a^k +/- 1) giving a poly in a^k of degree 12.
		// but the poly is symmetric and can be halved to degree 6... 
		// see http://www.mersennewiki.org/index.php/SNFS_Polynomial_Selection
		polys->poly->alg.degree = 6;
		fobj->nfs_obj.pref_degree = 6;
		k = poly->exp1 / 13;
		mpz_set_ui(polys->c[6], 1);
		mpz_set_si(polys->c[5], -poly->coeff2);
		mpz_set_si(polys->c[4], -5);
		mpz_set_si(polys->c[3], poly->coeff2*4);
		mpz_set_ui(polys->c[2], 6);
		mpz_set_si(polys->c[1], -poly->coeff2*3);
		mpz_set_si(polys->c[0], -1);
		mpz_set(m, poly->base1);
		polys->difficulty = log10(mpz_get_d(m)) * 12. * k;
		mpz_pow_ui(polys->poly->m, m, (unsigned long)k);
		polys->poly->skew = 1.;	
		
		algebraic = 1;
		halved = 1;
	}
	else if (poly->form_type == SNFS_DIRECT)
	{
		// the poly form directly gives a poly.
		int deg = 0;
		double d_in;

		mpz_set(m, poly->base1);
		mpz_pow_ui(m, m, (unsigned long)poly->exp1);

		for (i = 6; i >= 0; i--)
		{
			if ((mpz_cmp_ui(poly->c[i], 0) > 0) && (deg == 0))
			{
				deg = i;
			}
			mpz_set(poly->poly->alg.coeff[i], poly->c[i]);
		}
		d_in = mpz_get_d(m);
		d_in = log10(d_in) * (double)deg;

		// leading coefficient contributes to the difficulty
		d_in += log10(mpz_get_d(poly->c[deg]));

		// compute skew
		skew = pow(fabs(mpz_get_d(poly->c[0])) / mpz_get_d(poly->c[deg]), 1. / (double)deg);

		//printf("gen: DIRECT POLY degree is %d\n", deg);
		//printf("gen: DIRECT POLY skew is %lf\n", skew);
		//printf("gen: DIRECT POLY difficulty is %lf\n", d);

		poly->difficulty = d_in;
		mpz_set(poly->poly->m, m);
		poly->poly->skew = skew;
		poly->poly->alg.degree = (uint32_t)deg;

		mpz_set_si(poly->poly->rat.coeff[1], -1);
		mpz_set(poly->poly->rat.coeff[0], m);

		algebraic = 0;

		polys = (snfs_t*)malloc(sizeof(snfs_t));
		snfs_init(polys);
		npoly = 1;
		snfs_copy_poly(poly, polys);		// copy algebraic form

		if (fobj->VFLAG > 1)
		{
			printf("gen: ========================================================\n"
				"gen: considering the following polynomials:\n"
				"gen: ========================================================\n\n");
		}
		logprint_oc(fobj->nfs_obj.logfile, "a", "gen: considering the following polynomials:\n");

		snfs_optimize_binomial_poly(fobj, &polys[0]);
		brent_update_difficulty(&polys[0]);
		check_poly(&polys[0], fobj->VFLAG);
		approx_norms(&polys[0]);

		if (polys[0].valid)
		{
			if (fobj->VFLAG > 1) print_snfs(&polys[0], stdout);
		}

	}
	else 
	{
		mpz_t c0, cd, tmp;			

		// No algebraic factor - play with powers and composite bases
		int start_deg, stop_deg;

		mpz_init(c0);
		mpz_init(cd);
		mpz_init(tmp);

		mpz_set(m, b);
		if (!mpz_probab_prime_p(m, 10))
		{
			size_t fcap = (size_t)mpz_sizeinbase(b, 2) + 2;
			f = (int*)malloc(fcap * sizeof(int));
			if (f == NULL)
			{
				printf("out of memory\n");
				exit(-1);
			}
			numf = tdiv_mpz(b, f, fobj->primes, fobj->num_p);
			//gmp_printf("gen: composite base %Zd has %d factors\n", b, numf);
		}

		// initialize candidate polynomials now that we know how many we'll need.
		// each factor of the base generates two, plus 2 for
		// the whole base raised and lowered, for each degree (5 degrees 4 - 8 considered)
        if (numf > 1)
        {
            apoly = (numf * 2 + 2) * 5;
        }
        else
        {
            apoly = 2 * 5;
        }

		polys = (snfs_t *)malloc((size_t)apoly * sizeof(snfs_t));
        for (i = 0; i < apoly; i++)
        {
            snfs_init(&polys[i]);
        }

		if (fobj->VFLAG > 1)
		{
			printf( "gen: ========================================================\n"
				"gen: considering the following polynomials:\n"
				"gen: ========================================================\n\n");
		}
		logprint_oc(fobj->nfs_obj.logfile, "a", "gen: considering the following polynomials:\n");
		
		npoly = 0;
		// be a little smarter about what degrees we consider... 
		me = (e-e % 5) / 5;
		//mpz_set_si(m, b);
		mpz_set(m, b);
		mpz_pow_ui(m, m, (unsigned long)me);
		d = mpz_get_d(m);
		d = log10(d) * 5.;
		if (d < 120)
		{
			fobj->nfs_obj.pref_degree = 4;
			fobj->nfs_obj.alt_degree = 5;
			start_deg = 4; 
			stop_deg = 5;
		}
		else if (d < 170)
		{
			fobj->nfs_obj.pref_degree = 5;
			fobj->nfs_obj.alt_degree = 4;
			start_deg = 4; 
			stop_deg = 5;
		}
		else if (d < 220)
		{
			fobj->nfs_obj.pref_degree = 5;
			fobj->nfs_obj.alt_degree = 6;
			start_deg = 5; 
			stop_deg = 6;
		}
		else
		{
			fobj->nfs_obj.pref_degree = 6;
			fobj->nfs_obj.alt_degree = 5;
			start_deg = 5;
			stop_deg = 6;
		}

		start_deg = 4;
		stop_deg = 8;

		fflush(stdout);

		for (i=start_deg; i<=stop_deg; i++)
		{			
			if (e % i == 0)
			{
				// the degree divides the exponent - resulting polynomial is straightforward
				me = e / i;
				mpz_set(m, b);		// signed?
				mpz_pow_ui(m, m, (unsigned long)me);
				d = mpz_get_d(m);
				d = log10(d) * (double)i;
				snfs_copy_poly(poly, &polys[npoly]);		// copy algebraic form
				polys[npoly].difficulty = d;
				polys[npoly].poly->skew = 1.0;
				mpz_set_si(polys[npoly].c[i], poly->coeff1);
				mpz_set_si(polys[npoly].c[0], poly->coeff2);
				polys[npoly].poly->alg.degree = (uint32_t)i;
				if (poly->form_type == SNFS_H_CUNNINGHAM)
				{
					mpz_set(polys[npoly].poly->rat.coeff[1], b2);
					mpz_pow_ui(polys[npoly].poly->rat.coeff[1], 
						   polys[npoly].poly->rat.coeff[1], (unsigned long)me);
					mpz_set(polys[npoly].poly->rat.coeff[0], m);
					mpz_set(polys[npoly].poly->m, m);
					mpz_invert(n, polys[npoly].poly->rat.coeff[1], polys[npoly].n);
					mpz_mul(polys[npoly].poly->m, polys[npoly].poly->m, n);
					mpz_mod(polys[npoly].poly->m, polys[npoly].poly->m, polys[npoly].n);

					mpz_gcd(n, polys[npoly].poly->rat.coeff[0], polys[npoly].poly->rat.coeff[1]);
					mpz_tdiv_q(polys[npoly].poly->rat.coeff[0], polys[npoly].poly->rat.coeff[0], n);
					mpz_tdiv_q(polys[npoly].poly->rat.coeff[1], polys[npoly].poly->rat.coeff[1], n);

					mpz_neg(polys[npoly].poly->rat.coeff[1], polys[npoly].poly->rat.coeff[1]);					
				}
				else
				{
					mpz_set_si(polys[npoly].poly->rat.coeff[1], -1);
					mpz_set(polys[npoly].poly->rat.coeff[0], m);
					mpz_set(polys[npoly].poly->m, m);
				}

				mpz_gcd(tmp, polys[npoly].c[i], polys[npoly].c[0]);
				mpz_tdiv_q(polys[npoly].c[i], polys[npoly].c[i], tmp);
				mpz_tdiv_q(polys[npoly].c[0], polys[npoly].c[0], tmp);
				
				snfs_optimize_binomial_poly(fobj, &polys[npoly]);
				brent_update_difficulty(&polys[npoly]);
				check_poly(&polys[npoly], fobj->VFLAG);
				approx_norms(&polys[npoly]);
				
				if (polys[npoly].valid)
				{				
					if (fobj->VFLAG > 1) print_snfs(&polys[npoly], stdout);
					npoly++;
				}
				else
				{	// being explicit
					snfs_clear(&polys[npoly]);
					snfs_init(&polys[npoly]);
				}
			}
			else
			{
				// degree does not divide the exponent, try increasing the exponent
				int inc = (i - e % i);
				me = (e+inc) / i;
				mpz_set(m, b);		// signed?
				mpz_pow_ui(m, m, (unsigned long)me);
				d = mpz_get_d(m);
				d = log10(d) * (double)i;

				// cd = (int64)pow((double)b2, inc) * (int64)poly->coeff1;
				mpz_set_si(cd, poly->coeff1);
				mpz_pow_ui(tmp, b2, (unsigned long)inc);
				mpz_mul(cd, cd, tmp);
				 
				// c0 = (int64)pow((double)b,inc) * (int64)poly->coeff2;
				mpz_set_si(c0, poly->coeff2);
				mpz_pow_ui(tmp, b, (unsigned long)inc);
				mpz_mul(c0, c0, tmp);

                // leading coefficient contributes to the difficulty
                d += log10(mpz_get_d(cd));

				skew = pow(fabs(mpz_get_d(c0)) / mpz_get_d(cd), 1./(double)i);
				snfs_copy_poly(poly, &polys[npoly]);		// copy algebraic form
				polys[npoly].difficulty = d;
				polys[npoly].poly->skew = skew;
				mpz_set(polys[npoly].c[i], cd);
				mpz_set(polys[npoly].c[0], c0);
				polys[npoly].poly->alg.degree = (uint32_t)i;
				if (poly->form_type == SNFS_H_CUNNINGHAM)
				{
					mpz_set(polys[npoly].poly->rat.coeff[1], b2);		// signed?
					mpz_pow_ui(polys[npoly].poly->rat.coeff[1], 
						   polys[npoly].poly->rat.coeff[1], (unsigned long)me);
					mpz_set(polys[npoly].poly->rat.coeff[0], m);
					mpz_set(polys[npoly].poly->m, m);
					mpz_invert(n, polys[npoly].poly->rat.coeff[1], polys[npoly].n);
					mpz_mul(polys[npoly].poly->m, polys[npoly].poly->m, n);
					mpz_mod(polys[npoly].poly->m, polys[npoly].poly->m, polys[npoly].n);

					mpz_gcd(n, polys[npoly].poly->rat.coeff[0], polys[npoly].poly->rat.coeff[1]);
					mpz_tdiv_q(polys[npoly].poly->rat.coeff[0], polys[npoly].poly->rat.coeff[0], n);
					mpz_tdiv_q(polys[npoly].poly->rat.coeff[1], polys[npoly].poly->rat.coeff[1], n);

					mpz_neg(polys[npoly].poly->rat.coeff[1], polys[npoly].poly->rat.coeff[1]);					
				}
				else
				{
					mpz_set_si(polys[npoly].poly->rat.coeff[1], -1);
					mpz_set(polys[npoly].poly->rat.coeff[0], m);
					mpz_set(polys[npoly].poly->m, m);
				}
		
				mpz_gcd(tmp, polys[npoly].c[i], polys[npoly].c[0]);
				mpz_tdiv_q(polys[npoly].c[i], polys[npoly].c[i], tmp);
				mpz_tdiv_q(polys[npoly].c[0], polys[npoly].c[0], tmp);

				//printf("increasing exponent:\n");
				//gmp_printf("cd: %Zd\nc0: %Zd\n", cd, c0);
				//gmp_printf("b1: %Zd\nb2: %Zd\nm: %Zd\n", b, b2, m);
				//printf("exp: %d\nmul: %d\nd  : %lf\n", e, i, d);
				//printf("coeff1: %d\ncoeff2: %d\n", poly->coeff1, poly->coeff2);

				snfs_optimize_binomial_poly(fobj, &polys[npoly]);
				brent_update_difficulty(&polys[npoly]);
				check_poly(&polys[npoly], fobj->VFLAG);
				approx_norms(&polys[npoly]);
				
				if (polys[npoly].valid)
				{					
					if (fobj->VFLAG > 1) print_snfs(&polys[npoly], stdout);
					npoly++;
				}
				else
				{
					//snfs_clear(&polys[npoly]);
					//snfs_init(&polys[npoly]);
				}

				// and decreasing the exponent
				inc = e % i;
				me = (e-inc) / i;
				mpz_set(m, b);		// signed?
				mpz_pow_ui(m, m, (unsigned long)me);
				d = mpz_get_d(m);

                // thanks to jyb for finding that the leading coefficient was
                // double-counted in this case.
                // https://www.mersenneforum.org/showpost.php?p=571720&postcount=1
                d = log10(d) * (double)i; // +log10(pow(mpz_get_d(b), inc));

				mpz_set_si(cd, poly->coeff1);
				mpz_pow_ui(tmp, b, (unsigned long)inc);
				mpz_mul(cd, cd, tmp);
				
				mpz_set_si(c0, poly->coeff2);
				mpz_pow_ui(tmp, b2, (unsigned long)inc);
				mpz_mul(c0, c0, tmp);
				
				//skew = pow((double)abs((int)c0)/(double)cd, 1./(double)i);
				skew = pow(fabs(mpz_get_d(c0)) / mpz_get_d(cd), 1./(double)i);

				//printf("decreasing exponent:\n");
                //gmp_printf("cd: %Zd\nc0: %Zd\n", cd, c0);
                //gmp_printf("b1: %Zd\nb2: %Zd\nm: %Zd\n", b, b2, m);
                //printf("exp: %d\nmul: %d\nd  : %lf\n", e, i, d);
                //printf("coeff1: %d\ncoeff2: %d\n", poly->coeff1, poly->coeff2);

				// leading coefficient contributes to the difficulty
				d += log10(mpz_get_d(cd));
                //printf("skew: %lf\n", skew);
                //printf("diff: %lf\n", d);

				snfs_copy_poly(poly, &polys[npoly]);		// copy algebraic form
				polys[npoly].difficulty = d;
				polys[npoly].poly->skew = skew;
				mpz_set(polys[npoly].c[i], cd);
				mpz_set(polys[npoly].c[0], c0);
				polys[npoly].poly->alg.degree = (uint32_t)i;
				if (poly->form_type == SNFS_H_CUNNINGHAM)
				{
					mpz_set(polys[npoly].poly->rat.coeff[1], b2);		// signed?
					mpz_pow_ui(polys[npoly].poly->rat.coeff[1],
						   polys[npoly].poly->rat.coeff[1], (unsigned long)me);
					mpz_set(polys[npoly].poly->rat.coeff[0], m);
					mpz_set(polys[npoly].poly->m, m);
					mpz_invert(n, polys[npoly].poly->rat.coeff[1], polys[npoly].n);
					mpz_mul(polys[npoly].poly->m, polys[npoly].poly->m, n);
					mpz_mod(polys[npoly].poly->m, polys[npoly].poly->m, polys[npoly].n);

					mpz_gcd(n, polys[npoly].poly->rat.coeff[0], polys[npoly].poly->rat.coeff[1]);
					mpz_tdiv_q(polys[npoly].poly->rat.coeff[0], polys[npoly].poly->rat.coeff[0], n);
					mpz_tdiv_q(polys[npoly].poly->rat.coeff[1], polys[npoly].poly->rat.coeff[1], n);

					mpz_neg(polys[npoly].poly->rat.coeff[1], polys[npoly].poly->rat.coeff[1]);
				}
				else
				{
					mpz_set_si(polys[npoly].poly->rat.coeff[1], -1);
					mpz_set(polys[npoly].poly->rat.coeff[0], m);
					mpz_set(polys[npoly].poly->m, m);
				}

				// todo: if we remove a factor in common, m needs to be altered
				mpz_gcd(tmp, polys[npoly].c[i], polys[npoly].c[0]);
				mpz_tdiv_q(polys[npoly].c[i], polys[npoly].c[i], tmp);
				mpz_tdiv_q(polys[npoly].c[0], polys[npoly].c[0], tmp);
				
				snfs_optimize_binomial_poly(fobj, &polys[npoly]);
				brent_update_difficulty(&polys[npoly]);
				check_poly(&polys[npoly], fobj->VFLAG);
				approx_norms(&polys[npoly]);
				
				if (polys[npoly].valid)
				{					
					if (fobj->VFLAG > 1) print_snfs(&polys[npoly], stdout);
					npoly++;
				}
				else
				{
					//snfs_clear(&polys[npoly]);
					//snfs_init(&polys[npoly]);
				}

				// and playing with composite bases
				if (numf > 1)
				{
					int j;

					// multiply by powers of each factor individually to get that 
					// factor to a multiple of degree
					for (j=0; j<numf; j++)
					{
						int k_in, i1, i2;

						// unique factor
						if (j > 0)
							if (f[j] == f[j-1])
								continue;

						// move it up
						i1 = (i - e % i);
						
						//c0 = (int64)pow((double)f[j], i1) * (int64)poly->coeff2;
						mpz_set_si(c0, poly->coeff2);
						mpz_set_si(tmp, f[j]);
						mpz_pow_ui(tmp, tmp, (unsigned long)i1);
						mpz_mul(c0, c0, tmp);

						// since we moved the current factor up, move the other factors down
						// otherwise this would be the same as moving the whole composite base up.
						// also move the second term up...
						
						//cd = (int64)pow((double)b2, i1) * (int64)poly->coeff1;
						mpz_set_si(cd, poly->coeff1);
						mpz_pow_ui(tmp, b2, (unsigned long)i1);
						mpz_mul(cd, cd, tmp);


						mpz_set_ui(t, 1);
						i2 = e % i;
						for (k_in=0; k_in<numf; k_in++)
						{
							if (k_in == j) continue;
							//cd *= (int64)pow((double)f[k], i2);
							mpz_set_si(tmp, f[k_in]);
							mpz_pow_ui(tmp, tmp, (unsigned long)i2);
							mpz_mul(cd, cd, tmp);

							mpz_mul_ui(t, t, (unsigned long)f[k_in]);
						}
						// m is now a mix of powers of factors of b.
						// here is the contribution of the factor we increased
						me = (e+i1) / i;
						mpz_set_si(m, f[j]);
						mpz_pow_ui(m, m, (unsigned long)me);
						// here is the contribution of the factors we decreased
						me = (e-i2) / i;
						mpz_set(n, t);
						mpz_pow_ui(n, n, (unsigned long)me);
						// combine them and compute the base difficulty
						mpz_mul(m, m, n);
						d = mpz_get_d(m);
						d = log10(d) * (double)i;
						// the power we moved up appears in the constant term and the powers we moved 
						// down appear as a coefficient to the high order term and thus contribute
						// to the difficulty.
						d += log10(mpz_get_d(cd));
						skew = pow(fabs(mpz_get_d(c0))/mpz_get_d(cd), 1./(double)i);
						snfs_copy_poly(poly, &polys[npoly]);		// copy algebraic form
						polys[npoly].difficulty = d;
						polys[npoly].poly->skew = skew;
						mpz_set(polys[npoly].c[i], cd);
						mpz_set(polys[npoly].c[0], c0);
						polys[npoly].poly->alg.degree = (uint32_t)i;
						if (poly->form_type == SNFS_H_CUNNINGHAM)
						{
							mpz_set(polys[npoly].poly->rat.coeff[1], b2);		// signed?
							mpz_pow_ui(polys[npoly].poly->rat.coeff[1],
								   polys[npoly].poly->rat.coeff[1], (unsigned long)((e+i1) / i));
							mpz_set(polys[npoly].poly->rat.coeff[0], m);
							mpz_set(polys[npoly].poly->m, m);
							mpz_invert(n, polys[npoly].poly->rat.coeff[1], polys[npoly].n);
							mpz_mul(polys[npoly].poly->m, polys[npoly].poly->m, n);
							mpz_mod(polys[npoly].poly->m, polys[npoly].poly->m, polys[npoly].n);

							mpz_gcd(n, polys[npoly].poly->rat.coeff[0], polys[npoly].poly->rat.coeff[1]);
							mpz_tdiv_q(polys[npoly].poly->rat.coeff[0], polys[npoly].poly->rat.coeff[0], n);
							mpz_tdiv_q(polys[npoly].poly->rat.coeff[1], polys[npoly].poly->rat.coeff[1], n);

							mpz_neg(polys[npoly].poly->rat.coeff[1], polys[npoly].poly->rat.coeff[1]);							
						}
						else
						{
							mpz_set_si(polys[npoly].poly->rat.coeff[1], -1);
							mpz_set(polys[npoly].poly->rat.coeff[0], m);
							mpz_set(polys[npoly].poly->m, m);
						}

						mpz_gcd(tmp, polys[npoly].c[i], polys[npoly].c[0]);
						mpz_tdiv_q(polys[npoly].c[i], polys[npoly].c[i], tmp);
						mpz_tdiv_q(polys[npoly].c[0], polys[npoly].c[0], tmp);

						snfs_optimize_binomial_poly(fobj, &polys[npoly]);
						brent_update_difficulty(&polys[npoly]);
				check_poly(&polys[npoly], fobj->VFLAG);
						approx_norms(&polys[npoly]);
						
						if (polys[npoly].valid)
						{							
							if (fobj->VFLAG > 1) print_snfs(&polys[npoly], stdout);
							npoly++;
						}
						else
						{
							//snfs_clear(&polys[npoly]);
							//snfs_init(&polys[npoly]);
						}

						// move it down
						i1 = e % i;
						
						//cd = (int64)pow((double)f[j], i1) * (int64)poly->coeff1;
						mpz_set_si(cd, poly->coeff1);
						mpz_set_si(tmp, f[j]);
						mpz_pow_ui(tmp, tmp, (unsigned long)i1);
						mpz_mul(cd, cd, tmp);

						// since we moved the current factor down, move the other factors up
						// otherwise this would be the same as moving the whole composite base down.
						// also move the second term down...
						
						//c0 = (int64)pow((double)b2, i1) * (int64)poly->coeff2;
						mpz_set_si(c0, poly->coeff2);
						mpz_pow_ui(tmp, b2, (unsigned long)i1);
						mpz_mul(c0, c0, tmp);

						mpz_set_ui(t, 1);
						i2 = (i - e % i);
						for (k_in = 0; k_in < numf; k_in++)
						{
							if (k_in == j) continue;
							//c0 *= (int64)pow((double)f[k], i2);
							mpz_set_si(tmp, f[k_in]);
							mpz_pow_ui(tmp, tmp, (unsigned long)i2);
							mpz_mul(c0, c0, tmp);

							mpz_mul_ui(t, t, (unsigned long)f[k_in]);
						}
						// m is now a mix of powers of factors of b.
						// here is the contribution of the factor we decreased
						me = (e-i1) / i;
						mpz_set_si(m, f[j]);
						mpz_pow_ui(m, m, (unsigned long)me);
						// here is the contribution of the factors we increased
						me = (e+i2) / i;
						mpz_set(n, t);
						mpz_pow_ui(n, n, (unsigned long)me);
						// combine them and compute the base difficulty
						mpz_mul(m, m, n);
						d = mpz_get_d(m);
						d = log10(d) * (double)i;
						// the power we moved up appears in the constant term and the powers we moved 
						// down appear as a coefficient to the high order term and thus contribute
						// to the difficulty.
						d += log10(mpz_get_d(cd));
						skew = pow(fabs(mpz_get_d(c0))/mpz_get_d(cd), 1./(double)i);
						snfs_copy_poly(poly, &polys[npoly]);		// copy algebraic form
						polys[npoly].difficulty = d;
						polys[npoly].poly->skew = skew;
						mpz_set(polys[npoly].c[i], cd);
						mpz_set(polys[npoly].c[0], c0);
						polys[npoly].poly->alg.degree = (uint32_t)i;
						if (poly->form_type == SNFS_H_CUNNINGHAM)
						{
							mpz_set(polys[npoly].poly->rat.coeff[1], b2);		// signed?
							mpz_pow_ui(polys[npoly].poly->rat.coeff[1],
								   polys[npoly].poly->rat.coeff[1], (unsigned long)((e-i1) / i));
							mpz_set(polys[npoly].poly->rat.coeff[0], m);
							mpz_set(polys[npoly].poly->m, m);
							mpz_invert(n, polys[npoly].poly->rat.coeff[1], polys[npoly].n);
							mpz_mul(polys[npoly].poly->m, polys[npoly].poly->m, n);
							mpz_mod(polys[npoly].poly->m, polys[npoly].poly->m, polys[npoly].n);

							mpz_gcd(n, polys[npoly].poly->rat.coeff[0], polys[npoly].poly->rat.coeff[1]);
							mpz_tdiv_q(polys[npoly].poly->rat.coeff[0], polys[npoly].poly->rat.coeff[0], n);
							mpz_tdiv_q(polys[npoly].poly->rat.coeff[1], polys[npoly].poly->rat.coeff[1], n);

							mpz_neg(polys[npoly].poly->rat.coeff[1], polys[npoly].poly->rat.coeff[1]);
						}
						else
						{
							mpz_set_si(polys[npoly].poly->rat.coeff[1], -1);
							mpz_set(polys[npoly].poly->rat.coeff[0], m);
							mpz_set(polys[npoly].poly->m, m);
						}

						mpz_gcd(tmp, polys[npoly].c[i], polys[npoly].c[0]);
						mpz_tdiv_q(polys[npoly].c[i], polys[npoly].c[i], tmp);
						mpz_tdiv_q(polys[npoly].c[0], polys[npoly].c[0], tmp);

						snfs_optimize_binomial_poly(fobj, &polys[npoly]);
						brent_update_difficulty(&polys[npoly]);
				check_poly(&polys[npoly], fobj->VFLAG);
						approx_norms(&polys[npoly]);
						
						if (polys[npoly].valid)
						{							
							if (fobj->VFLAG > 1) print_snfs(&polys[npoly], stdout);
							npoly++;
						}
						else
						{
							//snfs_clear(&polys[npoly]);
							//snfs_init(&polys[npoly]);
						}
					} // loop over factors of base
				} // composite base?
			} // degree divides exponent?
		} // for each degree

		mpz_clear(c0);
		mpz_clear(cd);
		mpz_clear(tmp);
	} // check for algebraic factors

	if (algebraic)
	{
		if (halved)
		{
			if (poly->form_type == SNFS_H_CUNNINGHAM)
			{
				// multiplying through by b = a^k gives g(x) = bx - (b^2 + 1).  but
				// for homogeneous polys a = a1/a2 so we have g(x) = (a1/a2)^k * x - ((a1^2/a2^2)^k + 1) = 0
				// multiplying through by a2^(2k) gives:
				// g(x) = (a1*a2)^k*x - (a1^(2k) + a2^(2k)) with m = (a1/a2)^k + (a2/a1)^k
				mpz_set(polys->poly->rat.coeff[1], b2);		// signed?
				mpz_mul(polys->poly->rat.coeff[1], polys->poly->rat.coeff[1], b);
				mpz_pow_ui(polys->poly->rat.coeff[1], polys->poly->rat.coeff[1], (unsigned long)k);
				mpz_mul(polys->poly->rat.coeff[0], polys->poly->m, polys->poly->m);		// a1^(2k)
				mpz_set(n, poly->base2);
				mpz_pow_ui(n, n, (unsigned long)(2*k));
				mpz_add(polys->poly->rat.coeff[0], polys->poly->rat.coeff[0], n);
				mpz_sqrt(n, n);
				mpz_set(t, n);													// a2^k
				mpz_invert(n, n, poly->n);										// a2^-k
				mpz_mul(n, polys->poly->m, n);									// 
				mpz_mod(n, n, poly->n);											// (a1/a2)^k
				mpz_invert(polys->poly->m, polys->poly->m, poly->n);			// a1^-k
				mpz_mul(polys->poly->m, polys->poly->m, t);						// 
				mpz_mod(polys->poly->m, polys->poly->m, poly->n);				// (a2/a1)^k
				mpz_add(polys->poly->m, polys->poly->m, n);						//
				mpz_mod(polys->poly->m, polys->poly->m, poly->n);				// (a1/a2)^k + (a2/a1)^k
				mpz_neg(polys->poly->rat.coeff[1], polys->poly->rat.coeff[1]);
			}
			else
			{
				// for halved degree polynomials, Y1 becomes -x^k and Y0 becomes x^(2k) + 1
				// such that y1*x + y0 evaluated at M = x^k + x^-k is 0.
				mpz_neg(polys->poly->rat.coeff[1], polys->poly->m);
				mpz_mul(polys->poly->rat.coeff[0], polys->poly->m, polys->poly->m);
				mpz_add_ui(polys->poly->rat.coeff[0], polys->poly->rat.coeff[0], 1);
				mpz_invert(m, polys->poly->m, polys->n);
				mpz_add(polys->poly->m, polys->poly->m, m);
			}
		}
		else
		{
			if (poly->form_type == SNFS_H_CUNNINGHAM)
			{
				mpz_set(polys->poly->rat.coeff[1], b2);		// signed?
				mpz_pow_ui(polys->poly->rat.coeff[1], polys->poly->rat.coeff[1], (unsigned long)k);
				mpz_set(polys->poly->rat.coeff[0], polys->poly->m);
				mpz_invert(n, polys->poly->rat.coeff[1], poly->n);
				mpz_mul(polys->poly->m, polys->poly->m, n);
				mpz_mod(polys->poly->m, polys->poly->m, poly->n);
				mpz_neg(polys->poly->rat.coeff[1], polys->poly->rat.coeff[1]);
			}
			else
			{
				// Y1 = -1, Y0 = m such that y1*m + y0 = 0
				mpz_set(polys->poly->rat.coeff[0], polys->poly->m);
				mpz_set_si(polys->poly->rat.coeff[1], -1);
			}			
		}
		snfs_optimize_binomial_poly(fobj, polys);
		brent_update_difficulty(polys);
		check_poly(polys, fobj->VFLAG);
		approx_norms(polys);

        if (!polys->valid)
        {
            snfs_clear(polys);
            npoly = 0;
        }
	}


done:
	// the caller clears the npoly valid polys; clear the unused slots
	for (i = npoly; i < apoly; i++)
	{
		snfs_clear(&polys[i]);
	}

	free(f);
	mpz_clear(m);
	mpz_clear(n);
	mpz_clear(t);
	mpz_clear(b);
	mpz_clear(b2);
	*npolys = npoly;
	return polys;
}
