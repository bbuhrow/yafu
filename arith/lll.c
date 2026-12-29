#include "lll.h"

#include <stdint.h>
#include <stdlib.h>

static void clear_q_array(mpq_t* values, size_t count)
{
	size_t i;
	for (i = 0; i < count; i++)
		mpq_clear(values[i]);
	free(values);
}

static mpq_t* init_q_array(size_t count)
{
	mpq_t* values;
	size_t i;

	if (count > SIZE_MAX / sizeof(mpq_t))
		return NULL;
	values = (mpq_t*)malloc(count * sizeof(mpq_t));
	if (values == NULL)
		return NULL;
	for (i = 0; i < count; i++)
		mpq_init(values[i]);
	return values;
}

static int gram_schmidt(mpz_t* basis, size_t rows, size_t cols,
	mpq_t* orthogonal, mpq_t* mu, mpq_t* norms)
{
	mpq_t dot, term;
	size_t i, j, c;

	mpq_inits(dot, term, NULL);
	for (i = 0; i < rows; i++)
	{
		for (c = 0; c < cols; c++)
			mpq_set_z(orthogonal[i * cols + c], basis[i * cols + c]);

		for (j = 0; j < i; j++)
		{
			mpq_set_ui(dot, 0, 1);
			for (c = 0; c < cols; c++)
			{
				mpq_set_z(term, basis[i * cols + c]);
				mpq_mul(term, term, orthogonal[j * cols + c]);
				mpq_add(dot, dot, term);
			}
			if (mpq_sgn(norms[j]) == 0)
			{
				mpq_clears(dot, term, NULL);
				return -1;
			}
			mpq_div(mu[i * rows + j], dot, norms[j]);
			for (c = 0; c < cols; c++)
			{
				mpq_mul(term, mu[i * rows + j],
					orthogonal[j * cols + c]);
				mpq_sub(orthogonal[i * cols + c],
					orthogonal[i * cols + c], term);
			}
		}

		mpq_set_ui(norms[i], 0, 1);
		for (c = 0; c < cols; c++)
		{
			mpq_mul(term, orthogonal[i * cols + c],
				orthogonal[i * cols + c]);
			mpq_add(norms[i], norms[i], term);
		}
		if (mpq_sgn(norms[i]) == 0)
		{
			mpq_clears(dot, term, NULL);
			return -1;
		}
	}
	mpq_clears(dot, term, NULL);
	return 0;
}

static void nearest_integer(mpz_t result, mpq_t value)
{
	mpz_t remainder, twice_remainder;
	mpz_init(remainder);
	mpz_init(twice_remainder);

	mpz_fdiv_qr(result, remainder, mpq_numref(value), mpq_denref(value));
	mpz_mul_2exp(twice_remainder, remainder, 1);
	if (mpz_cmp(twice_remainder, mpq_denref(value)) >= 0)
		mpz_add_ui(result, result, 1);

	mpz_clear(remainder);
	mpz_clear(twice_remainder);
}

static void swap_rows(mpz_t* basis, size_t cols, size_t first, size_t second)
{
	size_t c;
	for (c = 0; c < cols; c++)
		mpz_swap(basis[first * cols + c], basis[second * cols + c]);
}

int mpz_lll_reduce(mpz_t* basis, size_t rows, size_t cols)
{
	mpq_t* orthogonal = NULL;
	mpq_t* mu = NULL;
	mpq_t* norms = NULL;
	mpq_t delta, mu_squared, bound, term, r, old_norm, old_next_norm;
	mpq_t new_norm, old_mu_prev, old_mu_next, new_mu_prev, new_mu_next;
	mpz_t q;
	size_t i, j, c, k;
	int result = -1;

	if (basis == NULL || rows == 0 || cols == 0 || rows > cols ||
		rows > SIZE_MAX / cols || rows * cols > SIZE_MAX / sizeof(mpq_t) ||
		rows > SIZE_MAX / rows || rows * rows > SIZE_MAX / sizeof(mpq_t))
		return -1;

	orthogonal = init_q_array(rows * cols);
	mu = init_q_array(rows * rows);
	norms = init_q_array(rows);
	if (orthogonal == NULL || mu == NULL || norms == NULL)
		goto cleanup;

	mpq_init(delta);
	mpq_init(mu_squared);
	mpq_init(bound);
	mpq_init(term);
	mpq_init(r);
	mpq_init(old_norm);
	mpq_init(old_next_norm);
	mpq_init(new_norm);
	mpq_init(old_mu_prev);
	mpq_init(old_mu_next);
	mpq_init(new_mu_prev);
	mpq_init(new_mu_next);
	mpz_init(q);
	mpq_set_ui(delta, 99, 100);

	if (gram_schmidt(basis, rows, cols, orthogonal, mu, norms) != 0)
		goto clear_temporaries;

	k = 1;
	while (k < rows)
	{
		for (j = k; j-- > 0;)
		{
			nearest_integer(q, mu[k * rows + j]);
			if (mpz_sgn(q) == 0)
				continue;

			for (c = 0; c < cols; c++)
				mpz_submul(basis[k * cols + c], q,
					basis[j * cols + c]);
			for (i = 0; i < j; i++)
			{
				mpq_set_z(term, q);
				mpq_mul(term, term, mu[j * rows + i]);
				mpq_sub(mu[k * rows + i], mu[k * rows + i], term);
			}
			mpq_set_z(term, q);
			mpq_sub(mu[k * rows + j], mu[k * rows + j], term);
		}

		mpq_mul(mu_squared, mu[k * rows + k - 1],
			mu[k * rows + k - 1]);
		mpq_sub(bound, delta, mu_squared);
		mpq_mul(bound, bound, norms[k - 1]);
		if (mpq_cmp(norms[k], bound) >= 0)
		{
			k++;
		}
		else
		{
			mpq_set(r, mu[k * rows + k - 1]);
			mpq_set(old_norm, norms[k - 1]);
			mpq_set(old_next_norm, norms[k]);
			mpq_mul(new_norm, r, r);
			mpq_mul(new_norm, new_norm, old_norm);
			mpq_add(new_norm, new_norm, old_next_norm);

			swap_rows(basis, cols, k, k - 1);
			for (i = 0; i + 1 < k; i++)
				mpq_swap(mu[k * rows + i], mu[(k - 1) * rows + i]);

			mpq_mul(term, r, old_norm);
			mpq_div(mu[k * rows + k - 1], term, new_norm);
			for (i = k + 1; i < rows; i++)
			{
				mpq_set(old_mu_prev, mu[i * rows + k - 1]);
				mpq_set(old_mu_next, mu[i * rows + k]);

				mpq_mul(new_mu_prev, old_mu_next, old_next_norm);
				mpq_mul(term, r, old_mu_prev);
				mpq_mul(term, term, old_norm);
				mpq_add(new_mu_prev, new_mu_prev, term);
				mpq_div(new_mu_prev, new_mu_prev, new_norm);

				mpq_mul(new_mu_next, r, old_mu_next);
				mpq_sub(new_mu_next, old_mu_prev, new_mu_next);
				mpq_set(mu[i * rows + k - 1], new_mu_prev);
				mpq_set(mu[i * rows + k], new_mu_next);
			}

			mpq_set(norms[k - 1], new_norm);
			mpq_mul(norms[k], old_norm, old_next_norm);
			mpq_div(norms[k], norms[k], new_norm);
			if (k > 1)
				k--;
		}
	}
	result = 0;

clear_temporaries:
	mpz_clear(q);
	mpq_clears(delta, mu_squared, bound, term, r, old_norm, old_next_norm,
		new_norm, old_mu_prev, old_mu_next, new_mu_prev, new_mu_next, NULL);
cleanup:
	if (orthogonal != NULL)
		clear_q_array(orthogonal, rows * cols);
	if (mu != NULL)
		clear_q_array(mu, rows * rows);
	if (norms != NULL)
		clear_q_array(norms, rows);
	return result;
}
