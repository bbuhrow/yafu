#ifndef YAFU_LLL_H
#define YAFU_LLL_H

#include <stddef.h>
#include <gmp.h>

/* Reduce a full-rank row basis in place with the exact delta = 99/100 LLL
   algorithm. Returns 0 on success and -1 for invalid dimensions,
   allocation failure, or a rank-deficient input basis. */
int mpz_lll_reduce(mpz_t* basis, size_t rows, size_t cols);

#endif
