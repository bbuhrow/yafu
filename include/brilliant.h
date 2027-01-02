/*
 * brilliant.h -- search for k-brilliant numbers (products of k primes that
 * all have the same number of decimal digits; see
 * https://www.alpertron.com.ar/BRILLIANT3.HTM).
 *
 * For a D-digit target the factor size is forced: d = ceil(D/k), since a
 * product of k d-digit primes has between k(d-1)+1 and kd digits.  Any
 * factor of the wrong size ends the test of a candidate immediately, so
 * most candidates cost a sieve lookup, a PRP test or a little ECM.
 *
 * Pipeline per window of candidates:
 *   1. sieve the window by primes < B = min(sieve_bound, 10^(d-1))
 *   2. drop PRPs (is_mpz_prp)
 *   3. composite pieces that must hold >= 3 primes: ecm_loop() ramped through
 *      t-levels up to t_d, finishing with ecm_final x t_d, in batches so the
 *      first factor found ends the batch
 *   4. composite pieces that must hold exactly 2 primes: short ECM pretest,
 *      then SIQS (or NFS above siqs_max digits)
 *   pieces below small_digits are handed to factor() outright.
 */
#ifndef BRILLIANT_H
#define BRILLIANT_H

#include <stdint.h>
#include "gmp.h"
#include "factor.h"

typedef struct
{
    int k;                      // number of prime factors (>= 2)
    int D;                      // digits of the target
    int mode;                   // 0: minimal (search up from 10^(D-1)), 1: maximal (down from 10^D-1)
    mpz_t start;                // starting candidate; 0 = default for the mode

    uint32_t sieve_bound;       // B, capped at 10^(d-1)-1           (default 1e7)
    uint32_t window;            // candidates per sieve window        (default 1e5)
    double ecm_final;           // effort at t_d, multiples of t_d    (default 2.0)
    double ecm_mult;            // scale all ECM curve counts         (default 1.0)
    uint32_t ecm_batch;         // curves per ecm_loop() call         (default 64)
    double pretest;             // ECM pretest depth before SIQS/NFS on 2-prime pieces,
                                // as a fraction of the piece's digits (default 0.31)
    int siqs_max;               // NFS above this many digits         (default 100)
    int small_digits;           // pieces below this go to factor()   (default 40)
    int on_fail;                // ECM found nothing in a >=3-prime piece:
                                // 0 = log as unresolved and move on, 1 = factor() it
    int count;                  // stop after finding this many       (default 1)
    uint64_t max_candidates;    // stop after testing this many sieve survivors (0 = no limit)
    int report_seconds;         // progress line interval             (default 60)
    const char* found_file;     // appended with each result          ("brilliant_found.txt")
    const char* unresolved_file;// appended with unresolved candidates ("brilliant_unresolved.txt")
} brilliant_params_t;

typedef enum
{
    BRILL_FOUND = 0,            // N is k-brilliant; factors returned
    BRILL_REJECT = 1,           // N is not k-brilliant
    BRILL_UNRESOLVED = 2        // ECM found no factor of a >=3-prime piece (on_fail = 0)
} brill_result_e;

void brilliant_default_params(brilliant_params_t* p);
void brilliant_clear_params(brilliant_params_t* p);

// Test one number: is N a product of k primes of exactly d digits each?
// factors (k entries, initialized by the caller) receives the primes when
// BRILL_FOUND is returned.  why (optional, >= 128 chars) gets the reason for
// a reject.  Uses fobj for the factoring work; fobj's B1/B2/curves/VFLAG/LOGFLAG
// are restored on return.
brill_result_e brilliant_test(fact_obj_t* fobj, brilliant_params_t* p,
    mpz_t N, int d, mpz_t* factors, char* why);

// Run the search described by p.  Returns the number of k-brilliant numbers
// found; the last one found is left in result (0 if none).
int brilliant_search(fact_obj_t* fobj, brilliant_params_t* p, mpz_t result);

#endif
