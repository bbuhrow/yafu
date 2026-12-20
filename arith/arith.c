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
www.boo.net/~jasonp, Scott Contini's mpqs implementation, Tom St. 
Denis Tom's Fast Math library, and Jeff Hurchalla's Binary GCD.  Many
thanks to their kind donation of code to the public domain.
       				   --bbuhrow@gmail.com 11/24/09
----------------------------------------------------------------------*/

#include "arith.h"
#include "yd_mers.h"
#include "ytools.h"
#include "common.h"
#include <math.h>
#include "mpz_aprcl.h"



uint64_t mpz_get_64(mpz_t src)
{
	return mpz_get_u64(src);
}

void mpz_set_64(mpz_t dest, uint64_t src)
{
    // 64-bit-safe on LLP64 (MinGW + GMP), see arith/limb/gmp_u64.h
    mpz_set_u64(dest, src);
}

int gmp_base10(mpz_t x)
{
    mpz_t t;	//temp
    int g;		//guess: either correct or +1

    mpz_init(t);
    g = (int)mpz_sizeinbase(x, 10);
    mpz_set_ui(t, 10);
    mpz_pow_ui(t, t, (unsigned long)(g - 1));
    g = g - (mpz_cmp(t, x) > 0 ? 1 : 0);
    mpz_clear(t);
    return g;
}

// borrowed from jasonp... 
double zlog(mpz_t x) {

    uint32_t i = (uint32_t)mpz_size(x);

    switch (i) {

    case 0:
        return 0;
    case 1:
        return log((double)((uint32_t)mpz_get_ui(x)));
    case 2:

        return log((double)(mpz_getlimbn(x, 0)) +
            18446744073709551616.0 * (double)mpz_getlimbn(x, 1));

    default:

        return 64 * (i - 3) * LN2 +
            log((double)(mpz_getlimbn(x, i - 3)) + 18446744073709551616.0 * (
            ((double)mpz_getlimbn(x, i - 2) + 18446744073709551616.0 *
                (double)mpz_getlimbn(x, i - 1))));

    }
}
/* The single-word (sp*) helpers, modular exponentiation / inverse / sqrt,
   jacobi, the scalar gcds and the 128-bit divide that used to be defined
   here now live in arith/limb/limb1.c and limb2.c. */

int is_mpz_prp(mpz_t n, int num_witnesses)
{
    int i = mpz_probab_prime_p(n, num_witnesses);
    return ((i == 1) || (i == 2)) && mpz_strongbpsw_prp(n);
}


// ---------------------------------------------------------------------------
// Trial factoring for 2^p - 1, p prime.
//
// Every factor q has the form q = 2kp + 1, and every factor satisfies
// q == 1 or 7 (mod 8): https://www.mersenne.org/various/math.php, "Trial
// Factoring". Two consequences, and both matter here:
//
//  - Only a prime q can be a factor, and every prime factor of a composite
//    candidate is itself of the form 2k'p + 1, so sieving composite candidates
//    away cannot lose a factor. GIMPS clears candidates divisible by primes
//    "below 40,000 or so" together with those 3 or 5 mod 8, which removes
//    about 95% of them.
//  - A candidate is tested by 2^p mod q == 1, which is log2(p) modmuls on a
//    single 64-bit word. The loop this replaces divided the whole Mersenne
//    number instead -- O(p/64) words a candidate -- which is why it could only
//    afford k < sqrt(p), a few hundred candidates at PRP-test sizes.
// ---------------------------------------------------------------------------

#define MTF_SIEVE_CAP  40000u       // never sieve by primes above this
#define MTF_BLOCK      16384u       // k values a sieve block

// -q^-1 mod 2^64 by Newton iteration, for odd q
static uint64_t mtf_qinv(uint64_t q)
{
    uint64_t x = q;             // correct to 3 bits
    int i;
    for (i = 0; i < 5; i++)     // 3 -> 6 -> 12 -> 24 -> 48 -> 96 >= 64 bits
        x *= 2 - q * x;
    return (uint64_t)0 - x;
}

static uint64_t mtf_redc(unsigned __int128 t, uint64_t q, uint64_t qinv)
{
    uint64_t m = (uint64_t)t * qinv;
    uint64_t r = (uint64_t)((t + (unsigned __int128)m * q) >> 64);
    return r >= q ? r - q : r;
}

// Does q divide 2^e - 1, i.e. is 2^e == 1 (mod q)?  MSB-first squaring and
// doubling over the bits of e, as the worked example on mersenne.org does it,
// but carried out in Montgomery form: monty(1) squares and doubles to
// monty(2^e), so the loop costs two 64x64 multiplies a step instead of a
// 128/64 division, and only the one conversion divides. q is odd (it is
// 2kp + 1) and below 2^63, which the doubling needs.
static int mtf_is_factor(uint32_t e, uint64_t q)
{
    uint64_t qinv = mtf_qinv(q);
    uint64_t one = (uint64_t)((((unsigned __int128)1) << 64) % q);   // monty(1)
    uint64_t r = one;
    int b = 31;

    while (b >= 0 && !((e >> b) & 1))
        b--;
    for (; b >= 0; b--)
    {
        r = mtf_redc((unsigned __int128)r * r, q, qinv);
        if ((e >> b) & 1)
        {
            r += r;
            if (r >= q)
                r -= q;
        }
    }
    return r == one;
}

// a^-1 mod m for coprime a, m > 1
static uint32_t mtf_inv(uint32_t a, uint32_t m)
{
    int64_t t = 0, nt = 1;
    int64_t r = m, nr = a % m;

    while (nr != 0)
    {
        int64_t q = r / nr, tmp;
        tmp = t - q * nt; t = nt; nt = tmp;
        tmp = r - q * nr; r = nr; nr = tmp;
    }
    if (t < 0)
        t += m;
    return (uint32_t)t;
}

// How far to take k, by the cost rule on mersenne.org:
//   factoring_cost < chance_of_finding_factor * primality_test_cost
// with "the chance of finding a factor between 2^x and 2^(x+1) is about 1/x".
// Doubling the k range adds one bit level, so the break-even is
//   MTF_NS_PER_K * kmax  ==  (1/x) * p * sq_us,   x = log2(2 kmax p),
// solved below by a few fixed-point steps (x moves slowly, so this converges
// at once). MTF_NS_PER_K is measured, not derived: about 5% of candidates
// survive the sieve and each costs ~log2(p) Montgomery squarings, which came
// to 10 ns a k value over p = 4423 .. 86243.
//
// MTF_KMAX then caps it. The rule on its own would keep going -- at p = 10^6
// break-even is near k = 10^9, ten seconds of factoring to save an expected 2%
// of an eight-minute test. That is the right trade when running a campaign,
// but this is meant as a cheap filter in front of one test, so the cap holds
// it to about a fifth of a second and gives up the rest.
#define MTF_NS_PER_K 10.0
#define MTF_KMAX     20000000ull

static uint32_t mtf_depth(uint32_t p)
{
    double sq_us = mersenne_prp_sq_us(p);
    double test_us = (double)p * sq_us;
    uint64_t k = 10000;
    int it;

    for (it = 0; it < 8; it++)
    {
        double x = log2(2.0 * (double)k * (double)p + 1.0);
        double next = test_us * 1000.0 / (x * MTF_NS_PER_K);     // us -> ns
        if (next < 10000.0) next = 10000.0;
        k = (uint64_t)next;
        if (k > MTF_KMAX) { k = MTF_KMAX; break; }
    }
    // A smallest prime factor cannot exceed sqrt(N). Without this bound the
    // tiny exponents whose own 2^p - 1 has the form 2kp + 1 -- p = 3, 5, 7, 13
    // and 17 -- would "find" q = N and report a Mersenne prime as composite.
    if (p < 127)
    {
        uint64_t qlim = 1ull << ((p + 1) / 2);      // >= sqrt(2^p - 1)
        uint64_t klim = (qlim - 1) / (2ull * p);
        if (k > klim)
            k = klim;
    }
    // q = 2kp + 1 must stay under 2^63 for the doubling in mtf_is_factor
    while (k > 1 && 2.0 * (double)k * (double)p + 1.0 >= 9.2e18)
        k /= 2;
    return (uint32_t)k;
}

// Returns a factor of 2^p - 1, or 0 if none was found up to the depth above.
static uint64_t mersenne_trial_factor(uint32_t p, int VFLAG)
{
    uint32_t kmax = mtf_depth(p);
    // A sieve prime r clears about kmax/r candidates for the cost of one
    // modular inverse, so there is no point carrying primes far past kmax;
    // GIMPS uses 40000 because its k ranges are vastly larger than these.
    uint32_t smax = kmax < MTF_SIEVE_CAP ? kmax : MTF_SIEVE_CAP;
    uint32_t nsmall = 0, *small = NULL, *next = NULL;
    uint8_t *comp = NULL, *blk = NULL;
    uint64_t found = 0;
    uint32_t i, base, tested = 0;
    clock_t tf_start = clock();

    // primes below smax, by a plain sieve
    comp = (uint8_t *)calloc(smax, 1);
    small = (uint32_t *)malloc(smax * sizeof(uint32_t));
    blk = (uint8_t *)malloc(MTF_BLOCK);
    if (comp == NULL || small == NULL || blk == NULL)
        goto done;
    for (i = 3; i < smax; i += 2)
    {
        uint32_t j;
        if (comp[i])
            continue;
        small[nsmall++] = i;
        for (j = i * i; j < smax && j >= i; j += 2 * i)
            comp[j] = 1;
    }
    next = (uint32_t *)malloc((nsmall ? nsmall : 1) * sizeof(uint32_t));
    if (next == NULL)
        goto done;

    // First k > 0 that each small prime r divides: 2kp + 1 == 0 (mod r), so
    // k == -(2p)^-1 (mod r). r never divides 2p here (r is odd and, when
    // r == p, 2kp + 1 == 1 mod p), so the inverse always exists.
    for (i = 0; i < nsmall; i++)
    {
        uint32_t r = small[i];
        uint32_t k0;
        if (p % r == 0)
        {
            next[i] = 0xffffffffu;      // r == p: never a factor
            continue;
        }
        k0 = mtf_inv((uint32_t)((2ull * p) % r), r);
        k0 = (uint32_t)((uint64_t)k0 * (r - 1) % r);    // times -1
        if (k0 == 0)
            k0 = r;
        // do not sieve away a candidate that *is* this prime
        while (2ull * k0 * p + 1 == (uint64_t)r)
            k0 += r;
        next[i] = k0;
    }

    for (base = 1; base <= kmax && !found; base += MTF_BLOCK)
    {
        uint32_t hi = base + MTF_BLOCK;     // exclusive
        uint32_t k;
        if (hi > kmax + 1)
            hi = kmax + 1;
        memset(blk, 0, hi - base);
        for (i = 0; i < nsmall; i++)
        {
            uint32_t r = small[i], j = next[i];
            if (j == 0xffffffffu)
                continue;
            for (; j < hi; j += r)
                if (j >= base)
                    blk[j - base] = 1;
            next[i] = j;
        }
        for (k = base; k < hi; k++)
        {
            uint64_t q;
            if (blk[k - base])
                continue;
            q = 2ull * k * p + 1;
            if ((q & 7) != 1 && (q & 7) != 7)   // q must be 1 or 7 mod 8
                continue;
            tested++;
            if (mtf_is_factor(p, q))
            {
                found = q;
                break;
            }
        }
    }

    if (VFLAG > 1)
    {
        double tf_t = (double)(clock() - tf_start) / (double)CLOCKS_PER_SEC;
        if (found)
            printf("trial factoring found %" PRIu64 " = 2*%" PRIu64 "*p+1"
                "  (%.4f s)\n",
                found, (uint64_t)((found - 1) / (2ull * p)), tf_t);
        else
            printf("trial factoring to %u bits complete, %u candidates of "
                "%u, no factor  (%.4f s)\n",
                (uint32_t)spBits((uint64_t)(2ull * kmax * p + 1)), tested,
                kmax, tf_t);
    }

done:
    free(comp); free(small); free(next); free(blk);
    return found;
}

/* Primality of 2^exp - 1.
 *
 * The discrete-weighted-transform Yao RNS engine in arith/yaodwt runs a
 * base-3 Fermat PRP test with Gerbicz-Li checking, several times faster than
 * the GMP Lucas-Lehmer loop that used to live here, so it is tried first.
 * That makes the usual answer a probable prime rather than a proof -- the
 * same trade Prime95 made when it retired LL as its primary test, and what
 * buys the error check that LL has no equivalent of.
 *
 * Below the crossover, and in builds without AVX-512 (where the DWT kernels
 * are not compiled at all), the Lucas-Lehmer loop below runs instead, which
 * is a proof. So a yes from this function means "prime" there and "probable
 * prime" on the fast path; the caller is told which by the engine's own
 * output under VFLAG.
 *
 * Returns 1 for prime / probable prime, 0 for composite.
 */
int mersenne_prp(uint32_t exp, int VFLAG)
{
    mpz_t tmp, tmp2, n;
    clock_t start, stop;
    double t;
    uint32_t i, j, nchars;
    uint64_t d;
    int dwt;

    mpz_init(tmp);
    mpz_set_ui(tmp, exp);
    if (!mpz_strongbpsw_prp(tmp))
    {
        mpz_clear(tmp);
        printf("exponent is not prime\n");
        return 0;
    }

    start = clock();
    mpz_init(n);
    mpz_setbit(n, exp);
    mpz_sub_ui(n, n, 1);
    d = mersenne_trial_factor(exp, VFLAG);
    if (d != 0)
    {
        mpz_clear(n);
        mpz_clear(tmp);
        return 0;
    }

    // The fast path: a base-3 Fermat PRP with Gerbicz-Li checking, on whichever
    // of the two fast engines the cost model picks -- the one-number Yao RNS
    // kernel up to about p = 24500, the DWT above (see yd_mers.h and
    // REVIEW.md section 9). Returning 0 means the Lucas-Lehmer loop below is
    // cheapest, and it proves primality rather than only probable primality,
    // so it is worth keeping at the small end. -1 means the engine declined
    // after all, for instance in a build without AVX-512; fall through then.
    if (mersenne_prp_engine(exp))
    {
        dwt = mersenne_prp_fast(exp, VFLAG > 1 ? 2 : (VFLAG > 0 ? 1 : 0));
        if (dwt >= 0)
        {
            if (VFLAG > 1)
            {
                stop = clock();
                t = (double)(stop - start) / (double)CLOCKS_PER_SEC;
                printf("elapsed time = %6.4f\n", t);
            }
            mpz_clear(n);
            mpz_clear(tmp);
            return dwt;
        }
    }

    mpz_init(tmp2);
    mpz_set_ui(tmp, 4);
    nchars = 0;
    //else do the ll test
    for (i = 0; i < exp - 2; i++)
    {
        mpz_mul(tmp, tmp, tmp);
        mpz_sub_ui(tmp, tmp, 2);
        /* Adapted from http://rosettacode.org/wiki/Lucas-Lehmer_test#GMP */
        /* mpz_tdiv_r(tmp, tmp, n); but more efficiently done given mod 2^p-1 */
        if (mpz_sgn(tmp) < 0) mpz_add(tmp, tmp, n);
        /* while (n > mp) { n = (n >> p) + (n & mp) } if (n==mp) n=0 */
        /* but in this case we can have at most one loop plus a carry */
        mpz_tdiv_r_2exp(tmp2, tmp, exp);
        mpz_tdiv_q_2exp(tmp, tmp, exp);
        mpz_add(tmp, tmp, tmp2);
        while (mpz_cmp(tmp, n) >= 0) mpz_sub(tmp, tmp, n);

        if (VFLAG > 1)
        {
            if ((i & 511) == 0)
            {
                for (j = 0; j < nchars; j++)
                    printf("\b");
                nchars = (uint32_t)printf("llt iteration %d", i);
                fflush(stdout);
            }
        }
    }
    if (VFLAG > 1)
        printf("\n");

    if (VFLAG > 1)
    {
        stop = clock();
        t = (double)(stop - start) / (double)CLOCKS_PER_SEC;
        printf("elapsed time = %6.4f\n", t);
    }

    mpz_clear(n);
    mpz_clear(tmp2);

    if (mpz_cmp_ui(tmp, 0) == 0)
    {
        mpz_clear(tmp);
        return 1;
    }
    else
    {
        mpz_clear(tmp);
        return 0;
    }
}

void gordon(int bits, mpz_t p, gmp_randstate_t gmp_randstate)
{
    //find a random strong prime of size 'bits'
    //follows the Handbook of applied cryptography
    /*
    SUMMARY: a strong prime p is generated.
    1. Generate two large random primes s and t of roughly equal bitlength (see Note 4.54).
    2. Select an integer i0. Find the first prime in the sequence 2it + 1, for i = i0; i0 +
        1; i0 + 2; : : : (see Note 4.54). Denote this prime by r = 2it+ 1.
    3. Compute p0 = 2(sr-2 mod r)s - 1.
    4. Select an integer j0. Find the first prime in the sequence p0 +2jrs, for j = j0; j0 +
        1; j0 + 2; : : : (see Note 4.54). Denote this prime by p = p0 + 2jrs.
    5. Return(p).

  4.54 Note (implementing Gordon’s algorithm)
    (i) The primes s and t required in step 1 can be probable primes generated by Algorithm
    4.44. TheMiller-Rabin test (Algorithm 4.24) can be used to test each candidate
    for primality in steps 2 and 4, after ruling out candidates that are divisible by a small
    prime less than some boundB. See Note 4.45 for guidance on selecting B. Since the
    Miller-Rabin test is a probabilistic primality test, the output of this implementation
    of Gordon’s algorithm is a probable prime.
    (ii) By carefully choosing the sizes of primes s, t and parameters i0, j0, one can control
    the exact bitlength of the resulting prime p. Note that the bitlengths of r and s will
    be about half that of p, while the bitlength of t will be slightly less than that of r.
    */

    int i, j, s_len;
    mpz_t s, t, r, tmp, tmp2, p0;

    mpz_init(s);
    mpz_init(t);
    mpz_init(r);
    mpz_init(tmp);
    mpz_init(tmp2);
    mpz_init(p0);

    //need to check allocation of tmp vars.  how big do they get?

    //1. s and t should be about half the bitlength of p
    //random s of bitlength bits/2
    s_len = bits / 2 - 4;
    mpz_urandomb(s, gmp_randstate, (mp_bitcnt_t)s_len);
    mpz_setbit(s, (mp_bitcnt_t)s_len);

    //random t of bitlength bits/2
    mpz_urandomb(t, gmp_randstate, (mp_bitcnt_t)s_len);
    mpz_setbit(t, (mp_bitcnt_t)s_len);

    //2. Select an integer i0. Find the first prime in the sequence 2i(t) + 1, for i = i0; i0 +
    //1; i0 + 2; : : : (see Note 4.54). Denote this prime by r = 2i(t)+ 1.
    i = 1;
    mpz_mul_2exp(r, t, 1);
    mpz_add_ui(r, r, 1);
    while (!mpz_probab_prime_p(r, 1))
    {
        i++;
        mpz_mul_2exp(r, t, 1);
        mpz_mul_ui(r, r, (unsigned long)i);
        mpz_add_ui(r, r, 1);
    }

    //3. Compute p0 = 2(sr-2 mod r)s - 1.
    //zMul(&s, &r, &tmp);
    //zShortSub(&tmp, 2, &p0);
    //zDiv(&p0, &r, &tmp, &tmp2);
    //zMul(&tmp2, &s, &p0);
    //zShiftLeft(&p0, &p0, 1);
    //zShortSub(&p0, 1, &p0);
    mpz_mul(tmp, s, r);
    mpz_sub_ui(p0, tmp, 2);
    mpz_tdiv_r(tmp2, p0, r);
    mpz_mul(p0, tmp2, s);
    mpz_mul_2exp(p0, p0, 1);
    mpz_sub_ui(p0, p0, 1);

    //4. Select an integer j0. Find the first prime in the sequence p0 +2jrs, for j = j0; j0 +
    //1; j0 + 2; : : : (see Note 4.54). Denote this prime by p = p0 + 2jrs.
    j = 1;
    //zMul(&r, &s, &tmp);
    //zShiftLeft(&tmp, &tmp, 1);
    //zAdd(&p0, &tmp, p);
    mpz_mul(tmp, r, s);
    mpz_mul_2exp(tmp, tmp, 1);
    mpz_add(p, p0, tmp);
    while (!mpz_probab_prime_p(p, 1))
    {
        j++;
        //zMul(&r, &s, &tmp);
        //zShiftLeft(&tmp, &tmp, 1);
        //zShortMul(&tmp, j, &tmp);
        //zAdd(&p0, &tmp, p);
        mpz_mul(tmp, r, s);
        mpz_mul_2exp(tmp, tmp, 1);
        mpz_mul_ui(tmp, tmp, (unsigned long)j);
        mpz_add(p, p0, tmp);
    }

    mpz_clear(s);
    mpz_clear(t);
    mpz_clear(r);
    mpz_clear(tmp);
    mpz_clear(tmp2);
    mpz_clear(p0);
    return;
}

void build_RSA(int bits, mpz_t in, gmp_randstate_t gmp_randstate)
{
    int i;
    mpz_t p, q;

    mpz_init(p);
    mpz_init(q);

    if (bits < 65)
    {
        printf("bitlength too small\n");
        return;
    }

    i = 0;
    while (mpz_sizeinbase(in, 2) != bits)
    {
        gordon(bits / 2, p, gmp_randstate);
        gordon(bits / 2, q, gmp_randstate);
        mpz_mul(in, p, q);
        i++;
    }

    mpz_clear(p);
    mpz_clear(q);
    return;
}


