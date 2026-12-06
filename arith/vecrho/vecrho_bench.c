/* Vector (8-lane) vs serial Pollard-Brent rho: correctness and timings.
   Serial = yafu's mbrent / brent_loop (factor/rho.c), reproduced here
   without fact_obj_t.  Vector = vecrho_brent (factor/vecrho.c).

   usage: vecrho_bench mode [args]
     verify [T]         T semiprimes (p of 6..10 digits, imax 3000): every lane must
                        match mbrent with the same c (same gcd block, same
                        factor) -- checks the vector arithmetic.
     find [T] [imax] [seed] [vector imax]
                        T inputs, each a product of 2..5 primes of 5..20
                        digits; factor with serial brent_loop (yafu's 3
                        polys), serial with 8 polys, and the vector code
                        (8 polys at once).  Reports prime factors isolated
                        by size and total times.
     speed [imax list]  timings vs imax for several sizes of n; n is a
                        prime, so no run can stop early (the arithmetic is
                        the same as for a composite with no findable factor)
   build: arith/vecrho/build.sh */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>
#include "gmp.h"
#include "vecrho.h"

#define MIN(a, b) ((a) < (b) ? (a) : (b))

static double now(void)
{
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
    return t.tv_sec + 1e-9 * t.tv_nsec;
}

/* ------------------------------------------------------------------ */
/* serial: copy of mbrent() from factor/rho.c                           */

static int mbrent_s(const mpz_t n, uint32_t c, uint32_t imax_u, mpz_t f)
{
    mpz_t x, y, q, g, ys, t1;
    uint32_t i = 0, k, r, m;
    int it;
    int imax = (int)imax_u;

    mpz_inits(x, y, q, g, ys, t1, NULL);
    r = 1;
    m = 256;
    it = 0;
    mpz_set_ui(q, 1);
    mpz_set_ui(y, 0);
    mpz_set_ui(g, 1);

    do
    {
        mpz_set(x, y);
        for (i = 0; i <= r; i++)
        {
            mpz_mul(t1, y, y);
            mpz_add_ui(t1, t1, c);
            mpz_tdiv_r(y, t1, n);
        }
        k = 0;
        do
        {
            mpz_set(ys, y);
            for (i = 1; i <= MIN(m, r - k); i++)
            {
                mpz_mul(t1, y, y);
                mpz_add_ui(t1, t1, c);
                mpz_tdiv_r(y, t1, n);
                mpz_sub(t1, x, y);
                if (mpz_sgn(t1) < 0)
                    mpz_add(t1, t1, n);
                mpz_mul(q, t1, q);
                mpz_tdiv_r(q, q, n);
            }
            mpz_gcd(g, q, n);
            k += m;
            it++;
            if (it > imax)
            {
                mpz_set_ui(f, 0);
                goto free;
            }
        } while (k < r && (mpz_get_ui(g) == 1));
        r *= 2;
    } while (mpz_get_ui(g) == 1);

    if (mpz_cmp(g, n) == 0)
    {
        do
        {
            mpz_mul(t1, ys, ys);
            mpz_add_ui(t1, t1, c);
            mpz_tdiv_r(ys, t1, n);
            mpz_sub(t1, ys, x);
            if (mpz_sgn(t1) < 0)
                mpz_add(t1, t1, n);
            mpz_gcd(g, t1, n);
        } while ((mpz_size(g) == 1) && (mpz_get_ui(g) == 1));
        if (mpz_cmp(g, n) == 0)
            mpz_set_ui(f, 0);
        else
            mpz_set(f, g);
    }
    else
        mpz_set(f, g);

free:
    mpz_clears(x, y, q, g, ys, t1, NULL);
    return it;
}

/* ------------------------------------------------------------------ */
/* factor lists                                                          */

#define MAXF 64
typedef struct { int n; mpz_t f[MAXF]; } flist_t;

static void fl_init(flist_t *l) { int i; l->n = 0; for (i = 0; i < MAXF; i++) mpz_init(l->f[i]); }
static void fl_clear(flist_t *l) { int i; for (i = 0; i < MAXF; i++) mpz_clear(l->f[i]); }
static void fl_add(flist_t *l, const mpz_t f) { if (l->n < MAXF) mpz_set(l->f[l->n++], f); }

static int isprp(const mpz_t n) { return mpz_probab_prime_p(n, 20) != 0; }

/* yafu's brent_loop: for each poly, check prp, run mbrent; on success
   divide out and retry the same poly, else move to the next poly. */
static void serial_loop(mpz_t n, const uint32_t *polys, int np, uint32_t imax, flist_t *out)
{
    mpz_t f;
    int p = 0;
    mpz_init(f);
    while (p < np && mpz_cmp_ui(n, 1) > 0)
    {
        if (isprp(n))
        {
            fl_add(out, n);
            mpz_set_ui(n, 1);
            break;
        }
        mbrent_s(n, polys[p], imax, f);
        if (mpz_cmp_ui(f, 1) > 0 && mpz_cmp(f, n) < 0)
        {
            fl_add(out, f);
            mpz_divexact(n, n, f);
        }
        else
            p++;
    }
    if (mpz_cmp_ui(n, 1) > 0 && isprp(n))
    {
        fl_add(out, n);
        mpz_set_ui(n, 1);
    }
    mpz_clear(f);
}

static vecrho_result_t vres;

static void vector_loop(mpz_t n, const uint32_t *polys, uint32_t imax, flist_t *out)
{
    int i;
    if (mpz_cmp_ui(n, 1) > 0 && !isprp(n))
    {
        vecrho_brent(n, polys, imax, 0, &vres);
        for (i = 0; i < vres.nfactors; i++)
            fl_add(out, vres.factor[i]);
    }
    if (mpz_cmp_ui(n, 1) > 0 && isprp(n))
    {
        fl_add(out, n);
        mpz_set_ui(n, 1);
    }
}

/* ------------------------------------------------------------------ */

static gmp_randstate_t grs;

static void rprime_digits(mpz_t p, int d)
{
    mpz_t lo;
    mpz_init(lo);
    do {
        mpz_ui_pow_ui(lo, 10, (unsigned long)d - 1);
        mpz_mul_ui(p, lo, 9);
        mpz_urandomm(p, grs, p);
        mpz_add(p, p, lo);
        mpz_nextprime(p, p);
    } while ((int)mpz_sizeinbase(p, 10) != d || mpz_cmp_ui(p, 2) == 0);
    mpz_clear(lo);
}

static const uint32_t vpolys[8] = { 1, 2, 3, 4, 5, 6, 7, 8 };
static const uint32_t yafu_polys[3] = { 3, 2, 1 };    // factor_common.c defaults
static const uint32_t s8_polys[8] = { 3, 2, 1, 4, 5, 6, 7, 8 };

static int mode_verify(int T)
{
    mpz_t p, q, n, f, nn;
    int t, l, bad = 0;
    mpz_inits(p, q, n, f, nn, NULL);
    for (t = 0; t < T; t++)
    {
        int best = 1 << 30, bestl = -1, its[8];
        mpz_t fs[8];
        rprime_digits(p, 6 + t % 5);
        rprime_digits(q, 4 + (t % 13) * 17);
        mpz_mul(n, p, q);
        for (l = 0; l < 8; l++)
        {
            mpz_init(fs[l]);
            its[l] = mbrent_s(n, vpolys[l], 3000, fs[l]);
            if (mpz_cmp_ui(fs[l], 1) > 0 && its[l] < best)
            {
                best = its[l];
                bestl = l;
            }
        }
        mpz_set(nn, n);
        vecrho_brent(nn, vpolys, 3000, 0, &vres);
        if (bestl < 0)
        {
            if (vres.nfactors != 0) { printf("t=%d: serial found nothing, vector did\n", t); bad++; }
        }
        else if (vres.nfactors < 1 || vres.gcds != (uint32_t)best ||
            mpz_cmp(vres.factor[0], fs[vres.lane[0]]) != 0 || its[vres.lane[0]] != best)
        {
            gmp_printf("t=%d MISMATCH n=%Zd: serial best lane %d it %d f=%Zd; vector nf=%d gcds=%u lane %d f=%Zd\n",
                t, n, bestl, best, fs[bestl], vres.nfactors, vres.gcds,
                vres.nfactors ? vres.lane[0] : -1, vres.nfactors ? vres.factor[0] : n);
            bad++;
        }
        for (l = 0; l < 8; l++)
            mpz_clear(fs[l]);
    }
    printf("verify: %d inputs, %d mismatches\n", T, bad);
    mpz_clears(p, q, n, f, nn, NULL);
    return bad;
}

/* count, per prime of the input, whether the method isolated it */
static void score(int np, mpz_t *pr, flist_t *fl, int *found)
{
    int i, j;
    for (i = 0; i < np; i++)
    {
        found[i] = 0;
        for (j = 0; j < fl->n; j++)
            if (mpz_cmp(pr[i], fl->f[j]) == 0)
                found[i] = 1;
    }
}

static void mode_find(int T, uint32_t imax, unsigned long seed, uint32_t vimax)
{
    enum { NM = 3 };
    const char *names[NM] = { "serial-3", "serial-8", "vector-8" };
    double tt[NM] = { 0 };
    long tot[21] = { 0 }, fnd[NM][21] = { { 0 } };
    long full[NM] = { 0 };
    int t, i, mth;
    mpz_t pr[5], n, w;
    flist_t fl;

    gmp_randseed_ui(grs, seed);
    for (i = 0; i < 5; i++)
        mpz_init(pr[i]);
    mpz_inits(n, w, NULL);
    fl_init(&fl);

    for (t = 0; t < T; t++)
    {
        int k = 2 + (int)(gmp_urandomm_ui(grs, 4));
        int found[5];
        mpz_set_ui(n, 1);
        for (i = 0; i < k; i++)
        {
            int d = 5 + (int)gmp_urandomm_ui(grs, 16);
            rprime_digits(pr[i], d);
            mpz_mul(n, n, pr[i]);
            tot[d]++;
        }
        for (mth = 0; mth < NM; mth++)
        {
            double t0;
            fl.n = 0;
            mpz_set(w, n);
            t0 = now();
            if (mth == 0) serial_loop(w, yafu_polys, 3, imax, &fl);
            else if (mth == 1) serial_loop(w, s8_polys, 8, imax, &fl);
            else vector_loop(w, vpolys, vimax, &fl);
            tt[mth] += now() - t0;
            score(k, pr, &fl, found);
            {
                int all = 1;
                for (i = 0; i < k; i++)
                {
                    int d = (int)mpz_sizeinbase(pr[i], 10);
                    fnd[mth][d] += found[i];
                    all &= found[i];
                }
                full[mth] += all;
            }
        }
    }

    printf("find: %d inputs (2-5 primes of 5-20 digits each), imax = %u gcd blocks (vector: %u)\n", T, imax, vimax);
    printf("%7s %6s", "digits", "count");
    for (mth = 0; mth < NM; mth++)
        printf(" %10s", names[mth]);
    printf("\n");
    for (i = 5; i <= 20; i++)
    {
        printf("%7d %6ld", i, tot[i]);
        for (mth = 0; mth < NM; mth++)
            printf(" %9.1f%%", 100.0 * fnd[mth][i] / (tot[i] ? tot[i] : 1));
        printf("\n");
    }
    printf("%-14s", "fully split");
    for (mth = 0; mth < NM; mth++)
        printf(" %9.1f%%", 100.0 * full[mth] / T);
    printf("\n%-14s", "total time s");
    for (mth = 0; mth < NM; mth++)
        printf(" %10.3f", tt[mth]);
    printf("\n%-14s", "ms per input");
    for (mth = 0; mth < NM; mth++)
        printf(" %10.3f", 1000 * tt[mth] / T);
    printf("\n");

    for (i = 0; i < 5; i++)
        mpz_clear(pr[i]);
    mpz_clears(n, w, NULL);
    fl_clear(&fl);
}

static void mode_speed(int ni, uint32_t *imaxs)
{
    const int digs[] = { 20, 40, 60, 80, 100, 150, 200, 300 };
    const int nd = (int)(sizeof(digs) / sizeof(digs[0]));
    int di, ii;
    mpz_t p, q, n, f, w;
    mpz_inits(p, q, n, f, w, NULL);
    gmp_randseed_ui(grs, 12345);

    printf("speed: n prime (full imax always run), best of 3, times per call; serial = mbrent 1 poly,\n"
           "       serial x8 = 8 polys in series (8 x serial), vector = 8 polys at once\n");
    printf("%6s %7s %9s %12s %12s %12s %9s %9s %9s\n", "digits", "imax", "steps",
        "serial ms", "serialx8 ms", "vector ms", "speedup", "ns/st ser", "ns/st vec");
    for (di = 0; di < nd; di++)
    {
        int D = digs[di];
        rprime_digits(n, D);
        for (ii = 0; ii < ni; ii++)
        {
            uint32_t imax = imaxs[ii];
            double t0, ts, tv;
            int b;
            int reps, rv, rs;
            uint64_t steps;

            // repeat short runs until ~0.2 s of each
            ts = tv = 1e30;
            for (b = 0; b < 3; b++)
            {
            rs = 0; t0 = now();
            do { mbrent_s(n, 1, imax, f); rs++; } while (now() - t0 < 0.1);
            if ((now() - t0) / rs < ts) ts = (now() - t0) / rs;

            rv = 0; t0 = now();
            do { mpz_set(w, n); vecrho_brent(w, vpolys, imax, 0, &vres); rv++; } while (now() - t0 < 0.1);
            if ((now() - t0) / rv < tv) tv = (now() - t0) / rv;
            }
            steps = vres.steps;
            (void)reps;

            printf("%6d %7u %9lu %12.4f %12.4f %12.4f %8.2fx %9.1f %9.1f\n",
                (int)mpz_sizeinbase(n, 10), imax, (unsigned long)steps,
                ts * 1e3, 8 * ts * 1e3, tv * 1e3, 8 * ts / tv,
                ts * 1e9 / steps, tv * 1e9 / steps / 8);
            fflush(stdout);
        }
    }
    mpz_clears(p, q, n, f, w, NULL);
}

int main(int argc, char **argv)
{
    const char *mode = argc > 1 ? argv[1] : "verify";
    gmp_randinit_default(grs);
    gmp_randseed_ui(grs, 42);
    vecrho_result_init(&vres);

    if (strcmp(mode, "verify") == 0)
        return mode_verify(argc > 2 ? atoi(argv[2]) : 200) != 0;
    if (strcmp(mode, "find") == 0)
        mode_find(argc > 2 ? atoi(argv[2]) : 200,
            argc > 3 ? (uint32_t)atoi(argv[3]) : 1000,
            argc > 4 ? strtoul(argv[4], NULL, 10) : 1,
            argc > 5 ? (uint32_t)atoi(argv[5]) : (argc > 3 ? (uint32_t)atoi(argv[3]) : 1000));
    else if (strcmp(mode, "speed") == 0)
    {
        uint32_t def[] = { 1, 4, 16, 64, 256, 1000, 4000 };
        uint32_t im[32];
        int ni = 0, i;
        for (i = 2; i < argc && ni < 32; i++)
            im[ni++] = (uint32_t)atoi(argv[i]);
        if (ni == 0)
        {
            ni = (int)(sizeof(def) / sizeof(def[0]));
            memcpy(im, def, sizeof(def));
        }
        mode_speed(ni, im);
    }
    else
    {
        fprintf(stderr, "unknown mode %s\n", mode);
        return 1;
    }
    vecrho_result_clear(&vres);
    return 0;
}
