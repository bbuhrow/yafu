/*
 * brilliant.c -- search for k-brilliant numbers inside yafu.  See brilliant.h.
 *
 * All factoring is done in-process on the caller's fact_obj_t: each method
 * is pointed at one composite "piece" with new_factorization(), and whatever
 * it leaves in fobj->factors (plus the method's remaining cofactor) is used
 * to split the piece by gcd.  Nothing is trusted blindly: every divisor must
 * divide the piece, every prime is PRP-tested and size-checked here.
 */

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <inttypes.h>
#include "gmp.h"
#include "yafu.h"
#include "factor.h"
#include "autofactor.h"
#include "qs.h"
#include "nfs.h"
#include "yafu_ecm.h"
#include "arith.h"
#include "ytools.h"
#include "brilliant.h"

#ifdef __MINGW32__
#include <sys/time.h>
#endif

#define BR_OK       0
#define BR_REJECT   1
#define BR_UNRES    2
#define BR_NOSPLIT  3

#define BR_MAXPARTS 64

enum { M_ECM, M_SIQS, M_NFS, M_FACTOR };
static const char* method_name[] = { "ecm", "siqs", "nfs", "factor" };

// t-levels: digits, B1, curves (GMP-ECM style counts; scaled by ecm_mult)
static const struct { int digits; uint64_t B1; uint32_t curves; } br_levels[] = {
    { 15,      2000,    25 },
    { 20,     11000,    74 },
    { 25,     50000,   221 },
    { 30,    250000,   453 },
    { 35,   1000000,   984 },
    { 40,   3000000,  2541 },
    { 45,  11000000,  4949 },
    { 50,  43000000,  8266 },
    { 55, 110000000, 20158 },
    { 60, 260000000, 47173 },
    { 65, 850000000, 77666 },
};
#define BR_NLEVELS ((int)(sizeof(br_levels) / sizeof(br_levels[0])))

typedef struct
{
    fact_obj_t* fobj;
    brilliant_params_t* p;
    int k, d;
    mpz_t lo, hi;               // 10^(d-1), 10^d - 1
    mpz_t* lopow;               // lo^j, j = 0..k
    mpz_t* hipow;               // hi^j
    mpz_t* primes;  int np;     // d-digit primes found so far
    mpz_t* comps;   int nc;     // composite pieces still to split
    int cap;
    const char* stage;
    char* why;
    int vflag;                  // the user's VFLAG
    int inner_vflag;            // VFLAG for the factoring methods

    // ECM schedule: levels below d, then the first level >= d (x ecm_final)
    int nlev;
    int lev_digits[BR_NLEVELS];
    uint64_t lev_B1[BR_NLEVELS];
    uint32_t lev_curves[BR_NLEVELS];

    // stats
    uint64_t method_calls;
    double method_time;
} brill_ctx_t;

// ======================================================================
// params
// ======================================================================

void brilliant_default_params(brilliant_params_t* p)
{
    p->k = 3;
    p->D = 0;
    p->mode = 0;
    mpz_init(p->start);
    p->sieve_bound = 10000000;
    p->window = 100000;
    p->ecm_final = 2.0;
    p->ecm_mult = 1.0;
    p->ecm_batch = 64;
    p->pretest = 0.31;
    p->siqs_max = 100;
    p->small_digits = 40;
    p->on_fail = 0;
    p->count = 1;
    p->max_candidates = 0;
    p->report_seconds = 60;
    p->found_file = "brilliant_found.txt";
    p->unresolved_file = "brilliant_unresolved.txt";
}

void brilliant_clear_params(brilliant_params_t* p)
{
    mpz_clear(p->start);
}

// ======================================================================
// helpers
// ======================================================================

static double br_elapsed(struct timeval* t0)
{
    struct timeval t1;
    gettimeofday(&t1, NULL);
    return ytools_difftime(t0, &t1);
}

static void br_why(brill_ctx_t* c, const char* fmt, mpz_t x)
{
    if (c->why == NULL)
        return;
    if (x != NULL)
    {
        char* s = mpz_get_str(NULL, 10, x);
        int len = (int)strlen(s);
        if (len > 60)
            snprintf(c->why, 128, fmt, len, "(long)");
        else
            snprintf(c->why, 128, fmt, len, s);
        free(s);
    }
    else
    {
        snprintf(c->why, 128, "%s", fmt);
    }
}

// reset ECM curve/t-level accounting so it doesn't carry between pieces
// (factor() reads it to decide how much ECM is left to do)
static void br_reset_ecm_stats(fact_obj_t* fobj)
{
    int i;
    if (fobj->ecm_obj.num_records > 0)
    {
        free(fobj->ecm_obj.curve_b1_rec);
        free(fobj->ecm_obj.curve_b2_rec);
        free(fobj->ecm_obj.param_rec);
        free(fobj->ecm_obj.num_rec);
    }
    fobj->ecm_obj.num_records = 0;
    for (i = 0; i < ECMPROB_NDIG; i++)
    {
        fobj->ecm_obj.twork[i] = 0.0;
        fobj->ecm_obj.pm1work[i] = 0.0;
    }
    for (i = 0; i < NUM_ECM_LEVELS; i++)
        fobj->ecm_obj.tlevels[i] = 0.0;
    fobj->ecm_obj.total_work = 0.0;
}

// possible numbers of d-digit primes whose product is the composite f
static int br_jrange(brill_ctx_t* c, mpz_t f, int* jmin, int* jmax)
{
    int j;
    *jmin = 0;
    *jmax = 0;
    for (j = 2; j <= c->k; j++)
    {
        if ((mpz_cmp(c->lopow[j], f) <= 0) && (mpz_cmp(f, c->hipow[j]) <= 0))
        {
            if (*jmin == 0)
                *jmin = j;
            *jmax = j;
        }
    }
    return (*jmin > 0);
}

static int br_check_count(brill_ctx_t* c)
{
    int i, a, b, lo = 0, hi = 0;
    int need = c->k - c->np;
    for (i = 0; i < c->nc; i++)
    {
        br_jrange(c, c->comps[i], &a, &b);
        lo += a;
        hi += b;
    }
    if ((need < lo) || (need > hi))
    {
        br_why(c, "factor count cannot reach k", NULL);
        return BR_REJECT;
    }
    return BR_OK;
}

static int br_absorb(brill_ctx_t* c, mpz_t f, int check)
{
    int jmin, jmax, e, r;

    if (is_mpz_prp(f, c->fobj->NUM_WITNESSES))
    {
        if ((mpz_cmp(f, c->lo) < 0) || (mpz_cmp(f, c->hi) > 0))
        {
            br_why(c, "P%d factor %s", f);
            return BR_REJECT;
        }
        if (c->np >= c->k)
        {
            br_why(c, "more than k prime factors", NULL);
            return BR_REJECT;
        }
        mpz_set(c->primes[c->np++], f);
    }
    else
    {
        if (!br_jrange(c, f, &jmin, &jmax))
        {
            br_why(c, "C%d cofactor %s cannot be a product of d-digit primes", f);
            return BR_REJECT;
        }

        // perfect powers, e.g. p^3
        for (e = jmax; e >= 2; e--)
        {
            mpz_t root;
            mpz_init(root);
            if (mpz_root(root, f, e))
            {
                int i;
                for (i = 0; i < e; i++)
                {
                    if ((r = br_absorb(c, root, 0)) != BR_OK)
                    {
                        mpz_clear(root);
                        return r;
                    }
                }
                mpz_clear(root);
                return check ? br_check_count(c) : BR_OK;
            }
            mpz_clear(root);
        }

        if (c->nc >= c->cap)
        {
            br_why(c, "too many pieces", NULL);
            return BR_REJECT;
        }
        mpz_set(c->comps[c->nc++], f);
    }

    return check ? br_check_count(c) : BR_OK;
}

// split comps[idx] by the divisors found; absorb the parts.
// returns BR_NOSPLIT if nothing split it.
static int br_split(brill_ctx_t* c, int idx, mpz_t* divs, int ndivs)
{
    mpz_t parts[BR_MAXPARTS];
    mpz_t g;
    int nparts = 1, i, j, r = BR_OK;

    mpz_init(g);
    mpz_init_set(parts[0], c->comps[idx]);

    for (i = 0; i < ndivs; i++)
    {
        int n = nparts;
        for (j = 0; j < n; j++)
        {
            mpz_gcd(g, parts[j], divs[i]);
            if ((mpz_cmp_ui(g, 1) > 0) && (mpz_cmp(g, parts[j]) < 0) && (nparts < BR_MAXPARTS))
            {
                mpz_init(parts[nparts]);
                mpz_divexact(parts[nparts], parts[j], g);
                mpz_set(parts[j], g);
                nparts++;
            }
        }
    }

    if (nparts == 1)
    {
        r = BR_NOSPLIT;
    }
    else
    {
        // remove the piece, absorb the parts smallest first (fastest rejection);
        // count check only once every part is in
        mpz_set(c->comps[idx], c->comps[c->nc - 1]);
        c->nc--;

        for (i = 0; i < nparts; i++)
            for (j = i + 1; j < nparts; j++)
                if (mpz_cmp(parts[j], parts[i]) < 0)
                    mpz_swap(parts[i], parts[j]);

        for (i = 0; (i < nparts) && (r == BR_OK); i++)
            r = br_absorb(c, parts[i], 0);
        if (r == BR_OK)
            r = br_check_count(c);
    }

    for (i = 0; i < nparts; i++)
        mpz_clear(parts[i]);
    mpz_clear(g);
    return r;
}

// run one yafu method on comps[idx] and split it with what it finds
static int br_run(brill_ctx_t* c, int idx, int method, uint64_t B1, uint32_t curves)
{
    fact_obj_t* fobj = c->fobj;
    mpz_t C, rem;
    mpz_t* divs;
    int ndivs = 0, i, r;
    struct timeval t0;

    mpz_init_set(C, c->comps[idx]);
    mpz_init(rem);
    gettimeofday(&t0, NULL);

    if (c->vflag >= 2)
    {
        if (method == M_ECM)
            printf("brilliant:   %s C%d, %u curves at B1=%" PRIu64 "... ",
                method_name[method], gmp_base10(C), curves, B1);
        else
            printf("brilliant:   %s C%d... ", method_name[method], gmp_base10(C));
        fflush(stdout);
    }

    br_reset_ecm_stats(fobj);
    new_factorization(fobj, C);

    switch (method)
    {
    case M_ECM:
        fobj->ecm_obj.B1 = B1;
        fobj->ecm_obj.stg2_is_default = 1;
        fobj->ecm_obj.num_curves = curves;
        mpz_set(fobj->ecm_obj.gmp_n, C);
        ecm_loop(fobj);
        mpz_set(rem, fobj->ecm_obj.gmp_n);
        break;
    case M_SIQS:
        mpz_set(fobj->qs_obj.gmp_n, C);
        SIQS(fobj);
        mpz_set(rem, fobj->qs_obj.gmp_n);
        break;
    case M_NFS:
        mpz_set(fobj->nfs_obj.gmp_n, C);
        mpz_set_ui(fobj->nfs_obj.snfs_fullinput, 0);
        nfs(fobj);
        mpz_set(rem, fobj->nfs_obj.gmp_n);
        break;
    default:
        fobj->autofact_obj.autofact_active = 1;
        factor(fobj);
        fobj->autofact_obj.autofact_active = 0;
        mpz_set(rem, fobj->N);
        break;
    }

    // everything the method recorded, plus its remaining cofactor
    divs = (mpz_t*)malloc(((size_t)fobj->factors->num_factors + 1) * sizeof(mpz_t));
    for (i = 0; i < fobj->factors->num_factors; i++)
    {
        mpz_t* f = &fobj->factors->factors[i].factor;
        if ((mpz_cmp_ui(*f, 1) > 0) && (mpz_cmp(*f, C) < 0) && mpz_divisible_p(C, *f))
            mpz_init_set(divs[ndivs++], *f);
    }
    if ((mpz_cmp_ui(rem, 1) > 0) && (mpz_cmp(rem, C) < 0) && mpz_divisible_p(C, rem))
        mpz_init_set(divs[ndivs++], rem);

    c->method_calls++;
    c->method_time += br_elapsed(&t0);
    if (c->vflag >= 2)
        printf("%d divisor(s) [%1.2f s]\n", ndivs, br_elapsed(&t0));

    r = ndivs ? br_split(c, idx, divs, ndivs) : BR_NOSPLIT;

    for (i = 0; i < ndivs; i++)
        mpz_clear(divs[i]);
    free(divs);
    mpz_clear(C);
    mpz_clear(rem);
    return r;
}

// ECM on comps[idx] through levels [0, nlev) (optionally only those below
// max_digits).  BR_OK if it split (possibly into a reject/ok state), BR_NOSPLIT
// if nothing was found.
static int br_ecm(brill_ctx_t* c, int idx, double max_digits)
{
    int l, r;
    for (l = 0; l < c->nlev; l++)
    {
        uint32_t todo;
        if ((max_digits > 0) && ((c->lev_digits[l] >= c->d) || (c->lev_digits[l] > max_digits)))
            break;
        todo = c->lev_curves[l];
        while (todo > 0)
        {
            uint32_t n = (todo < c->p->ecm_batch) ? todo : c->p->ecm_batch;
            static char stage[32];
            snprintf(stage, sizeof(stage), "ecm t%d", c->lev_digits[l]);
            c->stage = stage;
            r = br_run(c, idx, M_ECM, c->lev_B1[l], n);
            todo -= n;
            if (r != BR_NOSPLIT)
                return r;
        }
    }
    return BR_NOSPLIT;
}

static int br_min_index(brill_ctx_t* c)
{
    int i, m = 0;
    for (i = 1; i < c->nc; i++)
        if (mpz_cmp(c->comps[i], c->comps[m]) < 0)
            m = i;
    return m;
}

static brill_result_e br_test(brill_ctx_t* c, mpz_t N)
{
    int r;

    c->np = 0;
    c->nc = 0;
    if (c->why)
        c->why[0] = '\0';

    c->stage = "prp/size";
    if ((r = br_absorb(c, N, 1)) != BR_OK)
        return BRILL_REJECT;

    while (c->nc > 0)
    {
        int idx = br_min_index(c);
        int jmin, jmax, nd = gmp_base10(c->comps[idx]);
        br_jrange(c, c->comps[idx], &jmin, &jmax);

        if (nd < c->p->small_digits)
        {
            // small: just factor it
            c->stage = "factor";
            r = br_run(c, idx, M_FACTOR, 0, 0);
            if (r == BR_NOSPLIT)
            {
                br_why(c, "factor() did not split a small piece", NULL);
                return BRILL_UNRESOLVED;
            }
        }
        else if (jmax == 2)
        {
            // final split: short pretest, then siqs/nfs
            r = br_ecm(c, idx, c->p->pretest * nd);
            if (r == BR_NOSPLIT)
            {
                int m = (nd <= c->p->siqs_max) ? M_SIQS : M_NFS;
                c->stage = method_name[m];
                r = br_run(c, idx, m, 0, 0);
                if (r == BR_NOSPLIT)
                {
                    br_why(c, "siqs/nfs did not split the final piece", NULL);
                    return BRILL_UNRESOLVED;
                }
            }
        }
        else
        {
            // need a d-digit factor out of a piece holding >= 3 primes
            r = br_ecm(c, idx, 0);
            if (r == BR_NOSPLIT)
            {
                if (c->p->on_fail)
                {
                    c->stage = "factor";
                    r = br_run(c, idx, M_FACTOR, 0, 0);
                }
                if (r == BR_NOSPLIT)
                {
                    if (c->why)
                        snprintf(c->why, 128, "ECM found no factor of C%d (needs %d+ primes)", nd, jmin);
                    return BRILL_UNRESOLVED;
                }
            }
        }

        if (r == BR_REJECT)
            return BRILL_REJECT;
    }

    return (c->np == c->k) ? BRILL_FOUND : BRILL_REJECT;
}

// ======================================================================
// context setup
// ======================================================================

static void br_ctx_init(brill_ctx_t* c, fact_obj_t* fobj, brilliant_params_t* p, int d)
{
    int j, l;
    memset(c, 0, sizeof(*c));
    c->fobj = fobj;
    c->p = p;
    c->k = p->k;
    c->d = d;
    c->cap = 2 * p->k + 8;
    c->vflag = fobj->VFLAG;
    c->inner_vflag = (fobj->VFLAG >= 3) ? fobj->VFLAG - 3 : -1;

    mpz_init(c->lo);
    mpz_init(c->hi);
    mpz_ui_pow_ui(c->lo, 10, d - 1);
    mpz_ui_pow_ui(c->hi, 10, d);
    mpz_sub_ui(c->hi, c->hi, 1);

    c->lopow = (mpz_t*)malloc((p->k + 1) * sizeof(mpz_t));
    c->hipow = (mpz_t*)malloc((p->k + 1) * sizeof(mpz_t));
    for (j = 0; j <= p->k; j++)
    {
        mpz_init(c->lopow[j]);
        mpz_init(c->hipow[j]);
        mpz_pow_ui(c->lopow[j], c->lo, j);
        mpz_pow_ui(c->hipow[j], c->hi, j);
    }
    c->primes = (mpz_t*)malloc(c->cap * sizeof(mpz_t));
    c->comps = (mpz_t*)malloc(c->cap * sizeof(mpz_t));
    for (j = 0; j < c->cap; j++)
    {
        mpz_init(c->primes[j]);
        mpz_init(c->comps[j]);
    }

    // ECM schedule
    c->nlev = 0;
    for (l = 0; l < BR_NLEVELS; l++)
    {
        int last = (br_levels[l].digits >= d);
        double x = p->ecm_mult * (last ? p->ecm_final : 1.0);
        c->lev_digits[c->nlev] = br_levels[l].digits;
        c->lev_B1[c->nlev] = br_levels[l].B1;
        c->lev_curves[c->nlev] = (uint32_t)MAX(1.0, br_levels[l].curves * x + 0.5);
        c->nlev++;
        if (last)
            break;
    }
    if (br_levels[c->nlev - 1].digits < d)
    {
        // d beyond the table: top level gets the final multiplier
        c->lev_curves[c->nlev - 1] = (uint32_t)MAX(1.0,
            br_levels[c->nlev - 1].curves * p->ecm_mult * p->ecm_final + 0.5);
        printf("brilliant: warning: d = %d exceeds the ECM table, final level is t%d\n",
            d, c->lev_digits[c->nlev - 1]);
    }
}

static void br_ctx_free(brill_ctx_t* c)
{
    int j;
    for (j = 0; j <= c->k; j++)
    {
        mpz_clear(c->lopow[j]);
        mpz_clear(c->hipow[j]);
    }
    for (j = 0; j < c->cap; j++)
    {
        mpz_clear(c->primes[j]);
        mpz_clear(c->comps[j]);
    }
    free(c->lopow);
    free(c->hipow);
    free(c->primes);
    free(c->comps);
    mpz_clear(c->lo);
    mpz_clear(c->hi);
}

// save / restore the fobj settings we change
typedef struct
{
    uint64_t B1, B2;
    int stg2_is_default;
    uint32_t num_curves;
    int VFLAG, LOGFLAG;
} br_saved_t;

static void br_save(fact_obj_t* fobj, br_saved_t* s, int inner_vflag)
{
    s->B1 = fobj->ecm_obj.B1;
    s->B2 = fobj->ecm_obj.B2;
    s->stg2_is_default = fobj->ecm_obj.stg2_is_default;
    s->num_curves = fobj->ecm_obj.num_curves;
    s->VFLAG = fobj->VFLAG;
    s->LOGFLAG = fobj->LOGFLAG;
    fobj->VFLAG = inner_vflag;
    if (inner_vflag < 0)
        fobj->LOGFLAG = 0;      // one factor.log entry per ecm batch is too much
}

static void br_restore(fact_obj_t* fobj, br_saved_t* s)
{
    fobj->ecm_obj.B1 = s->B1;
    fobj->ecm_obj.B2 = s->B2;
    fobj->ecm_obj.stg2_is_default = s->stg2_is_default;
    fobj->ecm_obj.num_curves = s->num_curves;
    fobj->VFLAG = s->VFLAG;
    fobj->LOGFLAG = s->LOGFLAG;
}

// ======================================================================
// public: test one number
// ======================================================================

brill_result_e brilliant_test(fact_obj_t* fobj, brilliant_params_t* p,
    mpz_t N, int d, mpz_t* factors, char* why)
{
    brill_ctx_t c;
    br_saved_t s;
    brill_result_e r;
    int i;

    br_ctx_init(&c, fobj, p, d);
    c.why = why;
    br_save(fobj, &s, c.inner_vflag);
    r = br_test(&c, N);
    br_restore(fobj, &s);

    if ((r == BRILL_FOUND) && (factors != NULL))
    {
        // sorted
        for (i = 0; i < c.k; i++)
        {
            int j;
            for (j = i + 1; j < c.k; j++)
                if (mpz_cmp(c.primes[j], c.primes[i]) < 0)
                    mpz_swap(c.primes[i], c.primes[j]);
            mpz_set(factors[i], c.primes[i]);
        }
    }
    br_ctx_free(&c);
    return r;
}

// ======================================================================
// public: search
// ======================================================================

static uint32_t* br_sieve_primes(uint32_t B, uint32_t* np)
{
    uint8_t* comp = (uint8_t*)calloc((size_t)B + 1, 1);
    uint32_t* pr;
    uint32_t i, n = 0;
    uint64_t j;

    for (i = 2; (uint64_t)i * i <= B; i++)
        if (!comp[i])
            for (j = (uint64_t)i * i; j <= B; j += i)
                comp[j] = 1;
    for (i = 2; i < B; i++)
        if (!comp[i])
            n++;
    pr = (uint32_t*)malloc(((size_t)n + 1) * sizeof(uint32_t));
    n = 0;
    for (i = 2; i < B; i++)
        if (!comp[i])
            pr[n++] = i;
    free(comp);
    *np = n;
    return pr;
}

static void br_append(const char* fname, const char* line)
{
    FILE* f;
    if ((fname == NULL) || (fname[0] == '\0'))
        return;
    f = fopen(fname, "a");
    if (f == NULL)
    {
        printf("brilliant: could not open %s for appending\n", fname);
        return;
    }
    fprintf(f, "%s\n", line);
    fclose(f);
}

// N relative to the mode's reference power of 10, e.g. "10^61-8399"
static void br_offset_str(char* buf, size_t len, mpz_t N, mpz_t ref, int refexp)
{
    mpz_t t;
    char* s;
    mpz_init(t);
    mpz_sub(t, N, ref);
    s = mpz_get_str(NULL, 10, t);
    snprintf(buf, len, "10^%d%s%s", refexp, (mpz_sgn(t) >= 0) ? "+" : "", s);
    free(s);
    mpz_clear(t);
}

int brilliant_search(fact_obj_t* fobj, brilliant_params_t* p, mpz_t result)
{
    int k = p->k, D = p->D, d, found = 0, down = (p->mode != 0), done = 0;
    mpz_t Dlo, Dhi, pmin, pmax, lo_N, hi_N, cur, base, N, t, ref;
    uint32_t B, nsp, *sp, W, i;
    uint8_t* alive;
    uint64_t tested = 0, n_sieved = 0, n_prp = 0, n_rej = 0, n_unres = 0;
    brill_ctx_t c;
    br_saved_t s;
    struct timeval t_start, t_report;
    char why[160], offs[64], *line;
    int refexp;

    mpz_set_ui(result, 0);
    if ((k < 2) || (D < k))
    {
        printf("brilliant: need k >= 2 and D >= k\n");
        return 0;
    }

    d = (D + k - 1) / k;
    mpz_inits(Dlo, Dhi, pmin, pmax, lo_N, hi_N, cur, base, N, t, ref, NULL);
    mpz_ui_pow_ui(Dlo, 10, D - 1);
    mpz_ui_pow_ui(Dhi, 10, D);
    mpz_sub_ui(Dhi, Dhi, 1);

    // smallest / largest d-digit primes
    mpz_ui_pow_ui(t, 10, d - 1);
    mpz_sub_ui(t, t, 1);
    mpz_nextprime(pmin, t);
    mpz_ui_pow_ui(pmax, 10, d);
    do { mpz_sub_ui(pmax, pmax, 1); } while (!mpz_probab_prime_p(pmax, 30));

    gmp_printf("brilliant: %d-brilliant, %d digits, %s -> factors must be P%d (%Zd .. %Zd)\n",
        k, D, down ? "maximal" : "minimal", d, pmin, pmax);

    // trivial answers: extreme d-digit prime to the k-th power lands in range
    if (mpz_sgn(p->start) == 0)
    {
        mpz_pow_ui(t, down ? pmax : pmin, k);
        if ((mpz_cmp(t, Dlo) >= 0) && (mpz_cmp(t, Dhi) <= 0))
        {
            gmp_printf("brilliant: trivial %s: %Zd^%d = %Zd\n",
                down ? "maximum" : "minimum", down ? pmax : pmin, k, t);
            mpz_set(result, t);
            mpz_clears(Dlo, Dhi, pmin, pmax, lo_N, hi_N, cur, base, N, t, ref, NULL);
            return 1;
        }
    }

    mpz_pow_ui(lo_N, pmin, k);
    if (mpz_cmp(lo_N, Dlo) < 0) mpz_set(lo_N, Dlo);
    mpz_pow_ui(hi_N, pmax, k);
    if (mpz_cmp(hi_N, Dhi) > 0) mpz_set(hi_N, Dhi);
    if (mpz_cmp(lo_N, hi_N) > 0)
    {
        printf("brilliant: no %d-brilliant numbers have %d digits\n", k, D);
        mpz_clears(Dlo, Dhi, pmin, pmax, lo_N, hi_N, cur, base, N, t, ref, NULL);
        return 0;
    }

    if (mpz_sgn(p->start) != 0)
        mpz_set(cur, p->start);
    else
        mpz_set(cur, down ? hi_N : lo_N);

    // reference for printing offsets: 10^(D-1) going up, 10^D going down
    refexp = down ? D : D - 1;
    mpz_ui_pow_ui(ref, 10, refexp);

    // sieve primes
    mpz_ui_pow_ui(t, 10, d - 1);
    B = p->sieve_bound;
    if (mpz_cmp_ui(t, B) <= 0)
        B = (uint32_t)mpz_get_ui(t) - 1;
    sp = br_sieve_primes(B, &nsp);
    alive = (uint8_t*)malloc(p->window);

    br_ctx_init(&c, fobj, p, d);
    c.why = why;
    printf("brilliant: sieve bound %u (%u primes), window %u, ECM schedule:", B, nsp, p->window);
    for (i = 0; i < (uint32_t)c.nlev; i++)
        printf(" t%d:%u@%" PRIu64, c.lev_digits[i], c.lev_curves[i], c.lev_B1[i]);
    printf("\n");
    br_save(fobj, &s, c.inner_vflag);

    gettimeofday(&t_start, NULL);
    t_report = t_start;

    while (!done && (mpz_cmp(cur, lo_N) >= 0) && (mpz_cmp(cur, hi_N) <= 0))
    {
        uint32_t idx, j;

        // window [base, base+W)
        if (!down)
        {
            mpz_set(base, cur);
            mpz_sub(t, hi_N, cur);
            mpz_add_ui(t, t, 1);
        }
        else
        {
            mpz_sub(t, cur, lo_N);
            mpz_add_ui(t, t, 1);
        }
        W = (mpz_cmp_ui(t, p->window) < 0) ? (uint32_t)mpz_get_ui(t) : p->window;
        if (down)
        {
            mpz_sub_ui(base, cur, W - 1);
        }

        memset(alive, 1, W);
        for (i = 0; i < nsp; i++)
        {
            uint32_t pr = sp[i];
            uint32_t r = (uint32_t)mpz_fdiv_ui(base, pr);
            uint64_t off = r ? (uint64_t)(pr - r) : 0;
            for (; off < W; off += pr)
                alive[off] = 0;
        }
        for (i = 0; i < W; i++)
            n_sieved += !alive[i];

        for (j = 0; (j < W) && !done; j++)
        {
            brill_result_e r;
            idx = down ? (W - 1 - j) : j;
            if (!alive[idx])
                continue;

            mpz_add_ui(N, base, idx);
            if (is_mpz_prp(N, fobj->NUM_WITNESSES))
            {
                n_prp++;
                continue;
            }

            tested++;
            r = br_test(&c, N);

            if (r == BRILL_FOUND)
            {
                size_t len = (size_t)(k + 1) * (gmp_base10(N) + 8) + 64;
                char* pos;
                int f;

                for (f = 0; f < k; f++)
                {
                    int g;
                    for (g = f + 1; g < k; g++)
                        if (mpz_cmp(c.primes[g], c.primes[f]) < 0)
                            mpz_swap(c.primes[f], c.primes[g]);
                }
                line = (char*)malloc(len);
                pos = line;
                pos += gmp_sprintf(pos, "%Zd = ", N);
                for (f = 0; f < k; f++)
                    pos += gmp_sprintf(pos, (f ? " * %Zd" : "%Zd"), c.primes[f]);

                br_offset_str(offs, sizeof(offs), N, ref, refexp);
                printf("brilliant: FOUND %d-brilliant C%d (%s): %s\n", k, D, offs, line);
                br_append(p->found_file, line);
                free(line);
                mpz_set(result, N);
                found++;
                if (found >= p->count)
                    done = 1;
            }
            else if (r == BRILL_UNRESOLVED)
            {
                n_unres++;
                br_offset_str(offs, sizeof(offs), N, ref, refexp);
                printf("brilliant: UNRESOLVED %s: %s\n", offs, why);
                line = (char*)malloc((size_t)gmp_base10(N) + 200);
                gmp_sprintf(line, "%Zd : %s", N, why);
                br_append(p->unresolved_file, line);
                free(line);
            }
            else
            {
                n_rej++;
                if (c.vflag >= 1)
                {
                    br_offset_str(offs, sizeof(offs), N, ref, refexp);
                    printf("brilliant: %s rejected at %s: %s\n", offs, c.stage, why);
                }
            }

            if ((p->max_candidates > 0) && (tested >= p->max_candidates))
                done = 1;

            if (done || (br_elapsed(&t_report) > p->report_seconds))
            {
                char* sN;
                gettimeofday(&t_report, NULL);
                br_offset_str(offs, sizeof(offs), N, ref, refexp);
                printf("brilliant: [%1.0f s] at %s: tested %" PRIu64 ", rejected %" PRIu64
                    ", unresolved %" PRIu64 ", found %d; sieved out %" PRIu64 ", prp %" PRIu64
                    "; %" PRIu64 " method calls (%1.0f s)\n",
                    br_elapsed(&t_start), offs, tested, n_rej, n_unres, found,
                    n_sieved, n_prp, c.method_calls, c.method_time);
                sN = mpz_get_str(NULL, 10, N);
                printf("brilliant: resume with start = %s\n", sN);
                free(sN);
                fflush(stdout);
            }
        }

        // next window
        if (!down)
            mpz_add_ui(cur, base, W);
        else
            mpz_sub_ui(cur, base, 1);
    }

    if (!done)
        printf("brilliant: search range exhausted, %d found\n", found);

    br_restore(fobj, &s);
    free(alive);
    free(sp);
    br_ctx_free(&c);
    mpz_clears(Dlo, Dhi, pmin, pmax, lo_N, hi_N, cur, base, N, t, ref, NULL);
    return found;
}
