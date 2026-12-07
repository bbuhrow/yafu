/*----------------------------------------------------------------------------
 * hittmeir_siqs.c
 *
 * A clean, standalone C implementation of M. Hittmeir's "Smooth Subsum Search"
 * (SSS) factorization algorithm (arXiv:2301.10529v2, July 2023).
 *
 * This file is DELIBERATELY SEPARATE from yafu's SIQS.  SSS is a Dixon-type
 * method just like the Quadratic Sieve, but it replaces sieving with a
 * collision search over affine transforms of the polynomial roots.  The goal
 * here is a faithful, self-contained implementation that can be benchmarked
 * fairly against yafu's SIQS without entangling the two codebases.
 *
 * What we reuse from yafu (per the project's intent -- arithmetic building
 * blocks only, not the SIQS machinery):
 *   - ysieve      : soe_init / soe_wrapper / soe_finalize   (factor-base primes)
 *   - arith/limb  : ShanksTonelli_1                         (sqrt of N mod p)
 *   - ytools      : lcg_rand_*                              (RNG for index pick)
 *   - GMP                                                   (all bignum work)
 *   - factor list : add_to_factor_list                     (report results)
 *
 * Everything else -- the CRT precompute (Gamma_i/delta_i), the search()
 * collision core, Bernstein's batch-smoothness remainder tree, the GF(2)
 * linear algebra, and the final square-root / gcd extraction -- is implemented
 * here from the paper so the algorithm stands on its own.
 *
 * ------------------------------------------------------------------------
 * PAPER -> CODE MAP  (Hittmeir Section 3)
 * ------------------------------------------------------------------------
 *   f(x) = (x + H)^2 - N,  H = ceil(sqrt(N)).     (x+H)^2 == f(x)  (mod N)
 *
 *   Factor base   F : odd primes p < B with (N|p)=1.          |F| = m
 *   Small base    S : the n smallest primes of F, n ~ m/5.
 *   mu              : product of the primes in S.
 *   For p in F: roots s_{p,1}, s_{p,2} of f mod p, i.e. (+-sqrt(N) - H) mod p.
 *
 *   Precompute (once):
 *     nu_i    = (mu/p_i)^{-1} mod p_i                         (i over S)
 *     Gamma_i = (mu/p_i) * nu_i            (an integer; == (M/p_i)c_i mod M)
 *     delta_i = Gamma_i * (s_{i,2} - s_{i,1})   (switch root 1<->2 by +-delta)
 *
 *   search(k,R,P):                                            (this is hsss_search)
 *     1  pick k random indices I subset {0..n-1}
 *     2  M = prod_{i in I} p_i
 *     3  mu_p := M^{-1} mod p  for all p in F\S
 *     4  x = (sum_{i in I} Gamma_i * s_{i,1}) mod M           (base vector x_i=1)
 *     5  for i in I:
 *     6    x = (x + delta_i) mod M ; build list B
 *     7    for p in F\S:
 *     8      r_k = (s_{p,k} - x) * mu_p mod p     (k=1,2)
 *     9      store (p,r1,r2) in B
 *    10    C = {}
 *    11    for each prime q | M:
 *    12      if q == p_i: continue
 *    13      m = M/q
 *    14      for p in F\S:  kappa_k = q*r_k mod p
 *    16        tally kappa1, kappa1-p, kappa2, kappa2-p
 *    17      for each kappa with count >= 3:
 *    18        xt = x + kappa*m ; candidate value f(xt)/m -> C
 *    19    smooth_batch(F,C) -> cofactors g
 *    20-22 g==1 -> full relation R ; 1<g<128*p_m -> partial P
 *
 *   Then: linear algebra over GF(2) on the relation exponent vectors, and for
 *   each null-space dependency form X=prod(xt+H), Y=sqrt(prod f(xt)) and test
 *   gcd(X-Y, N).
 *
 * NOTE ON SCOPE:
 *   This factors end-to-end (verified on 18/22/33-digit semiprimes).
 *   - A Knuth-Schroeppel multiplier (reused from SIQS) is applied: we factor
 *     k*N internally and reduce the final gcd modulo N to strip k back out.
 *   - Full relations are handled end-to-end.
 *   - Partials carry one OR two large primes.  smooth_batch strips factor-base
 *     primes from each candidate via a Bernstein remainder tree; the surviving
 *     cofactor g is classified full (g==1), single large prime (g<=lpmax),
 *     or -- if lpmax<g<=lpmax^2 and composite -- split with microecm into a
 *     double large prime (both factors <=lpmax).  Larger residues are discarded.
 *   - Large primes are carried as extra GF(2) columns (one per distinct lp), so
 *     a null-space dependency cancels them automatically: no explicit cycles.
 *   - Linear algebra is a bit-packed GF(2) Gaussian null-space.  This is more
 *     than adequate for the factor-base sizes in the small/mid comparison
 *     range (Table 1).  For large m, swap in block Lanczos -- see TODO(LA).
 *
 *   Invoke from the CLI as  hsss(N).
 *--------------------------------------------------------------------------*/

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <inttypes.h>

#include "factor.h"
#include "qs.h"
#include "ytools.h"
#include "gmp_xface.h"
#include "gmp_u64_xface.h"  /* uint64_2gmp (portable 64-bit mpz set)        */
#include "arith.h"          /* for ShanksTonelli_1 via limb layer, mpz_get_64 */
#include "soe.h"
#include "microecm.h"       /* getfactor_uecm : split double-large-prime cofactors */

#ifdef __cplusplus
extern "C" {
#endif
void ShanksTonelli_1(uint64_t a, uint64_t p, uint64_t *sq);
#ifdef __cplusplus
}
#endif

/* ----- tunables ---------------------------------------------------------- */
#define HSSS_K_DEFAULT      6      /* k random indices per global search      */
#define HSSS_COLLIDE_MIN    3      /* a kappa must occur this many times      */
#define HSSS_LP_MULT        128    /* large-prime bound = HSSS_LP_MULT * p_m  */
#define HSSS_USE_DLP        0      /* double-large-prime relations: net-NEGATIVE
                                    * at 44-60 digits (microecm splitting cost
                                    * and the flood of singleton large primes
                                    * outweigh the ~5% fewer searches).  Kept as
                                    * a runtime knob (env HSSS_DLP=1) for large-m
                                    * experiments where gather dominates more.  */
#define HSSS_EXTRA_RELS     64     /* relations beyond |F| before LA          */
#define HSSS_USE_MULTIPLIER 1      /* Knuth-Schroeppel multiplier: clear win   */

/* ----- factor base ------------------------------------------------------- */
typedef struct {
    uint32_t  m;          /* |F|                                             */
    uint32_t  n;          /* |S| (first n entries are the small factor base) */
    uint32_t *p;          /* F primes            [m]                         */
    uint32_t *s1;         /* root 1 of f mod p   [m]  = ( t - H) mod p       */
    uint32_t *s2;         /* root 2 of f mod p   [m]  = (-t - H) mod p       */
    double   *logp;       /* natural log of p    [m]  (candidate screening)  */
    mpz_t     mu;         /* product of S primes                             */
    mpz_t    *Gamma;      /* Gamma_i             [n]                         */
    mpz_t    *delta;      /* delta_i             [n]                         */
    uint32_t  B;          /* smoothness bound = largest F prime              */
} hsss_fb_t;

/* ----- a collected relation --------------------------------------------- */
/* We store the argument x~ (so X = x~ + H) and the single large prime (1 if
 * the relation is full).  The exponent vector over F is recomputed by trial
 * division at LA build time to keep per-relation storage small.             */
typedef struct {
    mpz_t    x;           /* the argument x~ (full precision)                */
    uint64_t lp1;         /* large prime 1 (1 = none)                        */
    uint64_t lp2;         /* large prime 2 (1 = none; lp1==lp2==1 => full)   */
} hsss_rel_t;

typedef struct {
    hsss_rel_t *r;
    uint32_t    num;
    uint32_t    alloc;
} hsss_rel_list_t;

/* ----- global config ----------------------------------------------------- */
typedef struct {
    mpz_t      N;         /* number to factor, multiplier-adjusted (= mult*Norig) */
    mpz_t      Norig;     /* the original input N (what we report factors of) */
    uint32_t   mult;      /* Knuth-Schroeppel multiplier k (1 if none)       */
    mpz_t      H;         /* ceil(sqrt(N))                                   */
    hsss_fb_t  fb;
    int        k;         /* search parameter                                */
    int        use_dlp;   /* keep double-large-prime relations               */
    int        vflag;
    uint64_t   rng;       /* lcg state                                       */
} hsss_conf_t;

/* ----- light profiling of the search sub-phases -------------------------- */
typedef struct {
    double   t_inv;       /* step 3: M^-1 mod p for all p in F\S             */
    double   t_root;      /* steps 6-9: build the r1/r2 list B               */
    double   t_collide;   /* steps 11-18: kappa gen, collision scan, cands   */
    double   t_smooth;    /* step 19: smooth_batch classification            */
    uint64_t n_cand;      /* total smoothness candidates generated           */
    uint64_t n_full;      /* full relations found                            */
    uint64_t n_1lp;       /* single-large-prime partials found               */
    uint64_t n_2lp;       /* double-large-prime partials found               */
    uint64_t n_uecm;      /* getfactor_uecm calls (DLP cofactor splits)      */
} hsss_prof_t;

/* ----- reusable collision scratch (direct-address tally) ----------------- *
 * kappa = q*r mod p lies in (-p, p) once both the k and k-p representatives
 * are considered, so every kappa over all p in F\S falls in (-B, B).  We tally
 * occurrences in cnt[kappa + off] (off = B) instead of sorting.  To avoid
 * re-zeroing the whole (2B+1)-wide array for every (i,q) pair, we record the
 * indices we touched and clear only those afterwards.                        */
typedef struct {
    uint32_t *cnt;        /* [span] occurrence counts, 0 between (i,q) pairs  */
    uint32_t *touched;    /* [4*nlarge] distinct indices touched this pair    */
    int64_t  *kappa;      /* [4*nlarge] kappas that reached HSSS_COLLIDE_MIN  */
    uint32_t  off;        /* index offset (= B)                               */
    uint32_t  span;       /* 2*B + 1                                          */
} hsss_scratch_t;

/* ----- candidate batch --------------------------------------------------- *
 * smooth_batch has a fixed per-call cost (product tree build + the one big
 * Fprod reduction at the root).  Accumulating candidates from many searches
 * and testing them in one larger batch amortizes that cost, and -- once the
 * batch product exceeds Fprod -- turns the root reduction into a no-op.       */
#define HSSS_BATCH_CAP 262144u    /* hard memory cap on pending candidates     */

typedef struct {
    mpz_t   *v;           /* candidate values f(xt)/(M/q)                     */
    mpz_t   *x;           /* the arguments xt (kept for the relation)         */
    mpz_t   *g;           /* smooth-free cofactors (smooth_batch output)      */
    uint32_t cnt, alloc;
    uint64_t bits;        /* approx sum of candidate bit-lengths (product sz) */
} hsss_batch_t;

static void hsss_batch_init(hsss_batch_t *b, uint32_t alloc) {
    uint32_t i;
    b->cnt = 0; b->alloc = alloc; b->bits = 0;
    b->v = (mpz_t *)malloc(alloc * sizeof(mpz_t));
    b->x = (mpz_t *)malloc(alloc * sizeof(mpz_t));
    b->g = (mpz_t *)malloc(alloc * sizeof(mpz_t));
    for (i = 0; i < alloc; i++) mpz_inits(b->v[i], b->x[i], b->g[i], NULL);
}
static void hsss_batch_add(hsss_batch_t *b, mpz_t val, mpz_t xt) {
    if (b->cnt == b->alloc) {
        uint32_t i, old = b->alloc; b->alloc *= 2;
        b->v = (mpz_t *)realloc(b->v, b->alloc * sizeof(mpz_t));
        b->x = (mpz_t *)realloc(b->x, b->alloc * sizeof(mpz_t));
        b->g = (mpz_t *)realloc(b->g, b->alloc * sizeof(mpz_t));
        for (i = old; i < b->alloc; i++) mpz_inits(b->v[i], b->x[i], b->g[i], NULL);
    }
    mpz_set(b->v[b->cnt], val);
    mpz_set(b->x[b->cnt], xt);
    b->bits += mpz_sizeinbase(val, 2);
    b->cnt++;
}
static void hsss_batch_free(hsss_batch_t *b) {
    uint32_t i;
    for (i = 0; i < b->alloc; i++) mpz_clears(b->v[i], b->x[i], b->g[i], NULL);
    free(b->v); free(b->x); free(b->g);
}

/* seconds since *t0, then reset *t0 to now */
static double hsss_lap(struct timeval *t0) {
    struct timeval now;
    gettimeofday(&now, NULL);
    double d = ytools_difftime(t0, &now);
    *t0 = now;
    return d;
}

/* ======================================================================== *
 *  small helpers
 * ======================================================================== */

static void rel_list_init(hsss_rel_list_t *L) {
    L->num = 0; L->alloc = 1024;
    L->r = (hsss_rel_t *)malloc(L->alloc * sizeof(hsss_rel_t));
}
static void rel_list_add(hsss_rel_list_t *L, mpz_t x, uint64_t lp1, uint64_t lp2) {
    if (L->num == L->alloc) {
        L->alloc *= 2;
        L->r = (hsss_rel_t *)realloc(L->r, L->alloc * sizeof(hsss_rel_t));
    }
    mpz_init_set(L->r[L->num].x, x);
    L->r[L->num].lp1 = lp1;
    L->r[L->num].lp2 = lp2;
    L->num++;
}
static void rel_list_free(hsss_rel_list_t *L) {
    uint32_t i;
    for (i = 0; i < L->num; i++) mpz_clear(L->r[i].x);
    free(L->r);
}

/* Remove duplicate relations (same argument x~).  SSS regenerates the same
 * collision across searches, and a duplicated partial would otherwise pair with
 * itself into a trivial cycle (f(x)^2 is a square -> X==Y -> trivial gcd),
 * inflating the cycle count with useless dependencies.  Sorts by x~ and keeps
 * one of each.  mpz_t is moved by struct assignment (ownership transfers; the
 * source slot is left stale and never cleared again). */
static hsss_rel_list_t *g_hsss_sortR;
static int hsss_cmp_relx(const void *A, const void *B) {
    uint32_t a = *(const uint32_t *)A, b = *(const uint32_t *)B;
    return mpz_cmp(g_hsss_sortR->r[a].x, g_hsss_sortR->r[b].x);
}
static void hsss_dedup_rels(hsss_rel_list_t *L) {
    if (L->num < 2) return;
    uint32_t *idx  = (uint32_t *)malloc(L->num * sizeof(uint32_t));
    char     *keep = (char *)calloc(L->num, 1);
    uint32_t i, w = 0;
    for (i = 0; i < L->num; i++) idx[i] = i;
    g_hsss_sortR = L;
    qsort(idx, L->num, sizeof(uint32_t), hsss_cmp_relx);
    keep[idx[0]] = 1;
    for (i = 1; i < L->num; i++)
        keep[idx[i]] = (char)(mpz_cmp(L->r[idx[i]].x, L->r[idx[i - 1]].x) != 0);
    for (i = 0; i < L->num; i++) {
        if (keep[i]) { if (w != i) L->r[w] = L->r[i]; w++; }
        else         mpz_clear(L->r[i].x);           /* drop duplicate          */
    }
    L->num = w;
    free(idx); free(keep);
}

/* f(x) = (x+H)^2 - N  -> out */
static void hsss_f(mpz_t out, mpz_t x, hsss_conf_t *c) {
    mpz_add(out, x, c->H);
    mpz_mul(out, out, out);
    mpz_sub(out, out, c->N);
}

/* ======================================================================== *
 *  (i),(ii) build F, S, and the roots of f mod p
 * ======================================================================== */
static int hsss_build_fb(hsss_conf_t *c, uint32_t m_target, uint32_t n_target)
{
    hsss_fb_t *fb = &c->fb;
    soe_staticdata_t *sdata = soe_init(0, 1, 32768);
    uint64_t numfound = 0;

    /* We keep roughly the first m primes with (N|p)=1; since ~half of all
     * primes are quadratic residues, generate on the order of 4*m primes so
     * enough survive the filter.  NB: soe_wrapper must be given a reasonably
     * large highlimit -- it only munmap()s its prime buffer, and for tiny
     * ranges that buffer is never mmap()ed (leading to an invalid free), so we
     * size the range generously up front rather than growing from a small
     * value. */
    uint64_t need = (uint64_t)m_target * 4 + 200;
    double nd = (double)need;
    uint64_t hi = (uint64_t)(nd * (log(nd) + log(log(nd)) + 2.0) * 1.3) + 1000;
    if (hi < 100000) hi = 100000;

    uint64_t *primes = soe_wrapper(sdata, 0, hi, 0, &numfound, 0, 0);
    while (numfound < need) {
        /* rare: re-init a fresh sieve on a larger range (avoids freeing a
         * buffer the previous sieve still references) */
        free(primes);
        soe_finalize(sdata);
        hi *= 2;
        sdata = soe_init(0, 1, 32768);
        primes = soe_wrapper(sdata, 0, hi, 0, &numfound, 0, 0);
    }

    fb->p    = (uint32_t *)malloc(m_target * sizeof(uint32_t));
    fb->s1   = (uint32_t *)malloc(m_target * sizeof(uint32_t));
    fb->s2   = (uint32_t *)malloc(m_target * sizeof(uint32_t));
    fb->logp = (double  *)malloc(m_target * sizeof(double));

    uint32_t cnt = 0;
    uint64_t i;
    for (i = 0; i < numfound && cnt < m_target; i++) {
        uint32_t p = (uint32_t)primes[i];
        if (p == 2) continue;                        /* keep F odd (paper)   */
        uint32_t nmodp = (uint32_t)mpz_fdiv_ui(c->N, p);  /* c->N = mult*Norig */
        if (nmodp == 0) {
            /* p | kN.  If p divides the multiplier k, that is expected: kN
             * then has the single (double) root x == -H mod p, so include p
             * in F as a one-root prime (ShanksTonelli(0)=0 gives s1==s2).
             * Otherwise p is a genuine factor of the original N. */
            if (c->mult % p != 0) {
                free(primes);
                soe_finalize(sdata);
                return -(int)p;                      /* signal to caller     */
            }
            /* p | k: single (double) root, sqrt(0)=0 -> s1==s2==(-H mod p).
             * Do NOT call ShanksTonelli_1 here: it loops forever on a==0.    */
        }
        else if (mpz_kronecker_ui(c->N, p) != 1) continue;/* need (kN|p)=1   */

        /* t = sqrt(kN) mod p ; roots of f are (+-t - H) mod p */
        uint64_t t = 0;
        if (nmodp != 0)
            ShanksTonelli_1((uint64_t)nmodp, (uint64_t)p, &t);
        int64_t Hmodp = (int64_t)mpz_fdiv_ui(c->H, p);
        int64_t r1 = ((int64_t)t - Hmodp) % (int64_t)p; if (r1 < 0) r1 += p;
        int64_t r2 = ((int64_t)(p - t % p) - Hmodp) % (int64_t)p; if (r2 < 0) r2 += p;

        fb->p[cnt]    = p;
        fb->s1[cnt]   = (uint32_t)r1;
        fb->s2[cnt]   = (uint32_t)r2;
        fb->logp[cnt] = log((double)p);
        cnt++;
    }
    free(primes);
    soe_finalize(sdata);

    fb->m = cnt;
    fb->n = (n_target < cnt) ? n_target : (cnt / 5);
    if (fb->n == 0) fb->n = 1;
    fb->B = fb->p[cnt - 1];
    return 0;
}

/* ======================================================================== *
 *  (iv),(v) precompute mu, Gamma_i, delta_i
 * ======================================================================== */
static void hsss_precompute(hsss_conf_t *c)
{
    hsss_fb_t *fb = &c->fb;
    uint32_t i;

    mpz_init_set_ui(fb->mu, 1);
    for (i = 0; i < fb->n; i++) mpz_mul_ui(fb->mu, fb->mu, fb->p[i]);

    fb->Gamma = (mpz_t *)malloc(fb->n * sizeof(mpz_t));
    fb->delta = (mpz_t *)malloc(fb->n * sizeof(mpz_t));

    mpz_t q, inv;
    mpz_inits(q, inv, NULL);
    for (i = 0; i < fb->n; i++) {
        uint32_t p = fb->p[i];
        mpz_divexact_ui(q, fb->mu, p);          /* q = mu / p_i              */
        {
            mpz_t pm, base;
            mpz_init_set_ui(pm, p);
            mpz_init_set_ui(base, mpz_fdiv_ui(q, p));
            mpz_invert(inv, base, pm);           /* nu_i = (mu/p_i)^-1 mod p  */
            mpz_clear(pm); mpz_clear(base);
        }
        mpz_init(fb->Gamma[i]);
        mpz_mul(fb->Gamma[i], q, inv);           /* Gamma_i = (mu/p_i)*nu_i   */

        /* delta_i = Gamma_i * (s2 - s1) (reduced mod mu is fine; we reduce
         * mod the live M at use time) */
        mpz_init(fb->delta[i]);
        {
            long diff = (long)fb->s2[i] - (long)fb->s1[i];
            mpz_mul_si(fb->delta[i], fb->Gamma[i], diff);
        }
    }
    mpz_clears(q, inv, NULL);
}

/* ======================================================================== *
 *  smooth_batch : Bernstein batch smoothness via a remainder tree (step 19)
 *
 *  Given candidates v[0..cnt-1] and P = product of all F primes (squarefree),
 *  return in g[i] the F-smooth-free cofactor of |v[i]| -- i.e. |v[i]| with every
 *  factor-base prime divided out (with multiplicity).  g[i]==1 means fully
 *  F-smooth (a full relation); a small g[i] is a partial's large prime.
 *
 *  Method (Bernstein, "How to find smooth parts of integers", Alg 2.1):
 *    1. product tree of the leaves x_i = |v[i]|, root = prod x_i;
 *    2. remainder tree: reduce the huge P once at the root, then descend,
 *       halving the modulus each level, to get z_i = P mod x_i at each leaf
 *       (far cheaper than cnt separate reductions of the huge P);
 *    3. per leaf, raise z_i to the 2^e power mod x_i with 2^e >= bitlen(x_i)
 *       so every prime power p^a || x_i with p|P is captured; then
 *       smooth = gcd(x_i, z_i^(2^e)) and cofactor g_i = x_i / smooth.
 * ======================================================================== */
static void hsss_smooth_batch(mpz_t Fprod, mpz_t *v, mpz_t *g, uint32_t cnt)
{
    uint32_t i, L, j;
    if (cnt == 0) return;

    /* number of tree levels (leaves at level 0, root at nlev-1) */
    uint32_t nlev = 1;
    { uint32_t w = cnt; while (w > 1) { w = (w + 1) / 2; nlev++; } }

    mpz_t  **lev  = (mpz_t  **)malloc(nlev * sizeof(mpz_t *));
    uint32_t *lcnt = (uint32_t *)malloc(nlev * sizeof(uint32_t));

    /* level 0: leaves = |v[i]| (zero entries -> 1 so the tree is well formed) */
    lcnt[0] = cnt;
    lev[0]  = (mpz_t *)malloc(cnt * sizeof(mpz_t));
    for (i = 0; i < cnt; i++) {
        mpz_init(lev[0][i]);
        if (mpz_sgn(v[i]) == 0) mpz_set_ui(lev[0][i], 1);
        else                    mpz_abs(lev[0][i], v[i]);
    }

    /* build product tree upward */
    for (L = 1; L < nlev; L++) {
        uint32_t pc = lcnt[L - 1];
        uint32_t nc = (pc + 1) / 2;
        lcnt[L] = nc;
        lev[L]  = (mpz_t *)malloc(nc * sizeof(mpz_t));
        for (j = 0; j < nc; j++) {
            mpz_init(lev[L][j]);
            if (2 * j + 1 < pc) mpz_mul(lev[L][j], lev[L - 1][2 * j], lev[L - 1][2 * j + 1]);
            else                mpz_set(lev[L][j], lev[L - 1][2 * j]);
        }
    }

    /* remainder tree downward: rem[L][j] = P mod (product of that subtree) */
    mpz_t **rem = (mpz_t **)malloc(nlev * sizeof(mpz_t *));
    rem[nlev - 1] = (mpz_t *)malloc(sizeof(mpz_t));
    mpz_init(rem[nlev - 1][0]);
    mpz_mod(rem[nlev - 1][0], Fprod, lev[nlev - 1][0]);
    for (L = nlev - 1; L > 0; L--) {
        uint32_t cc = lcnt[L - 1];
        rem[L - 1] = (mpz_t *)malloc(cc * sizeof(mpz_t));
        for (j = 0; j < cc; j++) {
            mpz_init(rem[L - 1][j]);
            mpz_mod(rem[L - 1][j], rem[L][j / 2], lev[L - 1][j]);
        }
    }
    /* rem[0][i] = P mod x_i */

    /* per leaf: recover the smooth-free cofactor */
    mpz_t z, sm;
    mpz_inits(z, sm, NULL);
    for (i = 0; i < cnt; i++) {
        if (mpz_sgn(v[i]) == 0) { mpz_set_ui(g[i], 0); continue; }
        mpz_ptr x = lev[0][i];                  /* = |v[i]| */
        mpz_set(z, rem[0][i]);                   /* z = P mod x */
        if (mpz_sgn(z) == 0) {                   /* x | P: squarefree, all in F */
            mpz_set_ui(g[i], 1);
            continue;
        }
        size_t bits = mpz_sizeinbase(x, 2);
        uint32_t e = 0;
        while (((size_t)1 << e) < bits) e++;     /* 2^e >= bitlen(x) >= max exp */
        uint32_t s;
        for (s = 0; s < e; s++) { mpz_mul(z, z, z); mpz_mod(z, z, x); }
        mpz_gcd(sm, x, z);                        /* F-smooth part of x */
        mpz_divexact(g[i], x, sm);                /* cofactor */
    }
    mpz_clears(z, sm, NULL);

    /* free the trees */
    for (L = 0; L < nlev; L++) {
        for (j = 0; j < lcnt[L]; j++) { mpz_clear(lev[L][j]); mpz_clear(rem[L][j]); }
        free(lev[L]); free(rem[L]);
    }
    free(lev); free(rem); free(lcnt);
}

/* Run smooth_batch over the accumulated candidates and classify each, then empty
 * the batch.  hsss_smooth_batch returns g[i], the F-smooth-free cofactor of each
 * candidate value (its factor-base part already stripped, multiplicity included):
 *   g == 1                      -> full relation
 *   1 < g <= lpmax              -> single large prime (prime by construction, as
 *                                  every factor exceeds B and the product <= lpmax)
 *   lpmax < g <= lpmax^2, g     -> double large prime: split g = f*cof with
 *     composite                   microecm; keep iff both f,cof <= lpmax
 *   g > lpmax^2 (or composite    -> discarded (fast, size-based: these would need
 *     with a factor > lpmax)       3+ large primes or a too-large prime)
 * This is the yield win over the old single-LP classification: the Bernstein tree
 * already isolates the smooth part, so the only added cost is a microecm split on
 * the cofactors that survive the size screen. */
static void hsss_flush_batch(hsss_conf_t *c, hsss_batch_t *b, hsss_rel_list_t *R,
                             mpz_t Fprod, uint64_t lpmax, mpz_t lpmax2,
                             hsss_prof_t *prof)
{
    if (b->cnt == 0) return;
    struct timeval tv; gettimeofday(&tv, NULL);
    prof->n_cand += b->cnt;
    hsss_smooth_batch(Fprod, b->v, b->g, b->cnt);
    uint32_t i;
    for (i = 0; i < b->cnt; i++) {
        mpz_ptr g = b->g[i];
        if (mpz_cmp_ui(g, 1) == 0) {
            rel_list_add(R, b->x[i], 1, 1);           /* full                */
            prof->n_full++;
            continue;
        }
        if (mpz_cmp_ui(g, 1) < 0) continue;           /* v==0 sentinel (g=0) */

        if (mpz_cmp_u64(g, lpmax) <= 0) {
            rel_list_add(R, b->x[i], mpz_get_u64(g), 1);   /* 1LP            */
            prof->n_1lp++;
            continue;
        }
        if (c->use_dlp &&
            mpz_cmp(g, lpmax2) <= 0 && mpz_sizeinbase(g, 2) <= 63) {
            if (mpz_probab_prime_p(g, 1)) continue;   /* lone prime too big  */
            uint64_t G   = mpz_get_u64(g);
            uint64_t f   = getfactor_uecm(G, 0, &c->rng);
            prof->n_uecm++;
            if (f <= 1 || f > lpmax) continue;        /* split failed / big  */
            uint64_t cof = G / f;
            if (cof <= 1 || cof > lpmax) continue;    /* other side too big  */
            rel_list_add(R, b->x[i], f, cof);         /* 2LP                 */
            prof->n_2lp++;
            continue;
        }
        /* else: residue too large -- discard */
    }
    b->cnt = 0;
    b->bits = 0;
    prof->t_smooth += hsss_lap(&tv);
}

/* ======================================================================== *
 *  the core search()  (paper steps 1-22)
 * ======================================================================== */
static void hsss_search(hsss_conf_t *c, hsss_batch_t *batch,
                        hsss_prof_t *prof, hsss_scratch_t *sc)
{
    hsss_fb_t *fb = &c->fb;
    uint32_t i, j;
    int kk;
    struct timeval tv;

    /* 1: choose k distinct random indices in [0,n) */
    uint32_t I[64];
    int k = c->k;
    if (k > 63) k = 63;
    for (kk = 0; kk < k; kk++) {
        uint32_t idx; int dup;
        do {
            idx = (uint32_t)lcg_rand_64_range(0, fb->n, &c->rng);
            dup = 0;
            for (j = 0; j < (uint32_t)kk; j++) if (I[j] == idx) { dup = 1; break; }
        } while (dup);
        I[kk] = idx;
    }

    /* 2: M = prod p_i (i in I) */
    mpz_t M, m_over_q, x, xt, km, tmp, cval;
    mpz_inits(M, m_over_q, x, xt, km, tmp, cval, NULL);
    mpz_set_ui(M, 1);
    for (kk = 0; kk < k; kk++) mpz_mul_ui(M, M, fb->p[I[kk]]);

    /* 3: mu_p = M^-1 mod p for all p in F\S  (indices n..m-1) */
    gettimeofday(&tv, NULL);
    uint32_t nlarge = fb->m - fb->n;
    uint32_t *muinv = (uint32_t *)malloc(nlarge * sizeof(uint32_t));
    for (i = fb->n; i < fb->m; i++) {
        uint32_t p = fb->p[i];
        uint32_t Mm = (uint32_t)mpz_fdiv_ui(M, p);
        /* modular inverse of Mm mod p */
        mpz_t a, pm;
        mpz_init_set_ui(a, Mm);
        mpz_init_set_ui(pm, p);
        if (mpz_invert(a, a, pm))
            muinv[i - fb->n] = (uint32_t)mpz_get_ui(a);
        else
            muinv[i - fb->n] = 0;      /* p | M (can't happen: p in F\S) */
        mpz_clear(a); mpz_clear(pm);
    }
    prof->t_inv += hsss_lap(&tv);

    /* 4: x = sum_{i in I} Gamma_i * s1_i  mod M   (base vector x_i = 1) */
    mpz_set_ui(x, 0);
    for (kk = 0; kk < k; kk++) {
        mpz_addmul_ui(x, fb->Gamma[I[kk]], fb->s1[I[kk]]);
    }
    mpz_mod(x, x, M);

    /* scratch: per-large-prime roots r1,r2 (list B) */
    uint32_t *Br1 = (uint32_t *)malloc(nlarge * sizeof(uint32_t));
    uint32_t *Br2 = (uint32_t *)malloc(nlarge * sizeof(uint32_t));

    /* 5: local search over i in I */
    for (kk = 0; kk < k; kk++) {
        uint32_t qi = fb->p[I[kk]];

        /* 6: x += delta_i (mod M)  -> switch index I[kk] from root1 to root2 */
        mpz_add(x, x, fb->delta[I[kk]]);
        mpz_mod(x, x, M);

        /* 7-9: build list B : r_k = (s_{p,k} - x) * mu_p mod p */
        gettimeofday(&tv, NULL);
        for (i = fb->n; i < fb->m; i++) {
            uint32_t p  = fb->p[i];
            uint32_t xp = (uint32_t)mpz_fdiv_ui(x, p);
            uint64_t inv = muinv[i - fb->n];
            int64_t a1 = ((int64_t)fb->s1[i] - (int64_t)xp) % (int64_t)p; if (a1 < 0) a1 += p;
            int64_t a2 = ((int64_t)fb->s2[i] - (int64_t)xp) % (int64_t)p; if (a2 < 0) a2 += p;
            Br1[i - fb->n] = (uint32_t)(((uint64_t)a1 * inv) % p);
            Br2[i - fb->n] = (uint32_t)(((uint64_t)a2 * inv) % p);
        }
        prof->t_root += hsss_lap(&tv);

        /* 11: for each prime q | M */
        for (j = 0; j < (uint32_t)k; j++) {
            uint32_t q = fb->p[I[j]];
            if (q == qi) continue;                       /* 12 */

            /* 13: m = M / q */
            mpz_divexact_ui(m_over_q, M, q);

            /* 14-17: tally kappa_k = q*r_k mod p (and the kappa-p mate) for
             * every p in F\S into a direct-address counter; a kappa seen in
             * >= HSSS_COLLIDE_MIN primes is a collision.  No sort, no per-pair
             * allocation: counts live in sc->cnt and are cleared afterwards
             * only at the indices we touched. */
            uint32_t tc = 0;                       /* # indices touched       */
            uint32_t kc = 0;                       /* # colliding kappas      */
            for (i = fb->n; i < fb->m; i++) {
                uint32_t p  = fb->p[i];
                uint32_t r1 = Br1[i - fb->n];
                uint32_t r2 = Br2[i - fb->n];
                int64_t k1 = (int64_t)(((uint64_t)q * r1) % p);
                int64_t k2 = (int64_t)(((uint64_t)q * r2) % p);
                int64_t reps[4] = { k1, k1 - (int64_t)p, k2, k2 - (int64_t)p };
                int rr;
                for (rr = 0; rr < 4; rr++) {
                    uint32_t idx = (uint32_t)(reps[rr] + (int64_t)sc->off);
                    uint32_t v = ++sc->cnt[idx];
                    if (v == 1) sc->touched[tc++] = idx;
                    if (v == HSSS_COLLIDE_MIN) sc->kappa[kc++] = reps[rr];
                }
            }

            /* 18: for each colliding kappa, xt = x + kappa*(M/q); the candidate
             * smoothness value is f(xt)/(M/q). */
            uint32_t t;
            for (t = 0; t < kc; t++) {
                mpz_set_si(km, sc->kappa[t]);
                mpz_mul(km, km, m_over_q);
                mpz_add(xt, x, km);
                hsss_f(tmp, xt, c);               /* f(xt) */
                if (mpz_sgn(tmp) != 0 && mpz_divisible_p(tmp, m_over_q)) {
                    mpz_divexact(cval, tmp, m_over_q);        /* f(xt)/(M/q) */
                    hsss_batch_add(batch, cval, xt);          /* defer to flush */
                }
            }

            /* clear only the counters we bumped, ready for the next q */
            for (t = 0; t < tc; t++) sc->cnt[sc->touched[t]] = 0;
        }
        prof->t_collide += hsss_lap(&tv);
    }

    free(Br1); free(Br2); free(muinv);
    mpz_clears(M, m_over_q, x, xt, km, tmp, cval, NULL);
}

/* ======================================================================== *
 *  GF(2) linear algebra  -- bit-packed Gaussian null-space
 *
 *  TODO(LA): for large m this should be block Lanczos; Gaussian is fine for
 *  the small/mid comparison range (|F| up to a few thousand).
 * ======================================================================== */

/* Fully factor f(x) over F, after dividing out up to two large primes lp1,lp2
 * (either <=1 if absent; both <=1 for a full relation).  Fills exp[m] with the
 * multiplicity of each F prime and sets *neg to 1 if f(x) < 0.  Returns 1 if the
 * remaining cofactor is 1 (i.e. the value is genuinely F-smooth after removing
 * the large primes), else 0. */
static int hsss_factor_F(hsss_conf_t *c, mpz_t x, uint64_t lp1, uint64_t lp2,
                         uint32_t *exp, int *neg)
{
    hsss_fb_t *fb = &c->fb;
    mpz_t v;
    mpz_init(v);
    hsss_f(v, x, c);
    *neg = 0;
    if (mpz_sgn(v) < 0) { *neg = 1; mpz_neg(v, v); }
    {
        uint64_t lps[2] = { lp1, lp2 };
        int li;
        for (li = 0; li < 2; li++) {
            if (lps[li] <= 1) continue;
            mpz_t lpz; mpz_init(lpz); uint64_2gmp(lps[li], lpz);  /* 64-bit safe */
            if (!mpz_divisible_p(v, lpz)) { mpz_clear(lpz); mpz_clear(v); return 0; }
            mpz_divexact(v, v, lpz);
            mpz_clear(lpz);
        }
    }
    uint32_t i;
    for (i = 0; i < fb->m; i++) {
        uint32_t p = fb->p[i];
        uint32_t e = 0;
        while (mpz_divisible_ui_p(v, p)) { mpz_divexact_ui(v, v, p); e++; }
        exp[i] = e;
    }
    int smooth = (mpz_cmp_ui(v, 1) == 0);
    mpz_clear(v);
    return smooth;
}

/* portable "index of lowest set bit" over a packed bit array; -1 if all zero */
static int hsss_lowbit(const uint64_t *w, uint32_t words)
{
    uint32_t i;
    for (i = 0; i < words; i++) {
        if (w[i]) {
            uint64_t t = w[i];
            int b = 0;
            while (!(t & 1ULL)) { t >>= 1; b++; }
            return (int)(i * 64 + (uint32_t)b);
        }
    }
    return -1;
}

static int hsss_cmp_u64(const void *A, const void *B) {
    uint64_t a = *(const uint64_t *)A, b = *(const uint64_t *)B;
    return (a > b) - (a < b);
}

static int hsss_cmp_u32(const void *A, const void *B) {
    uint32_t a = *(const uint32_t *)A, b = *(const uint32_t *)B;
    return (a > b) - (a < b);
}

/* ------------------------------------------------------------------------ *
 *  Cycle construction (union-find over the large-prime graph)
 *
 *  Treat each large prime as a graph vertex, plus one extra vertex ("1") for
 *  the empty large-prime side.  Each relation is an edge:
 *     full  (lp1=lp2=1)  -> self-loop at "1"          (an immediate cycle)
 *     1LP   (lp1=p)       -> edge (p, "1")
 *     2LP   (lp1=p,lp2=q) -> edge (p, q)
 *  A spanning forest is grown with union-find; every edge that joins two
 *  already-connected vertices closes one independent cycle whose member set is
 *  that edge plus the tree path between its endpoints.  Combining the member
 *  relations cancels all large primes, leaving a factor-base-only relation.
 *  This yields ~(#relations - #distinct large primes) cycles, so the GF(2)
 *  matrix is only (#cycles) x (|F|+1) instead of (#relations) x (|F|+1+#lp).
 *
 *  lp_col maps a large prime to its vertex index via binary search over the
 *  sorted distinct-lp table; vertex index L is the "1" vertex.
 * ------------------------------------------------------------------------ */
#define HSSS_NOEDGE 0xffffffffu

static uint32_t hsss_lp_col(const uint64_t *lptab, uint32_t L, uint64_t lp)
{
    uint32_t lo = 0, hi = L;
    while (lo < hi) {
        uint32_t mid = (lo + hi) / 2;
        if (lptab[mid] < lp) lo = mid + 1;
        else                 hi = mid;
    }
    return lo;                                   /* lptab[lo] == lp (present) */
}

static uint32_t hsss_uf_find(const uint32_t *par, uint32_t v)
{
    while (par[v] != v) v = par[v];              /* no path compression:      */
    return v;                                    /* par[] is the forest tree  */
}

/* re-root v's tree at v, reversing the parent chain (and its edge labels) */
static void hsss_uf_reroot(uint32_t v, uint32_t *par, uint32_t *erel)
{
    uint32_t cur = v, pfrom = v, efrom = HSSS_NOEDGE;
    while (1) {
        uint32_t nxt = par[cur];
        uint32_t enx = erel[cur];
        par[cur]  = pfrom;
        erel[cur] = efrom;
        if (nxt == cur) break;                   /* reached the old root      */
        pfrom = cur; efrom = enx; cur = nxt;
    }
}

/* Flattened cycle set: member relation indices of cycle c are
 * mem[start[c] .. start[c+1]-1]. */
typedef struct {
    uint32_t *mem;
    uint32_t *start;
    uint32_t  ncyc;
    uint32_t  alloc_mem;
} hsss_cycles_t;

static void hsss_build_cycles(hsss_rel_list_t *R, const uint64_t *lptab,
                              uint32_t L, hsss_cycles_t *cy)
{
    uint32_t V = L + 1;                          /* vertex L == the "1" node  */
    uint32_t *par  = (uint32_t *)malloc(V * sizeof(uint32_t));
    uint32_t *erel = (uint32_t *)malloc(V * sizeof(uint32_t));
    uint32_t *sz   = (uint32_t *)malloc(V * sizeof(uint32_t));
    uint32_t *pathA = (uint32_t *)malloc(V * sizeof(uint32_t));
    uint32_t *pathB = (uint32_t *)malloc(V * sizeof(uint32_t));
    uint32_t v, r;

    for (v = 0; v < V; v++) { par[v] = v; erel[v] = HSSS_NOEDGE; sz[v] = 1; }

    cy->ncyc = 0;
    cy->alloc_mem = R->num + 16;
    cy->mem   = (uint32_t *)malloc(cy->alloc_mem * sizeof(uint32_t));
    cy->start = (uint32_t *)malloc((R->num + 1) * sizeof(uint32_t));
    cy->start[0] = 0;

    for (r = 0; r < R->num; r++) {
        uint32_t u = (R->r[r].lp1 > 1) ? hsss_lp_col(lptab, L, R->r[r].lp1) : L;
        uint32_t w = (R->r[r].lp2 > 1) ? hsss_lp_col(lptab, L, R->r[r].lp2) : L;
        uint32_t ru = hsss_uf_find(par, u);
        uint32_t rw = hsss_uf_find(par, w);

        if (ru != rw) {                          /* tree edge: union          */
            uint32_t su = sz[ru], sw = sz[rw];
            if (su <= sw) { hsss_uf_reroot(u, par, erel); par[u] = w; erel[u] = r; sz[rw] = su + sw; }
            else          { hsss_uf_reroot(w, par, erel); par[w] = u; erel[w] = r; sz[ru] = su + sw; }
            continue;
        }

        /* closing edge -> a cycle = edge r + (path u->root) sym-diff (path w->root) */
        uint32_t na = 0, nb = 0, cur;
        for (cur = u; par[cur] != cur; cur = par[cur]) pathA[na++] = erel[cur];
        for (cur = w; par[cur] != cur; cur = par[cur]) pathB[nb++] = erel[cur];

        /* symmetric difference of {pathA} and {pathB}, then add r; the shared
         * suffix (LCA..root) cancels.  Lists are short; sort+merge by value. */
        uint32_t base = cy->start[cy->ncyc];
        if (base + na + nb + 1 > cy->alloc_mem) {
            while (base + na + nb + 1 > cy->alloc_mem) cy->alloc_mem *= 2;
            cy->mem = (uint32_t *)realloc(cy->mem, cy->alloc_mem * sizeof(uint32_t));
        }
        qsort(pathA, na, sizeof(uint32_t), hsss_cmp_u32);
        qsort(pathB, nb, sizeof(uint32_t), hsss_cmp_u32);
        uint32_t ia = 0, ib = 0, n = 0;
        while (ia < na || ib < nb) {
            if      (ib == nb || (ia < na && pathA[ia] < pathB[ib])) cy->mem[base + n++] = pathA[ia++];
            else if (ia == na || pathB[ib] < pathA[ia])              cy->mem[base + n++] = pathB[ib++];
            else { ia++; ib++; }                 /* equal: cancels            */
        }
        cy->mem[base + n++] = r;                  /* the closing edge itself   */
        cy->start[++cy->ncyc] = base + n;
    }

    free(par); free(erel); free(sz); free(pathA); free(pathB);
}

static void hsss_cycles_free(hsss_cycles_t *cy)
{
    free(cy->mem); free(cy->start);
}

/* Cheap count of independent cycles currently available (union-find only, no
 * member extraction), used to drive the gather's termination.  Each relation
 * is an edge in the large-prime graph; an edge joining two already-connected
 * vertices closes one cycle.  Path compression is fine here (we only count). */
static uint32_t hsss_count_cycles(hsss_rel_list_t *R)
{
    if (R->num == 0) return 0;
    uint64_t *tmp = (uint64_t *)malloc((size_t)2 * R->num * sizeof(uint64_t));
    uint32_t nt = 0, i;
    for (i = 0; i < R->num; i++) {
        if (R->r[i].lp1 > 1) tmp[nt++] = R->r[i].lp1;
        if (R->r[i].lp2 > 1) tmp[nt++] = R->r[i].lp2;
    }
    uint64_t *lptab = NULL; uint32_t L = 0;
    if (nt) {
        qsort(tmp, nt, sizeof(uint64_t), hsss_cmp_u64);
        lptab = (uint64_t *)malloc(nt * sizeof(uint64_t));
        lptab[L++] = tmp[0];
        for (i = 1; i < nt; i++) if (tmp[i] != tmp[i - 1]) lptab[L++] = tmp[i];
    }
    free(tmp);

    uint32_t V = L + 1, r;
    uint32_t *par = (uint32_t *)malloc(V * sizeof(uint32_t));
    uint32_t *sz  = (uint32_t *)malloc(V * sizeof(uint32_t));
    for (i = 0; i < V; i++) { par[i] = i; sz[i] = 1; }

    uint32_t ncyc = 0;
    for (r = 0; r < R->num; r++) {
        uint32_t u = (R->r[r].lp1 > 1) ? hsss_lp_col(lptab, L, R->r[r].lp1) : L;
        uint32_t w = (R->r[r].lp2 > 1) ? hsss_lp_col(lptab, L, R->r[r].lp2) : L;
        uint32_t ru = u, rw = w;
        while (par[ru] != ru) { par[ru] = par[par[ru]]; ru = par[ru]; }
        while (par[rw] != rw) { par[rw] = par[par[rw]]; rw = par[rw]; }
        if (ru == rw) { ncyc++; }
        else if (sz[ru] < sz[rw]) { par[ru] = rw; sz[rw] += sz[ru]; }
        else                      { par[rw] = ru; sz[ru] += sz[rw]; }
    }
    free(par); free(sz); free(lptab);
    return ncyc;
}

/* Given a null-space dependency (set of cycles marked in hr), form
 * X = prod(x+H), Y = sqrt(prod f) over N = mult*Norig, and test gcd(X +- Y, N),
 * reducing the result modulo the original Norig to strip the multiplier.  Adds
 * any nontrivial split of Norig to the factor list and returns 1 on success. */
static int hsss_try_dep(hsss_conf_t *c, hsss_rel_list_t *R, hsss_cycles_t *cy,
                        const uint64_t *hr, fact_obj_t *fobj)
{
    hsss_fb_t *fb = &c->fb;
    uint32_t *Eacc = (uint32_t *)calloc(fb->m, sizeof(uint32_t));
    uint32_t *exp  = (uint32_t *)malloc(fb->m * sizeof(uint32_t));
    /* worst case every cycle member contributes 2 large primes */
    uint64_t *lps  = (uint64_t *)malloc((size_t)(cy->start[cy->ncyc] + 1) * 2 * sizeof(uint64_t));
    uint32_t  nlp  = 0;
    mpz_t X, Y, g, t1, pe, real, cof;
    mpz_inits(X, Y, g, t1, pe, real, cof, NULL);
    mpz_set_ui(X, 1);
    mpz_set_ui(Y, 1);

    uint32_t r, i, t;
    for (r = 0; r < cy->ncyc; r++) {
        if (!((hr[r >> 6] >> (r & 63)) & 1ULL)) continue;
        for (t = cy->start[r]; t < cy->start[r + 1]; t++) {
            uint32_t ri = cy->mem[t];
            int neg;
            mpz_add(t1, R->r[ri].x, c->H);         /* x + H                   */
            mpz_mod(t1, t1, c->N);
            mpz_mul(X, X, t1);
            mpz_mod(X, X, c->N);
            hsss_factor_F(c, R->r[ri].x, R->r[ri].lp1, R->r[ri].lp2, exp, &neg);
            for (i = 0; i < fb->m; i++) Eacc[i] += exp[i];
            if (R->r[ri].lp1 > 1) lps[nlp++] = R->r[ri].lp1;
            if (R->r[ri].lp2 > 1) lps[nlp++] = R->r[ri].lp2;
        }
    }

    /* Y *= prod p_i^(Eacc_i / 2) mod N */
    int ok = 1;
    for (i = 0; i < fb->m; i++) {
        if (Eacc[i] & 1) { ok = 0; break; }        /* not a square: skip      */
        if (Eacc[i]) {
            mpz_set_ui(pe, fb->p[i]);
            mpz_powm_ui(pe, pe, Eacc[i] / 2, c->N);
            mpz_mul(Y, Y, pe);
            mpz_mod(Y, Y, c->N);
        }
    }

    /* Y *= prod lp^(count/2) mod N : within a valid cycle every large prime
     * occurs an even number of times (that is what makes a cycle). */
    if (ok && nlp > 0) {
        qsort(lps, nlp, sizeof(uint64_t), hsss_cmp_u64);
        for (i = 0; i < nlp; ) {
            uint32_t j = i + 1;
            while (j < nlp && lps[j] == lps[i]) j++;
            uint32_t cnt = j - i;
            if (cnt & 1) { ok = 0; break; }
            uint64_2gmp(lps[i], pe);
            mpz_powm_ui(pe, pe, cnt / 2, c->N);
            mpz_mul(Y, Y, pe);
            mpz_mod(Y, Y, c->N);
            i = j;
        }
    }

    int split = 0;
    if (ok) {
        mpz_sub(t1, X, Y);
        mpz_gcd(g, t1, c->N);
        mpz_gcd(real, g, c->Norig);                /* strip the multiplier    */
        if (mpz_cmp_ui(real, 1) > 0 && mpz_cmp(real, c->Norig) < 0) split = 1;
        if (!split) {
            mpz_add(t1, X, Y);
            mpz_gcd(g, t1, c->N);
            mpz_gcd(real, g, c->Norig);
            if (mpz_cmp_ui(real, 1) > 0 && mpz_cmp(real, c->Norig) < 0) split = 1;
        }
    }
    if (split) {
        mpz_divexact(cof, c->Norig, real);
        add_to_factor_list(fobj->factors, real, fobj->VFLAG, fobj->NUM_WITNESSES, 0);
        add_to_factor_list(fobj->factors, cof,  fobj->VFLAG, fobj->NUM_WITNESSES, 0);
        /* reduce the tracked cofactor so the driver reports the remainder */
        mpz_set(fobj->qs_obj.gmp_n, cof);
    }

    mpz_clears(X, Y, g, t1, pe, real, cof, NULL);
    free(Eacc); free(exp); free(lps);
    return split;
}

/* ======================================================================== *
 *  Knuth-Schroeppel multiplier selection
 *
 *  A faithful standalone copy of the scoring in yafu's choose_multiplier_siqs
 *  (factor/qs/SIQS.c).  We do not call that routine directly because it reads a
 *  prime table (siqs_primes) that is lazily initialized only inside the SIQS
 *  driver, so calling it outside SIQS dereferences NULL.  Keeping our own copy
 *  also preserves this file's standalone design.  Returns k such that factoring
 *  k*N makes the small factor-base primes more often quadratic residues (so f(x)
 *  values are smoother on average).  A negative score makes values smaller.
 * ======================================================================== */
static uint32_t hsss_choose_multiplier(mpz_t n, uint32_t fb_size)
{
    static const uint8_t mult_list[] = {
        1, 2, 3, 5, 7, 9, 10, 11, 13, 14, 15, 17, 19, 21, 23, 25, 29, 31, 33,
        35, 37, 39, 41, 43, 45, 47, 49, 51, 53, 55, 57, 59, 61, 63, 65, 67,
        69, 71, 73 };
    const uint32_t NUM_MULT = (uint32_t)(sizeof(mult_list) / sizeof(mult_list[0]));
    const uint32_t NUM_TEST = 300;
    const double   ln2 = 0.69314718055994530942;

    double  *scores = (double *)malloc(NUM_MULT * sizeof(double));
    uint32_t i, j;
    uint32_t nmod8 = (uint32_t)mpz_fdiv_ui(n, 8);

    for (i = 0; i < NUM_MULT; i++) {
        uint32_t k = mult_list[i];
        uint32_t knmod8 = (k * nmod8) & 7;
        scores[i] = 0.5 * log((double)k);
        switch (knmod8) {
        case 1: scores[i] -= 2.625 * ln2; break;  /* kn==1 mod 8: 1-bit gain  */
        case 5: scores[i] -= ln2;         break;
        case 3:
        case 7: scores[i] -= 0.5 * ln2;   break;
        }
    }

    /* small prime table for the residue test (generated once, then freed) */
    soe_staticdata_t *sdata = soe_init(0, 1, 32768);
    uint64_t nump = 0;
    uint64_t *primes = soe_wrapper(sdata, 0, 100000, 0, &nump, 0, 0);
    uint32_t np = (uint32_t)nump;
    if (np > NUM_TEST)      np = NUM_TEST;
    if (np > 2 * fb_size)   np = 2 * fb_size;

    mpz_t t; mpz_init(t);
    for (i = 1; i < np; i++) {
        uint32_t prime = (uint32_t)primes[i];
        if (prime == 2) continue;
        double   contrib = log((double)prime) / (double)(prime - 1);
        uint32_t modp = (uint32_t)mpz_fdiv_ui(n, prime);
        for (j = 0; j < NUM_MULT; j++) {
            uint32_t knmodp = (uint32_t)(((uint64_t)modp * mult_list[j]) % prime);
            if (knmodp == 0) {
                scores[j] -= contrib;             /* prime divides k*n: 1 root */
            } else {
                mpz_set_ui(t, knmodp);
                if (mpz_kronecker_ui(t, prime) == 1)
                    scores[j] -= 2.0 * contrib;   /* QR: two roots             */
            }
        }
    }
    mpz_clear(t);
    free(primes);
    soe_finalize(sdata);

    double   best = 1e300;
    uint32_t best_mult = 1;
    for (i = 0; i < NUM_MULT; i++)
        if (scores[i] < best) { best = scores[i]; best_mult = mult_list[i]; }
    free(scores);
    return best_mult;
}

/* ======================================================================== *
 *  entry point
 * ======================================================================== */
void hittmeir_siqs(fact_obj_t *fobj)
{
    hsss_conf_t c;
    memset(&c, 0, sizeof(c));
    c.vflag = fobj->VFLAG;
    c.rng   = fobj->lcg_state ? fobj->lcg_state : 0x123456789abcdefULL;
    c.k     = HSSS_K_DEFAULT;
    c.use_dlp = HSSS_USE_DLP;

    /* optional runtime overrides for A/B benchmarking (default = compile-time):
     *   HSSS_DLP=0/1   keep double-large-prime relations
     *   HSSS_MULT=0/1  apply the Knuth-Schroeppel multiplier
     *   HSSS_SEED=<n>  fixed RNG seed for reproducible runs */
    int use_mult = HSSS_USE_MULTIPLIER;
    {
        const char *e;
        if ((e = getenv("HSSS_DLP"))  != NULL) c.use_dlp = atoi(e);
        if ((e = getenv("HSSS_MULT")) != NULL) use_mult  = atoi(e);
        if ((e = getenv("HSSS_SEED")) != NULL) c.rng     = strtoull(e, NULL, 0);
    }

    /* light profiling */
    hsss_prof_t prof; memset(&prof, 0, sizeof(prof));
    double t_buildfb = 0, t_pre = 0, t_search = 0, t_cycles = 0, t_la = 0, t_sqrt = 0;
    struct timeval tv_phase, tv_total;
    gettimeofday(&tv_total, NULL);

    mpz_init_set(c.Norig, fobj->qs_obj.gmp_n);   /* original N (what we report) */
    mpz_init(c.N);
    mpz_init(c.H);

    /* choose m,n from paper Table 1 (interpolated by digit count) */
    uint32_t digits = (uint32_t)mpz_sizeinbase(c.Norig, 10);
    uint32_t m_target, n_target;
    if      (digits <= 18) m_target = 60;
    else if (digits <= 25) m_target = 150;
    else if (digits <= 34) m_target = 200;
    else if (digits <= 36) m_target = 300;
    else if (digits <= 38) m_target = 400;
    else if (digits <= 40) m_target = 500;
    else if (digits <= 42) m_target = 600;
    else if (digits <= 44) m_target = 700;
    else if (digits <= 48) m_target = 1000;
    else if (digits <= 52) m_target = 1200;
    else if (digits <= 56) m_target = 2000;
    else if (digits <= 60) m_target = 4000;
    else if (digits <= 66) m_target = 6000;
    else if (digits <= 74) m_target = 10000;
    else                   m_target = 30000;
    n_target = m_target / 5;

    /* Knuth-Schroeppel multiplier (reuse SIQS's chooser): factor k*N internally
     * so that small primes are more often quadratic residues, which makes f(x)
     * values smoother on average.  The multiplier's own prime factors become
     * one-root primes of F (handled in hsss_build_fb); the final gcd is reduced
     * modulo the original N to strip k back out (handled in hsss_try_dep). */
    if (use_mult) {
        c.mult = hsss_choose_multiplier(c.Norig, m_target);
        if (c.mult == 0) c.mult = 1;
    } else {
        c.mult = 1;
    }
    mpz_mul_ui(c.N, c.Norig, c.mult);
    mpz_sqrt(c.H, c.N);
    if (mpz_perfect_square_p(c.N) == 0) mpz_add_ui(c.H, c.H, 1);  /* ceil */

    if (c.vflag > 0)
        printf("hsss: N has %u digits, target m=%u n=%u k=%d, multiplier=%u\n",
               digits, m_target, n_target, c.k, c.mult);

    gettimeofday(&tv_phase, NULL);
    int rc = hsss_build_fb(&c, m_target, n_target);
    t_buildfb = hsss_lap(&tv_phase);
    if (rc < 0) {
        /* a factor-base prime (not a multiplier prime) divided the original N */
        mpz_t g, cof; mpz_init_set_ui(g, (unsigned long)(-rc)); mpz_init(cof);
        mpz_divexact_ui(cof, c.Norig, (unsigned long)(-rc));
        add_to_factor_list(fobj->factors, g,   fobj->VFLAG, fobj->NUM_WITNESSES, 0);
        add_to_factor_list(fobj->factors, cof, fobj->VFLAG, fobj->NUM_WITNESSES, 0);
        mpz_set(fobj->qs_obj.gmp_n, cof);
        mpz_clear(g); mpz_clear(cof);
        goto cleanup_min;
    }
    if (c.vflag > 0)
        printf("hsss: built F with m=%u primes (B=%u), S has n=%u\n",
               c.fb.m, c.fb.B, c.fb.n);

    gettimeofday(&tv_phase, NULL);
    hsss_precompute(&c);

    /* product of all F primes, for smooth_batch */
    mpz_t Fprod; mpz_init_set_ui(Fprod, 1);
    {
        uint32_t i;
        for (i = 0; i < c.fb.m; i++) mpz_mul_ui(Fprod, Fprod, c.fb.p[i]);
    }
    /* large-prime bound: single large primes must be <= lpmax, double large
     * prime cofactors <= lpmax^2 (each factor <= lpmax). */
    uint64_t lpmax = (uint64_t)HSSS_LP_MULT * (uint64_t)c.fb.B;
    mpz_t lpmax2; mpz_init(lpmax2);
    mpz_set_u64(lpmax2, lpmax);
    mpz_mul_u64(lpmax2, lpmax2, lpmax);
    /* flush the batch once its product is about Fprod's size: that keeps the
     * remainder tree right-sized (bigger wastes the tree build, smaller wastes
     * the per-flush Fprod reduction).  See the batching note above. */
    uint64_t fprod_bits = (uint64_t)mpz_sizeinbase(Fprod, 2);
    t_pre = hsss_lap(&tv_phase);

    /* one relation list for everything (full / 1LP / 2LP); large primes are
     * resolved into cycles implicitly by the GF(2) large-prime columns. */
    hsss_rel_list_t R;
    rel_list_init(&R);

    /* reusable collision scratch (see hsss_scratch_t) */
    hsss_scratch_t sc;
    {
        uint32_t nlarge = c.fb.m - c.fb.n;
        sc.off  = c.fb.B;
        sc.span = 2 * c.fb.B + 1;
        sc.cnt     = (uint32_t *)calloc(sc.span, sizeof(uint32_t));
        sc.touched = (uint32_t *)malloc((size_t)4 * nlarge * sizeof(uint32_t));
        sc.kappa   = (int64_t  *)malloc((size_t)4 * nlarge * sizeof(int64_t));
    }

    /* candidate batch: searches append here; smooth_batch runs per flush */
    hsss_batch_t batch;
    hsss_batch_init(&batch, 8192);

    /* main loop: gather until (relations - distinct large primes) exceeds the
     * column count by a safety margin.  A full relation has no large prime; each
     * partial contributes its 1-2 large primes as extra columns, so the matrix
     * rank-deficiency lower bound is exactly (R.num - #distinct large primes). */
    uint32_t target = c.fb.m + 1 + HSSS_EXTRA_RELS;
    uint64_t iters = 0;
    uint32_t ncyc_now = 0;          /* actual independent cycles available     */
    int printed_status = 0;
    struct timeval tv_search, tv_report;
    gettimeofday(&tv_search, NULL);
    gettimeofday(&tv_report, NULL);
    while (ncyc_now < target) {
        hsss_search(&c, &batch, &prof, &sc);
        iters++;

        /* flush when the batch product reaches ~Fprod size (right-sized tree),
         * or at the memory cap, or at least every 64 searches so the cycle
         * count (and the loop's termination test) stays current */
        if (batch.bits >= fprod_bits || batch.cnt >= HSSS_BATCH_CAP ||
            (iters % 64) == 0) {
            hsss_flush_batch(&c, &batch, &R, Fprod, lpmax, lpmax2, &prof);
            hsss_dedup_rels(&R);                /* drop regenerated duplicates     */
            ncyc_now = hsss_count_cycles(&R);   /* true cycle count via union-find */
        }

        /* SIQS-style status line, refreshed on a wall-clock cadence */
        if (c.vflag > 0 && (iters & 0x3f) == 0) {
            struct timeval now; gettimeofday(&now, NULL);
            if (ytools_difftime(&tv_report, &now) > 0.25) {
                double el = ytools_difftime(&tv_search, &now);
                double rels = (double)ncyc_now;
                double rate = el > 0 ? rels / el : 0;
                int eta = (rate > 0 && rels > 0)
                          ? (int)((double)target / rate - el) : 0;
                if (eta < 0) eta = 0;
                printf("hsss: %u rels -> %u/%u cycles "
                       "(%.0f srch/s, %.1f cyc/s, ETA %d sec)        \r",
                       R.num, ncyc_now, target,
                       el > 0 ? (double)iters / el : 0, rate, eta);
                fflush(stdout);
                printed_status = 1;
                tv_report = now;
            }
        }
        if (iters > 50000000ULL) break;            /* safety valve            */
    }
    hsss_flush_batch(&c, &batch, &R, Fprod, lpmax, lpmax2, &prof);  /* final   */
    hsss_dedup_rels(&R);
    t_search = hsss_lap(&tv_search);
    if (printed_status) { printf("\n"); fflush(stdout); }

    if (c.vflag > 0)
        printf("hsss: collected %" PRIu64 " full, %" PRIu64 " 1LP, %" PRIu64
               " 2LP relations in %" PRIu64 " searches\n",
               prof.n_full, prof.n_1lp, prof.n_2lp, iters);

    /* ---- build the distinct-large-prime table, then the cycles ---- */
    gettimeofday(&tv_phase, NULL);
    uint64_t *lptab = NULL;
    uint32_t L = 0;
    if (R.num > 0) {
        uint64_t *tmp = (uint64_t *)malloc((size_t)2 * R.num * sizeof(uint64_t));
        uint32_t i, nt = 0;
        for (i = 0; i < R.num; i++) {
            if (R.r[i].lp1 > 1) tmp[nt++] = R.r[i].lp1;
            if (R.r[i].lp2 > 1) tmp[nt++] = R.r[i].lp2;
        }
        if (nt > 0) {
            qsort(tmp, nt, sizeof(uint64_t), hsss_cmp_u64);
            lptab = (uint64_t *)malloc(nt * sizeof(uint64_t));
            lptab[L++] = tmp[0];
            for (i = 1; i < nt; i++) if (tmp[i] != tmp[i - 1]) lptab[L++] = tmp[i];
        }
        free(tmp);
    }
    hsss_cycles_t cyc; memset(&cyc, 0, sizeof(cyc));
    hsss_build_cycles(&R, lptab, L, &cyc);
    t_cycles = hsss_lap(&tv_phase);

    if (c.vflag > 0)
        printf("hsss: %u cycles from %u relations and %u large primes "
               "vs %u matrix columns\n",
               cyc.ncyc, R.num, L, c.fb.m + 1);

    /* ---- GF(2) null-space (online Gaussian elimination) over the cycles ----
     * Columns: 0 = sign, 1..m = factor-base primes.  Large primes are already
     * cancelled inside each cycle, so the matrix is only (#cycles) x (m+1). */
    gettimeofday(&tv_phase, NULL);
    int solved = 0;
    if (cyc.ncyc > c.fb.m + 1) {
        uint32_t nrows = cyc.ncyc;
        uint32_t ncols = c.fb.m + 1;             /* sign + FB                 */
        uint32_t we = (ncols + 63) / 64;
        uint32_t wh = (nrows + 63) / 64;
        uint64_t *E  = (uint64_t *)calloc((size_t)nrows * we, sizeof(uint64_t));
        uint64_t *Hm = (uint64_t *)calloc((size_t)nrows * wh, sizeof(uint64_t));
        uint32_t *exp = (uint32_t *)malloc(c.fb.m * sizeof(uint32_t));
        int *pivot = (int *)malloc(ncols * sizeof(int));
        uint32_t i, r, t;
        for (i = 0; i < ncols; i++) pivot[i] = -1;

        /* fill exponent-parity rows (XOR all members of each cycle) + history */
        for (r = 0; r < nrows; r++) {
            uint64_t *er = E + (size_t)r * we;
            for (t = cyc.start[r]; t < cyc.start[r + 1]; t++) {
                uint32_t ri = cyc.mem[t];
                int neg;
                hsss_factor_F(&c, R.r[ri].x, R.r[ri].lp1, R.r[ri].lp2, exp, &neg);
                for (i = 0; i < c.fb.m; i++)
                    if (exp[i] & 1) { uint32_t col = i + 1; er[col >> 6] ^= (1ULL << (col & 63)); }
                if (neg) er[0] ^= 1ULL;            /* sign column             */
            }
            Hm[(size_t)r * wh + (r >> 6)] |= (1ULL << (r & 63));
        }

        /* eliminate; a row that reduces to zero is a dependency -> try it */
        for (r = 0; r < nrows && !solved; r++) {
            uint64_t *er = E + (size_t)r * we;
            uint64_t *hr = Hm + (size_t)r * wh;
            while (1) {
                int col = hsss_lowbit(er, we);
                if (col < 0) {                     /* dependency              */
                    struct timeval ts; gettimeofday(&ts, NULL);
                    solved = hsss_try_dep(&c, &R, &cyc, hr, fobj);
                    t_sqrt += hsss_lap(&ts);
                    break;
                }
                if (pivot[col] < 0) { pivot[col] = (int)r; break; }
                uint64_t *pe = E + (size_t)pivot[col] * we;
                uint64_t *ph = Hm + (size_t)pivot[col] * wh;
                for (i = 0; i < we; i++) er[i] ^= pe[i];
                for (i = 0; i < wh; i++) hr[i] ^= ph[i];
            }
        }

        free(E); free(Hm); free(exp); free(pivot);
    }
    t_la = hsss_lap(&tv_phase) - t_sqrt;   /* LA proper, excluding sqrt/gcd */
    if (t_la < 0) t_la = 0;

    if (c.vflag >= 0) {
        if (solved) printf("hsss: factorization succeeded.\n");
        else        printf("hsss: no nontrivial dependency yielded a split "
                           "(gather more relations / raise m).\n");
    }

    /* ---- timing / profiling breakdown ---- */
    if (c.vflag > 0) {
        struct timeval now; gettimeofday(&now, NULL);
        double total = ytools_difftime(&tv_total, &now);
        double sch = t_search > 0 ? t_search : 1e-9;
        printf("\nhsss: timing breakdown (%.3f s total)\n", total);
        printf("  factor-base build : %8.3f s\n", t_buildfb);
        printf("  precompute        : %8.3f s\n", t_pre);
        printf("  search (gather)   : %8.3f s\n", t_search);
        printf("      M^-1 inverses : %8.3f s  (%4.1f%% of search)\n",
               prof.t_inv,    100.0 * prof.t_inv    / sch);
        printf("      build roots B : %8.3f s  (%4.1f%% of search)\n",
               prof.t_root,   100.0 * prof.t_root   / sch);
        printf("      collide/cand  : %8.3f s  (%4.1f%% of search)\n",
               prof.t_collide,100.0 * prof.t_collide/ sch);
        printf("      smooth_batch  : %8.3f s  (%4.1f%% of search)\n",
               prof.t_smooth, 100.0 * prof.t_smooth / sch);
        printf("  cycle build       : %8.3f s\n", t_cycles);
        printf("  linear algebra    : %8.3f s\n", t_la);
        printf("  sqrt / gcd        : %8.3f s\n", t_sqrt);
        printf("  candidates tested : %" PRIu64 "\n", prof.n_cand);
        printf("  relations         : %" PRIu64 " full, %" PRIu64 " 1LP, %"
               PRIu64 " 2LP (%" PRIu64 " uecm splits)\n",
               prof.n_full, prof.n_1lp, prof.n_2lp, prof.n_uecm);
        fflush(stdout);
    }

    free(lptab);
    hsss_cycles_free(&cyc);
    hsss_batch_free(&batch);
    free(sc.cnt); free(sc.touched); free(sc.kappa);
    mpz_clear(Fprod);
    mpz_clear(lpmax2);
    rel_list_free(&R);

    /* free precompute */
    {
        uint32_t i;
        for (i = 0; i < c.fb.n; i++) { mpz_clear(c.fb.Gamma[i]); mpz_clear(c.fb.delta[i]); }
        free(c.fb.Gamma); free(c.fb.delta);
        mpz_clear(c.fb.mu);
    }

cleanup_min:
    free(c.fb.p); free(c.fb.s1); free(c.fb.s2); free(c.fb.logp);
    mpz_clear(c.N); mpz_clear(c.Norig); mpz_clear(c.H);
    return;
}
