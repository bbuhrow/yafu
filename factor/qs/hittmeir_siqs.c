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
 *   - Full relations are handled end-to-end.
 *   - Partials are collected and combined by single large prime (one LP).
 *   - Linear algebra is a bit-packed GF(2) Gaussian null-space.  This is more
 *     than adequate for the factor-base sizes in the small/mid comparison
 *     range (Table 1).  For large m, swap in block Lanczos -- see TODO(LA).
 *   - smooth_batch strips factor-base primes from each candidate via repeated
 *     gcd against prod(F) (Bernstein-style); the surviving cofactor is the
 *     large part classified as full (==1) or partial (< 128*p_m).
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
#define HSSS_PARTIAL_MULT   128    /* partial cutoff multiple of p_m          */
#define HSSS_EXTRA_RELS     64     /* relations beyond |F| before LA          */
#define HSSS_USE_MULTIPLIER 1      /* Knuth-Schroeppel multiplier on N (win)  */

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
    uint64_t lp;          /* large prime (1 = full relation)                 */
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
static void rel_list_add(hsss_rel_list_t *L, mpz_t x, uint64_t lp) {
    if (L->num == L->alloc) {
        L->alloc *= 2;
        L->r = (hsss_rel_t *)realloc(L->r, L->alloc * sizeof(hsss_rel_t));
    }
    mpz_init_set(L->r[L->num].x, x);
    L->r[L->num].lp = lp;
    L->num++;
}
static void rel_list_free(hsss_rel_list_t *L) {
    uint32_t i;
    for (i = 0; i < L->num; i++) mpz_clear(L->r[i].x);
    free(L->r);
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
             * in F as a one-root prime (sqrt(0)=0 gives s1==s2).  Otherwise p
             * is a genuine factor of the original N. */
            if (c->mult % p != 0) {
                free(primes);
                soe_finalize(sdata);
                return -(int)p;                      /* signal to caller     */
            }
            /* p | k: single root; do NOT call ShanksTonelli_1 (it loops on 0) */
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

/* Run smooth_batch over the accumulated candidates and classify each as a full
 * relation (cofactor 1) or a partial (cofactor < lp_cut), then empty the batch. */
static void hsss_flush_batch(hsss_batch_t *b, hsss_rel_list_t *R, hsss_rel_list_t *P,
                             mpz_t Fprod, mpz_t lp_cut, hsss_prof_t *prof)
{
    if (b->cnt == 0) return;
    struct timeval tv; gettimeofday(&tv, NULL);
    prof->n_cand += b->cnt;
    hsss_smooth_batch(Fprod, b->v, b->g, b->cnt);
    uint32_t i;
    for (i = 0; i < b->cnt; i++) {
        if (mpz_cmp_ui(b->g[i], 1) == 0) {
            rel_list_add(R, b->x[i], 1);                      /* full */
        } else if (mpz_cmp_ui(b->g[i], 1) > 0 &&
                   mpz_cmp(b->g[i], lp_cut) < 0) {
            rel_list_add(P, b->x[i], mpz_get_64(b->g[i]));    /* partial */
        }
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

/* Fully factor f(x) over F, after dividing out one large prime lp (lp<=1 for a
 * full relation).  Fills exp[m] with the multiplicity of each F prime and sets
 * *neg to 1 if f(x) < 0.  Returns 1 if the remaining cofactor is 1 (i.e. the
 * value is genuinely F-smooth after removing lp), else 0. */
static int hsss_factor_F(hsss_conf_t *c, mpz_t x, uint64_t lp,
                         uint32_t *exp, int *neg)
{
    hsss_fb_t *fb = &c->fb;
    mpz_t v;
    mpz_init(v);
    hsss_f(v, x, c);
    *neg = 0;
    if (mpz_sgn(v) < 0) { *neg = 1; mpz_neg(v, v); }
    if (lp > 1) {
        mpz_t lpz; mpz_init(lpz); uint64_2gmp(lp, lpz);  /* 64-bit safe */
        if (!mpz_divisible_p(v, lpz)) { mpz_clear(lpz); mpz_clear(v); return 0; }
        mpz_divexact(v, v, lpz);
        mpz_clear(lpz);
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

/* a combined relation ("cycle"): a full relation is one member with lp=1;
 * a partial pair is two members sharing a large prime lpY (divided from each
 * member's f).  xm[] are borrowed pointers into the relation lists. */
typedef struct {
    mpz_ptr  xm[2];
    uint64_t lpd[2];   /* large prime to divide from member t's f (1 = none)  */
    uint64_t lpY;      /* large prime contributed once to Y (1 for a full)    */
    int      n;        /* number of members (1 or 2)                          */
} hsss_cyc_t;

typedef struct { uint64_t lp; uint32_t idx; } hsss_lpidx_t;
static int hsss_cmp_lpidx(const void *A, const void *B) {
    uint64_t a = ((const hsss_lpidx_t *)A)->lp, b = ((const hsss_lpidx_t *)B)->lp;
    return (a > b) - (a < b);
}

/* Given a null-space dependency (set of cycles marked in hr), form
 * X = prod(x+H), Y = sqrt(prod f), and test gcd(X +- Y, N).  Adds any
 * nontrivial split to the factor list and returns 1 on a real split. */
static int hsss_try_dep(hsss_conf_t *c, hsss_cyc_t *cy, uint32_t ncyc,
                        const uint64_t *hr, fact_obj_t *fobj)
{
    hsss_fb_t *fb = &c->fb;
    uint32_t *Eacc = (uint32_t *)calloc(fb->m, sizeof(uint32_t));
    uint32_t *exp  = (uint32_t *)malloc(fb->m * sizeof(uint32_t));
    mpz_t X, Y, g, t1, pe;
    mpz_inits(X, Y, g, t1, pe, NULL);
    mpz_set_ui(X, 1);
    mpz_set_ui(Y, 1);

    uint32_t r, i; int t;
    for (r = 0; r < ncyc; r++) {
        if (!((hr[r >> 6] >> (r & 63)) & 1ULL)) continue;
        if (cy[r].lpY > 1) {                       /* lp once into Y          */
            uint64_2gmp(cy[r].lpY, pe);            /* portable 64-bit set     */
            mpz_mul(Y, Y, pe);
            mpz_mod(Y, Y, c->N);
        }
        for (t = 0; t < cy[r].n; t++) {
            int neg;
            mpz_add(t1, cy[r].xm[t], c->H);        /* x + H                   */
            mpz_mod(t1, t1, c->N);
            mpz_mul(X, X, t1);
            mpz_mod(X, X, c->N);
            hsss_factor_F(c, cy[r].xm[t], cy[r].lpd[t], exp, &neg);
            for (i = 0; i < fb->m; i++) Eacc[i] += exp[i];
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

    /* gcd(X +- Y, kN) is a factor of kN; reduce it modulo the original Norig
     * to strip the multiplier and recover a factor of the input. */
    int split = 0;
    mpz_t real; mpz_init(real);
    if (ok) {
        mpz_sub(t1, X, Y);
        mpz_gcd(g, t1, c->N);
        mpz_gcd(real, g, c->Norig);
        if (mpz_cmp_ui(real, 1) > 0 && mpz_cmp(real, c->Norig) < 0) split = 1;
        if (!split) {
            mpz_add(t1, X, Y);
            mpz_gcd(g, t1, c->N);
            mpz_gcd(real, g, c->Norig);
            if (mpz_cmp_ui(real, 1) > 0 && mpz_cmp(real, c->Norig) < 0) split = 1;
        }
    }
    if (split) {
        mpz_t cof; mpz_init(cof);
        mpz_divexact(cof, c->Norig, real);
        add_to_factor_list(fobj->factors, real, fobj->VFLAG, fobj->NUM_WITNESSES, 0);
        add_to_factor_list(fobj->factors, cof,  fobj->VFLAG, fobj->NUM_WITNESSES, 0);
        /* reduce the tracked cofactor so the driver reports the remainder */
        mpz_set(fobj->qs_obj.gmp_n, cof);
        mpz_clear(cof);
    }
    mpz_clear(real);

    mpz_clears(X, Y, g, t1, pe, NULL);
    free(Eacc); free(exp);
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

    /* Knuth-Schroeppel multiplier: factor k*N internally so small primes are
     * more often quadratic residues (smoother f(x) on average).  The multiplier
     * primes become one-root F primes; the final gcd is reduced mod the original
     * N to strip k (see hsss_try_dep). */
#if HSSS_USE_MULTIPLIER
    c.mult = hsss_choose_multiplier(c.Norig, m_target);
    if (c.mult == 0) c.mult = 1;
#else
    c.mult = 1;
#endif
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
        mpz_divexact(cof, c.Norig, g);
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
    mpz_t lp_cut; mpz_init_set_ui(lp_cut, (unsigned long)HSSS_PARTIAL_MULT);
    mpz_mul_ui(lp_cut, lp_cut, c.fb.B);
    /* flush the batch once its product is about Fprod's size: that keeps the
     * remainder tree right-sized (bigger wastes the tree build, smaller wastes
     * the per-flush Fprod reduction).  See the batching note above. */
    uint64_t fprod_bits = (uint64_t)mpz_sizeinbase(Fprod, 2);
    t_pre = hsss_lap(&tv_phase);

    hsss_rel_list_t R, Pp;
    rel_list_init(&R);
    rel_list_init(&Pp);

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

    /* main loop: gather relations until fulls + combinable partial cycles
     * exceed the number of matrix columns (|F|) by a safety margin. */
    uint32_t target = c.fb.m + HSSS_EXTRA_RELS;
    uint64_t iters = 0;
    uint32_t cyc_est = 0;
    int printed_status = 0;
    struct timeval tv_search, tv_report;
    gettimeofday(&tv_search, NULL);
    gettimeofday(&tv_report, NULL);
    while (R.num + cyc_est < target) {
        hsss_search(&c, &batch, &prof, &sc);
        iters++;

        /* flush when the batch product reaches ~Fprod size (right-sized tree),
         * or at the memory cap, or at least every 64 searches so the relation
         * counts (and the loop's termination test) stay current */
        if (batch.bits >= fprod_bits || batch.cnt >= HSSS_BATCH_CAP ||
            (iters % 64) == 0) {
            hsss_flush_batch(&batch, &R, &Pp, Fprod, lp_cut, &prof);
            /* combinable cycles ~= #partials - #distinct large primes */
            if (Pp.num > 1) {
                uint64_t *tmp = (uint64_t *)malloc(Pp.num * sizeof(uint64_t));
                uint32_t i, distinct = 1;
                for (i = 0; i < Pp.num; i++) tmp[i] = Pp.r[i].lp;
                qsort(tmp, Pp.num, sizeof(uint64_t), hsss_cmp_u64);
                for (i = 1; i < Pp.num; i++) if (tmp[i] != tmp[i - 1]) distinct++;
                cyc_est = Pp.num - distinct;
                free(tmp);
            }
        }

        /* SIQS-style status line, refreshed on a wall-clock cadence */
        if (c.vflag > 0 && (iters & 0x3f) == 0) {
            struct timeval now; gettimeofday(&now, NULL);
            if (ytools_difftime(&tv_report, &now) > 0.25) {
                double el = ytools_difftime(&tv_search, &now);
                double rels = (double)(R.num + cyc_est);
                double rate = el > 0 ? rels / el : 0;
                int eta = (rate > 0 && rels > 0)
                          ? (int)((double)target / rate - el) : 0;
                if (eta < 0) eta = 0;
                printf("hsss: %u full + %u from %u partial (~%u/%u rels, "
                       "%.0f srch/s, %.1f rels/s, ETA %d sec)        \r",
                       R.num, cyc_est, Pp.num, (uint32_t)rels, target,
                       el > 0 ? (double)iters / el : 0, rate, eta);
                fflush(stdout);
                printed_status = 1;
                tv_report = now;
            }
        }
        if (iters > 50000000ULL) break;            /* safety valve            */
    }
    hsss_flush_batch(&batch, &R, &Pp, Fprod, lp_cut, &prof);   /* final flush */
    t_search = hsss_lap(&tv_search);
    if (printed_status) { printf("\n"); fflush(stdout); }

    if (c.vflag > 0)
        printf("hsss: collected %u full, %u partial relations in %" PRIu64
               " searches\n", R.num, Pp.num, iters);

    /* ---- build cycles: fulls + single-large-prime-paired partials ---- */
    gettimeofday(&tv_phase, NULL);
    hsss_cyc_t *cy = (hsss_cyc_t *)malloc((R.num + Pp.num) * sizeof(hsss_cyc_t));
    uint32_t ncyc = 0;
    {
        uint32_t i;
        for (i = 0; i < R.num; i++) {
            cy[ncyc].xm[0] = R.r[i].x; cy[ncyc].lpd[0] = 1;
            cy[ncyc].lpY = 1; cy[ncyc].n = 1; ncyc++;
        }
        if (Pp.num > 0) {
            hsss_lpidx_t *o = (hsss_lpidx_t *)malloc(Pp.num * sizeof(hsss_lpidx_t));
            for (i = 0; i < Pp.num; i++) { o[i].lp = Pp.r[i].lp; o[i].idx = i; }
            qsort(o, Pp.num, sizeof(hsss_lpidx_t), hsss_cmp_lpidx);
            uint32_t gstart = 0;
            for (i = 1; i <= Pp.num; i++) {
                if (i < Pp.num && o[i].lp == o[gstart].lp) continue;
                /* group [gstart, i): chain each member to the first */
                uint32_t first = o[gstart].idx, j;
                for (j = gstart + 1; j < i; j++) {
                    cy[ncyc].xm[0] = Pp.r[first].x;     cy[ncyc].lpd[0] = o[gstart].lp;
                    cy[ncyc].xm[1] = Pp.r[o[j].idx].x;  cy[ncyc].lpd[1] = o[gstart].lp;
                    cy[ncyc].lpY = o[gstart].lp;        cy[ncyc].n = 2;  ncyc++;
                }
                gstart = i;
            }
            free(o);
        }
    }

    t_cycles = hsss_lap(&tv_phase);

    if (c.vflag > 0)
        printf("hsss: %u cycles (relations) vs %u matrix columns\n",
               ncyc, c.fb.m + 1);

    /* ---- GF(2) null-space (online Gaussian elimination) ---- */
    gettimeofday(&tv_phase, NULL);
    int solved = 0;
    if (ncyc > c.fb.m + 1) {
        uint32_t ncols = c.fb.m + 1;             /* col 0 = sign             */
        uint32_t we = (ncols + 63) / 64;
        uint32_t wh = (ncyc  + 63) / 64;
        uint64_t *E  = (uint64_t *)calloc((size_t)ncyc * we, sizeof(uint64_t));
        uint64_t *Hm = (uint64_t *)calloc((size_t)ncyc * wh, sizeof(uint64_t));
        uint32_t *exp = (uint32_t *)malloc(c.fb.m * sizeof(uint32_t));
        int *pivot = (int *)malloc(ncols * sizeof(int));
        uint32_t i, r; int t;
        for (i = 0; i < ncols; i++) pivot[i] = -1;

        /* fill exponent-parity rows + identity history */
        for (r = 0; r < ncyc; r++) {
            uint64_t *er = E + (size_t)r * we;
            int totneg = 0;
            for (t = 0; t < cy[r].n; t++) {
                int neg;
                hsss_factor_F(&c, cy[r].xm[t], cy[r].lpd[t], exp, &neg);
                totneg ^= neg;
                for (i = 0; i < c.fb.m; i++)
                    if (exp[i] & 1) { uint32_t col = i + 1; er[col >> 6] ^= (1ULL << (col & 63)); }
            }
            if (totneg) er[0] ^= 1ULL;             /* sign column             */
            Hm[(size_t)r * wh + (r >> 6)] |= (1ULL << (r & 63));
        }

        /* eliminate; a row that reduces to zero is a dependency -> try it */
        for (r = 0; r < ncyc && !solved; r++) {
            uint64_t *er = E + (size_t)r * we;
            uint64_t *hr = Hm + (size_t)r * wh;
            while (1) {
                int col = hsss_lowbit(er, we);
                if (col < 0) {                     /* dependency              */
                    struct timeval ts; gettimeofday(&ts, NULL);
                    solved = hsss_try_dep(&c, cy, ncyc, hr, fobj);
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
        fflush(stdout);
    }

    free(cy);
    hsss_batch_free(&batch);
    free(sc.cnt); free(sc.touched); free(sc.kappa);
    mpz_clear(Fprod);
    mpz_clear(lp_cut);
    rel_list_free(&R);
    rel_list_free(&Pp);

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
