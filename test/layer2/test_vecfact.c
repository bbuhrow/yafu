/*----------------------------------------------------------------------
 Layer 2 -- the vectorized factoring routines: vecrho (8-lane Pollard-Brent
 rho), vecppm1 (8-base P+/-1 with GMP-ECM or FFT stage 2) and AVX-ECM's
 stage 2 continuations (EDS, FFT, prime pairing).

 Every input is N = p * Q with Q = 10^40 + 121 (prime) and p constructed so
 that the method must find p under some parameters and must not under others.
 The constructions were made offline and pinned here; how each p was found
 is noted with it, so they can be regenerated.

 rho: Brent's rho with the vecrho/mbrent schedule (y0 = 0, gcd every 256
   steps, imax gcd blocks).  RHO_P is a prime for which x^2 + 5 hits p at
   gcd block 96, while x^2 + c for every other c in 1..9 needs more than 600
   blocks.  So with 300 blocks the default lane set {3,2,1,4,5,6,7,8} finds p
   in lane 4 at block 96, a lane set without 5 finds nothing, and the serial
   rho (x^2 + 3, 2, 1) finds nothing.  A scalar mod-p model of the schedule
   (rho_ref_block) also checks vecrho on random inputs lane by lane.

 P+/-1: each vec P+/-1 base is a P-1 or a P+1 test for p.
   PPM1_S1: p - 1 and p + 1 are both B1-smooth (B1 = 10^4): found in stage 1
            whatever the bases.
   PPM1_S2: p - 1 = (10^4-smooth) * 486449, p + 1 = (10^4-smooth) * 197599:
            never found in stage 1, found by any stage 2 with B2 >= 486449.

 ECM: the order of the starting point of the curve AVX-ECM builds from sigma
   was computed mod p (BSGS on the Montgomery form; Suyama curves for
   -avxecm_curve 0, the Edwards family (iv) [sigma](5,8) curves otherwise).
   A batch of 8 curves runs sigma..sigma+7 (one per lane).  B1 = 10^4.
   EDW_S1: sigma EDW_S1_SIG has a 10^4-smooth order; no other lane in
           sigma-5..sigma+7 does.
   EDW_S2: order = (smooth) * 133499 for sigma EDW_S2_SIG; no lane of the
           batch is stage-1 smooth.
   SUY_S1/SUY_S2: the same for Suyama curves (stage 2 prime 396001).

 Two kinds of tests:
   in-process (tag fast): call vecrho_brent / brent_loop / pollard_loop /
       ecm_loop directly and check the factor list.
   command line (tag cli): run the yafu binary ($YAFU_BIN, else ./yafu.exe or
       ./yafu) in ./yafu_test_vecfact.tmp/<test>/ (no yafu.ini there, so the
       defaults apply) and check that each option selects what it should: the
       lines it prints, and factor.log's record of the factor (stage, sigma,
       lane, B2).  Without a binary these print a note and pass.

 The vector routines need an AVX2 / AVX-512 build (vecppm1: AVX-512); the
 tests note and skip what this build or CPU cannot run.
 Public domain.
----------------------------------------------------------------------*/
#include "testkit.h"
#include <gmp.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "factor.h"
#include "yafu_ecm.h"
#include "vecrho.h"

#if defined(_WIN32)
#include <direct.h>
#define VF_MKDIR(p) _mkdir(p)
#define VF_GETCWD(b, n) _getcwd(b, n)
#define VF_EXE ".exe"
#else
#include <sys/stat.h>
#include <unistd.h>
#define VF_MKDIR(p) mkdir(p, 0755)
#define VF_GETCWD(b, n) getcwd(b, n)
#define VF_EXE ""
#endif

/* ------------------------------------------------------------------ *
 * constructed inputs
 * ------------------------------------------------------------------ */
#define VF_Q        "10000000000000000000000000000000000000121"   /* prime */

#define RHO_P       "65915080337"       /* x^2+5: block 96; other c <= 9: > 600 */
#define RHO_BLOCK   96
#define RHO_IMAX    300

#define PPM1_S1     "755483571171839"   /* p-1, p+1 both 10^4-smooth */
#define PPM1_S2     "1035934193039519"  /* p-1: 486449, p+1: 197599 above B1 */
#define PPM1_S2_BIG 486449              /* the larger stage 2 prime */
#define PPM1_B1     10000
#define PPM1_B2     1000000

#define ECM_B1      10000
#define ECM_B2      1000000
#define EDW_S1      "15640029059729"    /* order 2^2*5*17*349*2971*3697 */
#define EDW_S1_SIG  191686241ULL
#define EDW_S2      "10149273415921"    /* order 2^4*3^3*17*647 * 133499 */
#define EDW_S2_SIG  628720319ULL
#define EDW_S2_BIG  133499
#define SUY_S1      "11027160633667"    /* order 2^3*5^3*7^2*23*569*1433 */
#define SUY_S1_SIG  570742655ULL
#define SUY_S2      "12991028540111"    /* order 3*13*19*2767 * 396001 */
#define SUY_S2_SIG  1007306036ULL
#define SUY_S2_BIG  396001

/* ------------------------------------------------------------------ *
 * in-process helpers
 * ------------------------------------------------------------------ */
static int vf_cpu_avx2(void)
{
#if defined(__GNUC__) && (defined(__x86_64__) || defined(__i386__))
    return __builtin_cpu_supports("avx2");
#else
    return 1;
#endif
}

static int vf_cpu_avx512(void)
{
#if defined(__GNUC__) && (defined(__x86_64__) || defined(__i386__))
    return __builtin_cpu_supports("avx512f") && __builtin_cpu_supports("avx512bw");
#else
    return 1;
#endif
}

/* can this build + CPU run the vector routines? (prints a note if not) */
static int vf_have_vec(tk_ctx *tk, int need_avx512)
{
#if defined(USE_AVX512F) || defined(USE_AVX2)
    (void)tk;
#if !defined(USE_AVX512F)
    if (need_avx512) {
        printf("        note: not an AVX-512 build; skipped\n");
        return 0;
    }
#endif
    if (!vf_cpu_avx2() || (need_avx512 && !vf_cpu_avx512())) {
        printf("        note: CPU lacks the ISA this test needs; skipped\n");
        return 0;
    }
    return 1;
#else
    (void)tk; (void)need_avx512;
    printf("        note: not an AVX2/AVX-512 build; skipped\n");
    return 0;
#endif
}

static void vf_setN(mpz_t N, const char *p)
{
    mpz_t q;
    mpz_init_set_str(q, VF_Q, 10);
    mpz_set_str(N, p, 10);
    mpz_mul(N, N, q);
    mpz_clear(q);
}

/* a quiet single-threaded factorization object for N, with the CPU flags
   main() would set */
static fact_obj_t *vf_fobj(mpz_t N)
{
    fact_obj_t *fobj = new_default_factorization(N);
    fobj->VFLAG = -1;
    fobj->LOGFLAG = 0;
    fobj->THREADS = 1;
    fobj->HAS_AVX2 = vf_cpu_avx2();
    fobj->HAS_AVX512F = vf_cpu_avx512();
    fobj->HAS_AVX512BW = vf_cpu_avx512();
    return fobj;
}

/* is p in fobj's factor list? */
static int vf_has(fact_obj_t *fobj, const char *p)
{
    mpz_t t;
    int i, r = 0;
    mpz_init_set_str(t, p, 10);
    for (i = 0; i < fobj->factors->num_factors; i++)
        if (mpz_cmp(fobj->factors->factors[i].factor, t) == 0)
            r = 1;
    mpz_clear(t);
    return r;
}

/* ================================================================== *
 * vecrho
 * ================================================================== */

/* gcd block at which Brent's rho (mbrent's schedule) with x^2 + c finds the
   prime p < 2^32, or imax + 1 if it does not within imax blocks.  Exact:
   q == 0 mod p from the first x == y mod p on, as in the mod-n run. */
static uint32_t rho_ref_block(uint64_t p, uint64_t c, uint32_t imax)
{
    uint64_t x, y = 0, q = 1;
    uint32_t r = 1, m = 256, it = 0, k, i, lim;
    for (;;) {
        x = y;
        for (i = 0; i <= r; i++) y = (y * y + c) % p;
        k = 0;
        do {
            lim = (m < r - k) ? m : r - k;
            for (i = 1; i <= lim; i++) {
                y = (y * y + c) % p;
                q = (q * (x > y ? x - y : y - x)) % p;
            }
            k += m;
            it++;
            if (it > imax) return imax + 1;
            if (q == 0) return it;
        } while (k < r);
        r *= 2;
    }
}

/* the same mod n (any n), for the pinned case's p > 2^32 */
static uint32_t rho_ref_block_mpz(const char *ps, uint32_t c, uint32_t imax)
{
    mpz_t p, x, y, q, t;
    uint32_t r = 1, m = 256, it = 0, k, i, lim, ret = imax + 1;
    mpz_init_set_str(p, ps, 10);
    mpz_init_set_ui(y, 0);
    mpz_init_set_ui(q, 1);
    mpz_inits(x, t, NULL);
    for (;;) {
        mpz_set(x, y);
        for (i = 0; i <= r; i++) { mpz_mul(y, y, y); mpz_add_ui(y, y, c); mpz_mod(y, y, p); }
        k = 0;
        do {
            lim = (m < r - k) ? m : r - k;
            for (i = 1; i <= lim; i++) {
                mpz_mul(y, y, y); mpz_add_ui(y, y, c); mpz_mod(y, y, p);
                mpz_sub(t, x, y);
                mpz_mul(q, q, t);
                mpz_mod(q, q, p);
            }
            k += m;
            it++;
            if (it > imax) goto done;
            if (mpz_sgn(q) == 0) { ret = it; goto done; }
        } while (k < r);
        r *= 2;
    }
done:
    mpz_clears(p, x, y, q, t, NULL);
    return ret;
}

static void t_vecrho_pinned_case(tk_ctx *tk)
{
    /* the construction itself, on the scalar model */
    uint32_t c;
    TK_EQ_U64(tk, rho_ref_block_mpz(RHO_P, 5, 1000), RHO_BLOCK);
    for (c = 1; c <= 9; c++)
        if (c != 5)
            TK_CHECKF(tk, rho_ref_block_mpz(RHO_P, c, 600) > 600,
                "x^2+%u finds " RHO_P " within 600 blocks", c);
}

/* the default lane set finds p in the x^2+5 lane, at the block the scalar
   schedule predicts, then stops on the prime cofactor */
static void t_vecrho_lane(tk_ctx *tk)
{
    static const uint32_t c[VECRHO_LANES] = { 3, 2, 1, 4, 5, 6, 7, 8 };
    vecrho_result_t res;
    mpz_t N, Q;
    int nf;

    if (!vf_have_vec(tk, 0)) return;
    mpz_inits(N, Q, NULL);
    vf_setN(N, RHO_P);
    mpz_set_str(Q, VF_Q, 10);
    vecrho_result_init(&res);
    nf = vecrho_brent(N, c, RHO_IMAX, 0, &res);

    TK_CHECKF(tk, nf == 1, "vecrho found %d factors, expected 1", nf);
    if (res.nfactors >= 1) {
        mpz_t p;
        mpz_init_set_str(p, RHO_P, 10);
        TK_CHECKF(tk, mpz_cmp(res.factor[0], p) == 0, "vecrho factor is not " RHO_P);
        mpz_clear(p);
        TK_CHECKF(tk, res.lane[0] == 4, "factor found in lane %d, expected 4 (x^2+5)",
            res.lane[0]);
    }
    TK_CHECKF(tk, res.gcds == RHO_BLOCK, "factor found at gcd block %u, expected %d",
        res.gcds, RHO_BLOCK);
    TK_CHECKF(tk, mpz_cmp(N, Q) == 0, "cofactor left in n is not Q");
    vecrho_result_clear(&res);
    mpz_clears(N, Q, NULL);
}

/* without x^2+5 among the lanes nothing is found in the budget */
static void t_vecrho_no_lane(tk_ctx *tk)
{
    static const uint32_t c[VECRHO_LANES] = { 1, 2, 3, 4, 6, 7, 8, 9 };
    vecrho_result_t res;
    mpz_t N, N0;
    int nf;

    if (!vf_have_vec(tk, 0)) return;
    mpz_inits(N, N0, NULL);
    vf_setN(N, RHO_P);
    mpz_set(N0, N);
    vecrho_result_init(&res);
    nf = vecrho_brent(N, c, RHO_IMAX, 0, &res);
    TK_CHECKF(tk, nf == 0, "vecrho found %d factors with no x^2+5 lane", nf);
    TK_CHECKF(tk, mpz_cmp(N, N0) == 0, "n changed although nothing was found");
    TK_CHECKF(tk, res.gcds == RHO_IMAX, "ran %u gcd blocks, expected %d", res.gcds, RHO_IMAX);
    vecrho_result_clear(&res);
    mpz_clears(N, N0, NULL);
}

/* random p (24..31 bits) times a 100-bit prime and random lane sets: vecrho
   must find p exactly when, and at the block where, the first lane of the
   scalar model does */
static void t_vecrho_vs_model(tk_ctx *tk)
{
    tk_rng *rng = tk_rng_of(tk);
    gmp_randstate_t st;
    mpz_t N, P, Q;
    int t, l, found = 0, missed = 0;
    const uint32_t imax = 400;

    if (!vf_have_vec(tk, 0)) return;
    mpz_inits(N, P, Q, NULL);
    gmp_randinit_default(st);
    gmp_randseed_ui(st, (unsigned long)tk_rng_u64(rng));

    for (t = 0; t < 40; t++) {
        uint32_t c[VECRHO_LANES], best = imax + 1, blk;
        int bestlane = -1, nf;
        vecrho_result_t res;
        uint64_t p;

        /* p < 2^31, so the model's y*y + c fits in 64 bits (and in a
           32-bit unsigned long) */
        do {
            mpz_set_ui(P, (unsigned long)tk_rng_nbits(rng, 24 + (int)tk_rng_range(rng, 7)));
            mpz_nextprime(P, P);
        } while (mpz_sizeinbase(P, 2) > 31);
        p = (uint64_t)mpz_get_ui(P);
        mpz_urandomb(Q, st, 100);
        mpz_setbit(Q, 99);
        mpz_nextprime(Q, Q);
        mpz_mul(N, P, Q);

        for (l = 0; l < VECRHO_LANES; l++) {
            c[l] = 1 + (uint32_t)tk_rng_range(rng, 50);
            blk = rho_ref_block(p, c[l], imax);
            if (blk < best) { best = blk; bestlane = l; }
        }

        vecrho_result_init(&res);
        nf = vecrho_brent(N, c, imax, 1, &res);
        if (best <= imax) {
            found++;
            TK_CHECKF(tk, nf == 1 && mpz_cmp(res.factor[0], P) == 0,
                "trial %d: p=%llu: vecrho missed p (model: lane %d, block %u)",
                t, (unsigned long long)p, bestlane, best);
            if (nf == 1) {
                TK_CHECKF(tk, res.gcds == best,
                    "trial %d: p=%llu found at block %u, model says %u",
                    t, (unsigned long long)p, res.gcds, best);
                TK_CHECKF(tk, rho_ref_block(p, c[res.lane[0]], imax) == best,
                    "trial %d: p=%llu found in lane %d (c=%u), which the model "
                    "does not have finding it at block %u",
                    t, (unsigned long long)p, res.lane[0], c[res.lane[0]], best);
            }
        } else {
            missed++;
            TK_CHECKF(tk, nf == 0, "trial %d: p=%llu: vecrho found %d factors, model none",
                t, (unsigned long long)p, nf);
        }
        vecrho_result_clear(&res);
    }
    if (tk_verbose(tk))
        printf("        vecrho vs model: %d found, %d not found (both as predicted)\n",
            found, missed);
    gmp_randclear(st);
    mpz_clears(N, P, Q, NULL);
}

/* several small factors: all are divided out, the prime cofactor is left */
static void t_vecrho_multi(tk_ctx *tk)
{
    static const uint32_t c[VECRHO_LANES] = { 3, 2, 1, 4, 5, 6, 7, 8 };
    static const char *ps[] = { "1000003", "1048583", "2000003" };
    vecrho_result_t res;
    mpz_t N, Q, prod;
    int i, nf;

    if (!vf_have_vec(tk, 0)) return;
    mpz_inits(N, Q, prod, NULL);
    mpz_set_str(Q, VF_Q, 10);
    mpz_set(N, Q);
    for (i = 0; i < 3; i++) {
        mpz_set_str(prod, ps[i], 10);
        mpz_mul(N, N, prod);
    }
    vecrho_result_init(&res);
    nf = vecrho_brent(N, c, 1000, 0, &res);
    TK_CHECKF(tk, nf == 3, "vecrho found %d factors, expected 3", nf);
    mpz_set(prod, N);
    for (i = 0; i < res.nfactors; i++) {
        TK_CHECKF(tk, mpz_probab_prime_p(res.factor[i], 30) > 0, "factor %d is not prime", i);
        mpz_mul(prod, prod, res.factor[i]);
    }
    TK_CHECKF(tk, mpz_cmp(N, Q) == 0, "cofactor is not Q");
    mpz_set(N, Q);
    for (i = 0; i < 3; i++) {
        mpz_t t;
        mpz_init_set_str(t, ps[i], 10);
        mpz_mul(N, N, t);
        mpz_clear(t);
    }
    TK_CHECKF(tk, mpz_cmp(prod, N) == 0, "factors * cofactor != input");
    vecrho_result_clear(&res);
    mpz_clears(N, Q, prod, NULL);
}

/* brent_loop (what rho() and factor() call): use_vecrho picks the 8-lane
   rho, which finds p; the serial rho on x^2 + 3, 2, 1 does not */
static void t_vecrho_brent_loop(tk_ctx *tk)
{
    int use;
    if (!vf_have_vec(tk, 0)) return;
    for (use = 1; use >= 0; use--) {
        mpz_t N;
        fact_obj_t *fobj;
        mpz_init(N);
        vf_setN(N, RHO_P);
        fobj = vf_fobj(N);
        mpz_set(fobj->rho_obj.gmp_n, N);
        fobj->rho_obj.iterations = RHO_IMAX;
        fobj->rho_obj.use_vecrho = use;
        brent_loop(fobj);
        if (use)
            TK_CHECKF(tk, vf_has(fobj, RHO_P), "vecrho (use_vecrho=1) did not find " RHO_P);
        else
            TK_CHECKF(tk, !vf_has(fobj, RHO_P), "serial rho (use_vecrho=0) found " RHO_P
                ", which needs x^2+5");
        free_factobj(fobj);
        mpz_clear(N);
    }
}

/* ================================================================== *
 * vecppm1 (pollard_loop with use_vecppm1)
 * ================================================================== */
typedef struct {
    int use_vec, lanes, fft, b2_default;
    uint64_t B2;
} ppm1_cfg;

/* run pollard_loop on p*Q; returns 1 if p was found.  sides/B2 out: what the
   run says it covered */
static int ppm1_run(const char *p, ppm1_cfg cfg, int *sides, double *lastB2)
{
    mpz_t N;
    fact_obj_t *fobj;
    int found;
    mpz_init(N);
    vf_setN(N, p);
    fobj = vf_fobj(N);
    mpz_set(fobj->pm1_obj.gmp_n, N);
    fobj->pm1_obj.B1 = PPM1_B1;
    fobj->pm1_obj.B2 = cfg.B2;
    fobj->pm1_obj.stg2_is_default = cfg.b2_default;
    fobj->pm1_obj.use_vecppm1 = cfg.use_vec;
    fobj->pm1_obj.vec_stg2_lanes = cfg.lanes;
    fobj->pm1_obj.vec_stg2_fft = cfg.fft;
    fobj->pp1_obj.lcg_state = 0x9e3779b97f4a7c15ULL;   /* fixed bases */
    pollard_loop(fobj);
    found = vf_has(fobj, p);
    if (sides) *sides = fobj->pm1_obj.last_sides;
    if (lastB2) *lastB2 = fobj->pm1_obj.last_B2;
    free_factobj(fobj);
    mpz_clear(N);
    return found;
}

static void t_ppm1_stage1(tk_ctx *tk)
{
    ppm1_cfg cfg = { 1, 0, 0, 0, PPM1_B1 };
    int sides = 0;
    if (!vf_have_vec(tk, 1)) return;
    TK_CHECKF(tk, ppm1_run(PPM1_S1, cfg, &sides, NULL),
        "vec P+/-1 stage 1 missed " PPM1_S1 " (p-1 and p+1 both B1-smooth)");
    TK_CHECKF(tk, sides == 2, "last_sides = %d: the vectorized P+/-1 did not run", sides);
    /* the stage 2 input is not found by stage 1 */
    TK_CHECKF(tk, !ppm1_run(PPM1_S2, cfg, NULL, NULL),
        "vec P+/-1 found " PPM1_S2 " with B2 = B1");
}

static void t_ppm1_gmpecm_stage2(tk_ctx *tk)
{
    ppm1_cfg cfg = { 1, 2, 0, 0, PPM1_B2 };
    double b2 = 0;
    int sides = 0;
    if (!vf_have_vec(tk, 1)) return;
    TK_CHECKF(tk, ppm1_run(PPM1_S2, cfg, &sides, &b2),
        "vec P+/-1 with GMP-ECM stage 2 on 2 lanes missed " PPM1_S2);
    TK_CHECKF(tk, sides == 2, "last_sides = %d: the vectorized P+/-1 did not run", sides);
    TK_CHECKF(tk, b2 >= PPM1_S2_BIG, "reported B2 %.0f < %d", b2, PPM1_S2_BIG);
    /* 0 lanes: no stage 2 at all */
    cfg.lanes = 0;
    TK_CHECKF(tk, !ppm1_run(PPM1_S2, cfg, NULL, NULL),
        "vec P+/-1 found " PPM1_S2 " with vec_stg2_lanes = 0");
}

static void t_ppm1_fft_stage2(tk_ctx *tk)
{
    ppm1_cfg cfg = { 1, 0, 1, 0, PPM1_B2 };
    double b2 = 0;
    if (!vf_have_vec(tk, 1)) return;
    TK_CHECKF(tk, ppm1_run(PPM1_S2, cfg, NULL, &b2),
        "vec P+/-1 FFT stage 2 (vec_stg2_fft = 1, B2 = 1e6) missed " PPM1_S2);
    TK_CHECKF(tk, b2 >= PPM1_B2, "FFT stage 2 B2 %.0f < requested %d", b2, PPM1_B2);

    /* automatic B2 (memory limit) */
    cfg.fft = 2;
    cfg.b2_default = 1;
    b2 = 0;
    {
        int f = ppm1_run(PPM1_S2, cfg, NULL, &b2);
        TK_CHECKF(tk, b2 > PPM1_B1, "auto-B2 FFT stage 2 reported B2 %.0f", b2);
        TK_CHECKF(tk, f == (b2 >= PPM1_S2_BIG),
            "auto-B2 FFT stage 2: B2 = %.0f but p %s found", b2, f ? "was" : "was not");
    }
}

static void t_ppm1_novec(tk_ctx *tk)
{
    /* GMP-ECM's P-1: p - 1's large prime 486449 is below B2 */
    ppm1_cfg cfg = { 0, 2, 0, 0, PPM1_B2 };
    int sides = 0;
    TK_CHECKF(tk, ppm1_run(PPM1_S2, cfg, &sides, NULL),
        "GMP-ECM P-1 (use_vecppm1 = 0) missed " PPM1_S2);
    TK_CHECKF(tk, sides == 1, "last_sides = %d: expected GMP-ECM P-1 (1 side)", sides);
}

/* ================================================================== *
 * AVX-ECM (ecm_loop)
 * ================================================================== */
typedef struct {
    int curve;      /* 0 Suyama, 1 Edwards x-only, 2 Edwards stage 1 */
    int stg2;       /* avx_stg2_fft: 0 pairing, 1 FFT/EDS, 2 auto B2 */
    int eds;        /* 1 EDS, 0 FFT */
    uint64_t B2;
} ecm_cfg;

static int ecm_run(const char *p, uint64_t sigma, ecm_cfg cfg, double *lastB2)
{
    mpz_t N;
    fact_obj_t *fobj;
    int found;
    mpz_init(N);
    vf_setN(N, p);
    fobj = vf_fobj(N);
    mpz_set(fobj->ecm_obj.gmp_n, N);
    fobj->ecm_obj.B1 = ECM_B1;
    fobj->ecm_obj.B2 = cfg.B2;
    fobj->ecm_obj.stg2_is_default = 0;
    fobj->ecm_obj.num_curves = 8;
    fobj->ecm_obj.sigma = sigma;
    fobj->ecm_obj.avx_curve = cfg.curve;
    fobj->ecm_obj.avx_stg2_fft = cfg.stg2;
    fobj->ecm_obj.avx_stg2_eds = cfg.eds;
    fobj->ecm_obj.prefer_gmpecm = 0;
    fobj->ecm_obj.prefer_gmpecm_stg2 = 0;
    ecm_loop(fobj);
    found = vf_has(fobj, p);
    if (lastB2) *lastB2 = fobj->ecm_obj.last_cp.B2;
    free_factobj(fobj);
    mpz_clear(N);
    return found;
}

static void t_avxecm_stage1(tk_ctx *tk)
{
    ecm_cfg c;
    if (!vf_have_vec(tk, 0)) return;
    c.stg2 = 1; c.eds = 1; c.B2 = ECM_B1;
    c.curve = 2;
    TK_CHECKF(tk, ecm_run(EDW_S1, EDW_S1_SIG, c, NULL), "Edwards stage 1 missed " EDW_S1);
    c.curve = 1;
    TK_CHECKF(tk, ecm_run(EDW_S1, EDW_S1_SIG, c, NULL),
        "Edwards (x-only stage 1) missed " EDW_S1);
    /* lanes run sigma..sigma+7: sigma-5 puts the curve in lane 5 */
    c.curve = 2;
    TK_CHECKF(tk, ecm_run(EDW_S1, EDW_S1_SIG - 5, c, NULL),
        "Edwards stage 1 missed " EDW_S1 " with its sigma in lane 5");
    c.curve = 0;
    TK_CHECKF(tk, ecm_run(SUY_S1, SUY_S1_SIG, c, NULL), "Suyama stage 1 missed " SUY_S1);
    /* the stage 2 inputs need stage 2 */
    c.curve = 2;
    TK_CHECKF(tk, !ecm_run(EDW_S2, EDW_S2_SIG, c, NULL), "found " EDW_S2 " with B2 = B1");
    c.curve = 0;
    TK_CHECKF(tk, !ecm_run(SUY_S2, SUY_S2_SIG, c, NULL), "found " SUY_S2 " with B2 = B1");
}

static void ecm_stage2_case(tk_ctx *tk, int eds)
{
    ecm_cfg c;
    double b2 = 0;
    const char *what = eds ? "EDS" : "FFT";
    c.stg2 = 1; c.eds = eds; c.B2 = ECM_B2;
    c.curve = 2;
    TK_CHECKF(tk, ecm_run(EDW_S2, EDW_S2_SIG, c, &b2), "%s stage 2 missed " EDW_S2, what);
    TK_CHECKF(tk, b2 >= ECM_B2, "%s stage 2 ran B2 = %.0f < %d", what, b2, ECM_B2);
    c.curve = 1;
    TK_CHECKF(tk, ecm_run(EDW_S2, EDW_S2_SIG, c, NULL),
        "%s stage 2 after x-only stage 1 missed " EDW_S2, what);
    c.curve = 0;
    TK_CHECKF(tk, ecm_run(SUY_S2, SUY_S2_SIG, c, NULL),
        "%s stage 2 (Suyama) missed " SUY_S2, what);
}

static void t_avxecm_eds(tk_ctx *tk)
{
    if (!vf_have_vec(tk, 0)) return;
    ecm_stage2_case(tk, 1);
}

static void t_avxecm_fft(tk_ctx *tk)
{
    if (!vf_have_vec(tk, 0)) return;
    ecm_stage2_case(tk, 0);
}

/* ================================================================== *
 * command line: run the yafu binary
 * ================================================================== */
static char vf_bin[4096];
static int  vf_bin_state = 0;   /* 0 unknown, 1 found, -1 missing */

static int vf_find_bin(void)
{
    const char *env;
    char cwd[3072];
    FILE *f;

    if (vf_bin_state != 0)
        return vf_bin_state > 0;
    env = getenv("YAFU_BIN");
    if (env != NULL && env[0] != 0)
        snprintf(vf_bin, sizeof vf_bin, "%s", env);
    else if (VF_GETCWD(cwd, sizeof cwd) != NULL)
        snprintf(vf_bin, sizeof vf_bin, "%s/yafu%s", cwd, VF_EXE);
    else {
        vf_bin_state = -1;
        return 0;
    }
    f = fopen(vf_bin, "rb");
    if (f == NULL) {
        printf("        note: yafu binary not found at %s (set YAFU_BIN); "
            "skipping command-line tests\n", vf_bin);
        vf_bin_state = -1;
        return 0;
    }
    fclose(f);
    vf_bin_state = 1;
    return 1;
}

static char *vf_slurp(const char *path)
{
    FILE *f = fopen(path, "rb");
    long n;
    char *buf, *r, *w;
    if (f == NULL) return NULL;
    fseek(f, 0, SEEK_END);
    n = ftell(f);
    fseek(f, 0, SEEK_SET);
    buf = (char *)malloc((size_t)n + 1);
    n = (long)fread(buf, 1, (size_t)n, f);
    buf[n] = 0;
    fclose(f);
    for (r = w = buf; *r; r++)          /* drop CRs (Windows line ends) */
        if (*r != '\r') *w++ = *r;
    *w = 0;
    return buf;
}

typedef struct {
    char dir[1024];
    char *out;      /* stdout + stderr */
    char *log;      /* factor.log ("" if none) */
    int status;     /* system()'s return: nonzero if yafu crashed or failed */
} vf_run_t;

static void vf_run_free(vf_run_t *r)
{
    free(r->out);
    free(r->log);
    r->out = r->log = NULL;
}

/* run yafu with 'args' in ./yafu_test_vecfact.tmp/<tag>/ */
static int vf_run(tk_ctx *tk, const char *tag, const char *args, vf_run_t *r)
{
    static const char *junk[] = { "factor.log", "session.log", "factor.json",
        "out.txt", "siqs.dat" };
    char path[1200], cmd[8192];
    size_t i;

    memset(r, 0, sizeof *r);
    VF_MKDIR("yafu_test_vecfact.tmp");
    snprintf(r->dir, sizeof r->dir, "yafu_test_vecfact.tmp/%s", tag);
    VF_MKDIR(r->dir);
    for (i = 0; i < sizeof junk / sizeof junk[0]; i++) {
        snprintf(path, sizeof path, "%s/%s", r->dir, junk[i]);
        remove(path);
    }
#if defined(_WIN32)
    for (i = 0; r->dir[i]; i++) if (r->dir[i] == '/') r->dir[i] = '\\';
    snprintf(cmd, sizeof cmd, "\"cd /d \"%s\" && \"%s\" %s > out.txt 2>&1\"", r->dir, vf_bin, args);
#else
    snprintf(cmd, sizeof cmd, "cd '%s' && '%s' %s > out.txt 2>&1", r->dir, vf_bin, args);
#endif
    fflush(stdout);
    r->status = system(cmd);
    snprintf(path, sizeof path, "%s/out.txt", r->dir);
    r->out = vf_slurp(path);
    snprintf(path, sizeof path, "%s/factor.log", r->dir);
    r->log = vf_slurp(path);
    if (r->log == NULL) {
        r->log = (char *)malloc(1);
        r->log[0] = 0;
    }
    if (r->out == NULL) {
        TK_CHECKF(tk, 0, "%s: could not run yafu", tag);
        free(r->log);
        r->log = NULL;
        return 0;
    }
    TK_CHECKF(tk, r->status == 0, "%s: yafu exited with status %d (crash?); args: %s",
        tag, r->status, args);
    if (tk_verbose(tk))
        printf("        %s: yafu %s -> status %d\n", tag, args, r->status);
    return 1;
}

static int vf_has_text(const char *s, const char *what)
{
    return s != NULL && strstr(s, what) != NULL;
}

/* number after 'key' in s (first occurrence), or -1 */
static double vf_num_after(const char *s, const char *key)
{
    const char *p = s ? strstr(s, key) : NULL;
    return p ? atof(p + strlen(key)) : -1.0;
}

/* factor.log's AVX-ECM record of factor p:
   "prp14 = p (curve=0 stg=2 B1=10000 B2=1000163 sigma=628720319 thread=0 vecpos=0)" */
typedef struct { int found, stg, vecpos; double B2; unsigned long long sigma; } vf_ecmrec;

static vf_ecmrec vf_ecm_record(const char *log, const char *p)
{
    vf_ecmrec rec = { 0, -1, -1, -1.0, 0 };
    char key[128];
    const char *q;
    snprintf(key, sizeof key, " = %s (curve=", p);
    q = strstr(log, key);
    if (q == NULL) return rec;
    rec.found = 1;
    q += strlen(key);
    {
        const char *e = strchr(q, ')');
        char buf[256];
        size_t n = e ? (size_t)(e - q) : strlen(q);
        if (n >= sizeof buf) n = sizeof buf - 1;
        memcpy(buf, q, n);
        buf[n] = 0;
        rec.stg = (int)vf_num_after(buf, "stg=");
        rec.B2 = vf_num_after(buf, "B2=");
        rec.vecpos = (int)vf_num_after(buf, "vecpos=");
        q = strstr(buf, "sigma=");
        if (q) rec.sigma = strtoull(q + 6, NULL, 10);
    }
    return rec;
}

/* ---- rho ---- */
static void t_cli_rho(tk_ctx *tk)
{
    vf_run_t r;
    if (!vf_find_bin()) return;
    if (!vf_have_vec(tk, 0)) return;

    if (vf_run(tk, "rho_vec", "\"rho(" RHO_P "*" VF_Q ")\" -rhomax 300", &r)) {
        TK_CHECKF(tk, vf_has_text(r.out, "rho: x^2 + {3,2,1,4,5,6,7,8} (8 lanes), starting 300 iterations"),
            "rho: no 8-lane start line (default lanes, -rhomax 300)");
        TK_CHECKF(tk, vf_has_text(r.out, "rho: found prp11 factor = " RHO_P),
            "rho: 8-lane rho did not find " RHO_P);
        TK_CHECKF(tk, vf_has_text(r.log, "prp11 = " RHO_P), "rho: factor.log lacks prp11 = " RHO_P);
        vf_run_free(&r);
    }
    if (vf_run(tk, "rho_novecrho", "\"rho(" RHO_P "*" VF_Q ")\" -rhomax 300 -novecrho", &r)) {
        TK_CHECKF(tk, !vf_has_text(r.out, "(8 lanes)"), "-novecrho: the 8-lane rho ran");
        TK_CHECKF(tk, vf_has_text(r.out, "rho: x^2 + 3, starting 300 iterations") &&
            vf_has_text(r.out, "rho: x^2 + 1, starting 300 iterations"),
            "-novecrho: serial x^2+3 .. x^2+1 lines missing");
        TK_CHECKF(tk, !vf_has_text(r.out, "found prp11"),
            "-novecrho: serial rho found " RHO_P ", which needs x^2+5");
        vf_run_free(&r);
    }
}

/* ---- vecppm1 ---- */
#define PM1_ARGS(p, b2) "\"pm1(" p "*" VF_Q ")\" -v -B1pm1 10000 -B2pm1 " b2

static void t_cli_ppm1_lanes(tk_ctx *tk)
{
    vf_run_t r;
    if (!vf_find_bin()) return;
    if (!vf_have_vec(tk, 1)) return;

    if (vf_run(tk, "pm1_stage1", PM1_ARGS(PPM1_S1, "10000"), &r)) {
        TK_CHECKF(tk, vf_has_text(r.out, "pm1: using vec P+/-1 with 8 bases, GMP-ECM stage 2 on 2 lanes"),
            "pm1 default: no 'vec P+/-1 ... on 2 lanes' line");
        TK_CHECKF(tk, vf_has_text(r.out, "factor = " PPM1_S1 " in vec P+/-1 stage 1"),
            "pm1: " PPM1_S1 " not found in vec P+/-1 stage 1");
        vf_run_free(&r);
    }
    if (vf_run(tk, "pm1_b2eqb1", PM1_ARGS(PPM1_S2, "10000"), &r)) {
        TK_CHECKF(tk, !vf_has_text(r.out, "factor = " PPM1_S2),
            "pm1: found " PPM1_S2 " with B2 = B1");
        vf_run_free(&r);
    }
    if (vf_run(tk, "pm1_default", PM1_ARGS(PPM1_S2, "1000000"), &r)) {
        TK_CHECKF(tk, vf_has_text(r.out, "factor = " PPM1_S2 " in vec P+/-1 stage 2"),
            "pm1 default (GMP-ECM stage 2 on 2 lanes): " PPM1_S2 " not found in stage 2");
        vf_run_free(&r);
    }
    if (vf_run(tk, "pm1_stg2_0", PM1_ARGS(PPM1_S2, "1000000") " -vecppm1_stg2 0", &r)) {
        TK_CHECKF(tk, vf_has_text(r.out, "GMP-ECM stage 2 on 0 lanes"),
            "-vecppm1_stg2 0: no 'on 0 lanes' line");
        TK_CHECKF(tk, !vf_has_text(r.out, "factor = " PPM1_S2),
            "-vecppm1_stg2 0: found " PPM1_S2 " without a stage 2");
        vf_run_free(&r);
    }
    if (vf_run(tk, "pm1_stg2_5", PM1_ARGS(PPM1_S2, "1000000") " -vecppm1_stg2 5", &r)) {
        TK_CHECKF(tk, vf_has_text(r.out, "GMP-ECM stage 2 on 5 lanes"),
            "-vecppm1_stg2 5: no 'on 5 lanes' line");
        TK_CHECKF(tk, vf_has_text(r.out, "factor = " PPM1_S2 " in vec P+/-1 stage 2"),
            "-vecppm1_stg2 5: " PPM1_S2 " not found in stage 2");
        vf_run_free(&r);
    }
    if (vf_run(tk, "pm1_bad", PM1_ARGS(PPM1_S1, "10000") " -vecppm1_stg2 9 -vecppm1_fft 3", &r)) {
        TK_CHECKF(tk, vf_has_text(r.out, "vecppm1_stg2 must be 0..8; ignoring"),
            "-vecppm1_stg2 9 not rejected");
        TK_CHECKF(tk, vf_has_text(r.out, "vecppm1_fft must be 0..2; ignoring"),
            "-vecppm1_fft 3 not rejected");
        TK_CHECKF(tk, vf_has_text(r.out, "GMP-ECM stage 2 on 2 lanes"),
            "rejected options did not leave the defaults");
        vf_run_free(&r);
    }
}

static void t_cli_ppm1_fft(tk_ctx *tk)
{
    vf_run_t r;
    if (!vf_find_bin()) return;
    if (!vf_have_vec(tk, 1)) return;

    if (vf_run(tk, "pm1_fft1", PM1_ARGS(PPM1_S2, "1000000") " -vecppm1_fft 1", &r)) {
        double b2 = vf_num_after(r.out, "pm1: FFT stage 2: B2 = ");
        TK_CHECKF(tk, vf_has_text(r.out, "FFT stage 2 on all lanes (GMP-ECM-sized B2)"),
            "-vecppm1_fft 1: no 'FFT stage 2 on all lanes' line");
        TK_CHECKF(tk, b2 >= 1000000, "-vecppm1_fft 1: FFT stage 2 B2 %.0f < requested 1e6", b2);
        TK_CHECKF(tk, vf_has_text(r.out, "factor = " PPM1_S2 " in vec P+/-1 stage 2"),
            "-vecppm1_fft 1: " PPM1_S2 " not found in stage 2");
        vf_run_free(&r);
    }
    /* automatic B2: no -B2pm1 */
    if (vf_run(tk, "pm1_fft2", "\"pm1(" PPM1_S2 "*" VF_Q ")\" -v -B1pm1 10000 -vecppm1_fft 2", &r)) {
        double b2 = vf_num_after(r.out, "pm1: FFT stage 2: B2 = ");
        int found = vf_has_text(r.out, "factor = " PPM1_S2 " in vec P+/-1 stage 2");
        TK_CHECKF(tk, vf_has_text(r.out, "FFT stage 2 on all lanes (automatic B2)"),
            "-vecppm1_fft 2: no '(automatic B2)' line");
        TK_CHECKF(tk, b2 > PPM1_B1, "-vecppm1_fft 2: no FFT stage 2 B2 reported");
        TK_CHECKF(tk, found == (b2 >= PPM1_S2_BIG),
            "-vecppm1_fft 2: B2 = %.0f but " PPM1_S2 " %s found", b2, found ? "was" : "was not");
        vf_run_free(&r);
    }
    /* the FFT stage 2 memory limit is -avxecm_stg2mem */
    if (vf_run(tk, "pm1_fft_mem", PM1_ARGS(PPM1_S2, "1000000") " -vecppm1_fft 1 -avxecm_stg2mem 32", &r)) {
        TK_CHECKF(tk, vf_has_text(r.out, "(limit 32 MB/thread"),
            "-avxecm_stg2mem 32: pm1 FFT stage 2 does not report a 32 MB limit");
        vf_run_free(&r);
    }
}

static void t_cli_ppm1_novec(tk_ctx *tk)
{
    vf_run_t r;
    if (!vf_find_bin()) return;
    if (vf_run(tk, "pm1_novec", PM1_ARGS(PPM1_S2, "1000000") " -novecppm1", &r)) {
        TK_CHECKF(tk, !vf_has_text(r.out, "vec P+/-1"), "-novecppm1: the vec P+/-1 ran");
        TK_CHECKF(tk, vf_has_text(r.out, "pm1: found prp16 factor = " PPM1_S2),
            "-novecppm1: GMP-ECM P-1 did not find " PPM1_S2);
        vf_run_free(&r);
    }
}

/* ---- AVX-ECM ---- */
#define ECM_ARGS(p, sig, b2) "\"ecm(" p "*" VF_Q ",8)\" -sigma " sig " -B1ecm 10000 -threads 1 -v -v" b2

/* p was found in stage 'stg' (the -v -v line "found factor p in stage N in
   thread 0, vec position V, with sigma = S"), and factor.log records it with
   that sigma and lane and, for stage 2, B2 >= minB2.  (factor.log's own stg=
   field is not used: with B2 = B1 an empty stage 2 still runs and finds a
   stage 1 factor again, and that later record is the one logged.) */
static void vf_expect_ecm(tk_ctx *tk, const char *what, vf_run_t *r, const char *p,
    int stg, double minB2, unsigned long long sigma, int vecpos)
{
    vf_ecmrec rec = vf_ecm_record(r->log, p);
    char line[256];

    snprintf(line, sizeof line, "found factor %s in stage %d in thread 0, vec position %d, "
        "with sigma = %llu", p, stg, vecpos, sigma);
    TK_CHECKF(tk, vf_has_text(r->out, line), "%s: no '%s'", what, line);
    if (stg == 2) {
        snprintf(line, sizeof line, "found factor %s in stage 1", p);
        TK_CHECKF(tk, !vf_has_text(r->out, line), "%s: %s was found in stage 1", what, p);
    }

    TK_CHECKF(tk, rec.found, "%s: factor.log has no record of %s", what, p);
    if (!rec.found) return;
    if (minB2 > 0)
        TK_CHECKF(tk, rec.B2 >= minB2, "%s: factor.log B2 = %.0f < %.0f", what, rec.B2, minB2);
    TK_CHECKF(tk, rec.sigma == sigma, "%s: factor.log sigma %llu, expected %llu", what,
        rec.sigma, sigma);
    TK_CHECKF(tk, rec.vecpos == vecpos, "%s: factor.log lane %d, expected %d", what,
        rec.vecpos, vecpos);
}

#define S_EDW_S1   "191686241"
#define S_EDW_S1m5 "191686236"
#define S_EDW_S2   "628720319"
#define S_SUY_S2   "1007306036"

static void t_cli_ecm_stage1(tk_ctx *tk)
{
    vf_run_t r;
    if (!vf_find_bin()) return;
    if (!vf_have_vec(tk, 0)) return;
    if (vf_run(tk, "ecm_s1", ECM_ARGS(EDW_S1, S_EDW_S1, " -B2ecm 10000"), &r)) {
        TK_CHECKF(tk, vf_has_text(r.out, "using Edwards extended-coordinate arithmetic in stage 1"),
            "default -avxecm_curve: not the Edwards stage 1");
        vf_expect_ecm(tk, "Edwards stage 1", &r, EDW_S1, 1, 0, EDW_S1_SIG, 0);
        vf_run_free(&r);
    }
    /* the curve with sigma s runs in lane j when -sigma is s - j */
    if (vf_run(tk, "ecm_s1_lane5", ECM_ARGS(EDW_S1, S_EDW_S1m5, " -B2ecm 10000"), &r)) {
        vf_expect_ecm(tk, "-sigma s-5", &r, EDW_S1, 1, 0, EDW_S1_SIG, 5);
        vf_run_free(&r);
    }
    if (vf_run(tk, "ecm_s1_xonly", ECM_ARGS(EDW_S1, S_EDW_S1, " -B2ecm 10000 -avxecm_curve 1"), &r)) {
        TK_CHECKF(tk, vf_has_text(r.out, "using X-coord-only Montgomery differential arithmetic in stage 1"),
            "-avxecm_curve 1: not the x-only stage 1");
        vf_expect_ecm(tk, "-avxecm_curve 1", &r, EDW_S1, 1, 0, EDW_S1_SIG, 0);
        vf_run_free(&r);
    }
    if (vf_run(tk, "ecm_s2_b2eqb1", ECM_ARGS(EDW_S2, S_EDW_S2, " -B2ecm 10000"), &r)) {
        TK_CHECKF(tk, !vf_ecm_record(r.log, EDW_S2).found, "found " EDW_S2 " with B2 = B1");
        TK_CHECKF(tk, !vf_has_text(r.out, "stage 2: B2 ="), "B2 = B1 but a stage 2 was set up");
        vf_run_free(&r);
    }
}

static void t_cli_ecm_stg2_modes(tk_ctx *tk)
{
    vf_run_t r;
    if (!vf_find_bin()) return;
    if (!vf_have_vec(tk, 0)) return;

    /* default: EDS */
    if (vf_run(tk, "ecm_eds", ECM_ARGS(EDW_S2, S_EDW_S2, " -B2ecm 1000000"), &r)) {
        TK_CHECKF(tk, vf_has_text(r.out, "ecm: EDS stage 2: B2 = "), "default: no EDS stage 2");
        TK_CHECKF(tk, vf_num_after(r.out, "ecm: EDS stage 2: B2 = ") >= ECM_B2,
            "EDS stage 2 B2 below the requested 1e6");
        vf_expect_ecm(tk, "EDS", &r, EDW_S2, 2, ECM_B2, EDW_S2_SIG, 0);
        vf_run_free(&r);
    }
    /* -avxecm_eds, -avxecm_stg2 1: the same */
    if (vf_run(tk, "ecm_eds_flag", ECM_ARGS(EDW_S2, S_EDW_S2, " -B2ecm 1000000 -avxecm_stg2 1 -avxecm_eds"), &r)) {
        TK_CHECKF(tk, vf_has_text(r.out, "ecm: EDS stage 2: B2 = "), "-avxecm_eds: no EDS stage 2");
        vf_expect_ecm(tk, "-avxecm_eds", &r, EDW_S2, 2, ECM_B2, EDW_S2_SIG, 0);
        vf_run_free(&r);
    }
    /* -avxecm_fft */
    if (vf_run(tk, "ecm_fft", ECM_ARGS(EDW_S2, S_EDW_S2, " -B2ecm 1000000 -avxecm_fft"), &r)) {
        TK_CHECKF(tk, vf_has_text(r.out, "ecm: FFT stage 2: B2 = "), "-avxecm_fft: no FFT stage 2");
        TK_CHECKF(tk, !vf_has_text(r.out, "EDS stage 2"), "-avxecm_fft: the EDS stage 2 ran");
        vf_expect_ecm(tk, "-avxecm_fft", &r, EDW_S2, 2, ECM_B2, EDW_S2_SIG, 0);
        vf_run_free(&r);
    }
    /* -avxecm_stg2 0: prime pairing, B2 exactly as given */
    if (vf_run(tk, "ecm_pairing", ECM_ARGS(EDW_S2, S_EDW_S2, " -B2ecm 1000000 -avxecm_stg2 0"), &r)) {
        TK_CHECKF(tk, !vf_has_text(r.out, "EDS stage 2") && !vf_has_text(r.out, "FFT stage 2"),
            "-avxecm_stg2 0: an EDS/FFT stage 2 ran instead of pairing");
        vf_expect_ecm(tk, "-avxecm_stg2 0 (pairing)", &r, EDW_S2, 2, ECM_B2, EDW_S2_SIG, 0);
        vf_run_free(&r);
    }
    /* Suyama curves, through each continuation */
    if (vf_run(tk, "ecm_suy_eds", ECM_ARGS(SUY_S2, S_SUY_S2, " -B2ecm 1000000 -avxecm_curve 0"), &r)) {
        TK_CHECKF(tk, !vf_has_text(r.out, "twisted Edwards"), "-avxecm_curve 0: Edwards curves ran");
        vf_expect_ecm(tk, "Suyama + EDS", &r, SUY_S2, 2, ECM_B2, SUY_S2_SIG, 0);
        vf_run_free(&r);
    }
    if (vf_run(tk, "ecm_suy_fft", ECM_ARGS(SUY_S2, S_SUY_S2, " -B2ecm 1000000 -avxecm_curve 0 -avxecm_fft"), &r)) {
        vf_expect_ecm(tk, "Suyama + FFT", &r, SUY_S2, 2, ECM_B2, SUY_S2_SIG, 0);
        vf_run_free(&r);
    }
    if (vf_run(tk, "ecm_suy_pair", ECM_ARGS(SUY_S2, S_SUY_S2, " -B2ecm 1000000 -avxecm_curve 0 -avxecm_stg2 0"), &r)) {
        vf_expect_ecm(tk, "Suyama + pairing", &r, SUY_S2, 2, ECM_B2, SUY_S2_SIG, 0);
        vf_run_free(&r);
    }
}

/* -avxecm_stg2 2 (B2 from the memory limit) and -avxecm_stg2mem */
static void t_cli_ecm_stg2mem(tk_ctx *tk)
{
    vf_run_t r;
    double b2big = -1, b2small = -1;
    if (!vf_find_bin()) return;
    if (!vf_have_vec(tk, 0)) return;

    if (vf_run(tk, "ecm_auto", ECM_ARGS(EDW_S2, S_EDW_S2, " -avxecm_stg2 2"), &r)) {
        vf_ecmrec rec = vf_ecm_record(r.log, EDW_S2);
        b2big = vf_num_after(r.out, "ecm: EDS stage 2: B2 = ");
        TK_CHECKF(tk, vf_has_text(r.out, "B2 chosen for the memory limit"),
            "-avxecm_stg2 2: B2 not chosen for the memory limit");
        TK_CHECKF(tk, vf_has_text(r.out, "(limit 256 MB/thread)"),
            "-avxecm_stg2 2: default limit is not 256 MB/thread");
        TK_CHECKF(tk, rec.found == (b2big >= EDW_S2_BIG),
            "auto B2 = %.0f but " EDW_S2 " %s found", b2big, rec.found ? "was" : "was not");
        vf_run_free(&r);
    }
    if (vf_run(tk, "ecm_auto_1mb", ECM_ARGS(EDW_S2, S_EDW_S2, " -avxecm_stg2 2 -avxecm_stg2mem 1"), &r)) {
        vf_ecmrec rec = vf_ecm_record(r.log, EDW_S2);
        const char *m = strstr(r.out, " MB/thread +");
        b2small = vf_num_after(r.out, "stage 2: B2 = ");
        TK_CHECKF(tk, vf_has_text(r.out, "(limit 1 MB/thread"),
            "-avxecm_stg2mem 1: limit not reported as 1 MB/thread");
        TK_CHECKF(tk, m != NULL, "-avxecm_stg2mem 1: no stage 2 memory line");
        if (m != NULL) {
            /* "ecm: EDS stage 2: <mb> MB/thread + ..." */
            const char *s = m;
            while (s > r.out && s[-1] != ':') s--;
            TK_CHECKF(tk, atof(s) <= 1.0, "-avxecm_stg2mem 1: stage 2 uses %.1f MB/thread",
                atof(s));
        }
        TK_CHECKF(tk, b2small > 0 && b2big > 0 && b2small < b2big,
            "-avxecm_stg2mem 1: B2 %.0f not below the 256 MB B2 %.0f", b2small, b2big);
        TK_CHECKF(tk, rec.found == (b2small >= EDW_S2_BIG),
            "1 MB auto B2 = %.0f but " EDW_S2 " %s found", b2small, rec.found ? "was" : "was not");
        vf_run_free(&r);
    }
}

/* -avxecm_bs: a Brent-Suyama polynomial forces the FFT continuation */
static void t_cli_ecm_bs(tk_ctx *tk)
{
    vf_run_t r;
    if (!vf_find_bin()) return;
    if (!vf_have_vec(tk, 0)) return;
    if (vf_run(tk, "ecm_bs_p3", ECM_ARGS(EDW_S2, S_EDW_S2, " -B2ecm 1000000 -avxecm_bs p3"), &r)) {
        TK_CHECKF(tk, vf_has_text(r.out, "Brent-Suyama requested: using the FFT stage 2"),
            "-avxecm_bs p3: EDS not replaced by FFT");
        TK_CHECKF(tk, vf_has_text(r.out, "Brent-Suyama with x^S of degree 3"),
            "-avxecm_bs p3: no x^3 Brent-Suyama");
        vf_expect_ecm(tk, "-avxecm_bs p3", &r, EDW_S2, 2, ECM_B2, EDW_S2_SIG, 0);
        vf_run_free(&r);
    }
    if (vf_run(tk, "ecm_bs_d6", ECM_ARGS(EDW_S2, S_EDW_S2, " -B2ecm 1000000 -avxecm_bs d6"), &r)) {
        TK_CHECKF(tk, vf_has_text(r.out, "Brent-Suyama with Dickson D_S(x, -1) of degree 6"),
            "-avxecm_bs d6: no Dickson degree 6 Brent-Suyama");
        vf_expect_ecm(tk, "-avxecm_bs d6", &r, EDW_S2, 2, ECM_B2, EDW_S2_SIG, 0);
        vf_run_free(&r);
    }
}

static void t_cli_ecm_bad_opts(tk_ctx *tk)
{
    vf_run_t r;
    if (!vf_find_bin()) return;
    if (!vf_have_vec(tk, 0)) return;
    if (vf_run(tk, "ecm_bad", ECM_ARGS(EDW_S2, S_EDW_S2, " -B2ecm 1000000 -avxecm_stg2 5 -avxecm_curve 7"), &r)) {
        TK_CHECKF(tk, vf_has_text(r.out, "avxecm_stg2 must be 0 (pairing), 1 (FFT) or 2 (FFT, auto B2); ignoring"),
            "-avxecm_stg2 5 not rejected");
        TK_CHECKF(tk, vf_has_text(r.out, "avxecm_curve must be 0 (Suyama), 1 or 2"),
            "-avxecm_curve 7 not rejected");
        /* defaults stand: Edwards curves, EDS stage 2 */
        TK_CHECKF(tk, vf_has_text(r.out, "ecm: EDS stage 2: B2 = "), "defaults: no EDS stage 2");
        vf_expect_ecm(tk, "defaults after bad options", &r, EDW_S2, 2, ECM_B2, EDW_S2_SIG, 0);
        vf_run_free(&r);
    }
}

/* ================================================================== */
static const tk_test tk__vecrho_tests[] = {
    { "pinned_case",  t_vecrho_pinned_case, "fast rho" },
    { "lane",         t_vecrho_lane,        "fast rho vec" },
    { "no_lane",      t_vecrho_no_lane,     "fast rho vec" },
    { "vs_model",     t_vecrho_vs_model,    "fast rho vec" },
    { "multi",        t_vecrho_multi,       "fast rho vec" },
    { "brent_loop",   t_vecrho_brent_loop,  "fast rho vec" },
    { "cli",          t_cli_rho,            "cli rho vec" },
};
const tk_module tk_module_vecrho = {
    "vecrho", "8-lane Pollard-Brent rho: constructed and random inputs, -novecrho",
    tk__vecrho_tests, (int)(sizeof tk__vecrho_tests / sizeof tk__vecrho_tests[0])
};

static const tk_test tk__vecppm1_tests[] = {
    { "stage1",         t_ppm1_stage1,        "fast ppm1 vec" },
    { "gmpecm_stage2",  t_ppm1_gmpecm_stage2, "fast ppm1 vec" },
    { "fft_stage2",     t_ppm1_fft_stage2,    "fast ppm1 vec" },
    { "novec",          t_ppm1_novec,         "fast ppm1" },
    { "cli_lanes",      t_cli_ppm1_lanes,     "cli ppm1 vec" },
    { "cli_fft",        t_cli_ppm1_fft,       "cli ppm1 vec" },
    { "cli_novec",      t_cli_ppm1_novec,     "cli ppm1" },
};
const tk_module tk_module_vecppm1 = {
    "vecppm1", "vectorized P+/-1: stage 1, GMP-ECM and FFT stage 2, -vecppm1_* options",
    tk__vecppm1_tests, (int)(sizeof tk__vecppm1_tests / sizeof tk__vecppm1_tests[0])
};

static const tk_test tk__avxecm_tests[] = {
    { "stage1",         t_avxecm_stage1,      "fast ecm vec" },
    { "eds",            t_avxecm_eds,         "fast ecm vec" },
    { "fft",            t_avxecm_fft,         "fast ecm vec" },
    { "cli_stage1",     t_cli_ecm_stage1,     "cli ecm vec" },
    { "cli_stg2_modes", t_cli_ecm_stg2_modes, "cli ecm vec" },
    { "cli_stg2mem",    t_cli_ecm_stg2mem,    "cli ecm vec" },
    { "cli_bs",         t_cli_ecm_bs,         "cli ecm vec" },
    { "cli_bad_opts",   t_cli_ecm_bad_opts,   "cli ecm vec" },
};
const tk_module tk_module_avxecm = {
    "avxecm", "AVX-ECM with known sigmas: stage 1, EDS/FFT/pairing stage 2, -avxecm_* options",
    tk__avxecm_tests, (int)(sizeof tk__avxecm_tests / sizeof tk__avxecm_tests[0])
};
