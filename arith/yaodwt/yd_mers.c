#include "rns.h"
#include "yd_mers.h"

#ifndef RNS_HAVE_AVX512
// No AVX-512 in this build: the DWT kernels do not exist, so report "cannot
// run" and let the caller fall back.
int mersenne_prp_dwt(uint32_t p, int vflag, int L, int M)
{ (void)p; (void)vflag; (void)L; (void)M; return -1; }
int mersenne_prp_dwt_params(uint32_t p, int *w, int *T, int *r0, double *bd)
{ (void)p; (void)w; (void)T; (void)r0; (void)bd; return 1; }
int mersenne_prp_dwt_selftest(uint32_t p, int steps)
{ (void)p; (void)steps; return -1; }
int mersenne_prp_dwt_wins(uint32_t p) { (void)p; return 0; }
double mersenne_prp_dwt_time(uint32_t p, int steps)
{ (void)p; (void)steps; return -1; }
int mersenne_prp_yao1(uint32_t p, int vflag, int L, int M)
{ (void)p; (void)vflag; (void)L; (void)M; return -1; }
int mersenne_prp_yao1_selftest(uint32_t p, int steps)
{ (void)p; (void)steps; return -1; }
double mersenne_prp_yao1_time(uint32_t p, int steps)
{ (void)p; (void)steps; return -1; }
int mersenne_prp_engine(uint32_t p) { (void)p; return 0; }
int mersenne_prp_fast(uint32_t p, int vflag) { (void)p; (void)vflag; return -1; }
// no fast engine here, so the Lucas-Lehmer model is the only one that applies
double mersenne_prp_sq_us(uint32_t p) { return 6.36e-6 * pow((double)p, 1.455); }
#else

#define YD_ENGINE_ONLY
#define YD_RADIX7
#include "split_trial.c"
#include "yd_select.h"
#include "rns_yao.h"
#include <stdlib.h>

// The configuration phase_trial measures as fastest: the packed power-of-two
// boundaries (FUSE1) only apply when the transform length is a pure power of
// two, so they come in only for r0 == 1.
static int yd_fast_flags(int r0)
{
    int f = BASE8 | REUSE | BLOCKED | NTSTORE;
    if (r0 == 1) f |= FUSE1;
    return f;
}

// Build a trial for 2^p - 1 with the selector's skip'th admissible w.
// Returns 0 and a trial ready to square, 1 if this w will not do.
static int mers_build(trial *a, yd_params_t *par, mpz_t n, ydm_num_t *x, uint32_t p, int skip)
{
    mpz_t start;
    double bound = 0;
    int i;

    {   // test hook: force a transform length, to compare layouts at one size.
        // w is still chosen by the selector, since an arbitrary w will not be
        // coprime to the channel offsets and setup would simply refuse it.
        const char *et = getenv("YD_T");
        if (et) { if (yd_select_T((int)p, atoi(et), 24.0, skip, par)) return 1; }
        else if (yd_select((int)p, 17.5, skip, par)) return 1;
    }
    memset(a, 0, sizeof(*a));
    a->opt = STREAM_EXT | LOCAL_FFT;
    a->fold = a->scaled = 1;
    a->L = 4;
    a->fixed_n = 1;                     // 2^p - 1 exactly; the base must move, not N

    mpz_set_ui(n, 0); mpz_setbit(n, p); mpz_sub_ui(n, n, 1);
    mpz_init_set_ui(start, 3);
    if (setup(a, par->w, par->T, par->d, n, start, x)) { mpz_clear(start); return 1; }
    mpz_clear(start);

    init_roots(a);
    if (!prepare_matrix(a->compact, a->m.c, a->m.e1lo, a->m.e1hi, a->m.MBk.im) ||
        !prepare_matrix(a->compact + 1, a->m.c, a->flo, a->fhi, a->m.nMC.re)) {
        release(a); return 1;
    }
    discard_tables(a);
    a->factored = a->packing = 1;
    a->direct = yd_fast_flags(par->r0);

    // The alpha' estimate has to stay inside the redundant channel's range.
    for (i = 0; i < 8; i++) bound += fabs(a->scale[i]);
    if (bound * a->kc >= 0x1p31) { release(a); return 1; }
    return 0;
}

// Which engine to run a single Mersenne test on.
//
// Measured per squaring on an i7-1165G7. Near the crossover the DWT is
// linear in the transform length at about 0.062 us a point, while GMP's
// square-and-fold grows as p^1.455. Comparing the two models reproduces 9 of
// the 10 measured verdicts between p = 7000 and p = 22000; the miss is a 1%
// tie at 17911.
//
// The per-point constant is calibrated in the crossover region only: it rises
// with length (0.071 by T = 896, 0.19 by T = 458752, as the log factor and
// the memory system assert themselves). That costs nothing, because the
// comparison is close only where it is calibrated -- above p = 25000 the DWT
// wins by margins no plausible constant would overturn.
//
// Both constants scale with the machine, so only their ratio matters; a
// machine whose GMP and DWT speeds sit differently wants them recalibrated
// with arith/yaodwt/mers_cross.
#define YD_US_PER_POINT 0.062
#define YD_GMP_COEF     6.36e-6
#define YD_GMP_EXP      1.455

int mersenne_prp_dwt_wins(uint32_t p)
{
    yd_params_t par;
    if (p < MERSENNE_PRP_MIN_EXP || p > YD_MERS_MAX) return 0;
    if (yd_select((int)p, 17.5, 0, &par)) return 0;
    return YD_US_PER_POINT * par.T < YD_GMP_COEF * pow((double)p, YD_GMP_EXP);
}

int mersenne_prp_dwt_params(uint32_t p, int *w, int *T, int *r0, double *bits_digit)
{
    yd_params_t par;
    if (p < 128 || p > YD_MERS_MAX) return 1;
    if (yd_select((int)p, 17.5, 0, &par)) return 1;
    if (w) *w = par.w;
    if (T) *T = par.T;
    if (r0) *r0 = par.r0;
    if (bits_digit) *bits_digit = par.bits_digit;
    return 0;
}

int mersenne_prp_dwt(uint32_t p, int vflag, int L, int M)
{
    yd_params_t par;
    trial a;
    ydm_num_t x;
    mpz_t n, ref;
    int skip, verdict = -1, built = 0;

    if (p < 128 || p > YD_MERS_MAX) return -1;
    if (L <= 0) L = 100;
    if (M <= 0) M = 100;

    mpz_inits(n, ref, NULL);
    // setup() can still reject a w: the modulus may share a factor with a
    // channel, which no small-prime filter can see. Ask for the next one.
    for (skip = 0; skip < 8; skip++)
        if (!mers_build(&a, &par, n, &x, p, skip)) { built = 1; break; }
    if (!built) { mpz_clears(n, ref, NULL); return -1; }

    if (vflag > 1)
        printf("mersenne_prp: 2^%u-1  T=%d r0=%d w=%d  %.2f bits/digit  row %d  w+%d\n",
            p, par.T, par.r0, par.w, par.bits_digit, par.row, par.bump);

    a.keep = 0; a.ready = 0;
    prp_run(&a, n, (long)p, L, M, &x, ref, vflag, &verdict);

    ydm_nfree(x);
    release(&a);
    mpz_clears(n, ref, NULL);
    return verdict;
}

// Squares 3 a few times and checks each against GMP: isolates the engine
// configuration from the Gerbicz machinery above it.
// Microseconds per squaring at this exponent, or -1 if the engine declines.
// Used to locate the crossover against GMP and the Yao word kernels.
double mersenne_prp_dwt_time(uint32_t p, int steps)
{
    yd_params_t par; trial a; ydm_num_t x; mpz_t n; int skip, k, built = 0;
    double t0, el;
    if (p < 128 || p > YD_MERS_MAX) return -1;
    mpz_init(n);
    for (skip = 0; skip < 8; skip++)
        if (!mers_build(&a, &par, n, &x, p, skip)) { built = 1; break; }
    if (!built) { mpz_clear(n); return -1; }
    // Best of three timed batches, each at least 0.3 s, after a warm-up:
    // one short batch is dominated by first-touch page faults on the
    // freshly allocated planes.
    {
        int rep;
        double best = 1e30;
        t0 = now();
        while (now() - t0 < 0.2) square(&a, &x, 3);
        for (rep = 0; rep < 3; rep++) {
            int n2 = 0;
            t0 = now();
            do { for (k = 0; k < 4; k++) square(&a, &x, 3); n2 += 4; }
            while (now() - t0 < 0.3 || n2 < 8);
            el = (now() - t0) * 1e6 / n2;
            if (el < best) best = el;
        }
        el = best;
    }
    (void)steps;
    ydm_nfree(x); release(&a); mpz_clear(n);
    return el;
}

int mersenne_prp_dwt_selftest(uint32_t p, int steps)
{
    yd_params_t par; trial a; ydm_num_t x; mpz_t n, ref, e; int k, skip, built = 0;
    mpz_inits(n, ref, e, NULL);
    for (skip = 0; skip < 8; skip++)
        if (!mers_build(&a, &par, n, &x, p, skip)) { built = 1; break; }
    if (!built) { mpz_clears(n, ref, e, NULL); return -1; }
    printf("selftest 2^%u-1  T=%d r0=%d w=%d %.2f b/dig  flags=%#x\n",
        p, par.T, par.r0, par.w, par.bits_digit, a.direct);
    for (k = 1; k <= steps; k++) {
        int bad;
        memset(a.peak, 0, sizeof(a.peak));
        bad = square(&a, &x, 3);
        mpz_set_ui(e, 0); mpz_setbit(e, k);
        mpz_set_ui(ref, 3); mpz_powm(ref, ref, e, n);
        printf("  step %d: square bad=%d peaks %.6f %.6f %.6f %.6f  verify=%s\n",
            k, bad, a.peak[0], a.peak[1], a.peak[2], a.peak[3],
            verify(&a, &x, n, ref, 1) ? "MISMATCH" : "ok");
    }
    {   // same again through mulmod: x * 3^(2^steps) using a second operand
        ydm_num_t y = ydm_alloc(&a.m), z = ydm_alloc(&a.m);
        yd_vec_t yb = yd_alloc(a.half), yc = yd_alloc(a.half);
        mpz_t want; mpz_init(want);
        int bad;
        ydm_copy(&a.m, &y, &x);                 // y = x = 3^(2^steps)
        ydm_copy(&a.m, &z, &x);
        memset(a.peak, 0, sizeof(a.peak));
        bad = mulmod(&a, &z, &y, yb, yc, 3);    // z = x^2, same value a square gives
        mpz_set_ui(e, 0); mpz_setbit(e, steps + 1);
        mpz_set_ui(want, 3); mpz_powm(want, want, e, n);
        printf("  mulmod(x,x): bad=%d peaks %.6f %.6f %.6f %.6f  verify=%s\n",
            bad, a.peak[0], a.peak[1], a.peak[2], a.peak[3],
            verify(&a, &z, n, want, 1) ? "MISMATCH" : "ok");
        mpz_clear(want);
        yd_vfree(yb); yd_vfree(yc); ydm_nfree(y); ydm_nfree(z);
    }
    ydm_nfree(x); release(&a); mpz_clears(n, ref, e, NULL);
    return 0;
}


// ---------------------------------------------------------------------------
// The one-number Yao RNS kernel.  Exact integer arithmetic (no roundoff at
// all, unlike the DWT), 8 channels a base in the 8 lanes, s = 52-bit words a
// channel.  Covers p up to 8 * 52 * RNSY_MAXS.
// ---------------------------------------------------------------------------

// Words a channel for 2^p - 1, mirroring capacity_s() in rns_yao_ref.c:
// 8 * 52 * s must clear the modulus plus the mulmod headroom.
static int yd_yao1_s(uint32_t p)
{
    double need = (double)p + 2.0
        + 2.0 * log2((double)RNS_HEADROOM * (RNSY_NCH + 2)) + 1.0;
    int s;
    for (s = 1; s <= RNSY_MAXS; s++)
        if ((double)RNSY_NCH * 52.0 * s - 0.01 >= need)
            return s;
    return 0;
}

// Set up a context for 2^p - 1.  Returns 0 on success.  Karatsuba channel
// products are turned off: measured over this whole band they lose to
// schoolbook (REVIEW.md 9.4), and rnsyb_kara_min is a global shared with the
// batch kernel, so the caller restores it.
static int yao1_build(uint32_t p, mpz_t n, rnsy_fixed_t **fxo, rnsy_ctx_t **cto)
{
    rnsy_fixed_t *fx;
    rnsy_ctx_t *ctx;

    *fxo = NULL; *cto = NULL;
    if (p < 128 || !yd_yao1_s(p)) return 1;
    mpz_set_ui(n, 0); mpz_setbit(n, p); mpz_sub_ui(n, n, 1);
    if ((fx = rnsy_fixed_init((int)p + 2)) == NULL) return 1;
    if ((ctx = rnsy_ctx_init(fx, n)) == NULL || ctx->vblock == NULL)
    {
        if (ctx) rnsy_ctx_free(ctx);
        rnsy_fixed_free(fx);
        return 1;
    }
    *fxo = fx; *cto = ctx;
    return 0;
}

int mersenne_prp_yao1(uint32_t p, int vflag, int L, int M)
{
    rnsy_fixed_t *fx; rnsy_ctx_t *ctx;
    mpz_t n, z1, z2;
    uint64_t *u, *dd, *dp, *y, *cu, *cd, *u0;
    size_t bytes;
    int saved = rnsyb_kara_min, verdict = -1, i;
    long nblk, blk = 0, cblk = 0, sqr = 0, mul = 0, checks = 0, fails = 0, retries = 0;
    double t0, el;

    if (L <= 0) L = 100;
    if (M <= 0) M = 100;
    mpz_init(n);
    if (yao1_build(p, n, &fx, &ctx)) { mpz_clear(n); return -1; }
    rnsyb_kara_min = 0;

    bytes = (size_t)fx->nwords * sizeof(uint64_t);
    u  = rnsy_alloc(ctx); dd = rnsy_alloc(ctx); dp = rnsy_alloc(ctx);
    y  = rnsy_alloc(ctx); cu = rnsy_alloc(ctx); cd = rnsy_alloc(ctx);
    u0 = rnsy_alloc(ctx);
    mpz_init(z1); mpz_init_set_ui(z2, 3);
    rnsy_to_monty(ctx, u0, z2);
    memcpy(u, u0, bytes); memcpy(dd, u0, bytes);
    memcpy(cu, u, bytes); memcpy(cd, dd, bytes);

    // Gerbicz-Li on a pure squaring chain: d_(k-1)^(2^L) u_0 == d_k.
    t0 = now();
    nblk = (long)p / L;
    while (blk < nblk)
    {
        for (i = 0; i < L; i++)
            rnsy_vsqrmod_avx512(ctx, u, u);
        sqr += L;
        memcpy(dp, dd, bytes);
        rnsy_vmulmod_avx512(ctx, dd, dd, u);
        mul++;
        blk++;
        if (blk % M == 0 || blk == nblk)
        {
            memcpy(y, dp, bytes);
            for (i = 0; i < L; i++)
                rnsy_vsqrmod_avx512(ctx, y, y);
            sqr += L;
            rnsy_vmulmod_avx512(ctx, y, y, u0);
            mul++;
            // residues are lazily reduced, so compare the represented values
            rnsy_from_monty(ctx, z1, y);
            rnsy_from_monty(ctx, z2, dd);
            checks++;
            if (mpz_cmp(z1, z2) == 0)
            {
                memcpy(cu, u, bytes); memcpy(cd, dd, bytes);
                cblk = blk; retries = 0;
                if (vflag > 1) { printf("\rprp %ld/%ld blocks", blk, nblk); fflush(stdout); }
            }
            else
            {
                fails++;
                memcpy(u, cu, bytes); memcpy(dd, cd, bytes);
                blk = cblk;
                if (++retries > 3)
                { fprintf(stderr, "prp: stuck at block %ld\n", blk); break; }
            }
        }
    }
    if (cblk == nblk)
    {
        for (i = 0; i < (int)(p % (uint32_t)L); i++)
            rnsy_vsqrmod_avx512(ctx, u, u);
        sqr += (long)(p % (uint32_t)L);
        rnsy_from_monty(ctx, z1, u);
        verdict = (mpz_cmp_ui(z1, 9) == 0);
    }
    el = now() - t0;
    if (vflag > 1) printf("\r                              \r");
    if (vflag)
        printf("prp p=%u yao1 s=%d L=%d M=%d %s  %.1f s (%.1f us/sq)  sq %ld mul %ld"
            "  checks %ld  gerbicz-fail %ld  overhead %.1f%%\n",
            p, fx->s, L, M, verdict < 0 ? "INCOMPLETE" : (verdict ? "PRP" : "composite"),
            el, el * 1e6 / (sqr ? sqr : 1), sqr, mul, checks, fails,
            100.0 * ((double)(sqr + mul) / p - 1.0));
    fflush(stdout);

    rns_vfree(u); rns_vfree(dd); rns_vfree(dp); rns_vfree(y);
    rns_vfree(cu); rns_vfree(cd); rns_vfree(u0);
    mpz_clear(z1); mpz_clear(z2); mpz_clear(n);
    rnsy_ctx_free(ctx); rnsy_fixed_free(fx);
    rnsyb_kara_min = saved;
    return verdict;
}

// A few squares and one mulmod against GMP, as mersenne_prp_dwt_selftest does
int mersenne_prp_yao1_selftest(uint32_t p, int steps)
{
    rnsy_fixed_t *fx; rnsy_ctx_t *ctx;
    mpz_t n, got, want, acc;
    uint64_t *x, *w;
    int saved = rnsyb_kara_min, bad = 0, i;

    if (steps <= 0) steps = 4;
    mpz_init(n);
    if (yao1_build(p, n, &fx, &ctx)) { mpz_clear(n); return -1; }
    rnsyb_kara_min = 0;
    x = rnsy_alloc(ctx); w = rnsy_alloc(ctx);
    mpz_init(got); mpz_init(want); mpz_init_set_ui(acc, 3);
    rnsy_to_monty(ctx, x, acc);
    printf("selftest 2^%u-1  yao1 n=%d s=%d\n", p, fx->n, fx->s);
    for (i = 1; i <= steps; i++)
    {
        rnsy_vsqrmod_avx512(ctx, x, x);
        mpz_mul(acc, acc, acc); mpz_mod(acc, acc, n);
        rnsy_from_monty(ctx, got, x);
        mpz_set(want, acc);
        printf("  step %d: square verify=%s\n", i,
            mpz_cmp(got, want) ? (bad = 1, "MISMATCH") : "ok");
    }
    rnsy_vmulmod_avx512(ctx, w, x, x);
    mpz_mul(want, acc, acc); mpz_mod(want, want, n);
    rnsy_from_monty(ctx, got, w);
    printf("  mulmod(x,x): verify=%s\n",
        mpz_cmp(got, want) ? (bad = 1, "MISMATCH") : "ok");
    rns_vfree(x); rns_vfree(w);
    mpz_clear(got); mpz_clear(want); mpz_clear(acc); mpz_clear(n);
    rnsy_ctx_free(ctx); rnsy_fixed_free(fx);
    rnsyb_kara_min = saved;
    return bad;
}

double mersenne_prp_yao1_time(uint32_t p, int steps)
{
    rnsy_fixed_t *fx; rnsy_ctx_t *ctx;
    mpz_t n, t;
    uint64_t *x;
    int saved = rnsyb_kara_min, rep;
    double best = -1;

    mpz_init(n);
    if (yao1_build(p, n, &fx, &ctx)) { mpz_clear(n); return -1; }
    rnsyb_kara_min = 0;
    x = rnsy_alloc(ctx);
    mpz_init_set_ui(t, 3);
    rnsy_to_monty(ctx, x, t);
    if (steps <= 0) steps = 32;
    for (rep = 0; rep < 4; rep++)
    {
        double t0 = now(), el;
        int i;
        for (i = 0; i < steps; i++)
            rnsy_vsqrmod_avx512(ctx, x, x);
        el = (now() - t0) * 1e6 / steps;
        if (rep && (best < 0 || el < best)) best = el;   // rep 0 warms up
    }
    rns_vfree(x);
    mpz_clear(t); mpz_clear(n);
    rnsy_ctx_free(ctx); rnsy_fixed_free(fx);
    rnsyb_kara_min = saved;
    return best;
}

// ---------------------------------------------------------------------------
// Engine choice.  Three cost models in us a squaring, all calibrated on an
// i7-1165G7 and all scaling with the machine, so only their ratios matter:
//   Lucas-Lehmer   YD_GMP_COEF p^YD_GMP_EXP     (GMP mul + Mersenne fold)
//   Yao one-number YD_YAO1_A s^2 + YD_YAO1_B s  (schoolbook channel products,
//                                                plus the linear extensions)
//   DWT            YD_US_PER_POINT T
// The Yao fit holds to 9% over s = 13..76, which is the whole of its band and
// well past both of its crossings; recalibrate with arith/yaodwt/mers_cross.
// ---------------------------------------------------------------------------
#define YD_YAO1_A 0.00227
#define YD_YAO1_B 0.0676
#define YD_YAO1_EDGE 1.05

int mersenne_prp_engine(uint32_t p)
{
    yd_params_t par;
    double ll, yao = -1, dwt = -1;
    int s;

    if (p < MERSENNE_PRP_MIN_EXP || p > YD_MERS_MAX) return 0;
    ll = YD_GMP_COEF * pow((double)p, YD_GMP_EXP);
    if ((s = yd_yao1_s(p)) != 0)
        yao = YD_YAO1_A * (double)s * (double)s + YD_YAO1_B * (double)s;
    if (!yd_select((int)p, 17.5, 0, &par))
        dwt = YD_US_PER_POINT * par.T;

    // Near the Yao/DWT crossing the two models meet well inside their own
    // error (both fit to about 8%), and in that overlap measurement puts Yao
    // ahead of where the models do -- it wins at p = 21701 and 23209 while the
    // models call those for the DWT. Break the tie toward Yao, which is exact
    // integer arithmetic: no roundoff, so no peak bound, no alarms and no
    // fallbacks. YD_YAO1_EDGE is that margin.
    if (yao > 0 && yao < ll && (dwt < 0 || yao <= dwt * YD_YAO1_EDGE)) return 1;
    if (dwt > 0 && dwt < ll) return 2;
    return 0;
}

double mersenne_prp_sq_us(uint32_t p)
{
    yd_params_t par;
    double ll = YD_GMP_COEF * pow((double)p, YD_GMP_EXP);
    int s;

    switch (mersenne_prp_engine(p))
    {
    case 1:
        s = yd_yao1_s(p);
        return s ? YD_YAO1_A * (double)s * (double)s + YD_YAO1_B * (double)s : ll;
    case 2:
        if (!yd_select((int)p, 17.5, 0, &par))
            return YD_US_PER_POINT * par.T;
        return ll;
    default:
        return ll;
    }
}

int mersenne_prp_fast(uint32_t p, int vflag)
{
    switch (mersenne_prp_engine(p))
    {
    case 1: return mersenne_prp_yao1(p, vflag, 0, 0);
    case 2: return mersenne_prp_dwt(p, vflag, 0, 0);
    default: return -1;
    }
}

#endif /* RNS_HAVE_AVX512 */

#ifdef YD_MERS_MAIN
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <stdlib.h>
int main(int argc, char **argv)
{
    int v = argc > 2 ? atoi(argv[2]) : 2;
    int r;
    if (argc < 2) {
        fprintf(stderr, "usage: yd_mers P [vflag|test|time|yao1|yao1test|auto]\n");
        return 2;
    }
    if (argc > 2 && !strcmp(argv[2], "test"))
        return mersenne_prp_dwt_selftest((uint32_t)strtoul(argv[1], NULL, 10), 4);
    if (argc > 2 && !strcmp(argv[2], "yao1test"))
        return mersenne_prp_yao1_selftest((uint32_t)strtoul(argv[1], NULL, 10), 4);
    if (argc > 2 && !strcmp(argv[2], "yao1")) {
        uint32_t p = (uint32_t)strtoul(argv[1], NULL, 10);
        r = mersenne_prp_yao1(p, 1, 0, 0);
        printf("2^%u-1: %s\n", p, r == 1 ? "PRP" : r == 0 ? "composite" : "ERROR");
        return r < 0;
    }
    if (argc > 2 && !strcmp(argv[2], "auto")) {
        uint32_t p = (uint32_t)strtoul(argv[1], NULL, 10);
        static const char *en[3] = { "lucas-lehmer", "yao1", "dwt" };
        int e = mersenne_prp_engine(p);
        printf("p=%u engine=%s\n", p, en[e]);
        r = mersenne_prp_fast(p, 1);
        printf("2^%u-1: %s\n", p, r == 1 ? "PRP" : r == 0 ? "composite" : "ERROR");
        return r < 0;
    }
    if (argc > 2 && !strcmp(argv[2], "time")) {
        uint32_t p = (uint32_t)strtoul(argv[1], NULL, 10);
        int w = 0, T = 0, r0 = 0; double bd = 0, us;
        us = mersenne_prp_dwt_time(p, 0);
        mersenne_prp_dwt_params(p, &w, &T, &r0, &bd);

        printf("p=%u T=%d r0=%d w=%d %.2f b/dig  %.2f us/square\n", p, T, r0, w, bd, us);
        return us < 0;
    }
    r = mersenne_prp_dwt((uint32_t)strtoul(argv[1], NULL, 10), v, 0, 0);
    printf("2^%s-1: %s\n", argv[1], r == 1 ? "PRP" : r == 0 ? "composite" : "ERROR");
    return r < 0;
}
#endif


