/*
 * Host driver for GPU Edwards ECM stage 1 (docs/gpu_ecm_rns_plan.md, Phase 3).
 * Shared by the CUDA program (grns_gpu.cu, "ecm" mode) and the host test
 * (grns_edw_test.cpp).
 *
 *   EdwJob     per-lane setup (curves, Montgomery-form start points in the
 *              lane-interleaved buffer), the chunk loop (templated on a
 *              runner) and the per-lane checks / save lines.
 *   HostRunner the reference runner: edw_table / edw_chain on the host
 *              engine for a range of lanes.
 *
 * A runner provides  void table(int ntab)  and  void chain(const int16_t *dig,
 * int top).  Buffer layout: word i of value idx of lane l is at
 * buf[(idx * nw + i) * L + l].
 */

#ifndef GRNS_EDW_DRV_H
#define GRNS_EDW_DRV_H

#include <vector>
#include <string>
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <gmp.h>
#include "grns_eng.h"
#include "grns_edw.h"
#include "grns_edw_ops.h"

struct EdwJob
{
    Setup *S;
    int L, nw, wmax, nval, chunkbits, nchunks;
    bool mixed;                     // table = affine (Z = 1) odd multiples built here on the host
    bool once;                      // one window table and one wNAF stream for all of K (default)
    uint64_t b1, m0;
    mpz_t N, K;
    mpz_t *chunks;
    std::vector<uint32_t> buf;      // initial state, EDW_NVAL(1 << (wmax-2)) values per lane
    std::vector<uint64_t> m;        // curve parameter of each lane
    std::vector<char> fset;         // lane was set up from a factor
    std::vector<std::string> gfac;  // that factor (decimal), captured from curve or table setup

    // record a factor of N found before the GPU chain (empty string = none)
    void set_setup_factor(int l, mpz_t g)
    {
        std::vector<char> s(mpz_sizeinbase(g, 10) + 2);
        mpz_get_str(s.data(), 10, g);
        gfac[l] = s.data();
    }
    // g = lane l's setup/table factor; returns false (g untouched) if none
    bool lane_setup_factor(mpz_t g, int l) const
    {
        if (gfac[l].empty())
            return false;
        mpz_set_str(g, gfac[l].c_str(), 10);
        return true;
    }

    // digits the runner must hold for one chain() call
    size_t digcap() const { return (once ? mpz_sizeinbase(K, 2) : (size_t)chunkbits) + 4096; }
    size_t words() const { return (size_t)nval * nw * L; }
    EdwView view(uint32_t *b, int l) const
    {
        EdwView V;
        V.b = b + l;
        V.vs = (size_t)nw * L;
        V.st = L;
        return V;
    }

    // lane l's curve data, rebuilt from m[l]
    void lane_curve(int l, mpz_t X, mpz_t Y, mpz_t Z, mpz_t T, mpz_t d2, mpz_t a24, int *fac)
    {
        mpz_t fg;
        mpz_init(fg);
        grns_edw_curve(X, Y, Z, T, d2, a24, m[l], N, fac, fg);
        mpz_clear(fg);
    }

    void init(Setup &S_, int L_, int wmax_, uint64_t b1_, int chunkbits_, uint64_t m0_)
    {
        S = &S_;
        once = getenv("GRNS_EDW_CHUNKED") == NULL;     // set it to test the per-chunk schedule
        L = L_; wmax = wmax_; b1 = b1_; chunkbits = chunkbits_; m0 = m0_;
        nw = S->nw;
        nval = EDW_NVAL(1 << (wmax - 2));
        mpz_init_set(N, S->N());
        nchunks = grns_edw_chunks(&chunks, b1, chunkbits);
        mpz_init_set_ui(K, 1);
        for (int i = 0; i < nchunks; i++)
            mpz_mul(K, K, chunks[i]);
        mixed = once && (getenv("GRNS_EDW_MIXED") ? atoi(getenv("GRNS_EDW_MIXED")) != 0 : b1 >= 20000);
        buf.assign(words(), 0);
        m.resize(L);
        fset.resize(L);
        gfac.assign(L, std::string());

        mpz_t X, Y, Z, T, d2, a24, fg, one;
        std::vector<uint32_t> w(nw);
        mpz_inits(X, Y, Z, T, d2, a24, fg, one, NULL);
        mpz_set_ui(one, 1);
        uint64_t mm = m0;
        size_t vsz = (size_t)nw * L;
        for (int l = 0; l < L; l++)
        {
            int fac;
            mm = grns_edw_curve(X, Y, Z, T, d2, a24, mm, N, &fac, fg);
            m[l] = mm;
            fset[l] = (char)fac;
            if (fac)
                set_setup_factor(l, fg);        // factor found building the curve
            mm++;
            mpz_ptr pt[4] = { X, Y, Z, T };
            for (int j = 0; j < 4; j++)
            {
                S->to_monty(w.data(), pt[j]);
                lane_put(buf.data() + (size_t)(EDW_R + j) * vsz, L, l, w.data(), nw);
            }
            S->to_monty(w.data(), d2);
            lane_put(buf.data() + (size_t)EDW_D2 * vsz, L, l, w.data(), nw);
            S->to_monty(w.data(), one);
            lane_put(buf.data() + (size_t)EDW_ONE * vsz, L, l, w.data(), nw);
        }
        if (mixed)
        {
            build_affine_tables();
            if (getenv("GRNS_EDW_VERBOSE"))
                fprintf(stderr, "  [mixed addition: affine host tables]\n");
        }
        mpz_clears(X, Y, Z, T, d2, a24, fg, one, NULL);
    }

    // Mixed-addition tables (sec 7.1 of docs/gpu_ecm_stage1_speedup.md): per lane the odd
    // multiples (2j+1) R0 in affine form on the host (GMP, one inversion pair per point),
    // stored cached as (y-x, y+x, 2d x y, -) with Z = 1 implied, and R = identity (0 : 1 : 1 : 0)
    // as zero / Montgomery-one words; the GPU never runs the table kernel.  A lane whose
    // inversion fails (a factor of N) is marked fset like a lane set up from a factor.
    void build_affine_tables()
    {
        const int w = grns_edw_choose_w(K, wmax), ntab = 1 << (w - 2);
        std::vector<uint32_t> wd(nw);
        mpz_t *xs = (mpz_t *)malloc(sizeof(mpz_t) * ntab), *ys = (mpz_t *)malloc(sizeof(mpz_t) * ntab);
        for (int j = 0; j < ntab; j++) { mpz_init(xs[j]); mpz_init(ys[j]); }
        mpz_t X, Y, Z, T, d2, a24, d, g, a, one;
        mpz_inits(X, Y, Z, T, d2, a24, d, g, a, one, NULL);
        mpz_set_ui(one, 1);
        const size_t vsz = (size_t)nw * L;
        for (int l = 0; l < L; l++)
        {
            int fac;
            if (fset[l])
                continue;
            lane_curve(l, X, Y, Z, T, d2, a24, &fac);
            mpz_set(d, d2);
            if (mpz_odd_p(d))
                mpz_add(d, d, N);
            mpz_divexact_ui(d, d, 2);                        // d = d2 / 2 mod N
            mpz_mod(d, d, N);
            if (!grns_edw_affine_table(xs, ys, ntab, X, Y, d, N, g))
            {
                fset[l] = 1;
                set_setup_factor(l, g);         // inversion failed: g is a factor of N
                continue;
            }
            for (int j = 0; j < ntab; j++)
            {
                uint32_t *tb = buf.data() + (size_t)(EDW_TAB + 4 * j) * vsz;
                mpz_sub(a, ys[j], xs[j]);
                mpz_mod(a, a, N);
                S->to_monty(wd.data(), a);
                lane_put(tb + (size_t)EDW_YMX * vsz, L, l, wd.data(), nw);
                mpz_add(a, ys[j], xs[j]);
                mpz_mod(a, a, N);
                S->to_monty(wd.data(), a);
                lane_put(tb + (size_t)EDW_YPX * vsz, L, l, wd.data(), nw);
                mpz_mul(a, xs[j], ys[j]);
                mpz_mul(a, a, d2);
                mpz_mod(a, a, N);
                S->to_monty(wd.data(), a);
                lane_put(tb + (size_t)EDW_T2D * vsz, L, l, wd.data(), nw);
            }
            // R = identity
            std::fill(wd.begin(), wd.end(), 0u);
            lane_put(buf.data() + (size_t)(EDW_R + EDW_X) * vsz, L, l, wd.data(), nw);
            lane_put(buf.data() + (size_t)(EDW_R + EDW_T) * vsz, L, l, wd.data(), nw);
            S->to_monty(wd.data(), one);
            lane_put(buf.data() + (size_t)(EDW_R + EDW_Y) * vsz, L, l, wd.data(), nw);
            lane_put(buf.data() + (size_t)(EDW_R + EDW_Z) * vsz, L, l, wd.data(), nw);
        }
        for (int j = 0; j < ntab; j++) { mpz_clear(xs[j]); mpz_clear(ys[j]); }
        free(xs);
        free(ys);
        mpz_clears(X, Y, Z, T, d2, a24, d, g, a, one, NULL);
    }

    void done()
    {
        grns_edw_chunks_free(chunks, nchunks);
        mpz_clear(N);
        mpz_clear(K);
    }

    // stage 1.  once (default): the window table of R0 is built a single time and
    // R = [K] R0 is one wNAF stream (the runners split the chain into launches
    // themselves).  !once: per chunk, a table of the running R and the chunk's
    // multiplication (the older schedule; chunk sizes bound the digit buffers).
    template <class R>
    void run(R &r)
    {
        std::vector<int16_t> dig;
        if (once)
        {
            int w = grns_edw_choose_w(K, wmax);
            dig.assign((size_t)mpz_sizeinbase(K, 2) + 2, 0);
            int top = grns_edw_wnaf(dig.data(), (int)dig.size(), K, w);
            if (!mixed)
                r.table(1 << (w - 2));
            r.chain(dig.data(), top);
            return;
        }
        for (int c = 0; c < nchunks; c++)
        {
            int w = grns_edw_choose_w(chunks[c], wmax);
            dig.assign((size_t)mpz_sizeinbase(chunks[c], 2) + 2, 0);
            int top = grns_edw_wnaf(dig.data(), (int)dig.size(), chunks[c], w);
            r.table(1 << (w - 2));
            r.chain(dig.data(), top);
        }
    }

    // ---- option C state (grns_edw_ops_c.h): T warps per block of 32 curves ----
    // word w of group g's slice of value idx of lane l of block b is at
    //   c[(((b * nval + idx) * T + g) * nwt(T) + w) * 32 + l]
    // L must be a multiple of 32.  Option A's layout (buf) is not touched.
    int nwt(int T) const
    {
        return S->yao ? 2 * (S->yfx->n / T) * S->yfx->s + 1 : 2 * (S->sfx->nB / T) + 1;
    }
    // word idx of the option-A layout that slice word w of group g holds
    int cmap(int T, int g, int w) const
    {
        if (w == nwt(T) - 1)
            return nw - 1;                                  // r
        if (S->yao)
        {
            int n = S->yfx->n, s = S->yfx->s, gc = n / T, half = gc * s;
            int base = w >= half, ww = w - base * half, c = ww / s, t = ww % s;
            return (base * n + g * gc + c) * s + t;
        }
        int nB = S->sfx->nB, cpt = nB / T;
        return (w < cpt) ? g * cpt + w : nB + g * cpt + (w - cpt);
    }
    size_t words_c(int T) const { return (size_t)(L / 32) * nval * T * nwt(T) * 32; }
    void pack_c(std::vector<uint32_t> &c, const uint32_t *a, int T) const
    {
        int nt = nwt(T);
        c.assign(words_c(T), 0);
        for (int b = 0; b < L / 32; b++)
            for (int idx = 0; idx < nval; idx++)
                for (int g = 0; g < T; g++)
                    for (int w = 0; w < nt; w++)
                    {
                        const uint32_t *src = a + ((size_t)idx * nw + cmap(T, g, w)) * L + b * 32;
                        uint32_t *dst = c.data() + ((((size_t)b * nval + idx) * T + g) * nt + w) * 32;
                        for (int l = 0; l < 32; l++)
                            dst[l] = src[l];
                    }
    }
    void unpack_c(uint32_t *a, const uint32_t *c, int T) const
    {
        int nt = nwt(T);
        for (int b = 0; b < L / 32; b++)
            for (int idx = 0; idx < nval; idx++)
                for (int g = 0; g < T; g++)
                    for (int w = 0; w < nt; w++)
                    {
                        uint32_t *dst = a + ((size_t)idx * nw + cmap(T, g, w)) * L + b * 32;
                        const uint32_t *src = c + ((((size_t)b * nval + idx) * T + g) * nt + w) * 32;
                        for (int l = 0; l < 32; l++)
                            dst[l] = src[l];
                    }
    }
    // ---- CIOS state (gmont_ops_c.h): blocks of tpb threads, tpi threads per
    // curve, cpb = tpb / tpi curves; word w (of W = nw / tpi) of value idx of
    // thread s (curve s / tpi, rank s % tpi) of block b is at
    //   c[((b * nval + idx) * W + w) * tpb + s]
    // L must be a multiple of cpb.
    size_t words_m(int tpi, int tpb) const { return (size_t)(L / (tpb / tpi)) * nval * (nw / tpi) * tpb; }
    template <bool PACK>
    void xfer_m(uint32_t *a, uint32_t *c, int tpi, int tpb) const
    {
        const int cpb = tpb / tpi, W = nw / tpi;
        for (int b = 0; b < L / cpb; b++)
            for (int idx = 0; idx < nval; idx++)
                for (int w = 0; w < W; w++)
                    for (int s = 0; s < tpb; s++)
                    {
                        uint32_t *pa = a + ((size_t)idx * nw + (s % tpi) * W + w) * L + b * cpb + s / tpi;
                        uint32_t *pc = c + (((size_t)b * nval + idx) * W + w) * tpb + s;
                        if (PACK)
                            *pc = *pa;
                        else
                            *pa = *pc;
                    }
    }
    void pack_m(std::vector<uint32_t> &c, const uint32_t *a, int tpi, int tpb) const
    {
        c.assign(words_m(tpi, tpb), 0);
        xfer_m<true>(const_cast<uint32_t *>(a), c.data(), tpi, tpb);
    }
    void unpack_m(uint32_t *a, const uint32_t *c, int tpi, int tpb) const
    {
        xfer_m<false>(a, const_cast<uint32_t *>(c), tpi, tpb);
    }
    // engine-generic: R::MONT selects the layout; R::TPB, R::CPB, R::T
    template <class R>
    void pack_r(std::vector<uint32_t> &c, const uint32_t *a) const
    {
        if (R::MONT)
            pack_m(c, a, R::TPB / R::CPB, R::TPB);
        else
            pack_c(c, a, R::T);
    }
    template <class R>
    void unpack_r(uint32_t *a, const uint32_t *c) const
    {
        if (R::MONT)
            unpack_m(a, c, R::TPB / R::CPB, R::TPB);
        else
            unpack_c(a, c, R::T);
    }
    template <class R>
    size_t words_r() const { return R::MONT ? words_m(R::TPB / R::CPB, R::TPB) : words_c(R::T); }

    // values the option-C kernels keep, for comparing with option A (the
    // EDW_TMP temporaries are not stored): R, P2, C2, D2, ONE and the table
    static bool c_kept(int idx) { return idx < EDW_TMP || idx >= EDW_D2; }

    void get_val(mpz_t a, const uint32_t *b, int idx, int l)
    {
        std::vector<uint32_t> w(nw);
        lane_get(w.data(), b + (size_t)idx * nw * L, L, l, nw);
        S->from_monty(a, w.data());
    }

    // Wider lazy sums can differ by multiples of N. Compare the decoded
    // field elements only for that experiment, retaining exact checks elsewhere.
    bool same_value(const uint32_t *a, const uint32_t *b, int idx, int l)
    {
        for (int i = 0; i < nw; i++)
        {
            size_t o = ((size_t)idx * nw + i) * L + l;
            if (a[o] == b[o]) continue;
#if GMONT_LAZY6
            if (S->mont == 1 && mpz_sizeinbase(N, 2) <= (size_t)(32 * nw - 6))
            {
                mpz_t x, y;
                mpz_inits(x, y, NULL);
                get_val(x, a, idx, l);
                get_val(y, b, idx, l);
                bool equal = mpz_cmp(x, y) == 0;
                mpz_clears(x, y, NULL);
                return equal;
            }
#endif
            return false;
        }
        return true;
    }

    // R of lane l against the affine oracle [K](x, y) mod n (n = N or a prime
    // factor p of N).  Returns 1 match, 0 mismatch, -1 no verdict (an
    // inversion failed), -2 lane skipped (set up from a factor).  *xzero = the
    // oracle's x is 0 mod n.
    int check_oracle(const uint32_t *b, int l, mpz_t n, int *xzero)
    {
        mpz_t X, Y, Z, T, d2, a24, d, x0, y0, xo, yo, g, a, c, e;
        int fac, res;
        mpz_inits(X, Y, Z, T, d2, a24, d, x0, y0, xo, yo, g, a, c, e, NULL);
        lane_curve(l, x0, y0, Z, T, d2, a24, &fac);
        if (fac)
        {
            mpz_clears(X, Y, Z, T, d2, a24, d, x0, y0, xo, yo, g, a, c, e, NULL);
            return -2;
        }
        if (mpz_odd_p(d2))
            mpz_add(d2, d2, N);
        mpz_divexact_ui(d, d2, 2);          // d = d2 / 2 mod N
        mpz_mod(d, d, n);
        mpz_mod(x0, x0, n);
        mpz_mod(y0, y0, n);
        if (!grns_edw_oracle(xo, yo, x0, y0, d, K, n, g))
        {
            mpz_clears(X, Y, Z, T, d2, a24, d, x0, y0, xo, yo, g, a, c, e, NULL);
            return -1;
        }
        get_val(X, b, EDW_R + EDW_X, l);
        get_val(Y, b, EDW_R + EDW_Y, l);
        get_val(Z, b, EDW_R + EDW_Z, l);
        get_val(T, b, EDW_R + EDW_T, l);
        mpz_mod(a, Z, n);
        if (mpz_sgn(a) == 0)
        {
            // Z = 0 mod n: a degenerate projective point (an exceptional case
            // of the addition law mod a small n, where d may be a square); it
            // says nothing about x, so no verdict
            mpz_clears(X, Y, Z, T, d2, a24, d, x0, y0, xo, yo, g, a, c, e, NULL);
            return -1;
        }
        res = 1;
        mpz_mul(a, xo, Z); mpz_sub(a, a, X); mpz_mod(a, a, n);
        if (mpz_sgn(a)) res = 0;
        mpz_mul(a, yo, Z); mpz_sub(a, a, Y); mpz_mod(a, a, n);
        if (mpz_sgn(a)) res = 0;
        mpz_mul(a, T, Z); mpz_mul(c, X, Y); mpz_sub(a, a, c); mpz_mod(a, a, n);
        if (mpz_sgn(a)) res = 0;
        if (xzero)
            *xzero = (mpz_sgn(xo) == 0);
        mpz_clears(X, Y, Z, T, d2, a24, d, x0, y0, xo, yo, g, a, c, e, NULL);
        return res;
    }

    // gcd(X, N) of lane l into g
    void lane_factor(mpz_t g, const uint32_t *b, int l)
    {
        mpz_t X;
        mpz_init(X);
        get_val(X, b, EDW_R + EDW_X, l);
        mpz_gcd(g, X, N);
        mpz_clear(X);
    }

    // The factor test for a known prime p | N: gcd(X, N) is divisible by p
    // exactly when the oracle mod p says x = 0.  Returns 1 agree, 0 disagree,
    // -1 no verdict, -2 skipped; *found = p divides gcd.
    int check_factor(const uint32_t *b, int l, mpz_t p, int *found)
    {
        mpz_t g;
        int xz = 0, r;
        mpz_init(g);
        r = check_oracle(b, l, p, &xz);
        lane_factor(g, b, l);
        *found = mpz_divisible_p(g, p) != 0;
        mpz_clear(g);
        if (r != 1)
            return r;
        return (xz == *found) ? 1 : 0;
    }

    void save_line(FILE *f, const uint32_t *b, int l)
    {
        mpz_t X, Y, Z, T, d2, a24, y, z;
        int fac;
        mpz_inits(X, Y, Z, T, d2, a24, y, z, NULL);
        lane_curve(l, X, Y, Z, T, d2, a24, &fac);
        get_val(y, b, EDW_R + EDW_Y, l);
        get_val(z, b, EDW_R + EDW_Z, l);
        grns_edw_save_line(f, a24, b1, N, y, z);
        mpz_clears(X, Y, Z, T, d2, a24, y, z, NULL);
    }
};

// reference runner: the host engine on lanes [l0, l1) of a buffer
template <class E>
struct HostRunner
{
    const E &e;
    EdwJob &job;
    uint32_t *buf;
    int l0, l1;
    HostRunner(const E &e_, EdwJob &j, uint32_t *b, int a, int z) : e(e_), job(j), buf(b), l0(a), l1(z) {}
    void table(int ntab)
    {
        for (int l = l0; l < l1; l++)
            edw_table(e, job.view(buf, l), ntab);
    }
    void chain(const int16_t *dig, int top)
    {
        for (int l = l0; l < l1; l++)
            edw_chain(e, job.view(buf, l), dig, top, 0, top, job.mixed);
    }
};

// N = p q with p a prime of about pbits bits and q a prime filling up to
// `bits` bits (N < 2^bits)
static inline void edw_make_pq(mpz_t N, mpz_t p, int bits, int pbits, gmp_randstate_t rs)
{
    mpz_t q;
    mpz_init(q);
    mpz_urandomb(p, rs, (mp_bitcnt_t)(pbits - 1));
    mpz_setbit(p, (mp_bitcnt_t)(pbits - 1));
    mpz_nextprime(p, p);
    mpz_urandomb(q, rs, (mp_bitcnt_t)(bits - pbits - 2));
    mpz_setbit(q, (mp_bitcnt_t)(bits - pbits - 2));
    mpz_nextprime(q, q);
    mpz_mul(N, p, q);
    mpz_clear(q);
}

// Band selection (experiment builds): with -DGRNS_BANDSEL only the bands given
// as -DGRNS_BAND_<bits>=1 are instantiated, which cuts the (slow) device build.
#if defined(GRNS_BANDSEL) && !GRNS_BAND_256
#define GRNS_B256(x)
#else
#define GRNS_B256(x) x
#endif
#if defined(GRNS_BANDSEL) && !GRNS_BAND_512
#define GRNS_B512(x)
#else
#define GRNS_B512(x) x
#endif
#if defined(GRNS_BANDSEL) && !GRNS_BAND_640
#define GRNS_B640(x)
#else
#define GRNS_B640(x) x
#endif
#if defined(GRNS_BANDSEL) && !GRNS_BAND_768
#define GRNS_B768(x)
#else
#define GRNS_B768(x) x
#endif
#if defined(GRNS_BANDSEL) && !GRNS_BAND_896
#define GRNS_B896(x)
#else
#define GRNS_B896(x) x
#endif
#if defined(GRNS_BANDSEL) && !GRNS_BAND_1024
#define GRNS_B1024(x)
#else
#define GRNS_B1024(x) x
#endif
#if defined(GRNS_BANDSEL) && !GRNS_BAND_1280
#define GRNS_B1280(x)
#else
#define GRNS_B1280(x) x
#endif
#if defined(GRNS_BANDSEL) && !GRNS_BAND_1536
#define GRNS_B1536(x)
#else
#define GRNS_B1536(x) x
#endif
#if defined(GRNS_BANDSEL) && !GRNS_BAND_1792
#define GRNS_B1792(x)
#else
#define GRNS_B1792(x) x
#endif
#if defined(GRNS_BANDSEL) && !GRNS_BAND_2048
#define GRNS_B2048(x)
#else
#define GRNS_B2048(x) x
#endif

// The option-C Yao configs, one per 256-bit band, with the cost-model n and the
// exact basis tuple grns_y_fixed_init_n produces for that band (wb = 32).  This
// is the single source of truth, expanded wherever the full set of CYao<...>
// instantiations is needed (grns_gpu.cu's run / ecmc dispatch, grns_edwc_test's
// all-band host check): a band is added or dropped here alone.  Each line is a
// distinct pair of device kernels (chain + table); the s >= 7 lines
// (1536/1792/2048) dominate compile time, so comment one out to trim the build
// if you do not need that size.  To expand, #define X(...) to use CYao<__VA_ARGS__>,
// call GRNS_YAO_CONFIGS(X), then #undef X.
//   args: N  S  GC CB CC KW CNEG ZW                               band
#define GRNS_YAO_CONFIGS(X)            \
    GRNS_B256(X(3,  3, 1, 1, 1,  4, 0, 0))  /* <=  256 */ \
    GRNS_B512(X(6,  3, 1, 1, 1,  5, 1, 0))  /* <=  512 */ \
    GRNS_B640(X(7,  3, 1, 1, 1,  5, 0, 1))  /* <=  640 */ \
    GRNS_B768(X(5,  5, 1, 1, 1,  6, 0, 0))  /* <=  768 */ \
    GRNS_B896(X(6,  5, 1, 1, 1,  6, 1, 0))  /* <=  896 */ \
    GRNS_B1024(X(7,  5, 1, 1, 1,  7, 0, 1))  /* <= 1024 */ \
    GRNS_B1280(X(7,  6, 1, 1, 1,  8, 0, 1))  /* <= 1280 */ \
    GRNS_B1536(X(7,  7, 1, 1, 1,  9, 0, 1))  /* <= 1536 */ \
    GRNS_B1792(X(6, 10, 1, 1, 1, 11, 1, 0))  /* <= 1792 */ \
    GRNS_B2048(X(6, 11, 1, 1, 1, 12, 1, 0))  /* <= 2048 */

// -DGRNS_NO_RNS=1: build the GPU program without the option-C RNS kernels
// (CIOS only, moduli up to 32 * the largest GMONT_CONFIGS L bits).  The RNS
// source stays; this only drops the instantiations (and their compile time).
#if defined(GRNS_NO_RNS) && GRNS_NO_RNS
#undef GRNS_YAO_CONFIGS
#define GRNS_YAO_CONFIGS(X)
#endif

#endif
