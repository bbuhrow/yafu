#include "yd_profile.h"
// yao_dwt: see yao_dwt.h.  AVX-512F prototype: radix-4 (+ one radix-2
// stage for odd log N), power-of-2 lengths, sectioned carry release.
#include "yao_dwt.h"
#include <immintrin.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

typedef __m512d vd;
#define LD(p)      _mm512_load_pd(p)
#define ST(p, x)   _mm512_store_pd((p), (x))
#define BC(x)      _mm512_set1_pd(x)
#define ADD        _mm512_add_pd
#define SUB        _mm512_sub_pd
#define MUL        _mm512_mul_pd
#define FMA        _mm512_fmadd_pd
#define FMS        _mm512_fmsub_pd
#define FNMA       _mm512_fnmadd_pd
#define RND(x)     _mm512_roundscale_pd((x), _MM_FROUND_TO_NEAREST_INT | _MM_FROUND_NO_EXC)
#define ABS(x)     _mm512_abs_pd(x)
#define MAX        _mm512_max_pd

static void *aalloc(size_t bytes)
{
    void *p = _mm_malloc(bytes ? bytes : 64, 64);
    if (!p) return NULL;
    memset(p, 0, bytes);
    return p;
}

static uint32_t rev(uint32_t x, int bits)
{
    uint32_t r = 0;
    for (int i = 0; i < bits; i++, x >>= 1) r = (r << 1) | (x & 1);
    return r;
}

yd_ctx_t *yd_init(int w, int logN, const uint32_t *d) { return yd_init_n(w, 1 << logN, d); }

yd_ctx_t *yd_init_n(int w, int N, const uint32_t *d)
{
    yd_ctx_t *c = calloc(1, sizeof(*c));
    int k, ch, r0 = (N % 5 == 0) ? 5 : (N % 3 == 0) ? 3 : 1, m = N / r0, logm = 0;
#ifdef YD_RADIX7
    if (N % 7 == 0) { r0=7; m=N/7; }
#endif
    while ((1 << logm) < m) logm++;
    if ((1 << logm) != m || m < 4) { free(c); return NULL; }
    c->w = w; c->N = N; c->r0 = r0; c->m = m; c->logm = logm;
    c->logN = (r0 == 1) ? logm : -1;
    memcpy(c->d, d, sizeof(c->d));
    c->e = malloc((N + 1) * sizeof(int));
    for (k = 0; k <= N; k++)
        c->e[k] = (int)(((int64_t)w * k + N - 1) / N);     // ceil(w k / N)
    c->pw = aalloc(N * 8); c->ipw = aalloc(N * 8);
    for (k = 0; k < N; k++)
    {
        int b = c->e[k + 1] - c->e[k];
        c->pw[k] = ldexp(1.0, b);
        c->ipw[k] = ldexp(1.0, -b);
    }
    // weight a_k = 2^(e_k - wk/N) d^(k/N) = ws[k] dh[k >> YD_WT] dl[k & mask]
    // (GIMPS-style two-level table instead of N x 16 doubles)
    int nh = (N >> YD_WT) + 1, T = 1 << YD_WT;
    c->ws = aalloc(N * 8); c->iws = aalloc(N * 8);
    c->dhr = aalloc((size_t)nh * 64); c->dhi = aalloc((size_t)nh * 64);
    c->dlr = aalloc((size_t)T * 64); c->dli = aalloc((size_t)T * 64);
    c->idhr = aalloc((size_t)nh * 64); c->idhi = aalloc((size_t)nh * 64);
    c->idlr = aalloc((size_t)T * 64); c->idli = aalloc((size_t)T * 64);
    for (k = 0; k < N; k++)
    {
        // Subtract in integers: cancellation at million-bit widths otherwise
        // destroys significant bits for non-dyadic digit distributions.
        int64_t residual = (int64_t)c->e[k] * N - (int64_t)w * k;
        long double a = exp2l((long double)residual / N);
        c->ws[k] = (double)a;
        c->iws[k] = (double)(1.0L / (a * 4.0L * N));
    }
    for (ch = 0; ch < YD_NCH; ch++)
    {
        long double l2d = log2l((long double)d[ch]);
        double *hr = (ch & 1) ? c->dhi : c->dhr, *lr = (ch & 1) ? c->dli : c->dlr;
        double *ihr = (ch & 1) ? c->idhi : c->idhr, *ilr = (ch & 1) ? c->idli : c->idlr;
        for (k = 0; k < nh; k++)
        {
            long double v = exp2l(l2d * (long double)(k * T) / N);
            hr[k * 8 + ch / 2] = (double)v; ihr[k * 8 + ch / 2] = (double)(1.0L / v);
        }
        for (k = 0; k < T; k++)
        {
            long double v = exp2l(l2d * (long double)k / N);
            lr[k * 8 + ch / 2] = (double)v; ilr[k * 8 + ch / 2] = (double)(1.0L / v);
        }
    }
    for (ch = 0; ch < YD_NCH; ch++)
        ((ch & 1) ? c->dim : c->dre)[ch / 2] = (double)d[ch];
    c->twr = aalloc((N + 1) * 8); c->twi = aalloc((N + 1) * 8);
    for (k = 0; k < N; k++)
    {
        long double th = -2.0L * 3.14159265358979323846264338327950288L * k / N;
        c->twr[k] = (double)cosl(th);
        c->twi[k] = (double)sinl(th);
    }
    c->part = malloc(N * sizeof(uint32_t));
    // position p = u m + p' holds frequency f = u + r0 * rev(p') (radix-r0
    // first stage, then radix-4/2 bit-reversed within each block of m)
    for (k = 0; k < N; k++)
    {
        uint32_t u = k / m, f = u + r0 * rev(k % m, logm), g = (N - f) % N;
        c->part[k] = (g % r0) * m + rev(g / r0, logm);
    }
    return c;
}

void yd_free(yd_ctx_t *c)
{
    free(c->e); _mm_free(c->pw); _mm_free(c->ipw); _mm_free(c->ws); _mm_free(c->iws);
    _mm_free(c->dhr); _mm_free(c->dhi); _mm_free(c->dlr); _mm_free(c->dli);
    _mm_free(c->idhr); _mm_free(c->idhi); _mm_free(c->idlr); _mm_free(c->idli); _mm_free(c->twr); _mm_free(c->twi); free(c->part); free(c);
}

yd_vec_t yd_alloc(yd_ctx_t *c)
{
    yd_vec_t v = { aalloc((size_t)c->N * 64), aalloc((size_t)c->N * 64) };
    return v;
}
void yd_vfree(yd_vec_t v) { _mm_free(v.re); _mm_free(v.im); }
void yd_copy(yd_ctx_t *c, yd_vec_t dst, yd_vec_t src)
{
    memcpy(dst.re, src.re, (size_t)c->N * 64);
    memcpy(dst.im, src.im, (size_t)c->N * 64);
}

// ---- test conversions ----
void yd_set(yd_ctx_t *c, yd_vec_t v, int ch, mpz_t X)
{
    mpz_t m, t, f;
    mpz_inits(m, t, f, NULL);
    mpz_setbit(m, c->w); mpz_sub_ui(m, m, c->d[ch]);
    mpz_mod(t, X, m);
    double *p = ((ch & 1) ? v.im : v.re) + ch / 2;
    long carry = 0;
    for (int k = 0; k < c->N; k++)
    {
        int b = c->e[k + 1] - c->e[k];
        mpz_tdiv_q_2exp(f, t, c->e[k]);
        mpz_tdiv_r_2exp(f, f, b);
        long dg = (long)mpz_get_ui(f) + carry;
        if (dg >= (1L << (b - 1))) { dg -= 1L << b; carry = 1; } else carry = 0;
        p[k * 8] = (double)dg;
    }
    p[0] += (double)(carry * (long)c->d[ch]);     // 2^w == d
    mpz_clears(m, t, f, NULL);
}

void yd_get(yd_ctx_t *c, mpz_t X, yd_vec_t v, int ch)
{
    mpz_t m, t;
    mpz_inits(m, t, NULL);
    const double *p = ((ch & 1) ? v.im : v.re) + ch / 2;
    mpz_set_ui(X, 0);
    for (int k = c->N - 1; k >= 0; k--)
    {
        mpz_set_d(t, p[k * 8]);
        mpz_mul_2exp(X, X, c->e[k + 1] - c->e[k]);
        mpz_add(X, X, t);
    }
    mpz_setbit(m, c->w); mpz_sub_ui(m, m, c->d[ch]);
    mpz_mod(X, X, m);
    mpz_clears(m, t, NULL);
}

// ---- transforms ----
// complex multiply (xr + i xi)(wr + i wi), and by the conjugate of w
#define CMUL(or, oi, xr, xi, wr, wi) do { vd t_ = (xr); (or) = FMS(t_, (wr), MUL((xi), (wi))); (oi) = FMA(t_, (wi), MUL((xi), (wr))); } while (0)
#define CMULC(or, oi, xr, xi, wr, wi) do { vd t_ = (xr); (or) = FMA(t_, (wr), MUL((xi), (wi))); (oi) = FMS((xi), (wr), MUL(t_, (wi))); } while (0)

// DIF, radix 4 (= two radix-2 stages, same bit-reversed output), and a
// final radix-2 stage of length 2 when log N is odd
// weights of digit k (re / im channel sets), and the inverse scale
#define WT_(t, k) LD((t) + (size_t)(k) * 8)
#define WRE(c, k) MUL(BC((c)->ws[k]), MUL(WT_((c)->dhr, (k) >> YD_WT), WT_((c)->dlr, (k) & ((1 << YD_WT) - 1))))
#define WIM(c, k) MUL(BC((c)->ws[k]), MUL(WT_((c)->dhi, (k) >> YD_WT), WT_((c)->dli, (k) & ((1 << YD_WT) - 1))))
#define IWRE(c, k) MUL(BC((c)->iws[k]), MUL(WT_((c)->idhr, (k) >> YD_WT), WT_((c)->idlr, (k) & ((1 << YD_WT) - 1))))
#define IWIM(c, k) MUL(BC((c)->iws[k]), MUL(WT_((c)->idhi, (k) >> YD_WT), WT_((c)->idli, (k) & ((1 << YD_WT) - 1))))

// radix-3 / radix-5 stage over the whole length (m = N / r0 per block):
// y_u = W_N^(j u) sum_t a_(j + t m) w_r^(t u), and the exact inverse
static const double C5_1 = 0.30901699437494742410, C5_2 = -0.80901699437494742410;
static const double S5_1 = 0.95105651629515357212, S5_2 = 0.58778525229247312917;
static const double S3 = 0.86602540378443864676;

// forward small DFTs on vectors (sign = -1) or inverse (sign = +1)
static inline void dft3(vd *xr, vd *xi, double sign)
{
    vd sr = ADD(xr[1], xr[2]), si = ADD(xi[1], xi[2]);
    vd dr = SUB(xr[1], xr[2]), di = SUB(xi[1], xi[2]);
    vd mr = FNMA(BC(0.5), sr, xr[0]), mi = FNMA(BC(0.5), si, xi[0]);
    // t = sign * i * S3 * d  ->  (-sign S3 di, sign S3 dr)
    vd tr = MUL(BC(-sign * S3), di), ti = MUL(BC(sign * S3), dr);
    xr[0] = ADD(xr[0], sr); xi[0] = ADD(xi[0], si);
    xr[1] = ADD(mr, tr); xi[1] = ADD(mi, ti);
    xr[2] = SUB(mr, tr); xi[2] = SUB(mi, ti);
}
static inline void dft5(vd *xr, vd *xi, double sign)
{
    vd b1r = ADD(xr[1], xr[4]), b1i = ADD(xi[1], xi[4]), d1r = SUB(xr[1], xr[4]), d1i = SUB(xi[1], xi[4]);
    vd b2r = ADD(xr[2], xr[3]), b2i = ADD(xi[2], xi[3]), d2r = SUB(xr[2], xr[3]), d2i = SUB(xi[2], xi[3]);
    vd r1r = FMA(BC(C5_1), b1r, FMA(BC(C5_2), b2r, xr[0])), r1i = FMA(BC(C5_1), b1i, FMA(BC(C5_2), b2i, xi[0]));
    vd r2r = FMA(BC(C5_2), b1r, FMA(BC(C5_1), b2r, xr[0])), r2i = FMA(BC(C5_2), b1i, FMA(BC(C5_1), b2i, xi[0]));
    vd i1r = FMA(BC(S5_1), d1r, MUL(BC(S5_2), d2r)), i1i = FMA(BC(S5_1), d1i, MUL(BC(S5_2), d2i));
    vd i2r = FMS(BC(S5_2), d1r, MUL(BC(S5_1), d2r)), i2i = FMS(BC(S5_2), d1i, MUL(BC(S5_1), d2i));
    // y1 = r1 + sign i i1, y4 = r1 - sign i i1, y2 = r2 + sign i i2, y3 = r2 - sign i i2
    vd t1r = MUL(BC(-sign), i1i), t1i = MUL(BC(sign), i1r);
    vd t2r = MUL(BC(-sign), i2i), t2i = MUL(BC(sign), i2r);
    xr[0] = ADD(xr[0], ADD(b1r, b2r)); xi[0] = ADD(xi[0], ADD(b1i, b2i));
    xr[1] = ADD(r1r, t1r); xi[1] = ADD(r1i, t1i);
    xr[4] = SUB(r1r, t1r); xi[4] = SUB(r1i, t1i);
    xr[2] = ADD(r2r, t2r); xi[2] = ADD(r2i, t2i);
    xr[3] = SUB(r2r, t2r); xi[3] = SUB(r2i, t2i);
}

#ifdef YD_RADIX7
// Optional outer stage for split-base precision trials. Pair the +/- roots.
#define YD_OUTER 7
static inline void dft7(vd *r, vd *i, double sign)
{
    static const double co[7]={1, .6234898018587335,-.2225209339563144,-.9009688679024191,
                                 -.9009688679024191,-.2225209339563144,.6234898018587335};
    static const double si[7]={0, .7818314824680298,.9749279121818236,.4338837391175581,
                                 -.4338837391175581,-.9749279121818236,-.7818314824680298};
    vd sr[3],si0[3],dr[3],di[3],r0=r[0],i0=i[0];
    for (int k=1;k<=3;k++) {
        sr[k-1]=ADD(r[k],r[7-k]); si0[k-1]=ADD(i[k],i[7-k]);
        dr[k-1]=SUB(r[k],r[7-k]); di[k-1]=SUB(i[k],i[7-k]);
        r[0]=ADD(r[0],sr[k-1]); i[0]=ADD(i[0],si0[k-1]);
    }
    for (int j=1;j<=3;j++) {
        vd a=r0,b=i0,u=BC(0),v=BC(0);
        for (int k=1;k<=3;k++) {
            vd x=BC(co[(j*k)%7]),y=BC(sign*si[(j*k)%7]);
            a=FMA(x,sr[k-1],a); b=FMA(x,si0[k-1],b);
            u=FMA(y,dr[k-1],u); v=FMA(y,di[k-1],v);
        }
        r[j]=SUB(a,v); r[7-j]=ADD(a,v);
        i[j]=ADD(b,u); i[7-j]=SUB(b,u);
    }
}
#else
#define YD_OUTER 5
#endif

static void first_stage(const yd_ctx_t *c, double *re, double *im, const double *sr, const double *si)
{
    const int r = c->r0, m = c->m;
    vd xr[YD_OUTER], xi[YD_OUTER];
    for (int j = 0; j < m; j++)
    {
        for (int t = 0; t < r; t++)
        {
            size_t o = (size_t)(j + t * m) * 8;
            if (sr) { int kk = j + t * m; xr[t] = MUL(LD(sr + o), WRE(c, kk)); xi[t] = MUL(LD(si + o), WIM(c, kk)); }
            else { xr[t] = LD(re + o); xi[t] = LD(im + o); }
        }
#ifdef YD_RADIX7
        if (r == 7) dft7(xr, xi, -1.0); else
#endif
        if (r == 3) dft3(xr, xi, -1.0); else dft5(xr, xi, -1.0);
        for (int u = 0; u < r; u++)
        {
            size_t o = (size_t)(j + u * m) * 8;
            if (j && u)
            {
                int k = j * u;
                CMUL(xr[u], xi[u], xr[u], xi[u], BC(c->twr[k]), BC(c->twi[k]));
            }
            ST(re + o, xr[u]); ST(im + o, xi[u]);
        }
    }
}

static void last_stage_inv(const yd_ctx_t *c, double *re, double *im)
{
    const int r = c->r0, m = c->m;
    vd xr[YD_OUTER], xi[YD_OUTER];
    for (int j = 0; j < m; j++)
    {
        for (int u = 0; u < r; u++)
        {
            size_t o = (size_t)(j + u * m) * 8;
            xr[u] = LD(re + o); xi[u] = LD(im + o);
            if (j && u)
            {
                int k = j * u;
                CMULC(xr[u], xi[u], xr[u], xi[u], BC(c->twr[k]), BC(c->twi[k]));
            }
        }
#ifdef YD_RADIX7
        if (r == 7) dft7(xr, xi, 1.0); else
#endif
        if (r == 3) dft3(xr, xi, 1.0); else dft5(xr, xi, 1.0);
        for (int t = 0; t < r; t++)
        {
            size_t o = (size_t)(j + t * m) * 8;
            ST(re + o, xr[t]); ST(im + o, xi[t]);
        }
    }
}

// one radix-4 DIF stage of length len on [lo, hi) (multiples of len);
// sr/si (weighted on load) feed it when non-NULL
static inline void dif4_strip(const yd_ctx_t *c, double *re, double *im, int len, int lo, int hi,
    const double *sr, const double *si,int col,int width)
{
    const int q = len >> 2, step = c->N / len;
    for (int blk = lo; blk < hi; blk += len)
        for (int j = col; j < col+width; j++)
        {
            size_t o0 = (size_t)(blk + j) * 8, o1 = o0 + (size_t)q * 8, o2 = o1 + (size_t)q * 8, o3 = o2 + (size_t)q * 8;
            vd a0r, a0i, a1r, a1i, a2r, a2i, a3r, a3i;
            if (sr)
            {
                int k0 = blk + j;
                a0r = MUL(LD(sr + o0), WRE(c, k0));         a0i = MUL(LD(si + o0), WIM(c, k0));
                a1r = MUL(LD(sr + o1), WRE(c, k0 + q));     a1i = MUL(LD(si + o1), WIM(c, k0 + q));
                a2r = MUL(LD(sr + o2), WRE(c, k0 + 2 * q)); a2i = MUL(LD(si + o2), WIM(c, k0 + 2 * q));
                a3r = MUL(LD(sr + o3), WRE(c, k0 + 3 * q)); a3i = MUL(LD(si + o3), WIM(c, k0 + 3 * q));
            }
            else
            {
                a0r = LD(re + o0); a0i = LD(im + o0); a1r = LD(re + o1); a1i = LD(im + o1);
                a2r = LD(re + o2); a2i = LD(im + o2); a3r = LD(re + o3); a3i = LD(im + o3);
            }
            vd t0r = ADD(a0r, a2r), t0i = ADD(a0i, a2i), t1r = SUB(a0r, a2r), t1i = SUB(a0i, a2i);
            vd t2r = ADD(a1r, a3r), t2i = ADD(a1i, a3i);
            vd t3r = SUB(a1i, a3i), t3i = SUB(a3r, a1r);         // -i (a1 - a3)
            vd y0r = ADD(t0r, t2r), y0i = ADD(t0i, t2i), y1r = SUB(t0r, t2r), y1i = SUB(t0i, t2i);
            vd y2r = ADD(t1r, t3r), y2i = ADD(t1i, t3i), y3r = SUB(t1r, t3r), y3i = SUB(t1i, t3i);
            if (j)
            {
                int k1 = j * step;
                CMUL(y1r, y1i, y1r, y1i, BC(c->twr[2 * k1]), BC(c->twi[2 * k1]));
                CMUL(y2r, y2i, y2r, y2i, BC(c->twr[k1]), BC(c->twi[k1]));
                CMUL(y3r, y3i, y3r, y3i, BC(c->twr[3 * k1]), BC(c->twi[3 * k1]));
            }
            ST(re + o0, y0r); ST(im + o0, y0i); ST(re + o1, y1r); ST(im + o1, y1i);
            ST(re + o2, y2r); ST(im + o2, y2i); ST(re + o3, y3r); ST(im + o3, y3i);
        }
}

static void dif4(const yd_ctx_t *c,double *re,double *im,int len,int lo,int hi,
                 const double *sr,const double *si)
{
    dif4_strip(c,re,im,len,lo,hi,sr,si,0,len/4);
}

// length-2 butterflies on [lo, hi)
static void bfly2(double *re, double *im, int lo, int hi)
{
    for (int blk = lo; blk < hi; blk += 2)
    {
        double *ar = re + (size_t)blk * 8, *ai = im + (size_t)blk * 8;
        vd xr = LD(ar), xi = LD(ai), yr = LD(ar + 8), yi = LD(ai + 8);
        ST(ar, ADD(xr, yr)); ST(ai, ADD(xi, yi)); ST(ar + 8, SUB(xr, yr)); ST(ai + 8, SUB(xi, yi));
    }
}

// one radix-4 DIT (inverse) stage of length len on [lo, hi)
static void dit4(const yd_ctx_t *c, double *re, double *im, int len, int lo, int hi)
{
    const int q = len >> 2, step = c->N / len;
    for (int blk = lo; blk < hi; blk += len)
        for (int j = 0; j < q; j++)
        {
            double *p0r = re + (size_t)(blk + j) * 8, *p0i = im + (size_t)(blk + j) * 8;
            double *p1r = p0r + (size_t)q * 8, *p1i = p0i + (size_t)q * 8;
            double *p2r = p1r + (size_t)q * 8, *p2i = p1i + (size_t)q * 8;
            double *p3r = p2r + (size_t)q * 8, *p3i = p2i + (size_t)q * 8;
            vd a0r = LD(p0r), a0i = LD(p0i), a1r = LD(p1r), a1i = LD(p1i);
            vd a2r = LD(p2r), a2i = LD(p2i), a3r = LD(p3r), a3i = LD(p3i);
            if (j)
            {
                int k1 = j * step;
                vd w2r = BC(c->twr[2 * k1]), w2i = BC(c->twi[2 * k1]);
                CMULC(a1r, a1i, a1r, a1i, w2r, w2i);
                CMULC(a3r, a3i, a3r, a3i, w2r, w2i);
            }
            vd s0r = ADD(a0r, a1r), s0i = ADD(a0i, a1i), s1r = SUB(a0r, a1r), s1i = SUB(a0i, a1i);
            vd s2r = ADD(a2r, a3r), s2i = ADD(a2i, a3i), s3r = SUB(a2r, a3r), s3i = SUB(a2i, a3i);
            if (j)
            {
                int k1 = j * step;
                vd w1r = BC(c->twr[k1]), w1i = BC(c->twi[k1]);
                CMULC(s2r, s2i, s2r, s2i, w1r, w1i);
                CMULC(s3r, s3i, s3r, s3i, w1r, w1i);
            }
            vd m3r = _mm512_sub_pd(_mm512_setzero_pd(), s3i), m3i = s3r;   // i * s3
            ST(p0r, ADD(s0r, s2r)); ST(p0i, ADD(s0i, s2i));
            ST(p2r, SUB(s0r, s2r)); ST(p2i, SUB(s0i, s2i));
            ST(p1r, ADD(s1r, m3r)); ST(p1i, ADD(s1i, m3i));
            ST(p3r, SUB(s1r, m3r)); ST(p3i, SUB(s1i, m3i));
        }
}

// Stage lengths (DIF order): [N (radix r0)], m, m/4, ..., 4, then 2 if
// log m is odd.  Stages longer than YD_BLK are full passes; the rest run
// block by block, so a block of <= YD_BLK points (32 KB) stays in L1 for
// all of them.  sr/si: source digits, weighted in the first stage.
static void fft_dif_w(const yd_ctx_t *c, double *re, double *im, const double *sr, const double *si)
{
    const int N = c->N;
    int len = c->m;
    if (c->r0 > 1)
    {
        first_stage(c, re, im, sr, si);
        sr = si = NULL;
    }
    for (; len > YD_BLK; len >>= 2)
    {
        dif4(c, re, im, len, 0, N, sr, si);
        sr = si = NULL;
    }
    const int bl = len;
    for (int b0 = 0; b0 < N; b0 += bl)
    {
        int l;
        for (l = bl; l >= 4; l >>= 2)
            dif4(c, re, im, l, b0, b0 + bl, (l == bl) ? sr : NULL, si);
        if (l == 2)
            bfly2(re, im, b0, b0 + bl);
    }
}

// inverse DIT on digit-reversed input, the exact reverse of fft_dif_w
static void fft_dit_inv(const yd_ctx_t *c, double *re, double *im)
{
    const int N = c->N;
    int bl = c->m;
    while (bl > YD_BLK) bl >>= 2;
    for (int b0 = 0; b0 < N; b0 += bl)
    {
        int l = 4;
        if (c->logm & 1)                    // the radix-2 stage comes first
        {
            bfly2(re, im, b0, b0 + bl);
            l = 8;
        }
        for (; l <= bl; l <<= 2)
            dit4(c, re, im, l, b0, b0 + bl);
    }
    for (int len = bl << 2; len <= c->m; len <<= 2)
        dit4(c, re, im, len, 0, N);
    if (c->r0 > 1)
        last_stage_inv(c, re, im);
}

static inline void fft_dif(const yd_ctx_t *c, double *re, double *im) { fft_dif_w(c, re, im, NULL, NULL); }

void yd_fwd(yd_ctx_t *c, yd_vec_t t, yd_vec_t v)
{
    yd_mark(OTHER);
    fft_dif_w(c, t.re, t.im, v.re, v.im);
    yd_mark(FORWARD);    // weights applied in the first stage
}

// release carries, re and im channel sets together, in YD_SEC interleaved
// sections (independent dependency chains); then each section's carry-out
// goes into the next section (the last one wraps times d: 2^w == d)
#define YD_SEC 4
static vd carry_pass(const yd_ctx_t *c, double *xr, double *xi, vd err)
{
    const int N = c->N, S = (N >= 4 * YD_SEC) ? YD_SEC : 1, M = N / S;
    vd cr[YD_SEC], ci[YD_SEC];
    int sec, m, k;
    for (sec = 0; sec < S; sec++) cr[sec] = ci[sec] = _mm512_setzero_pd();
    for (m = 0; m < M; m++)
        for (sec = 0; sec < S; sec++)
        {
            k = sec * M + m;
            vd pw = BC(c->pw[k]), ipw = BC(c->ipw[k]);
            vd tr = MUL(LD(xr + k * 8), IWRE(c, k)), ti = MUL(LD(xi + k * 8), IWIM(c, k));
            vd rr = RND(tr), ri = RND(ti);
            err = MAX(err, MAX(ABS(SUB(tr, rr)), ABS(SUB(ti, ri))));
            vd vr = ADD(rr, cr[sec]), vi = ADD(ri, ci[sec]);
            vd qr = RND(MUL(vr, ipw)), qi = RND(MUL(vi, ipw));
            ST(xr + k * 8, FNMA(qr, pw, vr)); ST(xi + k * 8, FNMA(qi, pw, vi));
            cr[sec] = qr; ci[sec] = qi;
        }
    for (sec = 0; sec < S; sec++)
    {
        vd yr = cr[sec], yi = ci[sec];
        k = (sec + 1) * M;
        if (k == N) { k = 0; yr = MUL(yr, _mm512_loadu_pd(c->dre)); yi = MUL(yi, _mm512_loadu_pd(c->dim)); }
        for (;;)
        {
            if ((_mm512_cmp_pd_mask(yr, _mm512_setzero_pd(), _CMP_NEQ_OQ) |
                 _mm512_cmp_pd_mask(yi, _mm512_setzero_pd(), _CMP_NEQ_OQ)) == 0) break;
            vd pw = BC(c->pw[k]), ipw = BC(c->ipw[k]);
            vd vr = ADD(LD(xr + k * 8), yr), vi = ADD(LD(xi + k * 8), yi);
            yr = RND(MUL(vr, ipw)); yi = RND(MUL(vi, ipw));
            ST(xr + k * 8, FNMA(yr, pw, vr)); ST(xi + k * 8, FNMA(yi, pw, vi));
            if (++k == N) { k = 0; yr = MUL(yr, _mm512_loadu_pd(c->dre)); yi = MUL(yi, _mm512_loadu_pd(c->dim)); }
        }
    }
    return err;
}

// exact integer digits (|x_k| < 2^51) -> balanced digits mod 2^w - d (d per
// lane in dv), in place; sectioned like carry_pass
void yd_carry(const yd_ctx_t *c, double *x, const double *dv)
{
    const int N = c->N, S = (N >= 4 * YD_SEC) ? YD_SEC : 1, M = N / S;
    vd cy[YD_SEC];
    int sec, m, k;
    for (sec = 0; sec < S; sec++) cy[sec] = _mm512_setzero_pd();
    for (m = 0; m < M; m++)
        for (sec = 0; sec < S; sec++)
        {
            k = sec * M + m;
            vd v = ADD(LD(x + k * 8), cy[sec]);
            vd q = RND(MUL(v, BC(c->ipw[k])));
            ST(x + k * 8, FNMA(q, BC(c->pw[k]), v));
            cy[sec] = q;
        }
    for (sec = 0; sec < S; sec++)
    {
        vd y = cy[sec];
        k = (sec + 1) * M;
        if (k == N) { k = 0; y = MUL(y, _mm512_loadu_pd(dv)); }
        while (_mm512_cmp_pd_mask(y, _mm512_setzero_pd(), _CMP_NEQ_OQ))
        {
            vd v = ADD(LD(x + k * 8), y);
            y = RND(MUL(v, BC(c->ipw[k])));
            ST(x + k * 8, FNMA(y, BC(c->pw[k]), v));
            if (++k == N) { k = 0; y = MUL(y, _mm512_loadu_pd(dv)); }
        }
    }
}

// value mod 2^52 of channel (array x, lane) from its signed digits
uint64_t yd_low52(const yd_ctx_t *c, const double *x, int lane)
{
    uint64_t r = 0;
    for (int k = 0; k < c->N && c->e[k] < 52; k++)
        r += (uint64_t)(int64_t)x[k * 8 + lane] << c->e[k];
    return r & 0xfffffffffffffULL;
}

double yd_pmul_inv(yd_ctx_t *c, yd_vec_t z, yd_vec_t ta, yd_vec_t tb)
{
    const int N = c->N;
    for (int p = 0; p < N; p++)
    {
        int q = (int)c->part[p];
        if (q < p) continue;
        vd zr = LD(ta.re + p * 8), zi = LD(ta.im + p * 8);
        vd qr = LD(ta.re + q * 8), qi = LD(ta.im + q * 8);
        vd ur = LD(tb.re + p * 8), ui = LD(tb.im + p * 8);
        vd vr = LD(tb.re + q * 8), vi = LD(tb.im + q * 8);
        // 2 X1 = Zp + conj Zq, 2 X2 = (Zp - conj Zq) / i  (same for Y)
        vd x1r = ADD(zr, qr), x1i = SUB(zi, qi);
        vd x2r = ADD(zi, qi), x2i = SUB(qr, zr);
        vd y1r = ADD(ur, vr), y1i = SUB(ui, vi);
        vd y2r = ADD(ui, vi), y2i = SUB(vr, ur);
        vd Ar = FMS(x1r, y1r, MUL(x1i, y1i)), Ai = FMA(x1r, y1i, MUL(x1i, y1r));
        vd Br = FMS(x2r, y2r, MUL(x2i, y2i)), Bi = FMA(x2r, y2i, MUL(x2i, y2r));
        // P_p = A + iB, P_q = conj A + i conj B   (times 4)
        ST(ta.re + p * 8, SUB(Ar, Bi)); ST(ta.im + p * 8, ADD(Ai, Br));
        if (q != p) { ST(ta.re + q * 8, ADD(Ar, Bi)); ST(ta.im + q * 8, SUB(Br, Ai)); }
    }
    yd_mark(PRODUCT);
    fft_dit_inv(c, ta.re, ta.im);
    yd_mark(INVERSE);
    if (z.re != ta.re)
    {
        memcpy(z.re, ta.re, (size_t)N * 64);
        memcpy(z.im, ta.im, (size_t)N * 64);
    }
    vd err = _mm512_setzero_pd();
    yd_mark(COPY);
    err = carry_pass(c, z.re, z.im, err);
    yd_mark(NORMALIZE);
    return _mm512_reduce_max_pd(err);
}

double yd_mul(yd_ctx_t *c, yd_vec_t z, yd_vec_t x, yd_vec_t y, yd_vec_t s1, yd_vec_t s2)
{
    yd_fwd(c, s1, x);
    yd_fwd(c, s2, y);
    return yd_pmul_inv(c, z, s1, s2);
}
double yd_sqr(yd_ctx_t *c, yd_vec_t z, yd_vec_t x, yd_vec_t s1)
{
    yd_fwd(c, s1, x);
    return yd_pmul_inv(c, z, s1, s1);
}
double yd_mulk(yd_ctx_t *c, yd_vec_t z, yd_vec_t x, yd_vec_t tk, yd_vec_t s1)
{
    yd_fwd(c, s1, x);
    return yd_pmul_inv(c, z, s1, tk);
}
