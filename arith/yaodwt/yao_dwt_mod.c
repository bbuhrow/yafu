#include "yd_profile.h"
// yao_dwt_mod: see yao_dwt_mod.h.  AVX-512F.
#include "yao_dwt_mod.h"
#include <immintrin.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef __m512d vd;
#define LD(p)      _mm512_load_pd(p)
#define ST(p, x)   _mm512_store_pd((p), (x))
#define MASK52     0xfffffffffffffULL
#define SPLIT      30

static double *dalloc(size_t n)
{
    void *p = _mm_malloc(n * sizeof(double), 64);
    if (!p) return NULL;
    memset(p, 0, n * sizeof(double));
    return p;
}

// default digit widths for the Yao offsets (max roundoff ~0.2-0.35)
static double bmax_default(int N) { return N <= 512 ? 18.0 : (N <= 1024 ? 17.5 : 17.0); }

// smallest length r0 2^k (r0 = 1, 3, 5) whose digits fit bmax
static int choose_len(int w, double bmax)
{
    for (int N = 8; ; N++)
    {
        int m = N;
        while (m % 2 == 0) m /= 2;
        if (m != 1 && m != 3 && m != 5) continue;
        if (N / m < 4) continue;
        if ((double)w / N <= (bmax > 0 ? bmax : bmax_default(N))) return N;
    }
}

static void split_const(unsigned __int128 v, double sign, double *lo, double *hi)
{
    unsigned __int128 h = v >> SPLIT;
    if (h >> SPLIT) { fprintf(stderr, "ydm: extension constant too large\n"); exit(1); }
    *lo = sign * (double)(uint64_t)(v & ((1ULL << SPLIT) - 1));
    *hi = sign * (double)(uint64_t)h;
}

ydm_ctx_t *ydm_init(mpz_t N, double bmax)
{
    ydm_ctx_t *m = calloc(1, sizeof(*m));
    int nb = (int)mpz_sizeinbase(N, 2), i, j;
    uint32_t d[YD_NCH];
    mpz_t t, cm;
    if (!m || mpz_cmp_ui(N, 3) < 0 || mpz_even_p(N)) { free(m); return NULL; }
    m->n = 8;
    m->koff = m->n / 2 + 1;
    // 8 spare bits over N: room for the signed-representative offset
    m->fx = rnsy_fixed_init_dwt(nb + 8, m->n);
    if (!m->fx) { free(m); return NULL; }
    rnsy_fixed_t *fx = m->fx;
    mpz_inits(t, cm, NULL);
    mpz_gcd(t, N, fx->MC);
    if (mpz_cmp_ui(t, 1) || !mpz_invert(cm, fx->MB, N))
    {
        mpz_clears(t, cm, NULL);
        rnsy_fixed_free(fx);
        free(m);
        return NULL;
    }
    mpz_init_set(m->modulus, N);
    mpz_init_set(m->MBinvmodN, cm);
    mpz_init(m->MBmodN);
    mpz_mod(m->MBmodN, fx->MB, N);
    int w = fx->w;
    int Nf = choose_len(w, bmax);
    for (i = 0; i < 8; i++) { d[2 * i] = (uint32_t)fx->db[i]; d[2 * i + 1] = (uint32_t)fx->dc[i]; }
    m->c = yd_init_n(w, Nf, d);
    m->bits = (double)w / Nf;
    yd_ctx_t *c = m->c;

    yd_vec_t k12 = yd_alloc(c), k3 = yd_alloc(c);
    m->K12t = yd_alloc(c); m->K3t = yd_alloc(c);
    m->MBk = yd_alloc(c); m->nMC = yd_alloc(c);
    for (i = 0; i < 8; i++)
    {
        // Generate only the scalar multipliers. yd_set reduces modulo the channel.
        mpz_invert(t, N, fx->b[i]);
        mpz_mul(t, t, fx->Biinv_b[i]);
        mpz_neg(t, t);
        yd_set(c, k12, 2 * i, t);
        yd_set(c, k12, 2 * i + 1, fx->g1_c[i]);
        mpz_invert(t, fx->MB, fx->c[i]);
        mpz_mul(t, t, fx->Cjinv_c[i]);
        mpz_mod(t, t, fx->c[i]);
        mpz_mul(t, t, N);
        yd_set(c, k3, 2 * i + 1, t);
        mpz_mul_ui(t, fx->MB, m->koff);
        yd_set(c, m->MBk, 2 * i + 1, t);            // reduced mod c_i by yd_set
        yd_set(c, m->nMC, 2 * i, fx->negMC_b[i]);
    }
    yd_fwd(c, m->K12t, k12);
    yd_fwd(c, m->K3t, k3);
    yd_vfree(k12); yd_vfree(k3);

    m->e1lo = dalloc(64); m->e1hi = dalloc(64); m->e2lo = dalloc(64); m->e2hi = dalloc(64);
    for (i = 0; i < 8; i++)
        for (j = 0; j < 8; j++)
        {
            // first extension: input B channel i, output C channel j (lane j)
            split_const((unsigned __int128)fx->Bt[i][j] << fx->zB[j], 1.0,
                m->e1lo + i * 8 + j, m->e1hi + i * 8 + j);
            // second: input C channel j, output B channel i (lane i);
            // |C_j|_{b_i} = (cneg ? -1 : 1) Ct[j][i] 2^zC[i]
            split_const((unsigned __int128)fx->Ct[j][i] << fx->zC[i], fx->cneg ? -1.0 : 1.0,
                m->e2lo + j * 8 + i, m->e2hi + j * 8 + i);
        }
    for (i = 0; i < 8; i++)
    {
        m->BrN[i] = (fx->Br[i] * fx->MBinv_r * mpz_getlimbn(N, 0)) & MASK52;
        m->Cr[i] = fx->Cr[i];
    }
    m->MBinv_r = fx->MBinv_r;
    m->MCinv_r = fx->MCinv_r;
    mpz_mul_ui(t, N, m->koff);
    m->kN_r = mpz_getlimbn(t, 0) & MASK52;

    m->s1 = yd_alloc(c); m->s2 = yd_alloc(c);
    m->P = yd_alloc(c); m->Q = yd_alloc(c); m->B = yd_alloc(c);
    m->S0 = dalloc((size_t)c->N * 8); m->S1 = dalloc((size_t)c->N * 8);
    m->amin = 1 << 30; m->amax = -(1 << 30);
    mpz_clears(t, cm, NULL);
    return m;
}

void ydm_free(ydm_ctx_t *m)
{
    yd_vfree(m->K12t); yd_vfree(m->K3t); yd_vfree(m->MBk); yd_vfree(m->nMC);
    yd_vfree(m->s1); yd_vfree(m->s2); yd_vfree(m->P); yd_vfree(m->Q); yd_vfree(m->B);
    _mm_free(m->e1lo); _mm_free(m->e1hi); _mm_free(m->e2lo); _mm_free(m->e2hi); _mm_free(m->S0); _mm_free(m->S1);
    yd_free(m->c);
    mpz_clears(m->modulus, m->MBmodN, m->MBinvmodN, NULL);
    rnsy_fixed_free(m->fx);
    free(m);
}

ydm_num_t ydm_alloc(ydm_ctx_t *m) { ydm_num_t x = { yd_alloc(m->c), 0 }; return x; }
void ydm_nfree(ydm_num_t x) { yd_vfree(x.v); }
void ydm_copy(ydm_ctx_t *m, ydm_num_t *dst, const ydm_num_t *src) { yd_copy(m->c, dst->v, src->v); dst->r = src->r; }

void ydm_to_monty(ydm_ctx_t *m, ydm_num_t *x, mpz_t a)
{
    rnsy_fixed_t *fx = m->fx;
    mpz_t X, t;
    mpz_inits(X, t, NULL);
    mpz_mul(X, a, m->MBmodN);
    mpz_mod(X, X, m->modulus);
    for (int i = 0; i < fx->n; i++)
    {
        yd_set(m->c, x->v, 2*i, X);
        mpz_mod(t, X, fx->c[i]);
        mpz_mul(t, t, fx->Cjinv_c[i]);
        yd_set(m->c, x->v, 2*i+1, t);
    }
    x->r = mpz_getlimbn(X, 0) & MASK52;
    mpz_clears(X, t, NULL);
}

void ydm_from_monty(ydm_ctx_t *m, mpz_t a, const ydm_num_t *x)
{
    rnsy_fixed_t *fx = m->fx;
    mpz_t t;
    mpz_init(t);
    mpz_set_ui(a, 0);
    for (int i = 0; i < fx->n; i++)
    {
        yd_get(m->c, t, x->v, 2*i);
        mpz_mul(t, t, fx->Biinv_b[i]);
        mpz_mod(t, t, fx->b[i]);
        mpz_addmul(a, t, fx->Bi[i]);
    }
    mpz_mod(a, a, fx->MB);
    mpz_mul(a, a, m->MBinvmodN);
    mpz_mod(a, a, m->modulus);
    mpz_clear(t);
}

void ydm_pre(ydm_ctx_t *m, ydm_pre_t *p, const ydm_num_t *x)
{
    yd_fwd(m->c, p->t, x->v);
    p->r = x->r;
}

// dst (lane = output channel) = sum_i src lane i * (hi 2^30 + lo)[i][lane]
//   + mul * add, as balanced digits mod 2^w - dv[lane]
static void ext(ydm_ctx_t *m, double *dst, const double *src, const double *lo,
    const double *hi, const double *add, double mul, const double *dv)
{
    yd_ctx_t *c = m->c;
    const int N = c->N;
    yd_mark(OTHER);
    double *S0 = m->S0, *S1 = m->S1;
    vd L[8], H[8];
    for (int i = 0; i < 8; i++) { L[i] = LD(lo + i * 8); H[i] = LD(hi + i * 8); }
    for (int k = 0; k < N; k++)
    {
        vd v = LD(src + k * 8), a0 = _mm512_setzero_pd(), a1 = _mm512_setzero_pd();
        for (int i = 0; i < 8; i++)
        {
            vd b = _mm512_permutexvar_pd(_mm512_set1_epi64(i), v);
            a0 = _mm512_fmadd_pd(b, L[i], a0);
            a1 = _mm512_fmadd_pd(b, H[i], a1);
        }
        ST(S0 + k * 8, a0);
        ST(S1 + k * 8, a1);
    }
    yd_mark(MATRIX);
    yd_carry(c, S1, dv);
    yd_mark(EXT_CARRY);                            // the 2^30 half, balanced
    vd two30 = _mm512_set1_pd((double)(1ULL << SPLIT)), vm = _mm512_set1_pd(mul);
    for (int k = 0; k < N; k++)
        ST(dst + k * 8, _mm512_fmadd_pd(vm, LD(add + k * 8),
            _mm512_fmadd_pd(two30, LD(S1 + k * 8), LD(S0 + k * 8))));
    yd_mark(COMBINE);
    yd_carry(c, dst, dv);
    yd_mark(EXT_CARRY);
}

// steps 2-6, from the channel products in m->P
static double finish(ydm_ctx_t *m, ydm_num_t *z, uint64_t rxy)
{
    yd_ctx_t *c = m->c;
    double e, err;
    int i;
    // 2: xi_i (re), A_j (im)
    err = yd_mulk(c, m->P, m->P, m->K12t, m->s1);
    // 3: Q_j (im of Q; re stays 0) and the r channel of Z
    uint64_t ur = rxy * m->MBinv_r + m->kN_r;
    for (i = 0; i < 8; i++)
        ur += yd_low52(c, m->P.re, i) * m->BrN[i];
    ur &= MASK52;
    ext(m, m->Q.im, m->P.re, m->e1lo, m->e1hi, m->MBk.im, 1.0, c->dim);
    // 4: Q_j g2_j
    e = yd_mulk(c, m->B, m->Q, m->K3t, m->s1);
    if (e > err) err = e;
    // 5: xi'_j = A_j + Q_j g2_j (im of z); alpha'
    for (int k = 0; k < c->N * 8; k += 8)
        ST(z->v.im + k, _mm512_add_pd(LD(m->P.im + k), LD(m->B.im + k)));
    yd_mark(SUM);
    yd_carry(c, z->v.im, c->dim);
    yd_mark(SUM_CARRY);
    uint64_t sr = 0;
    for (i = 0; i < 8; i++)
        sr += yd_low52(c, z->v.im, i) * m->Cr[i];
    int64_t alpha = (int64_t)(((sr - ur) * m->MCinv_r) & MASK52);
    if (alpha >= (int64_t)1 << 51) alpha -= (int64_t)1 << 52;
    if (alpha >= -(m->n / 2 + 2) && alpha <= m->n / 2 + 2)
    {
        if (alpha < m->amin) m->amin = (int)alpha;
        if (alpha > m->amax) m->amax = (int)alpha;
    }
    // an inconsistent channel set (any channel corrupted) represents a huge
    // integer: alpha' then falls out of range.  Finish anyway (the state
    // stays defined) and report it as a maximal rounding error.
    if (alpha < -(m->n / 2 + 2) || alpha > m->n / 2 + 2)
    {
        m->abad++;
        alpha = 0;
        err = 1.0;
    }
    // 6: U_i (re of z)
    ext(m, z->v.re, z->v.im, m->e2lo, m->e2hi, m->nMC.re, (double)alpha, c->dre);
    z->r = ur;
    return err;
}

double ydm_sqr(ydm_ctx_t *m, ydm_num_t *z, const ydm_num_t *x)
{
    uint64_t rxy = x->r * x->r;
    double e = yd_sqr(m->c, m->P, x->v, m->s1), f = finish(m, z, rxy);
    return e > f ? e : f;
}

double ydm_mul(ydm_ctx_t *m, ydm_num_t *z, const ydm_num_t *x, const ydm_num_t *y)
{
    uint64_t rxy = x->r * y->r;
    double e = yd_mul(m->c, m->P, x->v, y->v, m->s1, m->s2), f = finish(m, z, rxy);
    return e > f ? e : f;
}

double ydm_mulp(ydm_ctx_t *m, ydm_num_t *z, const ydm_num_t *x, const ydm_pre_t *y)
{
    uint64_t rxy = x->r * y->r;
    double e = yd_mulk(m->c, m->P, x->v, y->t, m->s1), f = finish(m, z, rxy);
    return e > f ? e : f;
}

void ydm_mul_small(ydm_ctx_t *m, ydm_num_t *x, uint32_t k)
{
    yd_ctx_t *c = m->c;
    __m512d vk = _mm512_set1_pd((double)k);
    for (int i = 0; i < c->N * 8; i += 8)
    {
        ST(x->v.re + i, _mm512_mul_pd(LD(x->v.re + i), vk));
        ST(x->v.im + i, _mm512_mul_pd(LD(x->v.im + i), vk));
    }
    yd_carry(c, x->v.re, c->dre);
    yd_carry(c, x->v.im, c->dim);
    x->r = (x->r * k) & MASK52;
}
