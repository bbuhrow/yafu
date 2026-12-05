/*
Copyright (c) 2026, Ben Buhrow
All rights reserved.

Redistribution and use in source and binary forms, with or without
modification, are permitted provided that the following conditions are met:

1. Redistributions of source code must retain the above copyright notice, this
   list of conditions and the following disclaimer.
2. Redistributions in binary form must reproduce the above copyright notice,
   this list of conditions and the following disclaimer in the documentation
   and/or other materials provided with the distribution.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND
ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED
WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT OWNER OR CONTRIBUTORS BE LIABLE FOR
ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES
(INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES;
LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND
ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
(INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
*/

/*
 * Vectorized Pollard-Brent rho.  Lane l iterates y -> y^2 + c[l] mod n; all
 * 8 lanes share n, so one vector Montgomery sqr and one mul (arith/vecmont
 * template cores, 8 numbers per vector, radix 2^52) advance all 8
 * polynomials per step.  The Brent schedule (r doubling, gcd every m = 256
 * steps, imax gcd blocks) is data independent, so it is the same as
 * mbrent() in factor/rho.c and the lanes run in lock step; lane l reproduces
 * mbrent(n, c[l]) step for step (values are Montgomery images of mbrent's).
 *
 * Arithmetic: residues are almost-Montgomery (AMM): any value < R = 2^(52S)
 * congruent to the true residue * R.
 *   y^2 + c : vecsqr (output < R), add c*R mod n, subtract n if >= R.
 *   q * (x - y) : the sign of x - y does not change gcd(q, n), so |x - y|
 *       (< R) is used and no reduction is needed.
 * At each gcd point the 8 lane q's are multiplied together mod n (GMP) and
 * one gcd is taken; only if it is not 1 are the lanes examined singly.
 * A lane with g == n backtracks from its saved ys like mbrent; if that also
 * gives n the lane is retired.  A factor found in any lane is divided out of
 * n and every lane continues on the cofactor (its sequence mod a divisor of
 * n is just the reduction of the sequence mod n), so no work is repeated.
 */

#include "vecrho.h"
#include "../arith/vecmont/vecmont.h"
#include "arith.h"
#include <stdlib.h>
#include <string.h>

#if defined(USE_AVX512F) || defined(USE_AVX2)

#if defined(USE_AVX512F)
#include <immintrin.h>
#endif

#define NL VECRHO_LANES
#define MASK52 0xfffffffffffffULL

typedef struct
{
    int S;                  // words of 52 bits; R = 2^(52 S)
    mpz_t n, R, Rinv;       // Rinv = R^-1 mod n
    vec_monty_t md;
    vecmont_mul_fn mul;
    vecmont_sqr_fn sqr;
    vec_bignum_t vx, vy, vys, vq, vd, vc, vn, vs;
    uint64_t *mem;          // backing store of the vectors above
    void *memraw;
    void *rhoraw;
    void *fpraw;
    uint64_t *tmp;          // S+2 limbs for pack/unpack
} vr_state_t;

static void *vr_alloc_align(size_t bytes, void **raw)
{
    uintptr_t p;
    *raw = malloc(bytes + 64);
    p = ((uintptr_t)*raw + 63) & ~(uintptr_t)63;
    memset((void *)p, 0, bytes);
    return (void *)p;
}

// lane `lane` of d (S words) <- z (0 <= z < R)
static void vr_pack(vr_state_t *st, uint64_t *d, int lane, const mpz_t z)
{
    int S = st->S, j;
    int nl = (52 * S + 63) / 64;
    size_t cnt = 0;
    memset(st->tmp, 0, (size_t)(nl + 2) * 8);
    mpz_export(st->tmp, &cnt, -1, 8, 0, 0, z);
    for (j = 0; j < S; j++)
    {
        int bit = 52 * j, li = bit >> 6, sh = bit & 63;
        uint64_t v = st->tmp[li] >> sh;
        if (sh > 12)
            v |= st->tmp[li + 1] << (64 - sh);
        d[j * NL + lane] = v & MASK52;
    }
}

static void vr_unpack(vr_state_t *st, mpz_t z, const uint64_t *d, int lane)
{
    int S = st->S, j;
    int nl = (52 * S + 63) / 64;
    memset(st->tmp, 0, (size_t)(nl + 2) * 8);
    for (j = 0; j < S; j++)
    {
        int bit = 52 * j, li = bit >> 6, sh = bit & 63;
        uint64_t w = d[j * NL + lane];
        st->tmp[li] |= w << sh;
        if (sh > 12)
            st->tmp[li + 1] |= w >> (64 - sh);
    }
    mpz_import(z, (size_t)nl, -1, 8, 0, 0, st->tmp);
}

static void vr_bn(vec_bignum_t *b, uint64_t *p, int S)
{
    b->data = p;
    b->size = S;
    b->signmask = 0;
    b->WORDS_ALLOC = (uint32_t)S;
}

static void vr_free_vectors(vr_state_t *st)
{
    free(st->memraw);
    free(st->rhoraw);
    free(st->fpraw);
    free(st->tmp);
    st->memraw = st->rhoraw = st->fpraw = NULL;
    st->tmp = NULL;
}

// (re)build everything that depends on n: S, R, Rinv, vrho, vn, vc (c*R)
static int vr_setup(vr_state_t *st, const mpz_t n, const uint32_t *c)
{
    int S, l;
    size_t vw;
    mpz_t t;
    uint64_t *p;

    S = (int)((mpz_sizeinbase(n, 2) + 51) / 52);
    if (S < 2)
        S = 2;
    st->S = S;
    mpz_set(st->n, n);
    mpz_set_ui(st->R, 1);
    mpz_mul_2exp(st->R, st->R, 52 * (mp_bitcnt_t)S);
    if (!mpz_invert(st->Rinv, st->R, n))
        return 0;
    if (!vecmulmod52_tmpl_get(S, &st->mul, &st->sqr))
        return 0;

    vw = (size_t)S * NL;
    st->mem = (uint64_t *)vr_alloc_align(8 * vw * sizeof(uint64_t), &st->memraw);
    p = st->mem;
    vr_bn(&st->vx, p, S); p += vw;
    vr_bn(&st->vy, p, S); p += vw;
    vr_bn(&st->vys, p, S); p += vw;
    vr_bn(&st->vq, p, S); p += vw;
    vr_bn(&st->vd, p, S); p += vw;
    vr_bn(&st->vc, p, S); p += vw;
    vr_bn(&st->vn, p, S); p += vw;
    vr_bn(&st->vs, p, S);

    memset(&st->md, 0, sizeof(st->md));
    st->md.NWORDS = (uint32_t)S;
    st->md.MAXBITS = (uint32_t)(52 * S);
    st->md.vrho = (base_t *)vr_alloc_align(NL * sizeof(base_t), &st->rhoraw);
    st->md.fpwork = (base_t *)vr_alloc_align(3 * vw * sizeof(base_t), &st->fpraw);
    st->tmp = (uint64_t *)malloc((size_t)(S + 4) * 8);

    mpz_init(t);
    // rho = -1/n mod 2^52
    mpz_set_ui(t, 1);
    mpz_mul_2exp(t, t, 52);
    {
        mpz_t ninv;
        mpz_init(ninv);
        mpz_invert(ninv, n, t);
        mpz_sub(ninv, t, ninv);
        for (l = 0; l < NL; l++)
            st->md.vrho[l] = mpz_get_64(ninv) & MASK52;
        mpz_clear(ninv);
    }
    for (l = 0; l < NL; l++)
    {
        vr_pack(st, st->vn.data, l, n);
        mpz_set_ui(t, c[l]);
        mpz_mul(t, t, st->R);
        mpz_mod(t, t, n);
        vr_pack(st, st->vc.data, l, t);
    }
    mpz_clear(t);
    return 1;
}

#if defined(USE_AVX512F)

#define VLD(p, j) _mm512_load_si512((const void *)((p) + (size_t)(j) * NL))
#define VST(p, j, v) _mm512_store_si512((void *)((p) + (size_t)(j) * NL), (v))

// y = y + c, minus n in lanes where that reaches R  (y < R, c < n < R)
static inline void vr_addmod(uint64_t *y, const uint64_t *c, const uint64_t *n, int S)
{
    const __m512i mask = _mm512_set1_epi64((long long)MASK52);
    __m512i cy = _mm512_setzero_si512(), t;
    __mmask8 m;
    int j;
    for (j = 0; j < S; j++)
    {
        t = _mm512_add_epi64(_mm512_add_epi64(VLD(y, j), VLD(c, j)), cy);
        cy = _mm512_srli_epi64(t, 52);
        VST(y, j, _mm512_and_si512(t, mask));
    }
    m = _mm512_test_epi64_mask(cy, cy);
    if (m)
    {
        __m512i br = _mm512_setzero_si512();
        for (j = 0; j < S; j++)
        {
            t = _mm512_add_epi64(_mm512_sub_epi64(VLD(y, j), VLD(n, j)), br);
            br = _mm512_srai_epi64(t, 52);
            _mm512_mask_store_epi64((void *)(y + (size_t)j * NL), m,
                _mm512_and_si512(t, mask));
        }
    }
}

// d = |x - y|
static inline void vr_absdiff(uint64_t *d, const uint64_t *x, const uint64_t *y, int S)
{
    const __m512i mask = _mm512_set1_epi64((long long)MASK52);
    __m512i br = _mm512_setzero_si512(), t;
    __mmask8 m;
    int j;
    for (j = 0; j < S; j++)
    {
        t = _mm512_add_epi64(_mm512_sub_epi64(VLD(x, j), VLD(y, j)), br);
        br = _mm512_srai_epi64(t, 52);
        VST(d, j, _mm512_and_si512(t, mask));
    }
    m = _mm512_test_epi64_mask(br, br);
    if (m)
    {
        br = _mm512_setzero_si512();
        for (j = 0; j < S; j++)
        {
            t = _mm512_add_epi64(_mm512_sub_epi64(VLD(y, j), VLD(x, j)), br);
            br = _mm512_srai_epi64(t, 52);
            _mm512_mask_store_epi64((void *)(d + (size_t)j * NL), m,
                _mm512_and_si512(t, mask));
        }
    }
}

#else   // AVX2 build: the mul/sqr cores are vectorized, these are plain C

static inline void vr_addmod(uint64_t *y, const uint64_t *c, const uint64_t *n, int S)
{
    uint64_t cy[NL] = { 0 };
    int j, l, any = 0;
    for (j = 0; j < S; j++)
        for (l = 0; l < NL; l++)
        {
            uint64_t t = y[j * NL + l] + c[j * NL + l] + cy[l];
            cy[l] = t >> 52;
            y[j * NL + l] = t & MASK52;
        }
    for (l = 0; l < NL; l++)
        any |= (int)cy[l];
    if (any)
        for (l = 0; l < NL; l++)
        {
            int64_t br = 0;
            if (!cy[l])
                continue;
            for (j = 0; j < S; j++)
            {
                int64_t t = (int64_t)y[j * NL + l] - (int64_t)n[j * NL + l] + br;
                br = t >> 52;
                y[j * NL + l] = (uint64_t)t & MASK52;
            }
        }
}

static inline void vr_absdiff(uint64_t *d, const uint64_t *x, const uint64_t *y, int S)
{
    int j, l;
    for (l = 0; l < NL; l++)
    {
        int64_t br = 0;
        for (j = 0; j < S; j++)
        {
            int64_t t = (int64_t)x[j * NL + l] - (int64_t)y[j * NL + l] + br;
            br = t >> 52;
            d[j * NL + l] = (uint64_t)t & MASK52;
        }
        if (br)
        {
            br = 0;
            for (j = 0; j < S; j++)
            {
                int64_t t = (int64_t)y[j * NL + l] - (int64_t)x[j * NL + l] + br;
                br = t >> 52;
                d[j * NL + l] = (uint64_t)t & MASK52;
            }
        }
    }
}

#endif

// y <- y^2 + c in all lanes
static inline void vr_step(vr_state_t *st, vec_bignum_t *y)
{
    st->sqr(y, y, &st->vn, &st->vs, &st->md);
    vr_addmod(y->data, st->vc.data, st->vn.data, st->S);
}

void vecrho_result_init(vecrho_result_t *res)
{
    int i;
    memset(res, 0, sizeof(*res));
    for (i = 0; i < VECRHO_MAXFACT; i++)
        mpz_init(res->factor[i]);
}

void vecrho_result_clear(vecrho_result_t *res)
{
    int i;
    for (i = 0; i < VECRHO_MAXFACT; i++)
        mpz_clear(res->factor[i]);
}

static void vr_push(vecrho_result_t *res, const mpz_t f, int lane)
{
    if (res->nfactors < VECRHO_MAXFACT)
    {
        mpz_set(res->factor[res->nfactors], f);
        res->lane[res->nfactors] = lane;
        res->nfactors++;
    }
}

// mbrent's backtrack for one lane, in plain residues: ys -> ys^2 + c until
// gcd(ys - x, n) != 1 (at most `lim` steps: the block that produced g)
static void vr_backtrack(vr_state_t *st, int lane, uint32_t c, uint32_t lim, mpz_t g)
{
    mpz_t ys, x, t;
    uint32_t i;
    mpz_inits(ys, x, t, NULL);
    vr_unpack(st, ys, st->vys.data, lane);
    vr_unpack(st, x, st->vx.data, lane);
    mpz_mul(ys, ys, st->Rinv);
    mpz_mod(ys, ys, st->n);
    mpz_mul(x, x, st->Rinv);
    mpz_mod(x, x, st->n);
    mpz_set(g, st->n);
    for (i = 0; i <= lim; i++)
    {
        mpz_mul(t, ys, ys);
        mpz_add_ui(t, t, c);
        mpz_mod(ys, t, st->n);
        mpz_sub(t, ys, x);
        mpz_gcd(g, t, st->n);
        if (mpz_cmp_ui(g, 1) != 0)
            break;
    }
    if (mpz_cmp_ui(g, 1) == 0)
        mpz_set(g, st->n);
    mpz_clears(ys, x, t, NULL);
}

// gcd point.  Returns 1 to stop (n fully factored / prp / no live lanes).
static int vr_check(vr_state_t *st, mpz_t n, const uint32_t *c,
    uint32_t lim, int *alive, vecrho_result_t *res)
{
    mpz_t ql[NL], Q, g, one;
    int l, changed = 0, stop = 0;
    int cand[NL];

    if (*alive == 0)
        return 1;

    mpz_init(Q);
    mpz_init(g);
    mpz_init_set_ui(one, 1);
    for (l = 0; l < NL; l++)
        mpz_init(ql[l]);

    mpz_set_ui(Q, 1);
    for (l = 0; l < NL; l++)
    {
        if (!(*alive & (1 << l)))
            continue;
        vr_unpack(st, ql[l], st->vq.data, l);
        mpz_mul(Q, Q, ql[l]);
        mpz_mod(Q, Q, n);
    }
    mpz_gcd(g, Q, n);

    if (mpz_cmp_ui(g, 1) != 0)
    {
        for (l = 0; l < NL; l++)
        {
            cand[l] = 0;
            if (!(*alive & (1 << l)))
                continue;
            mpz_gcd(ql[l], ql[l], n);
            if (mpz_cmp_ui(ql[l], 1) == 0)
                continue;
            if (mpz_cmp(ql[l], n) == 0)
                vr_backtrack(st, l, c[l], lim, ql[l]);
            vr_pack(st, st->vq.data, l, one);
            if (mpz_cmp(ql[l], n) == 0)
            {
                *alive &= ~(1 << l);
                res->dead_lanes++;
                continue;
            }
            cand[l] = 1;
        }

        // divide out what was found (lanes may find the same factor, or
        // factors whose product is all of n)
        for (l = 0; l < NL; l++)
        {
            if (!cand[l] || mpz_cmp_ui(n, 1) == 0)
                continue;
            mpz_gcd(g, ql[l], n);
            if (mpz_cmp_ui(g, 1) == 0)
                continue;
            vr_push(res, g, l);
            mpz_divexact(n, n, g);
            changed = 1;
        }
    }

    if (changed)
    {
        if (mpz_cmp_ui(n, 1) == 0 || mpz_probab_prime_p(n, 20))
            stop = 1;
        else
        {
            // carry x and y over: v' = v * R_old^-1 * R_new mod n_new
            mpz_t xs[NL], yss[NL], Rinv_old;
            mpz_init_set(Rinv_old, st->Rinv);
            for (l = 0; l < NL; l++)
            {
                mpz_init(xs[l]);
                mpz_init(yss[l]);
                vr_unpack(st, xs[l], st->vx.data, l);
                vr_unpack(st, yss[l], st->vy.data, l);
            }
            vr_free_vectors(st);
            vr_setup(st, n, c);
            for (l = 0; l < NL; l++)
            {
                mpz_mul(xs[l], xs[l], Rinv_old);
                mpz_mul(xs[l], xs[l], st->R);
                mpz_mod(xs[l], xs[l], n);
                vr_pack(st, st->vx.data, l, xs[l]);
                mpz_mul(yss[l], yss[l], Rinv_old);
                mpz_mul(yss[l], yss[l], st->R);
                mpz_mod(yss[l], yss[l], n);
                vr_pack(st, st->vy.data, l, yss[l]);
                vr_pack(st, st->vq.data, l, one);
                mpz_clear(xs[l]);
                mpz_clear(yss[l]);
            }
            mpz_clear(Rinv_old);
        }
    }

    for (l = 0; l < NL; l++)
        mpz_clear(ql[l]);
    mpz_clear(Q);
    mpz_clear(g);
    mpz_clear(one);
    if (*alive == 0)
        stop = 1;
    return stop;
}

int vecrho_brent(mpz_t n, const uint32_t c[VECRHO_LANES], uint32_t imax,
    int maxfactors, vecrho_result_t *res)
{
    vr_state_t st;
    uint32_t i, k, r, m, it, lim;
    int alive = (1 << NL) - 1, l;
    mpz_t one;

    res->nfactors = 0;
    res->gcds = 0;
    res->steps = 0;
    res->dead_lanes = 0;
    if (mpz_cmp_ui(n, 3) < 0 || mpz_even_p(n))
        return 0;

    memset(&st, 0, sizeof(st));
    mpz_init(st.n);
    mpz_init(st.R);
    mpz_init(st.Rinv);
    mpz_init_set_ui(one, 1);
    if (!vr_setup(&st, n, c))
    {
        mpz_clears(st.n, st.R, st.Rinv, one, NULL);
        vr_free_vectors(&st);
        return 0;
    }

    // y = 0, q = 1 (q only feeds gcds, so it need not be in Montgomery form)
    for (l = 0; l < NL; l++)
        vr_pack(&st, st.vq.data, l, one);

    r = 1;
    m = 256;
    it = 0;
    for (;;)
    {
        memcpy(st.vx.data, st.vy.data, (size_t)st.S * NL * 8);
        for (i = 0; i <= r; i++)
            vr_step(&st, &st.vy);
        res->steps += r + 1;

        k = 0;
        do
        {
            memcpy(st.vys.data, st.vy.data, (size_t)st.S * NL * 8);
            lim = (m < r - k) ? m : r - k;
            for (i = 1; i <= lim; i++)
            {
                vr_step(&st, &st.vy);
                vr_absdiff(st.vd.data, st.vx.data, st.vy.data, st.S);
                st.mul(&st.vq, &st.vd, &st.vq, &st.vn, &st.vs, &st.md);
            }
            res->steps += lim;
            k += m;
            it++;
            if (it > imax)
                goto done;
            res->gcds = it;
            if (vr_check(&st, n, c, lim, &alive, res))
                goto done;
            if (maxfactors > 0 && res->nfactors >= maxfactors)
                goto done;
        } while (k < r);
        r *= 2;
    }

done:
    vr_free_vectors(&st);
    mpz_clears(st.n, st.R, st.Rinv, one, NULL);
    return res->nfactors;
}

#else

void vecrho_result_init(vecrho_result_t *res) { memset(res, 0, sizeof(*res)); }
void vecrho_result_clear(vecrho_result_t *res) { (void)res; }
int vecrho_brent(mpz_t n, const uint32_t c[VECRHO_LANES], uint32_t imax,
    int maxfactors, vecrho_result_t *res)
{
    (void)n; (void)c; (void)imax; (void)maxfactors; (void)res;
    return -1;
}

#endif
