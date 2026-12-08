/*
 * Host-side (GMP) pieces of the GPU Edwards ECM stage 1.  See grns_edw.h.
 */

#include "grns_edw.h"
#include <stdlib.h>
#include <string.h>

static void *xmalloc(size_t sz)
{
    void *p = malloc(sz ? sz : 1);
    if (p == NULL)
    {
        fprintf(stderr, "grns_edw: out of memory\n");
        exit(1);
    }
    return p;
}

// r = a^-1 mod n; on failure g = gcd(a, n) and 0 is returned
static int edw_inv(mpz_t r, mpz_t a, mpz_t n, mpz_t g)
{
    mpz_mod(g, a, n);
    if (mpz_invert(r, g, n))
        return 1;
    mpz_gcd(g, g, n);
    return 0;
}

// (x1, y1) = 2 (x1, y1) (dbl) or (x1, y1) + (x2, y2) on
// E': y^2 = x^3 - x^2 - 9x + 9, affine mod n (avxecm.c edw_wstep)
static int edw_wstep(mpz_t x1, mpz_t y1, mpz_t x2, mpz_t y2, int dbl,
    mpz_t n, mpz_t g, mpz_t t1, mpz_t t2, mpz_t lam)
{
    if (dbl)
    {
        // lambda = (3x^2 - 2x - 9) / 2y
        mpz_mul(t1, x1, x1);
        mpz_mul_ui(t1, t1, 3);
        mpz_submul_ui(t1, x1, 2);
        mpz_sub_ui(t1, t1, 9);
        mpz_mul_2exp(t2, y1, 1);
        x2 = x1;
    }
    else
    {
        mpz_sub(t1, y2, y1);
        mpz_sub(t2, x2, x1);
    }
    if (!edw_inv(lam, t2, n, g))
        return 0;
    mpz_mul(lam, lam, t1);
    mpz_mod(lam, lam, n);
    // x3 = lambda^2 + 1 - x1 - x2, y3 = lambda (x1 - x3) - y1
    mpz_mul(t1, lam, lam);
    mpz_add_ui(t1, t1, 1);
    mpz_sub(t1, t1, x1);
    mpz_sub(t1, t1, x2);
    mpz_mod(t1, t1, n);
    mpz_sub(t2, x1, t1);
    mpz_mul(t2, t2, lam);
    mpz_sub(t2, t2, y1);
    mpz_mod(y1, t2, n);
    mpz_set(x1, t1);
    return 1;
}

int grns_edw_family4(mpz_t ex, mpz_t ey, mpz_t d, mpz_t a24, uint64_t m, mpz_t n, mpz_t g)
{
    mpz_t x, y, qx, qy, t, e, t1, t2, t3;
    int bit, k, ok = 0;

    mpz_inits(x, y, qx, qy, t, e, t1, t2, t3, NULL);
    mpz_set_ui(g, 1);

    // [m]Q on E', Q = (5, 8), left to right
    mpz_set_ui(qx, 5);
    mpz_set_ui(qy, 8);
    mpz_set(x, qx);
    mpz_set(y, qy);
    for (bit = 63; (bit > 0) && (((m >> bit) & 1) == 0); bit--);
    for (bit--; bit >= 0; bit--)
    {
        if (!edw_wstep(x, y, x, y, 1, n, g, t1, t2, t3))
            goto done;
        if ((m >> bit) & 1)
        {
            if (!edw_wstep(x, y, qx, qy, 0, n, g, t1, t2, t3))
                goto done;
        }
    }

    // t = (4x + 4)/(y - 4)
    mpz_sub_ui(t1, y, 4);
    if (!edw_inv(t2, t1, n, g))
        goto done;
    mpz_mul_ui(t, x, 4);
    mpz_add_ui(t, t, 4);
    mpz_mul(t, t, t2);
    mpz_mod(t, t, n);

    // e = (t^2 + 4t)/(t^2 - 4)
    mpz_mul(t3, t, t);
    mpz_mod(t3, t3, n);
    mpz_sub_ui(t1, t3, 4);
    if (!edw_inv(t2, t1, n, g))
        goto done;
    mpz_mul_ui(e, t, 4);
    mpz_add(e, e, t3);
    mpz_mul(e, e, t2);
    mpz_mod(e, e, n);

    // y1 = (t^6 + 6t^5 + 10t^4 - 16t^3 - 48t^2 - 32t - 32)
    //    / (t^6 + 6t^5 + 10t^4 + 16t^3 + 48t^2 + 64t)
    {
        static const long cn[7] = { 1, 6, 10, -16, -48, -32, -32 };
        static const long cd[7] = { 1, 6, 10, 16, 48, 64, 0 };
        mpz_set_si(t1, cn[0]);
        mpz_set_si(t2, cd[0]);
        for (k = 1; k < 7; k++)
        {
            mpz_mul(t1, t1, t);
            mpz_mul(t2, t2, t);
            if (cn[k] >= 0) mpz_add_ui(t1, t1, (unsigned long)cn[k]);
            else mpz_sub_ui(t1, t1, (unsigned long)(-cn[k]));
            mpz_add_ui(t2, t2, (unsigned long)cd[k]);
            mpz_mod(t1, t1, n);
            mpz_mod(t2, t2, n);
        }
        if (!edw_inv(t3, t2, n, g))
            goto done;
        mpz_mul(ey, t1, t3);
        mpz_mod(ey, ey, n);
    }

    // x1 = (2t^3 + 2t^2 - 8t - 8)/(t^4 + 6t^3 + 12t^2 + 16t)
    {
        static const long xn[4] = { 2, 2, -8, -8 };
        static const long xd[5] = { 1, 6, 12, 16, 0 };
        mpz_set_si(t1, xn[0]);
        for (k = 1; k < 4; k++)
        {
            mpz_mul(t1, t1, t);
            if (xn[k] >= 0) mpz_add_ui(t1, t1, (unsigned long)xn[k]);
            else mpz_sub_ui(t1, t1, (unsigned long)(-xn[k]));
            mpz_mod(t1, t1, n);
        }
        mpz_set_si(t2, xd[0]);
        for (k = 1; k < 5; k++)
        {
            mpz_mul(t2, t2, t);
            mpz_add_ui(t2, t2, (unsigned long)xd[k]);
            mpz_mod(t2, t2, n);
        }
        if (!edw_inv(t3, t2, n, g))
            goto done;
        mpz_mul(ex, t1, t3);
        mpz_mod(ex, ex, n);
    }

    // d = -e^4;  (A + 2)/4 = 1/(1 - e^4) = 1/(1 + d)
    mpz_powm_ui(t1, e, 4, n);
    mpz_neg(d, t1);
    mpz_mod(d, d, n);
    mpz_ui_sub(t1, 1, t1);
    if (!edw_inv(a24, t1, n, g))
        goto done;

    // the Montgomery image needs 1 - y1 invertible too (u = (1+y1)/(1-y1))
    mpz_ui_sub(t1, 1, ey);
    if (!edw_inv(t2, t1, n, g))
        goto done;
    ok = 1;

done:
    mpz_clears(x, y, qx, qy, t, e, t1, t2, t3, NULL);
    return ok;
}

uint64_t grns_edw_curve(mpz_t X, mpz_t Y, mpz_t Z, mpz_t T, mpz_t d2, mpz_t a24,
    uint64_t m, mpz_t n, int *factor, mpz_t fg)
{
    mpz_t d, g;
    mpz_init(d);
    mpz_init(g);
    *factor = 0;
    for (;; m++)
    {
        if (grns_edw_family4(X, Y, d, a24, m, n, g))
        {
            mpz_set_ui(Z, 1);
            mpz_mul_2exp(d2, d, 1);
            mpz_mod(d2, d2, n);
            break;
        }
        if (mpz_cmp_ui(g, 1) > 0 && mpz_cmp(g, n) < 0)
        {
            mpz_set(X, g);
            mpz_add_ui(Y, g, 1);
            mpz_set_ui(Z, 1);
            mpz_set_ui(d2, 0);
            mpz_set_ui(a24, 1);
            mpz_set(fg, g);
            *factor = 1;
            break;
        }
    }
    mpz_mul(T, X, Y);
    mpz_mod(T, T, n);
    mpz_clear(d);
    mpz_clear(g);
    return m;
}

int grns_edw_chunks(mpz_t **chunks, uint64_t b1, int chunkbits)
{
    uint8_t *comp;
    uint64_t q, i, j;
    int n = 0, cap = 16;
    mpz_t k;
    mpz_t *out = (mpz_t *)xmalloc((size_t)cap * sizeof(mpz_t));

    // primes < b1
    comp = (uint8_t *)xmalloc((size_t)b1 + 1);
    memset(comp, 0, (size_t)b1 + 1);
    for (i = 2; i * i < b1; i++)
        if (!comp[i])
            for (j = i * i; j < b1; j += i)
                comp[j] = 1;

    mpz_init_set_ui(k, 1);
#define FLUSH() do {                                                        \
        if (n == cap)                                                       \
        {                                                                   \
            cap *= 2;                                                       \
            out = (mpz_t *)realloc(out, (size_t)cap * sizeof(mpz_t));       \
            if (out == NULL) { fprintf(stderr, "grns_edw: oom\n"); exit(1); } \
        }                                                                   \
        mpz_init_set(out[n++], k);                                          \
        mpz_set_ui(k, 1);                                                   \
    } while (0)

    // 2^e < b1
    for (q = 2; q < b1; q *= 2)
        mpz_mul_2exp(k, k, 1);
    for (q = 3; q < b1; q += 2)
    {
        uint64_t c = 1;
        if (comp[q])
            continue;
        do {
            mpz_mul_ui(k, k, (unsigned long)q);
            c *= q;
        } while (c * q < b1);
        if ((int)mpz_sizeinbase(k, 2) >= chunkbits - 64)
            FLUSH();
    }
    if (mpz_cmp_ui(k, 1) > 0)
        FLUSH();
#undef FLUSH
    mpz_clear(k);
    free(comp);
    *chunks = out;
    return n;
}

void grns_edw_chunks_free(mpz_t *chunks, int nchunks)
{
    int i;
    for (i = 0; i < nchunks; i++)
        mpz_clear(chunks[i]);
    free(chunks);
}

int grns_edw_wnaf(int16_t *dig, int len, mpz_t k, int w)
{
    int bits = (int)mpz_sizeinbase(k, 2);
    int bit = 0, carry = 0, top = 0, n = bits + 1;

    if (n > len)
    {
        fprintf(stderr, "grns_edw: scalar chunk too long (%d bits)\n", bits);
        exit(1);
    }
    memset(dig, 0, (size_t)n * sizeof(int16_t));
    while (bit < n)
    {
        int now, word, j;
        if ((int)mpz_tstbit(k, (mp_bitcnt_t)bit) == carry)
        {
            bit++;
            continue;
        }
        now = w;
        if (now > n - bit)
            now = n - bit;
        for (word = 0, j = now - 1; j >= 0; j--)
            word = (word << 1) | (int)mpz_tstbit(k, (mp_bitcnt_t)(bit + j));
        word += carry;
        carry = (word >> (w - 1)) & 1;
        word -= carry << w;
        dig[bit] = (int16_t)word;
        top = bit;
        bit += now;
    }
    return top;
}

int grns_edw_choose_w(mpz_t k, int wmax)
{
    double bits = (double)mpz_sizeinbase(k, 2), best = 1e300;
    int v, w = GRNS_EDW_W_MIN;
    for (v = GRNS_EDW_W_MIN; v <= wmax; v++)
    {
        double c = bits / (v + 1) + GRNS_EDW_TAB_COST * (double)(1 << (v - 2));
        if (c < best)
        {
            best = c;
            w = v;
        }
    }
    return w;
}

// (x1, y1) += (x2, y2), unified affine addition on -x^2 + y^2 = 1 + d x^2 y^2:
//   x3 = (x1 y2 + y1 x2) / (1 + d x1 x2 y1 y2)
//   y3 = (y1 y2 + x1 x2) / (1 - d x1 x2 y1 y2)
static int aff_add(mpz_t x1, mpz_t y1, mpz_t x2, mpz_t y2, mpz_t d, mpz_t n, mpz_t g,
    mpz_t t, mpz_t u, mpz_t v, mpz_t w)
{
    mpz_mul(t, x1, x2);
    mpz_mod(t, t, n);
    mpz_mul(u, y1, y2);
    mpz_mod(u, u, n);
    mpz_mul(v, t, u);
    mpz_mul(v, v, d);
    mpz_mod(v, v, n);                       // d x1 x2 y1 y2
    mpz_add(u, u, t);                       // y1 y2 + x1 x2
    mpz_mul(t, x1, y2);
    mpz_addmul(t, y1, x2);                  // x1 y2 + y1 x2
    mpz_add_ui(w, v, 1);
    if (!edw_inv(w, w, n, g))
        return 0;
    mpz_mul(x1, t, w);
    mpz_mod(x1, x1, n);
    mpz_ui_sub(w, 1, v);
    if (!edw_inv(w, w, n, g))
        return 0;
    mpz_mul(y1, u, w);
    mpz_mod(y1, y1, n);
    return 1;
}

int grns_edw_oracle(mpz_t xo, mpz_t yo, mpz_t x, mpz_t y, mpz_t d, mpz_t k, mpz_t n, mpz_t g)
{
    mpz_t px, py, cx, cy, t, u, v, w;
    long b;
    int ok = 1;

    mpz_inits(px, py, cx, cy, t, u, v, w, NULL);
    mpz_set(px, x);
    mpz_set(py, y);
    mpz_set(xo, x);
    mpz_set(yo, y);
    for (b = (long)mpz_sizeinbase(k, 2) - 2; b >= 0 && ok; b--)
    {
        // doubling = the unified addition of the point to itself
        mpz_set(cx, xo);
        mpz_set(cy, yo);
        ok = aff_add(xo, yo, cx, cy, d, n, g, t, u, v, w);
        if (ok && mpz_tstbit(k, (mp_bitcnt_t)b))
            ok = aff_add(xo, yo, px, py, d, n, g, t, u, v, w);
    }
    mpz_clears(px, py, cx, cy, t, u, v, w, NULL);
    return ok;
}

int grns_edw_affine_table(mpz_t *xs, mpz_t *ys, int ntab, mpz_t x, mpz_t y, mpz_t d, mpz_t n,
    mpz_t g)
{
    mpz_t x2, y2, cx, cy, t, u, v, w;
    int ok = 1, j;

    mpz_inits(x2, y2, cx, cy, t, u, v, w, NULL);
    mpz_set(xs[0], x);
    mpz_set(ys[0], y);
    mpz_set(x2, x);
    mpz_set(y2, y);
    mpz_set(cx, x);
    mpz_set(cy, y);
    if (ntab > 1)
    {
        ok = aff_add(x2, y2, cx, cy, d, n, g, t, u, v, w);     // 2 (x, y)
        for (j = 1; j < ntab && ok; j++)
        {
            mpz_set(xs[j], xs[j - 1]);
            mpz_set(ys[j], ys[j - 1]);
            ok = aff_add(xs[j], ys[j], x2, y2, d, n, g, t, u, v, w);
        }
    }
    mpz_clears(x2, y2, cx, cy, t, u, v, w, NULL);
    return ok;
}

void grns_edw_save_line(FILE *f, mpz_t a24, uint64_t b1, mpz_t n, mpz_t Y, mpz_t Z)
{
    mpz_t A, X, Zm;
    mpz_inits(A, X, Zm, NULL);
    mpz_mul_2exp(A, a24, 2);
    mpz_sub_ui(A, A, 2);
    mpz_mod(A, A, n);
    mpz_add(X, Z, Y);
    mpz_mod(X, X, n);
    mpz_sub(Zm, Z, Y);
    mpz_mod(Zm, Zm, n);
    gmp_fprintf(f, "METHOD=ECM; A=0x%Zx; B1=%llu; N=0x%Zx; X=0x%Zx; Z=0x%Zx; PROGRAM=grns_gpu;\n",
        A, (unsigned long long)b1, n, X, Zm);
    mpz_clears(A, X, Zm, NULL);
}
