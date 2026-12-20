// Lane-agnostic column arithmetic for the large-s Yao kernels.
//
// Everything here works a digit position at a time and never reads a
// per-channel constant, so it does not care what a vector lane holds: the
// batch kernel's lanes are eight independent numbers, the one-number kernel's
// are the eight channels of one number, and the same code serves both.
// Included by rns_yaob_kern.h (batch) and rns_yao_big1.h (one number).

#ifndef RNS_YAO_COLS_H
#define RNS_YAO_COLS_H

#if RNS_VEC_FP
typedef rns_vd big_op;
#define BOP(x)          rns_cvt52(x)
#define BMAC(l, h, x, y) RNS_FP_MAC(l, h, x, y)
#define BFIX(l, h, cnt) do { (l) = rns_fp_unbias((l), (cnt), 0); (h) = rns_fp_unbias((h), 0, (cnt)); } while (0)
#define BCK(c)          rns_bcd52(c)
#define BTAB(tab, idx)  V_BCD(((const double *)(tab))[idx])    // FP tables are doubles
#define BLDX(p)         V_LDD(p)                                // xi / zc double copies
#else
typedef rns_vi big_op;
#define BOP(x)          (x)
#define BMAC(l, h, x, y) do { (l) = LO52((l), (x), (y)); (h) = HI52((h), (x), (y)); } while (0)
#define BFIX(l, h, cnt) do { (void)(cnt); } while (0)
#define BCK(c)          BC(c)
#define BTAB(tab, idx)  BC((tab)[idx])
#define BLDX(p)         LD(p)
#endif

// acc[0..na+nb-1] += a * b as lo/hi column sums (operands converted)
static void big_mul_cols(rns_vi *acc, const big_op *a, int na, const big_op *b, int nb)
{
    int c;
    for (c = 0; c < na + nb - 1; c++)
    {
        int ilo = (c - (nb - 1) > 0) ? c - (nb - 1) : 0;
        int ihi = (c < na - 1) ? c : na - 1;
        rns_vi l0 = ZERO, h0 = ZERO, l1 = ZERO, h1 = ZERO;
        int i;
        for (i = ilo; i + 1 <= ihi; i += 2)
        {
            BMAC(l0, h0, a[i], b[c - i]);
            BMAC(l1, h1, a[i + 1], b[c - i - 1]);
        }
        if (i <= ihi)
            BMAC(l0, h0, a[i], b[c - i]);
        l0 = V_ADD(l0, l1);
        h0 = V_ADD(h0, h1);
        BFIX(l0, h0, ihi - ilo + 1);
        acc[c] = V_ADD(acc[c], l0);
        acc[c + 1] = V_ADD(acc[c + 1], h0);
    }
}

// acc[0..2n-1] += a^2: off-diagonal pairs doubled, plus the diagonal
static void big_sqr_cols(rns_vi *acc, const big_op *a, int n)
{
    int c;
    for (c = 0; c < 2 * n - 1; c++)
    {
        int ilo = (c - (n - 1) > 0) ? c - (n - 1) : 0;
        rns_vi l0 = ZERO, h0 = ZERO, l1 = ZERO, h1 = ZERO;
        int i, cnt = 0;
        for (i = ilo; 2 * (i + 1) < c; i += 2)
        {
            BMAC(l0, h0, a[i], a[c - i]);
            BMAC(l1, h1, a[i + 1], a[c - i - 1]);
            cnt += 2;
        }
        if (2 * i < c)
        {
            BMAC(l0, h0, a[i], a[c - i]);
            cnt++;
        }
        l0 = V_ADD(l0, l1);
        h0 = V_ADD(h0, h1);
        BFIX(l0, h0, cnt);
        l0 = V_ADD(l0, l0);
        h0 = V_ADD(h0, h0);
        if ((c & 1) == 0)
        {
            rns_vi l2 = ZERO, h2 = ZERO;
            BMAC(l2, h2, a[c / 2], a[c / 2]);
            BFIX(l2, h2, 1);
            l0 = V_ADD(l0, l2);
            h0 = V_ADD(h0, h2);
        }
        acc[c] = V_ADD(acc[c], l0);
        acc[c + 1] = V_ADD(acc[c + 1], h0);
    }
}

// r[0..2n] = a * b (a == b: square), normalized digits, r[2n] = 0;
// a, b normalized n-digit numbers; scr: scratch vectors (~10 n)
static void kprod(rns_vi *r, const rns_vi *a, const rns_vi *b, int n, int sqr, rns_vi *scr)
{
    int i;
    if (rnsyb_kara_min <= 0 || n < 2 * rnsyb_kara_min || n < 4)
    {
        big_op *ao = (big_op *)(void *)scr, *bo = ao + n;
        for (i = 0; i <= 2 * n; i++)
            r[i] = ZERO;
        for (i = 0; i < n; i++)
        {
            ao[i] = BOP(a[i]);
            if (!sqr)
                bo[i] = BOP(b[i]);
        }
        if (sqr)
            big_sqr_cols(r, ao, n);
        else
            big_mul_cols(r, ao, n, bo, n);
        r[2 * n] = vnorm(r, 2 * n);
        return;
    }
    {
        // a = a0 + a1 B^l: r = P0 + (P1 - P0 - P2) B^l + P2 B^2l,
        // P1 = (a0 + a1)(b0 + b1).  Subproducts are normalized, so the
        // middle term is an ordinary (nonnegative) multiprecision difference.
        const int l = (n + 1) / 2, h = n - l;
        rns_vi *sa = scr, *sb = sa + (l + 1), *p1 = sb + (l + 1);
        rns_vi *rest = p1 + (2 * l + 3);
        rns_vi c, bo;

        kprod(r, a, b, l, sqr, rest);                       // P0: r[0..2l]
        kprod(r + 2 * l, a + l, b + l, h, sqr, rest);       // P2: r[2l..2n]
        for (i = 0, c = ZERO; i < l; i++)
        {
            rns_vi v = V_ADD(a[i], c);
            if (i < h) v = V_ADD(v, a[l + i]);
            sa[i] = V_AND(v, M52);
            c = V_SRLI(v, 52);
        }
        sa[l] = c;
        if (!sqr)
        {
            for (i = 0, c = ZERO; i < l; i++)
            {
                rns_vi v = V_ADD(b[i], c);
                if (i < h) v = V_ADD(v, b[l + i]);
                sb[i] = V_AND(v, M52);
                c = V_SRLI(v, 52);
            }
            sb[l] = c;
        }
        kprod(p1, sa, sqr ? sa : sb, l + 1, sqr, rest);    // P1: p1[0..2l+2]
        // p1 -= P0 (r[0..2l-1]) and P2 (r[2l..2n-1]), signed borrow chain
        for (i = 0, bo = ZERO; i < 2 * l + 2; i++)
        {
            rns_vi v = V_ADD(p1[i], bo);
            if (i < 2 * l) v = V_SUB(v, r[i]);
            if (i < 2 * h) v = V_SUB(v, r[2 * l + i]);
            p1[i] = V_AND(v, M52);
            bo = V_SRAI52(v);
        }
        // r += mid * B^l (the sum is < B^(2n), so the carry dies out)
        for (i = 0, c = ZERO; l + i < 2 * n; i++)
        {
            rns_vi v = V_ADD(r[l + i], c);
            if (i < 2 * l + 2) v = V_ADD(v, p1[i]);
            r[l + i] = V_AND(v, M52);
            c = V_SRLI(v, 52);
        }
        r[2 * n] = ZERO;
    }
}

// columns acc[0..2S] (normalized digits) -> x < 2^w, the exact fold
static void big_fold_prod(rns_vi *x, rns_vi *acc, rns_vi d, int S, rns_vi *y)
{
    int t;
    acc[2 * S] = vnorm(acc, 2 * S);
    for (t = 0; t < S; t++)
        y[t] = acc[t];
    y[S] = ZERO;
    for (t = 0; t <= S; t++)
    {
        y[t] = LO52(y[t], acc[S + t], d);
        if (t < S)
            y[t + 1] = HI52(y[t + 1], acc[S + t], d);
    }
    vnorm(y, S + 1);
    for (t = 0; t < S; t++)
        x[t] = y[t];
    vfold_top(x, y[S], d, S);
}

#endif
