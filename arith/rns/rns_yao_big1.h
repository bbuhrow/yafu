// ---------------------------------------------------------------------------
// One-number Yao kernel for large s (s > RNSY_MAXS_UNROLL).
//
// rns_yao_avx512.c's vmulmod_s puts the eight channels of a base in the eight
// lanes and is fully unrolled per s, which caps it at s = 10, about 4150 bits.
// rns_yaob_kern.c reaches s = 128 with loop forms and karatsuba channel
// products, but its lanes are eight independent numbers, so one modulus pays
// eight times for one useful squaring.
//
// This is the missing combination: the batch kernel's karatsuba core driven in
// the one-number layout.  The column arithmetic in rns_yao_cols.h never reads a
// per-channel constant, so it transfers unchanged; what differs is that the
// channel loop disappears (all eight channels ride the lanes at once), the
// constants are vectors over channels instead of broadcasts, and the two base
// extensions are cross-lane reductions rather than loops over channels.
//
// Structure follows bmulmod_big phase for phase:
//   1  base B: fold(fold(x y) f1)                 -> xi
//   2  E1: Q = fold(sum_i xi_i Bt_ij)             (cross-lane, vext)
//   3  base C: fold(fold(x' y') g1 + Q g2)        -> xi'
//   4  alpha from the redundant channel
//   5  E2: U = fold(K - sum_j xi'_j Ct_ji + alpha |-M_C|_b)
// Phases 2, 4 and 5 are vmulmod_s's own code, which was already written as
// loops in s and needed nothing; phases 1 and 3 are where karatsuba lands.
//
// The quadratic constant tables (vF1 / vG1 / vG2, s*s vectors each) are not
// built at this size -- 100 digits would want 640 KB a base.  The plain-digit
// forms vf1 / vg1 / vg2 are laid out digit-major over channels, which is
// exactly the operand shape kprod wants, so the constant multiplies are
// ordinary karatsuba products.
// ---------------------------------------------------------------------------

#ifndef RNS_YAO_BIG1_H
#define RNS_YAO_BIG1_H

static void vmulmod_big(rnsy_ctx_t *ctx, uint64_t *z, uint64_t *x, uint64_t *y,
    const int SQR)
{
    rnsy_fixed_t *fx = ctx->fx;
    const int S = fx->s;
    const size_t chw = (size_t)S * NCH;
    uint64_t *xi = ctx->vscratch, *xr = ctx->vscratch + chw;
    rns_vi db = LD(ctx->vdb), dc = LD(ctx->vdc);
    rns_vi *a = (rns_vi *)(void *)ctx->vbig;
    rns_vi *b = a + S, *t = b + S, *q = t + S, *acc = q + S;
    rns_vi *yv = acc + (2 * S + 4), *r2 = yv + (S + 2);
    rns_vi *kscr = r2 + (2 * S + 4);
    uint64_t rx = x[2 * NCH * S], ry = y[2 * NCH * S], ur, sr, alpha;
    int k;

    // 1: B, xi = fold(fold(x y) f1)
    vload(a, x, S);
    if (!SQR)
        vload(b, y, S);
    kprod(acc, a, SQR ? a : b, S, SQR, kscr);
    big_fold_prod(t, acc, db, S, yv);
    kprod(acc, t, (const rns_vi *)(const void *)ctx->vf1, S, 0, kscr);
    big_fold_prod(t, acc, db, S, yv);
    vstore(xi, t, S);

    // redundant channel: U_r = T_r M_B^{-1} + sum_i lo52(xi_i) BrN_i
    ur = rx * ry * fx->MBinv_r +
        (uint64_t)_mm512_reduce_add_epi64(LO52(ZERO, t[0], LD(ctx->vBrN)));
    ur &= RNS_MASK52;

    // 2: first extension Q_j = fold(sum_i xi_i Bt_ij)
    vext(acc, xi, ctx->vbt, S);
    vnorm(acc, S + 1);
    vfold_top(acc, acc[S], dc, S);
    for (k = 0; k < S; k++)
        q[k] = acc[k];

    // 3: C, xi' = fold(fold(x' y') g1 + Q g2).  Two full products summed
    // digit-wise (each digit < 2^53), then one fold, as bmulmod_big does.
    vload(a, x + chw, S);
    if (!SQR)
        vload(b, y + chw, S);
    kprod(acc, a, SQR ? a : b, S, SQR, kscr);
    big_fold_prod(t, acc, dc, S, yv);
    kprod(acc, t, (const rns_vi *)(const void *)ctx->vg1, S, 0, kscr);
    kprod(r2, q, (const rns_vi *)(const void *)ctx->vg2, S, 0, kscr);
    for (k = 0; k < 2 * S; k++)
        acc[k] = V_ADD(acc[k], r2[k]);
    big_fold_prod(t, acc, dc, S, yv);
    vstore(xr, t, S);

    // 4: alpha' = (sum_j lo52(xi'_j) |C_j|_r - U_r) M_C^{-1}  (mod 2^52)
    sr = (uint64_t)_mm512_reduce_add_epi64(LO52(ZERO, t[0], LD(ctx->vCr)));
    alpha = ((sr - ur) * fx->MCinv_r) & RNS_MASK52;
    vstore(z + chw, t, S);

    // 5: U = fold(K - sum_j xi'_j Ct_ji + alpha' |-M_C|_b)
    vext(acc, xr, ctx->vct, S);
    vnorm(acc, S + 1);
    {
        rns_vi borrow = ZERO, va = BC(alpha);
        for (k = 0; k <= S; k++)
        {
            rns_vi v = _mm512_add_epi64(
                _mm512_sub_epi64(LD(ctx->vK + k * NCH), acc[k]), borrow);
            acc[k] = _mm512_and_si512(v, M52);
            borrow = _mm512_srai_epi64(v, 52);
        }
        for (k = 0; k < S; k++)
        {
            rns_vi m = LD(ctx->vnegMC + k * NCH);
            acc[k] = LO52(acc[k], va, m);
            acc[k + 1] = HI52(acc[k + 1], va, m);
        }
    }
    vnorm(acc, S + 1);
    vfold_top(acc, acc[S], db, S);
    vstore(z, acc, S);
    z[2 * NCH * S] = ur;
}

// add / subtract, loop form (vaddsub_s is unrolled per s); the digit chain is
// vaddsub_s's, only with v on the heap instead of a MAXS-sized stack array
static void vaddsub_big(rnsy_ctx_t *ctx, uint64_t *z, uint64_t *x, uint64_t *y,
    const int SUB)
{
    const int S = ctx->fx->s;
    rns_vi *v = (rns_vi *)(void *)ctx->vbig;
    int base, k;

    for (base = 0; base < 2; base++)
    {
        rns_vi c = ZERO;
        rns_vi d = LD(base ? ctx->vdc : ctx->vdb);
        const uint64_t *E = base ? ctx->vEc : ctx->vEb;
        const uint64_t *xp = x + (size_t)base * (size_t)S * NCH;
        const uint64_t *yp = y + (size_t)base * (size_t)S * NCH;

        if (SUB)
        {
            // x + (subconst + 2m) - y, signed digit chain, top digit <= 3
            for (k = 0; k <= S; k++)
            {
                rns_vi e = _mm512_add_epi64(LD(E + k * NCH), c);
                if (k < S)
                    e = _mm512_sub_epi64(
                        _mm512_add_epi64(e, LD(xp + k * NCH)), LD(yp + k * NCH));
                v[k] = _mm512_and_si512(e, M52);
                c = _mm512_srai_epi64(e, 52);
            }
        }
        else
        {
            for (k = 0; k < S; k++)
                v[k] = _mm512_add_epi64(LD(xp + k * NCH), LD(yp + k * NCH));
            v[S] = vnorm(v, S);
        }
        vfold_top(v, v[S], d, S);
        vstore(z + (size_t)base * (size_t)S * NCH, v, S);
    }
    if (SUB)
        z[2 * NCH * S] = (x[2 * NCH * S] + ctx->subconst[2 * NCH * S]
            - y[2 * NCH * S]) & RNS_MASK52;
    else
        z[2 * NCH * S] = (x[2 * NCH * S] + y[2 * NCH * S]) & RNS_MASK52;
}

#endif
