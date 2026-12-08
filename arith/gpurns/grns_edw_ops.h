/*
 * Edwards-curve ECM stage-1 point arithmetic on the word-generic RNS engines
 * (SEng / YEng of grns_eng.h).  One curve per thread / lane.  Ports
 * factor/avx-ecm/avxecm_edwards.c (edw_dbl, edw_add, edw_cache, edw_mul_chunk)
 * operation for operation, so host (g++) and device (nvcc) results are
 * bit-identical.  No allocation, GMP, recursion or std:: in here.
 *
 * Bounds are in units of kN (k N is the RNS modulus multiple):
 *   mul output < 1;  mul inputs must be < GRNS_HEADROOM (8);
 *   sub(x, y) = x - y + 2kN needs y <= 2 (we only ever subtract mul outputs,
 *   < 1) and gives bound(x) + 2;  add gives bound(x) + bound(y).
 * Values entering a point (X, Y, Z, T, ONE, D2, to_monty images) are < 1.
 * The largest mul input anywhere below is F < 5 (edw_dbl).
 */

#ifndef GRNS_EDW_OPS_H
#define GRNS_EDW_OPS_H

#include <stdint.h>
#include <stddef.h>
#include "grns_eng.h"

// Storage view: word i of value idx is at v(idx)[i * st].
//   lane l of L lanes, nw words: b = buf + l, vs = nw * L, st = L
//   single number:               b = buf,     vs = nw,     st = 1
struct EdwView
{
    uint32_t *b;
    size_t vs;
    int st;
    GRNS_HD uint32_t *v(int idx) const { return b + (size_t)idx * vs; }
};

// value indices.  A point is 4 consecutive values (X Y Z T); a cached point is
// 4 consecutive values (Y-X, Y+X, 2d*T, 2Z).
enum
{
    EDW_R = 0,          // 0..3   running point
    EDW_P2 = 4,         // 4..7   2R during the table build
    EDW_C2 = 8,         // 8..11  cached 2R
    EDW_TMP = 12,       // 12..21 temporaries
    EDW_D2 = 22,        // 2d
    EDW_ONE = 23,       // 1 (Montgomery form)
    EDW_TAB = 24        // table entry j (point (2j+1)R) at EDW_TAB + 4j
};
#define EDW_NVAL(ntab) (24 + 4 * (ntab))

// offsets inside a point / cached point
enum { EDW_X = 0, EDW_Y = 1, EDW_Z = 2, EDW_T = 3 };
enum { EDW_YMX = 0, EDW_YPX = 1, EDW_T2D = 2, EDW_Z2 = 3 };

// out = 2 in (out may equal in).  Bases: out, in = value index of X.
// dbl-2008-hwcd with signs folded (see avxecm_edwards.c):
//   A=X^2 B=Y^2 C=2Z^2 H=A+B E=H-(X+Y)^2 G=A-B F=C+G
// bounds: X,Y,Z,A,B,S,zz < 1; C = 2; u = 2; H = 2; E = 2+2 = 4; G = 1+2 = 3;
// F = 2+3 = 5.  mul inputs max 5; subtrahends S, B are mul outputs.
template <class E>
GRNS_HD void edw_dbl(const E &e, const EdwView &V, int out, int in, int want_t)
{
    const int st = V.st;
    uint32_t *X = V.v(in + EDW_X), *Y = V.v(in + EDW_Y), *Z = V.v(in + EDW_Z);
    uint32_t *A = V.v(EDW_TMP + 0), *B = V.v(EDW_TMP + 1), *C = V.v(EDW_TMP + 2);
    uint32_t *S = V.v(EDW_TMP + 3), *Ev = V.v(EDW_TMP + 4), *F = V.v(EDW_TMP + 5);
    uint32_t *G = V.v(EDW_TMP + 6), *H = V.v(EDW_TMP + 7);
    uint32_t *u = V.v(EDW_TMP + 8), *zz = V.v(EDW_TMP + 9);

    e.mul(A, X, X, st);
    e.mul(B, Y, Y, st);
    e.mul(zz, Z, Z, st);
    e.add(C, zz, zz, st);
    e.add(u, X, Y, st);
    e.mul(S, u, u, st);
    e.add(H, A, B, st);
    e.sub(Ev, H, S, st);
    e.sub(G, A, B, st);
    e.add(F, C, G, st);
    e.mul(V.v(out + EDW_X), Ev, F, st);     // writes after all reads of in
    e.mul(V.v(out + EDW_Y), G, H, st);
    e.mul(V.v(out + EDW_Z), F, G, st);
    if (want_t)
        e.mul(V.v(out + EDW_T), Ev, H, st);
}

// out = in + s*Q, Q cached at value index cq (out may equal in).  add-2008-hwcd-3.
// bounds: in coords < 1 (mul outputs); u = Y-X = 1+2 = 3; v = 2; cached
// ymx < 3, ypx < 2, t2d < 1, z2 = 2.  A,B,C,D < 1;
// E = B-A < 3, H = A+B < 2; F,G = D -+ C < 3 / < 2 (swapped when neg).
// mul inputs max 3; subtrahends X, A, C are mul outputs.
template <class E>
GRNS_HD void edw_add_c(const E &e, const EdwView &V, int out, int in, int cq, int neg, int want_t)
{
    const int st = V.st;
    uint32_t *X = V.v(in + EDW_X), *Y = V.v(in + EDW_Y), *Z = V.v(in + EDW_Z), *T = V.v(in + EDW_T);
    uint32_t *A = V.v(EDW_TMP + 0), *B = V.v(EDW_TMP + 1), *C = V.v(EDW_TMP + 2);
    uint32_t *D = V.v(EDW_TMP + 3), *Ev = V.v(EDW_TMP + 4), *F = V.v(EDW_TMP + 5);
    uint32_t *G = V.v(EDW_TMP + 6), *H = V.v(EDW_TMP + 7);
    uint32_t *u = V.v(EDW_TMP + 8), *v = V.v(EDW_TMP + 9);
    uint32_t *ymx = V.v(cq + EDW_YMX), *ypx = V.v(cq + EDW_YPX);

    e.sub(u, Y, X, st);
    e.add(v, Y, X, st);
    e.mul(A, u, neg ? ypx : ymx, st);
    e.mul(B, v, neg ? ymx : ypx, st);
    e.mul(C, T, V.v(cq + EDW_T2D), st);
    e.mul(D, Z, V.v(cq + EDW_Z2), st);
    e.sub(Ev, B, A, st);
    e.add(H, B, A, st);
    if (neg)
    {
        e.add(F, D, C, st);
        e.sub(G, D, C, st);
    }
    else
    {
        e.sub(F, D, C, st);
        e.add(G, D, C, st);
    }
    e.mul(V.v(out + EDW_X), Ev, F, st);
    e.mul(V.v(out + EDW_Y), G, H, st);
    e.mul(V.v(out + EDW_Z), F, G, st);
    if (want_t)
        e.mul(V.v(out + EDW_T), Ev, H, st);
}

// Mixed addition: the cached point has Z = 1 (affine table, EDW_Z2 not stored), so D = Z1 * 2 is
// an addition instead of a product.  bounds: D = 2 (a sum of a mul output with itself, the
// minuend only); F, G = D -+ C < 4 / < 3 (swapped when neg); mul inputs max 4.
template <class E>
GRNS_HD void edw_add_aff(const E &e, const EdwView &V, int out, int in, int cq, int neg, int want_t)
{
    const int st = V.st;
    uint32_t *X = V.v(in + EDW_X), *Y = V.v(in + EDW_Y), *Z = V.v(in + EDW_Z), *T = V.v(in + EDW_T);
    uint32_t *A = V.v(EDW_TMP + 0), *B = V.v(EDW_TMP + 1), *C = V.v(EDW_TMP + 2);
    uint32_t *D = V.v(EDW_TMP + 3), *Ev = V.v(EDW_TMP + 4), *F = V.v(EDW_TMP + 5);
    uint32_t *G = V.v(EDW_TMP + 6), *H = V.v(EDW_TMP + 7);
    uint32_t *u = V.v(EDW_TMP + 8), *v = V.v(EDW_TMP + 9);
    uint32_t *ymx = V.v(cq + EDW_YMX), *ypx = V.v(cq + EDW_YPX);

    e.sub(u, Y, X, st);
    e.add(v, Y, X, st);
    e.mul(A, u, neg ? ypx : ymx, st);
    e.mul(B, v, neg ? ymx : ypx, st);
    e.mul(C, T, V.v(cq + EDW_T2D), st);
    e.add(D, Z, Z, st);
    e.sub(Ev, B, A, st);
    e.add(H, B, A, st);
    if (neg)
    {
        e.add(F, D, C, st);
        e.sub(G, D, C, st);
    }
    else
    {
        e.sub(F, D, C, st);
        e.add(G, D, C, st);
    }
    e.mul(V.v(out + EDW_X), Ev, F, st);
    e.mul(V.v(out + EDW_Y), G, H, st);
    e.mul(V.v(out + EDW_Z), F, G, st);
    if (want_t)
        e.mul(V.v(out + EDW_T), Ev, H, st);
}

// same, with the cached point given as a table entry j (point (2j+1)R)
template <class E>
GRNS_HD void edw_add(const E &e, const EdwView &V, int out, int in, int tabidx, int neg, int want_t,
    int mixed = 0)
{
    if (mixed)
        edw_add_aff(e, V, out, in, EDW_TAB + 4 * tabidx, neg, want_t);
    else
        edw_add_c(e, V, out, in, EDW_TAB + 4 * tabidx, neg, want_t);
}

// dst = cached form of src (needs T): (Y-X, Y+X, 2d T, 2Z).
// bounds: ymx < 3, ypx < 2, t2d < 1 (mul output), z2 < 2.
template <class E>
GRNS_HD void edw_cache(const E &e, const EdwView &V, int dst, int src)
{
    const int st = V.st;
    e.sub(V.v(dst + EDW_YMX), V.v(src + EDW_Y), V.v(src + EDW_X), st);
    e.add(V.v(dst + EDW_YPX), V.v(src + EDW_Y), V.v(src + EDW_X), st);
    e.mul(V.v(dst + EDW_T2D), V.v(src + EDW_T), V.v(EDW_D2), st);
    e.add(V.v(dst + EDW_Z2), V.v(src + EDW_Z), V.v(src + EDW_Z), st);
}

// point idx = (0 : 1 : 1 : 0).  Zero is made as mul(sub(1,1) = 2kN, 1), so
// X and T are genuine mul outputs (< 1, value 0 mod N) and stay valid
// subtrahends.  Y = Z = ONE: ONE is < 1 as well.
template <class E>
GRNS_HD void edw_identity(const E &e, const EdwView &V, int idx)
{
    const int st = V.st;
    uint32_t *one = V.v(EDW_ONE), *t = V.v(EDW_TMP);
    e.sub(t, one, one, st);                 // 2kN <= 2 (subtrahend ok), mul input < 8
    e.mul(V.v(idx + EDW_X), t, one, st);
    e.mul(V.v(idx + EDW_T), t, one, st);
    // Y, Z = ONE; the word count is not known here, so "copy" via a product
    e.mul(V.v(idx + EDW_Y), one, one, st);  // Montgomery: 1~ * 1~ = 1~ (< 1)
    e.mul(V.v(idx + EDW_Z), one, one, st);
}

// table of cached odd multiples R, 3R, ..., (2 ntab - 1)R at EDW_TAB + 4j,
// then R = identity.  R holds the input point with T on entry.
template <class E>
GRNS_HD void edw_table(const E &e, const EdwView &V, int ntab)
{
    edw_cache(e, V, EDW_TAB, EDW_R);
    edw_dbl(e, V, EDW_P2, EDW_R, 1);
    edw_cache(e, V, EDW_C2, EDW_P2);
    for (int i = 1; i < ntab; i++)
    {
        edw_add_c(e, V, EDW_R, EDW_R, EDW_C2, 0, 1);
        edw_cache(e, V, EDW_TAB + 4 * i, EDW_R);
    }
    edw_identity(e, V, EDW_R);
}

// digit loop of edw_mul_chunk for i = hi down to lo (dig = wNAF digits, top =
// index of the top digit; doubles only when i < top, so the chain may be split
// over several calls).  A digit v adds table entry |v|>>1, negated if v < 0.
// T is computed only when the next operation is an addition (or at i == 0).
template <class E>
GRNS_HD void edw_chain(const E &e, const EdwView &V, const int16_t *dig, int hi, int lo, int top,
    int mixed = 0)
{
    for (int i = hi; i >= lo; i--)
    {
        int v = dig[i];
        if (i < top)
            edw_dbl(e, V, EDW_R, EDW_R, (v != 0) || (i == 0));
        if (v != 0)
            edw_add(e, V, EDW_R, EDW_R, (v < 0 ? -v : v) >> 1, v < 0, i == 0, mixed);
    }
}

#endif
