/*
 * GPU-oriented RNS Montgomery arithmetic: the word-level core.
 * See docs/gpu_ecm_rns_plan.md (Phase 1) and grns.h.
 *
 * Every function here uses only 32-bit words and 64-bit integer arithmetic
 * (no __int128, no GMP, no allocation), so the same code compiles as host C
 * (the reference, tested against GMP in grns_test.c) and as CUDA/HIP
 * device code (Phase 2: one curve per thread, "option A").
 *
 * Word width wb <= 32 bits (32 or 30 planned); a channel word is stored in a
 * uint32_t.  Residues are lazily reduced: any value < 2^w (w = wb for the
 * small regime, wb*s for Yao) congruent to the true residue.
 *
 * Exactness: every reduction is the iterated fold
 *     X -> (X mod 2^w) + floor(X / 2^w) * d     until X < 2^w
 * applied to the exact integer value, so a residue is a function of the
 * exact sums only.  Kernels may accumulate in any order or grouping and
 * still be bit-identical to this reference, provided they fold the same
 * integer the same way.
 *
 * Layout: a number is an array of 32-bit words; word idx of one number is at
 * v[idx * st], so st = 1 is a single number and st = L is lane-interleaved
 * (L numbers, idx-major, lane fastest: coalesced on a GPU).
 *   small: idx = ch for B channels 0..nB-1, nB + j for C channel j
 *          (pre-scaled by C_j^{-1}), nB + nC for r = X mod 2^wb.
 *   Yao:   idx = (base*n + ch)*s + t for word t of channel ch of base
 *          (0 = B, 1 = C pre-scaled), 2*n*s for r.
 */

#ifndef GRNS_CORE_H
#define GRNS_CORE_H

#include <stdint.h>

#if defined(__CUDACC__) || defined(__HIPCC__)
#define GRNS_FN static __host__ __device__ __forceinline__
#else
#define GRNS_FN static inline
#endif

// Size limits.  They size the per-thread scratch arrays (local memory on a
// GPU), so a device build may lower them (-DGRNS_Y_MAXS=24 etc.); the host
// setup refuses configurations beyond them.  Every file of one program must
// see the same values.
#ifndef GRNS_S_MAXK
#define GRNS_S_MAXK  512        // small regime: max channels per base
#endif
#ifndef GRNS_Y_MAXN
#define GRNS_Y_MAXN  16         // Yao: max channels per base
#endif
#ifndef GRNS_Y_MAXS
#define GRNS_Y_MAXS  64         // Yao: max words per channel
#endif
#ifndef GRNS_Y_MAXC
#define GRNS_Y_MAXC  4          // Yao: max words per extension constant
#endif
#define GRNS_MW      (2 * GRNS_Y_MAXS + 16)  // multi-word scratch

// ---------------------------------------------------------------------------
// device-visible parameter blocks (all tables are flat uint32_t arrays)
// ---------------------------------------------------------------------------

typedef struct
{
    int wb;                     // word bits
    uint32_t mask;              // 2^wb - 1
    int nB, nC;                 // channels per base
    const uint32_t *db, *dc;    // moduli 2^wb - d
    const uint32_t *f1;         // [nB]  |-N^{-1} B_i^{-1}|_{b_i}            (per N)
    const uint32_t *cmb;        // [nC]  |C_j M_B^{-1}|_{c_j}
    const uint32_t *BtoCN;      // [(nC+1) nB] first extension, Gandino-folded (per N)
    const uint32_t *CtoB;       // [(nB+1) nC] second extension, row nB = |C_j|_r
    const uint32_t *negMC;      // [nB]  |-M_C|_{b_i}
    const uint32_t *subc;       // [nB+nC+1] representation of SUBMULT*k*N (per N)
    uint32_t MBinv_r, MCinv_r;  // mod 2^wb
} grns_s_t;

typedef struct
{
    int wb;
    uint32_t mask;
    int n, s;                   // channels per base, words per channel
    int cB, cC;                 // words per first / second extension constant
    int kw;                     // words of K_b
    int cneg;                   // |C_j|_{b_i} == -Ct: U = K - S + ...
    const uint32_t *db, *dc;    // [n] moduli 2^(wb s) - d
    const uint32_t *zB, *zC;    // [n] per-output trailing-zero shifts
    const uint32_t *Bt;         // [(i n + j) cB + c]  |B_i|~ >> zB[j]
    const uint32_t *Ct;         // [(j n + i) cC + c]  |C_j|~ >> zC[i]
    const uint32_t *F1;         // [(i s + k) s + t]  f1_i 2^(wb k) mod b_i (per N)
    const uint32_t *G1;         // [(j s + k) s + t]  g1_j 2^(wb k) mod c_j
    const uint32_t *G2;         // [(j s + k) s + t]  g2_j 2^(wb k) mod c_j (per N)
    const uint32_t *negMC;      // [i s + t]  |-M_C|_{b_i}
    const uint32_t *Kb;         // [i kw + t] multiple of b_i > max S_i
    const uint32_t *Eb, *Ec;    // [ch (s+1) + t] subconst channel + 2m   (per N)
    const uint32_t *BrN;        // [n] |B_i|_r N M_B^{-1} mod 2^wb          (per N)
    const uint32_t *Cr;         // [n] |C_j|_r
    uint32_t subr;              // r word of subconst                       (per N)
    uint32_t MBinv_r, MCinv_r;
} grns_y_t;

// ---------------------------------------------------------------------------
// single-word helpers (small regime)
// ---------------------------------------------------------------------------

// Fold X = hi 2^64 + lo mod 2^wb - d to < 2^wb.  Needs X >> wb times d to
// fit 64 bits: hi < 2^(wb-16) and d < 2^16 (setup guarantees both).
GRNS_FN uint32_t grns_red96(uint32_t hi, uint64_t lo, uint32_t d, int wb, uint32_t mask)
{
    uint64_t t = ((((uint64_t)hi << (64 - wb)) | (lo >> wb)) * d) + (lo & mask);
    while (t >> wb)
        t = (t & mask) + (t >> wb) * d;
    return (uint32_t)t;
}

GRNS_FN uint32_t grns_red64(uint64_t x, uint32_t d, int wb, uint32_t mask)
{
    while (x >> wb)
        x = (x & mask) + (x >> wb) * d;
    return (uint32_t)x;
}

GRNS_FN uint32_t grns_mulred(uint32_t x, uint32_t y, uint32_t d, int wb, uint32_t mask)
{
    return grns_red64((uint64_t)x * y, d, wb, mask);
}

// 96-bit lazy accumulator: (hi, lo) += a*b.  On NVIDIA devices a PTX carry
// chain (ptxas makes it ~1.5 instructions: IMAD.WIDE + IADD3); the portable
// form compiles to ~6 there (compare + extra adds).  Same integer either way.
#if defined(__CUDA_ARCH__)
#define GRNS_ACC(hi, lo, a, b) do {                                         \
        uint32_t _l = (uint32_t)(lo), _m = (uint32_t)((lo) >> 32);          \
        asm("mad.lo.cc.u32 %0, %3, %4, %0;\n\t"                             \
            "madc.hi.cc.u32 %1, %3, %4, %1;\n\t"                            \
            "addc.u32 %2, %2, 0;"                                           \
            : "+r"(_l), "+r"(_m), "+r"(hi) : "r"((uint32_t)(a)), "r"((uint32_t)(b))); \
        (lo) = ((uint64_t)_m << 32) | _l;                                   \
    } while (0)
#else
#define GRNS_ACC(hi, lo, a, b) do {                         \
        uint64_t _p = (uint64_t)(a) * (b);                  \
        (lo) += _p;                                         \
        (hi) += ((lo) < _p);                                \
    } while (0)
#endif

// ---------------------------------------------------------------------------
// small regime: Bajard first extension (inexact, alpha <= nB) folded with
// Gandino's precomputation; Shenoy-Kumaresan second extension through r.
// z may alias x or y.  Returns alpha' (<= nC + 1 for valid inputs).
// ---------------------------------------------------------------------------

GRNS_FN uint32_t grns_s_mulmod(const grns_s_t *P, uint32_t *z, const uint32_t *x,
    const uint32_t *y, int st)
{
    const int nB = P->nB, nC = P->nC, wb = P->wb;
    const uint32_t mask = P->mask;
    const int ri = (nB + nC) * st;
    uint32_t xi[GRNS_S_MAXK];
    uint32_t ur, sr, alpha;
    int i, j;

    // 1: xi_i = |x_i y_i (-N^{-1} B_i^{-1})|_{b_i}
    for (i = 0; i < nB; i++)
        xi[i] = grns_mulred(grns_mulred(x[i * st], y[i * st], P->db[i], wb, mask),
            P->f1[i], P->db[i], wb, mask);

    // r channel: U_r = T_r M_B^{-1} + sum_i xi_i |B_i|_r N M_B^{-1}  (mod 2^wb)
    {
        const uint32_t *row = P->BtoCN + nC * nB;
        ur = x[ri] * y[ri] * P->MBinv_r;
        for (i = 0; i < nB; i++)
            ur += xi[i] * row[i];
        ur &= mask;
    }

    // 2: first extension merged with U = (T + Q N) / M_B in the (pre-scaled)
    // C channels, one lazy accumulator per channel
    for (j = 0; j < nC; j++)
    {
        const uint32_t *row = P->BtoCN + j * nB;
        uint32_t t = grns_mulred(x[(nB + j) * st], y[(nB + j) * st], P->dc[j], wb, mask);
        uint64_t lo = (uint64_t)t * P->cmb[j];
        uint32_t hi = 0;
        for (i = 0; i < nB; i++)
            GRNS_ACC(hi, lo, xi[i], row[i]);
        z[(nB + j) * st] = grns_red96(hi, lo, P->dc[j], wb, mask);
    }

    // 3: alpha' from the redundant channel
    {
        const uint32_t *row = P->CtoB + nB * nC;
        sr = 0;
        for (j = 0; j < nC; j++)
            sr += z[(nB + j) * st] * row[j];
        alpha = ((sr - ur) * P->MCinv_r) & mask;
    }

    // 4: exact second extension C -> B
    for (i = 0; i < nB; i++)
    {
        const uint32_t *row = P->CtoB + i * nC;
        uint64_t lo = (uint64_t)alpha * P->negMC[i];
        uint32_t hi = 0;
        for (j = 0; j < nC; j++)
            GRNS_ACC(hi, lo, z[(nB + j) * st], row[j]);
        z[i * st] = grns_red96(hi, lo, P->db[i], wb, mask);
    }
    z[ri] = ur;
    return alpha;
}

GRNS_FN void grns_s_addmod(const grns_s_t *P, uint32_t *z, const uint32_t *x,
    const uint32_t *y, int st)
{
    const int nB = P->nB, nC = P->nC, wb = P->wb;
    const uint32_t mask = P->mask;
    int i;
    for (i = 0; i < nB; i++)
        z[i * st] = grns_red64((uint64_t)x[i * st] + y[i * st], P->db[i], wb, mask);
    for (i = 0; i < nC; i++)
        z[(nB + i) * st] = grns_red64((uint64_t)x[(nB + i) * st] + y[(nB + i) * st],
            P->dc[i], wb, mask);
    i = (nB + nC) * st;
    z[i] = (x[i] + y[i]) & mask;
}

// X - Y + SUBMULT*k*N; per channel x + subc + 2m - y, 2m > 2^wb > y
GRNS_FN void grns_s_submod(const grns_s_t *P, uint32_t *z, const uint32_t *x,
    const uint32_t *y, int st)
{
    const int nB = P->nB, nC = P->nC, wb = P->wb;
    const uint32_t mask = P->mask;
    const uint64_t two_w1 = (uint64_t)1 << (wb + 1);
    int i;
    for (i = 0; i < nB; i++)
        z[i * st] = grns_red64((uint64_t)x[i * st] + P->subc[i] + two_w1
            - 2 * (uint64_t)P->db[i] - y[i * st], P->db[i], wb, mask);
    for (i = 0; i < nC; i++)
        z[(nB + i) * st] = grns_red64((uint64_t)x[(nB + i) * st] + P->subc[nB + i] + two_w1
            - 2 * (uint64_t)P->dc[i] - y[(nB + i) * st], P->dc[i], wb, mask);
    i = (nB + nC) * st;
    z[i] = (x[i] + P->subc[nB + nC] - y[i]) & mask;
}

// ---------------------------------------------------------------------------
// multi-word helpers (Yao regime).  Digit arrays are little-endian wb-bit
// words in uint32_t; column accumulators are uint64_t, each column a sum of
// wb-bit pieces (lo or hi half of a product), so < 2^32 terms never overflow.
// ---------------------------------------------------------------------------

GRNS_FN void grns_mw_clear(uint64_t *c, int len)
{
    int t;
    for (t = 0; t < len; t++)
        c[t] = 0;
}

GRNS_FN void grns_mw_madd(uint64_t *c, int pos, uint32_t a, uint32_t b, int wb, uint32_t mask)
{
    uint64_t p = (uint64_t)a * b;
    c[pos] += p & mask;
    c[pos + 1] += p >> wb;
}

// columns -> normalized digits, len words; returns the carry out (0 if the
// value fits)
GRNS_FN uint64_t grns_mw_norm(uint32_t *dig, const uint64_t *c, int len, int wb, uint32_t mask)
{
    uint64_t carry = 0;
    int t;
    for (t = 0; t < len; t++)
    {
        uint64_t v = c[t] + carry;
        dig[t] = (uint32_t)(v & mask);
        carry = v >> wb;
    }
    return carry;
}

// dig[0..len) <<= z bits (z < 64 wb-bit words' worth, result must fit len)
GRNS_FN void grns_mw_shl(uint32_t *dig, int len, int z, int wb, uint32_t mask)
{
    int ws = z / wb, bs = z % wb, t;
    if (z == 0)
        return;
    for (t = len - 1; t >= 0; t--)
    {
        uint64_t v = 0;
        int src = t - ws;
        if (src >= 0)
            v = (uint64_t)dig[src] << bs;
        if (src - 1 >= 0 && bs)
            v |= (uint64_t)dig[src - 1] >> (wb - bs);
        dig[t] = (uint32_t)(v & mask);
    }
}

// Iterated fold of dig[0..len) mod 2^(wb s) - d until it is < 2^(wb s);
// the result is dig[0..s).  len <= GRNS_MW.
GRNS_FN void grns_mw_fold(uint32_t *dig, int len, int s, uint32_t d, int wb, uint32_t mask)
{
    uint64_t c[GRNS_MW];
    for (;;)
    {
        int t, top = 0;
        for (t = s; t < len; t++)
            if (dig[t])
                top = 1;
        if (!top)
            return;
        for (t = 0; t < len; t++)
            c[t] = (t < s) ? dig[t] : 0;
        for (t = s; t < len; t++)
            if (dig[t])
                grns_mw_madd(c, t - s, dig[t], d, wb, mask);
        grns_mw_norm(dig, c, len, wb, mask);
    }
}

// word t of channel (base, ch) of a Yao number
#define GRNS_YW(P, v, base, ch, t, st) \
    (v)[((((base) * (P)->n + (ch)) * (P)->s) + (t)) * (st)]

// fold(a * b) of two channel values (s words each, strided) -> out[0..s)
GRNS_FN void grns_y_chmul(const grns_y_t *P, uint32_t *out, const uint32_t *x,
    const uint32_t *y, int base, int ch, int st, uint32_t d)
{
    const int s = P->s, wb = P->wb, len = 2 * s + 1;
    const uint32_t mask = P->mask;
    uint64_t c[GRNS_MW];
    uint32_t dig[GRNS_MW];
    int u, v;
    grns_mw_clear(c, len);
    for (u = 0; u < s; u++)
    {
        uint32_t a = GRNS_YW(P, x, base, ch, u, st);
        for (v = 0; v < s; v++)
            grns_mw_madd(c, u + v, a, GRNS_YW(P, y, base, ch, v, st), wb, mask);
    }
    grns_mw_norm(dig, c, len, wb, mask);
    grns_mw_fold(dig, len, s, d, wb, mask);
    for (u = 0; u < s; u++)
        out[u] = dig[u];
}

// c[0..s+2) += sum_k a_k tab[k][0..s): a product by a per-channel constant
// through its rotations tab[k] = f 2^(wb k) mod m
GRNS_FN void grns_y_cmul_acc(const grns_y_t *P, uint64_t *c, const uint32_t *a,
    const uint32_t *tab)
{
    const int s = P->s, wb = P->wb;
    const uint32_t mask = P->mask;
    int k, t;
    for (k = 0; k < s; k++)
        for (t = 0; t < s; t++)
            grns_mw_madd(c, t, a[k], tab[k * s + t], wb, mask);
}

// ---------------------------------------------------------------------------
// Yao regime mulmod (rns_design.md §0b with wb-bit words and multi-word
// extension constants).  z may alias x or y.  Returns alpha' (<= n + 1 for
// valid inputs), or 0xffffffff if K_b was too small (a setup bug).
// ---------------------------------------------------------------------------

GRNS_FN uint32_t grns_y_mulmod(const grns_y_t *P, uint32_t *z, const uint32_t *x,
    const uint32_t *y, int st)
{
    const int n = P->n, s = P->s, wb = P->wb;
    const uint32_t mask = P->mask;
    const int ri = 2 * n * s * st;
    uint32_t xi[GRNS_Y_MAXN][GRNS_Y_MAXS];
    uint32_t a[GRNS_Y_MAXS], q[GRNS_MW], dig[GRNS_MW];
    uint64_t c[GRNS_MW];
    uint32_t ur, sr, alpha;
    int i, j, k, t, len;

    // 1: xi_i = fold(fold(x_i y_i) f1_i), in B
    for (i = 0; i < n; i++)
    {
        grns_y_chmul(P, a, x, y, 0, i, st, P->db[i]);
        len = s + 2;
        grns_mw_clear(c, len);
        grns_y_cmul_acc(P, c, a, P->F1 + i * s * s);
        grns_mw_norm(dig, c, len, wb, mask);
        grns_mw_fold(dig, len, s, P->db[i], wb, mask);
        for (t = 0; t < s; t++)
            xi[i][t] = dig[t];
    }

    // r: U_r = T_r M_B^{-1} + sum_i |xi_i|_r |B_i|_r N M_B^{-1}
    ur = x[ri] * y[ri] * P->MBinv_r;
    for (i = 0; i < n; i++)
        ur += xi[i][0] * P->BrN[i];
    ur &= mask;

    // 2-3: Q_j = fold((sum_i xi_i |B_i|~) << zB_j);
    //      xi'_j = fold(fold(x'_j y'_j) g1_j + Q_j g2_j)
    for (j = 0; j < n; j++)
    {
        int zw = (int)(P->zB[j] + wb - 1) / wb;
        len = s + P->cB + 2 + zw;
        grns_mw_clear(c, len);
        for (i = 0; i < n; i++)
            for (k = 0; k < P->cB; k++)
            {
                uint32_t bt = P->Bt[(i * n + j) * P->cB + k];
                for (t = 0; t < s; t++)
                    grns_mw_madd(c, t + k, xi[i][t], bt, wb, mask);
            }
        grns_mw_norm(q, c, len, wb, mask);
        grns_mw_shl(q, len, (int)P->zB[j], wb, mask);
        grns_mw_fold(q, len, s, P->dc[j], wb, mask);

        grns_y_chmul(P, a, x, y, 1, j, st, P->dc[j]);
        len = s + 2;
        grns_mw_clear(c, len);
        grns_y_cmul_acc(P, c, a, P->G1 + j * s * s);
        grns_y_cmul_acc(P, c, q, P->G2 + j * s * s);
        grns_mw_norm(dig, c, len, wb, mask);
        grns_mw_fold(dig, len, s, P->dc[j], wb, mask);
        for (t = 0; t < s; t++)
            GRNS_YW(P, z, 1, j, t, st) = dig[t];
    }

    // 4: alpha' = (sum_j |xi'_j|_r |C_j|_r - U_r) M_C^{-1}  (mod 2^wb)
    sr = 0;
    for (j = 0; j < n; j++)
        sr += GRNS_YW(P, z, 1, j, 0, st) * P->Cr[j];
    alpha = ((sr - ur) * P->MCinv_r) & mask;

    // 5: U_i = fold(+-(sum_j xi'_j |C_j|~ << zC_i) + alpha' |-M_C|_{b_i})
    for (i = 0; i < n; i++)
    {
        int zw = (int)(P->zC[i] + wb - 1) / wb;
        int lenS = s + P->cC + 2 + zw;
        len = (P->kw > lenS ? P->kw : lenS) + 1;
        grns_mw_clear(c, len);
        for (j = 0; j < n; j++)
            for (k = 0; k < P->cC; k++)
            {
                uint32_t ct = P->Ct[(j * n + i) * P->cC + k];
                for (t = 0; t < s; t++)
                    grns_mw_madd(c, t + k, GRNS_YW(P, z, 1, j, t, st), ct, wb, mask);
            }
        grns_mw_norm(dig, c, len, wb, mask);
        grns_mw_shl(dig, len, (int)P->zC[i], wb, mask);
        if (P->cneg)
        {
            // dig = K_i - dig
            int64_t borrow = 0;
            for (t = 0; t < len; t++)
            {
                int64_t v = (int64_t)(t < P->kw ? P->Kb[i * P->kw + t] : 0) - dig[t] - borrow;
                borrow = (v < 0);
                dig[t] = (uint32_t)((uint64_t)v & mask);
            }
            if (borrow)
                return 0xffffffffu;
        }
        for (t = 0; t < len; t++)
            c[t] = dig[t];
        for (t = 0; t < s; t++)
            grns_mw_madd(c, t, alpha, P->negMC[i * s + t], wb, mask);
        grns_mw_norm(dig, c, len, wb, mask);
        grns_mw_fold(dig, len, s, P->db[i], wb, mask);
        for (t = 0; t < s; t++)
            GRNS_YW(P, z, 0, i, t, st) = dig[t];
    }
    z[ri] = ur;
    return alpha;
}

// z = x + y (sub = 0) or x + E - y (sub = 1), E = subconst + 2m per channel
GRNS_FN void grns_y_addsub(const grns_y_t *P, uint32_t *z, const uint32_t *x,
    const uint32_t *y, int st, int sub)
{
    const int n = P->n, s = P->s, wb = P->wb, len = s + 2;
    const uint32_t mask = P->mask;
    const int ri = 2 * n * s * st;
    uint32_t dig[GRNS_MW];
    int base, ch, t;

    for (base = 0; base < 2; base++)
        for (ch = 0; ch < n; ch++)
        {
            uint32_t d = base ? P->dc[ch] : P->db[ch];
            if (sub)
            {
                const uint32_t *E = (base ? P->Ec : P->Eb) + ch * (s + 1);
                int64_t carry = 0;
                for (t = 0; t < len; t++)
                {
                    int64_t v = carry + (t <= s ? (int64_t)E[t] : 0);
                    if (t < s)
                        v += (int64_t)GRNS_YW(P, x, base, ch, t, st)
                            - (int64_t)GRNS_YW(P, y, base, ch, t, st);
                    dig[t] = (uint32_t)((uint64_t)v & mask);
                    carry = v >> wb;    // arithmetic shift: floor division
                }
            }
            else
            {
                uint64_t carry = 0;
                for (t = 0; t < len; t++)
                {
                    uint64_t v = carry;
                    if (t < s)
                        v += (uint64_t)GRNS_YW(P, x, base, ch, t, st) + GRNS_YW(P, y, base, ch, t, st);
                    dig[t] = (uint32_t)(v & mask);
                    carry = v >> wb;
                }
            }
            grns_mw_fold(dig, len, s, d, wb, mask);
            for (t = 0; t < s; t++)
                GRNS_YW(P, z, base, ch, t, st) = dig[t];
        }
    if (sub)
        z[ri] = (x[ri] + P->subr - y[ri]) & mask;
    else
        z[ri] = (x[ri] + y[ri]) & mask;
}

GRNS_FN void grns_y_addmod(const grns_y_t *P, uint32_t *z, const uint32_t *x,
    const uint32_t *y, int st)
{
    grns_y_addsub(P, z, x, y, st, 0);
}

GRNS_FN void grns_y_submod(const grns_y_t *P, uint32_t *z, const uint32_t *x,
    const uint32_t *y, int st)
{
    grns_y_addsub(P, z, x, y, st, 1);
}

#endif
