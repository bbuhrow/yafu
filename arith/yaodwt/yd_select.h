// Runtime choice of transform length, channel width and channel offsets for
// the folded fast path, replacing the hand-found rows of phase_cases.txt.
//
// Of the fold conditions setup() enforces, only coprimality of the channels
// depends on w; kb/kc, the divisibility of the second-extension constants by
// L, their 52-bit fit and the offset bound are functions of the offsets
// alone. So the combinatorial search is size-independent and tabulates once
// (yd_offset_rows below, found by small_offsets.py), and all that is left at
// runtime is the coprimality filter.
//
// That filter is cheap and exact rather than probabilistic: a common prime of
// 2^w - u and 2^w + v divides their difference u + v, and likewise u - u' for
// two minus channels, so only the few odd primes dividing those small numbers
// can ever be shared. Testing one is a single 2^w mod q.
//
// A stored row is valid for only a percent or two of w, but the failures are
// periodic with a short period (the lcm of ord_q(2) over those small primes),
// and w is free: the transform needs only N = r0 2^k, with e_k = ceil(w k/N)
// carrying any ratio. So instead of holding a row per size we walk w up to the
// next value the row admits. Over p = 1279 .. 136279841 that costs at most 39
// bits of w, against a w of up to 17 million.
#ifndef YD_SELECT_H
#define YD_SELECT_H

#include <stdint.h>

typedef struct {
    int w;              // bits per channel
    int T;              // transform length (r0 * 2^k)
    int r0;             // 1, 3, 5 or 7
    uint32_t d[16];     // d[2i] = u_i (channel 2^w - u_i), d[2i+1] = v_i (2^w + v_i)
    int row;            // which table row was used
    int bump;           // bits added to the minimum w to satisfy coprimality
    double bits_digit;  // w / T
} yd_params_t;

// Offset rows satisfying every w-independent fold condition at L = 4, in
// increasing order of largest offset: roundoff grows with it, so the earliest
// row that passes the filter is the one to take. 15 is the smallest largest
// offset any compatible 8 + 8 set can have (wscan.py), so there is not much
// room below these.
static const uint32_t yd_offset_rows[][16] = {
    { 5,15, 7,13, 9,10, 14,7, 15,6, 17,4, 18,3, 20,1},
    { 2,16, 3,15, 5,13, 14,10, 15,9, 17,7, 19,6, 20,1},
    { 2,16, 3,15, 5,13, 6,10, 9,7, 14,6, 15,5, 17,1},
    { 3,21, 9,18, 12,15, 13,13, 14,7, 15,6, 17,4, 18,3},
};
#define YD_NROWS ((int)(sizeof(yd_offset_rows)/sizeof(yd_offset_rows[0])))

static int yd_pow2mod(int w, int q)
{
    int r = 1, b = 2 % q;
    unsigned e = (unsigned)w;
    while (e) { if (e & 1) r = r * b % q; b = b * b % q; e >>= 1; }
    return r;
}

// Is any odd prime of |k| a common factor, i.e. does 2^w == res mod it?
static int yd_shares(int k, int res, int w)
{
    int q;
    if (k < 0) k = -k;
    if (k == 0) return 1;                   // equal offsets: always a clash
    while ((k & 1) == 0) k >>= 1;           // the fold divides out powers of 2
    for (q = 3; (long)q * q <= k; q += 2)
        if (k % q == 0) {
            if (yd_pow2mod(w, q) == ((res % q) + q) % q) return 1;
            while (k % q == 0) k /= q;
        }
    if (k > 1 && yd_pow2mod(w, k) == ((res % k) + k) % k) return 1;
    return 0;
}

// All 16 channels pairwise coprime at this w. Stricter than setup(), which
// checks B against B and C against C but never B against C.
static int yd_coprime(const uint32_t *d, int w)
{
    int i, j;
    for (i = 0; i < 8; i++)
        for (j = i + 1; j < 8; j++) {
            if (yd_shares((int)d[2*j] - (int)d[2*i], (int)d[2*i], w)) return 0;
            if (yd_shares((int)d[2*j+1] - (int)d[2*i+1], -(int)d[2*i+1], w)) return 0;
        }
    for (i = 0; i < 8; i++)
        for (j = 0; j < 8; j++)
            if (yd_shares((int)d[2*i] + (int)d[2*j+1], (int)d[2*i], w)) return 0;
    return 1;
}

// Shortest admissible N. Three constraints beyond the digit bound:
//
// init_transforms builds the half-length context as yd_init_n(w/2, T/2), so
// T/2 must itself be r0 2^k with 2^k >= 4 -- hence T >= 8 r0, and w even.
//
// The branch fast path runs for any r0 the ladder builds (1, 3, 5, 7). For
// r0 > 1 the branch length m = T/(2 r0) must stay within YD_BRANCH_MAX; that
// limit used to be 16384, on the reasoning that a branch should fit L2, but
// the blocked descent now subdivides inside a branch, and lifting it is worth
// 24% at p = 57885161 (87.1 ms a square against 115.1 for the r0 == 1 length
// the old cap forced).
//
// So the admissible lengths are r0 2^k over all four radices, which is a far
// finer grid than the 2^k and 7 2^k the hand-found rows of phase_cases.txt
// use: digit density now holds near the 17.5 bit bound at every size instead
// of falling to 10 bits in the gaps.
static int yd_choose_T(int wmin, double bpd)
{
    static const int r0s[4] = {1, 3, 5, 7};
    int best = 0, i;
    for (i = 0; i < 4; i++) {
        int r0 = r0s[i], cap = (r0 == 1) ? (1 << 22) : 524288 * r0, T;
        for (T = 8 * r0; T <= cap; T *= 2)
            if ((double)wmin / T <= bpd) {
                if (!best || T < best) best = T;
                break;
            }
    }
    return best;
}

// Parameters for a modulus of `bits` bits. skip > 0 asks for the skip'th
// admissible w, so a caller whose setup() failed on a factor shared with the
// modulus can ask for the next one. Returns 0 on success.
// Fill p for a transform length chosen by the caller: walk w up from the
// smallest with the capacity for bits until some stored row is coprime to it.
static int yd_select_T(int bits, int T, double bpd, int skip, yd_params_t *p)
{
    int wmin, row;
    if (bpd <= 0) bpd = 17.5;
    wmin = (bits + 128 + 7) / 8;            // 8 channels, 128 bits of headroom
    for (row = 0; row < YD_NROWS; row++) {
        int w, left = skip;
        for (w = wmin + (wmin & 1); (double)w / T <= bpd; w += 2) {
            if (!yd_coprime(yd_offset_rows[row], w)) continue;
            if (left--) continue;
            p->w = w; p->T = T; p->row = row; p->bump = w - wmin;
            p->r0 = (T % 7 == 0) ? 7 : (T % 5 == 0) ? 5 : (T % 3 == 0) ? 3 : 1;
            p->bits_digit = (double)w / T;
            memcpy(p->d, yd_offset_rows[row], sizeof(p->d));
            return 0;
        }
    }
    return 1;
}

static int yd_select(int bits, double bpd, int skip, yd_params_t *p)
{
    int wmin, T;
    if (bpd <= 0) bpd = 17.5;
    wmin = (bits + 128 + 7) / 8;
    T = yd_choose_T(wmin, bpd);
    if (!T) return 1;
    return yd_select_T(bits, T, bpd, skip, p);
}
#endif
