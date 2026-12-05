#!/usr/bin/env python3
# Oracle for the "P-1 for free" question of docs/avxppm1_stage2_fft_plan.md
# (plan step 1).
#
# Question: does ONE Lucas V-based baby/giant root set, computed by the
# P+1 Lucas recurrences, catch BOTH the P+1 and the P-1 side for a given
# prime p, exactly as stage 1 does?
#
# Setup mirrors the real vectorized stage 2 (factor/avx-ecm/avxppm1.c +
# the FFT continuation avxecm_stage2fft.c):
#   V_1 = base;  V_{2n} = V_n^2 - 2;  V_{m+n} = V_m V_n - V_{m-n}   (mod N)
#   stage 1: w with w + 1/w = V_E, E = prod of prime powers <= B1
#   baby roots  B_k = V_k(V_E), k in S1 = {1<=k<D/2, gcd(k,D)=1}
#   giant roots G_j = V_{jD}(V_E), j = j0 .. j0 + blocks*dF - 1
#   a find is a non-trivial gcd(prod_{j,k} (G_j - B_k), N).
#
# A base b is a P-1 test of p when the discriminant b^2-4 is a QR mod p
# (then w in F_p, ord(w) | p-1) and a P+1 test otherwise (w in F_{p^2},
# ord(w) | p+1).  The V recurrence is identical in both cases.
#
# All arithmetic is in Z (Python big ints); no F_{p^2} is ever built -
# that is exactly the point being tested.

import random
from math import gcd, isqrt, log

# ---------- primality / prime tools (self-contained) ----------

def is_prime(n):
    if n < 2:
        return False
    for p in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % p == 0:
            return n == p
    d = n - 1; r = 0
    while d % 2 == 0:
        d //= 2; r += 1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x = pow(a, d, n)
        if x == 1 or x == n-1:
            continue
        for _ in range(r-1):
            x = x*x % n
            if x == n-1:
                break
        else:
            return False
    return True

def primes_upto(n):
    sieve = bytearray([1])*(n+1)
    sieve[0:2] = b'\x00\x00'
    for i in range(2, isqrt(n)+1):
        if sieve[i]:
            sieve[i*i::i] = b'\x00'*len(sieve[i*i::i])
    return [i for i in range(2, n+1) if sieve[i]]

def jacobi(a, n):
    a %= n; res = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3,5):
                res = -res
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3:
            res = -res
        a %= n
    return res if n == 1 else 0

# ---------- Lucas V-sequence (the P+1 recurrences), mod m ----------

def V_index(k, V1, m):
    """V_k given V_1, by a Montgomery ladder on (V_j, V_{j+1}).
    V_0 = 2, V_1 = V1, V_{i+j} = V_i V_j - V_{i-j}."""
    if k == 0:
        return 2 % m
    if k == 1:
        return V1 % m
    # ladder: maintain (V_a, V_{a+1})
    va, vb = 2 % m, V1 % m   # V_0, V_1
    bits = bin(k)[2:]
    for bit in bits:
        # va = V_a, vb = V_{a+1}
        vab = (va*vb - V1) % m          # V_{2a+1}
        if bit == '0':
            vb = vab
            va = (va*va - 2) % m        # V_{2a}
        else:
            va = vab
            vb = (vb*vb - 2) % m        # V_{2a+2}
    return va

def stage1_V(base, B1, m, primes):
    """V_E where E = prod of prime powers <= B1 (the real stage-1 exponent),
    applied to V_1 = base, by repeated indexing."""
    V = base % m
    for q in primes:
        if q > B1:
            break
        e = int(log(B1)/log(q))
        qe = q**e
        V = V_index(qe, V, m)
    return V

# ---------- stage-2 parameters (as in avxecm_stage2fft.c) ----------

S2_D = [0,12,30,60,120,240,510,1020,2310,4620,9240,19110,39270,79170,158340,324870]

def s1_set(D):
    return [k for k in range(1, D//2) if gcd(k, D) == 1]

# ---------- the oracle ----------

def construct_prime(B1, B2, which, primes, rng, tries=20000):
    """prime p with (p-1) [which='m'] or (p+1) [which='p'] = s*Q,
    s B1-smooth (prime-power factors <= B1), Q prime in (B1,B2]."""
    smallp = [q for q in primes if q <= B1]
    for _ in range(tries):
        Q = rng.randrange(B1+1, B2+1)
        if not is_prime(Q):
            continue
        s = 1
        # build a B1-smooth multiplier of a few small prime powers
        for _ in range(rng.randrange(2,5)):
            q = rng.choice(smallp)
            s *= q
        val = s*Q
        p = val + 1 if which == 'm' else val - 1
        if p > 3 and is_prime(p):
            return p, Q, s
    return None

def run_case(which, B1, B2, t, primes, rng, verbose=True):
    D = S2_D[t]; dF = 1 << t
    S1 = s1_set(D)
    made = construct_prime(B1, B2, which, primes, rng)
    if made is None:
        print("  (could not construct a prime; skip)"); return None
    p, Q, s = made
    # second prime to hide p: N = p * p2
    while True:
        p2 = rng.randrange(1<<40, 1<<41)
        if is_prime(p2):
            break
    N = p * p2

    # choose a base that is the intended test type for p
    tries = 0
    while True:
        tries += 1
        b = rng.randrange(3, 1<<30)
        j = jacobi((b*b - 4) % p, p)
        if which == 'm' and j == 1:    # QR  -> P-1 test of p
            break
        if which == 'p' and j == -1:   # NQR -> P+1 test of p
            break
        if tries > 100000:
            print("  (no base found)"); return None

    # stage 1 then stage 2, all mod N
    VE = stage1_V(b, B1, N, primes)

    # sanity: mod p, w = x^E should have order exactly Q, so V_Q(VE) == 2
    VE_p = VE % p
    vq = V_index(Q, VE_p, p)
    order_is_Q = (vq == 2 % p) and (V_index(1, VE_p, p) != 2 % p)

    # baby and giant roots mod N
    baby = [V_index(k, VE, N) for k in S1]
    j0 = (B1 + D//2)//D
    if j0 < 1: j0 = 1
    # enough blocks to cover B2
    import math
    blocks = max(1, math.ceil((B2 - B1)/(dF*D)))
    giants = [V_index(j*D, VE, N) for j in range(j0, j0 + blocks*dF)]

    # product of all (G_j - B_k) mod N, gcd with N  (the FFT eval computes
    # exactly this product, just via polynomials)
    prod = 1
    hit_pairs = []
    for jj, Gj in zip(range(j0, j0+blocks*dF), giants):
        for k, Bk in zip(S1, baby):
            prod = (prod * (Gj - Bk)) % N
            # record the arithmetic coverage condition mod p
            if (jj*D - k) % Q == 0 or (jj*D + k) % Q == 0:
                hit_pairs.append((jj, k))
    g = gcd(prod, N)
    found = (g == p)

    covered = len(hit_pairs) > 0
    if verbose:
        kind = "P-1" if which=='m' else "P+1"
        print(f"  [{kind}] p={p} ({'p-1' if which=='m' else 'p+1'}=s*Q, "
              f"Q={Q}, s={s}), base b={b}, jacobi(b^2-4,p)={jacobi((b*b-4)%p,p)}")
        print(f"       D={D} dF={dF} |S1|={len(S1)} j0={j0} blocks={blocks} "
              f"giants={len(giants)}")
        print(f"       stage1 w has order Q mod p: {order_is_Q}; "
              f"Q|jD+-k covered by some pair: {covered} ({len(hit_pairs)} pairs)")
        print(f"       gcd(prod,N)==p : {found}   gcd={g if g!=N else 'N (whole)'}")
    return dict(which=which, p=p, Q=Q, found=found, covered=covered,
                order_is_Q=order_is_Q)

def main():
    rng = random.Random(20261204)
    B1, B2 = 200, 20000
    primes = primes_upto(B2+10)
    print(f"Lucas V-sequence stage-2 oracle   B1={B1} B2={B2}")
    print("One V-based root set; check it finds p for BOTH P-1 and P+1 primes.\n")
    results = []
    for t in (3, 4):
        D = S2_D[t]
        print(f"=== t={t}, D={D}, dF={1<<t} ===")
        for which in ('m','p'):     # p-1 construction, then p+1
            for _ in range(5):
                r = run_case(which, B1, B2, t, primes, rng)
                if r: results.append(r)
        print()
    # summary
    for which, label in (('m','P-1'),('p','P+1')):
        rs = [r for r in results if r['which']==which]
        nf = sum(r['found'] for r in rs)
        print(f"{label}: {nf}/{len(rs)} primes found by the single V-based root set")
        # consistency: found iff coverage (given order_is_Q)
        bad = [r for r in rs if r['order_is_Q'] and r['found'] != r['covered']]
        if bad:
            print(f"   !! {len(bad)} cases where found != (Q|jD+-k covered)")
    print("\nVERDICT: if both lines show full N/N, one Lucas root set covers "
          "P-1 and P+1 -> no separate power generator needed.")

if __name__ == "__main__":
    main()
