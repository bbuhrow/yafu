#!/usr/bin/env python3
"""
Exact model of the EDS stage 2 for AVX-ECM (docs/avxecm_stage2_eds_design.md),
in the order the C code (factor/avx-ecm/avxecm_stage2eds.c) does it.

Written from the mathematics (division polynomials / elliptic divisibility
sequences, Montgomery-Kruppa sumset, the shift identity); no code from the
GMP-ECM eds-stage2 branch.

  python3 eds_model.py ident        identities mod a 61-bit prime
  python3 eds_model.py algo         build + final shift vs the direct product
  python3 eds_model.py plant [n]    planted-order tests mod N = p q
"""
import random
import sys
from math import gcd

# ---------------------------------------------------------------- arithmetic

class Ctx:
    """Z/NZ with a Weierstrass point; counts multiplications."""

    def __init__(self, N):
        self.N = N
        self.nmul = 0
        self.ninv = 0
        self.found = 1          # product of values whose inversion failed

    def mul(self, a, b):
        self.nmul += 1
        return a * b % self.N

    def inv_batch(self, vals):
        """Montgomery batch inversion; on failure record the product (a factor
        of N is found) and return garbage (all ones), as the C code does."""
        self.ninv += 1
        n = len(vals)
        if n == 0:
            return []
        pre = [0] * n
        acc = 1
        for i, v in enumerate(vals):
            acc = self.mul(acc, v)
            pre[i] = acc
        try:
            t = pow(acc, -1, self.N)
        except ValueError:
            self.found = self.found * acc % self.N
            return [1] * n
        out = [0] * n
        for i in range(n - 1, 0, -1):
            out[i] = self.mul(t, pre[i - 1])
            t = self.mul(t, vals[i])
        out[0] = t
        return out


def mont_to_weier(N, A, x0):
    """Montgomery x0 on B y^2 = x^3 + A x^2 + x (any B): the point (x0, 1)
    of the twist d Y^2 = x^3 + A x^2 + x, d = f(x0), scaled by 3 to the
    short Weierstrass Y^2 = X^3 + a X + b.  Returns (X, Y, a, b)."""
    d = (x0 * x0 * x0 + A * x0 * x0 + x0) % N
    X = (9 * d * x0 + 3 * A * d) % N
    Y = (27 * d * d) % N
    a = (d * d * (81 - 27 * A * A)) % N
    b = (d * d * d * (54 * A ** 3 - 243 * A)) % N
    assert (Y * Y - X ** 3 - a * X - b) % N == 0
    return X, Y, a, b


class Psi:
    """Division-polynomial values psi_k of a Weierstrass point."""

    def __init__(self, C, X, Y, a, b):
        N = C.N
        self.C = C
        self.p = [0] * 6
        self.p[1] = 1
        self.p[2] = 2 * Y % N
        self.p[3] = (3 * X ** 4 + 6 * a * X * X + 12 * b * X - a * a) % N
        self.p[4] = 4 * Y * (X ** 6 + 5 * a * X ** 4 + 20 * b * X ** 3
                             - 5 * a * a * X * X - 4 * a * b * X - 8 * b * b - a ** 3) % N
        self.p[5] = (self.p[4] * self.p[2] ** 3 - self.p[3] ** 3) % N
        self.ip2 = pow(self.p[2], -1, N)
        self.coef = {}

    def single(self, k):
        """psi_k by the block ladder on psi_{m-3} .. psi_{m+4}."""
        C, N = self.C, self.C.N
        if k == 0:
            return 0
        neg = k < 0
        k = abs(k)
        p = self.p
        blk = [(-p[2]) % N, N - 1, 0, 1, p[2], p[3], p[4], p[5]]   # psi_{-2..5}
        for bit in bin(k)[3:]:
            b = int(bit)
            sq = [C.mul(v, v) for v in blk]
            nb = [0] * 8
            for j in range(8):
                t = b - 3 + j               # target 2m + t, blk[i] = psi_{m-3+i}
                if t % 2 == 0:
                    i = t // 2 + 3
                    u = (C.mul(blk[i + 2], sq[i - 1]) - C.mul(blk[i - 2], sq[i + 1])) % N
                    nb[j] = C.mul(C.mul(u, blk[i]), self.ip2)
                else:
                    i = (t - 1) // 2 + 3
                    nb[j] = (C.mul(C.mul(blk[i + 2], blk[i]), sq[i])
                             - C.mul(C.mul(blk[i - 1], blk[i + 1]), sq[i + 1])) % N
            blk = nb
        r = blk[3]
        return (-r) % N if neg else r

    def coefs(self, s):
        """recurrence coefficients for step s: A = (psi_2s/psi_s)^2,
        B = psi_3s/psi_s (cached)."""
        if s not in self.coef:
            C = self.C
            i1 = C.inv_batch([self.single(s)])[0]
            A = C.mul(self.single(2 * s), i1)
            A = C.mul(A, A)
            B = C.mul(self.single(3 * s), i1)
            self.coef[s] = (A, B)
        return self.coef[s]

    # ---- progressions (I2) ----
    def prog_proj(self, e, s, L):
        """psi_{e + j s}, j < L, projective recurrence + one batch inversion."""
        C, N = self.C, self.C.N
        out = [self.single(e + j * s) for j in range(min(4, L))]
        if L <= 4:
            return out
        A, B = self.coefs(s)
        num = out + [0] * (L - 4)
        den = [1] * L
        for i in range(4, L):
            m = i - 2
            x = C.mul(num[m + 1], num[m - 1])
            y = C.mul(den[m + 1], den[m - 1])
            d2 = C.mul(den[m], den[m])
            n2 = C.mul(num[m], num[m])
            x = C.mul(C.mul(x, A), d2)
            n2 = C.mul(C.mul(n2, B), y)
            num[i] = C.mul((x - n2) % N, den[m - 2])
            den[i] = C.mul(C.mul(y, d2), num[m - 2])
        idn = C.inv_batch(den[4:])
        return out + [C.mul(num[i], idn[i - 4]) for i in range(4, L)]

    def prog(self, e, s, L, want_inv=False, nch=None):
        """psi_{e + j s}, j < L (and their inverses): nch interleaved chains,
        chain c = terms j = c, c + nch, ... (step nch s), one batched inversion
        per row of nch terms; the first 4 rows (4 nch terms of step s) by the
        projective form."""
        C, N = self.C, self.C.N
        assert all(e + j * s != 0 for j in range(L)), "progression through psi_0"
        if nch is None:
            nch = max(1, min(128, int((L * 1.7) ** 0.5)))
        if L <= 4 * nch:
            out = self.prog_proj(e, s, L)
            return (out, C.inv_batch(out)) if want_inv else out
        out = self.prog_proj(e, s, 4 * nch) + [0] * (L - 4 * nch)
        inv = [0] * L
        A, B = self.coefs(nch * s)
        rows = (L + nch - 1) // nch
        for r in range(4, rows):
            j0 = r * nch
            cnt = min(nch, L - j0)
            # divide by row r - 4 (all of it: its inverses are kept)
            iv = C.inv_batch(out[j0 - 4 * nch: j0 - 3 * nch])
            inv[j0 - 4 * nch: j0 - 3 * nch] = iv
            for c in range(cnt):
                j = j0 + c
                x = C.mul(C.mul(out[j - nch], out[j - 3 * nch]), A)
                y = C.mul(C.mul(out[j - 2 * nch], out[j - 2 * nch]), B)
                out[j] = C.mul((x - y) % N, iv[c])
        if want_inv:
            # the last 4 rows have no inverses yet
            j1 = max(0, (rows - 4) * nch)
            inv[j1:] = C.inv_batch(out[j1:])
            return out, inv
        return out


def psi_naive(X, Y, a, b, N, kmax):
    """psi_0..psi_kmax by the doubling recursion (memoized), for checks."""
    p = {0: 0, 1: 1, 2: 2 * Y % N,
         3: (3 * X ** 4 + 6 * a * X * X + 12 * b * X - a * a) % N,
         4: 4 * Y * (X ** 6 + 5 * a * X ** 4 + 20 * b * X ** 3 - 5 * a * a * X * X
                     - 4 * a * b * X - 8 * b * b - a ** 3) % N}
    ip2 = pow(p[2], -1, N)

    def f(k):
        if k in p:
            return p[k]
        m = k // 2
        if k % 2:
            r = (f(m + 2) * f(m) ** 3 - f(m - 1) * f(m + 1) ** 3) % N
        else:
            r = f(m) * (f(m + 2) * f(m - 1) ** 2 - f(m - 2) * f(m + 1) ** 2) * ip2 % N
        p[k] = r
        return r

    for k in range(kmax + 1):
        f(k)
    return lambda k: f(k) if k >= 0 else (-f(-k)) % N


# ---------------------------------------------------------------- sumset

def odd_primes(M):
    ps, q = [], 3
    while M > 1:
        if M % q == 0:
            ps.append(q)
            M //= q
            assert M % q, "M not squarefree"
        q += 2
    return ps


def summands(D):
    """Z = sum_{p | M} (D/p) R_{p-1}, R_{f r} = r R_f + R_r, as summands
    (s, f): s R_f, R_f = {-(f-1), -(f-3), .., f-1}.  Odd f first (largest
    first), f = 2 last."""
    sm = []
    for p in odd_primes(D // 2):
        s, rest, m, q = D // p, p - 1, p - 1, 2
        while m > 1:
            while m % q == 0:
                m //= q
                rest //= q
                sm.append((s * rest, q))
            q += 1
    sm.sort(key=lambda t: (t[1] == 2, -t[1]))
    return sm


def zset(D):
    Z = [0]
    for s, f in summands(D):
        Z = [z + s * (2 * i - f - 1) for z in Z for i in range(1, f + 1)]
    return Z


def window(n):
    """first giant-step index of the home window for |S| = n (off-centre so
    that c != 0; c = -n D for even n, -n D/2 for odd n)"""
    return -(n // 2) + 1 if n % 2 == 0 else -((n - 1) // 2)


# ---------------------------------------------------------------- the shift

class EDS:
    def __init__(self, C, P, D):
        self.C, self.P, self.D, self.h = C, P, D, D // 2
        self.phi = 1
        for p in odd_primes(D // 2):
            self.phi *= p - 1
        # IF[k] = 1 / prod_{d=1..k} psi_{dD}, k < phi
        seq, inv = P.prog(D, D, self.phi, want_inv=True)
        self.IF = [1] * self.phi
        for k in range(1, self.phi):
            self.IF[k] = C.mul(self.IF[k - 1], inv[k - 1])

    def shift(self, T, v0, w0, M, consume, exact=True, Mb=None):
        """Theta_S[w0 + iD], i < M, from T[k] = Theta_S[v0 + kD], k < n, S of
        sum 0 and size n; consume(i0, vals) receives blocks of outputs.  exact
        = False drops the per-target P_i and the constant 1/psi_{-c} (the
        outputs are then right up to units, for the final shift)."""
        C, P, D, N = self.C, self.P, self.D, self.C.N
        n = len(T)
        c = -(n * v0 + D * n * (n - 1) // 2)
        assert c != 0
        delta = w0 - v0
        # u_k = T_k / R_k, R_k = F_k F_{n-1-k} (-1)^{n-1-k}
        u = []
        for k in range(n):
            r = C.mul(self.IF[k], self.IF[n - 1 - k])
            if (n - 1 - k) & 1:
                r = (-r) % N
            u.append(C.mul(r, T[k]))
        if exact:
            ipc = C.inv_batch([P.single(-c)])[0]
            u = [C.mul(x, ipc) for x in u]
        if Mb is None:
            Mb = M
        # a(d) = psi_{delta + dD}, d from -(n-1); b(d) = psi_{delta - c + dD}
        off = -c // D if c % D == 0 else None
        for i0 in range(0, M, Mb):
            m = min(Mb, M - i0)
            L = n + m - 1
            e = delta + (i0 - (n - 1)) * D
            if off is not None and off >= 0:
                a, ia = P.prog(e, D, L + off, want_inv=True)
                bb = a[off:off + L]
            else:
                a, ia = P.prog(e, D, L, want_inv=True)
                bb = P.prog(e - c, D, L)
            ker = [C.mul(bb[d], ia[d]) for d in range(L)]
            # middle product: y_i = sum_k u_k ker[i - k + n - 1]
            y = [sum(u[k] * ker[i - k + n - 1] for k in range(n)) % N for i in range(m)]
            if exact:
                # P_i = prod_{j<n} a(i - j) (a index i - j + n - 1)
                Pi = 1
                for j in range(n):
                    Pi = C.mul(Pi, a[n - 1 - j])
                for i in range(m):
                    if i > 0:
                        Pi = C.mul(C.mul(Pi, a[i + n - 1]), ia[i - 1])
                    y[i] = C.mul(y[i], Pi)
            consume(i0, y)

    # ---- the build of Theta_Z on the home window ----
    def build(self):
        C, P, D, h, N = self.C, self.P, self.D, self.h, self.C.N
        T, k0, n = None, 0, 1
        for s, f in summands(D):
            n2 = n * f
            k0n = window(n2)
            sign = -1 if n % 2 else 1         # Theta_S[-v] = sign Theta_S[v]
            newT = [1] * n2
            for ai in range(1, f + 1):
                a = s * (2 * ai - f - 1)
                if a < 0:
                    continue
                if a == 0:
                    # Theta_S on the new window's giant steps
                    vals = self.get_home(T, k0, k0n, n2, sign)
                    newT = [C.mul(x, y) for x, y in zip(newT, vals)]
                else:
                    # Theta_S[g - a] Theta_S[g + a], g = (2k+1)h: two shifts
                    for sg in (-1, 1):
                        w0 = (2 * k0n + 1) * h + sg * a

                        def mulin(i0, y, newT=newT):
                            for i, v in enumerate(y):
                                newT[i0 + i] = C.mul(newT[i0 + i], v)

                        if T is None:
                            mulin(0, P.prog(w0, D, n2))
                        else:
                            self.shift(T, (2 * k0 + 1) * h, w0, n2, mulin,
                                       exact=True, Mb=max(1, n2 // 3))
            T, k0, n = newT, k0n, n2
        self.T, self.k0 = T, k0
        return T, k0

    def get_home(self, T, k0, kstart, cnt, sign):
        """Theta_S[(2k+1)h], k = kstart .. kstart+cnt-1, from the home window
        (k0, T) by symmetry (k -> -1-k) and an extension shift."""
        C, P, D, h, N = self.C, self.P, self.D, self.h, self.C.N
        if T is None:
            return P.prog((2 * kstart + 1) * h, D, cnt)
        n = len(T)
        rbeg = k0 + n
        idx = []
        for k in range(kstart, kstart + cnt):
            r, sg = (k, 1) if k >= k0 else (-1 - k, sign)
            assert r >= k0
            idx.append((r, sg))
        rmax = max(r for r, _ in idx)
        ext = []
        if rmax >= rbeg:
            store = [0] * (rmax - rbeg + 1)

            def put(i0, y):
                store[i0:i0 + len(y)] = y

            self.shift(T, (2 * k0 + 1) * h, (2 * rbeg + 1) * h, rmax - rbeg + 1, put)
            ext = store
        out = []
        for r, sg in idx:
            v = T[r - k0] if r < rbeg else ext[r - rbeg]
            out.append(v if sg > 0 else (-v) % N)
        return out

    # ---- the whole stage 2 ----
    def stage2(self, m0, m1, l):
        """acc = prod_{m in [m0, m1]} Theta_Z[(2m+1)h], up to units: home
        window values for m < k0 + n, then the final shift in blocks of
        l - n + 1 giant steps (single-progression kernel, P_i dropped)."""
        C, P, D, h, N = self.C, self.P, self.D, self.h, self.C.N
        T, k0 = self.build()
        n = len(T)
        acc = 1
        for m in range(m0, min(m1 + 1, k0 + n)):
            acc = C.mul(acc, T[m - k0])
        ms = max(m0, k0 + n)
        if ms <= m1:
            box = [acc]

            def mul_all(i0, y):
                for v in y:
                    box[0] = C.mul(box[0], v)

            self.shift(T, (2 * k0 + 1) * h, (2 * ms + 1) * h, m1 + 1 - ms, mul_all,
                       exact=False, Mb=l - n + 1)
            acc = box[0]
        return acc


# ---------------------------------------------------------------- tests

def rand_curve(N, rng):
    while True:
        A = rng.randrange(3, N - 3)
        x0 = rng.randrange(2, N - 2)
        d = (x0 ** 3 + A * x0 * x0 + x0) % N
        if gcd(d, N) == 1 and gcd(A * A - 4, N) == 1:
            return A, x0


def test_ident():
    rng = random.Random(1)
    N = (1 << 61) - 1
    A, x0 = rand_curve(N, rng)
    X, Y, a, b = mont_to_weier(N, A, x0)
    C = Ctx(N)
    P = Psi(C, X, Y, a, b)
    f = psi_naive(X, Y, a, b, N, 4000)
    for k in list(range(-30, 60)) + [997, 1024, 3999]:
        assert P.single(k) == f(k), k
    # I2 and the chained progressions
    for (e, s, L) in [(7, 30, 50), (-401, 210, 300), (11, 6, 700), (5, 2, 1200)]:
        ref = [f(e + j * s) for j in range(L)]
        assert P.prog(e, s, L) == ref
        out, inv = P.prog(e, s, L, want_inv=True)
        assert all(o * i % N == 1 for o, i in zip(out, inv))
        assert P.prog(e, s, L, nch=7) == ref
    # I1: x(mQ) - x(jQ) = -psi_{m+j} psi_{m-j} / (psi_m^2 psi_j^2), x = X -
    # phi_k/psi_k^2 with phi_k = x psi_k^2 - psi_{k+1} psi_{k-1}
    def xk(k):
        return (X - f(k + 1) * f(k - 1) * pow(f(k) ** 2, -1, N)) % N
    for (m, j) in [(10, 3), (37, 20), (100, 1)]:
        lhs = (xk(m) - xk(j)) % N
        rhs = (-f(m + j) * f(m - j) * pow(f(m) ** 2 * f(j) ** 2, -1, N)) % N
        assert lhs == rhs
    # Z represents the units mod D, symmetric, and the sumset is right
    for D in [6, 30, 210, 2310, 30030]:
        Z = zset(D)
        assert sorted(Z) == sorted(-z for z in Z)
        h = D // 2
        assert sorted((h - z) % D for z in Z) == [u for u in range(D) if gcd(u, D) == 1]
    print("identities: ok")


def test_algo():
    rng = random.Random(2)
    N = (1 << 61) - 1
    for D in [6, 30, 210, 2310]:
        A, x0 = rand_curve(N, rng)
        X, Y, a, b = mont_to_weier(N, A, x0)
        C = Ctx(N)
        P = Psi(C, X, Y, a, b)
        E = EDS(C, P, D)
        h = D // 2
        Z = zset(D)
        f = psi_naive(X, Y, a, b, N, 0)
        T, k0 = E.build()
        n = len(T)
        for i, k in enumerate(range(k0, k0 + n)):
            ref = 1
            for z in Z:
                ref = ref * P.single((2 * k + 1) * h - z) % N
            assert T[i] == ref, (D, k)
        # exact shift onto later giant steps
        out = []
        E.shift(T, (2 * k0 + 1) * h, (2 * (k0 + n + 3) + 1) * h, 2 * n + 5,
                lambda i0, y: out.extend(y), exact=True, Mb=n + 1)
        for i, v in enumerate(out):
            k = k0 + n + 3 + i
            ref = 1
            for z in Z:
                ref = ref * P.single((2 * k + 1) * h - z) % N
            assert v == ref, (D, k)
        print("build + shift D = %d (phi %d): ok, %d mulmods" % (D, n, C.nmul))


def order_mod_p(p, A, x0, bound):
    """order of the twist point (x0, 1) mod p (brute force on x-only
    multiples up to bound), or None"""
    X, Y, a, b = mont_to_weier(p, A % p, x0 % p)
    # affine Weierstrass arithmetic mod p
    def add(P1, P2):
        if P1 is None:
            return P2
        if P2 is None:
            return P1
        (x1, y1), (x2, y2) = P1, P2
        if x1 == x2:
            if (y1 + y2) % p == 0:
                return None
            lam = (3 * x1 * x1 + a) * pow(2 * y1, -1, p) % p
        else:
            lam = (y2 - y1) * pow(x2 - x1, -1, p) % p
        x3 = (lam * lam - x1 - x2) % p
        return (x3, (lam * (x1 - x3) - y1) % p)
    Q, R = (X, Y), (X, Y)
    for k in range(1, bound + 1):
        if R is None:
            return k
        R = add(R, Q)
    return None


def factor_small(o):
    fs, q = [], 2
    while q * q <= o:
        while o % q == 0:
            fs.append(q)
            o //= q
        q += 1
    if o > 1:
        fs.append(o)
    return fs


def test_plant(ncases=40):
    """N = p q, p ~ 2^16: points whose order mod p is a prime l; the stage 2
    for (B1, B2] must find p iff B1 < l <= B2 (or l | an index it inverts)."""
    rng = random.Random(3)
    q = (1 << 61) - 1
    hits = misses = fp = 0
    for t in range(ncases):
        p = rng.choice([65521, 65537, 65519, 65497, 65479, 65449, 65447, 65437])
        N = p * q
        while True:     # a point of prime order mod p (as after stage 1)
            A, x0 = rand_curve(N, rng)
            o = order_mod_p(p, A, x0, 2 * p + 1000)
            if o is not None and o > 300 and len(factor_small(o)) == 1:
                break
        X, Y, a, b = mont_to_weier(N, A, x0)
        C = Ctx(N)
        P = Psi(C, X, Y, a, b)
        # the stage 2 finds p iff some covered unit is a multiple of the
        # order o of Q mod p (or an inversion reveals p)
        D = rng.choice([30, 210, 2310])
        h = D // 2
        Z = zset(D)
        zmax = max(Z)
        E = EDS(C, P, D)
        B1 = rng.randrange(max(100, o // 2), o + 50)
        B2 = rng.randrange(B1 + 50, int(1.3 * o) + 100)
        m0 = max(0, (B1 - zmax - h) // (2 * h))
        m1 = -(-(B2 + zmax - h) // (2 * h))
        l2 = 1
        while l2 < E.phi + 8:
            l2 *= 2
        acc = E.stage2(m0, m1, 2 * l2)
        g = gcd(acc * C.found % N, N)
        covered = set()
        for m in range(m0, m1 + 1):
            for z in Z:
                covered.add(abs((2 * m + 1) * h - z))
        # p must be found if a covered unit is a multiple of o
        expect = any(u % o == 0 for u in covered if u)
        got = (g % p == 0)
        if expect and not got:
            misses += 1
            print("MISS", p, o, D, B1, B2)
        elif expect:
            hits += 1
        elif got:
            fp += 1     # found through an inversion or a zero elsewhere: fine
            if C.found % p != 0:
                print("extra find not from an inversion:", p, o, D, B1, B2)
    print("planted: %d expected finds all found, %d misses, %d extra finds"
          % (hits, misses, fp))
    assert misses == 0


if __name__ == "__main__":
    what = sys.argv[1] if len(sys.argv) > 1 else "all"
    if what in ("ident", "all"):
        test_ident()
    if what in ("algo", "all"):
        test_algo()
    if what in ("plant", "all"):
        test_plant(int(sys.argv[2]) if len(sys.argv) > 2 else 40)
