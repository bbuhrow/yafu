#!/usr/bin/env python3
"""
Benchmark yafu's vectorized P+/-1 (8 Lucas bases, FFT stage 2 with
automatic B2) against GMP-ECM's P-1, as a function of B1 and input size.

Run from the yafu directory (or pass --yafu), e.g. in WSL:

    python3 tools/bench_ppm1.py
    python3 tools/bench_ppm1.py --sizes 100 150 200 --b1 150e3 1e6 3.75e6 \
        --mem 256 --reps 2 --csv ppm1_bench.csv

For each (size, B1) it runs, on a random balanced semiprime of that size
(no P-1/P+1-smooth factor, so nothing is found and the full work is timed):

  gmp   pm1() with -novecppm1: GMP-ECM P-1, GMP-ECM default B2
  vec   pm1() with -vecppm1_fft 2: vec P+/-1, FFT stage 2, B2 chosen
        from the stage-2 memory limit (-avxecm_stg2mem, --mem)
  pp1   (with --pp1) pp1() one base: GMP-ECM P+1, for reference

and reports stage 1 / stage 2 / total seconds, B2, and the estimated
probability of finding a prime factor of --digits digits:

  P-1 (gmp):    G(p-1 is (B1,B2)-semismooth)
  vec P+/-1:    each of p-1, p+1 covered in stage 1 and stage 2 with
                probability 1 - 2^-8 (8 independent bases), so
                P = 1 - (1 - c G)^2, c = 1 - 2^-8
  P+1 (pp1):    one base: p-1 or p+1 with probability 1/2 each, P = G

G uses Dickman's rho on an integer of the size of p, divided by
--smooth-bonus (default 12: p-1 and p+1 are even, and divisible by 3 a
third of the time, etc.; the same for every method, so the ratios are
what matter).  "eff" is probability per second, relative to gmp P-1.
"""

import argparse
import math
import os
import random
import re
import subprocess
import sys
import time

# ---------------------------------------------------------------- numbers

def is_prp(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41):
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def rand_prime(bits, rng):
    while True:
        x = rng.getrandbits(bits) | (1 << (bits - 1)) | 1
        if is_prp(x):
            return x


def semiprime(digits, rng):
    bits = int(round(digits * math.log2(10)))
    a = bits // 2
    return rand_prime(a, rng) * rand_prime(bits - a, rng)

# ---------------------------------------------------------- probability

_RHO_STEP = 0.01
_rho_tab = None


def _rho_table(umax=40.0):
    # rho(u) = 1 on [0,1]; rho'(u) = -rho(u-1)/u, trapezoid on a fine grid
    global _rho_tab
    if _rho_tab is not None and len(_rho_tab) * _RHO_STEP > umax:
        return _rho_tab
    n = int(umax / _RHO_STEP) + 2
    k = int(round(1.0 / _RHO_STEP))
    r = [1.0] * n
    for i in range(k + 1, n):
        u0 = (i - 1) * _RHO_STEP
        u1 = i * _RHO_STEP
        f0 = r[i - 1 - k] / u0
        f1 = r[i - k] / u1
        r[i] = r[i - 1] - 0.5 * _RHO_STEP * (f0 + f1)
        if r[i] < 0:
            r[i] = 0.0
    _rho_tab = r
    return r


def rho(u):
    if u <= 1.0:
        return 1.0
    r = _rho_table(max(40.0, u + 2))
    x = u / _RHO_STEP
    i = int(x)
    if i + 1 >= len(r):
        return 0.0
    f = x - i
    return r[i] * (1 - f) + r[i + 1] * f


def semismooth(lnN, B1, B2):
    """P(N is B1-smooth except for one prime in (B1, B2])."""
    a = math.log(B1) / lnN
    b = math.log(B2) / lnN
    if a >= 1.0:
        return 1.0
    p = rho(1.0 / a)
    if b > a:
        steps = 400
        h = (min(b, 1.0) - a) / steps
        s = 0.0
        for i in range(steps + 1):
            t = a + i * h
            w = 0.5 if i in (0, steps) else 1.0
            s += w * rho((1.0 - t) / a) / t
        p += s * h
    return min(p, 1.0)


def prob(method, digits, B1, B2, bonus):
    lnN = digits * math.log(10) - math.log(bonus)
    G = semismooth(lnN, B1, B2)
    if method == 'vec':
        c = 1.0 - 2.0 ** -8
        return 1.0 - (1.0 - c * G) ** 2
    return G

# ------------------------------------------------------------- running

def run_yafu(yafu, expr, args, timeout):
    t0 = time.time()
    p = subprocess.run([yafu] + args, input=expr + "\n", text=True,
                       capture_output=True, timeout=timeout)
    wall = time.time() - t0
    return p.stdout + p.stderr, wall


def parse_gmp(out):
    # GMP-ECM verbose: "Using B1=..., B2=...", "Step 1 took Nms", "Step 2 took Nms"
    r = {}
    m = re.search(r'B2=(\d+)', out)
    r['B2'] = float(m.group(1)) if m else float('nan')
    s = re.findall(r'Step (\d) took (\d+)ms', out)
    r['s1'] = sum(int(ms) for st, ms in s if st == '1') / 1000.0
    r['s2'] = sum(int(ms) for st, ms in s if st == '2') / 1000.0
    r['found'] = 'found' in out and 'factor =' in out
    return r


def parse_vec(out):
    r = {}
    m = re.search(r'vec P\+/-1 stage 1 took ([\d.]+) seconds', out)
    r['s1'] = float(m.group(1)) if m else float('nan')
    m = re.search(r'vec P\+/-1 took ([\d.]+) seconds', out)
    tot = float(m.group(1)) if m else float('nan')
    r['s2'] = tot - r['s1']
    m = re.search(r'FFT stage 2: B2 = (\d+)', out)
    r['B2'] = float(m.group(1)) if m else float('nan')
    m = re.search(r'FFT stage 2: ([\d.]+) MB/thread', out)
    r['mb'] = float(m.group(1)) if m else float('nan')
    r['fft'] = 'FFT stage 2 unavailable' not in out and m is not None
    r['found'] = 'found' in out and 'factor =' in out
    return r


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--yafu', default='./yafu')
    ap.add_argument('--sizes', type=int, nargs='+', default=[100, 150, 200, 250])
    ap.add_argument('--b1', type=float, nargs='+',
                    default=[5e4, 1.5e5, 5e5, 1e6, 3.75e6, 1.5e7])
    ap.add_argument('--mem', type=float, default=None,
                    help='-avxecm_stg2mem (MB per thread) for the vec FFT stage 2')
    ap.add_argument('--reps', type=int, default=1, help='inputs per (size, B1)')
    ap.add_argument('--digits', type=float, nargs='+', default=[25, 30, 35],
                    help='factor sizes for the probability columns')
    ap.add_argument('--smooth-bonus', type=float, default=12.0)
    ap.add_argument('--pp1', action='store_true', help='also time GMP-ECM P+1 (one base)')
    ap.add_argument('--seed', type=int, default=1)
    ap.add_argument('--timeout', type=float, default=3600)
    ap.add_argument('--csv', default=None)
    a = ap.parse_args()

    if not os.path.exists(a.yafu):
        sys.exit("yafu binary not found: %s (run from the yafu directory or pass --yafu)" % a.yafu)

    rng = random.Random(a.seed)
    common = ['-v', '-v', '-v']
    vecargs = ['-vecppm1_fft', '2']
    if a.mem is not None:
        vecargs += ['-avxecm_stg2mem', str(a.mem)]

    methods = [('gmp', ['-novecppm1'], 'pm1', parse_gmp),
               ('vec', vecargs, 'pm1', parse_vec)]
    if a.pp1:
        methods.append(('pp1', [], 'pp1', parse_gmp))

    rows = []
    hdr = ("%-4s %-8s %-4s %8s %8s %8s %10s %7s" % ("C", "B1", "meth", "stg1", "stg2", "total", "B2", "MB")
           + "".join(" %7s %5s" % ("P%g" % d, "eff") for d in a.digits))
    print(hdr)
    print("-" * len(hdr))
    for size in a.sizes:
        inputs = [semiprime(size, rng) for _ in range(a.reps)]
        for B1 in a.b1:
            B1i = int(B1)
            res = {}
            for name, extra, fn, parse in methods:
                acc = {'s1': 0.0, 's2': 0.0, 'B2': 0.0, 'mb': float('nan'), 'found': False}
                for n in inputs:
                    expr = "%s(%d)" % (fn, n)
                    b1opt = '-B1pm1' if fn == 'pm1' else '-B1pp1'
                    out, wall = run_yafu(a.yafu, expr, common + [b1opt, str(B1i)] + extra,
                                         a.timeout)
                    r = parse(out)
                    acc['s1'] += r['s1'] / a.reps
                    acc['s2'] += r['s2'] / a.reps
                    acc['B2'] = r['B2']
                    acc['mb'] = r.get('mb', float('nan'))
                    acc['found'] |= r['found']
                    if name == 'vec' and not r.get('fft', True):
                        print("  note: FFT stage 2 unavailable at C%d B1=%d; vec ran GMP-ECM stage 2"
                              % (size, B1i))
                acc['tot'] = acc['s1'] + acc['s2']
                acc['P'] = [prob('vec' if name == 'vec' else 'one', d, B1, acc['B2'],
                                 a.smooth_bonus) for d in a.digits]
                res[name] = acc

            for name, *_ in methods:
                r = res[name]
                line = "%-4d %-8.3g %-4s %8.3f %8.3f %8.3f %10.3g %7.1f" % (
                    size, B1, name, r['s1'], r['s2'], r['tot'], r['B2'], r['mb'])
                for i, d in enumerate(a.digits):
                    g = res['gmp']
                    eff = (r['P'][i] / r['tot']) / (g['P'][i] / g['tot']) \
                        if (r['tot'] > 0 and g['tot'] > 0 and g['P'][i] > 0) else float('nan')
                    line += " %7.2e %5.2f" % (r['P'][i], eff)
                if r['found']:
                    line += "  (factor found: input was smooth, timing partial)"
                print(line)
                rows.append([size, B1i, name, r['s1'], r['s2'], r['tot'], r['B2'], r['mb']]
                            + r['P'])
            sys.stdout.flush()

    if a.csv:
        with open(a.csv, 'w') as f:
            f.write("digits,B1,method,stg1_s,stg2_s,total_s,B2,mb_per_thread,"
                    + ",".join("P%g" % d for d in a.digits) + "\n")
            for r in rows:
                f.write(",".join(str(x) for x in r) + "\n")
        print("wrote", a.csv)


if __name__ == '__main__':
    main()
