"""
EDS stage 2 (no Brent-Suyama) vs the FFT stage 2 with Brent-Suyama, each
with its automatic B2 (-avxecm_stg2 2): time per factor.

  python eds_vs_bs.py yafu.exe ecm_prob.exe N B1 MB [digits ...]

Runs one batch of 8 curves with each continuation (same sigma, so the same
stage 1), parses the chosen B2 / Brent-Suyama polynomial / pairs and the
measured stage times, and evaluates the success probability per curve with
the ecm_prob model (the one yafu's t-level accounting uses; build the
driver with  gcc -O2 -DECMPROB_MAIN -Iinclude factor/gmp-ecm/ecm_prob.c -lm).
Curve family: twisted Edwards (iv), yafu's default.  Prints one line per
factor size: P for FFT+BS, FFT without BS at the same B2 (the BS share),
EDS, and the time per factor of EDS relative to FFT+BS, with T1 the mean
of the two runs' stage 1 times (identical work).
"""
import re
import subprocess
import sys


def run(yafu, N, B1, mb, eds):
    args = [yafu, "ecm(%s,8)" % N, "-B1ecm", str(B1), "-sigma", "1000", "-v", "-v",
            "-threads", "1", "-avxecm_stg2", "2", "-avxecm_stg2mem", str(mb)]
    args.append("-avxecm_eds" if eds else "-avxecm_fft")
    out = subprocess.run(args, capture_output=True, text=True, timeout=3600).stdout
    r = {"T1": float(re.search(r"Stage 1 took ([\d.]+)", out).group(1)),
         "T2": float(re.search(r"Stage 2 \((?:FFT|EDS)\) took ([\d.]+)", out).group(1)),
         "S": 0, "nr": 0.0}
    if eds:
        m = re.search(r"EDS stage 2: B2 = (\d+), D = (\d+), phi\(D\) = (\d+).*transform (\d+)", out)
        r["B2"] = int(m.group(1))
        r["cfg"] = "D=%s phi=%s l=%s" % (m.group(2), m.group(3), m.group(4))
    else:
        m = re.search(r"FFT stage 2: B2 = (\d+), D = (\d+), dF = (\d+) \((\d+) baby roots\), "
                      r"(\d+) block", out)
        r["B2"] = int(m.group(1))
        dF, nb, blocks = int(m.group(3)), int(m.group(4)), int(m.group(5))
        r["nr"] = float(nb) * blocks * dF
        r["cfg"] = "D=%s dF=%d blocks=%d" % (m.group(2), dF, blocks)
        b = re.search(r"Brent-Suyama with (x\^S|Dickson D_S\(x, -1\)) of degree (\d+)", out)
        if b:
            d = int(b.group(2))
            r["S"] = d if b.group(1) == "x^S" else -d
    m = re.search(r"([\d.]+) MB/thread", out)
    r["mb"] = float(m.group(1)) if m else 0.0
    return r


def prob(ecmprob, B1, B2, S, nr, digits):
    out = subprocess.run([ecmprob, "prob", "iv", str(B1), str(B2), str(S), "%.0f" % nr, "1",
                          str(digits)], capture_output=True, text=True).stdout
    return float(out.strip())


def bsname(S):
    if abs(S) <= 1:
        return "none"
    return ("D_%d" % -S) if S < 0 else ("x^%d" % S)


def main():
    yafu, ecmprob, N, B1, mb = sys.argv[1:6]
    B1 = int(float(B1))
    digs = [int(x) for x in sys.argv[6:]] or [30, 35, 40]
    f = run(yafu, N, B1, mb, False)
    e = run(yafu, N, B1, mb, True)
    T1 = 0.5 * (f["T1"] + e["T1"])
    print("%d-digit N, B1 %g, limit %s MB: T1 %.3f s" % (len(N), B1, mb, T1))
    print("  FFT+BS: B2 %.3g, %s, BS %s, T2 %.3f s (T2/T1 %.2f), %.1f MB"
          % (f["B2"], f["cfg"], bsname(f["S"]), f["T2"], f["T2"] / T1, f["mb"]))
    print("  EDS:    B2 %.3g, %s, T2 %.3f s (T2/T1 %.2f), %.1f MB"
          % (e["B2"], e["cfg"], e["T2"], e["T2"] / T1, e["mb"]))
    print("  digits  P(FFT+BS)   BS gain   P(EDS)    P EDS/FFT+BS  time/factor EDS/FFT+BS")
    for d in digs:
        pf = prob(ecmprob, B1, f["B2"], f["S"], f["nr"], d)
        p0 = prob(ecmprob, B1, f["B2"], 0, 0, d)
        pe = prob(ecmprob, B1, e["B2"], 0, 0, d)
        tf = (T1 + f["T2"]) / pf
        te = (T1 + e["T2"]) / pe
        print("  p%-5d  %.4g  %+6.2f%%   %.4g   %6.3f        %6.3f"
              % (d, pf, 100.0 * (pf / p0 - 1.0), pe, pe / pf, te / tf))
    sys.stdout.flush()


if __name__ == "__main__":
    main()
