#!/usr/bin/env python3
"""S2-small-n_endtoend.py -- referee S2-small-n: does Proposition prop:small (a) deliver what it says?

End-to-end numerical test (mpmath, dps 30; NUMERICAL EVIDENCE, the proof is the exact certificate) of the chain
   certificate  ->  PC(n) as in Definition def:PC  ->  (eq:pairpos) for phi = f at every H >= 0  (thm:transfer),
for n = 3..7, with everything computed from the DEFINITIONS, not from the h_k-reduction:
   f_k(r)  = sum_b m!/(b!(b+k)!(m-2b-k)!) r^(2b+k) (H+1+r^2)^(m-2b-k)                (eq:fk)
   K(r,R,th) = 1 + 2 sum_k c_k f_k(r)/f_k(R) cos(k th),   V_H(r,s,th) = (s^(2m) K(r,s,th) + r^(2m) K(s,r,th))/(2 (rs)^m).
Tests
 (1) V_H(r,s,th) > 0 for r != s: random radii (log-uniform in [1e-3, 1e3]), H in {0, 1e-3, 0.1, 1, 10, 1e3}, th at
     all Fejer zeros 2 pi l/n, at 0, and at random angles; including the delicate pairs s = 1/r (H = 0),
     r/s = 1 + 1e-6, r or s = 1, r or s = sqrt(H+1).
 (2) the identity eq:transfer and the bound V_0(e^{Y(r)}, e^{Y(s)}, th) >= Delta_1 > 0 (Y(r) != Y(s)), with the
     second differences Delta_j >= 0 for all j (sequence of Theorem thm:convex at the mapped radii).
 (3) Delta_j >= 0 and Delta_1 > 0 on a grid of (y_2, D) with y_2 = 0 included, n = 3..7 (and the first failure n = 8).
Usage: python3 S2-small-n_endtoend.py
"""
import random
from math import comb, factorial

import mpmath as mp

mp.mp.dps = 30


def f_vals(m, H, r):
    """[f_0(r), ..., f_m(r)] from the finite sum in eq:fk."""
    out = []
    A = H + 1 + r * r
    for k in range(m + 1):
        s = mp.mpf(0)
        for b in range((m - k) // 2 + 1):
            s += mp.mpf(factorial(m)) / (factorial(b) * factorial(b + k) * factorial(m - 2 * b - k)) \
                * r ** (2 * b + k) * A ** (m - 2 * b - k)
        out.append(s)
    return out


def V_def(n, H, r, s, th):
    m = n - 1
    fr = f_vals(m, H, r)
    fs = f_vals(m, H, s)
    Krs = 1 + 2 * mp.fsum((1 - mp.mpf(k) / n) * fr[k] / fs[k] * mp.cos(k * th) for k in range(1, m + 1))
    Ksr = 1 + 2 * mp.fsum((1 - mp.mpf(k) / n) * fs[k] / fr[k] * mp.cos(k * th) for k in range(1, m + 1))
    return (s ** (2 * m) * Krs + r ** (2 * m) * Ksr) / (2 * (r * s) ** m)


def h_vals(m, y):
    return [mp.fsum(comb(m, b) * comb(m, b + k) * mp.exp((2 * b + k - m) * y) for b in range(m - k + 1))
            for k in range(m + 1)]


def seq_d(n, y1, y2):
    m = n - 1
    h1 = h_vals(m, y1)
    h2 = h_vals(m, y2)
    d = [mp.cosh(m * (y1 - y2))] + [(1 - mp.mpf(k) / n) * mp.cosh(mp.log(h1[k] / h2[k])) for k in range(1, m + 1)]
    return d + [mp.mpf(0), mp.mpf(0)]


def main():
    rng = random.Random(2026)
    print("(1),(2): V_H from the definition, n = 3..7")
    for n in range(3, 8):
        m = n - 1
        cnt = 0
        minV = None
        min_ratio = None
        max_id_err = mp.mpf(0)
        minD = None
        for H in (0, mp.mpf("1e-3"), mp.mpf("0.1"), 1, 10, 1000):
            H = mp.mpf(H)
            pairs = []
            for _ in range(40):
                r = mp.mpf(10) ** rng.uniform(-3, 3)
                s = mp.mpf(10) ** rng.uniform(-3, 3)
                pairs.append((r, s))
            for _ in range(8):
                r = mp.mpf(10) ** rng.uniform(-2, 2)
                pairs += [(r, 1 / r), (r, r * (1 + mp.mpf("1e-6"))), (r, mp.mpf(1)), (r, mp.sqrt(H + 1)),
                          (r, (H + 1) / r), (r, (H + 1) / r * (1 + mp.mpf("1e-5")))]
            for (r, s) in pairs:
                if r == s:
                    continue
                Yr = mp.acosh((H + 1 + r * r) / (2 * r))
                Ys = mp.acosh((H + 1 + s * s) / (2 * s))
                ths = [2 * mp.pi * l / n for l in range(0, n)] + [mp.mpf(rng.uniform(0, 6.283)) for _ in range(4)]
                if abs(Yr - Ys) > mp.mpf(10) ** (-20):
                    y1, y2 = max(Yr, Ys), min(Yr, Ys)
                    d = seq_d(n, y1, y2)
                    dl = [d[j - 1] - 2 * d[j] + d[j + 1] for j in range(1, n + 1)]
                    assert all(v >= -mp.mpf(10) ** (-22) * d[0] for v in dl), (n, H, r, s, dl)
                    assert dl[0] > 0
                    minD = min(minD, dl[0] / (d[0] - 1)) if minD is not None else dl[0] / (d[0] - 1)
                else:
                    dl = None
                for th in ths:
                    V = V_def(n, H, r, s, th)
                    cnt += 1
                    assert V > 0, (n, H, r, s, th, V)
                    scale = mp.cosh(m * mp.log(r / s))
                    if minV is None or V / scale < minV:
                        minV = V / scale
                    # eq:transfer
                    hr = h_vals(m, Yr)
                    hs = h_vals(m, Ys)
                    V0 = mp.cosh(m * (Yr - Ys)) + 2 * mp.fsum((1 - mp.mpf(k) / n) * mp.cosh(mp.log(hr[k] / hs[k])) * mp.cos(k * th)
                                                              for k in range(1, m + 1))
                    bracket = scale - mp.cosh(m * (Yr - Ys))
                    max_id_err = max(max_id_err, abs(V - V0 - bracket) / scale)
                    assert bracket >= -mp.mpf(10) ** (-20) * scale
                    if dl is not None:
                        assert V0 >= dl[0] * (1 - mp.mpf(10) ** (-15)), (n, H, r, s, th)
                        rat = V0 / dl[0]
                        min_ratio = min(min_ratio, rat) if min_ratio is not None else rat
        print("   n=%d: %d evaluations, V_H > 0 always; min V_H/cosh(m log(r/s)) = %s; max rel. error of eq:transfer = %s; "
              "min V_0/Delta_1 = %s; min Delta_1/(cosh mD - 1) = %s" % (
                  n, cnt, mp.nstr(minV, 5), mp.nstr(max_id_err, 3), mp.nstr(min_ratio, 8), mp.nstr(minD, 5)))

    print("(3): grid of (y_2, D), y_2 in {0, 1e-6, 1e-3, .01, .03, .1, .2, .35, .5, .75, 1, 1.5, 2.5, 4}, "
          "D in {1e-8, 1e-5, 1e-3, .01, .03, .1, .3, .6, 1, 2, 4}")
    y2s = [mp.mpf(t) for t in ("0", "1e-6", "1e-3", "0.01", "0.03", "0.1", "0.2", "0.35", "0.5", "0.75", "1", "1.5", "2.5", "4")]
    Ds = [mp.mpf(t) for t in ("1e-8", "1e-5", "1e-3", "0.01", "0.03", "0.1", "0.3", "0.6", "1", "2", "4")]
    mp.mp.dps = 60
    for n in range(3, 9):
        worst = None
        for y2 in y2s:
            for D in Ds:
                d = seq_d(n, y2 + D, y2)
                for j in range(1, n):
                    v = (d[j - 1] - 2 * d[j] + d[j + 1]) / (d[0] - 1)
                    if worst is None or v < worst[0]:
                        worst = (v, j, y2, D)
        print("   n=%d: min_j Delta_j/(cosh mD - 1) over the grid = %s  (j=%d, y_2=%s, D=%s)  -> %s" % (
            n, mp.nstr(worst[0], 6), worst[1], mp.nstr(worst[2], 3), mp.nstr(worst[3], 3),
            "convex on the grid" if worst[0] >= 0 else "NOT convex"))


if __name__ == "__main__":
    main()
