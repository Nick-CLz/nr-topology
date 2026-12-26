#!/usr/bin/env python3
"""S6-consistency: where do the minima quoted in Section 10 (Experiments) lie relative to the range that is
already covered by Theorem thm:convex / Proposition prop:small?

Parts 1-3 are FLOAT64 ONLY (same formulas and the same grids as code/scout_global.py and code/scout_regimes.py,
re-implemented here on top of the trusted helper code/nrcore.py): NUMERICAL EVIDENCE, not a proof.
Part 4 is exact (Fractions): a sanity check of the elementary bound, proved in the report, which shows that the
lower bound of mechanism (b) is positive whenever e^D >= 3.

For every pair (y_1, y_2) of the two grids of Section 10 the pair is put into one of three classes:
  A  e^{2 y_2} >= X_n                         positivity of V_0 and of Omega is a THEOREM (thm:convex + lem:convex;
                                              Omega = sum_{j != n} Delta_j K_j >= Delta_1 > 0, because the j = n
                                              term of the Abel summation is Delta_n K_n = F_n)
  B  not A, but covered by prop:small         (n <= 7: all pairs; 8 <= n <= 20: e^{2 y_2} >= ceil(n^3/16))
  C  the open range
and the minimum of V_0/(cosh mD - 1) resp. Omega/(cosh mD - 1) over the angles theta = 2 pi p/(8n) is reported
per class, together with the limit value T_n/(n-1)^2 of (eq:Tn).

Part 3 tests the sentence of mechanism (b): the trivial lower bound cosh(mD) - 2 sum_k c_k cosh L_k is positive
"for instance whenever e^D >= 3".

Usage:  python3 S6-consistency_open_range.py
"""
import os
import sys
import time
from fractions import Fraction
from math import ceil

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, os.pardir))
import nrcore as nc  # noqa: E402  (trusted helper, one directory up)


def X_thm(n):
    """X_n of (eq:Xn), exact."""
    return Fraction(1) if n == 3 else Fraction((n - 1) * (3 * n * n - 13 * n + 16), 4)


def T_over(n):
    """T_n/(n-1)^2 of (eq:Tn), exact rational -> float."""
    m = n - 1
    T = Fraction(m * m) + 2 * sum(Fraction((-1) ** k * (n - k), n) * (m - k) ** 2 for k in range(1, m))
    return float(T / (m * m))


def classify(n, y2):
    X = np.exp(2.0 * y2)
    if X >= float(X_thm(n)):
        return 'A'
    if n <= 7:
        return 'B'
    if 8 <= n <= 20 and X >= ceil(Fraction(n ** 3, 16)):
        return 'B'
    return 'C'


def scan(n, base, offs_m, all_pairs, mode):
    """mode 'V': min over theta of V_0/(cosh mD - 1); mode 'O': Omega/(cosh mD - 1)."""
    m = n - 1
    offs = np.asarray(offs_m) / m
    ys = np.unique(np.r_[base, (base[:, None] + offs[None, :]).ravel()])
    psi = nc.log_h(n, ys)
    idx = {float(y): i for i, y in enumerate(ys)}
    k = np.arange(m + 1)
    c = 1 - k / n
    N = 8 * n
    pairs = [(idx[float(yb + o)], idx[float(yb)]) for yb in base for o in offs]
    if all_pairs:
        bi = [idx[float(y)] for y in base]
        pairs += [(bi[a], bi[b]) for a in range(len(bi)) for b in range(a)]
    res = {cl: [0, np.inf, None, 0] for cl in 'ABC'}          # count, min, location, number of negative pairs
    for (i1, i2) in pairs:
        D = m * (ys[i1] - ys[i2])
        L = psi[i1] - psi[i2]
        a = np.zeros(N)
        if mode == 'V':
            a[:m + 1] = c * np.exp(nc.logcosh(L) - nc.logcosh(D))
            a[0] = 1.0
            V = 2 * np.fft.fft(a).real - 1.0                   # V_0 / cosh(mD)
            p = int(np.argmin(V))
            val = V[p] / (-np.expm1(-nc.logcosh(D)))           # V_0 / (cosh(mD) - 1)
        else:
            a[:m + 1] = c * (np.sinh(L / 2) / np.sinh(D / 2)) ** 2 if D < 600 else c * np.exp(np.abs(L) - D)
            a[0] = 1.0
            Om = 2 * np.fft.fft(a).real - 1.0                  # Omega / (cosh(mD) - 1)
            p = int(np.argmin(Om))
            val = Om[p]
        cl = classify(n, ys[i2])
        r = res[cl]
        r[0] += 1
        if val < 0:
            r[3] += 1
        if val < r[1]:
            r[1] = val
            r[2] = (float(ys[i2]), float(D), p * n / N)
    return len(pairs), res


def report(title, ns, base, offs_m, all_pairs, mode):
    print(title)
    for n in ns:
        t0 = time.time()
        tot, res = scan(n, base, offs_m, all_pairs, mode)
        lim = T_over(n)
        print(f"  n = {n}: {tot} pairs;  X_n = {float(X_thm(n)):.6g}  (y_2 >= {0.5 * np.log(float(X_thm(n))):.3f});"
              f"  T_n/(n-1)^2 = {lim:.6e}   [{time.time() - t0:.1f}s]")
        for cl, name in (('A', 'A  thm:convex    '), ('B', 'B  prop:small    '), ('C', 'C  OPEN range    ')):
            cnt, mn, loc, neg = res[cl]
            if cnt == 0:
                print(f"      {name}: 0 pairs")
            else:
                print(f"      {name}: {cnt:5d} pairs, negative: {neg},  min = {mn:.4e} = {mn / lim:9.3f} x limit value,"
                      f"  at (y_2, mD, theta n/(2 pi)) = ({loc[0]:.4g}, {loc[1]:.4g}, {loc[2]:.4g})")


def part3():
    print("Part 3 (mechanism (b)): LB = cosh(mD) - 2 sum_{k=1}^m c_k cosh L_k, normalised by cosh(mD)")
    y2s = np.r_[0.0, np.geomspace(1e-3, 12.0, 56)]
    for n in (3, 4, 8, 19, 100, 607):
        m = n - 1
        k = np.arange(m + 1)
        c = 1 - k / n
        out = []
        for w in (2.0, 2.5, 2.9, 3.0, 4.0, 10.0):
            D = np.log(w)
            ys = np.r_[y2s, y2s + D]
            psi = nc.log_h(n, ys)
            L = psi[len(y2s):] - psi[:len(y2s)]
            coef = c[None, 1:] * np.exp(nc.logcosh(L[:, 1:]) - nc.logcosh(m * D))
            lb = 1.0 - 2.0 * coef.sum(axis=1)
            out.append((w, float(lb.min()), float(y2s[int(np.argmin(lb))])))
        print(f"  n = {n:4d}: " + ";  ".join(f"e^D={w:g}: min LB = {v:+.3e} (y_2={y:.3g})" for w, v, y in out))
    print("  (limit y_2 -> infinity, n -> infinity: LB/cosh(mD) -> 1 - 2/(e^D - 1), which is 0 at e^D = 3)")


def part4():
    """EXACT (Fractions).  Claim proved in the report: for w = e^D >= 3 and n >= 3,
        LB_inf(w) := cosh(mD) - 2 sum_{k=1}^m c_k cosh((m-k)D)  >  (w^(m-1) - 9/4)/n  >  0.
    Since 0 <= L_k <= (m-k)D by (eq:deltabounds), LB >= LB_inf for every y_2 >= 0, so V_0 > 0 whenever e^D >= 3."""
    print("Part 4 (EXACT rationals): LB_inf(w) > (w^(m-1) - 9/4)/n > 0 for w >= 3")
    bad = 0
    tested = 0
    worst = None
    for n in list(range(3, 61)) + [100, 200]:
        m = n - 1
        for w in (Fraction(3), Fraction(301, 100), Fraction(7, 2), Fraction(5), Fraction(10), Fraction(100)):
            lb = (w ** m + w ** (-m)) / 2 - sum(Fraction(n - k, n) * (w ** (m - k) + w ** (-(m - k)))
                                                for k in range(1, m + 1))
            bound = (w ** (m - 1) - Fraction(9, 4)) / n
            tested += 1
            if not (lb > bound > 0):
                bad += 1
            ratio = float(lb / bound)
            if worst is None or ratio < worst[0]:
                worst = (ratio, n, w)
    print(f"  {tested} pairs (n, w) with 3 <= n <= 60 or n in (100, 200), w in (3, 3.01, 3.5, 5, 10, 100): violations = {bad};"
          f"  smallest LB_inf/bound = {worst[0]:.4f} at n = {worst[1]}, w = {worst[2]}")
    # the statement is sharp in w: at w = 29/10 the limit bound is negative for large n
    n, w = 100, Fraction(29, 10)
    m = n - 1
    lb = (w ** m + w ** (-m)) / 2 - sum(Fraction(n - k, n) * (w ** (m - k) + w ** (-(m - k))) for k in range(1, m + 1))
    print(f"  control: n = 100, w = 29/10: LB_inf < 0: {lb < 0}")
    return bad == 0


if __name__ == '__main__':
    t0 = time.time()
    baseV = np.r_[0.0, np.geomspace(1e-3, 12.0, 56)]
    offsV = [0.003, 0.01, 0.03, 0.1, 0.3, 1.0, 2.0, 4.0, 8.0, 16.0, 32.0, 64.0]
    report("Part 1: V_0/(cosh mD - 1), grid of the paragraph 'Positivity of V_0' (2280 pairs, 8n angles)",
           (19, 100, 606, 607, 608), baseV, offsV, True, 'V')
    baseO = np.r_[0.0, np.geomspace(1e-2, 10.0, 40)]
    offsO = [0.01, 0.03, 0.1, 0.3, 1.0, 2.0, 4.0, 8.0, 16.0, 32.0]
    report("Part 2: Omega/(cosh mD - 1), grid of the paragraph 'Positivity of Omega' (410 pairs, 8n angles)",
           (4, 19, 100, 607), baseO, offsO, False, 'O')
    part3()
    ok4 = part4()
    print(f"done in {time.time() - t0:.1f}s  (Parts 1-3 float64: numerical evidence; Part 4 exact)")
    sys.exit(0 if ok4 else 1)
