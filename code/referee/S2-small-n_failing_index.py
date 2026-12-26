#!/usr/bin/env python3
"""S2-small-n_failing_index.py -- referee S2-small-n: which second differences fail below the convexity threshold?

Remark rem:sharpconvex of paper/main.tex says: "in all cases examined the failing index is j = 2".
 (i)   EXACT (Fractions, definition of Delta_j): the set {j : Delta_j < 0} at explicit rational points, for
       n = 8..20 at e^{2 y_2} = 1 and for n = 19, 50 at several radii, e^D = 1001/1000.
 (ii)  EXACT: at y_2 = 0,  Delta_j = (D^4/8) * SD_j[c_k kappa_k^2] + O(D^6) for j >= 2, kappa_k = (m^2-k^2)/(2m-1);
       the set of j with negative coefficient, for n = 8, 19, 50, 100, 300, 607, 1200.
 (iii) float64 scan (all j) over a grid of (y_2, D): is there a pair with some Delta_j < 0 but Delta_2 >= 0 ?
       (Is j = 2 at least always AMONG the failing indices?)  Candidates are re-checked with mpmath (dps 40).
 (iv)  mpmath (dps 30): the infinitesimal threshold C_n^* (largest zero of I_2, divided by n^3) for EVERY n in
       8..64: is it increasing in n?  (The paper tested n in {8, 19, 50, 100, 300, 607, 1200}.)

Usage: python3 S2-small-n_failing_index.py
"""
import importlib.util
import os
import sys
from fractions import Fraction
from math import comb

import mpmath as mp
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
import nrcore  # noqa: E402

spec = importlib.util.spec_from_file_location("s2lib", os.path.join(HERE, "S2-small-n_lib.py"))
L = importlib.util.module_from_spec(spec)
spec.loader.exec_module(L)


def delta_exact_fast(n, X, w):
    """Exact Delta_1..Delta_m at e^{2 y_2} = X, e^D = w (Fractions), via p_k (binomial formula; the Laurent-table
    version L.delta_from_definition is used as a cross-check for n <= 20)."""
    m = n - 1
    X = Fraction(X)
    w = Fraction(w)
    d = [(w ** m + w ** (-m)) / 2]
    X1 = X * w * w
    for k in range(1, m + 1):
        a1 = Fraction(0)
        a2 = Fraction(0)
        for b in range(m - k, -1, -1):
            cc = comb(m, b) * comb(m, b + k)
            a1 = a1 * X1 + cc
            a2 = a2 * X + cc
        r = a1 / a2 / w ** (m - k)
        d.append(Fraction(n - k, n) * (r + 1 / r) / 2)
    d += [Fraction(0), Fraction(0)]
    return [d[j - 1] - 2 * d[j] + d[j + 1] for j in range(1, m + 1)]


def delta_float_all(n, y2, D):
    m = n - 1
    psi = nrcore.log_h(n, [y2, y2 + D])
    Lk = psi[1] - psi[0]
    k = np.arange(m + 1)
    d = (1 - k / n) * np.cosh(Lk)
    d[0] = np.cosh(m * D)
    d = np.concatenate([d, [0.0]])
    d0 = (1 - np.arange(n + 1) / n) * np.cosh((m - np.arange(n + 1)) * D)
    return d[:-2] - 2 * d[1:-1] + d[2:], d0[:-2] - 2 * d0[1:-1] + d0[2:]


def b_mp(m, k, X):
    if k >= m:
        return mp.mpf(0)
    num = mp.mpf(0)
    den = mp.mpf(0)
    for b in range(m - k, -1, -1):
        cc = comb(m, b) * comb(m, b + k)
        den = den * X + cc
        num = num * X + b * cc
    return 2 * num / den - (m - k)


def I2_mp(n, X):
    m = n - 1
    c = lambda k: mp.mpf(n - k) / n
    return c(1) * b_mp(m, 1, X) ** 2 - 2 * c(2) * b_mp(m, 2, X) ** 2 + c(3) * b_mp(m, 3, X) ** 2


def logratio_mp(m, k, X, w):
    if k >= m:
        return mp.mpf(0)
    a1 = mp.mpf(0)
    a2 = mp.mpf(0)
    X1 = X * w * w
    for b in range(m - k, -1, -1):
        cc = comb(m, b) * comb(m, b + k)
        a1 = a1 * X1 + cc
        a2 = a2 * X + cc
    return mp.log(a1 / a2) - (m - k) * mp.log(w)


def delta_mp(n, j, X, w):
    m = n - 1
    D = mp.log(w)

    def dk(k):
        if k == 0:
            return mp.cosh(m * D)
        if k >= n:
            return mp.mpf(0)
        return (mp.mpf(n - k) / n) * mp.cosh(logratio_mp(m, k, X, w))
    return dk(j - 1) - 2 * dk(j) + dk(j + 1)


def main():
    w = Fraction(1001, 1000)
    print("(i) EXACT sets {j : Delta_j < 0} at e^D = 1001/1000")
    for n in range(8, 21):
        dd = delta_exact_fast(n, 1, w)
        ref = L.delta_from_definition(n, 1, w)[: n - 1]
        assert dd == ref
        print("    n=%2d, e^{2 y_2} = 1:   failing j = %s" % (n, [j + 1 for j, v in enumerate(dd) if v < 0]))
    for n, Xs in ((19, (4, 16, 64, 144, 256, 259, 289)), (50, (4, 100, 1000, 6000, 6101, 6200))):
        for X in Xs:
            dd = delta_exact_fast(n, X, w)
            print("    n=%2d, e^{2 y_2} = %-5d: failing j = %s" % (n, X, [j + 1 for j, v in enumerate(dd) if v < 0]))

    print("(ii) EXACT: indices j >= 2 with negative D^4-coefficient of Delta_j at y_2 = 0 (SD_j[c_k kappa_k^2] < 0)")
    for n in (7, 8, 19, 50, 100, 300, 607, 1200):
        m = n - 1
        g = [Fraction(n - k, n) * Fraction(m * m - k * k, 2 * m - 1) ** 2 for k in range(0, n + 1)]
        bad = [j for j in range(2, m + 1) if g[j - 1] - 2 * g[j] + g[j + 1] < 0]
        rng = "none" if not bad else ("j = %d..%d (%d indices, contiguous: %s)" % (bad[0], bad[-1], len(bad), bad == list(range(bad[0], bad[-1] + 1))))
        print("    n=%4d: %s" % (n, rng))

    print("(iii) float64 scan: pairs with some Delta_j < 0 (j <= m-1) but Delta_2 >= 0")
    mp.mp.dps = 40
    for n in (8, 19, 50, 100):
        m = n - 1
        ymax = 0.5 * np.log(0.06 * n ** 3)
        cnt_fail = 0
        cnt_no2 = 0
        examples = []
        for y2 in np.linspace(0.0, ymax, 161):
            for mD in np.geomspace(0.02, 80.0, 49):
                dl, d0 = delta_float_all(n, y2, mD / m)
                rel = dl[: m - 1] / d0[: m - 1]
                tol = np.maximum(1e-7, 2e-13 * np.cosh(mD) / d0[: m - 1])
                bad = np.where(rel < -tol)[0] + 1
                if len(bad):
                    cnt_fail += 1
                    if rel[1] >= tol[1]:
                        cnt_no2 += 1
                        if len(examples) < 3:
                            examples.append((y2, mD, bad.tolist(), rel[1]))
        print("    n=%3d: %d of %d grid pairs are non-convex; among them %d have Delta_2 > 0" % (
            n, cnt_fail, 161 * 49, cnt_no2))
        for (y2, mD, bad, r2) in examples:
            X = mp.exp(2 * mp.mpf(float(y2)))
            ww = mp.exp(mp.mpf(float(mD)) / m)
            vals = {j: delta_mp(n, j, X, ww) for j in sorted(set([2] + bad[:3]))}
            print("        e.g. y_2 = %.5f, mD = %.4g: float failing j = %s; mpmath: %s" % (
                y2, mD, bad[:8], ", ".join("Delta_%d = %s" % (j, mp.nstr(v, 5)) for j, v in vals.items())))

    print("(iv) infinitesimal threshold C_n^* = (largest zero of I_2)/n^3, every n = 8..64 (mpmath dps 30)")
    mp.mp.dps = 30
    prev = None
    mono = True
    row = []
    for n in range(8, 65):
        ymax = mp.log(mp.mpf(n) ** 3 / 10) / 2          # I_2 > 0 at C = 0.1 is checked
        assert I2_mp(n, mp.exp(2 * ymax)) > 0
        grid = [ymax * i / 400 for i in range(1, 401)]
        last_neg = None
        for yv in grid:
            if I2_mp(n, mp.exp(2 * yv)) < 0:
                last_neg = yv
        lo, hi = last_neg, last_neg + ymax / 400
        for _ in range(80):
            mid = (lo + hi) / 2
            if I2_mp(n, mp.exp(2 * mid)) < 0:
                lo = mid
            else:
                hi = mid
        Cst = mp.exp(2 * lo) / n ** 3
        if prev is not None and not Cst > prev:
            mono = False
        prev = Cst
        row.append((n, Cst))
    print("    " + "  ".join("%d:%.5f" % (n, float(c)) for n, c in row[:19]))
    print("    " + "  ".join("%d:%.5f" % (n, float(c)) for n, c in row[19:38]))
    print("    " + "  ".join("%d:%.5f" % (n, float(c)) for n, c in row[38:]))
    print("    C_n^* strictly increasing for n = 8..64: %s ;  all below 1/18 = %.5f: %s" % (
        mono, 1 / 18, all(c < mp.mpf(1) / 18 for _, c in row)))


if __name__ == "__main__":
    main()
