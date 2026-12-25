#!/usr/bin/env python3
"""Check every displayed inequality in the proof of Theorem `thm:convex` (paper/main.tex, Section 8).

The proof compares d_k = c_k cosh(L_k) with the ideal sequence d_k^0 = c_k cosh((m-k) D):

  (deltabounds)  0 <= delta_k <= s_1(k) U / X,   0 <= L_k <= (m-k) D,      U = 1 - exp(-2D), X = exp(2 y_2)
  (defect)       0 <= e_k = d_k^0 - d_k <= c_k s_1(k) (U/X) sinh((m-k) D)   (1 <= k <= m-1),  e_0 = e_m = 0
  (ideal)        n Delta_j^0 = 2q (cosh D - 1) cosh((q-1)D) + 2 sinh D sinh((q-1)D),   q = n - j
  (step 2)       U sinh(qD) <= n Delta_j^0
  (Rj)           Delta_j >= Delta_j^0 (1 - (m/X) R_j)                      (1 <= j <= m-1)
  conclusion     Delta_j >= 0 for all j >= 1, Delta_1 > 0, at X >= X_n

Part 1 is exact rational arithmetic (the facts about R_j and X_n).
Part 2 is 50-digit floating point (mpmath) on a grid; it is NUMERICAL EVIDENCE for the displayed inequalities,
not a proof of them. Nothing here is a substitute for the written proof.

Usage:  python3 check_convex.py            (no arguments; prints a report)
"""
from fractions import Fraction as Fr
import sys

from mpmath import mp, mpf, binomial, exp, log, cosh, sinh

mp.dps = 50
TOL = mpf(10) ** (-38)


def X_n(n):
    if n == 3:
        return Fr(1)
    return Fr((n - 1) * (3 * n * n - 13 * n + 16), 4)


def R(n, j):
    m = n - 1
    if j == 1:
        return Fr((n - 2) * (n - 3), 3)
    return Fr((n - j + 1) * (n - j), j) + Fr((n - j - 1) * (n - j - 2), j + 2)


def part1(nmax=2000):
    """Exact facts used in Step 3."""
    bad = 0
    for n in range(4, nmax + 1):
        m = n - 1
        r2 = R(n, 2)
        if r2 != Fr(3 * n * n - 13 * n + 16, 4):
            bad += 1
        if not R(n, 1) < r2:
            bad += 1
        if X_n(n) != m * r2 or not X_n(n) < Fr(3 * n ** 3, 4):
            bad += 1
        js = range(2, m) if n <= 300 else (2, 3, 4, m // 2, m - 2, m - 1)
        prev = None
        for j in js:
            if j < 2 or j > m - 1:
                continue
            rj = R(n, j)
            if rj > r2:
                bad += 1
            if n <= 300 and prev is not None and rj > prev:
                bad += 1
            prev = rj
    print(f"[part 1] exact: R_2 = (3n^2-13n+16)/4, R_1 < R_2, R_j <= R_2 (decreasing in j for n <= 300), "
          f"X_n = m R_2 < 3n^3/4, for 4 <= n <= {nmax}: violations = {bad}")
    return bad


def log_h(m, k, y):
    return log(sum(binomial(m, b) * binomial(m, b + k) * exp((2 * b + k - m) * y) for b in range(0, m - k + 1)))


def part2():
    ns = (3, 4, 5, 6, 8, 13, 19, 30, 60, 120)
    Ds = [mpf(t) for t in ("1e-6", "1e-4", "1e-2", "0.1", "0.3", "0.7", "1", "1.5", "2.5", "4", "6", "9", "12")]
    total = 0
    viol = {"deltabounds": 0, "defect": 0, "ideal": 0, "step2": 0, "Rj": 0, "conclusion": 0}
    worst_ratio = {}
    for n in ns:
        m = n - 1
        c = [1 - mpf(k) / n for k in range(0, n + 1)]
        s1 = [mpf(m * (m - k)) / (k + 1) for k in range(0, m + 1)]
        xn = mpf(X_n(n).numerator) / X_n(n).denominator
        Xs = [xn, mpf(3) * n ** 3 / 4, mpf(2) * n ** 3] if n >= 4 else [mpf(1), mpf("1.5"), mpf("20.25"), mpf(54)]
        wr = None
        for X in Xs:
            y2 = log(X) / 2
            lh2 = [log_h(m, k, y2) for k in range(0, m + 1)]
            for D in Ds:
                total += 1
                y1 = y2 + D
                U = 1 - exp(-2 * D)
                L = [log_h(m, k, y1) - lh2[k] for k in range(0, m + 1)]
                delta = [(m - k) * D - L[k] for k in range(0, m + 1)]
                for k in range(0, m + 1):
                    if delta[k] < -TOL or delta[k] > s1[k] * U / X * (1 + TOL) + TOL or L[k] < -TOL:
                        viol["deltabounds"] += 1
                d = [cosh(m * D)] + [c[k] * cosh(L[k]) for k in range(1, m + 1)] + [mpf(0), mpf(0)]
                d0 = [c[k] * cosh((m - k) * D) for k in range(0, n + 1)] + [mpf(0)]
                e = [d0[k] - d[k] for k in range(0, n + 1)]
                if abs(e[0]) > TOL * d0[0] or abs(e[m]) > TOL:
                    viol["defect"] += 1
                for k in range(1, m):
                    if e[k] < -TOL * d0[k] or e[k] > c[k] * s1[k] * U / X * sinh((m - k) * D) * (1 + TOL):
                        viol["defect"] += 1
                for j in range(1, m):
                    q = n - j
                    D0 = d0[j - 1] - 2 * d0[j] + d0[j + 1]
                    closed = (2 * q * (cosh(D) - 1) * cosh((q - 1) * D) + 2 * sinh(D) * sinh((q - 1) * D)) / n
                    if abs(D0 - closed) > mpf(10) ** (-30) * abs(closed) + mpf(10) ** (-45):
                        viol["ideal"] += 1
                    if U * sinh(q * D) > n * closed * (1 + TOL):
                        viol["step2"] += 1
                    Dj = d[j - 1] - 2 * d[j] + d[j + 1]
                    Rj = mpf(R(n, j).numerator) / R(n, j).denominator
                    lower = closed * (1 - m / X * Rj)
                    if Dj < lower - mpf(10) ** (-30) * abs(closed):
                        viol["Rj"] += 1
                    if X >= xn:
                        if Dj < -mpf(10) ** (-30) * abs(closed) or (j == 1 and not Dj > 0):
                            viol["conclusion"] += 1
                        ratio = Dj / closed
                        if wr is None or ratio < wr[0]:
                            wr = (ratio, j, float(X / n ** 3), float(D))
                Dm = d[m - 1] - 2 * d[m] + d[m + 1]
                if Dm < -TOL:
                    viol["conclusion"] += 1
        worst_ratio[n] = wr
    print(f"[part 2] 50 digits, n in {ns}, X in {{X_n, 3n^3/4, 2n^3}} (n = 3: X in {{1, 1.5, 20.25, 54}}), "
          f"{len(Ds)} values of D in [1e-6, 12]: {total} triples (n, X, D)")
    for key, val in viol.items():
        print(f"         violations of ({key}): {val}")
    print("         smallest Delta_j / Delta_j^0 over the grid (1 <= j <= m-1):")
    for n, wr in worst_ratio.items():
        if wr is not None:
            print(f"           n = {n:4d}: {float(wr[0]):.4f}  at j = {wr[1]}, X/n^3 = {wr[2]:.4f}, D = {wr[3]:g}")
    return sum(viol.values())


if __name__ == "__main__":
    b1 = part1()
    b2 = part2()
    print("ALL CHECKS PASS" if b1 + b2 == 0 else "SOME CHECK FAILED")
    sys.exit(0 if b1 + b2 == 0 else 1)
