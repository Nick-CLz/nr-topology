#!/usr/bin/env python3
"""S6-consistency: "in all cases examined the failing index is j = 2" (rem:sharpconvex, which refers to Section 10).

Question: below the convexity threshold, is j = 2 the ONLY index with Delta_j < 0?

 Part 1 (float64 scan, NUMERICAL): for 8 <= n <= 40 and n in {50, 100}, the set of indices j with I_j(y) < 0 for
        some y in (0, y^inf)  [I_j = infinitesimal second difference, Delta_j = (D^2/2) I_j + O(D^3)], and the
        smallest n for which an index other than 2 occurs.
 Part 2 (EXACT, Fractions): for the smallest such n and for n = 19 (a value used in the paper's experiments),
        rational points X = e^{2 y_2}, w = e^D with Delta_3 < 0 exactly (and Delta_2 < 0 as well), computed from the
        definition d_k = c_k cosh L_k, e^{L_k} = w^{-(m-k)} p_k(X w^2)/p_k(X).  Also a finite-separation example.
 Part 3 (EXACT): the control quoted in rem:small: n = 8, X = 1, w = 1001/1000 gives Delta_2 < 0; and for n = 8 no other
        index is negative at a few points.

Usage: python3 S6-consistency_failing_index.py
"""
from fractions import Fraction as Fr
from math import comb, lgamma, log as mlog, exp as mexp
import sys

import numpy as np

_LB = {}


def logbinom(m):
    if m not in _LB:
        _LB[m] = np.array([lgamma(m + 1) - lgamma(j + 1) - lgamma(m - j + 1) for j in range(m + 1)])
    return _LB[m]


def b_all(n, y):
    m = n - 1
    lb = logbinom(m)
    out = np.empty(m + 1)
    for k in range(0, m + 1):
        bb = np.arange(0, m - k + 1)
        e = (2 * bb + k - m).astype(float)
        T = lb[bb] + lb[bb + k] + e * y
        w = np.exp(T - T.max())
        out[k] = (w * e).sum() / w.sum()
    return out


def I_all(n, y):
    m = n - 1
    b = b_all(n, y)
    q = (1 - np.arange(0, m + 1) / n) * b ** 2
    q[0] = float(m * m)
    return q[:-2] - 2 * q[1:-1] + q[2:]          # I_1..I_{m-1}


def exact_deltas(n, X, w):
    """Delta_1..Delta_m exactly (Fractions) for e^{2 y_2} = X, e^D = w."""
    m = n - 1
    d = [(w ** m + 1 / w ** m) / 2]
    for k in range(1, m + 1):
        cs = [comb(m, b) * comb(m, b + k) for b in range(m - k + 1)]
        Pk = sum(c * X ** i for i, c in enumerate(cs))
        Rk = sum(c * (X * w * w) ** i for i, c in enumerate(cs))
        E = Rk / Pk / w ** (m - k)
        d.append(Fr(n - k, n) * (E + 1 / E) / 2)
    d += [Fr(0), Fr(0)]
    return [d[j - 1] - 2 * d[j] + d[j + 1] for j in range(1, m + 1)]


def part1():
    print('Part 1 (float64): indices j with I_j(y) < 0 somewhere in (0, y^inf)')
    first_other = None
    table = {}
    for n in list(range(8, 41)) + [50, 100]:
        ys = np.linspace(0.01, 1.5 * mlog(n) + 1, 500)
        neg = {}
        ytop = 0.0
        for y in ys:
            Iv = I_all(n, float(y))
            for j in np.where(Iv < -1e-9 * n * n)[0]:
                jj = int(j) + 1
                lo, hi, _ = neg.get(jj, (float(y), float(y), 0.0))
                neg[jj] = (min(lo, float(y)), max(hi, float(y)), min(neg.get(jj, (0, 0, 0.0))[2], float(Iv[j])))
                ytop = max(ytop, float(y))
        table[n] = neg
        others = sorted(j for j in neg if j != 2)
        if others and first_other is None:
            first_other = n
        if n <= 20 or n in (30, 40, 50, 100):
            rng = '; '.join(f'j={j}: y in [{neg[j][0]:.2f},{neg[j][1]:.2f}]' for j in sorted(neg)[:4])
            print(f'  n = {n:3d}: negative indices {sorted(neg)[:12]}{"..." if len(neg) > 12 else ""}   ({rng})')
    print(f'  smallest n with a failing index other than j = 2: {first_other}')
    return first_other, table


def part2(first_other, table):
    print('Part 2 (EXACT rational arithmetic): points with Delta_3 < 0')
    bad = 0
    for n in sorted({first_other, 19}):
        neg = table[n]
        if 3 not in neg:
            print(f'  n = {n}: index 3 never negative in the scan')
            bad += 1
            continue
        # most negative I_3 on a finer scan of its interval
        ys = np.linspace(neg[3][0], neg[3][1], 200)
        vals = [I_all(n, float(y))[2] for y in ys]
        ybest = float(ys[int(np.argmin(vals))])
        X = Fr(round(mexp(2 * ybest) * 1000), 1000)
        for w in (Fr(1001, 1000), Fr(101, 100), Fr(11, 10)):
            dl = exact_deltas(n, X, w)
            negs = [j + 1 for j, v in enumerate(dl) if v < 0]
            print(f'  n = {n}: X = e^(2 y_2) = {X} = {float(X):.4f} (y_2 = {0.5 * mlog(float(X)):.4f}, X/n^3 = {float(X) / n ** 3:.5f}), '
                  f'w = e^D = {w}: Delta_2 = {float(dl[1]):.4e}, Delta_3 = {float(dl[2]):.4e}; exact signs: '
                  f'Delta_2 {"< 0" if dl[1] < 0 else ">= 0"}, Delta_3 {"< 0" if dl[2] < 0 else ">= 0"}; all negative indices: {negs}')
            if w == Fr(1001, 1000) and not dl[2] < 0:
                bad += 1
    return bad


def part3():
    print('Part 3 (EXACT): the control of rem:small, n = 8')
    bad = 0
    for X, w in ((Fr(1), Fr(1001, 1000)), (Fr(3), Fr(1001, 1000)), (Fr(5), Fr(1001, 1000)), (Fr(6), Fr(1001, 1000)),
                 (Fr(1), Fr(11, 10)), (Fr(2), Fr(3, 2))):
        dl = exact_deltas(8, X, w)
        negs = [j + 1 for j, v in enumerate(dl) if v < 0]
        print(f'  n = 8: X = {X}, w = {w}: Delta_2 = {float(dl[1]):.6e}; negative indices: {negs}')
        if X == 1 and w == Fr(1001, 1000) and negs != [2]:
            bad += 1
    return bad


if __name__ == '__main__':
    fo, table = part1()
    b = part2(fo, table) + part3()
    print('done' if b == 0 else f'{b} unexpected result(s)')
    sys.exit(0 if b == 0 else 1)
