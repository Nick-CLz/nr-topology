#!/usr/bin/env python3
"""S6-consistency: the convexity threshold quoted in Section 10 ("Convexity threshold"), in rem:sharpconvex and in
the introduction ("What is not proved").

Claims compared:
  (T1) Section 10: e^{y_n^*}/n^{3/2} ~ 0.107, 0.194, 0.221, 0.228, 0.233, 0.2345, 0.235 for n = 8, 19, 50, 100, 300, 607, 1200
       ("a bisection"), suggesting the limit 1/sqrt(18) = 0.2357.
  (T2) rem:sharpconvex: for 8 <= n <= 1200 the sequence (d_k) fails to be convex for some pairs with small D EXACTLY when
       e^{2 y_2} < C_n^* n^3; C_n^* increases from about 0.011 (n = 8) to about 0.055 (n = 1200); the failing index is j = 2.
  (T3) introduction: "fails to be convex when s^2 < C_n^* n^3 and r/s is close to 1".
  (T4) prop:small is consistent with these numbers: no failure for n <= 7; C_n^* n^3 <= ceil(n^3/16) for 8 <= n <= 20.

Method (independent of nrcore.py and of the scout scripts).
  For D -> 0 with y_2 = y > 0 fixed:  Delta_j = (D^2/2) I_j(y) + O(D^3),
      I_1 = m^2 - 2 c_1 b_1^2 + c_2 b_2^2,   I_j = c_{j-1} b_{j-1}^2 - 2 c_j b_j^2 + c_{j+1} b_{j+1}^2  (2 <= j <= m-1),
      b_k = h_k'/h_k = -(m-k) + 2 X p_k'(X)/p_k(X),  X = e^{2y}  (b_m = 0).
  The infinitesimal threshold y_n^inf is the largest zero of min_j I_j.
  Part 1 (mpmath, 40 digits): root of I_2 by bisection for the seven n of the paper; all I_j at 0.999 and 1.001 times
          the root (which indices are negative); scan of I_2 and of min_j I_j on (0, y^inf) ("exactly when").
  Part 2 (float64, log scale): the finite-separation experiment of the paper, mD in {0.1, 0.3, 1, 3, 10, 30}: for each
          mD the largest failing y_2 by bisection; and a scan above the infinitesimal threshold for mD in a log grid
          (is there any failure above y^inf at a larger separation?).  Second differences are computed without
          cancellation, from t_k = c_k * 2 sinh^2(L_k/2).
  Part 3 (float64): sweep 3 <= n <= 1200 (all n <= 60, then a selection): C_n^* from the root of I_2; monotonicity;
          n <= 7; comparison with ceil(n^3/16) for 8 <= n <= 20; y_2 -> 0 limit (leading coefficient of I_2).

Part 1 is high precision at the points it evaluates; Parts 2 and 3 are float-only.  NUMERICAL EVIDENCE throughout.
Usage: python3 S6-consistency_threshold.py
"""
from math import comb, log as mlog, exp as mexp, sqrt, lgamma
import os
import sys
import time

import numpy as np
from mpmath import mp, mpf

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.normpath(os.path.join(HERE, '..')))

mp.dps = 40
NS = (8, 19, 50, 100, 300, 607, 1200)
QUOTED = {8: 0.107, 19: 0.194, 50: 0.221, 100: 0.228, 300: 0.233, 607: 0.2345, 1200: 0.235}


# ---------------------------------------------------------------- high precision
_ROWS = {}


def b_mp(n, k, y):
    """b_k(y) = h_k'(y)/h_k(y), mpmath, from p_k: h_k = e^{-(m-k)y} p_k(e^{2y})."""
    m = n - 1
    if k >= m:
        return mpf(0)
    if m not in _ROWS:
        _ROWS[m] = [comb(m, b) for b in range(0, m + 1)]
    row = _ROWS[m]
    X = mp.exp(2 * mpf(y))
    p = mpf(0)
    dp = mpf(0)
    for b in range(m - k, -1, -1):          # Horner for p and p'
        dp = dp * X + p
        p = p * X + row[b] * row[b + k]
    return -(m - k) + 2 * X * dp / p


def I_mp(n, j, y, cache=None):
    m = n - 1
    get = (lambda k: cache[k]) if cache is not None else (lambda k: b_mp(n, k, y))
    c = lambda k: 1 - mpf(k) / n
    if j == 1:
        return mpf(m) ** 2 - 2 * c(1) * get(1) ** 2 + c(2) * get(2) ** 2
    return c(j - 1) * get(j - 1) ** 2 - 2 * c(j) * get(j) ** 2 + c(j + 1) * get(j + 1) ** 2


# ---------------------------------------------------------------- float64, log scale
_LB = {}


def logbinom(m):
    if m not in _LB:
        _LB[m] = np.array([lgamma(m + 1) - lgamma(j + 1) - lgamma(m - j + 1) for j in range(m + 1)])
    return _LB[m]


def logh_b(n, y, ks=None):
    """(log h_k(y), b_k(y)) for k in ks (default 0..m), float64."""
    m = n - 1
    lb = logbinom(m)
    ks = range(0, m + 1) if ks is None else ks
    lh = np.empty(len(ks))
    bk = np.empty(len(ks))
    for i, k in enumerate(ks):
        bb = np.arange(0, m - k + 1)
        e = (2 * bb + k - m).astype(float)
        T = lb[bb] + lb[bb + k] + e * y
        M = T.max()
        w = np.exp(T - M)
        s = w.sum()
        lh[i] = M + np.log(s)
        bk[i] = (w * e).sum() / s
    return lh, bk


def I_all_float(n, y):
    m = n - 1
    _, b = logh_b(n, y)
    c = 1 - np.arange(0, m + 1) / n
    q = c * b ** 2
    q[0] = float(m * m)                     # d_0 = cosh(m D)
    return q[:-2] - 2 * q[1:-1] + q[2:]     # I_1 .. I_{m-1}


def I2_float(n, y):
    m = n - 1
    _, b = logh_b(n, y, ks=(1, 2, 3))
    if m < 3:
        return np.nan
    b3 = b[2] if m > 3 else 0.0
    return (1 - 1 / n) * b[0] ** 2 - 2 * (1 - 2 / n) * b[1] ** 2 + (1 - 3 / n) * b3 ** 2


def second_diffs_float(n, y2, D, lh2=None):
    """Delta_1..Delta_m for the pair (y2 + D, y2), divided by cosh(mD) - 1; no cancellation of the constant parts."""
    m = n - 1
    if lh2 is None:
        lh2, _ = logh_b(n, y2)
    lh1, _ = logh_b(n, y2 + D)
    L = lh1 - lh2
    c = 1 - np.arange(0, m + 1) / n
    # t_k = c_k (cosh L_k - 1)/(cosh mD - 1) = c_k (sinh(L_k/2)/sinh(mD/2))^2
    half = m * D / 2
    if half < 300:
        t = c * (np.sinh(L / 2) / np.sinh(half)) ** 2
    else:
        t = c * np.exp(np.abs(L) - m * D)
    t[0] = 1.0
    t = np.r_[t, 0.0]                        # t_m = 0 already (L_m = 0); t_{m+1} = 0
    return t[:-2] - 2 * t[1:-1] + t[2:]      # j = 1..m


def fails(n, y2, D, tol=1e-13):
    d2 = second_diffs_float(n, y2, D)
    return bool((d2 < -tol * np.abs(d2).max()).any()), int(np.argmin(d2)) + 1, float(d2.min())


def part1():
    print('Part 1 (40 digits): infinitesimal threshold = largest zero of I_2;  1/sqrt(18) = %.5f, 1/18 = %.5f' % (1 / sqrt(18), 1 / 18))
    roots = {}
    bad = 0
    for n in NS:
        t0 = time.time()
        m = n - 1
        # bracket: I_2 < 0 for small y, > 0 for large y
        lo, hi = mpf('0.05'), mpf(1.5 * mlog(n) + 2)
        f = lambda y: I_mp(n, 2, y)
        assert f(lo) < 0 < f(hi), (n, f(lo), f(hi))
        for _ in range(48):
            mid = (lo + hi) / 2
            if f(mid) < 0:
                lo = mid
            else:
                hi = mid
        yst = (lo + hi) / 2
        roots[n] = float(yst)
        ratio = float(mp.exp(yst)) / n ** 1.5
        Cst = float(mp.exp(2 * yst)) / n ** 3
        # which indices are negative just below / just above the root (all j, 40 digits only for n <= 300)
        info = ''
        if n <= 300:
            for fac in ('0.999', '1.001'):
                y = yst * mpf(fac)
                bs = [b_mp(n, k, y) for k in range(0, m + 1)]
                neg = [j for j in range(1, m) if I_mp(n, j, y, cache=bs) < 0]
                info += f'  negative I_j at {fac} y*: j in {neg};'
        else:
            for fac in (0.999, 1.001):
                Iv = I_all_float(n, float(yst) * fac)
                neg = [int(j) + 1 for j in np.where(Iv < 0)[0]]
                info += f'  negative I_j at {fac} y* (float): j in {neg};'
        q = QUOTED[n]
        digs = len(str(q).split('.')[1])
        agree = (round(ratio, digs) == q) or abs(ratio - q) <= 0.6 * 10 ** (-digs)
        bad += (not agree)
        print(f'  n = {n:5d}: y^inf = {float(yst):.6f}, e^y/n^1.5 = {ratio:.5f} (paper {q}: {"agrees" if agree else "DISAGREES"}), '
              f'C_n^* = e^(2y)/n^3 = {Cst:.6f};{info}   [{time.time() - t0:.1f} s]')
    # exactly-when: scan (0, y^inf)
    print('  scan of (0, y^inf): is I_2 < 0 on the whole interval, and is j = 2 the only negative index? (float64, 400 points)')
    for n in NS:
        ys = np.linspace(roots[n] / 400, roots[n] * (1 - 1e-6), 400)
        if n > 300:
            ys = ys[::8]
        i2pos = 0
        other = set()
        for y in ys:
            Iv = I_all_float(n, float(y))
            if not Iv[1] < 0:
                i2pos += 1
            other |= {int(j) + 1 for j in np.where(Iv < -1e-9 * n * n)[0] if j != 1}
        print(f'  n = {n:5d}: points with I_2 >= 0 below the threshold: {i2pos}/{len(ys)};  other negative indices met: {sorted(other) if other else "none"}')
    return roots, bad


def part2(roots):
    print('Part 2 (float64): finite separations mD in {0.1, 0.3, 1, 3, 10, 30} as in the paper')
    mDs = (0.1, 0.3, 1.0, 3.0, 10.0, 30.0)
    for n in NS:
        t0 = time.time()
        m = n - 1
        out = []
        ybest = 0.0
        for mD in mDs:
            D = mD / m
            # largest failing y_2: scan down from above the infinitesimal root, then bisect
            grid = np.linspace(roots[n] * 1.6, 0.02, 60 if n <= 300 else 24)
            top = None
            prev = grid[0]
            for y in grid:
                if fails(n, float(y), D)[0]:
                    top = (float(y), float(prev))
                    break
                prev = y
            if top is None:
                out.append(f'{mD:g}: none')
                continue
            lo, hi = top
            for _ in range(22 if n <= 300 else 14):
                mid = (lo + hi) / 2
                if fails(n, mid, D)[0]:
                    lo = mid
                else:
                    hi = mid
            j = fails(n, lo, D)[1]
            ybest = max(ybest, hi)
            out.append(f'{mD:g}: {mexp(hi) / n ** 1.5:.4f} (j={j})')
        print(f'  n = {n:5d}: e^(y*)/n^1.5 by separation  ' + ';  '.join(out) + f';  max = {mexp(ybest) / n ** 1.5:.4f}'
              f'  (infinitesimal {mexp(roots[n]) / n ** 1.5:.4f}, paper {QUOTED[n]})   [{time.time() - t0:.0f} s]')
    print('  scan above the infinitesimal threshold: y_2 in [1.0005 y^inf, y^inf + 6] (40 points), mD on a log grid 1e-3 .. 100 (16 points)')
    for n in NS:
        t0 = time.time()
        m = n - 1
        ys = np.r_[roots[n] * 1.0005, np.linspace(roots[n] * 1.01, roots[n] + 6.0, 39 if n <= 300 else 11)]
        mDg = np.geomspace(1e-3, 100.0, 16 if n <= 300 else 8)
        nfail = 0
        worst = (np.inf, None)
        for y in ys:
            lh2, _ = logh_b(n, float(y))
            for mD in mDg:
                d2 = second_diffs_float(n, float(y), mD / m, lh2=lh2)
                rel = d2.min() / np.abs(d2).max()
                if rel < -1e-13:
                    nfail += 1
                if rel < worst[0]:
                    worst = (rel, (float(y), float(mD), int(np.argmin(d2)) + 1))
        print(f'  n = {n:5d}: non-convex pairs found above the threshold: {nfail}/{len(ys) * len(mDg)};  '
              f'smallest Delta_j/max|Delta| = {worst[0]:.3e} at (y_2, mD, j) = ({worst[1][0]:.4f}, {worst[1][1]:.3g}, {worst[1][2]})   [{time.time() - t0:.0f} s]')


def part3():
    print('Part 3 (float64): sweep in n of the root of I_2')
    # small-y limit: I_2 ~ y^2 * G_n / (2m-1)^2, G_n = second difference at k = 2 of c_k (m^2 - k^2)^2
    def G(n):
        m = n - 1
        g = lambda k: (n - k) * (m * m - k * k) ** 2
        return (g(1) - 2 * g(2) + g(3)) / n
    print('  sign of the leading coefficient of I_2 as y -> 0 (exact integers / n): ' +
          ', '.join(f'n={n}: {"+" if G(n) > 0 else "-"}' for n in range(4, 13)))
    res = {}
    ns = list(range(3, 61)) + [80, 100, 150, 200, 300, 400, 500, 607, 800, 1000, 1200]
    for n in ns:
        if n < 5:
            res[n] = None
            continue
        ys = np.linspace(0.02, 1.5 * mlog(n) + 2, 160)
        vals = np.array([I2_float(n, float(y)) for y in ys])
        neg = np.where(vals < 0)[0]
        if len(neg) == 0:
            res[n] = None
            continue
        changes = int((np.diff(np.sign(vals)) != 0).sum())
        lo, hi = float(ys[neg.max()]), float(ys[neg.max() + 1])
        for _ in range(45):
            mid = (lo + hi) / 2
            if I2_float(n, mid) < 0:
                lo = mid
            else:
                hi = mid
        res[n] = (mexp(2 * hi) / n ** 3, changes, mexp(2 * hi))
    noneg = [n for n in ns if res[n] is None]
    print(f'  n with I_2 >= 0 on the whole scan (no infinitesimal failure at j = 2): {noneg}')
    seq = [(n, res[n][0]) for n in ns if res[n] is not None]
    mono = all(seq[i][1] < seq[i + 1][1] for i in range(len(seq) - 1))
    multi = [n for n in ns if res[n] is not None and res[n][1] != 1]
    print('  C_n^*: ' + ', '.join(f'{n}: {c:.5f}' for n, c in seq if n in (8, 9, 10, 12, 16, 19, 20, 30, 50, 100, 300, 607, 1200)))
    print(f'  C_n^* strictly increasing along the sweep: {mono};  n with more than one sign change of I_2 on the scan: {multi if multi else "none"};  '
          f'max C_n^* = {max(c for _, c in seq):.5f} < 1/18 = {1 / 18:.5f}: {max(c for _, c in seq) < 1 / 18}')
    print('  prop:small (b) versus the numerical threshold, 8 <= n <= 20:  n: C_n^* n^3  vs  ceil(n^3/16)')
    ok = True
    row = []
    for n in range(8, 21):
        x0 = -(-n ** 3 // 16)
        ok = ok and res[n][2] <= x0
        row.append(f'{n}: {res[n][2]:.1f} vs {x0}')
    print('    ' + ';  '.join(row))
    print(f'  C_n^* n^3 <= ceil(n^3/16) for all 8 <= n <= 20: {ok}')
    return 0 if (mono and ok and noneg == [3, 4, 5, 6, 7]) else 1


if __name__ == '__main__':
    t0 = time.time()
    roots, bad1 = part1()
    part2(roots)
    bad3 = part3()
    print(f'total time {time.time() - t0:.0f} s')
    print('quoted thresholds reproduced' if bad1 == 0 else f'{bad1} quoted threshold(s) NOT reproduced')
    sys.exit(0 if bad1 + bad3 == 0 else 1)
