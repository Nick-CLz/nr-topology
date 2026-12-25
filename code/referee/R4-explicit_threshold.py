"""R4-explicit: where does convexity of (d_k) really stop?  (Remark rem:sharpconvex; sharpness of Theorem thm:convex.)

Notation: X = e^{2 y2}, D = y1 - y2, b_k(y) = h_k'(y)/h_k(y), c_k = 1 - k/n.

(1) Infinitesimal criterion (EXACT rational arithmetic).  As D -> 0,  D_j = (D^2/2) I_j(y2) + O(D^3) with
        I_1 = m^2 - 2 c_1 b_1^2 + c_2 b_2^2,     I_j = c_{j-1} b_{j-1}^2 - 2 c_j b_j^2 + c_{j+1} b_{j+1}^2  (2 <= j <= m),
    and b_k = -(m-k) + 2 X p_k'(X)/p_k(X) is rational in X.  If I_j(X) < 0 for some j, then (d_k) is NOT convex
    for that y2 and all small D.  For each n = 3..40 we scan X over (1, 2 n^3] on a fine rational grid and bisect
    for X*_inf(n) := sup{X > 1 : min_j I_j(X) < 0}; C*_inf := X*_inf/n^3.
(2) Finite D (EXACT rational arithmetic, routine of R4-explicit_exact_convexity.py).  For X slightly ABOVE
    X*_inf(n) (factors 1.0005 .. 3) and, for n <= 7 (where there is no infinitesimal failure), for X on a grid in
    (1, 2n^3], all D_j are evaluated for 52 values of D in [1e-8, 50]; any negative D_j is reported.
(3) Small n: sympy proof that for n = 3 and n = 4 the sequence (d_k) is convex for ALL y1 > y2 >= 0.
(4) Larger n (FLOAT, numpy via the trusted helper code/nrcore.py): C*_inf(n) for n in {50,100,200,300,607,1200},
    to be compared with the limit value 1/18 predicted by the leading-order expansion and with the range
    [1e-2, 1e-1] stated in Remark rem:sharpconvex.

Run:  python3 R4-explicit_threshold.py
"""
import importlib.util
import os
import sys
import time
from fractions import Fraction
from math import comb, exp, log

import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..'))
import nrcore as nc  # noqa: E402

_spec = importlib.util.spec_from_file_location('r4_exact', os.path.join(HERE, 'R4-explicit_exact_convexity.py'))
ec = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(ec)


def I_exact(n, cp, X):
    """[I_1, ..., I_m] as Fractions for rational X = e^{2 y2}."""
    m = n - 1
    b = []
    for k in range(m + 1):
        N = m - k
        co = cp[k]
        pv = Fraction(0)
        dv = Fraction(0)
        for bb in range(N, -1, -1):          # Horner for p and X p'
            pv = pv * X + co[bb]
        for bb in range(N, 0, -1):
            dv = dv * X + bb * co[bb]
        b.append(-N + 2 * X * dv / pv if N > 0 else Fraction(0))
    c = [Fraction(n - k, n) for k in range(n + 2)]
    q = [Fraction(m * m)] + [c[k] * b[k] ** 2 for k in range(1, m + 1)] + [Fraction(0)]
    return [q[j - 1] - 2 * q[j] + q[j + 1] for j in range(1, m + 1)], b


def frac_of(xf):
    return Fraction(xf).limit_denominator(10 ** 6)


def infinitesimal_threshold(n, npts=240):
    m = n - 1
    cp = ec.binom_products(m)
    Xmax = 2 * n ** 3
    # geometric grid in y2 from 1e-3 to (1/2) log(2 n^3)
    ymax = 0.5 * log(Xmax)
    ys = np.geomspace(1e-3, ymax, npts)
    last_neg = None
    minrel = None
    for y in ys:
        X = frac_of(exp(2 * y))
        I, b = I_exact(n, cp, X)
        mn = min(I)
        j = I.index(mn) + 1
        if mn < 0:
            last_neg = (X, j)
        # scale-free: I_j / (c_{j-1} b_{j-1}^2 + c_{j+1} b_{j+1}^2) for 2 <= j <= m-1
        for jj in range(2, m):
            den = Fraction(n - jj + 1, n) * b[jj - 1] ** 2 + Fraction(n - jj - 1, n) * b[jj + 1] ** 2
            r = I[jj - 1] / den
            if minrel is None or r < minrel[0]:
                minrel = (r, float(X), jj)
    if last_neg is None:
        return None, None, minrel
    lo, jlo = last_neg                      # negative here
    hi = None
    for y in ys:
        X = frac_of(exp(2 * y))
        if X > lo:
            hi = X
            break
    if hi is None:
        hi = Fraction(Xmax)
    assert min(I_exact(n, cp, hi)[0]) >= 0, 'grid point above the last negative one should be non-negative'
    for _ in range(40):
        mid = frac_of(float((lo + hi) / 2))
        if mid <= lo or mid >= hi:
            break
        I, _b = I_exact(n, cp, mid)
        if min(I) < 0:
            lo, jlo = mid, I.index(min(I)) + 1
        else:
            hi = mid
    return (lo, hi), jlo, minrel


def finite_D_scan(n, Xs, ws):
    """Exact: list of (X, D, [j]) with some D_j < 0."""
    m = n - 1
    cp = ec.binom_products(m)
    bad = []
    for X in Xs:
        PX, QX = X.numerator, X.denominator
        I2 = [ec.scaled_eval_h(cp[k], PX, QX) for k in range(m + 1)]
        for w in ws:
            Dj, d, u = ec.second_differences(n, cp, I2, PX, QX, w)
            neg = [j + 1 for j, v in enumerate(Dj) if v < 0]
            if neg:
                bad.append((X, float(ec.Dval(w)), neg))
    return bad


def small_n_proofs():
    print('(3) n = 3 and n = 4: convexity for ALL y1 > y2 >= 0 (symbolic)')
    cth = sp.symbols('c', positive=True)       # c = cosh D >= 1
    # n = 3: D_1 = cosh 2D - (4/3) cosh L_1 + 1/3 >= cosh 2D - (4/3) cosh D + 1/3   (0 <= L_1 <= D)
    e3 = sp.factor(2 * cth ** 2 - 1 - sp.Rational(4, 3) * cth + sp.Rational(1, 3))
    print('   n=3: cosh2D - (4/3)coshD + 1/3 =', e3, ' (>= 0 for c = cosh D >= 1);  D_2 = (2/3)(cosh L_1 - 1) >= 0, D_3 = 1/3')
    assert sp.expand(e3 - sp.Rational(2, 3) * (3 * cth + 1) * (cth - 1)) == 0
    # n = 4: h_2 = 6 cosh y, h_1 = 9 + 6 cosh 2y = 3 + 12 cosh^2 y, rho = cosh y1/cosh y2 = e^{L_2} >= 1,
    #        e^{L_1} = (1 + 4 rho^2 C^2)/(1 + 4 C^2), C = cosh y2 >= 1, increasing in C, so e^{L_1} >= E := (1 + 4 rho^2)/5 >= 1.
    rho, C = sp.symbols('rho C', positive=True)
    EL1 = (1 + 4 * rho ** 2 * C ** 2) / (1 + 4 * C ** 2)
    dEdC = sp.factor(sp.diff(EL1, C))
    print('   n=4: d/dC e^{L_1} =', dEdC, ' (>= 0 for rho >= 1)')
    E = (1 + 4 * rho ** 2) / 5
    # D_2 = (3/4) cosh L_1 - cosh L_2 + 1/4;  4 D_2 >= 3 cosh(log E) + 1 - 4 cosh(log rho)
    F = sp.Rational(3, 2) * (E + 1 / E) + 1 - 2 * (rho + 1 / rho)
    num = sp.factor(sp.together(F * 50 * E * rho))
    print('   n=4: 50 E rho [3 cosh(log E) + 1 - 4 cosh(log rho)] =', num)
    q = 48 * rho ** 3 + 16 * rho ** 2 + 48 * rho - 20
    assert sp.expand(num - (rho - 1) ** 2 * q) == 0
    print('        = (rho-1)^2 (48 rho^3 + 16 rho^2 + 48 rho - 20) >= 0 for rho >= 1  (the cubic is increasing, = 92 at rho = 1)')
    # D_1 = cosh 3D - (3/2) cosh L_1 + (1/2) cosh L_2 >= cosh 3D - (3/2) cosh 2D + 1/2  (0 <= L_1 <= 2D, cosh L_2 >= 1)
    g = sp.factor(4 * cth ** 3 - 3 * cth - sp.Rational(3, 2) * (2 * cth ** 2 - 1) + sp.Rational(1, 2))
    print('   n=4: cosh3D - (3/2)cosh2D + 1/2 =', g, ' (>= 0 for c >= 1);  D_3 = (1/2)(cosh L_2 - 1) >= 0, D_4 = 1/4')


def float_threshold(n):
    """Float: C*_inf(n) by scanning y2 and bisecting (uses nrcore.log_h with want_b)."""
    m = n - 1
    k = np.arange(m + 1)
    c = 1 - k / n

    def minI(y):
        _, b = nc.log_h(n, [y], want_b=True)
        q = np.r_[float(m * m), (c * b[0] ** 2)[1:], 0.0]
        I = q[:-2] - 2 * q[1:-1] + q[2:]
        return I.min(), int(I.argmin()) + 1

    ymax = 0.5 * log(2 * n ** 3)
    ys = np.geomspace(0.02, ymax, 160)
    vals = [minI(y) for y in ys]
    neg = [i for i, v in enumerate(vals) if v[0] < 0]
    if not neg:
        return None
    i = max(neg)
    lo, hi = ys[i], ys[min(i + 1, len(ys) - 1)]
    for _ in range(50):
        mid = 0.5 * (lo + hi)
        if minI(mid)[0] < 0:
            lo = mid
        else:
            hi = mid
    return exp(2 * lo) / n ** 3, minI(lo)[1], exp(lo) / n ** 1.5


if __name__ == '__main__':
    t0 = time.time()
    ws = ec.w_grid()
    print('(1)+(2) infinitesimal threshold (exact) and finite-D scan above it (exact)')
    print('   n   C*_inf = X*_inf/n^3      X*_inf     e^{y*}/n^1.5  j   finite-D failures above X*_inf')
    table = {}
    for n in range(3, 41):
        br, j, minrel = infinitesimal_threshold(n)
        if br is None:
            # no infinitesimal failure: scan X over (1, 2 n^3] at finite D
            Xs = [frac_of(exp(2 * y)) for y in np.geomspace(2e-3, 0.5 * log(2 * n ** 3), 40)]
            bad = finite_D_scan(n, Xs, ws)
            table[n] = None
            mr = (f'min over 2<=j<=m-1 of I_j/(c_(j-1)b_(j-1)^2 + c_(j+1)b_(j+1)^2) = {float(minrel[0]):.3g} '
                  f'at X={minrel[1]:.4g}, j={minrel[2]}') if minrel else 'no index 2<=j<=m-1'
            print(f'  {n:2d}   none: min_j I_j >= 0 on the whole grid X in (1, 2n^3]; {mr};  '
                  f'finite-D failures on 40 X x {len(ws)} D: {len(bad)}')
        else:
            lo, hi = br
            Xs = [frac_of(float(hi) * f) for f in (1.0005, 1.005, 1.02, 1.08, 1.3, 3.0)]
            bad = finite_D_scan(n, Xs, ws) if n <= 40 else []
            # certify the bracket exactly once more
            cp = ec.binom_products(n - 1)
            assert min(I_exact(n, cp, lo)[0]) < 0 <= min(I_exact(n, cp, hi)[0])
            table[n] = float(hi) / n ** 3
            print(f'  {n:2d}   {float(lo) / n ** 3:.6f}             {float(lo):10.4f}   {float(lo) ** 0.5 / n ** 1.5:.4f}      {j}   '
                  f'{len(bad)}' + (f'  e.g. {bad[0]}' if bad else ''))
        if time.time() - t0 > 140:
            print('   (time budget reached; stopping the exact scan here)')
            break
    print(f'   elapsed {time.time() - t0:.1f} s')
    small_n_proofs()
    print('(4) FLOAT: C*_inf(n) for larger n  (leading-order prediction for n -> infinity: 1/18 = 0.05556)')
    for n in (20, 40, 50, 100, 200, 300, 607, 1200):
        r = float_threshold(n)
        if r is None:
            print(f'   n={n}: no infinitesimal failure found')
        else:
            extra = f'   [exact value from (1): {table[n]:.6f}]' if table.get(n) else ''
            print(f'   n={n:5d}: C*_inf = {r[0]:.5f}  (j={r[1]}),  e^(y*)/n^1.5 = {r[2]:.4f}{extra}')
    print(f'   elapsed {time.time() - t0:.1f} s')
