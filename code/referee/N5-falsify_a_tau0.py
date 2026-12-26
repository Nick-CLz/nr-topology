"""N5-falsify_a_tau0.py -- part (a), the limit tau -> 0 of TARGET T (infinitesimal kernel).

usage: python3 N5-falsify_a_tau0.py m1 [m2 ...]

For C1 = C e^{tau}, C2 = C and tau -> 0:   L_k = beta_k(C) tau + O(tau^2), and
    V = F_n(theta) + (tau^2/2) Q(C, theta) + O(tau^3),   Q(C,theta) = m^2 + 2 sum_{k=1}^m c_k beta_k(C)^2 cos(k theta).
F_n >= 0 vanishes exactly at theta_j = 2 pi j/n (j = 1..n-1), so TARGET T implies Q(C, theta_j) >= 0 for all C > 0
and all j; a negative value would refute T (for small tau).  q := Q/m^2 is the limit of V/(cosh(m tau) - 1) at theta_j.
beta_k(C) = C g_k'(C)/g_k(C) = m C g_k^{[m-1]}(C)/g_k^{[m]}(C) is computed exactly (integers) at dyadic rational C
(g^{[m]} denotes the polynomials for the exponent m), then rounded to double precision.
The scan uses a logarithmic grid of C in [1e-4, 1e4] and finer grids around C = 0.745, C = 2 and C = u/m.
Reported per m:  min over C < 2, over C >= 2 (control) of min_j q(C, theta_j); the minimiser; and, for information,
the minimum over ALL theta (grid 16m+1 on [0,pi]) of q(C, theta) (this is not required by T).
The smallest values are recomputed exactly (Fractions for the coefficients, 50 digits for the cosines).
"""
import importlib
import math
import os
import sys
import time
from fractions import Fraction

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
L = importlib.import_module("N5-falsify_lib")
import numpy as np
import mpmath as mp

ms = [int(a) for a in sys.argv[1:]] or [29]
BITS = 40


def dyadic(C):
    e = BITS - int(math.floor(math.log2(C)))
    if e < 0:
        e = 0
    q = 1 << e
    return max(1, round(C * q)), q


def beta_float(m, p, q):
    """beta_k(p/q), k = 0..m, as doubles, from exact integers"""
    Gm = L.G_rec(m, p, q)             # q^(m-k) g_k^{[m]}
    Gm1 = L.G_rec(m - 1, p, q) + [0]  # q^(m-1-k) g_k^{[m-1]}
    return np.array([m * p * Gm1[k] / Gm[k] for k in range(m + 1)])


def beta_exact_rec(m, p, q):
    Gm = L.G_rec(m, p, q)
    Gm1 = L.G_rec(m - 1, p, q) + [0]
    return [Fraction(m * p * Gm1[k], Gm[k]) for k in range(m + 1)]


for m in ms:
    t0 = time.time()
    n = m + 1
    # check of the derivative formula against the closed coefficients (exact), once per m
    if m <= 120:
        p, q = dyadic(0.745)
        assert beta_exact_rec(m, p, q) == L.beta_exact(m, Fraction(p, q)), "beta formula mismatch"
    npts = 1200 if m <= 100 else (500 if m <= 300 else 200)
    Cs = list(np.exp(np.linspace(math.log(1e-4), math.log(1e4), npts)))
    Cs += list(np.linspace(0.5, 1.0, 61)) + list(np.linspace(1.9, 2.1, 81)) + [2.0]
    Cs += [u / m for u in np.linspace(0.25, 20, 80)]
    Cs += list(2 - np.exp(np.linspace(math.log(1e-7), math.log(0.1), 30))) + list(2 + np.exp(np.linspace(math.log(1e-7), math.log(0.1), 30)))
    Cs = sorted(set(Cs))
    ks = np.arange(0, m + 1)
    ck = (n - ks) / n
    thz = 2 * math.pi * np.arange(1, n // 2 + 1) / n          # Fejer zeros in (0, pi]
    COSZ = np.cos(np.outer(thz, ks))
    grid = np.linspace(0, math.pi, 16 * m + 1)
    COSG = np.cos(np.outer(grid, ks))
    best = {'lt2': (np.inf, None, None), 'ge2': (np.inf, None, None), 'all_lt2': (np.inf, None, None), 'all_ge2': (np.inf, None, None)}
    for C in Cs:
        p, q = dyadic(C)
        b = beta_float(m, p, q)
        coef = ck * (b / m) ** 2
        coef[0] = 0.5                       # q = 1 + 2 sum_{k>=1} coef_k cos(k theta)
        vz = 2.0 * COSZ.dot(coef)
        vg = 2.0 * COSG.dot(coef)
        j = int(np.argmin(vz))
        i = int(np.argmin(vg))
        key = 'lt2' if p < 2 * q else 'ge2'
        if vz[j] < best[key][0]:
            best[key] = (float(vz[j]), (p, q), j + 1)
        if vg[i] < best['all_' + key][0]:
            best['all_' + key] = (float(vg[i]), (p, q), float(grid[i]))

    def exact_q(p, q, theta_mp):
        be = beta_exact_rec(m, p, q)
        mp.mp.dps = 50
        s = mp.mpf(1)
        for k in range(1, m + 1):
            c = Fraction(n - k, n) * be[k] ** 2 / (m * m)
            s += 2 * (mp.mpf(c.numerator) / c.denominator) * mp.cos(k * theta_mp)
        return s
    out = []
    for key in ('lt2', 'ge2'):
        val, (p, q), j = best[key]
        mp.mp.dps = 50
        ex = exact_q(p, q, 2 * mp.pi * j / n)
        out.append("C %s 2: min_j q(C,theta_j) = %.8f [50 digits: %s] at C = %.8g, j = %d (theta_j/pi = %.5f)"
                   % ('<' if key == 'lt2' else '>=', val, mp.nstr(ex, 12), p / q, j, 2 * j / n))
    for key in ('all_lt2', 'all_ge2'):
        val, (p, q), th = best[key]
        ex = exact_q(p, q, mp.mpf(th))
        out.append("C %s 2: min over all theta of q(C,theta) = %.8f [50 digits: %s] at C = %.8g, theta/pi = %.5f"
                   % ('<' if key == 'all_lt2' else '>=', val, mp.nstr(ex, 12), p / q, th / math.pi))
    if m in (29, 30, 100):
        row = []
        for C in (0.01, 0.1, 0.3, 0.5, 0.745, 1.0, 1.5, 1.9, 2.0, 2.2, 3.0, 5.0, 10.0, 100.0):
            p, q = dyadic(C)
            b = beta_float(m, p, q)
            coef = ck * (b / m) ** 2
            coef[0] = 0.5
            row.append("%g: %.4f" % (C, float((2.0 * COSZ.dot(coef)).min())))
        out.append("profile  C: min_j q(C,theta_j)   " + "; ".join(row))
    neg = [k for k in best if best[k][0] <= 0]
    print("m = %d (%d values of C, %.1f s)%s" % (m, len(Cs), time.time() - t0, "   *** NONPOSITIVE VALUE ***" if neg else ""))
    for line in out:
        print("   " + line)
