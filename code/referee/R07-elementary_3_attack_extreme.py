#!/usr/bin/env python3
"""
R07-elementary, part 3.  Attack on the STATEMENT of Lemma lem:elementary, independent of its proof.

For m in {29,30,35,50,100,1000} and J in {2,3,4,10,50} the quantity

    Phi = [ a sigma + x min(sigma U, mu* U) - 2 x D q ] / sigma

is minimised over x in (0,1) and over the EXTREME configurations of (sigma_1..sigma_J):
k of the sigma_j at the lower bound s_*(x) = max(1/2, vartheta_m/(vartheta_m+t)) and J-k at 1,
k = 0..J.  NUMERICAL (double precision) on a grid of about 60000 values of x (uniform, and
geometric towards x=0, towards x=1 and around t = vartheta_m), followed by a bounded scalar
minimisation; the smallest value of every (m,J) is then recomputed in EXACT rational
arithmetic at a rational x next to the minimiser.

Run:  python3 code/referee/R07-elementary_3_attack_extreme.py
"""
import os
import sys
from fractions import Fraction as Fr
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")          # one thread only: the machine is shared
import numpy as np
from scipy.optimize import minimize_scalar


def phi_float(m, x, k, J):
    """Phi for k coordinates at s_* and J-k at 1 (numpy, vectorised in x)."""
    a = m / (m + 1.0)
    t = 1.0 - x * x
    th = (8.0 * m + 4.0) / (3.0 * m * m)
    s = np.maximum(0.5, th / (th + t))
    sigma = k * s + (J - k)
    D = (1.0 - a * x) / t
    U = 2 * a * x - 1 + 2 * x * x * D * sigma
    g = lambda v: v * (1 + t - v) / (1 - x * x * v)
    mu = k * g(s) + (J - k) * 1.0          # g(1) = t/(1-x^2) = 1
    q = k * s * (2 - s) + (J - k)
    lhs = a * sigma + x * np.minimum(sigma * U, mu * U) - 2 * x * D * q
    return lhs / sigma


def phi_exact(m, x, k, J):
    m = Fr(m); x = Fr(x)
    a = m / (m + 1)
    t = 1 - x * x
    th = (8 * m + 4) / (3 * m * m)
    s = max(Fr(1, 2), th / (th + t))
    sig = [s] * k + [Fr(1)] * (J - k)
    sigma = sum(sig)
    D = (1 - a * x) / t
    U = 2 * a * x - 1 + 2 * x * x * D * sigma
    mu = sum(v * (1 + t - v) / (1 - x * x * v) for v in sig)
    q = sum(v * (2 - v) for v in sig)
    lhs = a * sigma + x * min(sigma * U, mu * U) - 2 * x * D * q
    return lhs / sigma, U, s


def grid(m):
    th = (8.0 * m + 4.0) / (3.0 * m * m)
    xb = np.sqrt(1 - th)
    parts = [np.linspace(1e-9, 1 - 1e-9, 40001),
             np.logspace(-15, -1, 3001),                       # x -> 0
             1 - np.logspace(-15, -1, 6001),                   # x -> 1
             np.sqrt(np.clip(1 - th * np.logspace(-6, 1, 6001), 1e-18, None)),   # t = vartheta_m * 10^(-6..1)
             xb + np.linspace(-1e-3, 1e-3, 2001),
             np.linspace(0.3, 0.6, 4001)]
    xs = np.unique(np.concatenate(parts))
    return xs[(xs > 0) & (xs < 1)]


ms = [29, 30, 35, 50, 100, 1000]
Js = [2, 3, 4, 10, 50]
allpos = True
print("minimum of Phi = lhs/sigma over x in (0,1) and the extreme configurations (k at s_*, J-k at 1)")
print("%5s %3s %3s  %-16s %-22s %-10s %s" % ("m", "J", "k", "x (float)", "Phi (float, refined)", "sign of U", "Phi exact at rational x (decimal)"))
summary = {}
for m in ms:
    xs = grid(m)
    for J in Js:
        best = None
        for k in range(J + 1):
            v = phi_float(m, xs, k, J)
            i = int(np.argmin(v))
            if best is None or v[i] < best[0]:
                best = (v[i], k, i)
            if not np.all(v > 0):
                allpos = False
        v0, k, i = best
        lo = xs[max(i - 1, 0)]; hi = xs[min(i + 1, len(xs) - 1)]
        res = minimize_scalar(lambda z: float(phi_float(m, np.array([z]), k, J)[0]), bounds=(lo, hi),
                              method='bounded', options={'xatol': 1e-13})
        xstar = res.x if res.fun <= v0 else xs[i]
        vref = min(res.fun, v0)
        xr = Fr(xstar).limit_denominator(10**6)
        ve, Ue, se = phi_exact(m, xr, k, J)
        if ve <= 0:
            allpos = False
        summary[(m, J)] = (vref, k, xstar, ve, xr)
        print("%5d %3d %3d  %-16.10f %-22.14f %-10s %.14f  (x=%s, s_*=%s)" % (
            m, J, k, xstar, vref, "U>=0" if Ue >= 0 else "U<0", float(ve), xr, se))

print()
print("exact value of Phi at the rational points above, as fractions, for J = 2:")
for m in ms:
    vref, k, xstar, ve, xr = summary[(m, 2)]
    print("  m=%d: x=%s, k=%d:  Phi = %s/%s" % (m, xr, k, ve.numerator, ve.denominator))

print("exact value of Phi at simple rational points next to the minimisers (J = 2, sigma_1 = sigma_2 = s_* = 1/2):")
for m, xq in ((29, Fr(5, 11)), (29, Fr(9, 20)), (30, Fr(5, 11)), (35, Fr(9, 20)), (50, Fr(4, 9)), (100, Fr(4, 9)), (1000, Fr(7, 16))):
    ve, Ue, se = phi_exact(m, xq, 2, 2)
    assert se == Fr(1, 2) and Ue > 0
    if ve <= 0:
        allpos = False
    print("  m=%d, x=%s:  Phi = %s = %.10f" % (m, xq, ve, float(ve)))

print()
print("which k gives the minimum, and the minimum over x, for every k (m = 29):")
m = 29
xs = grid(m)
for J in Js:
    row = []
    for k in range(J + 1):
        v = phi_float(m, xs, k, J)
        row.append((float(v.min()), k))
    row_s = ", ".join("k=%d: %.6f" % (k, v) for v, k in (row if J <= 4 else row[:2] + row[-3:]))
    print("  J=%2d: %s   (min at k=%d)" % (J, row_s, min(row)[1]))

print()
print("behaviour at the ends of (0,1) (m = 29, J = 2, all extreme configurations):")
for xx in [1e-12, 1e-6, 1e-3, 1 - 1e-3, 1 - 1e-6, 1 - 1e-9, 1 - 1e-12]:
    vals = [float(phi_float(29, np.array([xx]), k, 2)[0]) for k in range(3)]
    print("  x = %-22.15g  Phi(k=0,1,2) = %s" % (xx, ", ".join("%.6g" % v for v in vals)))
print("exact values next to the ends (m = 29, J = 2):")
for xx in [Fr(1, 10**12), Fr(1, 10**30), 1 - Fr(1, 10**12), 1 - Fr(1, 10**30)]:
    vals = [phi_exact(29, xx, k, 2)[0] for k in range(3)]
    print("  x = %s : Phi(k=0,1,2) = %s" % (xx if xx < Fr(1, 2) else "1-%s" % (1 - xx), ", ".join("%.6g" % float(v) for v in vals)))

print()
print("further values, not in the list of the task (real m, very large m, very large J), extreme configurations:")
for m in (29.000001, 29.5, 64.25, 1e4, 1e6):
    xs = grid(m)
    for J in (2, 1000):
        best = None
        for k in (range(J + 1) if J <= 4 else (0, 1, 2, J // 2, J - 2, J - 1, J)):
            v = phi_float(m, xs, k, J)
            i = int(np.argmin(v))
            if best is None or v[i] < best[0]:
                best = (float(v[i]), k, float(xs[i]))
            if not np.all(v > 0):
                allpos = False
        print("  m = %-12s J = %-5d min Phi = %.10f at x = %.8f, k = %d" % (m, J, best[0], best[2], best[1]))

print()
print("ALL VALUES POSITIVE" if allpos else "A NON-POSITIVE VALUE WAS FOUND")
sys.exit(0 if allpos else 1)
