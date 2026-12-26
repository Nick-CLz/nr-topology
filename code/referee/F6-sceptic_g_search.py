#!/usr/bin/env python3
"""
F6-sceptic, part g.  NUMERICAL control experiment (float64): a blind solution search for the system
    E_k(x;H) = 0,  k = 1..n-1        (p = n-1; coefficients of sum_j (H+|z-x_j|^2)^{n-1})
by Levenberg-Marquardt from random starting points with prescribed norm.

Purpose: the same search must (a) find ONLY regular n-gons where the paper claims rigidity
(H >= 0, and -1 <= H < 0 by Prop negative(ii)), and (b) FIND non-regular solutions where the paper
says that they exist (H < -1) or where one equation is missing (p = n-2).  A search proves nothing
about (a); it only shows that the claims are not contradicted by a method that is able to find
counterexamples.

Run:  python3 F6-sceptic_g_search.py
"""
import os
import sys
from math import factorial

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")          # one core only (shared machine)
import numpy as np  # noqa: E402

rng = np.random.default_rng(2026)
FAIL = []


def check(name, ok, info=""):
    print(("PASS  " if ok else "FAIL  ") + name + ("   " + info if info else ""))
    if not ok:
        FAIL.append(name)


def gam(p, k, l):
    return factorial(p) / (factorial(l) * factorial(l + k) * factorial(p - 2 * l - k))


def E(x, H, p, kmax):
    """E_k, k=1..kmax, for the integer exponent p."""
    out = []
    a2 = np.abs(x) ** 2
    for k in range(1, kmax + 1):
        s = 0
        for l in range(0, (p - k) // 2 + 1):
            s = s + gam(p, k, l) * a2 ** l * (H + 1 + a2) ** (p - 2 * l - k)
        out.append(np.sum(x ** k * s))
    return np.array(out)


def residual(v, H, p, kmax, rho):
    n = len(v) // 2
    x = v[:n] + 1j * v[n:]
    e = E(x, H, p, kmax)
    scale = np.array([rho ** k * (1 + abs(H) + rho ** 2) ** (p - k) for k in range(1, kmax + 1)])
    e = e / scale
    return np.concatenate([e.real, e.imag, [np.sum(np.abs(x) ** 2) / rho ** 2 - 1.0]])


def solve(v, H, p, kmax, rho, iters=80):
    lam = 1e-2
    f = residual(v, H, p, kmax, rho)
    c = f @ f
    for _ in range(iters):
        J = np.empty((len(f), len(v)))
        for i in range(len(v)):
            d = np.zeros(len(v))
            d[i] = 1e-7 * max(1.0, abs(v[i]))
            J[:, i] = (residual(v + d, H, p, kmax, rho) - residual(v - d, H, p, kmax, rho)) / (2 * d[i])
        A = J.T @ J
        g = J.T @ f
        while True:
            step = np.linalg.solve(A + lam * np.diag(np.diag(A) + 1e-12), -g)
            f2 = residual(v + step, H, p, kmax, rho)
            c2 = f2 @ f2
            if c2 < c:
                v, f, c = v + step, f2, c2
                lam = max(lam / 5, 1e-12)
                break
            lam *= 7
            if lam > 1e12:
                return v, c
        if c < 1e-26:
            break
    return v, c


def regular_defect(x):
    """0 iff x is a regular n-gon: all |x_j| equal and all x_j^n equal and the x_j distinct."""
    n = len(x)
    r = np.abs(x)
    d1 = (r.max() - r.min()) / r.max()
    w = (x / r) ** n
    d2 = np.abs(w - w[0]).max()
    ang = np.sort(np.angle(x) % (2 * np.pi))
    gaps = np.concatenate([np.diff(ang), [ang[0] + 2 * np.pi - ang[-1]]])      # the n circular gaps
    d3 = np.abs(gaps - 2 * np.pi / n).max()
    return max(d1, d2, d3)


def _selftest_defect():
    for n in (2, 3, 4, 7):
        for _ in range(50):
            x = 1.3 * np.exp(2j * np.pi * rng.permutation(n) / n + 1j * rng.uniform(0, 7))
            assert regular_defect(x) < 1e-9
            y = x.copy()
            y[0] *= 1.01
            assert regular_defect(y) > 1e-3
            y = x.copy()
            y[0] *= np.exp(0.01j)
            assert regular_defect(y) > 1e-3
    if True:
        y = 1.3 * np.exp(2j * np.pi * np.arange(3) / 3)
        y[0] = -y[0]
        assert regular_defect(y) > 1e-3


_selftest_defect()


def campaign(n, H, p, kmax, rhos, starts):
    found_reg = found_non = 0
    worst_non = None
    for rho in rhos:
        for _ in range(starts):
            x0 = rng.normal(size=n) + 1j * rng.normal(size=n)
            x0 *= rho / np.linalg.norm(x0)
            v, c = solve(np.concatenate([x0.real, x0.imag]), H, p, kmax, rho)
            if c < 1e-22:
                x = v[:n] + 1j * v[n:]
                if np.abs(x).min() < 1e-6 * rho:
                    continue
                dfc = regular_defect(x)
                if dfc < 1e-6:
                    found_reg += 1
                elif dfc > 1e-3:
                    found_non += 1
                    worst_non = x
    return found_reg, found_non, worst_non


# (a) settings where the paper claims rigidity
total_reg = 0
ok = True
for (n, H) in [(3, 0.0), (3, 2.5), (4, 0.0), (4, 0.6), (5, 0.0), (3, -0.5), (4, -0.9), (3, -1.0), (5, -1.0)]:
    reg, non, _ = campaign(n, H, n - 1, n - 1, rhos=(0.6, 1.0, 2.5), starts=8)
    ok &= (non == 0) and (reg > 0)
    total_reg += reg
    print("      n=%d H=%5.2f p=n-1: converged to a regular n-gon %3d times, to a non-regular solution %d times" % (n, H, reg, non))
check("G1  rigidity settings (H>=0; -1<=H<0): every converged run is a regular n-gon", ok, "%d converged runs" % total_reg)

# (b) settings with non-regular solutions
ok = True
for (n, H) in [(3, -1.5), (4, -1.5), (5, -2.0)]:
    R = np.sqrt(-1 - H)
    reg, non, x = campaign(n, H, n - 1, n - 1, rhos=(R * np.sqrt(n),), starts=20)
    ok &= non > 0
    print("      n=%d H=%5.2f p=n-1, ||x||=R sqrt(n): regular %3d, non-regular %3d;  example radii %s" %
          (n, H, reg, non, None if x is None else np.round(np.abs(x), 4)))
check("G2  H<-1: the search finds non-regular solutions (as Prop negative(i) says)", ok)
ok = True
for (n, H) in [(3, 0.0), (4, 0.0), (5, 1.0)]:
    reg, non, x = campaign(n, H, n - 2, n - 2, rhos=(1.0, 2.0), starts=6)
    ok &= non > 0
    print("      n=%d H=%5.2f p=n-2 (only n-2 equations): regular %3d, non-regular %3d" % (n, H, reg, non))
check("G3  p=n-2: the search finds non-regular solutions (as expected from the count of equations)", ok)

print()
if FAIL:
    print("FAILED:", FAIL)
    sys.exit(1)
print("all checks of part g passed")
