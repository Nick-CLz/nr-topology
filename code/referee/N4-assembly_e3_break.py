"""N4-assembly: experiments designed to break steps 4 and 5 (the conclusions M_J >= 0, P_zeta >= 0) and TARGET T.

Usage: python3 N4-assembly_e3_break.py m      (default 29; run separately for 29, 30 and other m)

A. table of tilde beta_k(C) for a pool of C: C -> 0 (1e-6 ...), m C of order 1..10, C -> 2 from both sides, C = 2, large C.
B. M_J(theta; zeta) = sum c_|k| prod_j tbeta_|k|(zeta_j) e^{ik theta} on a theta-grid (4001 points in [0, pi], refined near the
   minimum): all pairs from the pool (J = 2), random tuples for J = 3, 4, 6, 10, 40; minimum of M_J(theta)/M_J(0).
C. the profile sums P_zeta(theta) = sum omega(|k|/m) e^{ik theta} (entries >= 2 replaced by the factor 1 - x^2).
D. TARGET T: V(C_1, C_2, theta) for random pairs (log-uniform, near 2, tiny tau, huge tau), min over theta of V/cosh(m tau),
   and of (V - F_n)/(cosh(m tau) - 1).
Everything after the tables is double precision; the minima found are of relative size 1e-4 .. 1e-3, far above rounding.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_v, "1")
import sys
import math
import importlib
import itertools
import numpy as np
import mpmath as mp

L = importlib.import_module("N4-assembly_lib")


def dps_for(m, C, base=30):
    z = float(C) ** 2 / 4
    return base + int(m / 2 * math.log10(1.0 / (1.0 - z))) + 14


def table_row(m, C):
    """tilde beta_k(C), k = 0..m, as floats."""
    if C < 2:
        mp.mp.dps = dps_for(m, C)
    else:
        mp.mp.dps = 40
    Cm = mp.mpf(C)
    return np.array([float(L.tbeta(m, k, Cm)) for k in range(m + 1)])


def min_trig(coef, thetas, cosmat):
    """min over the grid of coef[0] + 2 sum_{k>=1} coef[k] cos(k theta), with local refinement."""
    vals = cosmat @ coef
    i = int(np.argmin(vals))
    lo = thetas[max(i - 1, 0)]
    hi = thetas[min(i + 1, len(thetas) - 1)]
    fine = np.linspace(lo, hi, 401)
    k = np.arange(len(coef))
    w = np.where(k == 0, 1.0, 2.0)
    fv = np.cos(np.outer(fine, k)) @ (w * coef)
    j = int(np.argmin(fv))
    return float(fv[j]), float(fine[j])


def main():
    m = int(sys.argv[1]) if len(sys.argv) > 1 else 29
    n = m + 1
    k = np.arange(m + 1)
    ck = 1 - k / n
    w = np.where(k == 0, 1.0, 2.0)
    thetas = np.linspace(0, math.pi, 4001)
    cosmat = np.cos(np.outer(thetas, k)) * w          # row: theta, col: k, with the weights 1, 2, 2, ...

    below = [1e-6, 1e-3, 0.3 / m, 1.0 / m, 2.0 / m, 3.5 / m, 5.0 / m, 7.5 / m, 10.0 / m, 15.0 / m, 0.745, 1.0, 1.3, 1.6, 1.9, 1.99, 1.9999]
    below = [c for c in below if c < 2]              # (for small m some of the values u/m exceed 2)
    if m < 20:                                       # the power series for g_e converges too slowly near C = 2 when m is small
        below = [c for c in below if c <= 1.9]
    above = [2.0, 2.0001, 2.01, 2.1, 2.5, 3.0, 4.0, 6.0, 10.0, 100.0, 1e4]
    pool = sorted(set(below)) + above
    tab = {C: table_row(m, C) for C in pool}
    bounded = all((tab[C] >= 0).all() and (tab[C] <= (m - k) * (1 + 1e-12)).all() for C in pool)
    print("A. m=%d: pool of %d values of C; 0 <= tbeta_k <= m-k on the pool: %s" % (m, len(pool), bounded))

    # ---------------- B: M_J
    res = {}
    worst = (1e9, None, None)
    def run(tup):
        nonlocal worst
        coef = ck.copy()
        for C in tup:
            coef = coef * (tab[C] / tab[C].max())      # the quotient M_J(theta)/M_J(0) does not depend on the scale; avoids underflow
        v, th = min_trig(coef, thetas, cosmat)
        M0 = float(np.sum(w * coef))
        r = v / M0
        cls = ("all<2" if all(C < 2 for C in tup) else "all>=2" if all(C >= 2 for C in tup) else "mixed") + (",has2" if any(C == 2.0 for C in tup) else "")
        key = (len(tup), cls)
        if key not in res or r < res[key][0]:
            res[key] = (r, tup, th)
        if r < worst[0]:
            worst = (r, tup, th)
    for tup in itertools.combinations_with_replacement(pool, 2):
        run(tup)
    rnd = np.random.RandomState(11)
    for J in (3, 4, 6, 10, 40):
        for _ in range(400):
            mode = rnd.randint(0, 4)
            if mode == 0:
                tup = tuple(pool[i] for i in rnd.randint(0, len(pool), size=J))
            elif mode == 1:
                tup = tuple(below[i] for i in rnd.randint(0, len(below), size=J))
            elif mode == 2:
                c = pool[rnd.randint(0, len(pool))]
                tup = (c,) * J
            else:
                tup = tuple(below[i] for i in rnd.randint(0, len(below), size=J - 1)) + (above[rnd.randint(0, len(above))],)
            run(tup)
    print("B. m=%d: min over theta of M_J(theta)/M_J(0) (in brackets: times m^2), by J and class:" % m)
    for key in sorted(res):
        r, tup, th = res[key]
        print("     J=%-2d %-12s %.4e [%.3f]  at theta = %.4f, tuple %s" % (key[0], key[1], r, r * m * m, th, str(tuple(round(c, 6) for c in tup))[:90]))
    print("   overall minimum %.4e (must be >= 0)" % worst[0])
    ok = worst[0] >= 0

    # ---------------- C: P_zeta
    worstP = (1e9, None, None)
    x = k / m
    one = 1 - x * x
    for tup in itertools.combinations_with_replacement(sorted(set(below)) + [None], 2):
        if all(c is None for c in tup):
            continue
        coef = ck.copy()
        for C in tup:
            coef = coef * (one if C is None else tab[C])
        v, th = min_trig(coef, thetas, cosmat)
        r = v / float(np.sum(w * coef))
        if r < worstP[0]:
            worstP = (r, tup, th)
    print("C. m=%d: min over theta of P_zeta(theta)/P_zeta(0), J = 2 (pairs from the entries < 2 and the factor 1-x^2): %.4e [%.3f/m^2] at theta = %.4f, tuple %s"
          % (m, worstP[0], worstP[0] * m * m, worstP[2], str(worstP[1])))
    ok = ok and worstP[0] >= 0

    # ---------------- D: TARGET T
    mp.mp.dps = 30
    rnd = np.random.RandomState(5)
    pairs = []
    for _ in range(260):
        c1, c2 = sorted(np.exp(rnd.uniform(math.log(1e-4), math.log(1e3), size=2)))
        pairs.append((c2, c1))
    for _ in range(120):                       # near 2, small tau
        c = 2 * math.exp(rnd.uniform(-0.3, 0.3))
        tau = 10 ** rnd.uniform(-4, -0.5)
        pairs.append((c * math.exp(tau), c))
    for _ in range(120):                       # C small (m C of order 1..10), moderate tau
        c = rnd.uniform(0.2, 12) / m
        tau = 10 ** rnd.uniform(-3, 0.5)
        pairs.append((c * math.exp(tau), c))
    minV = (1e9, None)
    minR = (1e9, None)
    Fn = cosmat @ ck
    for (C1, C2) in pairs:
        if not C1 > C2:
            continue
        tau = math.log(C1 / C2)
        Lk = np.array([float(mp.log(L.gk(m, kk, mp.mpf(C1)) / L.gk(m, kk, mp.mpf(C2)))) for kk in range(m + 1)])
        # divide everything by cosh(m tau):  cosh(L_k)/cosh(m tau) = (e^{L_k - m tau} + e^{-L_k - m tau})/(1 + e^{-2 m tau})
        den = 1 + math.exp(-2 * m * tau)
        ch = (np.exp(Lk - m * tau) + np.exp(-Lk - m * tau)) / den
        coef = ck * ch
        coef[0] = 1.0
        vals = cosmat @ coef
        v = float(vals.min())
        if v < minV[0]:
            minV = (v, (C1, C2))
        # (V - F_n)/(cosh(m tau) - 1), in the same normalisation
        fn_n = Fn * (2 * math.exp(-m * tau) / den)        # F_n / cosh(m tau)
        one_n = 2 * math.exp(-m * tau) / den
        if 1 - one_n > 1e-9:
            rr = float(((vals - fn_n) / (1 - one_n)).min())
            if rr < minR[0]:
                minR = (rr, (C1, C2))
    print("D. m=%d: %d pairs: min over pairs and theta of V/cosh(m tau) = %.4e at (C1, C2) = (%.6g, %.6g)  (TARGET T: > 0)" % (m, len(pairs), minV[0], minV[1][0], minV[1][1]))
    print("   min of (V - F_n)/(cosh(m tau) - 1) = %.4f at (%.6g, %.6g)" % (minR[0], minR[1][0], minR[1][1]))
    ok = ok and minV[0] > 0
    print("ALL OK" if ok and bounded else "SOME FAILED")


if __name__ == "__main__":
    main()
