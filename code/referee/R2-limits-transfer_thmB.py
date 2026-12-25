#!/usr/bin/env python3
"""Referee R2-limits-transfer -- Theorem B (thm:B, rigidity of the large-shift limit), paper/main.tex Section 5.2.

Tested:
  (0) the limit claim: f_k(sqrt(1+H) x) / (1+H)^(m-k/2) -> binom(m,k) x^k (1+x^2)^(m-k) as H -> infinity
      (rate ~ 1/H)                                                                          [mpmath, 40 digits]
  (1) phi_k(r) = r^k (alpha + r^2)^(m-k) = r^m (2 sqrt(alpha) cosh u)^(m-k),  r = sqrt(alpha) e^u;
      Lambda_k - Lambda_m = (m-k) sigma, Lambda_m = m (u-v), sigma = log(cosh u / cosh v);
      V_phi (from Definition (eq:K),(eq:V), raw phi_k) = [cosh m(u-v) - cosh m sigma] + V_inf(sigma, theta)
      for random alpha, r, s, theta                                                         [mpmath, 60 digits]
  (2) |sigma| < |u - v| for u != v: random pairs, near-diagonal pairs and pairs with huge |u|, |v|
      (where |sigma|/|u-v| -> 1)                                                            [mpmath, 60 digits]
  (3) FINE GRID: for n in {2,3,4,7,19,100}, pairs (u, v) from a 15-point grid in [-8, 8] (all unordered pairs,
      including v = -u where sigma = 0 and r != s), near-diagonal pairs v = u + eps (eps = 1e-10 .. 0.1) and
      theta = pi j/N (N >= 1440; N = 24 n for n = 100):
          V_phi(r,s,theta) >= [cosh m(u-v) - cosh m sigma] + D_1(|sigma|) > 0.
      Kernel coefficients are computed from the RAW definition phi_k(r) = r^k (1 + r^2)^(m-k) (alpha = 1),
      mpmath 150 digits -> fixed point 2^-400, exact integer dot products (as in ..._thmA.py).
  (5) FLOAT ONLY, independent implementation (trusted helper code/nrcore.py, pair_V with FFT): the same lower
      bound on 20000 random pairs (u, v) in [-6, 6]^2 (10% near-diagonal, 5% with v = -u) x 32 n angles.
  (4) the convexity statement of the Introduction ("in the two limits the coefficient sequence is convex"):
      second differences of (cosh m(u-v), c_1 cosh((m-1) sigma), ..., c_m, 0, ...) are >= 0.
"""
import os
import sys
import time
import random
from operator import mul

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..'))

P = 400
ONE = 1 << P
NS = (2, 3, 4, 7, 19, 100)
FAIL = []


def check(cond, msg):
    if not cond:
        FAIL.append(msg)
        print("   *** FAIL:", msg)


def fix(x):
    return int(mp.floor(mp.ldexp(x, P) + mp.mpf(1) / 2))


def c(k, n):
    return mp.mpf(n - k) / n


def V_def(n, r, s, theta, phi):
    m = n - 1

    def K(a, b):
        return 1 + 2 * mp.fsum(c(k, n) * phi(k, a) / phi(k, b) * mp.cos(k * theta) for k in range(1, m + 1))
    pr, ps = phi(m, r), phi(m, s)
    return (ps ** 2 * K(r, s) + pr ** 2 * K(s, r)) / (2 * pr * ps)


def V_inf(n, tau, theta):
    m = n - 1
    return mp.cosh(m * tau) + 2 * mp.fsum(c(k, n) * mp.cosh((m - k) * tau) * mp.cos(k * theta) for k in range(1, m + 1))


def D1_inf(n, tau):
    m = n - 1
    d = [c(k, n) * mp.cosh((m - k) * tau) for k in range(0, n + 1)] + [mp.mpf(0)] * 2
    return d[0] - 2 * d[1] + d[2]


def f_k(n, H, k, r):
    """eq:fk, explicit sum"""
    m = n - 1
    return mp.fsum(mp.factorial(m) / (mp.factorial(b) * mp.factorial(b + k) * mp.factorial(m - 2 * b - k))
                   * r ** (2 * b + k) * (H + 1 + r ** 2) ** (m - 2 * b - k) for b in range(0, (m - k) // 2 + 1))


def part0():
    print("== (0) large-shift limit: f_k(sqrt(1+H) x)/(1+H)^(m-k/2) -> binom(m,k) x^k (1+x^2)^(m-k)   [mpmath, 40 digits] ==")
    mp.mp.dps = 40
    for n in (2, 3, 4, 7, 19):
        m = n - 1
        rows = []
        for H in (mp.mpf(10) ** 2, mp.mpf(10) ** 4, mp.mpf(10) ** 6):
            worst = mp.mpf(0)
            for x in (mp.mpf('0.3'), mp.mpf(1), mp.mpf('2.2')):
                for k in range(1, m + 1):
                    lhs = f_k(n, H, k, mp.sqrt(1 + H) * x) / (1 + H) ** (m - mp.mpf(k) / 2)
                    rhs = mp.binomial(m, k) * x ** k * (1 + x ** 2) ** (m - k)
                    worst = max(worst, abs(lhs / rhs - 1))
            rows.append(worst)
        ok = rows[0] >= rows[1] >= rows[2] and rows[2] < mp.mpf('1e-3')
        check(ok, f"(0) n={n}")
        print(f"   n={n:3d}: max rel. deviation at H = 1e2, 1e4, 1e6: " + ", ".join(mp.nstr(x, 3) for x in rows))


def part1():
    print("== (1) identities in the proof of Theorem B   [mpmath, 60 digits] ==")
    mp.mp.dps = 60
    rnd = random.Random(21)
    for n in NS:
        m = n - 1
        e_phi = e_lam = e_V = mp.mpf(0)
        for trial in range(8 if n < 50 else 3):
            alpha = mp.mpf(10) ** mp.mpf(rnd.uniform(-3, 3))
            u = mp.mpf(rnd.uniform(-3, 3))
            v = mp.mpf(rnd.uniform(-3, 3))
            if trial == 0:
                v = -u                      # sigma = 0, r != s
            r = mp.sqrt(alpha) * mp.e ** u
            s = mp.sqrt(alpha) * mp.e ** v
            th = mp.mpf(rnd.uniform(0, 7))
            phi = lambda k, x: x ** k * (alpha + x ** 2) ** (m - k)
            sigma = mp.log(mp.cosh(u) / mp.cosh(v))
            for k in range(1, m + 1):
                e_phi = max(e_phi, abs(phi(k, r) / (r ** m * (2 * mp.sqrt(alpha) * mp.cosh(u)) ** (m - k)) - 1))
                Lk = mp.log(phi(k, r) / phi(k, s))
                Lm = mp.log(phi(m, r) / phi(m, s))
                e_lam = max(e_lam, abs(Lk - Lm - (m - k) * sigma), abs(Lm - m * (u - v)))
            lhs = V_def(n, r, s, th, phi)
            rhs = (mp.cosh(m * (u - v)) - mp.cosh(m * sigma)) + V_inf(n, sigma, th)
            e_V = max(e_V, abs(lhs - rhs) / mp.cosh(m * (u - v)))
        check(e_phi < mp.mpf(10) ** (-50) and e_lam < mp.mpf(10) ** (-50) and e_V < mp.mpf(10) ** (-50), f"(1) n={n}")
        print(f"   n={n:4d}: phi_k identity rel err {mp.nstr(e_phi, 3)};  Lambda identities abs err {mp.nstr(e_lam, 3)};  "
              f"V_phi = bracket + V_inf(sigma) rel err {mp.nstr(e_V, 3)}")


def part2():
    print("== (2) |sigma| < |u - v| for u != v   [mpmath, 60 digits] ==")
    mp.mp.dps = 60
    rnd = random.Random(4)
    worst = mp.mpf(0)
    bad = 0
    cnt = 0
    pairs = []
    for _ in range(20000):
        u = mp.mpf(rnd.uniform(-12, 12))
        v = mp.mpf(rnd.uniform(-12, 12))
        pairs.append((u, v))
    for _ in range(4000):
        u = mp.mpf(rnd.uniform(-12, 12))
        pairs.append((u, u + mp.mpf(10) ** mp.mpf(rnd.uniform(-25, -1))))
    for big in (30, 60, 120):                        # tanh -> 1: ratio -> 1 from below
        pairs.append((mp.mpf(big), mp.mpf(big) + 1))
        pairs.append((-mp.mpf(big), -mp.mpf(big) - mp.mpf('0.001')))
    for (u, v) in pairs:
        if u == v:
            continue
        mp.mp.dps = 140 if abs(u) > 25 else 60
        sigma = mp.log(mp.cosh(u)) - mp.log(mp.cosh(v))
        ratio = abs(sigma) / abs(u - v)
        cnt += 1
        if not ratio < 1:
            bad += 1
        worst = max(worst, ratio)
    mp.mp.dps = 60
    check(bad == 0, "(2)")
    print(f"   {cnt} pairs: violations of |sigma| < |u-v|: {bad};  max |sigma|/|u-v| = 1 - {mp.nstr(1 - worst, 5)}")


def part3():
    print("== (3) FINE GRID: V_phi >= [cosh m(u-v) - cosh m sigma] + D_1(|sigma|) > 0  [mpmath tables, exact integer dot products] ==")
    mp.mp.dps = 150
    U = [mp.mpf(x) for x in ('-8', '-4', '-2', '-1', '-0.5', '-0.2', '-0.05', '0', '0.05', '0.2', '0.5', '1', '2', '4', '8')]
    pairs = [(U[i], U[j]) for i in range(len(U)) for j in range(i)]
    for u in U:
        for eps in ('1e-10', '1e-6', '1e-3', '0.1'):
            pairs.append((u, u + mp.mpf(eps)))
    for n in NS:
        t0 = time.time()
        m = n - 1
        q = max(24, -(-1440 // n))
        N = n * q
        T = [fix(mp.cos(mp.pi * i / N)) for i in range(0, 2 * N)]
        cols = [[T[(k * j) % (2 * N)] for k in range(0, m + 1)] for j in range(0, N + 1)]
        tol = (4 * m + 8) << P                        # rounding error bound, in units of 2^(-2P)
        bad = 0
        g_min = None
        g_arg = None
        g_minV = None
        g_argV = None
        npts = 0
        nanti = 0
        for (u, v) in pairs:
            r, s = mp.e ** u, mp.e ** v                         # alpha = 1
            # raw definition: q_k = [phi_k(r)/phi_k(s)] / [phi_m(r)/phi_m(s)],  phi_k(x) = x^k (1+x^2)^(m-k)
            ratio_m = (r / s) ** m
            w0 = (ratio_m + 1 / ratio_m) / 2                    # cosh Lambda_m
            w = [mp.mpf(1)]
            for k in range(1, m + 1):
                qk = (r / s) ** k * ((1 + r * r) / (1 + s * s)) ** (m - k) / ratio_m
                w.append(c(k, n) * (qk + 1 / qk) / 2 / w0)      # c_k cosh(Lambda_k - Lambda_m) / cosh Lambda_m
            W = [fix(w[0])] + [2 * fix(x) for x in w[1:]]
            sigma = mp.log(mp.cosh(u) / mp.cosh(v))
            if sigma == 0:
                nanti += 1
            bracket = mp.cosh(m * (u - v)) - mp.cosh(m * sigma)
            LB = (bracket + D1_inf(n, abs(sigma))) / w0         # normalised lower bound claimed by the proof
            if not (LB > 0 and bracket > 0):
                bad += 1
            LBf = fix(LB)
            vmin = None
            jmin = None
            for j, col in enumerate(cols):
                val = sum(map(mul, W, col))
                if vmin is None or val < vmin:
                    vmin, jmin = val, j
            npts += len(cols)
            if vmin - LBf * ONE < -tol:
                bad += 1
            rel = mp.mpf(vmin - LBf * ONE) / (mp.mpf(LBf) * ONE)
            if g_min is None or rel < g_min:
                g_min, g_arg = rel, (u, v, mp.mpf(jmin) / N)
            vrel = mp.mpf(vmin) / ONE / ONE * w0 / (mp.cosh(m * (u - v)) - 1)     # min_theta V / (cosh m(u-v) - 1)
            if g_minV is None or vrel < g_minV:
                g_minV, g_argV = vrel, (u, v, mp.mpf(jmin) / N)
        check(bad == 0, f"(3) n={n}: {bad} violations")
        print(f"   n={n:4d}: {len(pairs)} pairs ({nanti} with sigma=0, r!=s) x {N + 1} theta = {npts} points; violations: {bad};  "
              f"min (V-LB)/LB = {mp.nstr(g_min, 4)} at (u,v,theta/pi)=({mp.nstr(g_arg[0], 4)},{mp.nstr(g_arg[1], 12)},{mp.nstr(g_arg[2], 5)});  "
              f"min V/(cosh m(u-v) - 1) = {mp.nstr(g_minV, 5)} at ({mp.nstr(g_argV[0], 4)},{mp.nstr(g_argV[1], 12)},{mp.nstr(g_argV[2], 5)})"
              f"   [{time.time() - t0:.1f}s]")


def part4():
    print("== (4) convexity of the coefficient sequence of S_alpha (Introduction, 'in the two limits ... convex')  [mpmath, 60 digits] ==")
    mp.mp.dps = 60
    rnd = random.Random(77)
    for n in NS:
        m = n - 1
        ok = True
        for trial in range(40):
            u = mp.mpf(rnd.uniform(-4, 4))
            v = -u if trial < 3 else mp.mpf(rnd.uniform(-4, 4))
            if u == v:
                continue
            sigma = mp.log(mp.cosh(u) / mp.cosh(v))
            d = [mp.cosh(m * (u - v))] + [c(k, n) * mp.cosh((m - k) * sigma) for k in range(1, n + 1)] + [mp.mpf(0)] * 2
            D = [d[j - 1] - 2 * d[j] + d[j + 1] for j in range(1, n + 2)]
            # tolerance for the exact zeros D_j = 0 (2 <= j <= m-1) when sigma = 0
            ok &= all(x >= -mp.mpf(10) ** (-50) for x in D) and D[0] > 0
        check(ok, f"(4) n={n}")
        print(f"   n={n:4d}: all second differences >= 0 and D_1 > 0 on 40 random pairs (3 with v = -u): {ok}")


def part5_float():
    print("== (5) FLOAT ONLY, independent implementation (nrcore.pair_V): V_phi >= bracket + D_1(|sigma|) > 0 ==")
    import numpy as np
    import nrcore as nc
    rng = np.random.default_rng(7)
    for n in NS:
        m = n - 1
        k = np.arange(m + 1)
        worst = np.inf
        vmin = np.inf
        npairs = 20000 if n < 50 else 6000
        for it in range(npairs):
            u = rng.uniform(-6, 6)
            t = rng.random()
            if t < 0.10:
                v = u + 10 ** rng.uniform(-3, -0.5) * rng.choice([-1, 1])
            elif t < 0.15:
                v = -u
            else:
                v = rng.uniform(-6, 6)
            if abs(u - v) < 1e-3:
                continue
            sigma = nc.logcosh(u) - nc.logcosh(v)
            val = nc.pair_V(n, (m - k) * sigma, np.zeros(m + 1), u - v, N=32 * n)     # V_phi / cosh(m (u - v))
            lc = nc.logcosh(m * (u - v))
            e = lambda j: np.exp(nc.logcosh((m - j) * sigma) - lc)
            D1 = e(0) - 2 * (1 - 1 / n) * e(1) + ((1 - 2 / n) * e(2) if n >= 3 else 0.0)   # D_1(sigma)/cosh(m(u-v))
            LB = (1.0 - e(0)) + D1                                                       # bracket + D_1, normalised
            worst = min(worst, (val.min() - LB) / LB)
            vmin = min(vmin, val.min() / (1 - np.exp(-lc)))                              # V / (cosh(m(u-v)) - 1)
        check(worst > -1e-6 and vmin > 0, f"(5) n={n}: {worst} {vmin}")
        print(f"   n={n:4d}: {npairs} pairs x {32 * n} theta: min (V-LB)/LB = {worst:.3e} (float; >= -1e-6 required);  "
              f"min V/(cosh m(u-v) - 1) = {vmin:.5f} > 0")


if __name__ == "__main__":
    t00 = time.time()
    part0()
    part1()
    part2()
    part3()
    part4()
    part5_float()
    print(f"total time {time.time() - t00:.1f}s")
    print("RESULT:", "ALL CHECKS PASSED" if not FAIL else f"{len(FAIL)} FAILURES: {FAIL}")
