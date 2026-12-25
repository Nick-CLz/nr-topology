#!/usr/bin/env python3
"""Referee R2-limits-transfer -- Theorem A (thm:A, rigidity at infinity): checks of the proof.

What is tested (paper/main.tex, Section 5.1, eq. (Vinf) and the proof of Theorem A):
  (1) V_phi from Definition (eq:K),(eq:V) with phi_k(r) = r^{2m-k} equals eq:Vinf
      (mpmath, 60 digits, random r, s, theta).
  (2) phi''(t) formula for phi(t) = (1 - t/n) cosh((m - t) tau): compared with mp.diff, sign on [0, m],
      and (information) sign on (m, n].
  (3) second differences D_j, 1 <= j <= n+2: D_j > 0 (1 <= j <= m-1), D_m = (2/n)(cosh tau - 1),
      D_n = 1/n, D_j = 0 (j > n); the n = 2 list.
  (4) Abel identity (Lemma lem:convex) sum_j D_j S_j(theta) = V_inf(tau, theta).
  (5) FINE GRID: V_inf(tau, theta) >= D_1(tau) > 0 for n in {2,3,4,7,19,100}, tau on a geometric grid
      10^-12 .. 10^1.5 (109 values, plus a few generic values), theta = pi j/N, j = 0..N (N >= 1440, N = 24 n
      for n = 100; all Fejer zeros are grid points).

  (6) small-tau asymptotics D_1 ~ tau^2 (3n-5)/n (so D_1 > 0 is not a rounding artefact near the diagonal), and
      the closed form D_1 = 2 cosh((m-1)tau)(cosh tau - 1) + (2/n)(cosh((m-1)tau) - cosh((m-2)tau)) >= cosh tau - 1.
  (7) FLOAT ONLY, independent implementation (trusted helper code/nrcore.py, pair_V with FFT): V_inf >= D_1 on
      2000 tau in [1e-2, 12] x 64 n angles.
  (8) blow-up limit: f_k(L r)/L^(2m-k) -> binom(m,k) r^(2m-k) as L -> infinity for fixed H (rate L^-2); and the
      same quotient with H = L^2 does NOT converge to that limit (the statement needs H fixed, or (1+H)/L^2 -> 0).
  (9) second differences for large n (607, 2000, 32769): all D_j > 0, 1 <= j <= n   [mpmath, 60 digits].

Arithmetic: tables (cosh ratios, cosines) are computed with mpmath at 150 digits and rounded to fixed point
with P = 400 fractional bits; the cosine sums are then exact integer dot products.  Error bound: each of the
m+1 coefficients and each cosine is rounded by at most 2^-401, all are <= 1 in modulus and the coefficients
k >= 1 enter with a factor 2, so the computed value of (V - D_1)/cosh(m tau) differs from the exact one by
less than (4m+8) 2^-400; the assertions use this as tolerance.  Not interval arithmetic, but every reported
margin exceeds the error bound by > 70 orders of magnitude, except where equality holds exactly
(n = 2, theta = pi).
"""
import os
import sys
import time
import random
from operator import mul

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..'))   # code/ (nrcore.py lives there; not needed in this script)

P = 400
ONE = 1 << P
NS = (2, 3, 4, 7, 19, 100)
FAIL = []


def check(cond, msg):
    if not cond:
        FAIL.append(msg)
        print("   *** FAIL:", msg)


def fix(x):
    """round an mpf to fixed point with P fractional bits"""
    return int(mp.floor(mp.ldexp(x, P) + mp.mpf(1) / 2))


def c(k, n):
    return mp.mpf(n - k) / n


def V_def(n, r, s, theta, phi):
    """V_phi straight from Definition (eq:K), (eq:V); no simplification."""
    m = n - 1

    def K(a, b):
        return 1 + 2 * mp.fsum(c(k, n) * phi(k, a) / phi(k, b) * mp.cos(k * theta) for k in range(1, m + 1))
    pr, ps = phi(m, r), phi(m, s)
    return (ps ** 2 * K(r, s) + pr ** 2 * K(s, r)) / (2 * pr * ps)


def V_inf(n, tau, theta):
    m = n - 1
    return mp.cosh(m * tau) + 2 * mp.fsum(c(k, n) * mp.cosh((m - k) * tau) * mp.cos(k * theta) for k in range(1, m + 1))


def dseq(n, tau):
    """d_0..d_{n+3} of the proof of Theorem A"""
    m = n - 1
    return [c(k, n) * mp.cosh((m - k) * tau) for k in range(0, n + 1)] + [mp.mpf(0)] * 3


def S(j, theta):
    s2 = mp.sin(theta / 2)
    if abs(s2) < mp.mpf(10) ** (-40):
        return mp.mpf(j) ** 2
    return (mp.sin(j * theta / 2) / s2) ** 2


def part1():
    print("== (1) Definition (eq:K),(eq:V) with phi_k = r^(2m-k)  vs  eq:Vinf   [mpmath, 60 digits] ==")
    mp.mp.dps = 60
    rnd = random.Random(11)
    for n in NS:
        m = n - 1
        worst = mp.mpf(0)
        for _ in range(6 if n < 50 else 3):
            r = mp.e ** mp.mpf(rnd.uniform(-2, 2))
            s = mp.e ** mp.mpf(rnd.uniform(-2, 2))
            th = mp.mpf(rnd.uniform(0, 7))
            a = V_def(n, r, s, th, lambda k, x: x ** (2 * m - k))
            b = V_inf(n, mp.log(r / s), th)
            worst = max(worst, abs(a - b) / mp.cosh(m * mp.log(r / s)))
        # equal radii: V = F_n; r = s exactly
        r = mp.mpf('1.7')
        th = mp.mpf('0.9')
        Fn = (mp.sin(n * th / 2) / mp.sin(th / 2)) ** 2 / n
        eqr = abs(V_def(n, r, r, th, lambda k, x: x ** (2 * m - k)) - Fn)
        check(worst < mp.mpf(10) ** (-50) and eqr < mp.mpf(10) ** (-50), f"(1) n={n}")
        print(f"   n={n:4d}: max rel. difference = {mp.nstr(worst, 3)};  |V(r,r,.) - F_n| = {mp.nstr(eqr, 3)}")


def part2():
    print("== (2) phi''(t) = (1-t/n) tau^2 cosh((m-t)tau) + (2 tau/n) sinh((m-t)tau)   [mpmath, 40 digits] ==")
    mp.mp.dps = 40
    for n in NS:
        m = n - 1
        worst = mp.mpf(0)
        minpp = mp.inf
        neg_beyond_m = False
        for tau in (mp.mpf('1e-4'), mp.mpf('0.03'), mp.mpf('0.5'), mp.mpf(2), mp.mpf(6)):
            phi = lambda t: (1 - t / n) * mp.cosh((m - t) * tau)
            pp = lambda t: (1 - t / n) * tau ** 2 * mp.cosh((m - t) * tau) + 2 * tau / n * mp.sinh((m - t) * tau)
            for i in range(0, 41):
                t = mp.mpf(m) * i / 40
                num = mp.diff(phi, t, 2)
                worst = max(worst, abs(num - pp(t)) / abs(pp(t)))
                minpp = min(minpp, pp(t) / (tau ** 2 * phi(t)))
            for i in range(1, 21):
                t = m + mp.mpf(i) / 20
                if pp(t) < 0:
                    neg_beyond_m = True
        check(worst < mp.mpf(10) ** (-20) and minpp >= 1, f"(2) n={n}")
        print(f"   n={n:4d}: max rel |num. diff - formula| = {mp.nstr(worst, 3)};  min over [0,m] of phi''/(tau^2 phi) = "
              f"{mp.nstr(minpp, 6)} >= 1;  phi'' < 0 somewhere on (m, n]: {neg_beyond_m}")


def part3_4():
    print("== (3) second differences D_j;  (4) Abel identity sum_j D_j S_j = V_inf   [mpmath, 60 digits] ==")
    mp.mp.dps = 60
    rnd = random.Random(5)
    taus = [mp.mpf(10) ** e for e in (-12, -6, -3, -1)] + [mp.mpf('0.37'), mp.mpf(1), mp.mpf('2.5'), mp.mpf(8)]
    for n in NS:
        m = n - 1
        ok = True
        worst_abel = mp.mpf(0)
        min_rel = mp.inf
        for tau in taus:
            d = dseq(n, tau)
            D = [None] + [d[j - 1] - 2 * d[j] + d[j + 1] for j in range(1, n + 3)]
            ok &= all(D[j] > 0 for j in range(1, n + 1))
            ok &= D[n + 1] == 0 and D[n + 2] == 0
            ok &= abs(D[m] - 2 * (mp.cosh(tau) - 1) / n) <= mp.mpf(10) ** (-55) * (1 + D[m])
            ok &= abs(D[n] - mp.mpf(1) / n) <= mp.mpf(10) ** (-55)
            if n == 2:
                ok &= abs(D[1] - (mp.cosh(tau) - 1)) <= mp.mpf(10) ** (-55) * mp.cosh(tau) and D[2] == mp.mpf(1) / 2
            # relative size of the smallest second difference among j <= m-1 (convexity margin)
            if m >= 2:
                min_rel = min(min_rel, min(D[j] / (tau ** 2 * d[j]) for j in range(1, m)))
            for th in [mp.mpf(rnd.uniform(0, 3.2)) for _ in range(3)] + [mp.pi, 2 * mp.pi / n, mp.mpf(0)]:
                lhs = d[0] + 2 * mp.fsum(d[k] * mp.cos(k * th) for k in range(1, n + 1))
                rhs = mp.fsum(D[j] * S(j, th) for j in range(1, n + 1))
                worst_abel = max(worst_abel, abs(lhs - rhs) / d[0])
                ok &= abs(lhs - V_inf(n, tau, th)) <= mp.mpf(10) ** (-50) * d[0]
        check(ok and worst_abel < mp.mpf(10) ** (-45), f"(3)/(4) n={n}")
        extra = "" if m < 2 else f";  min_j<=m-1 D_j/(tau^2 d_j) = {mp.nstr(min_rel, 4)}"
        print(f"   n={n:4d}: D_j>0 (j<=n), D_m, D_n formulas, D_j=0 (j>n): {ok};  Abel identity max rel err = "
              f"{mp.nstr(worst_abel, 3)}{extra}")


def part5():
    print("== (5) FINE GRID: V_inf(tau,theta) >= D_1(tau) > 0   [mpmath tables, exact integer dot products, 2^-400] ==")
    mp.mp.dps = 150
    exps = [mp.mpf(-12) + mp.mpf(i) / 8 for i in range(0, 109)]          # 10^-12 .. 10^1.5
    taus = [mp.mpf(10) ** e for e in exps] + [mp.mpf('0.37'), mp.mpf('1.2345'), mp.mpf(50)]
    show = [taus[0], taus[48], taus[80], taus[96], taus[104]]        # 1e-12, 1e-6, 1e-2, 1, 10
    table = []
    for n in NS:
        t0 = time.time()
        m = n - 1
        q = max(24, -(-1440 // n))
        N = n * q                                     # theta_j = pi j / N, j = 0..N
        T = [fix(mp.cos(mp.pi * i / N)) for i in range(0, 2 * N)]
        cols = [[T[(k * j) % (2 * N)] for k in range(0, m + 1)] for j in range(0, N + 1)]
        tol = (4 * m + 8) << P                        # in units of 2^(-2P); see the error bound in the docstring
        g_min_ratio = None                            # min of V/D_1
        g_arg = None
        g_min_D1rel = None
        npts = 0
        bad = 0
        per_tau = {}
        for tau in taus:
            d0 = mp.cosh(m * tau)
            w = [c(k, n) * mp.cosh((m - k) * tau) / d0 for k in range(0, m + 1)]
            W = [fix(w[0])] + [2 * fix(x) for x in w[1:]]          # V/d0 = sum_k W_k cos(k theta)
            wfix = [fix(x) for x in w] + [0, 0]
            D1 = wfix[0] - 2 * wfix[1] + wfix[2]                    # D_1/d0 in fixed point (d_n = 0 if n = 2)
            if D1 <= 0:
                bad += 1
            vmin = None
            jmin = None
            for j, col in enumerate(cols):
                v = sum(map(mul, W, col))
                if vmin is None or v < vmin:
                    vmin, jmin = v, j
            npts += len(cols)
            if vmin - D1 * ONE < -tol:
                bad += 1
            ratio = mp.mpf(vmin - D1 * ONE) / (mp.mpf(D1) * ONE)       # (min_theta V - D_1)/D_1
            per_tau[tau] = ratio
            if g_min_ratio is None or ratio < g_min_ratio:
                g_min_ratio, g_arg = ratio, (tau, mp.mpf(jmin) / N)
            d1rel = mp.mpf(D1) / ONE * d0 / (mp.cosh(m * tau) - 1)
            if g_min_D1rel is None or d1rel < g_min_D1rel:
                g_min_D1rel = d1rel
        check(bad == 0, f"(5) n={n}: {bad} violations")
        table.append((n, [per_tau[t] for t in show]))
        print(f"   n={n:4d}: {len(taus)} tau x {N + 1} theta = {npts} points; violations of V >= D_1 > 0: {bad};  "
              f"min (V-D_1)/D_1 = {mp.nstr(g_min_ratio, 5)} at tau={mp.nstr(g_arg[0], 4)}, theta/pi={mp.nstr(g_arg[1], 6)};  "
              f"min D_1/(cosh(m tau)-1) = {mp.nstr(g_min_D1rel, 5)}   [{time.time() - t0:.1f}s]")
    print("   table of min_theta (V_inf - D_1)/D_1 (grid minimum) at tau = " + ", ".join(mp.nstr(t, 3) for t in show) + ":")
    for (n, row) in table:
        print(f"      n={n:4d}: " + "  ".join(f"{mp.nstr(x, 4):>10}" for x in row))
    # cross-check of the fixed-point machinery against plain mpmath on a few points
    mp.mp.dps = 60
    n, tau, th = 19, mp.mpf('0.01'), mp.pi * 7 / 19
    d0 = mp.cosh(18 * tau)
    w = [c(k, n) * mp.cosh((18 - k) * tau) / d0 for k in range(0, 19)]
    vfix = mp.mpf(fix(w[0]) + sum(2 * fix(w[k]) * fix(mp.cos(k * th)) for k in range(1, 19)) // ONE) / ONE
    err = abs(vfix - V_inf(n, tau, th) / d0)
    check(err < mp.mpf(10) ** (-55), "fixed-point cross-check")
    print(f"   fixed-point vs mpmath cross-check (n=19): |diff| = {mp.nstr(err, 3)}")


def part6_small_tau_limit():
    print("== (6) small-tau behaviour: D_1 ~ tau^2 (3n-5)/n; V_inf - F_n = O(tau^2)   [mpmath, 60 digits] ==")
    mp.mp.dps = 60
    for n in NS:
        m = n - 1
        tau = mp.mpf('1e-10')
        d = dseq(n, tau)
        D1 = d[0] - 2 * d[1] + d[2]
        pred = tau ** 2 * mp.mpf(3 * n - 5) / n
        check(abs(D1 / pred - 1) < mp.mpf('1e-6'), f"(6) n={n}")
        # closed form (referee's remark): D_1 = 2 cosh((m-1)tau)(cosh tau - 1) + (2/n)(cosh((m-1)tau) - cosh((m-2)tau)),
        # hence D_1 >= cosh(tau) - 1 for every n >= 2 (equality for n = 2)
        e_cf = mp.mpf(0)
        ok_lb = True
        for t in (mp.mpf('1e-10'), mp.mpf('1e-3'), mp.mpf('0.4'), mp.mpf(2), mp.mpf(9)):
            dd = dseq(n, t)
            D1t = dd[0] - 2 * dd[1] + dd[2]
            cf = 2 * mp.cosh((m - 1) * t) * (mp.cosh(t) - 1) + mp.mpf(2) / n * (mp.cosh((m - 1) * t) - mp.cosh((m - 2) * t))
            e_cf = max(e_cf, abs(D1t - cf) / mp.cosh(m * t))
            ok_lb &= D1t >= (mp.cosh(t) - 1) * (1 - mp.mpf(10) ** (-30))
        check(e_cf < mp.mpf(10) ** (-50) and ok_lb, f"(6) closed form n={n}")
        print(f"   n={n:4d}: D_1/(tau^2 (3n-5)/n) at tau=1e-10: {mp.nstr(D1 / pred, 12)};  closed form of D_1: rel err {mp.nstr(e_cf, 3)};  "
              f"D_1 >= cosh(tau) - 1: {ok_lb}")


def part7_float():
    print("== (7) FLOAT ONLY, independent implementation (nrcore.pair_V): V_inf >= D_1 on fine grids ==")
    import numpy as np
    import nrcore as nc
    for n in NS:
        m = n - 1
        k = np.arange(m + 1)
        worst = np.inf
        vmin_rel = np.inf
        taus = np.exp(np.linspace(np.log(1e-2), np.log(12.0), 2000))
        for tau in taus:
            v = nc.pair_V(n, (m - k) * tau, np.zeros(m + 1), tau, N=64 * n)        # V_inf / cosh(m tau)
            lc = nc.logcosh(m * tau)
            d0, d1 = 1.0, (1 - 1 / n) * np.exp(nc.logcosh((m - 1) * tau) - lc)
            d2 = (1 - 2 / n) * np.exp(nc.logcosh((m - 2) * tau) - lc) if n >= 3 else 0.0
            D1 = d0 - 2 * d1 + d2
            worst = min(worst, (v.min() - D1) / D1)
            vmin_rel = min(vmin_rel, v.min())
        check(worst > -1e-7 and vmin_rel > 0, f"(7) n={n}: {worst}")
        print(f"   n={n:4d}: 2000 tau x {64 * n} theta: min (V-D_1)/D_1 = {worst:.3e} (float; >= -1e-7 required), min V/cosh(m tau) = {vmin_rel:.3e} > 0")
    # sweep over all 2 <= n <= 60 (coarser grid)
    worst_all = np.inf
    for n in range(2, 61):
        m = n - 1
        k = np.arange(m + 1)
        for tau in np.exp(np.linspace(np.log(1e-2), np.log(12.0), 300)):
            v = nc.pair_V(n, (m - k) * tau, np.zeros(m + 1), tau, N=32 * n)
            lc = nc.logcosh(m * tau)
            d1 = (1 - 1 / n) * np.exp(nc.logcosh((m - 1) * tau) - lc)
            d2 = (1 - 2 / n) * np.exp(nc.logcosh((m - 2) * tau) - lc) if n >= 3 else 0.0
            D1 = 1.0 - 2 * d1 + d2
            worst_all = min(worst_all, (v.min() - D1) / D1)
    check(worst_all > -1e-7, f"(7) sweep: {worst_all}")
    print(f"   sweep n = 2..60, 300 tau x 32 n theta: min (V-D_1)/D_1 = {worst_all:.3e} (float; >= -1e-7 required)")


def part8_blowup():
    print("== (8) blow-up limit f_k(L r)/L^(2m-k) -> binom(m,k) r^(2m-k)  (H fixed)   [mpmath, 40 digits] ==")
    mp.mp.dps = 40

    def f_k(n, H, k, r):
        m = n - 1
        return mp.fsum(mp.factorial(m) / (mp.factorial(b) * mp.factorial(b + k) * mp.factorial(m - 2 * b - k))
                       * r ** (2 * b + k) * (H + 1 + r ** 2) ** (m - 2 * b - k) for b in range(0, (m - k) // 2 + 1))
    for n in (2, 3, 4, 7, 19):
        m = n - 1
        rows = []
        for L in (mp.mpf(10) ** 2, mp.mpf(10) ** 4, mp.mpf(10) ** 6):
            worst = mp.mpf(0)
            for H in (mp.mpf(0), mp.mpf(5)):
                for r in (mp.mpf('0.05'), mp.mpf('0.6'), mp.mpf(1)):
                    for k in range(1, m + 1):
                        q = f_k(n, H, k, L * r) / L ** (2 * m - k)
                        lim = mp.binomial(m, k) * r ** (2 * m - k)
                        worst = max(worst, abs(q - lim))          # absolute error on r in [0, 1]
            rows.append(worst)
        # counter-illustration: H growing like L^2 gives a different limit (the S_alpha regime)
        L = mp.mpf(10) ** 6
        r = mp.mpf('0.6')
        dev = max(abs(f_k(n, L ** 2, k, L * r) / L ** (2 * m - k) / (mp.binomial(m, k) * r ** (2 * m - k)) - 1) for k in range(1, m + 1))
        # convergence at rate L^-2: each factor 100 in L reduces the deviation by ~1e4 (exact limit form if n = 2)
        rate_ok = (rows[0] == 0 and rows[2] == 0) or (rows[0] / rows[1] > 5000 and rows[1] / rows[2] > 5000)
        ok = rate_ok and all(f_k(n, 3, k, mp.mpf(0)) == 0 for k in range(1, m + 1))
        check(ok, f"(8) n={n}")
        print(f"   n={n:3d}: max abs deviation (H in {{0,5}}, r in {{0.05,0.6,1}}) at L = 1e2, 1e4, 1e6: "
              + ", ".join(mp.nstr(x, 3) for x in rows) + f";  with H = L^2 instead (L=1e6): rel. deviation {mp.nstr(dev, 3)}"
              + (" (no deviation for n = 2: f_1 = r)" if n == 2 else ""))


def part9_large_n():
    print("== (9) second differences for large n   [mpmath, 60 digits] ==")
    mp.mp.dps = 60
    for n in (607, 2000, 32769):
        m = n - 1
        ok = True
        worst = mp.inf
        for tau in (mp.mpf('1e-6'), mp.mpf('1e-3'), mp.mpf('0.05'), mp.mpf('0.7'), mp.mpf(3)):
            e1 = mp.e ** tau
            # d_k = c_k cosh((m-k) tau), computed by recurrence-free direct evaluation
            d = [mp.mpf(n - k) / n * mp.cosh((m - k) * tau) for k in range(0, n + 1)] + [mp.mpf(0), mp.mpf(0)]
            for j in range(1, n + 1):
                Dj = d[j - 1] - 2 * d[j] + d[j + 1]
                if not Dj > 0:
                    ok = False
                if j <= m - 1:
                    worst = min(worst, Dj / (tau ** 2 * d[j]))
        check(ok and worst >= 1, f"(9) n={n}")
        print(f"   n={n:6d}: all D_j > 0 (1 <= j <= n) at 5 values of tau: {ok};  min_j<=m-1 D_j/(tau^2 d_j) = {mp.nstr(worst, 6)}")


if __name__ == "__main__":
    t00 = time.time()
    part1()
    part2()
    part3_4()
    part5()
    part6_small_tau_limit()
    part7_float()
    part8_blowup()
    part9_large_n()
    print(f"total time {time.time() - t00:.1f}s")
    print("RESULT:", "ALL CHECKS PASSED" if not FAIL else f"{len(FAIL)} FAILURES: {FAIL}")
