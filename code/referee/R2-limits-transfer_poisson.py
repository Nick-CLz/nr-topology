#!/usr/bin/env python3
"""Referee R2-limits-transfer -- Remark rem:poisson (explicit positive formula), paper/main.tex Section 5.1.

Tested:
  (1) A_k := sum_{j in Z} rho^{|k - 2 m j|}  (truncated series, tail < 10^-80) satisfies
      cosh((m-|k|) tau) = sinh(m tau) A_k for |k| <= m, and A_k is 2m-periodic             [mpmath, 70 digits]
  (2) Poisson summation: A_k = (1/2m) sum_{p=0}^{2m-1} P_rho(pi p/m) e^{i pi p k/m}        [mpmath, 70 digits]
  (3) eq:Vinfpoisson:  V_inf(tau,theta) = (sinh m tau / 2m) sum_p P_{e^-tau}(pi p/m) F_n(theta + pi p/m)
      for n in {2,3,4,5,7,19,100}, several tau, random theta and Fejer zeros               [mpmath, 70 digits]
  (3s) the same identity as an EXACT identity of Laurent polynomials in z = e^{i theta} with coefficients
      rational functions of rho (sympy, exact) for n = 2, 3, 4, 5, 7  (m = 1, 2, 3, 4, 6).
  (4) "consecutive translates of F_n by pi/m have no common zero when n >= 2":
      exact rational arithmetic for 2 <= n <= 3000 (zeros of F_n are 2 pi l/n, l != 0 mod n), and the value
      min_theta max(F_n(theta), F_n(theta + pi/m)) on a grid (float, information only).
  (5) Toeplitz matrix (cosh((m-|i-j|) tau))_{i,j=0..m}: it is the principal submatrix (rows 0..m) of the
      2m x 2m circulant with symbol sinh(m tau) A_k, whose eigenvalues are sinh(m tau) P_rho(pi p/m) > 0;
      Cholesky factorisation succeeds (=> positive definite) [mpmath 80-200 digits]; smallest eigenvalue
      for small n [mpmath eigsy].  Also (1/n) z^* T z = V_inf(tau, theta) for z = (e^{i j theta})_j.
  (6) quantitative consequence of eq:Vinfpoisson (referee's remark, not in the paper): since
      sum_{p=0}^{2m-1} F_n(theta + pi p/m) = 2m and P_rho >= P_rho(pi) = tanh(tau/2),
          V_inf(tau, theta) >= sinh(m tau) tanh(tau/2)      (tau > 0),
      compared with the bound D_1(tau) of Theorem A.   [mpmath, 80 digits, grid]
"""
import os
import sys
import time
import random
from fractions import Fraction

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..'))

FAIL = []


def check(cond, msg):
    if not cond:
        FAIL.append(msg)
        print("   *** FAIL:", msg)


def c(k, n):
    return mp.mpf(n - abs(k)) / n


def fejer(n, th):
    s2 = mp.sin(th / 2)
    if abs(s2) < mp.mpf(10) ** (-45):
        return mp.mpf(n)
    return (mp.sin(n * th / 2) / s2) ** 2 / n


def fejer_sum(n, th):
    return 1 + 2 * mp.fsum(c(k, n) * mp.cos(k * th) for k in range(1, n))


def poisson(rho, ph):
    return (1 - rho ** 2) / (1 - 2 * rho * mp.cos(ph) + rho ** 2)


def V_inf(n, tau, theta):
    m = n - 1
    return mp.cosh(m * tau) + 2 * mp.fsum(c(k, n) * mp.cosh((m - k) * tau) * mp.cos(k * theta) for k in range(1, m + 1))


def A_series(k, m, rho):
    """sum_j rho^{|k-2mj|} over |j| <= J, with J so large that the neglected tail is < 10^-90"""
    tau = -mp.log(rho)
    J = int(mp.ceil((abs(k) + 92 * mp.log(10) / tau) / (2 * m))) + 2
    return mp.fsum(rho ** abs(k - 2 * m * j) for j in range(-J, J + 1))


def part123():
    mp.mp.dps = 70
    rnd = random.Random(3)
    print("== (1) cosh((m-|k|)tau) = sinh(m tau) A_k, |k|<=m; (2) Poisson summation for A_k; (3) eq:Vinfpoisson  [mpmath, 70 digits] ==")
    for n in (2, 3, 4, 5, 7, 19, 100):
        m = n - 1
        e1 = e2 = e3 = eF = mp.mpf(0)
        taus = [mp.mpf('0.02'), mp.mpf('0.3'), mp.mpf(1), mp.mpf('2.7')] if n <= 19 else [mp.mpf('0.3'), mp.mpf('1.1')]
        for tau in taus:
            rho = mp.e ** (-tau)
            Pv = [poisson(rho, mp.pi * p / m) for p in range(2 * m)]
            ks = range(-m, m + 1) if n <= 19 else (-m, -m + 1, -3, 0, 1, 50, m)
            for k in ks:
                A = A_series(k, m, rho)
                e1 = max(e1, abs(mp.cosh((m - abs(k)) * tau) - mp.sinh(m * tau) * A) / mp.cosh(m * tau))
                # periodicity
                e1 = max(e1, abs(A_series(k + 2 * m, m, rho) - A))
                Ap = mp.fsum(Pv[p] * mp.expjpi(mp.mpf(p * k) / m) for p in range(2 * m)) / (2 * m)
                e2 = max(e2, abs(Ap - A))
            thetas = [mp.mpf(rnd.uniform(0, 6.3)) for _ in range(4)] + [2 * mp.pi * l / n for l in (1, n // 2, n - 1)] + [mp.pi, mp.mpf(0)]
            for th in thetas:
                lhs = V_inf(n, tau, th)
                rhs = mp.sinh(m * tau) / (2 * m) * mp.fsum(Pv[p] * fejer(n, th + mp.pi * p / m) for p in range(2 * m))
                e3 = max(e3, abs(lhs - rhs) / mp.cosh(m * tau))
                eF = max(eF, abs(fejer(n, th) - fejer_sum(n, th)))
                check(rhs > 0, f"(3) positivity n={n}")
        check(e1 < mp.mpf(10) ** (-60) and e2 < mp.mpf(10) ** (-60) and e3 < mp.mpf(10) ** (-60) and eF < mp.mpf(10) ** (-60),
              f"(1)-(3) n={n}: {e1} {e2} {e3} {eF}")
        print(f"   n={n:4d}: (1) {mp.nstr(e1, 3)}   (2) {mp.nstr(e2, 3)}   (3) rel. err {mp.nstr(e3, 3)}   "
              f"[closed form of F_n vs cosine sum: {mp.nstr(eF, 3)}]")


def part3_symbolic():
    import sympy as sp
    print("== (3s) eq:Vinfpoisson as an exact identity in rho and z = e^{i theta}   [sympy, exact] ==")
    rho, z = sp.symbols('rho z', positive=True)
    for n in (2, 3, 4, 5, 7):
        t0 = time.time()
        m = n - 1
        ck = lambda k: sp.Rational(n - abs(k), n)
        cosh_ = lambda j: (rho ** (-j) + rho ** j) / 2
        sinh_m = (rho ** (-m) - rho ** m) / 2
        ok = True
        # compare the coefficient of z^k on both sides:
        #   lhs_k = c_k cosh((m-|k|)tau);   rhs_k = (sinh m tau/2m) c_k sum_p P_rho(pi p/m) e^{i pi p k/m}
        # the imaginary parts cancel by p -> 2m - p, so the cosine sum is used.
        for k in range(0, m + 1):
            lhs = ck(k) * cosh_(m - k)
            tot = 0
            for p in range(2 * m):
                cp = sp.cos(sp.pi * sp.Rational(p, m))
                tot += (1 - rho ** 2) / (1 - 2 * rho * cp + rho ** 2) * sp.cos(sp.pi * sp.Rational(p * k, m))
            rhs = sinh_m / (2 * m) * ck(k) * tot
            diff = sp.simplify(sp.together(sp.radsimp(lhs - rhs)))
            if diff != 0:
                # fall back: numerator must vanish identically as polynomial in rho
                num = sp.expand(sp.numer(sp.together(lhs - rhs)))
                diff = sp.simplify(num)
            ok &= (diff == 0)
        check(ok, f"(3s) n={n}")
        print(f"   n={n}: all Fourier coefficients k = 0..m agree identically in rho: {ok}   [{time.time() - t0:.1f}s]")


def part4():
    print("== (4) consecutive translates of F_n by pi/m have no common zero   [exact rational arithmetic] ==")
    bad = []
    for n in range(2, 3001):
        m = n - 1
        # zeros of F_n(theta): theta/(2 pi) = l/n mod 1, l = 1..n-1.
        # zeros of F_n(theta + pi/m): theta/(2 pi) = l'/n - 1/(2m) mod 1.
        Z0 = {Fraction(l, n) for l in range(1, n)}
        Z1 = {(Fraction(l, n) - Fraction(1, 2 * m)) % 1 for l in range(1, n)}
        if Z0 & Z1:
            bad.append(n)
    check(not bad, f"(4) common zeros for n in {bad[:10]}")
    print(f"   n = 2..3000: values of n for which F_n(.) and F_n(. + pi/m) have a common zero: {bad if bad else 'none'}")
    # the same for non-consecutive translates p, p' (information): which shifts DO have common zeros?
    info = {}
    for n in (2, 3, 4, 5, 6, 7, 12, 19):
        m = n - 1
        Z0 = {Fraction(l, n) for l in range(1, n)}
        shifts = []
        for dp in range(1, 2 * m):
            Z1 = {(Fraction(l, n) - Fraction(dp, 2 * m)) % 1 for l in range(1, n)}
            if Z0 & Z1:
                shifts.append(dp)
        info[n] = shifts
    print("   (information) shifts dp in 1..2m-1 for which F_n(.) and F_n(. + pi dp/m) DO share a zero:", info)
    # is there a theta at which ALL 2m translates vanish?  (needed: no)  -- exact
    allbad = []
    for n in range(2, 400):
        m = n - 1
        Z = None
        for p in range(2 * m):
            Zp = {(Fraction(l, n) - Fraction(p, 2 * m)) % 1 for l in range(1, n)}
            Z = Zp if Z is None else (Z & Zp)
            if not Z:
                break
        if Z:
            allbad.append(n)
    check(not allbad, "(4) all translates vanish somewhere")
    print(f"   n = 2..399: n for which all 2m translates have a common zero: {allbad if allbad else 'none'}")
    # float information: min over theta of max(F_n(theta), F_n(theta + pi/m))
    import numpy as np
    out = []
    for n in (2, 3, 4, 7, 19, 100):
        m = n - 1
        th = np.linspace(0, 2 * np.pi, 400 * n + 1)[:-1] + 1e-9

        def F(t):
            return (np.sin(n * t / 2) / np.sin(t / 2)) ** 2 / n
        out.append((n, float(np.min(np.maximum(F(th), F(th + np.pi / m))))))
    print("   (float, information) min_theta max(F_n(theta), F_n(theta+pi/m)):", ", ".join(f"n={a}: {b:.3e}" for a, b in out))


def part5():
    print("== (5) Toeplitz matrix T = (cosh((m-|i-j|)tau))_{i,j=0..m}: principal submatrix of a PSD circulant ==")
    rnd = random.Random(8)
    for n in (2, 3, 4, 7, 19, 100):
        m = n - 1
        t0 = time.time()
        res = []
        for tau in (mp.mpf('1e-3'), mp.mpf('0.2'), mp.mpf(1), mp.mpf(4)):
            mp.mp.dps = 80 if n <= 19 else 200
            rho = mp.e ** (-tau)
            # circulant symbol a_k = sinh(m tau) A_k, k in Z/2m, via the closed form of A_k for 0 <= k < 2m:
            #   A_k = (rho^k + rho^(2m-k)) / (1 - rho^(2m))
            a = [mp.sinh(m * tau) * (rho ** k + rho ** (2 * m - k)) / (1 - rho ** (2 * m)) for k in range(2 * m)]
            # (i) entries of T agree with the circulant on rows/columns 0..m
            e_sub = max(abs(mp.cosh((m - abs(i - j)) * tau) - a[(i - j) % (2 * m)]) for i in range(m + 1) for j in range(m + 1)) / mp.cosh(m * tau)
            # (ii) circulant eigenvalues = DFT of the symbol = sinh(m tau) P_rho(pi p/m) > 0
            lam = [mp.fsum(a[k] * mp.cos(mp.pi * p * k / m) for k in range(2 * m)) for p in range(2 * m)] if n <= 19 else \
                  [mp.fsum(a[k] * mp.cos(mp.pi * p * k / m) for k in range(2 * m)) for p in (0, 1, m, 2 * m - 1)]
            ps = range(2 * m) if n <= 19 else (0, 1, m, 2 * m - 1)
            e_eig = max(abs(l - mp.sinh(m * tau) * poisson(rho, mp.pi * p / m)) for l, p in zip(lam, ps)) / mp.cosh(m * tau)
            min_circ = mp.sinh(m * tau) * poisson(rho, mp.pi)          # smallest eigenvalue of the circulant (p = m)
            # (iii) Cholesky of T (succeeds iff numerically positive definite)
            T = mp.matrix(m + 1, m + 1)
            for i in range(m + 1):
                for j in range(m + 1):
                    T[i, j] = mp.cosh((m - abs(i - j)) * tau)
            try:
                L = mp.cholesky(T)
                chol_ok = True
                min_pivot = min(L[i, i] ** 2 for i in range(m + 1))
            except Exception:
                chol_ok = False
                min_pivot = mp.nan
            lam_min = None
            if n <= 19:
                ev = mp.eigsy(T, eigvals_only=True)
                lam_min = min(ev)
            # (iv) quadratic form (1/n) z^* T z = V_inf
            th = mp.mpf(rnd.uniform(0, 6))
            qf = mp.fsum(T[i, j] * mp.cos((i - j) * th) for i in range(m + 1) for j in range(m + 1)) / n
            e_q = abs(qf - V_inf(n, tau, th)) / mp.cosh(m * tau)
            ok = e_sub < mp.mpf(10) ** (-60) and e_eig < mp.mpf(10) ** (-60) and chol_ok and e_q < mp.mpf(10) ** (-60) \
                and (lam_min is None or lam_min >= min_circ * (1 - mp.mpf(10) ** (-30)))
            check(ok, f"(5) n={n} tau={tau}")
            res.append((tau, e_sub, e_eig, chol_ok, min_pivot, lam_min, min_circ, e_q))
        print(f"   n={n:4d}   [{time.time() - t0:.1f}s]")
        for (tau, e_sub, e_eig, chol_ok, min_pivot, lam_min, min_circ, e_q) in res:
            lm = "n/a" if lam_min is None else mp.nstr(lam_min, 6)
            print(f"      tau={mp.nstr(tau, 3):>6}: submatrix err {mp.nstr(e_sub, 2)}, circulant eig err {mp.nstr(e_eig, 2)}, "
                  f"Cholesky ok: {chol_ok} (min pivot^2 {mp.nstr(min_pivot, 4)}), lambda_min(T) = {lm} >= "
                  f"lambda_min(circulant) = sinh(m tau) tanh(tau/2) = {mp.nstr(min_circ, 6)}, quad-form err {mp.nstr(e_q, 2)}")


def part6():
    print("== (6) V_inf >= sinh(m tau) tanh(tau/2) (from eq:Vinfpoisson) and comparison with D_1   [mpmath, 80 digits, grid] ==")
    mp.mp.dps = 80          # equality holds for n = 2 at theta = pi; 80 digits keep the cancellation at tau = 1e-8 harmless
    for n in (2, 3, 4, 7, 19, 100):
        m = n - 1
        worst = mp.inf
        e_sum = mp.mpf(0)
        ratios = []
        for tau in (mp.mpf('1e-8'), mp.mpf('1e-3'), mp.mpf('0.05'), mp.mpf('0.3'), mp.mpf(1), mp.mpf(3), mp.mpf(8)):
            bound = mp.sinh(m * tau) * mp.tanh(tau / 2)
            w = [c(k, n) * mp.cosh((m - k) * tau) for k in range(0, m + 1)]
            D1 = w[0] - 2 * w[1] + (w[2] if n >= 3 else 0)
            N = 4 * n
            vmin = mp.inf
            for j in range(0, N + 1):
                th = mp.pi * j / N
                v = w[0] + 2 * mp.fsum(w[k] * mp.cos(k * th) for k in range(1, m + 1))
                vmin = min(vmin, v)
            worst = min(worst, vmin / bound)
            ratios.append(bound / D1)
            th = mp.mpf('0.777')
            e_sum = max(e_sum, abs(mp.fsum(fejer(n, th + mp.pi * p / m) for p in range(2 * m)) - 2 * m))
        check(worst >= 1 - mp.mpf(10) ** (-30) and e_sum < mp.mpf(10) ** (-30), f"(6) n={n}")
        print(f"   n={n:4d}: sum_p F_n(theta + pi p/m) = 2m: err {mp.nstr(e_sum, 2)};  min over grid of V_inf/(sinh(m tau) tanh(tau/2)) = "
              f"{mp.nstr(worst, 6)} >= 1;  bound/D_1 at tau = 1e-8, 1e-3, .05, .3, 1, 3, 8: " + ", ".join(mp.nstr(x, 4) for x in ratios))


if __name__ == "__main__":
    t00 = time.time()
    part123()
    part3_symbolic()
    part4()
    part5()
    part6()
    print(f"total time {time.time() - t00:.1f}s")
    print("RESULT:", "ALL CHECKS PASSED" if not FAIL else f"{len(FAIL)} FAILURES: {FAIL}")
