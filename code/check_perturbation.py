#!/usr/bin/env python3
"""Numerical check of the perturbation estimate ("beyond convexity") for the pair kernel.

Claim under test (for n >= 4, y_1 > y_2 >= 0, X = exp(2 y_2), D = y_1 - y_2, U = 1 - exp(-2D), all theta):

    Omega(y_1, y_2, theta) := V_0 - F_n  >=  R(D) - (2U/X) A(D),                                        (P)

    A(D) = sum_{k=1}^{m-1} c_k s_1(k) sinh((m-k) D),        s_1(k) = m (m-k)/(k+1),  c_k = 1 - k/n,
    R(D) = Delta^0_1(D) + (d'_2(D) - d'_3(D))/4,            d'_k = c_k (cosh((m-k) D) - 1)  (k < m),  d'_k = 0 (k >= m),
    n Delta^0_1(D) = 2 m (cosh D - 1) cosh((m-1) D) + 2 sinh D sinh((m-1) D).

The proof of (P) has three steps, each tested separately:
  (S1) pairing of Fejer kernels: K_j(theta) + K_{j+1}(theta) >= 1/2,  K_j = (sin(j theta/2)/sin(theta/2))^2;
  (S2) Omega_infinity(D, theta) >= R(D);
  (S3) 0 <= e_k <= c_k s_1(k) (U/X) sinh((m-k) D)  and  Omega = Omega_infinity - 2 sum_k e_k cos(k theta).
Then  Theta_n := sup_D 2 U A / R  is computed on a grid of D, and the analytic bound
  (B)  2 U A(D) <= Gamma_n R(D)  with  Gamma_n = 16 n m^3 (H_m - 1/2) / ((n-3)(m - 5/2)),  H_m = 1 + 1/2 + ... + 1/m,
is tested, as well as  Gamma_n <= 16 n^2 (1 + log n)  for 15 <= n <= NMAX (it fails for n = 13, 14), and the
smallest n0 with Gamma_n < X_n for all n0 <= n <= NMAX is reported.

Everything here is 40-digit floating point (mpmath): NUMERICAL EVIDENCE for the displayed inequalities, not a proof.
Usage:  python3 check_perturbation.py
"""
import sys

from mpmath import mp, mpf, binomial, cos, cosh, exp, log, pi, sin, sinh

mp.dps = 40
TOL = mpf(10) ** (-30)


def cc(n, k):
    return mpf(n - k) / n


def log_h(m, k, y):
    return log(sum(binomial(m, b) * binomial(m, b + k) * exp((2 * b + k - m) * y) for b in range(0, m - k + 1)))


def A_R(n, D):
    m = n - 1
    U = 1 - exp(-2 * D)
    A = sum(cc(n, k) * mpf(m * (m - k)) / (k + 1) * sinh((m - k) * D) for k in range(1, m))
    D01 = (2 * m * (cosh(D) - 1) * cosh((m - 1) * D) + 2 * sinh(D) * sinh((m - 1) * D)) / n
    dp = lambda k: cc(n, k) * (cosh((m - k) * D) - 1) if k < m else mpf(0)
    return U, A, D01 + (dp(2) - dp(3)) / 4


def gamma_n(n):
    m = n - 1
    Hm = sum(mpf(1) / k for k in range(1, m + 1))
    return 16 * mpf(n) * m ** 3 * (Hm - mpf(1) / 2) / ((n - 3) * (m - mpf(5) / 2))


def thetas(n):
    ts = [pi, pi / 2, mpf(1) / 3, mpf("1e-3"), mpf("1e-7"), 2 * pi / n, 4 * pi / n, 3 * pi / n, pi / n,
          2 * pi * (n // 2) / n, mpf(2), mpf("0.7"), 2 * pi / 3, 2 * pi / n + mpf("1e-4")]
    return ts


def main():
    viol = {"S1": 0, "S2": 0, "S3": 0, "P": 0, "positivity above Theta": 0, "B": 0, "Gamma <= 16 n^2 (1+log n)": 0}
    count = {"S1": 0, "S2": 0, "S3": 0, "P": 0, "positivity above Theta": 0, "B": 0, "Gamma <= 16 n^2 (1+log n)": 0}

    # (S1) pairing inequality
    for j in range(1, 60):
        for i in range(1, 400):
            t = 2 * pi * i / 401 + mpf("1e-9")
            K = lambda q: (sin(q * t / 2) / sin(t / 2)) ** 2
            count["S1"] += 1
            if K(j) + K(j + 1) < mpf(1) / 2 - TOL:
                viol["S1"] += 1

    Ds = [mpf(10) ** (mpf(i) / 4) for i in range(-24, 5)]     # 1e-6 .. 10
    ns = (4, 5, 6, 8, 13, 19, 30, 60, 120)
    theta_table = {}
    for n in ns:
        m = n - 1
        # Theta_n on a fine grid of D
        best = mpf(0)
        for i in range(-280, 81):
            D = mpf(10) ** (mpf(i) / 40)
            U, A, R = A_R(n, D)
            rho = 2 * U * A / R
            best = max(best, rho)
            count["B"] += 1
            if rho > gamma_n(n) * (1 + TOL):
                viol["B"] += 1
        theta_table[n] = best
        Xs = [mpf(1), mpf(10), mpf(n) ** 2, best / 2, best * mpf("1.0001"), 2 * best, mpf(n) ** 3]
        for X in Xs:
            y2 = log(X) / 2
            lh2 = [log_h(m, k, y2) for k in range(0, m + 1)]
            for D in Ds:
                y1 = y2 + D
                U, A, R = A_R(n, D)
                L = [log_h(m, k, y1) - lh2[k] for k in range(0, m + 1)]
                e = [mpf(0)] + [cc(n, k) * (cosh((m - k) * D) - cosh(L[k])) for k in range(1, m)]
                scale = cosh(m * D)
                for k in range(1, m):
                    count["S3"] += 1
                    ub = cc(n, k) * mpf(m * (m - k)) / (k + 1) * U / X * sinh((m - k) * D)
                    if e[k] < -TOL * scale or e[k] > ub * (1 + TOL) + TOL * scale:
                        viol["S3"] += 1
                for t in thetas(n):
                    om_inf = (cosh(m * D) - 1) + 2 * sum(cc(n, k) * (cosh((m - k) * D) - 1) * cos(k * t) for k in range(1, m))
                    om = (cosh(m * D) - 1) + 2 * sum(cc(n, k) * (cosh(L[k]) - 1) * cos(k * t) for k in range(1, m))
                    count["S2"] += 1
                    if om_inf < R * (1 - TOL) - TOL * scale:
                        viol["S2"] += 1
                    count["S3"] += 1
                    if abs(om - (om_inf - 2 * sum(e[k] * cos(k * t) for k in range(1, m)))) > mpf(10) ** (-25) * scale:
                        viol["S3"] += 1
                    count["P"] += 1
                    if om < R - 2 * U / X * A - mpf(10) ** (-25) * scale:
                        viol["P"] += 1
                    if X > best:
                        count["positivity above Theta"] += 1
                        if not om > 0:
                            viol["positivity above Theta"] += 1

    NMAX = 3000
    last_fail = 3
    H = mpf(0)
    gam = {}
    for n in range(2, NMAX + 1):
        m = n - 1
        H += mpf(1) / m                                  # H = H_m
        if n < 4:
            continue
        g = 16 * mpf(n) * m ** 3 * (H - mpf(1) / 2) / ((n - 3) * (m - mpf(5) / 2))
        gam[n] = g
        if not g < mpf((n - 1) * (3 * n * n - 13 * n + 16)) / 4:
            last_fail = n
        if n >= 15:
            count["Gamma <= 16 n^2 (1+log n)"] += 1
            if g > 16 * mpf(n) ** 2 * (1 + log(n)):
                viol["Gamma <= 16 n^2 (1+log n)"] += 1
    for n in (4, 13, 60, 607):
        assert abs(gam[n] - gamma_n(n)) < mpf(10) ** (-25) * gam[n]
    extra = {}
    for n in (100, 300, 607, 2000):
        best = mpf(0)
        for i in range(-280, 81):
            D = mpf(10) ** (mpf(i) / 40)
            U, A, R = A_R(n, D)
            best = max(best, 2 * U * A / R)
            count["B"] += 1
            if 2 * U * A / R > gam[n] * (1 + TOL):
                viol["B"] += 1
        extra[n] = best

    print("checks (count, violations):")
    for key in count:
        print(f"  {key:32s} {count[key]:8d}  {viol[key]}")
    print("Theta_n = sup_D 2UA/R on a grid of 361 values of D in [1e-7, 100]:")
    for n in ns:
        Xn = mpf((n - 1) * (3 * n * n - 13 * n + 16)) / 4
        print(f"  n = {n:4d}: Theta_n = {float(theta_table[n]):12.6g}   Theta_n/(n^2 log n) = {float(theta_table[n] / (n * n * log(n))):6.3f}"
              f"   X_n = {float(Xn):12.6g}   Gamma_n = {float(gamma_n(n)):12.6g}")
    print("Theta_n for larger n (grid of D only, no evaluation of Omega):")
    for n, best in extra.items():
        Xn = mpf((n - 1) * (3 * n * n - 13 * n + 16)) / 4
        print(f"  n = {n:4d}: Theta_n = {float(best):12.6g}   Theta_n/(n^2 log n) = {float(best / (n * n * log(n))):6.3f}"
              f"   X_n = {float(Xn):12.6g}   Gamma_n = {float(gam[n]):12.6g}")
    print(f"Gamma_n < X_n for all {last_fail + 1} <= n <= {NMAX}; Gamma_n >= X_n at n = {last_fail}")
    bad = sum(viol.values())
    print("ALL CHECKS PASS" if bad == 0 else "SOME CHECK FAILED")
    return 0 if bad == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
