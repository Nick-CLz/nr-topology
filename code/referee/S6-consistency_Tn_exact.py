#!/usr/bin/env python3
"""S6-consistency: the numbers T_n of eq:Tn and the paragraph "At infinity this is a theorem" (Section 10).

 (A) EXACT (Fractions): T_n = m^2 + 2 sum_{k=1}^{m-1} (-1)^k c_k (m-k)^2, c_k = 1 - k/n, m = n-1, for n = 4, 19, 100, 607;
     comparison with the closed forms quoted in the paper ((3n-4)/2 for n = 4, 100; (3n-4)/2 + 1/(2n) for n = 19, 607),
     with the decimals quoted in Section 10 (0.4444, 0.08187, 0.01510, 0.002474), and the same closed forms for all
     3 <= n <= 3000 (even / odd).
 (B) EXACT (Fractions, D replaced by exact cosh values is impossible, so:) 60-digit mpmath:
     the sequence d'_k = c_k (cosh((m-k)D) - 1): its second differences against the formula in the text
     c_j (w_{j-1} - 2 w_j + w_{j+1}) + (1/n)(w_{j-1} - w_{j+1})  (1 <= j <= m-1),  (2/n)(cosh D - 1)  (j = m),  0 (j > m);
     Omega_inf(D, theta) >= d'_0 - 2 d'_1 + d'_2 > 0 on a grid of theta;  Omega_inf(D, pi)/(cosh mD - 1) -> T_n/(n-1)^2.
 (C) the size of the "D-effect": Omega_inf(D, pi)/(cosh mD - 1) at mD = 0.01 (the smallest separation of the
     experiment) relative to its limit.

Paths: none needed.  Usage: python3 S6-consistency_Tn_exact.py
"""
from fractions import Fraction as Fr
import sys

from mpmath import mp, mpf, cosh, cos, pi

mp.dps = 60


def T(n):
    m = n - 1
    return Fr(m * m) + 2 * sum(Fr((-1) ** k * (n - k), n) * (m - k) ** 2 for k in range(1, m))


def closed(n):
    return Fr(3 * n - 4, 2) + (Fr(1, 2 * n) if n % 2 else 0)


def part_A():
    bad = 0
    print('(A) exact T_n and T_n/(n-1)^2')
    quoted = {4: '0.4444', 19: '0.08187', 100: '0.01510', 607: '0.002474'}
    for n in (4, 19, 100, 607):
        t = T(n)
        ratio = t / (n - 1) ** 2
        ok = (t == closed(n))
        dec = mp.nstr(mpf(ratio.numerator) / ratio.denominator, 12)
        q = quoted[n]
        digits = len(q.split('.')[1])
        rounded = f'{float(ratio):.{digits}f}'
        okq = (rounded == q)
        bad += (not ok) + (not okq)
        print(f'    n = {n:4d}: T_n = {t} = {float(t):.9f};  closed form {"(3n-4)/2" if n % 2 == 0 else "(3n-4)/2 + 1/(2n)"} '
              f'= {closed(n)}: {"equal" if ok else "DIFFERENT"};  T_n/(n-1)^2 = {ratio} = {dec};  quoted {q}: '
              f'{"agrees" if okq else "DISAGREES (rounds to " + rounded + ")"};  (3/(2n) = {1.5 / n:.6f})')
    viol = sum(1 for n in range(3, 3001) if T(n) != closed(n))
    bad += viol
    print(f'    closed form T_n = (3n-4)/2 (n even), (3n-4)/2 + 1/(2n) (n odd) for all 3 <= n <= 3000: violations = {viol}')
    return bad


def omega_inf(n, D, theta):
    m = n - 1
    return (cosh(m * D) - 1) + 2 * sum((1 - mpf(k) / n) * (cosh((m - k) * D) - 1) * cos(k * theta) for k in range(1, m))


def part_B():
    bad = 0
    print('(B) the limit sequence d\'_k = c_k (cosh((m-k)D) - 1), 60 digits')
    tol = mpf(10) ** (-45)
    for n in (3, 4, 5, 19, 100, 607):
        m = n - 1
        v_form = v_sign = v_low = 0
        worst = None
        for D in (mpf('1e-6'), mpf('1e-3'), mpf('0.05'), mpf('0.5'), mpf(2)):
            if m * D > 600:
                continue
            w = [cosh((m - k) * D) for k in range(0, m + 1)]
            d = [(1 - mpf(k) / n) * (w[k] - 1) for k in range(0, m + 1)] + [mpf(0)] * 3
            for j in range(1, m + 3):
                dj = d[j - 1] - 2 * d[j] + d[j + 1]
                if j <= m - 1:
                    f = (1 - mpf(j) / n) * (w[j - 1] - 2 * w[j] + w[j + 1]) + (w[j - 1] - w[j + 1]) / n
                elif j == m:
                    f = 2 * (cosh(D) - 1) / n
                else:
                    f = mpf(0)
                if abs(dj - f) > tol * (1 + abs(f)):
                    v_form += 1
                if dj < -tol * (1 + abs(f)):
                    v_sign += 1
            d1 = d[0] - 2 * d[1] + d[2]
            if not d1 > 0:
                v_sign += 1
            nth = 4 * n if n <= 100 else 64
            for p in range(0, nth + 1):
                th = pi * p / nth
                om = omega_inf(n, D, th)
                if om < d1 * (1 - mpf(10) ** (-30)):
                    v_low += 1
                r = om / (cosh(m * D) - 1)
                if worst is None or r < worst[0]:
                    worst = (r, float(D), float(th / pi))
        bad += v_form + v_sign + v_low
        lim = T(n) / (n - 1) ** 2
        r8 = omega_inf(n, mpf('1e-12'), pi) / (cosh(m * mpf('1e-12')) - 1)
        rel = abs(r8 / (mpf(lim.numerator) / lim.denominator) - 1)
        if rel > mpf(10) ** (-15):
            bad += 1
        print(f'    n = {n:4d}: second-difference formula violations {v_form}; negative second differences {v_sign}; '
              f'Omega_inf < d\'_0-2d\'_1+d\'_2 on the theta grid: {v_low}; '
              f'Omega_inf(D,pi)/(cosh mD-1) at D = 1e-12 vs T_n/(n-1)^2: rel. diff {mp.nstr(rel, 3)}; '
              f'min over grid of Omega_inf/(cosh mD-1) = {mp.nstr(worst[0], 8)} at D = {worst[1]:g}, theta/pi = {worst[2]:.4f}')
    return bad


def part_C():
    print('(C) D-effect at the smallest separation of the experiment (mD = 0.01), theta = pi')
    for n in (4, 19, 100, 607):
        m = n - 1
        D = mpf('0.01') / m
        lim = T(n) / (n - 1) ** 2
        limf = mpf(lim.numerator) / lim.denominator
        r = omega_inf(n, D, pi) / (cosh(m * D) - 1)
        print(f'    n = {n:4d}: Omega_inf(D,pi)/(cosh mD-1) = {mp.nstr(r, 12)};  T_n/(n-1)^2 = {mp.nstr(limf, 12)};  '
              f'relative difference = {mp.nstr(r / limf - 1, 4)}')
    return 0


if __name__ == '__main__':
    b = part_A() + part_B() + part_C()
    print('ALL CHECKS PASS' if b == 0 else f'{b} CHECK(S) FAILED')
    sys.exit(0 if b == 0 else 1)
