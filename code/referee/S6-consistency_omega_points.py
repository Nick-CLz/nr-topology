#!/usr/bin/env python3
"""S6-consistency: the numbers quoted in Section 10, paragraphs "Positivity of V_0" and "Positivity of Omega".

The paper quotes (double precision, scripts scout_global.py / scout_regimes.py):
   min V_0/(cosh mD - 1)   = 8.24e-2, 1.51e-2, 2.478e-3, 2.474e-3, 2.470e-3   for n = 19, 100, 606, 607, 608
   min Omega/(cosh mD - 1) = 0.444, 0.0819, 0.0151, 0.00248                    for n = 4, 19, 100, 607,
   the latter "agree with T_n/(n-1)^2 to within a relative difference of 4e-5 for n <= 100 and 1.2e-3 for n = 607,
   where the difference is a finite-radius effect".

This script recomputes, with 50-digit mpmath arithmetic and straight from the defining sum eq:hk (no log-scale
tricks, independent of nrcore.py), the values at the minimising grid points reported by the two scripts:
   Omega:  y_2 = 10, mD = 0.01, theta = pi;
   V_0:    y_2 = 12, mD = 0.003, theta = pi (n even) or the Fejer zero next to pi, theta = pi - pi/n (n odd).
It then splits the difference to T_n/(n-1)^2 into the D-effect (limit sequence at the same D) and the rest
(finite radius), and compares the rest with the first-order prediction 8 m^3 (1 - log 2 + ...)/X of eq:beta.

HIGH PRECISION (50 digits), but only at single points: this checks the quoted numbers, not the minimisation.
Usage: python3 S6-consistency_omega_points.py
"""
from fractions import Fraction as Fr
from math import comb
import sys

from mpmath import mp, mpf, exp, log, cosh, cos, pi

mp.dps = 50


_ROWS = {}


def log_h_all(m, y):
    """log h_k(y), k = 0..m, from eq:hk (direct sums; exact integer binomials, Horner in e^{2y})."""
    if m not in _ROWS:
        _ROWS[m] = [comb(m, b) for b in range(0, m + 1)]
    row = _ROWS[m]
    ey = exp(2 * y)
    out = []
    for k in range(0, m + 1):
        # sum_b C(m,b) C(m,b+k) e^{2 b y}, then multiply by e^{(k-m) y}
        p = mpf(0)
        for b in range(m - k, -1, -1):
            p = p * ey + row[b] * row[b + k]
        out.append(log(p) + (k - m) * y)
    return out


def T(n):
    m = n - 1
    return Fr(m * m) + 2 * sum(Fr((-1) ** k * (n - k), n) * (m - k) ** 2 for k in range(1, m))


def values(n, y2, mD, theta):
    m = n - 1
    D = mpf(mD) / m
    l2 = log_h_all(m, mpf(y2))
    l1 = log_h_all(m, mpf(y2) + D)
    L = [l1[k] - l2[k] for k in range(0, m + 1)]
    c = [1 - mpf(k) / n for k in range(0, m + 1)]
    w0 = cosh(m * D) - 1
    omega = w0 + 2 * sum(c[k] * (cosh(L[k]) - 1) * cos(k * theta) for k in range(1, m))
    fej = 1 + 2 * sum(c[k] * cos(k * theta) for k in range(1, m + 1))
    om_inf = w0 + 2 * sum(c[k] * (cosh((m - k) * D) - 1) * cos(k * theta) for k in range(1, m))
    return omega / w0, (omega + fej) / w0, om_inf / w0, fej


def main():
    bad = 0
    print('Omega/(cosh mD - 1) at y_2 = 10, mD = 0.01, theta = pi  (50 digits)')
    quoted = {4: ('0.444', 4.4445e-01), 19: ('0.0819', 8.1872e-02), 100: ('0.0151', 1.5101e-02), 607: ('0.00248', 2.4770e-03)}
    for n in (4, 19, 100, 607):
        m = n - 1
        om, v, om_inf, fej = values(n, 10, '0.01', pi)
        lim = T(n) / (n - 1) ** 2
        limf = mpf(lim.numerator) / lim.denominator
        rel = om / limf - 1
        rel_D = om_inf / limf - 1
        rel_R = (om - om_inf) / limf
        X = exp(mpf(20))
        # first-order finite-radius prediction: L_k^2 ~ (m-k)^2 D^2 - 4 (m-k) s_1(k) D^2 / X, s_1(k) = m(m-k)/(k+1)
        pred = -2 * sum((-1) ** k * (1 - mpf(k) / n) * 4 * (m - k) * mpf(m * (m - k)) / (k + 1) for k in range(1, m)) / X / m ** 2 / limf
        sig = len(quoted[n][0].split('.')[1])
        ok_q = (f'{float(om):.{sig}f}' == quoted[n][0])
        ok_s = abs(float(om) / quoted[n][1] - 1) < 6e-5          # the scripts print 5 significant digits
        bad += (not ok_q) + (not ok_s)
        print(f'  n = {n:4d}: {mp.nstr(om, 10)}  (paper: {quoted[n][0]} -> {"agrees" if ok_q else "DISAGREES"}; '
              f'scout_regimes.py: {quoted[n][1]:.4e} -> {"agrees" if ok_s else "DISAGREES"});  T_n/(n-1)^2 = {mp.nstr(limf, 10)}')
        print(f'            relative difference to T_n/(n-1)^2: total {mp.nstr(rel, 4)} = D-effect {mp.nstr(rel_D, 4)} '
              f'+ finite-radius effect {mp.nstr(rel_R, 4)}  (first-order prediction of the latter: {mp.nstr(pred, 4)});  F_n(pi) = {mp.nstr(fej, 5)}')
    print('  paper: "to within a relative difference of 4e-5 for n <= 100 and 1.2e-3 for n = 607"')
    print('V_0/(cosh mD - 1) at y_2 = 12, mD = 0.003  (50 digits)')
    quoted_v = {19: ('8.24e-2', 8.2352e-02), 100: ('1.51e-2', 1.5101e-02), 606: ('2.478e-3', 2.4780e-03),
                607: ('2.474e-3', 2.4740e-03), 608: ('2.470e-3', 2.4699e-03)}
    for n in (19, 100, 606, 607, 608):
        th = pi if n % 2 == 0 else pi - pi / n
        om, v, om_inf, fej = values(n, 12, '0.003', th)
        _, v_pi, _, fej_pi = values(n, 12, '0.003', pi) if n % 2 else (om, v, om_inf, fej)
        ok_s = abs(float(v) / quoted_v[n][1] - 1) < 6e-5
        mant, expo = quoted_v[n][0].split('e')
        sig = len(mant.split('.')[1])
        ok_q = (f'{float(v):.{sig}e}'.replace('e-0', 'e-') == quoted_v[n][0])
        bad += (not ok_q) + (not ok_s)
        lim = T(n) / (n - 1) ** 2
        extra = '' if n % 2 == 0 else f';  at theta = pi instead: V_0/(cosh mD-1) = {mp.nstr(v_pi, 8)} (F_n(pi) = {mp.nstr(fej_pi, 4)})'
        print(f'  n = {n:4d}: theta = {"pi" if n % 2 == 0 else "pi - pi/n"}: {mp.nstr(v, 8)}  (paper: {quoted_v[n][0]} -> '
              f'{"agrees" if ok_q else "DISAGREES"}; scout_global.py: {quoted_v[n][1]:.4e} -> {"agrees" if ok_s else "DISAGREES"}); '
              f'F_n(theta) = {mp.nstr(fej, 3)};  T_n/(n-1)^2 = {float(lim):.7e}{extra}')
    print('ALL QUOTED VALUES REPRODUCED' if bad == 0 else f'{bad} DISAGREEMENT(S)')
    return bad


if __name__ == '__main__':
    sys.exit(0 if main() == 0 else 1)
