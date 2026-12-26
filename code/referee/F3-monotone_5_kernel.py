#!/usr/bin/env python3
"""
Referee F3-monotone, script 5: Theorem 7.1 of paper/main.tex through the divided
differences used in its proof (part 2 of the tests; part 1 is F3-monotone_4_random_L.py).

  K3  EXACT (rational arithmetic): p = m = n-1, e^{y1}, e^{y2} rational; the numbers
      a_j = (-1)^j phi[nu_0..nu_j] for phi = cosh L - 1 at the nodes (m-i)^2 are > 0
      (j >= 1), a_0 = 0; inequality (7.2) on a grid of theta (floating point from exact data)
  K4  NUMERICAL, 320 digits: the same for real p >= m (integer and non-integer) and for y2 = 0
"""
import os
import sys
import time
import random
import importlib.util
from fractions import Fraction
from math import comb

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("f3lib", os.path.join(HERE, "F3-monotone_lib.py"))
lib = importlib.util.module_from_spec(spec)
spec.loader.exec_module(lib)

from mpmath import mp, mpf, sqrt, pi, binomial, gamma, log, cosh, cos, exp

mp.dps = 50
T0 = time.time()
ok_all = True
J = 16


def report(name, ok, extra=""):
    global ok_all
    ok_all = ok_all and bool(ok)
    print(f"[{'ok' if ok else 'FAIL'}] {name} {extra}   ({time.time() - T0:.1f}s)", flush=True)


# ------------------------------------------------------------------ K3 exact
def h_int(m, k, E):
    """h_k for p = m integer, E = e^y rational (formula below Lemma 2.1)"""
    return sum(comb(m, l) * comb(m, l + k) * E ** (m - k - 2 * l) for l in range(0, m - k + 1))


def divided_differences(xs, fs):
    """Newton divided differences f[x_0..x_j], j=0..len-1"""
    n = len(xs)
    table = list(fs)
    out = [table[0]]
    for j in range(1, n):
        table = [(table[i + 1] - table[i]) / (xs[i + j] - xs[i]) for i in range(n - j)]
        out.append(table[0])
    return out


pairs = [(Fraction(3, 2), Fraction(1)), (Fraction(2), Fraction(11, 10)), (Fraction(5), Fraction(1)),
         (Fraction(101, 100), Fraction(1)), (Fraction(7, 3), Fraction(9, 4)), (Fraction(40), Fraction(3, 2))]
bad = 0
cases = 0
min_ratio = None
for n in [2, 3, 4, 5, 6, 8, 11, 16, 23, 32, 45]:
    m = n - 1
    for (E1, E2) in pairs:
        xs = [Fraction((m - i) ** 2) for i in range(0, m + 1)]
        phis = []
        for i in range(0, m + 1):
            k = m - i
            R = h_int(m, k, E1) / h_int(m, k, E2)
            phis.append((R + 1 / R) / 2 - 1)
        dd = divided_differences(xs, phis)
        a = [(-1) ** j * dd[j] for j in range(0, m + 1)]
        cases += 1
        if a[0] != 0 or any(not (aj > 0) for aj in a[1:]):   # a_0 = phi(m^2) = cosh(L_m)-1 = 0 for p = m
            bad += 1
report(f"K3 EXACT: p=m=n-1, a_0 = 0 and a_j = (-1)^j phi[nu_0..nu_j] > 0 (1<=j<=m) for n in {{2,...,45}} (11 values), "
       f"6 rational pairs (e^y1,e^y2), also e^y2 = 1 (y2 = 0): failures {bad} of {cases}", bad == 0)

# inequality (7.2)/(7.1) itself at rational angles is transcendental; test it in floating point from exact data
import math
worst = None
for n in [2, 3, 5, 9, 16, 30]:
    m = n - 1
    for (E1, E2) in pairs:
        co = []
        for k in range(0, m + 1):
            R = h_int(m, k, E1) / h_int(m, k, E2)
            co.append(mpf((R + 1 / R - 2).numerator) / mpf((R + 1 / R - 2).denominator) / 2)
        for it in range(0, 241):
            th = pi * it / 240
            val = (1 - mpf(0) / n) * co[0] + 2 * sum((1 - mpf(k) / n) * co[k] * cos(k * th) for k in range(1, m + 1))
            rel = val / co[0]
            if worst is None or rel < worst[0]:
                worst = (rel, n, E1, E2, it)
report(f"K3 inequality (7.2) for p=n-1 on 241 angles, n in {{2,3,5,9,16,30}}, 6 pairs: min of LHS/(cosh L_0 - 1) = {mp.nstr(worst[0], 6)} "
       f"(n={worst[1]}, e^y1={worst[2]}, e^y2={worst[3]}, theta=pi*{worst[4]}/240)", worst[0] > 0)

# ------------------------------------------------------------------ K4 non-integer p, 320 digits
mp.dps = 320


def hk_ratio_log(p, k, y1, y2):
    """L_k = log(h_k(y1)/h_k(y2)) = log(u(y1;k)/u(y2;k)); y = 0 allowed (Gauss value)"""
    def logu(y):
        if y == 0:
            return log(gamma(k + 1) * gamma(2 * p + 1) / (gamma(k + p + 1) * gamma(p + 1)))
        S0 = lib.sums(p, mpf(k), exp(-2 * y))[0]
        return (p - k) * y + log(S0)
    return logu(y1) - logu(y2)


bad = 0
cases = 0
worst = None
smallest = None
for (n, p) in [(2, mpf(1)), (2, mpf('1.7')), (3, mpf('2.001')), (4, mpf('3.5')), (5, pi + 1), (7, mpf(6)), (7, mpf('6.25')),
               (9, mpf('8.5')), (12, mpf(11)), (12, mpf('13.9')), (16, mpf('15.01')), (20, mpf('19.5')), (20, mpf(40))]:
    m = n - 1
    for (y1, y2) in [(mpf('0.9'), mpf('0.3')), (mpf(3), mpf(0)), (mpf('0.5'), mpf('0.49'))]:
        Ls = [hk_ratio_log(p, k, y1, y2) for k in range(0, m + 1)]
        xs = [mpf((m - i) ** 2) for i in range(0, m + 1)]
        phis = [cosh(Ls[m - i]) - 1 for i in range(0, m + 1)]
        dd = divided_differences(xs, phis)
        a = [(-1) ** j * dd[j] for j in range(0, m + 1)]
        cases += 1
        if any(L_ < 0 for L_ in Ls) or a[0] < 0 or any(not (aj > 0) for aj in a[1:]):
            bad += 1
            print("   FAILURE", n, p, y1, y2)
        # size of the divided differences relative to the data, to document the digits needed
        rel = min(abs(aj) for aj in a[1:]) / max(abs(v) for v in phis)
        if smallest is None or rel < smallest:
            smallest = rel
        for it in range(0, 181):
            th = pi * it / 180
            val = phis[m] + 2 * sum((1 - mpf(k) / n) * phis[m - k] * cos(k * th) for k in range(1, m + 1))
            r = val / phis[m]
            if worst is None or r < worst[0]:
                worst = (r, n, p, y1, y2)
report(f"K4 real p>=m, 320 digits: L_k>=0, a_0>=0, a_j>0 (1<=j<=m) in {cases} cases (n<=20, p integer and non-integer, y2=0 included): "
       f"failures {bad}; smallest |a_j|/max|phi| = {mp.nstr(smallest, 3)}", bad == 0)
report(f"K4 inequality (7.2) on 181 angles in the same cases: min LHS/(cosh L_0-1) = {mp.nstr(worst[0], 6)} "
       f"(n={worst[1]}, p={mp.nstr(worst[2], 6)}, y1={mp.nstr(worst[3], 3)}, y2={mp.nstr(worst[4], 3)})", worst[0] > 0)
mp.dps = 50

print("\nALL TESTS PASSED" if ok_all else "\nSOME TEST FAILED")
sys.exit(0 if ok_all else 1)
