#!/usr/bin/env python3
"""
Referee F3-monotone, script 4: tests of what the proof of Theorem 7.1 of paper/main.tex
takes from Section 6 (part 1; part 2 is F3-monotone_5_kernel.py).

  K1  random search for violations of Proposition 6.2(i), j <= 12 (adaptive precision)
  K2  L(nu) = log(u(y1;sqrt nu)/u(y2;sqrt nu)), y1 > y2:  L > 0, (-1)^j L^(j) > 0,
      (-1)^j (cosh L - 1)^(j) > 0 for 0 < nu < p^2, j <= 16; and an illustration that
      this fails for nu > p^2 (role of the hypothesis m <= p)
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


# ------------------------------------------------------------------ K1
random.seed(20261226)
viol = 0
nr = 0
unres = 0
tmin = mpf(10) ** 9
while time.time() - T0 < 16:
    p = mpf(1) + mpf(random.random()) ** 2 * 14
    if nr % 4 == 0:
        p = mpf(random.randint(1, 12))            # integer exponents too
    y = mpf(10) ** (mpf(random.uniform(-1.2, 0.8)))
    nu0 = mpf(10) ** (mpf(random.uniform(-3, 0))) * (4 * p * p + 10)
    bt, d, res = lib.adaptive(lambda n: lib.b_taylor(p, nu0, y, n), nu0, 12)
    nr += 1
    if not res:
        unres += 1
    nrm = lib.normalised(bt, nu0)
    for j in range(1, 13):
        tmin = min(tmin, nrm[j])
        if not nrm[j] > 0:
            viol += 1
            print("   VIOLATION", p, y, nu0, j, nrm[j])
report(f"K1 Prop 6.2(i), random search: {nr} points (p in [1,15] real or integer, y in [0.06,6.3], nu in [1e-3,1]*(4p^2+10)), "
       f"j<=12: violations {viol}, unresolved {unres}; min normalised value {mp.nstr(tmin, 4)}", viol == 0 and unres == 0)

# ------------------------------------------------------------------ K2
viol = 0
npts = 0
for p in [mpf(1), mpf('1.5'), mpf(2), mpf('2.7'), mpf(4), mpf('6.5'), mpf(10)]:
    for (y1, y2) in [(mpf('0.5'), mpf('0.1')), (mpf(2), mpf('0.3')), (mpf(3), mpf('2.9')), (mpf(8), mpf('0.05'))]:
        for frac in [mpf('0.002'), mpf('0.2'), mpf('0.6'), mpf('0.97')]:
            nu0 = frac * p * p

            def Lser(n):
                return [a_ - b_ for a_, b_ in zip(lib.logu_taylor(p, nu0, y1, n), lib.logu_taylor(p, nu0, y2, n))]
            L, d, res = lib.adaptive(Lser, nu0, J)
            old = mp.dps
            mp.dps = d
            npts += 1
            if not res or not L[0] > 0:
                viol += 1
            for j in range(1, J + 1):
                if not (-1) ** j * L[j] > 0:
                    viol += 1
            eL = lib.sexp(L, J)
            emL = lib.sexp([-t for t in L], J)
            phi = [(u_ + v_) / 2 for u_, v_ in zip(eL, emL)]
            phi[0] -= 1
            for j in range(0, J + 1):
                if not (-1) ** j * phi[j] > 0:
                    viol += 1
            mp.dps = old
report(f"K2 L>0, (-1)^j L^(j)>0 and (-1)^j (cosh L-1)^(j)>0 for j<={J} at {npts} points (7 values of p, 4 pairs y1>y2, 0<nu<p^2): "
       f"violations {viol}", viol == 0)

p, y1, y2 = mpf('2.5'), mpf(2), mpf('0.3')
nu0 = mpf(9)
L = [a_ - b_ for a_, b_ in zip(lib.logu_taylor(p, nu0, y1, 2), lib.logu_taylor(p, nu0, y2, 2))]
eL = lib.sexp(L, 2)
emL = lib.sexp([-t for t in L], 2)
phi1 = (eL[1] + emL[1]) / 2
report(f"K2 (illustration) p=2.5, nu=9>p^2: L = {mp.nstr(L[0], 5)} < 0 and (cosh L-1)' = {mp.nstr(phi1, 5)} > 0: "
       "for nu > p^2 condition (1.1) fails, so m <= p is needed", L[0] < 0 and phi1 > 0)



print("\nALL TESTS PASSED" if ok_all else "\nSOME TEST FAILED")
sys.exit(0 if ok_all else 1)
