#!/usr/bin/env python3
"""
Referee F3-monotone, script 3: NUMERICAL test of Proposition 6.2(i) of paper/main.tex,

      (-1)^j d^j/dnu^j b(y;nu) > 0      (j >= 1, y > 0, nu > 0),

for integer and non-integer p >= 1 and the orders j = 1..16, on a structured grid.

Method A (main): exact Taylor arithmetic (see F3-monotone_lib.py); no numerical
differentiation.  Working precision 50 digits, raised automatically (130, 320, 800
digits) at points where a coefficient is too small to be resolved.
Method B (cross-check): Cauchy's formula on the circle |nu-nu0| = nu0/2 with b
evaluated at complex nu by direct summation.
"""
import os
import sys
import time
import importlib.util

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("f3lib", os.path.join(HERE, "F3-monotone_lib.py"))
lib = importlib.util.module_from_spec(spec)
spec.loader.exec_module(lib)

from mpmath import mp, mpf, mpc, sqrt, pi, factorial, coth, diff, binomial

mp.dps = 50
T0 = time.time()
ok_all = True
J = 16


def report(name, ok, extra=""):
    global ok_all
    ok_all = ok_all and bool(ok)
    print(f"[{'ok' if ok else 'FAIL'}] {name} {extra}   ({time.time() - T0:.1f}s)", flush=True)


def b_taylor_cauchy(p, nu0, y, n, M=256):
    r = nu0 / 2
    vals = []
    for k in range(M):
        w = mp.expjpi(mpf(2 * k) / M)
        vals.append((w, lib.b_val(p, sqrt(nu0 + r * w), y)))
    out = []
    for j in range(n + 1):
        t = mpc(0)
        for w, v in vals:
            t += v * w ** (-j)
        out.append((t / M) / r ** j)
    return out


# ---------------------------------------------------------------- A vs B
worst = mpf(0)
for (p, nu0, y) in [(mpf('2.7'), mpf('1.3'), mpf('0.6')), (mpf(3), mpf(4), mpf('1.1')), (pi, mpf(20), mpf('0.4'))]:
    A = lib.b_taylor(p, nu0, y, 12)
    B = b_taylor_cauchy(p, nu0, y, 12)
    for j in range(0, 13):
        worst = max(worst, abs(A[j] - B[j]) / abs(A[j]))
report(f"methods A (Taylor arithmetic) and B (Cauchy integral, 256 nodes) agree for j<=12 at 3 points: max rel. diff {mp.nstr(worst, 3)}",
       worst < mpf(10) ** (-40))

# ---------------------------------------------------------------- closed form p = 1
worst = mpf(0)
for y in [mpf('0.3'), mpf(2)]:
    for nu0 in [mpf('0.2'), mpf(1), mpf(7)]:
        A = lib.b_taylor(mpf(1), nu0, y, 10)
        c = coth(y)
        for j in range(0, 11):
            exact = diff(lambda v: (1 - v) / (c + sqrt(v)), nu0, j) / factorial(j)
            worst = max(worst, abs(A[j] - exact) / (abs(exact) + mpf(10) ** (-30)))
report(f"p=1: Taylor coefficients agree with those of the closed form (1-nu)/(coth y+sqrt(nu)), j<=10: {mp.nstr(worst, 3)}",
       worst < mpf(10) ** (-25))

# ---------------------------------------------------------------- structured grid
P_LIST = [mpf(1), mpf('1.25'), mpf('1.5'), mpf(2), mpf('2.7'), mpf(3), pi, mpf(4), mpf('5.5'), mpf(8), mpf('12.3'), mpf(20)]
Y_LIST = [mpf('0.08'), mpf('0.3'), mpf(1), mpf('2.5'), mpf(6)]
viol = 0
npts = 0
unresolved = 0
raised = {}
min_norm = [mpf(10) ** 9] * (J + 1)
arg_min = [None] * (J + 1)
for p in P_LIST:
    for y in Y_LIST:
        for nu0 in [mpf('0.001'), mpf('0.3'), p * p / 4, p * p * mpf('0.99'), p * p, p * p * mpf('1.5'), 4 * p * p + 30]:
            bt, d, res = lib.adaptive(lambda n: lib.b_taylor(p, nu0, y, n), nu0, J)
            npts += 1
            raised[d] = raised.get(d, 0) + 1
            if not res:
                unresolved += 1
            nrm = lib.normalised(bt, nu0)
            for j in range(1, J + 1):
                if nrm[j] < min_norm[j]:
                    min_norm[j] = nrm[j]
                    arg_min[j] = (p, y, nu0)
                if not nrm[j] > 0:
                    viol += 1
                    print(f"   VIOLATION p={p} y={y} nu={nu0} j={j} value={mp.nstr(nrm[j], 5)} (digits {d})")
report(f"Prop 6.2(i): (-1)^j d_nu^j b > 0 for j=1..{J} at {npts} grid points (12 values of p in [1,20], 5 of y in [0.08,6], "
       f"7 of nu incl. nu=p^2 and nu>p^2): violations {viol}, unresolved points {unresolved}; digits used: {raised}",
       viol == 0 and unresolved == 0)
print("     min over the grid of (-1)^j b_j nu^(j-1/2)/|binom(1/2,j)|  (b_j = Taylor coefficient of b; value 1 for the model -sqrt(nu)):")
for j in range(1, J + 1):
    a_ = arg_min[j]
    print(f"       j={j:2d}: {mp.nstr(min_norm[j], 5):>14}   at p={mp.nstr(a_[0], 5)}, y={mp.nstr(a_[1], 3)}, nu={mp.nstr(a_[2], 5)}")

# the smallest values occur for large p, small y, small nu, where the singular part of chi at nu=0
# has the tiny amplitude 4^p/psi(y;0)^2:
p, y = mpf(20), mpf('0.08')
amp = 4 ** p / lib.psi2(p, mpf(0), y)[0] ** 2
print(f"     for comparison: 4^p/psi(y;0)^2 at p=20, y=0.08 is {mp.nstr(amp, 5)}")

print("\nALL SIGN TESTS PASSED" if ok_all else "\nSOME TEST FAILED")
sys.exit(0 if ok_all else 1)
