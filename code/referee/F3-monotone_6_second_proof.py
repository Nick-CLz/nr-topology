#!/usr/bin/env python3
"""
Referee F3-monotone, script 6: NUMERICAL checks (30 digits; H3 with 60) of the remark
"A second proof of Theorem 7.1" in Section 7 of paper/main.tex, pointwise in y,
for integer and non-integer p >= 1.

  H1  energy identity for complex nu (Re sqrt(nu) > 0)
  H2  chi(y;.) maps the upper half-plane into itself (random points, also near the cut and near 0)
  H3  Wronskian of psi(.;i sqrt s) and its conjugate = 2 i sqrt(s) 4^p (independent of y);
      boundary values  Im chi(y;-s+i0) = 4^p sqrt(s)/|psi(y;i sqrt s)|^2 as a limit from above
  H4  growth, uniformly in the closed right half-plane of kappa = sqrt(nu):
      kappa (chi - kappa) -> p(p+1)/(2 sinh^2 y);  chi = chi(0) + O(|kappa|) near 0
  H5  the formula  chi(y;nu) = chi(y;0) + (nu/pi) int_0^oo 4^p sqrt(s)|psi(y;i sqrt s)|^-2 /(s(s+nu)) ds
      for nu > 0 and for complex nu
  H6  b(y;nu) = (p^2-nu) * int_0^oo rho_y(s)/(s+nu) ds,  rho_y(s) = 4^p sqrt(s)/(pi (s+p^2)|psi(y;i sqrt s)|^2),
      also for nu = 0 and for nu > p^2
  H7  the density near s = 0 and s = oo:  4^p|psi(y;i tau)|^-2 -> 4^p/psi(y;0)^2 (tau->0), -> 1 (tau->oo),
      so rho_y(s)/(s+nu) is integrable at 0 and at oo, also for nu = 0

Quadrature in tau = sqrt(s): composite Gauss-Legendre (48 nodes per panel) on
[0,.1,.5,1,2,4,...,256] and on [256,oo) after tau = 256/x.  The function
Dt(tau) = 4^p/|psi(y;i tau)|^2 is tabulated once per (p,y); the accuracy of the rule
is measured on p = 1, where Dt = (tau^2+1)/(tau^2+coth^2 y) exactly.
"""
import os
import sys
import time
import random
import importlib.util

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("f3lib", os.path.join(HERE, "F3-monotone_lib.py"))
lib = importlib.util.module_from_spec(spec)
spec.loader.exec_module(lib)

from mpmath import mp, mpf, mpc, sqrt, pi, quad, sinh, cosh, coth, exp, conj, inf
from mpmath.calculus.quadrature import GaussLegendre

mp.dps = 30
T0 = time.time()
ok_all = True


def report(name, ok, extra=""):
    global ok_all
    ok_all = ok_all and bool(ok)
    print(f"[{'ok' if ok else 'FAIL'}] {name} {extra}   ({time.time() - T0:.1f}s)", flush=True)


def chi(p, nu, y):
    """chi(y;nu) for nu in C minus (-oo,0] (principal sqrt), or nu >= 0"""
    ps, ps1 = lib.psi2(p, sqrt(nu), y)
    return -ps1 / ps


def Dt(p, tau, y):
    """4^p / |psi(y; i tau)|^2"""
    ps, _ = lib.psi2(p, mpc(0, tau), y)
    return 4 ** p / (ps.real ** 2 + ps.imag ** 2)


# ------------------------------------------------------------------ quadrature rule in tau
_gl = GaussLegendre(mp)
BREAKS = [mpf(0), mpf('0.1'), mpf('0.5'), mpf(1), mpf(2), mpf(4), mpf(8), mpf(16), mpf(32), mpf(64), mpf(128), mpf(256)]
TAU_NODES = []        # (tau, weight)
for a_, b_ in zip(BREAKS[:-1], BREAKS[1:]):
    for x, w in _gl.get_nodes(a_, b_, 5, mp.prec):
        TAU_NODES.append((x, w))
TMAX = BREAKS[-1]
for x, w in _gl.get_nodes(mpf(0), mpf(1), 5, mp.prec):       # tau = TMAX/x
    TAU_NODES.append((TMAX / x, w * TMAX / (x * x)))


class Table:
    """Dt - 1 on the quadrature nodes for fixed (p, y)"""

    def __init__(self, p, y, exact=None):
        self.p, self.y = p, y
        if exact is None:
            self.E = [Dt(p, t, y) - 1 for t, _ in TAU_NODES]
        else:
            self.E = [exact(t) - 1 for t, _ in TAU_NODES]

    def chi_formula(self, nu):
        """chi(y;0) + (nu/pi) int_0^oo 4^p sqrt(s)|psi|^-2/(s(s+nu)) ds, written with s = tau^2:
        = chi(y;0) + (2 nu/pi) int_0^oo Dt/(tau^2+nu) dtau,  and  (2 nu/pi) int dtau/(tau^2+nu) = sqrt(nu)"""
        I = sum(w * e / (t * t + nu) for (t, w), e in zip(TAU_NODES, self.E))
        return chi(self.p, mpf(0), self.y) + sqrt(nu) + 2 * nu / pi * I

    def G(self, nu):
        """int_0^oo rho_y(s)/(s+nu) ds = (2/pi) int_0^oo tau^2 Dt/((tau^2+p^2)(tau^2+nu)) dtau;
        the part with Dt = 1 equals 1/(p+sqrt(nu))"""
        p = self.p
        I = sum(w * e * t * t / ((t * t + p * p) * (t * t + nu)) for (t, w), e in zip(TAU_NODES, self.E))
        return 1 / (p + sqrt(nu)) + 2 / pi * I


# accuracy of the rule on the exact case p = 1
worst = mpf(0)
for y in [mpf('0.5'), mpf('1.5')]:
    c = coth(y)
    tab = Table(mpf(1), y, exact=lambda t: (t * t + 1) / (t * t + c * c))
    for nu in [mpf('0.01'), mpf(1), mpf(30)]:
        k = sqrt(nu)
        worst = max(worst, abs(tab.chi_formula(nu) - (k + (c * c - 1) / (k + c))))
        worst = max(worst, abs(tab.G(nu) - 1 / (c + k)))
report(f"quadrature rule ({len(TAU_NODES)} nodes) on the exact case p=1: max abs. error {mp.nstr(worst, 3)}", worst < mpf(10) ** (-24))

# ------------------------------------------------------------------ H1
worst = mpf(0)
ncase = 0
for p in [mpf('1.5'), mpf(4)]:
    for nu in [mpc(1, 2), mpc(-3, 2), mpc('0.5', -4)]:
        y = mpf('0.6')
        kappa = sqrt(nu)
        ps, ps1 = lib.psi2(p, kappa, y)
        lhs = -ps1 * conj(ps)

        def f(v):
            a, a1 = lib.psi2(p, kappa, v)
            m2 = a.real ** 2 + a.imag ** 2
            return a1.real ** 2 + a1.imag ** 2 + (p * (p + 1) / sinh(v) ** 2 + nu) * m2
        rhs = quad(f, [y, y + 1, y + 4, y + 16, inf])
        worst = max(worst, abs(lhs - rhs) / abs(lhs))
        ncase += 1
report(f"H1 energy identity -psi' conj(psi) = int(|psi'|^2+p(p+1)/sinh^2|psi|^2) + nu int|psi|^2, {ncase} complex cases: "
       f"max rel. diff {mp.nstr(worst, 3)}", worst < mpf(10) ** (-18))

# ------------------------------------------------------------------ H2
random.seed(7)
minratio = None
cnt = 0
for it in range(900):
    p = mpf(random.choice(['1', '1.3', '2', '2.7', '3.14159', '5', '7.5', '11']))
    y = mpf(10) ** mpf(random.uniform(-1, 0.7))
    mode = it % 3
    if mode == 0:        # generic
        nu = mpc(random.uniform(-60, 60), mpf(10) ** random.uniform(-2, 2))
    elif mode == 1:      # very close to the cut
        nu = mpc(-mpf(10) ** random.uniform(-3, 2.5), mpf(10) ** random.uniform(-12, -3))
    else:                # near 0
        r = mpf(10) ** random.uniform(-10, -1)
        nu = r * mp.expj(mpf(random.uniform(0.001, 3.14)))
    c = chi(p, nu, y)
    ratio = c.imag / sqrt(nu).imag
    cnt += 1
    if minratio is None or ratio < minratio[0]:
        minratio = (ratio, p, y, nu)
report(f"H2 Im chi(y;nu) > 0 at {cnt} random points of the upper half-plane (incl. distance 1e-12 from the cut and |nu| down to 1e-10): "
       f"min of Im chi / Im sqrt(nu) = {mp.nstr(minratio[0], 5)} (p={mp.nstr(minratio[1], 4)}, y={mp.nstr(minratio[2], 3)})",
       minratio[0] > 0)

# ------------------------------------------------------------------ H3  (60 digits: the Wronskian is a small
# difference of large products when y is small)
mp.dps = 60
worst = mpf(0)
worstB = mpf(0)
worstC = mpf(0)
for p in [mpf(1), mpf('1.5'), mpf('2.7'), mpf(4), mpf('6.5')]:
    for s in [mpf('0.01'), mpf(1), mpf(9), mpf(200)]:
        tau = sqrt(s)
        for y in [mpf('0.2'), mpf(1), mpf(3)]:
            ps, ps1 = lib.psi2(p, mpc(0, tau), y)
            W = ps * conj(ps1) - ps1 * conj(ps)
            worst = max(worst, abs(W - mpc(0, 2 * tau * 4 ** p)) / (abs(ps) * abs(ps1)))
            bdry = -ps1 / ps
            dens = 4 ** p * tau / abs(ps) ** 2
            worstB = max(worstB, abs(bdry.imag - dens) / abs(bdry))
            # limit from above: |chi(-s+i eps) - bdry| = O(eps)
            d1 = abs(chi(p, mpc(-s, mpf(10) ** (-15)), y) - bdry) / mpf(10) ** (-15)
            d2 = abs(chi(p, mpc(-s, mpf(10) ** (-30)), y) - bdry) / mpf(10) ** (-30)
            worstC = max(worstC, abs(d1 / d2 - 1))
            low = chi(p, mpc(-s, -mpf(10) ** (-30)), y)
            worstC = max(worstC, abs(low - conj(chi(p, mpc(-s, mpf(10) ** (-30)), y))) / abs(low))
report(f"H3 psi conj(psi)' - psi' conj(psi) = 2 i sqrt(s) 4^p for kappa = i sqrt(s), 60 cases (y=0.2,1,3: independent of y): "
       f"max error relative to |psi||psi'| {mp.nstr(worst, 3)}", worst < mpf(10) ** (-50))
report(f"H3 Im(-psi'/psi) at kappa=i sqrt(s) equals 4^p sqrt(s)/|psi|^2: max error relative to |chi| {mp.nstr(worstB, 3)}",
       worstB < mpf(10) ** (-50))
report(f"H3 chi(y;-s+i eps) - (boundary value) = O(eps) (eps = 1e-15, 1e-30: quotients agree to {mp.nstr(worstC, 3)}); "
       "values below the cut are the complex conjugates", worstC < mpf(10) ** (-10))
mp.dps = 30

# ------------------------------------------------------------------ H4
worst = mpf(0)
for p in [mpf(1), mpf('2.7'), mpf(5)]:
    for y in [mpf('0.3'), mpf('1.2')]:
        lim = p * (p + 1) / (2 * sinh(y) ** 2)
        for R in [mpf(10) ** 3, mpf(10) ** 5]:
            for k in range(0, 9):
                kappa = R * mp.expj(-pi / 2 + pi * k / 8)      # closed right half-plane, incl. the imaginary axis
                ps, ps1 = lib.psi2(p, kappa, y)
                c = -ps1 / ps
                worst = max(worst, abs(kappa * (c - kappa) - lim) / lim * R)
report(f"H4 kappa (chi - kappa) = p(p+1)/(2 sinh^2 y) + O(1/|kappa|) for |kappa| = 1e3, 1e5 and 9 directions with "
       f"|arg kappa| <= pi/2: scaled error {mp.nstr(worst, 3)} = O(1)", worst < 10 ** 3)
print("     so chi(y;nu) = sqrt(nu) + O(|nu|^(-1/2)) as |nu| -> oo, uniformly up to both sides of the cut.")
worst = mpf(0)
for p in [mpf(1), mpf('2.7'), mpf(5)]:
    for y in [mpf('0.3'), mpf('1.2')]:
        ps, ps1 = lib.psi2(p, mpf(0), y)
        c0 = -ps1 / ps
        slope = 4 ** p / ps ** 2
        for r in [mpf(10) ** (-5), mpf(10) ** (-10)]:
            for k in range(0, 9):
                kappa = r * mp.expj(-pi / 2 + pi * k / 8)
                a, a1 = lib.psi2(p, kappa, y)
                worst = max(worst, abs(-a1 / a - c0 - slope * kappa) / r ** 2)
report(f"H4 near 0: |chi - chi(y;0) - (4^p/psi(y;0)^2) kappa| <= C |kappa|^2 for |kappa| = 1e-5, 1e-10, |arg kappa| <= pi/2: "
       f"C = {mp.nstr(worst, 3)}", worst < 10 ** 3)

# ------------------------------------------------------------------ H5, H6
worst5 = mpf(0)
worst5c = mpf(0)
worst6 = mpf(0)
n5 = n6 = 0
minG = None
for p in [mpf('1.5'), mpf(2), mpf('2.7'), pi, mpf(4), mpf('6.5')]:
    for y in [mpf('0.5'), mpf('1.5')]:
        tab = Table(p, y)
        for nu in [mpf('0.01'), mpf(1), p * p, mpf(30)]:
            ref = chi(p, nu, y)
            worst5 = max(worst5, abs(tab.chi_formula(nu) - ref) / abs(ref))
            n5 += 1
        for nu in [mpc(2, 3), mpc(-5, 6), mpc(-1, -4)]:
            ref = chi(p, nu, y)
            worst5c = max(worst5c, abs(tab.chi_formula(nu) - ref) / abs(ref))
        for nu in [mpf(0), mpf(1), mpf(4), p * p + 3, mpf(50)]:
            g = tab.G(nu)
            b = lib.b_val(p, sqrt(nu), y)
            worst6 = max(worst6, abs((p * p - nu) * g - b) / (abs(b) + mpf(10) ** (-5)))
            n6 += 1
            if minG is None or g < minG:
                minG = g
report(f"H5 formula for chi(y;nu), nu>0: {n5} cases (p in {{1.5,2,2.7,pi,4,6.5}}, y in {{0.5,1.5}}, nu in {{0.01,1,p^2,30}}): "
       f"max rel. diff {mp.nstr(worst5, 3)}", worst5 < mpf(10) ** (-20))
report(f"H5 the same formula for complex nu off the cut (36 cases, nu in {{2+3i,-5+6i,-1-4i}}): max rel. diff {mp.nstr(worst5c, 3)}",
       worst5c < mpf(10) ** (-20))
# close to the cut the fixed rule is inaccurate (poles of 1/(tau^2+nu) near the real tau-axis); use adaptive quadrature there
worst5d = mpf(0)
for (p, y, nu) in [(mpf('2.7'), mpf('0.8'), mpc(-1, '-0.2')), (mpf(3), mpf('0.8'), mpc(-5, '0.05'))]:
    t0 = sqrt(-nu).real
    I = quad(lambda t: (Dt(p, t, y) - 1) / (t * t + nu), [0, t0 / 2, t0, 2 * t0, 4 * t0 + 4, 64, 1024, inf])
    val = chi(p, mpf(0), y) + sqrt(nu) + 2 * nu / pi * I
    worst5d = max(worst5d, abs(val - chi(p, nu, y)) / abs(val))
report(f"H5 complex nu close to the cut (nu = -1-0.2i, -5+0.05i; adaptive quadrature): max rel. diff {mp.nstr(worst5d, 3)}",
       worst5d < mpf(10) ** (-15))
report(f"H6 b(y;nu) = (p^2-nu) int_0^oo rho_y(s)/(s+nu) ds, {n6} cases incl. nu=0 and nu>p^2: max rel. diff {mp.nstr(worst6, 3)}; "
       f"min of the integral = {mp.nstr(minG, 5)} > 0", worst6 < mpf(10) ** (-20) and minG > 0)

# ------------------------------------------------------------------ H7
worst0 = mpf(0)
worstoo = mpf(0)
worstoo3 = mpf(0)
for p in [mpf(1), mpf('2.7'), mpf(4), mpf('6.5')]:
    for y in [mpf('0.3'), mpf('0.9'), mpf(2)]:
        d0 = 4 ** p / lib.psi2(p, mpf(0), y)[0] ** 2
        for t in [mpf(10) ** (-4), mpf(10) ** (-8)]:
            worst0 = max(worst0, abs(Dt(p, t, y) / d0 - 1) / t ** 2)
        v1 = (Dt(p, mpf(10) ** 3, y) - 1) * mpf(10) ** 6
        v2 = (Dt(p, mpf(10) ** 5, y) - 1) * mpf(10) ** 10
        lim = -p * (p + 1) / (2 * sinh(y) ** 2)        # predicted: Dt - 1 ~ -p(p+1)/(2 sinh^2(y) tau^2)
        worstoo = max(worstoo, abs(v2 / lim - 1))
        worstoo3 = max(worstoo3, abs(v1 / lim - 1))
report(f"H7 tau->0: 4^p|psi(y;i tau)|^-2 = (4^p/psi(y;0)^2)(1+O(tau^2)), scaled error {mp.nstr(worst0, 3)}; "
       f"tau->oo: 4^p|psi|^-2 - 1 ~ -p(p+1)/(2 sinh^2(y) tau^2), rel. deviation {mp.nstr(worstoo3, 3)} at tau=1e3 and {mp.nstr(worstoo, 3)} at tau=1e5",
       worst0 < 10 ** 5 and worstoo < mpf(10) ** (-6) and worstoo3 < mpf(10) ** (-2))
print("     hence rho_y(s) ~ const*sqrt(s) at 0 and ~ s^(-1/2)/pi at infinity: rho_y(s)/(s+nu) is integrable for every nu >= 0.")

print("\nALL TESTS PASSED" if ok_all else "\nSOME TEST FAILED")
sys.exit(0 if ok_all else 1)
