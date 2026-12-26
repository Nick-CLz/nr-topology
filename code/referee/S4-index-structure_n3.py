"""S4-index-structure_n3.py -- the closing paragraph of Section 9: "for n = 3 the system (Ek) is S_{H+1} up to constant
factors (f_1 = 2r(H+1+r^2), f_2 = r^2), so that Theorem thm:B gives NR(3,H) for all H >= 0".

 (1) [float, nrcore] f_1, f_2 of nrcore.log_f_direct agree with 2r(H+1+r^2) and r^2 (n = 3), H in {0, 0.4, 3, 50}.
     (The exact polynomial identity is check (F) of S4-index-structure_identities.py.)
 (2) [exact, sympy] the pair kernel of S_alpha for n = 3 (m = 2, c_1 = 2/3, c_2 = 1/3):
        V = [cosh 2(u-v) - cosh 2 sigma] + V_inf(sigma, theta),   sigma = log(cosh u / cosh v),
        V_inf(sigma, theta) = (4/3)(t + c/2)^2 + (5/3)(c^2 - 1),  t = cos theta, c = cosh sigma  >= 0,
     so V > 0 for r != s (the bracket is > 0 because |sigma| < |u - v|).  This is a by-hand proof of thm:B for n = 3.
 (3) [mpmath 30 digits] definition (eq:V) of the pair kernel of phi_k = r^k (alpha + r^2)^(m-k) against the closed form,
     and positivity on a grid (n = 3).
 (4) [float] multi-start search for solutions of E(x;H) = 0, n = 3, H in {0, 0.4, 3, 50}: every nonzero solution found is
     a regular triangle (power sums p_1 = p_2 = 0), and f_x is constant on the unit circle (nrcore.f_on_circle).
"""
import importlib.util
import os
import sys
import time

import mpmath as mp
import numpy as np
import sympy as sp
from scipy.optimize import least_squares

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..'))
import nrcore  # noqa: E402

_s = importlib.util.spec_from_file_location('s4lib', os.path.join(HERE, 'S4-index-structure_lib.py'))
L = importlib.util.module_from_spec(_s)
_s.loader.exec_module(L)

t0 = time.time()
ok_all = True
rng = np.random.default_rng(3)


def check(name, cond):
    global ok_all
    ok_all &= bool(cond)
    print(('PASS ' if cond else 'FAIL ') + name)


# (1)
worst = 0.0
for H in (0.0, 0.4, 3.0, 50.0):
    r = np.exp(np.linspace(-3, 3, 25))
    lf = nrcore.log_f_direct(3, H, r)
    worst = max(worst, np.abs(np.exp(lf[:, 1]) / (2 * r * (H + 1 + r ** 2)) - 1).max(),
                np.abs(np.exp(lf[:, 2]) / r ** 2 - 1).max())
check('(1) nrcore: f_1 = 2r(H+1+r^2), f_2 = r^2 for n = 3 (max rel. dev. %.1e)' % worst, worst < 1e-12)

# (2) exact
c, t, sig = sp.symbols('c t sigma', real=True)
Vinf = sp.cosh(2 * sig) + 2 * sp.Rational(2, 3) * sp.cosh(sig) * sp.cos(sp.Symbol('theta')) + 2 * sp.Rational(1, 3) * sp.cos(2 * sp.Symbol('theta'))
Vinf_ct = (2 * c ** 2 - 1) + sp.Rational(4, 3) * c * t + sp.Rational(2, 3) * (2 * t ** 2 - 1)
check('(2) V_inf = (4/3)(t + c/2)^2 + (5/3)(c^2 - 1)  [exact]',
      sp.expand(Vinf_ct - (sp.Rational(4, 3) * (t + c / 2) ** 2 + sp.Rational(5, 3) * (c ** 2 - 1))) == 0)
th = sp.Symbol('theta')
check('(2) substitution c = cosh sigma, t = cos theta reproduces eq:Vinf for m = 2  [exact]',
      sp.simplify(sp.expand_trig(Vinf - Vinf_ct.subs({c: sp.cosh(sig), t: sp.cos(th)}))) == 0)

# (3) definition vs closed form, positivity on a grid
mp.mp.dps = 30
m = 2
ck = {1: mp.mpf(2) / 3, 2: mp.mpf(1) / 3}


def phi(k, r, alpha):
    return r ** k * (alpha + r * r) ** (m - k)


def K(r, R, th_, alpha):
    return 1 + 2 * sum(ck[k] * phi(k, r, alpha) / phi(k, R, alpha) * mp.cos(k * th_) for k in (1, 2))


def Vdef(r, s_, th_, alpha):
    return (phi(m, s_, alpha) ** 2 * K(r, s_, th_, alpha) + phi(m, r, alpha) ** 2 * K(s_, r, th_, alpha)) / (2 * phi(m, r, alpha) * phi(m, s_, alpha))


maxdev = mp.mpf(0)
minV = None
for alpha in (mp.mpf(1) / 10, mp.mpf(1), mp.mpf(7)):
    for u in [mp.mpf(i) / 2 for i in range(-6, 7)]:
        for v in [mp.mpf(i) / 2 + mp.mpf(1) / 7 for i in range(-6, 7)]:
            r = mp.sqrt(alpha) * mp.exp(u)
            s_ = mp.sqrt(alpha) * mp.exp(v)
            sg = mp.log(mp.cosh(u) / mp.cosh(v))
            for q in range(0, 49):
                th_ = 2 * mp.pi * q / 48
                V1 = Vdef(r, s_, th_, alpha)
                cc = mp.cosh(sg)
                tt = mp.cos(th_)
                V2 = (mp.cosh(2 * (u - v)) - mp.cosh(2 * sg)) + mp.mpf(4) / 3 * (tt + cc / 2) ** 2 + mp.mpf(5) / 3 * (cc ** 2 - 1)
                maxdev = max(maxdev, abs(V1 - V2) / (1 + abs(V1)))
                rel = V1 / (mp.cosh(2 * (u - v)) - 1)
                if minV is None or rel < minV:
                    minV = rel
check('(3) eq:V for S_alpha, n = 3, equals the closed form (max rel. dev. %s)' % mp.nstr(maxdev, 3), maxdev < mp.mpf(10) ** (-25))
check('(3) V > 0 on the grid of pairs r != s (min V/(cosh 2(u-v) - 1) = %s)' % mp.nstr(minV, 5), minV > 0)

# (4) solution search
n = 3
for H in (0.0, 0.4, 3.0, 50.0):
    par = L.params_E(H)
    found = 0
    worst_defect = 0.0
    worst_const = 0.0
    for trial in range(200):
        x0 = (rng.normal(size=n) + 1j * rng.normal(size=n)) * np.exp(rng.uniform(-1.5, 1.5))

        def F(u):
            x = u[0::2] + 1j * u[1::2]
            return np.array(L.realvec(L.sysval(list(x), par)), float)

        r = least_squares(F, np.array(L.realvec(list(x0)), float), xtol=1e-15, ftol=1e-15, gtol=1e-15)
        x = r.x[0::2] + 1j * r.x[1::2]
        nx = np.linalg.norm(x)
        if nx < 1e-3:
            continue
        scale = np.array([2 * np.sum(np.abs(x) * (H + 1 + np.abs(x) ** 2)), np.sum(np.abs(x) ** 2)])
        res = np.abs(np.array(L.sysval(list(x), par))) / scale
        if res.max() < 1e-12:
            found += 1
            a = x / nx
            worst_defect = max(worst_defect, L.poly_defect(a))
            worst_const = max(worst_const, np.abs(nrcore.f_on_circle(x, H) - 1).max())
    check('(4) H=%g: %d nonzero solutions found from 200 starts; all are regular triangles (max power-sum defect %.1e), '
          'f_x constant on the circle to %.1e' % (H, found, worst_defect, worst_const),
          found > 20 and worst_defect < 1e-6 and worst_const < 1e-9)

print('ALL PASS' if ok_all else 'SOME FAILED', '(%.1f s)' % (time.time() - t0))
sys.exit(0 if ok_all else 1)
