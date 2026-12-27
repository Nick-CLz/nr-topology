"""R01-monotone_5_wronskian.py -- NUMERICAL checks (18-40 digits) of the analytic steps of Section 6.

 a. (eq:psiinf) and its y- and kappa-derivatives: the O(e^{-2y}) terms, uniformly in kappa.
 b. residuals of the two differential equations of Lemma lem:ode for the summed series.
 c. W = psi d_nu psi' - psi' d_nu psi  equals  -int_y^infty psi^2  (sign!), and W -> 0.
 d. (eq:Qnu): d_nu chi = int_y^infty (psi(v)/psi(y))^2 dv; and the next two steps of the induction:
      d_nu^2 chi = int e^G d_nu G,   d_nu^3 chi = int e^G [(d_nu G)^2 + d_nu^2 G],
    with d_nu G < 0 < d_nu^2 G for v > y  (differentiation under the integral sign).
 e. nu -> 0: chi(y;nu) - chi(y;0) ~ c sqrt(nu), c > 0: continuity but no differentiability at nu = 0.
 f. positivity of u (hence of psi) on a grid, kappa >= 0 real, p >= 1 real.
 g. u(.;k) = k!/(p(p-1)...(p-k+1)) h_k for non-integer p: quadrature of (eq:hk); h_k(0) (Gamma formula).
"""
import importlib.util
import os
import time
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("r01lib", os.path.join(HERE, "R01-monotone_lib.py"))
lib = importlib.util.module_from_spec(spec)
spec.loader.exec_module(lib)

t0 = time.time()
ok_all = True


def report(name, ok, extra=""):
    global ok_all
    ok_all = ok_all and bool(ok)
    print(("PASS  " if ok else "FAIL  ") + name + ("   " + extra if extra else ""))


mp.mp.dps = 40
psi = lambda p, kap, y: lib.psi_mp(p, kap, y)

# ---------------- a ----------------
worst = 0
worst_d = 0
for p in [1, 1.5, 2.75, 6, 17.3]:
    for kap in [0, 0.01, 0.5, 1, 3.3, 10, 50]:
        for y in [4, 8, 16]:
            pm, km, ym = mp.mpf(p), mp.mpf(kap), mp.mpf(y)
            base = 2 ** pm * mp.exp(-km * ym)
            r0 = (psi(pm, km, ym) / base - 1) * mp.exp(2 * ym)                 # -> p(p+1)/(kappa+1)
            lim = pm * (pm + 1) / (km + 1)
            worst = max(worst, abs(r0 - lim) / lim * mp.exp(2 * ym))            # next order: O(e^{-2y})
            # derivatives: psi' = base*(-kappa + O(e^-2y)),  d_kappa psi = base*(-y + O(y e^-2y))
            dpsi = mp.diff(lambda t: psi(pm, km, t), ym)
            dk = mp.diff(lambda t: psi(pm, t, ym), km)
            r1 = (dpsi / base + km) * mp.exp(2 * ym)
            r2 = (dk / base + ym) * mp.exp(2 * ym) / ym
            worst_d = max(worst_d, abs(r1) / (pm * (pm + 1)), abs(r2) / (pm * (pm + 1)))
report("a  psi = 2^p e^{-kappa y}(1 + p(p+1)/(kappa+1) e^{-2y} + O(e^{-4y})), kappa in [0,50]",
       worst < 10 * 18 ** 4, "max |next-order coefficient| = %s" % mp.nstr(worst, 4))
report("a' psi' and d_kappa psi: remainders O(e^{-2y}), O(y e^{-2y}), bounded by const*p(p+1)",
       worst_d < 5, "max normalised remainder = %s" % mp.nstr(worst_d, 4))

# ---------------- b ----------------
worst = 0
for (p, kap, y) in [(1, 0, 0.7), (1.5, 0.3, 0.2), (2.5, 2.5, 1.1), (3.7, 5.2, 0.6), (8, 2, 2.3), (12.4, 0, 0.9)]:
    pm, km, ym = mp.mpf(p), mp.mpf(kap), mp.mpf(y)
    u = lambda t: lib.u_mp(pm, km, t)
    res1 = mp.diff(u, ym, 2) - 2 * pm * mp.coth(ym) * mp.diff(u, ym) + (pm ** 2 - km ** 2) * u(ym)
    ps = lambda t: psi(pm, km, t)
    res2 = mp.diff(ps, ym, 2) - (km ** 2 + pm * (pm + 1) / mp.sinh(ym) ** 2) * ps(ym)
    worst = max(worst, abs(res1 / u(ym)), abs(res2 / ps(ym)))
report("b  residuals of the equations (i), (ii) of Lemma lem:ode", worst < mp.mpf(10) ** -22, "max rel. residual %s" % mp.nstr(worst, 3))

# ---------------- c, d ----------------
DPS_CD = 18
mp.mp.dps = DPS_CD
worst_c = 0
worst_d1 = 0
worst_d2 = 0
worst_d3 = 0
signs_ok = True
for (p, nu0, y) in [(1.5, 0.8, 0.4), (2, 3.0, 1.0), (3.3, 1.2, 0.7), (5, 9.0, 0.3), (7.5, 30.0, 1.5)]:
    pm, n0, ym = mp.mpf(p), mp.mpf(nu0), mp.mpf(y)
    P = lambda v, nu: psi(pm, mp.sqrt(nu), v)
    dnuP = lambda v: mp.diff(lambda nu: P(v, nu), n0)
    dyP = lambda v, nu: mp.diff(lambda t: P(t, nu), v)
    W = P(ym, n0) * mp.diff(lambda nu: dyP(ym, nu), n0) - dyP(ym, n0) * dnuP(ym)
    kap0 = mp.sqrt(n0)
    cut = ym + 25 / kap0                       # psi^2 ~ e^{-2 kappa v}: relative tail < e^-50 ~ 2e-22
    I = mp.quad(lambda v: P(v, n0) ** 2, mp.linspace(ym, cut, 9))
    worst_c = max(worst_c, abs(W + I) / I)
    signs_ok = signs_ok and W < 0
    # jets (independent code) for the nu-derivatives of chi = p coth y - b
    tj, _ = lib.b_taylor_fixed(p, y, nu0, 4, 60)
    mp.mp.dps = DPS_CD
    d1chi, d2chi, d3chi = -tj[1], -2 * tj[2], -6 * tj[3]
    Py = P(ym, n0)
    I1 = I / Py ** 2
    worst_d1 = max(worst_d1, abs(I1 - d1chi) / d1chi)
    # G(v;nu) = 2 log psi(v) - 2 log psi(y)
    Gf = lambda v, nu: 2 * mp.log(P(v, nu) / P(ym, nu))
    dG = lambda v: mp.diff(lambda nu: Gf(v, nu), n0)
    d2G = lambda v: mp.diff(lambda nu: Gf(v, nu), n0, 2)
    for v in [ym + mp.mpf(1) / 100, ym + mp.mpf(1) / 2, ym + 3]:
        signs_ok = signs_ok and dG(v) < 0 and d2G(v) > 0
    I2 = mp.quad(lambda v: mp.exp(Gf(v, n0)) * dG(v), mp.linspace(ym, cut, 9))
    I3 = mp.quad(lambda v: mp.exp(Gf(v, n0)) * (dG(v) ** 2 + d2G(v)), mp.linspace(ym, cut, 9))
    worst_d2 = max(worst_d2, abs(I2 - d2chi) / abs(d2chi))
    worst_d3 = max(worst_d3, abs(I3 - d3chi) / abs(d3chi))
    signs_ok = signs_ok and d1chi > 0 and d2chi < 0 and d3chi > 0
report("c  W(y) = -int_y^infty psi^2 dv  (W<0)", worst_c < mp.mpf(10) ** -12, "max rel. dev. %s" % mp.nstr(worst_c, 3))
report("d1 d_nu chi = int_y^infty (psi(v)/psi(y))^2 dv   (eq:Qnu) vs jets", worst_d1 < mp.mpf(10) ** -12, "max rel. dev. %s" % mp.nstr(worst_d1, 3))
report("d2 d_nu^2 chi = int e^G d_nu G dv  vs jets", worst_d2 < mp.mpf(10) ** -10, "max rel. dev. %s" % mp.nstr(worst_d2, 3))
report("d3 d_nu^3 chi = int e^G [(d_nu G)^2 + d_nu^2 G] dv  vs jets", worst_d3 < mp.mpf(10) ** -10, "max rel. dev. %s" % mp.nstr(worst_d3, 3))
report("d4 signs: W<0, d_nu G<0<d_nu^2 G (v>y), d_nu chi>0>d_nu^2 chi, d_nu^3 chi>0", signs_ok)

# ---------------- e ----------------
mp.mp.dps = 40
ok_e = True
info = []
for (p, y) in [(1, 0.5), (2.5, 1.0), (4, 0.2), (7.3, 2.0)]:
    pm, ym = mp.mpf(p), mp.mpf(y)
    X = lambda k: lib.chi_mp(pm, k, ym)
    chi0 = X(mp.mpf(0))
    c = mp.diff(X, mp.mpf(0))                    # d chi / d kappa at kappa = 0
    d = mp.diff(X, mp.mpf(0), 2) / 2
    c_closed = 4 ** pm / lib.psi_mp(pm, mp.mpf(0), ym) ** 2      # = lim 2 kappa int_y^infty (psi(v)/psi(y))^2 dv
    ok_e = ok_e and c > 0 and abs(c / c_closed - 1) < mp.mpf(10) ** -20
    for nu in [mp.mpf(10) ** -6, mp.mpf(10) ** -10, mp.mpf(10) ** -14]:
        kap = mp.sqrt(nu)
        rem = X(kap) - chi0 - c * kap - d * nu       # must be O(nu^{3/2})
        ok_e = ok_e and abs(rem) < 50 * (1 + abs(d)) * nu * kap
    if p == 1:                                   # chi = kappa + ((1-t^2)/t)/(1+t kappa): c = t^2
        ok_e = ok_e and abs(c - mp.tanh(ym) ** 2) < mp.mpf(10) ** -25
    info.append("p=%s,y=%s: c=%s" % (p, y, mp.nstr(c, 6)))
report("e  chi(y;nu) = chi(y;0) + c sqrt(nu) + O(nu), c = 4^p/psi(y;0)^2 > 0: continuous, not differentiable at nu=0",
       ok_e, "; ".join(info))

# ---------------- f ----------------
mp.mp.dps = 25
mn = None
cnt = 0
for p in [1, 1.2, 1.5, 2, 2.5, 3.1, 4, 5.5, 8, 11.7, 16, 24.5]:
    for kap in [0, 0.05, 0.5, 1, 1.7, 2.5, 4, 6.3, 9, 15, 30, 60]:
        for y in [0.01, 0.03, 0.1, 0.3, 0.7, 1.3, 2.5, 5, 12]:
            if y < 0.02 and p > 3:
                continue          # (slow series; small y with larger p is covered in script 3 and exactly in script 2)
            pm, km, ym = mp.mpf(p), mp.mpf(kap), mp.mpf(y)
            w = mp.exp(-2 * ym)
            F, _ = lib.FE_mp(pm, km, w)
            # F(0) = 1 and F(1) = Gamma(kappa+1)Gamma(2p+1)/(Gamma(kappa+p+1)Gamma(p+1)) > 0 are the end values
            F1 = mp.gamma(km + 1) * mp.gamma(2 * pm + 1) / (mp.gamma(km + pm + 1) * mp.gamma(pm + 1))
            q = F / min(mp.mpf(1), F1)
            cnt += 1
            if mn is None or q < mn:
                mn = q
report("f  u>0: F = 2F1(-p,kappa-p;kappa+1;e^{-2y}) > 0 on %d grid points (p in [1,24.5], kappa in [0,60])" % cnt, mn > 0,
       "min F/min(F(w=0),F(w=1)) = %s" % mp.nstr(mn, 8))

# ---------------- g ----------------
mp.mp.dps = 30
worst = 0
for (p, k, y) in [(1.5, 0, 0.3), (1.5, 1, 0.3), (2.7, 2, 1.0), (3.5, 3, 0.05), (4.2, 1, 2.0), (4.2, 4, 0.5), (6.5, 6, 0.8), (2.5, 2, 0)]:
    pm, ym = mp.mpf(p), mp.mpf(y)
    integrand = lambda s: (2 * mp.cosh(ym) - 2 * mp.cos(s)) ** pm * mp.cos(k * s)
    val = (-1) ** k * mp.quad(integrand, mp.linspace(0, 2 * mp.pi, 17)) / (2 * mp.pi)
    ser = lib.h_series(pm, k, ym)
    worst = max(worst, abs(val - ser) / abs(ser))
report("g  h_k by quadrature of (eq:hk) = prefactor * u(.;k) (and the Gamma formula at y=0), non-integer p",
       worst < mp.mpf(10) ** -12, "max rel. dev. %s" % mp.nstr(worst, 3))

print("time %.1fs" % (time.time() - t0))
print("RESULT:", "PASS" if ok_all else "FAIL")
