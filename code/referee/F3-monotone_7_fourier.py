#!/usr/bin/env python3
"""
Referee F3-monotone, script 7: NUMERICAL checks of the second half of the remark
"A second proof of Theorem 7.1" (Section 7 of paper/main.tex): the function G(nu),
its density, and the Fourier side.

  F1  L(nu) = (p^2-nu) G(nu),  G(nu) = int_0^oo rho(s)/(s+nu) ds,
      rho(s) = 4^p sqrt(s)/(pi (s+p^2)) * int_{y2}^{y1} dy/|psi(y;i sqrt s)|^2,
      by a double quadrature (y: Gauss-Legendre, s: as in script 6), 20 digits;
      includes nu = 0 (integrability of rho(s)/s) and nu > p^2
  F2  consequences of "G(k^2), k in Z, are the Fourier coefficients of a nonnegative
      function": Toeplitz matrices (G(|i-j|^2)) of order 60 are positive definite and
      the Fejer means of sum_k G(k^2) e^{ik theta} are positive; here G(k^2) is
      computed directly as L(k^2)/(p^2-k^2) (also for k > p), without quadrature
  F3  direct check of the normalisation: Fourier coefficients (1/2pi) int g e^{-ik theta}
      of g(theta) = int rho_y(s) pi cosh(sqrt(s)(pi-theta))/(sqrt(s) sinh(pi sqrt s)) ds
      computed by quadrature in theta (pointwise in y)
  F4  S_{2i}(theta) = sum c_k (p^2-k^2)^{2i} e^{ik theta} >= 0 for p >= m (40 digits, grid)
  F5  the expansion  sum c_k (cosh L_k - 1) e^{ik theta} = sum_i S_{2i}*g*...*g/(2i)!
      through its Fourier coefficients, with G(k^2) taken from the quadrature of F1;
      and the meaning of "normalized convolution" on trigonometric polynomials
"""
import os
import sys
import time
import importlib.util

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("f3lib", os.path.join(HERE, "F3-monotone_lib.py"))
lib = importlib.util.module_from_spec(spec)
spec.loader.exec_module(lib)

import numpy as np
from mpmath import mp, mpf, mpc, sqrt, pi, sinh, cosh, exp, log, cos, factorial, inf
from mpmath.calculus.quadrature import GaussLegendre

mp.dps = 20
T0 = time.time()
ok_all = True


def report(name, ok, extra=""):
    global ok_all
    ok_all = ok_all and bool(ok)
    print(f"[{'ok' if ok else 'FAIL'}] {name} {extra}   ({time.time() - T0:.1f}s)", flush=True)


_gl = GaussLegendre(mp)
BREAKS = [mpf(0), mpf('0.1'), mpf('0.5'), mpf(1), mpf(2), mpf(4), mpf(8), mpf(16), mpf(32), mpf(64), mpf(128), mpf(256)]
TAU_NODES = []
for a_, b_ in zip(BREAKS[:-1], BREAKS[1:]):
    TAU_NODES += [(x, w) for x, w in _gl.get_nodes(a_, b_, 4, mp.prec)]            # 24 nodes per panel
TMAX = BREAKS[-1]
TAU_NODES += [(TMAX / x, w * TMAX / (x * x)) for x, w in _gl.get_nodes(mpf(0), mpf(1), 4, mp.prec)]


def Dt(p, tau, y):
    ps, _ = lib.psi2(p, mpc(0, tau), y)
    return 4 ** p / (ps.real ** 2 + ps.imag ** 2)


def L_direct(p, nu, y1, y2):
    k = sqrt(nu)
    return (p - k) * (y1 - y2) + log(lib.sums(p, k, exp(-2 * y1))[0] / lib.sums(p, k, exp(-2 * y2))[0])


class Density:
    """E(tau) = int_{y2}^{y1} (Dt_y(tau) - 1) dy on the tau-nodes; then
       G(nu) = (y1-y2)/(p+sqrt(nu)) + (2/pi) int tau^2 E(tau)/((tau^2+p^2)(tau^2+nu)) dtau"""

    def __init__(self, p, y1, y2, ny_degree=3):
        self.p, self.y1, self.y2 = p, y1, y2
        ynodes = _gl.get_nodes(y2, y1, ny_degree, mp.prec)       # 12 nodes
        self.E = []
        for t, _ in TAU_NODES:
            self.E.append(sum(wy * (Dt(p, t, yy) - 1) for yy, wy in ynodes))

    def G(self, nu):
        p = self.p
        I = sum(w * e * t * t / ((t * t + p * p) * (t * t + nu)) for (t, w), e in zip(TAU_NODES, self.E))
        return (self.y1 - self.y2) / (p + sqrt(nu)) + 2 / pi * I


# ------------------------------------------------------------------ F1
CASES = [(mpf('2.5'), mpf('1.3'), mpf('0.5')), (mpf(3), mpf('1.1'), mpf('0.6')), (mpf('4.7'), mpf('1.6'), mpf('0.8'))]
dens = {}
worst = mpf(0)
ncase = 0
for (p, y1, y2) in CASES:
    d = Density(p, y1, y2)
    dens[(p, y1, y2)] = d
    for nu in [mpf(0), mpf('0.3'), mpf(1), mpf(4), mpf(9), p * p + 2, mpf(60)]:
        Ld = L_direct(p, nu, y1, y2)
        Lq = (p * p - nu) * d.G(nu)
        worst = max(worst, abs(Ld - Lq) / (abs(Ld) + mpf(10) ** (-3)))
        ncase += 1
report(f"F1 L(nu) = (p^2-nu) int_0^oo rho(s)/(s+nu) ds: {ncase} cases (p=2.5, 3, 4.7; nu=0, ..., nu>p^2), double quadrature: "
       f"max rel. diff {mp.nstr(worst, 3)}", worst < mpf(10) ** (-13))
print(f"     G(0) = int rho(s)/s ds is finite: {', '.join(mp.nstr(dens[c].G(mpf(0)), 12) for c in CASES)}  "
      f"(= L(0)/p^2 = {', '.join(mp.nstr(L_direct(c[0], mpf(0), c[1], c[2]) / c[0] ** 2, 12) for c in CASES)})")

# ------------------------------------------------------------------ F2
mp.dps = 40


def G_direct(p, k, y1, y2):
    """G(k^2) = L(k^2)/(p^2-k^2); for k = p the limit -L'(p^2)"""
    if k == p:
        return -(lib.logu_taylor(p, p * p, y1, 1)[1] - lib.logu_taylor(p, p * p, y2, 1)[1])
    return L_direct(p, mpf(k) ** 2, y1, y2) / (p * p - k * k)


def Gy_direct(p, k, y):
    """pointwise version: b(y;k^2)/(p^2-k^2)"""
    if k == p:
        return -lib.b_taylor(p, p * p, y, 1)[1]
    return lib.b_val(p, mpf(k), y) / (p * p - k * k)


K = 60
results = []
for label, fun in [("G(k^2), p=2.5, (y1,y2)=(1.3,0.5)", lambda k: G_direct(mpf('2.5'), k, mpf('1.3'), mpf('0.5'))),
                   ("G(k^2), p=3,   (y1,y2)=(1.1,0.6)", lambda k: G_direct(mpf(3), k, mpf('1.1'), mpf('0.6'))),
                   ("G(k^2), p=7.3, (y1,y2)=(3,0.05)", lambda k: G_direct(mpf('7.3'), k, mpf(3), mpf('0.05'))),
                   ("b(y;k^2)/(p^2-k^2), p=4, y=0.3", lambda k: Gy_direct(mpf(4), k, mpf('0.3'))),
                   ("b(y;k^2)/(p^2-k^2), p=1.5, y=2", lambda k: Gy_direct(mpf('1.5'), k, mpf(2)))]:
    t = [fun(k) for k in range(0, K)]
    allpos = all(v > 0 for v in t)
    tf = np.array([float(v) for v in t])
    T = np.array([[tf[abs(i - j)] for j in range(K)] for i in range(K)])
    lam = np.linalg.eigvalsh(T)
    # Fejer mean of order K on a grid
    th = np.linspace(0, np.pi, 2001)
    ks = np.arange(1, K)
    fe = tf[0] + 2 * ((1 - ks / K) * tf[1:]) @ np.cos(np.outer(ks, th))
    results.append((label, allpos, lam.min(), fe.min()))
    report(f"F2 {label}: all 60 coefficients > 0: {allpos}; Toeplitz(60) min eigenvalue {lam.min():.4e}; "
           f"min of Fejer mean {fe.min():.4e}", allpos and lam.min() > 0 and fe.min() > 0)
mp.dps = 20

# ------------------------------------------------------------------ F3
# pointwise in y:  g_y(theta) = g0(theta) + g1(theta),
#   g0: part of the density with Dt = 1, Fourier coefficients 1/(p+|k|) (elementary integral)
#   g1(theta) = 2 int_0^oo (Dt-1) tau cosh(tau(pi-theta))/((tau^2+p^2) sinh(pi tau)) dtau   (bounded)
p, y = mpf('2.5'), mpf('0.9')
E = [Dt(p, t, y) - 1 for t, _ in TAU_NODES]


def kern(t, th):
    """cosh(t(pi-th))/sinh(pi t), stable for large t"""
    return (exp(-t * th) + exp(-t * (2 * pi - th))) / (1 - exp(-2 * pi * t))


def g1(th):
    return 2 * sum(w * e * t * kern(t, th) / (t * t + p * p) for (t, w), e in zip(TAU_NODES, E))


th_nodes = []
for a_, b_ in [(mpf(0), mpf('0.02')), (mpf('0.02'), mpf('0.2')), (mpf('0.2'), mpf(1)), (mpf(1), pi)]:
    th_nodes += [(x, w) for x, w in _gl.get_nodes(a_, b_, 4, mp.prec)]
g1vals = [g1(x) for x, _ in th_nodes]
worst = mpf(0)
for k in range(0, 6):
    coef1 = sum(w * v * cos(k * x) for (x, w), v in zip(th_nodes, g1vals)) / pi       # (1/2pi) int_0^{2pi} = (1/pi) int_0^pi
    total = 1 / (p + k) + coef1
    ref = lib.b_val(p, mpf(k), y) / (p * p - k * k)
    worst = max(worst, abs(total - ref) / ref)
# elementary integral for the g0-part: (2/pi) int_0^oo tau^2/((tau^2+p^2)(tau^2+k^2)) dtau = 1/(p+k)
el = mp.quad(lambda t: 2 / pi * t * t / ((t * t + p * p) * (t * t + 9)), [0, 1, 10, inf])
report(f"F3 (1/2pi) int_0^2pi g_y(theta) e^(-ik theta) dtheta = b(y;k^2)/(p^2-k^2), k=0..5, p=2.5, y=0.9, g_y computed from "
       f"its definition by quadrature in theta: max rel. diff {mp.nstr(worst, 3)}", worst < mpf(10) ** (-7) and abs(el - 1 / (p + 3)) < mpf(10) ** (-15))

# ------------------------------------------------------------------ F4
mp.dps = 40
minS = None
ncase = 0
for n in [2, 3, 4, 5, 6, 8, 11, 14]:
    m = n - 1
    for p in [mpf(m), m + mpf('0.01'), m + mpf('0.5'), m + mpf(3), 2 * m + mpf('1.3')]:
        for i in range(1, 7):
            co = [(1 - mpf(k) / n) * (p * p - k * k) ** (2 * i) for k in range(0, m + 1)]
            s0 = co[0] + 2 * sum(co[1:])
            for it in range(0, 401):
                th = pi * it / 400
                val = (co[0] + 2 * sum(co[k] * cos(k * th) for k in range(1, m + 1))) / s0
                ncase += 1
                if minS is None or val < minS[0]:
                    minS = (val, n, p, i, it)
report(f"F4 S_2i(theta)/S_2i(0) >= 0 for n in {{2,...,14}}, p in {{m, m+.01, m+.5, m+3, 2m+1.3}}, i=1..6, 401 angles: "
       f"min = {mp.nstr(minS[0], 5)} (n={minS[1]}, p={mp.nstr(minS[2], 5)}, i={minS[3]}, theta=pi*{minS[4]}/400)",
       minS[0] > -mpf(10) ** (-30))
mp.dps = 20

# ------------------------------------------------------------------ F5
worst = mpf(0)
for (p, y1, y2), n in zip(CASES, [3, 4, 5]):
    m = n - 1
    d = dens[(p, y1, y2)]
    Gq = [d.G(mpf(k * k)) for k in range(0, m + 1)]                 # from the quadrature
    Lk = [L_direct(p, mpf(k * k), y1, y2) for k in range(0, m + 1)]  # direct
    for it in range(0, 13):
        th = pi * it / 12
        lhs = sum((2 if k else 1) * (1 - mpf(k) / n) * (cosh(Lk[k]) - 1) * cos(k * th) for k in range(0, m + 1))
        rhs = mpf(0)
        for i in range(1, 40):
            # Fourier coefficients of S_2i * g * ... * g (2i factors, normalized convolution): c_k (p^2-k^2)^(2i) G(k^2)^(2i)
            term = sum((2 if k else 1) * (1 - mpf(k) / n) * ((p * p - k * k) * Gq[k]) ** (2 * i) * cos(k * th)
                       for k in range(0, m + 1)) / factorial(2 * i)
            rhs += term
        worst = max(worst, abs(lhs - rhs) / abs(lhs))
report(f"F5 sum c_k (cosh L_k - 1) e^(ik theta) = sum_i (S_2i * g^(*2i))/(2i)!  (coefficients c_k (p^2-k^2)^(2i) G(k^2)^(2i), "
       f"G from the quadrature), 3 cases, 13 angles: max rel. diff {mp.nstr(worst, 3)}", worst < mpf(10) ** (-12))

# "normalized convolution": (f*g)(theta) = (1/2pi) int f(theta-phi) g(phi) dphi has coefficients fhat(k) ghat(k).
# Exact on trigonometric polynomials with the M-point rectangle rule (M > 2*degree).
rng = np.random.default_rng(1)
deg = 6
M = 64
grid = 2 * np.pi * np.arange(M) / M
fh = rng.normal(size=deg + 1)
gh = rng.normal(size=deg + 1)
poly = lambda c, x: c[0] + 2 * sum(c[k] * np.cos(k * x) for k in range(1, deg + 1))
fvals = poly(fh, grid)
gvals = poly(gh, grid)
conv = np.array([np.mean(poly(fh, grid[i] - grid) * gvals) for i in range(M)])     # (1/2pi) int = mean over the grid
conv2 = np.array([np.mean(conv[(i - np.arange(M)) % M] * gvals) for i in range(M)])
err1 = np.max(np.abs(conv - poly(fh * gh, grid)))
err2 = np.max(np.abs(conv2 - poly(fh * gh * gh, grid)))
report(f"F5 normalized convolution multiplies Fourier coefficients (random even trigonometric polynomials): errors {err1:.2e}, {err2:.2e}",
       err1 < 1e-12 and err2 < 1e-12)

print("\nALL TESTS PASSED" if ok_all else "\nSOME TEST FAILED")
sys.exit(0 if ok_all else 1)
