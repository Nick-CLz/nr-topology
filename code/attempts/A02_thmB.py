"""A02_thmB.py -- checks for Theorem B (system S_alpha) and for the H -> infinity limit.

 (a) [sympy, exact]  the scaling identity G_k((1+H) tau) = (1+H)^(m-k) gamma_k(tau, 1/(1+H)), gamma_k(tau, 0) = C(m,k)(1+tau)^(m-k)
                     for n = 3..8 (identifies the limit system for x = sqrt(1+H) y as S_1);  the Lagrange identity as a
                     polynomial identity; Lemma C as a polynomial identity in cos(th) for N <= 9 (symbolic d_k).
 (b) [mpmath 50 d]   S_alpha pair term from its definition  vs  cosh(m(u-v)) + 2 sum c_k cosh((m-k) sigma) cos k th.
 (c) [mpmath 50 d]   convexity: all second differences D_j of (cosh(m tau), c_1 cosh((m-1) sigma), .., c_m, 0, ..) are >= 0;
                     Lemma C resummation; V >= D_1 = [cosh(m tau) - cosh(m sigma)] + D~_1(sigma) > 0.
 (d) [mpmath 50 d]   V_H(kappa e^u, kappa e^v, th) -> S_1 pair term as H -> infinity (kappa = sqrt(1+H)).
 (e) [float]         numerical solutions of S_1 for n = 3..7 from random starts (gauge x_1 = rho > 0): all are regular polygons.
"""
import random
import sys
import numpy as np
import mpmath as mp
import sympy as sp

mp.mp.dps = 50
mpf = mp.mpf
rnd = random.Random(2)

# ---------------------------------------------------------------- (a)
print("== (a) exact symbolic checks (sympy) ==")
Hs, tau, th = sp.symbols('H tau theta', positive=True)
ok = True
for n in range(3, 9):
    m = n - 1
    for k in range(1, m + 1):
        G = sum(sp.factorial(m) / (sp.factorial(b + k) * sp.factorial(b) * sp.factorial(m - 2 * b - k))
                * ((1 + Hs) * tau) ** b * (Hs + 1 + (1 + Hs) * tau) ** (m - 2 * b - k) for b in range((m - k) // 2 + 1))
        s = 1 / (1 + Hs)
        gam = sum(sp.factorial(m) / (sp.factorial(b + k) * sp.factorial(b) * sp.factorial(m - 2 * b - k))
                  * s ** b * tau ** b * (1 + tau) ** (m - 2 * b - k) for b in range((m - k) // 2 + 1))
        ok &= sp.simplify(G - (1 + Hs) ** (m - k) * gam) == 0
        gam0 = sp.factorial(m) / (sp.factorial(k) * sp.factorial(m - k)) * (1 + tau) ** (m - k)   # b = 0 term only at s = 0
        ok &= sp.expand(gam.subs(Hs, sp.oo) if False else sum(
            sp.factorial(m) / (sp.factorial(b + k) * sp.factorial(b) * sp.factorial(m - 2 * b - k))
            * (0 if b > 0 else 1) * tau ** b * (1 + tau) ** (m - 2 * b - k) for b in range((m - k) // 2 + 1)) - gam0) == 0
print("   G_k((1+H) tau) = (1+H)^(m-k) gamma_k(tau, 1/(1+H)) and gamma_k(tau,0) = C(m,k)(1+tau)^(m-k), n = 3..8, all k:", ok)
a, b, p, q, Hh = sp.symbols('a b p q H')
lag = sp.expand((Hh * a ** 2 + p ** 2) * (Hh * b ** 2 + q ** 2) - (Hh * a * b + p * q) ** 2 - Hh * (p * b - a * q) ** 2)
print("   Lagrange identity (H a^2+p^2)(H b^2+q^2) - (H a b + p q)^2 - H (p b - a q)^2 expands to:", lag)
# Lemma C as an identity of trigonometric polynomials (N <= 9), with symbolic d_0..d_{N-1}
okC = True
x = sp.symbols('x')        # x = e^{i th}
for N in range(1, 10):
    d = list(sp.symbols('d0:%d' % N)) + [0, 0, 0]
    lhs = d[0] + sum(d[k] * (x ** k + x ** (-k)) for k in range(1, N))
    rhs = 0
    for j in range(1, N + 1):
        Dj = d[j - 1] - 2 * d[j] + d[j + 1]
        Sj = sum((j - abs(k)) * x ** k for k in range(-(j - 1), j))        # (sin(j th/2)/sin(th/2))^2
        rhs += Dj * Sj
    okC &= sp.expand(lhs - rhs) == 0
okS = all(sp.expand(sum(x ** k for k in range(j)) * sum(x ** (-k) for k in range(j)) - sum((j - abs(k)) * x ** k for k in range(-(j - 1), j))) == 0
          for j in range(1, 10))
print("   Lemma C: d_0 + 2 sum d_k cos k th = sum_j D_j S_{j-1}(th) as Laurent polynomials in x = e^{i th}, N = 1..9:", okC)
print("   S_{j-1} = |1 + x + .. + x^{j-1}|^2 = sum_{|k|<j} (j-|k|) x^k, j = 1..9:", okS)

# ---------------------------------------------------------------- (b), (c)
def ck(n, k):
    return 1 - mpf(k) / n


def pair_def_alpha(n, alpha, r, s, t):
    m = n - 1
    fr = [r ** k * (alpha + r * r) ** (m - k) for k in range(m + 1)]
    fs = [s ** k * (alpha + s * s) ** (m - k) for k in range(m + 1)]
    Krs = 1 + 2 * sum(ck(n, k) * fr[k] / fs[k] * mp.cos(k * t) for k in range(1, n))
    Ksr = 1 + 2 * sum(ck(n, k) * fs[k] / fr[k] * mp.cos(k * t) for k in range(1, n))
    return (s ** (2 * m) * Krs + r ** (2 * m) * Ksr) / (2 * (r * s) ** m)


def pair_formula(n, u, v, t):
    m = n - 1
    sig = mp.log(mp.cosh(u) / mp.cosh(v))
    return mp.cosh(m * (u - v)) + 2 * sum(ck(n, k) * mp.cosh((m - k) * sig) * mp.cos(k * t) for k in range(1, n))


print("== (b) S_alpha pair term: definition vs formula (mpmath, 50 digits) ==")
w = mpf(0)
for trial in range(200):
    n = rnd.choice([2, 3, 4, 5, 8, 13, 21, 34])
    alpha = mpf(10) ** mpf(rnd.uniform(-4, 4))
    u, v = mpf(rnd.uniform(-4, 4)), mpf(rnd.uniform(-4, 4))
    r, s = mp.sqrt(alpha) * mp.exp(u), mp.sqrt(alpha) * mp.exp(v)
    t = mpf(rnd.uniform(0, 6.283185307179586))
    A, B = pair_def_alpha(n, alpha, r, s, t), pair_formula(n, u, v, t)
    w = max(w, abs(A - B) / mp.cosh((n - 1) * (u - v)))
print("   200 random (n <= 34, alpha in 10^[-4,4], u, v, th): max |def - formula|/cosh(m(u-v)) =", mp.nstr(w, 5))

print("== (c) convexity of the raised sequence, Lemma C resummation, lower bound (mpmath, 50 digits) ==")
UV = [(mpf(a_), mpf(b_)) for a_ in ('-3', '-1', '-0.3', '0', '0.2', '0.7', '1.5', '3') for b_ in ('-2', '-0.5', '0', '0.1', '0.7', '2.5')]
UV += [(mpf(a_), mpf(a_) + mpf(e_)) for a_ in ('-2', '0', '0.4', '3') for e_ in ('1e-6', '1e-3', '0.05')]
UV = [(u, v) for (u, v) in UV if u != v]
for n in (2, 3, 4, 5, 8, 19, 60, 200, 607):
    m = n - 1
    allconv = True
    minD = mp.inf
    wres = mpf(0)
    minmargin = mp.inf
    minD1rel = mp.inf
    nth = 0
    pairs = UV if n <= 60 else UV[::4]
    for (u, v) in pairs:
        tauv = u - v
        sig = mp.log(mp.cosh(u) / mp.cosh(v))
        assert abs(sig) < abs(tauv)
        d = [mp.cosh(m * tauv)] + [ck(n, k) * mp.cosh((m - k) * sig) for k in range(1, n)] + [mpf(0)] * 3
        D = [d[j - 1] - 2 * d[j] + d[j + 1] for j in range(1, n + 1)]
        scale = d[0]
        if min(D) < -mpf(10) ** (-44) * scale:
            allconv = False
        minD = min(minD, min(D) / scale)
        # D_1 = [cosh(m tau) - cosh(m sigma)] + D~_1(sigma);  for n = 2 the formula still holds because c_2 = 0
        D1pred = (mp.cosh(m * tauv) - mp.cosh(m * sig)) + (mp.cosh(m * sig) - 2 * ck(n, 1) * mp.cosh((m - 1) * sig) + ck(n, 2) * mp.cosh((m - 2) * sig))
        assert abs(D[0] - D1pred) < mpf(10) ** (-40) * scale
        assert D[0] > 0
        minD1rel = min(minD1rel, D[0] / (mp.cosh(m * tauv) - 1))
        angs = [mp.pi * j / (4 * n) for j in range(1, 8 * n, max(1, n // 6))] + [2 * mp.pi * l / n for l in range(1, n)][:12] + [mp.pi, mpf(rnd.uniform(0.01, 6.2))]
        for t in angs:
            V = d[0] + 2 * sum(d[k] * mp.cos(k * t) for k in range(1, n))
            if n <= 60:
                st2 = mp.sin(t / 2) ** 2
                R = sum(D[j - 1] * (mp.sin(j * t / 2) ** 2 / st2 if st2 > mpf(10) ** (-30) else mpf(j) ** 2) for j in range(1, n + 1))
                wres = max(wres, abs(V - R) / scale)
            minmargin = min(minmargin, (V - D[0]) / D[0])
            nth += 1
    print(f"   n={n:<4d} pairs={len(pairs):<3d} angles/pair~{nth // len(pairs):<4d} all D_j >= 0: {allconv};  min D_j/d_0 = {mp.nstr(minD, 3)};"
          f"  Lemma C resid = {mp.nstr(wres, 3) if n <= 60 else 'skipped'};  min (V - D_1)/D_1 = {mp.nstr(minmargin, 4)};  min D_1/(cosh(m tau)-1) = {mp.nstr(minD1rel, 4)}")
    sys.stdout.flush()

# ---------------------------------------------------------------- (d)
print("== (d) V_H(kappa e^u, kappa e^v, th) -> S_1 pair term as H -> infinity (mpmath) ==")


def f_conv(m, H, r):
    A = H + 1 + r * r
    poly = [mpf(1)]
    for _ in range(m):
        new = [mpf(0)] * (len(poly) + 2)
        for i, c in enumerate(poly):
            new[i] += c * r
            new[i + 1] += c * A
            new[i + 2] += c * r
        poly = new
    return [poly[m + k] for k in range(m + 1)]


def V_def(n, fr, fs, r, s, t):
    m = n - 1
    Krs = 1 + 2 * sum(ck(n, k) * fr[k] / fs[k] * mp.cos(k * t) for k in range(1, n))
    Ksr = 1 + 2 * sum(ck(n, k) * fs[k] / fr[k] * mp.cos(k * t) for k in range(1, n))
    return (s ** (2 * m) * Krs + r ** (2 * m) * Ksr) / (2 * (r * s) ** m)


for n in (7, 19):
    m = n - 1
    row = []
    for e in (2, 4, 6, 8, 10):
        H = mpf(10) ** e
        kap = mp.sqrt(H + 1)
        worst = mpf(0)
        for (u, v, t) in ((mpf('0.3'), mpf('-0.9'), mpf('2.1')), (mpf('1.2'), mpf('1.0'), mp.pi), (mpf('-2'), mpf('0'), 2 * mp.pi / n), (mpf('0.5'), mpf('0.45'), 2 * mp.pi * 3 / n)):
            r, s = kap * mp.exp(u), kap * mp.exp(v)
            VH = V_def(n, f_conv(m, H, r), f_conv(m, H, s), r, s, t)
            worst = max(worst, abs(VH - pair_formula(n, u, v, t)) / mp.cosh(m * (u - v)))
        row.append(f"H=1e{e}: {mp.nstr(worst, 3)}")
    print(f"   n={n}: max |V_H - V^(S_1)|/cosh(m(u-v)) over 4 test points:  " + ";  ".join(row))

# ---------------------------------------------------------------- (e)
print("== (e) numerical solutions of S_1 (float64 least squares; NUMERICAL EVIDENCE only) ==")
from scipy.optimize import least_squares

rng = np.random.default_rng(7)


def resid(vars_, n, rho):
    m = n - 1
    x = np.concatenate(([rho + 0j], vars_[:m] + 1j * vars_[m:]))
    t = np.abs(x) ** 2
    out = []
    for k in range(1, n):
        wgt = (1 + t) ** (m - k)
        num = (x ** k * wgt).sum()
        den = (np.abs(x) ** k * wgt).sum()
        out += [num.real / den, num.imag / den]
    return np.array(out)


for n in (3, 4, 5, 6, 7):
    m = n - 1
    conv = poly = other = 0
    worstspread = 0.0
    examples = []
    for trial in range(60 if n <= 5 else 40):
        rho = 10 ** rng.uniform(-0.7, 0.7)
        z0 = rho * np.exp(rng.normal(0, 0.6, m)) * np.exp(1j * rng.uniform(0, 2 * np.pi, m))
        sol = least_squares(resid, np.concatenate((z0.real, z0.imag)), args=(n, rho), xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=4000)
        if np.abs(sol.fun).max() < 1e-11:
            conv += 1
            x = np.concatenate(([rho + 0j], sol.x[:m] + 1j * sol.x[m:]))
            spread = np.ptp(np.abs(x)) / rho
            xn = x ** n
            isp = spread < 1e-7 and np.abs(xn - xn.mean()).max() / np.abs(xn.mean()) < 1e-6 and np.abs(x[:, None] - x[None, :])[~np.eye(n, dtype=bool)].min() > 1e-3 * rho
            poly += isp
            other += (not isp)
            worstspread = max(worstspread, spread)
            if not isp:
                examples.append(x)
    print(f"   n={n}: starts={60 if n <= 5 else 40}, converged (max scaled residual < 1e-11)={conv}, regular polygons={poly}, others={other}, max radius spread among converged={worstspread:.1e}")
    for ex in examples[:2]:
        print("      non-polygon candidate:", np.round(ex, 6))
