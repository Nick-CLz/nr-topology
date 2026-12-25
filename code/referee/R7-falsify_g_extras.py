"""R7-falsify_g_extras.py -- referee R7: side checks of statements that the searches (a)-(d) rely on or that
are stated next to the theorems under attack.  Everything is computed from the definitions in the paper with
this file's own code (no use of the other R7 modules except for nothing; nrcore is not used either).

G1  lem:Vinf / thm:A:   V_inf(tau,theta) >= D_1(tau) > 0 on random samples (mpmath 40 digits), n = 2..60;
    rem:poisson:        the Poisson form eq:Vinfpoisson equals eq:Vinf (mpmath), and the circulant of the remark
                        has the eigenvalues sinh(m tau) P_rho(pi p/m) (float).
G2  thm:transfer:       eq:transfer, V_H(r,s,theta) = V_0(e^{Y_H(r)}, e^{Y_H(s)}, theta) + bracket, with V_H computed
                        from Definition def:system / eq:V and the closed form eq:fk, and V_0 from eq:hk (mpmath).
    thm:explicitH:      sign of V_H(r,s,theta) at H = n^3/2 on random (r,s,theta), r != s, computed DIRECTLY from
                        eq:V and eq:fk (not through thm:convex), n = 3..40 (mpmath 60 digits).
G3  rem:sharpconvex:    I_2(n,C) = c_1 b_1^2 - 2 c_2 b_2^2 + c_3 b_3^2 at e^{2 y_2} = C n^3 versus the claimed limit
                        6 - 1/(3C);  second difference at k=2 of c_k (m-k)^2 versus (6n-16)/n (exact);
                        second difference at k=2 of 1/(k+1) (exact; the remark prints "(1 - 2/3 + 1/4)").
G4  n = 3 and n = 4:    exact (sympy) certificates for "convexity for all y_1 > y_2 >= 0 is elementary".
"""
import os
import sys
import time
import math
from fractions import Fraction

import mpmath as mp

t0 = time.time()
import random
random.seed(424242)


def binom(a, b):
    return math.comb(a, b) if 0 <= b <= a else 0


def Vinf(n, tau, theta):
    m = n - 1
    return mp.cosh(m * tau) + 2 * sum((1 - mp.mpf(k) / n) * mp.cosh((m - k) * tau) * mp.cos(k * theta) for k in range(1, m + 1))


def fejer(n, theta):
    m = n - 1
    return 1 + 2 * sum((1 - mp.mpf(k) / n) * mp.cos(k * theta) for k in range(1, m + 1))


# ------------------------------------------------------------------------------------------------ G1
mp.mp.dps = 40
print("G1  lem:Vinf, thm:A kernel, rem:poisson (mpmath 40 digits)")
worst = mp.inf
worstD1 = mp.inf
cnt = 0
for n in list(range(2, 21)) + [30, 45, 60]:
    m = n - 1
    for it in range(60):
        tau = mp.mpf(10) ** mp.mpf(random.uniform(-6, 0.7)) / max(1, m) * random.choice([1, m])
        theta = mp.mpf(random.uniform(0, 2 * math.pi)) if it % 3 else 2 * mp.pi * random.randint(1, n - 1) / n
        V = Vinf(n, tau, theta)
        c1 = 1 - mp.mpf(1) / n
        c2 = 1 - mp.mpf(2) / n
        D1 = mp.cosh(m * tau) - 2 * c1 * mp.cosh((m - 1) * tau) + (c2 * mp.cosh((m - 2) * tau) if n >= 3 else 0)
        if n == 2:
            D1 = mp.cosh(tau) - 1                      # d_1 = 1/2, d_2 = 0
        worst = min(worst, (V - D1) / D1)
        worstD1 = min(worstD1, D1 / (mp.cosh(m * tau) - 1))
        cnt += 1
print(f"    {cnt} samples, n in 2..20, 30, 45, 60 (one third of the angles at Fejer zeros): min (V_inf - D_1)/D_1 = {mp.nstr(worst, 5)}"
      f" (>= 0 required);  min D_1/(cosh(m tau)-1) = {mp.nstr(worstD1, 5)} (> 0 required)")
dev = mp.mpf(0)
for n in range(2, 13):
    m = n - 1
    for it in range(20):
        tau = mp.mpf(random.uniform(0.01, 3.0))
        theta = mp.mpf(random.uniform(0, 2 * math.pi))
        rho = mp.exp(-tau)
        P = lambda ps: (1 - rho ** 2) / (1 - 2 * rho * mp.cos(ps) + rho ** 2)
        rhs = mp.sinh(m * tau) / (2 * m) * sum(P(mp.pi * p / m) * fejer(n, theta + mp.pi * p / m) for p in range(2 * m))
        lhs = Vinf(n, tau, theta)
        dev = max(dev, abs(lhs - rhs) / abs(lhs))
print(f"    eq:Vinfpoisson vs eq:Vinf, n = 2..12, 220 samples: max relative deviation {mp.nstr(dev, 3)}")
import numpy as np  # noqa: E402
devc = 0.0
minev = np.inf
for n in range(2, 13):
    m = n - 1
    for tau in (0.05, 0.3, 1.0, 2.5):
        rho = math.exp(-tau)
        J = int(45.0 / (2 * m * tau)) + 3                   # truncation of the sum over j: rho^(2 m J) < 1e-19
        A = np.array([sum(rho ** abs(k - 2 * m * j) for j in range(-J, J + 1)) for k in range(2 * m)])
        Cm = np.array([[math.sinh(m * tau) * A[(i - j) % (2 * m)] for j in range(2 * m)] for i in range(2 * m)])
        T = np.array([[math.cosh((m - abs(i - j)) * tau) for j in range(m + 1)] for i in range(m + 1)])
        devc = max(devc, np.abs(Cm[:m + 1, :m + 1] - T).max() / np.abs(T).max())
        ev = np.sort(np.linalg.eigvalsh(Cm))
        pred = np.sort([math.sinh(m * tau) * (1 - rho ** 2) / (1 - 2 * rho * math.cos(math.pi * p / m) + rho ** 2) for p in range(2 * m)])
        devc = max(devc, np.abs(ev - pred).max() / np.abs(pred).max())
        minev = min(minev, np.linalg.eigvalsh(T).min() / np.abs(T).max())
print(f"    Toeplitz = principal submatrix of the circulant and circulant spectrum = sinh(m tau) P_rho(pi p/m): max rel. deviation {devc:.2e} (float);"
      f" smallest Toeplitz eigenvalue / max entry over the samples: {minev:.2e}")

# ------------------------------------------------------------------------------------------------ G2
mp.mp.dps = 60


def fk_all(n, H, r):
    """f_k(r), k = 0..m, from the closed form eq:fk."""
    m = n - 1
    out = []
    for k in range(m + 1):
        s = mp.mpf(0)
        for b in range((m - k) // 2 + 1):
            g = mp.mpf(math.factorial(m)) / (math.factorial(b) * math.factorial(b + k) * math.factorial(m - 2 * b - k))
            s += g * r ** (2 * b + k) * (H + 1 + r * r) ** (m - 2 * b - k)
        out.append(s)
    return out


def hk_all(n, y):
    m = n - 1
    return [sum(binom(m, b) * binom(m, b + k) * mp.exp((2 * b + k - m) * y) for b in range(m - k + 1)) for k in range(m + 1)]


def V_from_def(n, phir, phis, theta):
    """eq:V with phi_k(r) = phir[k], phi_k(s) = phis[k], k = 1..m (index 0 unused)."""
    m = n - 1
    Krs = 1 + 2 * sum((1 - mp.mpf(k) / n) * phir[k] / phis[k] * mp.cos(k * theta) for k in range(1, m + 1))
    Ksr = 1 + 2 * sum((1 - mp.mpf(k) / n) * phis[k] / phir[k] * mp.cos(k * theta) for k in range(1, m + 1))
    return (phis[m] ** 2 * Krs + phir[m] ** 2 * Ksr) / (2 * phir[m] * phis[m])


print("\nG2  thm:transfer (eq:transfer) and the kernel of thm:explicitH (mpmath 60 digits)")
dev = mp.mpf(0)
brmin = mp.inf
cnt = 0
for n in (2, 3, 4, 5, 7, 10, 16):
    m = n - 1
    for it in range(40):
        H = mp.mpf(random.choice([0, 0.3, 1, 3, 10, n ** 3 / 2, 5 * n ** 3]))
        r = mp.mpf(10) ** mp.mpf(random.uniform(-2, 2))
        s = mp.mpf(10) ** mp.mpf(random.uniform(-2, 2))
        th = mp.mpf(random.uniform(0, 2 * math.pi))
        VH = V_from_def(n, fk_all(n, H, r), fk_all(n, H, s), th)
        Yr = mp.acosh((H + 1 + r * r) / (2 * r))
        Ys = mp.acosh((H + 1 + s * s) / (2 * s))
        hr, hs = hk_all(n, Yr), hk_all(n, Ys)
        # V_0(e^Yr, e^Ys, theta) from eq:VH at H = 0: cosh(m (Yr - Ys)) + 2 sum c_k cosh(L_k) cos(k theta)
        V0 = mp.cosh(m * (Yr - Ys)) + 2 * sum((1 - mp.mpf(k) / n) * mp.cosh(mp.log(hr[k] / hs[k])) * mp.cos(k * th) for k in range(1, m + 1))
        br = mp.cosh(m * mp.log(r / s)) - mp.cosh(m * (Yr - Ys))
        dev = max(dev, abs(VH - V0 - br) / (abs(VH) + mp.cosh(m * mp.log(r / s))))
        brmin = min(brmin, br / mp.cosh(m * mp.log(r / s)))
        cnt += 1
print(f"    eq:transfer, {cnt} random (n, H, r, s, theta): max relative deviation {mp.nstr(dev, 3)};  min bracket/cosh(m log(r/s)) = {mp.nstr(brmin, 3)}"
      f" (>= 0 required; it is exactly 0 for H = 0 with r, s on the same side of 1, so values of size 1e-59 are rounding)")
neg = 0
cnt = 0
vmin = (mp.inf, None)
for n in list(range(3, 21)) + [25, 30, 40]:
    m = n - 1
    for Hf in (1, 1, 1, 1.0001, 2, 10):
        H = mp.mpf(n) ** 3 / 2 * mp.mpf(Hf)
        nat = mp.sqrt(H + 1)
        for it in range(12):
            mode = it % 4
            r = nat * mp.mpf(10) ** mp.mpf(random.uniform(-2, 2) if mode < 2 else random.uniform(-0.2, 0.2))
            if mode in (0, 2):
                s = r * mp.exp(mp.mpf(random.choice([-1, 1])) * mp.mpf(10) ** mp.mpf(random.uniform(-8, -0.5)))
            elif mode == 1:
                s = nat * mp.mpf(10) ** mp.mpf(random.uniform(-2, 2))
            else:
                s = nat * nat / r * (1 + mp.mpf(10) ** mp.mpf(random.uniform(-8, -1)))      # nearly the mirror radius (Y_H(r) ~ Y_H(s))
            for th in ([2 * mp.pi * random.randint(1, n - 1) / n, mp.pi, mp.mpf(random.uniform(0, 2 * math.pi))]):
                V = V_from_def(n, fk_all(n, H, r), fk_all(n, H, s), th)
                norm = mp.cosh(m * mp.log(r / s)) - 1 + fejer(n, th)
                cnt += 1
                if V <= 0:
                    neg += 1
                if V / norm < vmin[0]:
                    vmin = (V / norm, (n, float(Hf), mp.nstr(r / nat, 5), mp.nstr(s / r - 1, 3), mp.nstr(th, 5)))
print(f"    V_H at H = (n^3/2)*{{1, 1.0001, 2, 10}}, n = 3..20, 25, 30, 40: {cnt} evaluations, non-positive values: {neg};"
      f" min V_H/[cosh(m log(r/s)) - 1 + F_n(theta)] = {mp.nstr(vmin[0], 4)} at (n, H/(n^3/2), r/sqrt(H+1), s/r-1, theta) = {vmin[1]}")

# ------------------------------------------------------------------------------------------------ G3
print("\nG3  rem:sharpconvex: I_2 = c_1 b_1^2 - 2 c_2 b_2^2 + c_3 b_3^2 at e^{2 y_2} = C n^3 (b_k = h_k'/h_k), claimed limit 6 - 1/(3C)")
mp.mp.dps = 40


def bk_low(n, X, kmax=3):
    """b_k = h_k'(y)/h_k(y) at e^{2y} = X for k = 0..kmax, through p_k: h_k = e^{-(m-k)y} p_k(X), so
    b_k = -(m-k) + 2 X p_k'(X)/p_k(X).  p_k evaluated by the term ratio (all terms positive)."""
    m = n - 1
    out = []
    for k in range(kmax + 1):
        term = mp.mpf(binom(m, k))       # b = 0: C(m,0) C(m,k)
        s0 = term
        s1 = mp.mpf(0)
        for b in range(1, m - k + 1):
            term = term * (m - b + 1) / b * (m - k - b + 1) / (b + k) * X
            s0 += term
            s1 += b * term
        out.append(-(m - k) + 2 * s1 / s0)
    return out


ex_ok = True
for n in range(4, 60):
    m = n - 1
    f = lambda k: Fraction((n - k) * (n - 1 - k) ** 2, n)
    ex_ok &= (f(1) - 2 * f(2) + f(3) == Fraction(6 * n - 16, n))
print(f"    second difference at k=2 of c_k (m-k)^2 equals (6n-16)/n exactly for n = 4..59: {ex_ok}")
sd = Fraction(1, 2) - 2 * Fraction(1, 3) + Fraction(1, 4)
print(f"    second difference at k=2 of 1/(k+1) = 1/2 - 2/3 + 1/4 = {sd}, so (4/C) * {sd} = 1/(3C);"
      f"  the expression printed in the remark, 1 - 2/3 + 1/4 = {Fraction(1) - Fraction(2, 3) + Fraction(1, 4)}, would give 7/(3C)")
print(f"    {'C':>8s} {'6-1/(3C)':>10s} " + " ".join(f"{'I_2(n=' + str(n) + ')':>14s}" for n in (30, 100, 300, 1000, 3000)) + f" {'n*(I_2-lim) at 1000, 3000':>28s}")
for Cs in ('0.02', '0.04', '0.05', '0.0555555555555555555555555555555555555556', '0.06', '0.1', '0.5', '2'):
    Cc = mp.mpf(Cs)
    lim = 6 - 1 / (3 * Cc)
    vals = []
    for n in (30, 100, 300, 1000, 3000):
        b = bk_low(n, Cc * n ** 3)
        c = [1 - mp.mpf(k) / n for k in range(4)]
        vals.append(c[1] * b[1] ** 2 - 2 * c[2] * b[2] ** 2 + c[3] * b[3] ** 2)
    print(f"    {float(Cc):8.4f} {float(lim):10.4f} " + " ".join(f"{float(v):14.5f}" for v in vals)
          + f" {float(1000 * (vals[3] - lim)):13.3f} {float(3000 * (vals[4] - lim)):13.3f}")
print("    (the last two columns stay bounded: I_2 - (6 - 1/(3C)) = O(1/n), as claimed)")


def I2(n, X):
    b = bk_low(n, X)
    c = [1 - mp.mpf(k) / n for k in range(4)]
    return c[1] * b[1] ** 2 - 2 * c[2] * b[2] ** 2 + c[3] * b[3] ** 2


print("    largest root X* of I_2(n, X) = 0 (bisection, 40 digits; the threshold of the D -> 0, j = 2 failure found in R7-falsify_d_threshold.py):")
print(f"    {'n':>6s} {'X*':>14s} {'C_n* = X*/n^3':>14s} {'e^{y*}/n^1.5':>13s}   paper (Section 'Experiments' / rem:sharpconvex)")
paper = {8: '0.107 ; C* ~ 0.011', 19: '0.194', 50: '0.221', 100: '0.228', 300: '0.233', 607: '0.2345', 1200: '0.235 ; C* ~ 0.055'}
for n in (7, 8, 9, 12, 19, 50, 100, 300, 607, 1200):
    hi = mp.mpf(2 * n ** 3)
    lo = None
    Xg = hi
    while Xg > mp.mpf('1.0001'):
        Xg = Xg / mp.mpf('1.05')
        if I2(n, Xg) < 0:
            lo = Xg
            hi = Xg * mp.mpf('1.05')
            break
    if lo is None:
        print(f"    {n:6d}   I_2 > 0 on the whole grid 1.0001 < X <= 2 n^3 (no failure of this type)")
        continue
    for _ in range(60):
        mid = mp.sqrt(lo * hi)
        if I2(n, mid) < 0:
            lo = mid
        else:
            hi = mid
    print(f"    {n:6d} {mp.nstr(hi, 8):>14s} {mp.nstr(hi / n ** 3, 6):>14s} {mp.nstr(mp.sqrt(hi / n ** 3), 6):>13s}   {paper.get(n, '')}")
print(f"    1/18 = {1 / 18:.6f}, 1/sqrt(18) = {1 / math.sqrt(18):.6f}")

# ------------------------------------------------------------------------------------------------ G4
print("\nG4  exact certificates for n = 3 and n = 4 (sympy)")
import sympy as sp  # noqa: E402
c, p, q, s, t = sp.symbols('c p q s t', positive=True)
# n = 3: D_1 >= cosh 2D - (4/3) cosh D + 1/3 = (2/3)(3c+1)(c-1), c = cosh D  (uses L_1 = log(cosh y1/cosh y2) <= D)
e3 = sp.expand((2 * c ** 2 - 1) - sp.Rational(4, 3) * c + sp.Rational(1, 3) - sp.Rational(2, 3) * (3 * c + 1) * (c - 1))
print(f"    n=3: cosh 2D - (4/3) cosh D + 1/3 - (2/3)(3c+1)(c-1) = {e3}   [D_1 > 0; D_2 = (2/3)(cosh L_1 - 1) >= 0; D_3 = 1/3]")
# n = 4: h_1 = 3(4 cosh^2 y + 1), h_2 = 6 cosh y, h_3 = 1; with p = cosh y_1 > q = cosh y_2 >= 1:
#   e^{L_1} = (4p^2+1)/(4q^2+1), e^{L_2} = p/q;  D_2 = (3/4) cosh L_1 - cosh L_2 + 1/4 >= 0
#   <=>  12 (p+q)^2 p q >= (4p^2+1)(4q^2+1)
B = (4 * p ** 2 + 1) / (4 * q ** 2 + 1)
A = p / q
D2 = sp.Rational(3, 4) * (B + 1 / B) / 2 - (A + 1 / A) / 2 + sp.Rational(1, 4)
num = sp.factor(sp.together(D2))
print(f"    n=4: D_2 = {num}")
cert = sp.expand((12 * (p + q) ** 2 * p * q - (4 * p ** 2 + 1) * (4 * q ** 2 + 1)).subs({p: 1 + s, q: 1 + t}))
coeffs = sp.Poly(cert, s, t).coeffs()
print(f"         12 (p+q)^2 p q - (4p^2+1)(4q^2+1) at p = 1+s, q = 1+t: all coefficients positive: {all(cf > 0 for cf in coeffs)}"
      f" (constant term {sp.Poly(cert, s, t).coeff_monomial(1)})")
e4 = sp.expand((4 * c ** 3 - 3 * c) - sp.Rational(3, 2) * (2 * c ** 2 - 1) + sp.Rational(1, 2) - (c - 1) * (4 * c ** 2 + c - 2))
print(f"         D_1 >= cosh 3D - (3/2) cosh 2D + 1/2 = (c-1)(4c^2+c-2) (difference {e4}); uses L_1 <= 2D, cosh L_2 >= 1;  D_3 = (1/2)(cosh L_2 - 1) >= 0, D_4 = 1/4")
# numerical confirmation of the n = 4 closed forms against eq:hk
mp.mp.dps = 30
devn4 = mp.mpf(0)
for it in range(50):
    y2 = mp.mpf(random.uniform(0, 3))
    y1 = y2 + mp.mpf(10) ** mp.mpf(random.uniform(-4, 0.5))
    h1, h2 = hk_all(4, y1), hk_all(4, y2)
    L1 = mp.log(h1[1] / h2[1])
    L2 = mp.log(h1[2] / h2[2])
    D2n = mp.mpf(3) / 4 * mp.cosh(L1) - mp.cosh(L2) + mp.mpf(1) / 4
    pp, qq = mp.cosh(y1), mp.cosh(y2)
    Bn = (4 * pp ** 2 + 1) / (4 * qq ** 2 + 1)
    An = pp / qq
    D2c = mp.mpf(3) / 8 * (Bn + 1 / Bn) - (An + 1 / An) / 2 + mp.mpf(1) / 4
    devn4 = max(devn4, abs(D2n - D2c) / abs(D2c))
print(f"         closed form of D_2 (n=4) vs eq:hk on 50 random pairs: max relative deviation {mp.nstr(devn4, 3)}")
print(f"total time {time.time() - t0:.1f}s")
