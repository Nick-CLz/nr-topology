#!/usr/bin/env python3
"""
F6-sceptic, part c.  NUMERICAL end-to-end checks of Theorem kernel and of the kernel
V of Theorem fourier (paper/main.tex), i.e. of the junction
      Prop monotone  +  Theorem cosine  ==>  (core)  ==>  V > 0.

  C1  Newton coefficients a_j of phi = cosh L - 1 at the nodes (m-i)^2 are >= 0, and the cosine
      sum equals (1/n) sum_j j!^2 a_j Q_j   (real p >= m; 150 digits for n<=9, 320 digits for n<=45)
  C2  (core) on a theta-grid, including y_2 = 0 and y_1 = y_2 = 0 limits
  C3  V(r,s,theta) > 0 for admissible r != s, H in {0, 2, 50, -0.4, -0.97}, p in {m, m+0.5}
      and V >= cosh(p l) - cosh(L_0) + F_n

Run:  python3 F6-sceptic_c_kernel.py
"""
import sys
import random
from math import comb
import mpmath as mp

random.seed(66)
FAIL = []


def check(name, ok, info=""):
    print(("PASS  " if ok else "FAIL  ") + name + ("   " + info if info else ""))
    if not ok:
        FAIL.append(name)


def h_all(y, p, m):
    """h_0..h_m at y >= 0 for real p >= m (finite sums when p is an integer)."""
    out = []
    if p == int(p):
        P = int(p)
        E = mp.e ** y
        for k in range(m + 1):
            out.append(mp.fsum(comb(P, l) * comb(P, l + k) * E ** (P - k - 2 * l) for l in range(0, P - k + 1)))
        return out
    if y == 0:
        for k in range(m + 1):
            out.append(mp.gamma(2 * p + 1) * mp.rgamma(p + k + 1) * mp.rgamma(p - k + 1))
        return out
    z = mp.e ** (-2 * y)
    for k in range(m + 1):
        out.append((-1) ** k * mp.rf(-p, k) / mp.factorial(k) * mp.e ** ((p - k) * y) * mp.hyp2f1(-p, k - p, k + 1, z))
    return out


def newton_a(phi_at_k, m):
    """a_j = (-1)^j phi[nu_0..nu_j], nodes nu_i=(m-i)^2, phi_at_k[k] = phi(k^2)."""
    nodes = [mp.mpf((m - i) ** 2) for i in range(m + 1)]
    dd = [phi_at_k[m - i] for i in range(m + 1)]
    a = [dd[0]]
    for j in range(1, m + 1):
        dd = [(dd[i + 1] - dd[i]) / (nodes[i + j] - nodes[i]) for i in range(m + 1 - j)]
        a.append((-1) ** j * dd[0])
    return a


def Q(j, n, th):
    m = n - 1
    return mp.fsum((1 if k == 0 else 2) * (n - k) * comb(m - k, j) * comb(m + k, j) * mp.cos(k * th)
                   for k in range(0, m - j + 1))


def run_kernel(n, p, y1, y2, ntheta=64):
    m = n - 1
    h1 = h_all(y1, p, m)
    h2 = h_all(y2, p, m)
    L = [mp.log(h1[k] / h2[k]) for k in range(m + 1)]
    phi = [mp.cosh(L[k]) - 1 for k in range(m + 1)]
    a = newton_a(phi, m)
    scale = max(phi) if max(phi) > 0 else mp.mpf(1)
    # contributions of the terms j>=1 at theta=0 (a_0 = phi(m^2) is 0 when p=m, so it is tested separately)
    amin = min(a[j] * mp.factorial(j) ** 2 * Q(j, n, 0) / n for j in range(1, m + 1)) / scale
    assert a[0] >= 0
    smin = mp.inf
    dev = 0
    for i in range(ntheta + 1):
        th = mp.pi * i / ntheta
        S = mp.fsum((1 if k == 0 else 2) * mp.mpf(n - k) / n * phi[k] * mp.cos(k * th) for k in range(m + 1))
        if i % 16 == 0:
            D = mp.fsum(mp.factorial(j) ** 2 * a[j] * Q(j, n, th) for j in range(m + 1)) / n
            dev = max(dev, abs(S - D) / scale)
        smin = min(smin, S / scale)
    return amin, smin, dev, L


# ---------------------------------------------------------------- C1/C2 small n, real p
mp.mp.dps = 150
worst_a = mp.inf
worst_s = mp.inf
worst_dev = 0
cases = 0
okL = True
for n in range(2, 10):
    m = n - 1
    for p in (mp.mpf(m), mp.mpf(m) + mp.mpf('0.37'), 2 * mp.mpf(m) + mp.mpf('1.5')):
        pairs = [(mp.mpf('0.9'), mp.mpf(0)), (mp.mpf('1e-3'), mp.mpf(0)), (mp.mpf('0.31'), mp.mpf('0.3')),
                 (mp.mpf(6), mp.mpf('0.02'))]
        for _ in range(3):
            y2 = mp.mpf(random.uniform(0.0, 2.5))
            y1 = y2 + mp.mpf(10) ** random.uniform(-2, 0.7)
            pairs.append((y1, y2))
        for (y1, y2) in pairs:
            amin, smin, dev, L = run_kernel(n, p, y1, y2)
            worst_a = min(worst_a, amin)
            worst_s = min(worst_s, smin)
            worst_dev = max(worst_dev, dev)
            okL &= all(L[k] >= -mp.mpf(10) ** -40 for k in range(m + 1)) and all(L[k] >= L[k + 1] - mp.mpf(10) ** -40 for k in range(m))
            cases += 1
check("C1a Newton coefficients: a_0 >= 0 and a_j > 0 for j>=1 (2<=n<=9, p in {m, m+0.37, 2m+1.5}, 7 pairs (y1,y2) each, 150 digits)",
      worst_a > 0, "%d cases, smallest scaled a_j-term (j>=1) %s" % (cases, mp.nstr(worst_a, 3)))
check("C1b cosine sum = (1/n) sum j!^2 a_j Q_j", worst_dev < mp.mpf(10) ** -100, "max rel. deviation %s" % mp.nstr(worst_dev, 3))
check("C2a (core): min over theta-grid of sum c_k (cosh L_k - 1) e^{ik theta} >= 0", worst_s > -mp.mpf(10) ** -30,
      "smallest scaled value %s" % mp.nstr(worst_s, 3))
check("C2b L_0 >= L_1 >= ... >= L_m >= 0 for y1 > y2 (consequence of Prop monotone)", okL)

# y1 = y2 = 0 is trivial (all L_k = 0); y2 = 0 was included above through h_k(0).

# ---------------------------------------------------------------- C1 large n, 320 digits
mp.mp.dps = 320
worst_a = mp.inf
worst_s = mp.inf
cases = 0
for (n, p) in [(16, 15), (30, 29), (45, 44), (24, mp.mpf(23) + mp.mpf(1) / 3)]:
    p = mp.mpf(p)
    for (y1, y2) in [(mp.mpf('0.8'), mp.mpf('0.1')), (mp.mpf('0.05'), mp.mpf(0)), (mp.mpf(3), mp.mpf('2.9'))]:
        if n == 24 and y2 == 0:
            y2 = mp.mpf('0.001')
        amin, smin, dev, L = run_kernel(n, p, y1, y2, ntheta=32)
        worst_a = min(worst_a, amin)
        worst_s = min(worst_s, smin)
        cases += 1
check("C1c Newton coefficients a_0 >= 0, a_j > 0 (j>=1) for n=16,30,45 (p=m) and n=24 (p=23+1/3), 320 digits",
      worst_a > 0, "%d cases, smallest scaled a_j-term (j>=1) %s" % (cases, mp.nstr(worst_a, 3)))
check("C2c (core) on a theta-grid for the same cases", worst_s > -mp.mpf(10) ** -100,
      "smallest scaled value %s" % mp.nstr(worst_s, 3))

# ---------------------------------------------------------------- C3: the kernel V of Theorem fourier
mp.mp.dps = 30


def Yof(r, H):
    c0 = H + (1 - r) ** 2
    if c0 < 0:
        c0 = mp.mpf(0)
    return mp.acosh(1 + c0 / (2 * r))


def admissible_sample(H):
    if H >= 0:
        return mp.mpf(10) ** random.uniform(-1.5, 1.5)
    h = mp.sqrt(-H)
    u = random.random()
    if u < 0.15:
        return 1 - h
    if u < 0.3:
        return 1 + h
    if u < 0.65:
        return (1 - h) * mp.mpf(10) ** random.uniform(-1.5, 0)
    return (1 + h) * mp.mpf(10) ** random.uniform(0, 1.5)


worstV = mp.inf
worstCore = mp.inf
worstZero = mp.inf
cases = 0
for n in range(2, 8):
    m = n - 1
    for p in (mp.mpf(m), mp.mpf(m) + mp.mpf('0.5')):
        for H in (mp.mpf(0), mp.mpf(2), mp.mpf(50), mp.mpf('-0.4'), mp.mpf('-0.97')):
            for trial in range(8):
                r = admissible_sample(H)
                s = admissible_sample(H)
                if trial == 0 and H < 0:
                    h = mp.sqrt(-H)
                    r, s = 1 + h, 1 - h           # Y(r)=Y(s)=0, r != s
                if r == s:
                    continue
                if trial == 1:
                    s = r * (1 + mp.mpf('1e-4')) if H >= 0 else s
                hr = h_all(Yof(r, H), p, m)
                hs = h_all(Yof(s, H), p, m)
                L = [mp.log(hr[k] / hs[k]) for k in range(m + 1)]
                ell = abs(mp.log(r / s))
                zero = mp.cosh(p * ell) - mp.cosh(L[0])
                worstZero = min(worstZero, zero / (mp.cosh(p * ell) - 1))
                for i in range(0, 49):
                    th = mp.pi * i / 48
                    V = mp.cosh(p * ell) + mp.fsum(2 * mp.mpf(n - k) / n * mp.cosh(L[k]) * mp.cos(k * th) for k in range(1, m + 1))
                    Fn = 1 + mp.fsum(2 * mp.mpf(n - k) / n * mp.cos(k * th) for k in range(1, m + 1))
                    worstV = min(worstV, V / mp.cosh(p * ell))
                    worstCore = min(worstCore, (V - (zero + Fn)) / mp.cosh(p * ell))
                cases += 1
check("C3a V(r,s,theta) > 0 (2<=n<=7, p in {m,m+0.5}, H in {0,2,50,-0.4,-0.97}, admissible r != s, 49 theta)",
      worstV > 0, "%d pairs; min V/cosh(p l) = %s" % (cases, mp.nstr(worstV, 3)))
check("C3b V >= cosh(p l) - cosh(L_0) + F_n  (this is (core))", worstCore > -mp.mpf(10) ** -20,
      "min scaled difference %s" % mp.nstr(worstCore, 3))
check("C3c zero mode: cosh(p l) > cosh(L_0) strictly (Lemma f0)", worstZero > 0,
      "min (cosh(pl)-cosh L_0)/(cosh(pl)-1) = %s" % mp.nstr(worstZero, 3))

print()
if FAIL:
    print("FAILED:", FAIL)
    sys.exit(1)
print("all numerical checks of part c passed")
