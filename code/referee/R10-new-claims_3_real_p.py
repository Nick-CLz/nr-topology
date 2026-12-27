#!/usr/bin/env python3
"""R10-new-claims, part 3: real exponents p >= n-1 (Theorems thm:kernel, thm:fourier, thm:main),
including shifts -1 < H < 0 with admissible radii.  NUMERICAL (mpmath, 40 digits unless stated).

  (1) Lemma lem:hk: series (eq:hkseries) against quadrature of (eq:hk); the value h_k(0);
  (2) Lemma lem:ode (i), (ii) by numerical differentiation; u > 0;
  (3) Proposition prop:monotone (i): signs of d^j b / d nu^j, j = 1..4, non-integer p;
  (4) Theorem thm:kernel: sum_k c_k (cosh L_k - 1) e^{ik theta} >= 0, real p >= m, y_1, y_2 >= 0;
  (5) the Newton coefficients a_j of cosh L - 1 are positive (300 digits), non-integer p, n <= 14;
  (6) Lemma lem:f0 for H >= 0 and for -1 < H < 0 (two components of the admissible set);
  (7) Theorem thm:fourier: V(r,s,theta) >= cosh(p log(r/s)) - cosh(L_0) + F_n(theta) > 0 for admissible r != s;
  (8) non-existence for p > n-1: the n-th Fourier coefficient at a regular n-gon is not zero.
"""
import sys
import time
import random

import numpy as np
import mpmath as mp

t0 = time.time()
ok_all = True
mp.mp.dps = 40
random.seed(20261227)


def report(name, ok, extra=""):
    global ok_all
    ok_all = ok_all and bool(ok)
    print(f"[{'PASS' if ok else 'FAIL'}] {name} {extra}")


def u(y, kappa, p):
    return mp.e ** ((p - kappa) * y) * mp.hyp2f1(-p, kappa - p, kappa + 1, mp.e ** (-2 * y))


def h(k, y, p):
    """h_k(y) of (eq:hk) through the series (eq:hkseries); y = 0 through the Gamma formula."""
    if y == 0:
        return mp.gamma(2 * p + 1) * mp.rgamma(p + k + 1) * mp.rgamma(p - k + 1)
    return mp.binomial(p, k) * u(y, k, p)


def h_quad(k, y, p):
    f = lambda psi: (2 * mp.cosh(y) - 2 * mp.cos(psi)) ** p * mp.cos(k * psi)
    return (-1) ** k * mp.quad(f, mp.linspace(0, mp.pi, 9)) / mp.pi


# ---------------------------------------------------------------- (1)
worst = 0
for p in [mp.mpf('2.01'), mp.mpf('2.5'), mp.mpf('3.3'), mp.mpf('5.5'), mp.mpf(4)]:
    for y in [mp.mpf(0), mp.mpf('0.05'), mp.mpf('0.7'), mp.mpf(3)]:
        scale = h(0, y, p)                      # h_0 >= |h_k|; for integer p and k > p both sides are 0
        for k in range(0, 8):
            a, b = h(k, y, p), h_quad(k, y, p)
            worst = max(worst, abs(a - b) / scale)
report("(1) series (eq:hkseries) and h_k(0) = Gamma(2p+1)/(Gamma(p+k+1)Gamma(p-k+1)) against quadrature, k <= 7",
       worst < mp.mpf(10) ** (-25), f"(max |difference|/h_0 = {mp.nstr(worst, 3)})")

# ---------------------------------------------------------------- (2)
worst = 0
pos = True
for trial in range(40):
    p = mp.mpf(random.uniform(1.0, 9.0))
    kap = mp.mpf(random.uniform(0.0, 12.0))
    y = mp.mpf(random.uniform(0.05, 4.0))
    uu = lambda t: u(t, kap, p)
    val = mp.diff(uu, y, 2) - 2 * p * mp.coth(y) * mp.diff(uu, y) + (p * p - kap * kap) * uu(y)
    worst = max(worst, abs(val) / abs(uu(y)))
    psi = lambda t: u(t, kap, p) / mp.sinh(t) ** p
    val2 = mp.diff(psi, y, 2) - (kap * kap + p * (p + 1) / mp.sinh(y) ** 2) * psi(y)
    worst = max(worst, abs(val2) / abs(psi(y)))
    pos = pos and uu(y) > 0
report("(2) the two differential equations of Lemma lem:ode, 40 random (p, kappa, y); u > 0", worst < mp.mpf(10) ** (-15) and pos,
       f"(max relative residual {mp.nstr(worst, 3)})")

# ---------------------------------------------------------------- (3)
sign_ok = True
for trial in range(12):
    p = mp.mpf(random.choice([1.0, 1.5, 2.01, 3.7, 6.3]))
    y = mp.mpf(random.uniform(0.1, 3.0))
    nu = mp.mpf(random.uniform(0.05, 1.5 * float(p) ** 2))
    b = lambda v: mp.diff(lambda t: mp.log(u(t, mp.sqrt(v), p)), y)
    for j in range(1, 5):
        d = mp.diff(b, nu, j, h=mp.mpf('1e-6'))
        sign_ok = sign_ok and ((-1) ** j * d > 0)
    # b(y; p^2) = 0 and b > 0 for nu < p^2
    sign_ok = sign_ok and abs(b(p * p)) < mp.mpf(10) ** (-25) and b(p * p * mp.mpf('0.5')) > 0 and b(mp.mpf(0)) > 0
report("(3) (-1)^j d^j b/d nu^j > 0 (j = 1..4), b(y;p^2) = 0, b > 0 below p^2: 12 random points", sign_ok)


# ---------------------------------------------------------------- (4)
theta = np.linspace(0.0, np.pi, 1441)


def kernel_min(n, p, y1, y2):
    """min over theta of sum_{|k|<=m} c_k (cosh L_k - 1) e^{ik theta}, divided by (cosh L_0 - 1)."""
    m = n - 1
    L = [mp.log(h(k, y1, p) / h(k, y2, p)) for k in range(m + 1)]
    w0 = mp.cosh(L[0]) - 1
    if w0 == 0:
        return 0.0, L
    w = [float((mp.cosh(Lk) - 1) / w0) for Lk in L]
    S = w[0] * np.ones_like(theta)
    for k in range(1, m + 1):
        S = S + 2 * (1 - k / n) * w[k] * np.cos(k * theta)
    return float(np.min(S)), L


worst4 = np.inf
w4case = None
Lmono = True
n4 = 0
for n in range(2, 11):
    m = n - 1
    for p in [mp.mpf(m), m + mp.mpf('0.01'), m + mp.mpf('0.5'), m + mp.mpf('1.3'), 2 * m + mp.mpf('0.7')]:
        ys = [(0.0, 0.3), (0.0, 2.5), (0.01, 0.02), (0.05, 6.0), (0.5, 0.5001), (1.0, 1.7), (2.0, 9.0), (0.0, 1e-3),
              (3.0, 25.0), (1e-4, 12.0)]
        ys += [tuple(sorted((random.uniform(0, 3), random.uniform(0, 3)))) for _ in range(6)]
        for (ya, yb) in ys:
            v, L = kernel_min(n, p, mp.mpf(yb), mp.mpf(ya))
            n4 += 1
            # L_k >= 0 and decreasing in k (y1 > y2), L_m = 0 iff p = m
            Lmono = Lmono and all(L[k] > L[k + 1] - mp.mpf(10) ** (-30) for k in range(m)) and L[m] > -mp.mpf(10) ** (-30)
            if v < worst4:
                worst4, w4case = v, (n, float(p), ya, yb)
report("(4) Theorem thm:kernel, real p in {m, m+.01, m+.5, m+1.3, 2m+.7}, n = 2..10", worst4 > -1e-12 and Lmono,
       f"({n4} cases (p, y_1, y_2) x 1441 values of theta; smallest value/(cosh L_0 - 1) = {worst4:.3e} at {w4case}; "
       f"L_0 > L_1 > ... > L_m >= 0 in all cases)")

# ---------------------------------------------------------------- (5) 300 digits
mp.mp.dps = 300
a_ok = True
amin = mp.inf
ncase5 = 0
for (n, p, y1, y2) in [(4, mp.mpf('3.01'), 1, mp.mpf('0.25')), (6, mp.mpf('5.5'), mp.mpf('0.4'), 0), (8, mp.mpf('7.3'), 2, mp.mpf('0.1')),
                       (11, mp.mpf('10.01'), mp.mpf('1.5'), mp.mpf('0.5')), (14, mp.mpf('13.5'), 1, mp.mpf('0.3')),
                       (14, mp.mpf('17.25'), mp.mpf('0.2'), mp.mpf('0.1')), (12, mp.mpf(11), 3, mp.mpf('0.01'))]:
    m = n - 1
    vals = [mp.cosh(mp.log(h(k, mp.mpf(y1), p) / h(k, mp.mpf(y2), p))) - 1 for k in range(m + 1)]
    nodes = [(m - i) ** 2 for i in range(m + 1)]
    cur = [vals[m - i] for i in range(m + 1)]
    a = [cur[0]]
    for j in range(1, m + 1):
        cur = [(cur[i + 1] - cur[i]) / (nodes[i + j] - nodes[i]) for i in range(len(cur) - 1)]
        a.append((-1) ** j * cur[0])
    # relative size of the smallest coefficient compared with the scale of the terms that cancel
    rel = min(a[j] / vals[0] for j in range(1, m + 1))
    a_ok = a_ok and all(a[j] > 0 for j in range(1, m + 1)) and a[0] >= 0
    amin = min(amin, rel)
    ncase5 += 1
report("(5) Newton coefficients a_1..a_m > 0 of cosh L - 1 (300 digits), 7 cases with n <= 14, p real", a_ok,
       f"(smallest a_j/phi(0), j >= 1: {mp.nstr(amin, 5)}; the cancellation in the divided differences is far below 300 digits)")
mp.mp.dps = 40


# ---------------------------------------------------------------- (6), (7)
def Y_of(r, H):
    c = (H + 1 + r * r) / (2 * r)
    if c < 1:
        if c > 1 - mp.mpf(10) ** (-30):     # end points 1 -+ sqrt(-H): c = 1 up to rounding
            return mp.mpf(0)
        raise ValueError("not admissible")
    return mp.acosh(c)


def f(k, r, H, p):
    return r ** p * h(k, Y_of(r, H), p)


def admissible_sample(H, count):
    out = []
    hh = mp.sqrt(-H) if H < 0 else None
    while len(out) < count:
        r = mp.mpf(10) ** random.uniform(-2, 2)
        if H < 0 and abs(r - 1) < hh:
            continue
        out.append(r)
    if H < 0:
        out += [1 - hh, 1 + hh, (1 - hh) * mp.mpf('0.999'), (1 + hh) * mp.mpf('1.001')]
    elif H == 0:
        out += [mp.mpf(1), mp.mpf('0.999'), mp.mpf('1.001')]
    return out


f0_ok = True
n6 = 0
for H in [mp.mpf('-0.99'), mp.mpf('-0.5'), mp.mpf('-0.01'), mp.mpf(0), mp.mpf('0.5'), mp.mpf(4)]:
    for p in [mp.mpf(1), mp.mpf('1.5'), mp.mpf('2.01'), mp.mpf('4.3')]:
        rs = sorted(admissible_sample(H, 14))
        F0 = [f(0, r, H, p) for r in rs]
        for i in range(len(rs) - 1):
            if rs[i + 1] == rs[i]:
                continue
            f0_ok = f0_ok and F0[i + 1] > F0[i] and rs[i + 1] ** (-2 * p) * F0[i + 1] < rs[i] ** (-2 * p) * F0[i]
            n6 += 1
        # direct quadrature of f_0 at two points (independent of the series)
        for r in rs[::6]:
            q = mp.quad(lambda psi: (H + 1 + r * r - 2 * r * mp.cos(psi)) ** p, mp.linspace(0, mp.pi, 9)) / mp.pi
            f0_ok = f0_ok and abs(q - f(0, r, H, p)) < mp.mpf(10) ** (-12) * abs(q)
report("(6) Lemma lem:f0: f_0 increasing and r^(-2p) f_0 decreasing on the admissible set, H in {-.99,-.5,-.01,0,.5,4}",
       f0_ok, f"({n6} consecutive pairs, including the end points 1 -+ sqrt(-H))")

ratio_min = mp.inf
rcase = None
n7 = 0
Vpos = True
for n in range(2, 8):
    m = n - 1
    for p in [mp.mpf(m), m + mp.mpf('0.01'), m + mp.mpf('0.5'), m + mp.mpf('1.3')]:
        for H in [mp.mpf('-0.99'), mp.mpf('-0.9'), mp.mpf('-0.3'), mp.mpf(0), mp.mpf('0.5'), mp.mpf(4)]:
            rs = admissible_sample(H, 5)
            pairs = [(rs[i], rs[j]) for i in range(len(rs)) for j in range(i)]
            # special pairs: s = (1+H)/r (same Y), and both end points for H < 0
            pairs += [(rs[0], (1 + H) / rs[0])]
            random.shuffle(pairs)
            for (r, s) in pairs[:10]:
                if r == s:
                    continue
                Lk = [mp.log(h(k, Y_of(r, H), p) / h(k, Y_of(s, H), p)) for k in range(m + 1)]
                top = mp.cosh(p * mp.log(r / s))
                gap = top - mp.cosh(Lk[0])
                if gap <= 0:
                    Vpos = False
                    continue
                # V/gap - F_n/gap >= 1 ; compute (V - F_n)/gap in floats
                w = [float((mp.cosh(x) - 1) / gap) for x in Lk]
                c0 = float((top - 1) / gap)
                S = c0 * np.ones_like(theta)
                for k in range(1, m + 1):
                    S = S + 2 * (1 - k / n) * w[k] * np.cos(k * theta)
                val = float(np.min(S))          # = min (V - F_n)/gap, should be >= 1
                n7 += 1
                if val < ratio_min:
                    ratio_min, rcase = val, (n, float(p), float(H), float(r), float(s))
report("(7) Theorem thm:fourier: (V - F_n)/(cosh(p log(r/s)) - cosh L_0) >= 1 for admissible r != s; "
       "cosh(p log(r/s)) > cosh L_0", Vpos and ratio_min > 1 - 1e-9,
       f"({n7} pairs (r, s), n = 2..7, H in {{-.99,-.9,-.3,0,.5,4}}; smallest value {float(ratio_min):.12f} at {rcase})")

# ---------------------------------------------------------------- (8)
nz_ok = True
smallest = mp.inf
for n in range(2, 8):
    for p in [n - 1 + mp.mpf('0.01'), n - mp.mpf('0.5'), n + mp.mpf('0.3'), mp.mpf(n), mp.mpf(n + 2)]:
        for H in [mp.mpf(0), mp.mpf('0.5'), mp.mpf(4)]:
            for r in [mp.mpf('0.01'), mp.mpf('0.5'), mp.mpf(1), mp.mpf(2), mp.mpf(30)]:
                Yr = Y_of(r, H)
                hn = h(n, Yr, p)
                # sign predicted by the paper: (-1)^n (-p)_n / n! * u > 0  iff  sign = sign of binom(p, n)
                pred = mp.binomial(p, n)
                nz_ok = nz_ok and hn != 0 and mp.sign(hn) == mp.sign(pred)
                # relative size of the n-th coefficient against the mean value
                smallest = min(smallest, abs(hn) / h(0, Yr, p))
            # independent check by quadrature at one radius
            r = mp.mpf('0.8')
            q = h_quad(n, Y_of(r, H), p)
            nz_ok = nz_ok and abs(q - h(n, Y_of(r, H), p)) < mp.mpf(10) ** (-12) * abs(q)
report("(8) h_n(Y(r)) != 0 for p > n-1 (sign of binom(p, n)); n = 2..7, p in {n-.99, n-.5, n+.3, n, n+2}", nz_ok,
       f"(smallest |h_n|/h_0 met: {mp.nstr(smallest, 4)})")

print(f"elapsed {time.time() - t0:.1f} s")
print("ALL PASS" if ok_all else "SOME CHECK FAILED")
sys.exit(0 if ok_all else 1)
