#!/usr/bin/env python3
"""R10-new-claims, part 7: exact checks (rational arithmetic) of
  (1) the identity displayed in the third remark of Section 10 (constants C_n, eta_n), for random x whose points have
      rational radii and rational unit vectors e^{i theta} = (a+bi)^2/(a^2+b^2), some points at the origin, H rational;
      both sides computed from the definitions (E_k from the expansion of the function itself);
  (2) sign of its left-hand side (H >= 0; also H >= -1), and its vanishing at regular n-gons for n = 4;
  (3) Proposition prop:negative (i): for H < -1 the points described there satisfy E_1 = ... = E_{n-1} = 0
      (n even: exact, random Gaussian rational pairs +-x; n odd: 60 digits), and they are not regular n-gons;
  (4) the claim after Theorem thm:negshift / in Section 9 about n = 2 (every real H);
  (5) the hand proof for n = 3, 4 ("the last bracket is 2/3 for n = 3 and 2/9 for n = 4") and its failure for n = 5;
  (6) first remark of Section 10: nonnegative trigonometric polynomials of degree <= n-1 with mean 1 have value <= n at 0
      (random |P|^2, exact), equality for F_n;
  (7) second remark of Section 10: for integer 1 <= p < n-1 there are non-regular solutions (explicit exact family),
      and the solution set near a regular n-gon has dimension 2n-2p > 2 (rank of the differential, numerically);
  (8) the chain g_0 >= ... >= g_N > 0 of Proposition prop:elementary for all Q_j with 1 <= j < m <= 100 (exact);
  (9) orders of vanishing of both sides of the identity (1) near a regular n-gon;
  (10) the abstract's version of Theorem thm:cosine needs continuity at the end points.
"""
import random
import sys
import time
from fractions import Fraction as Fr
from math import comb, factorial

import mpmath as mp
import numpy as np

t0 = time.time()
random.seed(10)
ok_all = True


def report(name, ok, extra=""):
    global ok_all
    ok_all = ok_all and bool(ok)
    print(f"[{'PASS' if ok else 'FAIL'}] {name} {extra}")


# ------------------------------------------------------------------ Gaussian rationals
class Q2:
    __slots__ = ("a", "b")

    def __init__(self, a, b=0):
        self.a, self.b = Fr(a), Fr(b)

    def __add__(self, o):
        o = o if isinstance(o, Q2) else Q2(o)
        return Q2(self.a + o.a, self.b + o.b)
    __radd__ = __add__

    def __neg__(self):
        return Q2(-self.a, -self.b)

    def __sub__(self, o):
        o = o if isinstance(o, Q2) else Q2(o)
        return Q2(self.a - o.a, self.b - o.b)

    def __mul__(self, o):
        o = o if isinstance(o, Q2) else Q2(o)
        return Q2(self.a * o.a - self.b * o.b, self.a * o.b + self.b * o.a)
    __rmul__ = __mul__

    def conj(self):
        return Q2(self.a, -self.b)

    def pw(self, k):
        r = Q2(1)
        base = self if k >= 0 else self.conj()               # only used for unit vectors if k < 0
        for _ in range(abs(k)):
            r = r * base
        return r

    def iszero(self):
        return self.a == 0 and self.b == 0


def unit():
    while True:
        a, b = random.randint(-7, 7), random.randint(-7, 7)
        if a * a + b * b:
            z = Q2(Fr(a * a - b * b, a * a + b * b), Fr(2 * a * b, a * a + b * b))
            return z


def f_poly(k, r, H, m):
    """f_k(r) = sum_l gamma_{k,l} r^(2l+k) (H+1+r^2)^(m-2l-k)"""
    s = Fr(0)
    for l in range(0, (m - k) // 2 + 1):
        g = Fr(factorial(m), factorial(l) * factorial(l + k) * factorial(m - 2 * l - k))
        s += g * r ** (2 * l + k) * (H + 1 + r * r) ** (m - 2 * l - k)
    return s


def E_from_function(rs, us, H, m):
    """E_k, k = 1..m, from the definition: (-1)^k times the coefficient of z^(-k) of
    sum_j (H + (z - x_j)(1/z - conj x_j))^m, expanded as a Laurent polynomial in z (exact)."""
    tot = [Q2(0) for _ in range(2 * m + 1)]                  # index i <-> z^(i-m)
    for r, u in zip(rs, us):
        x = Q2(r) * u
        base = [-x, Q2(H + 1 + r * r), -x.conj()]            # z^-1, z^0, z^1 : -(x/z) + (H+1+|x|^2) - z conj(x)
        pol = [Q2(1)]
        for _ in range(m):
            new = [Q2(0) for _ in range(len(pol) + 2)]
            for i, c in enumerate(pol):
                for j in range(3):
                    new[i + j] = new[i + j] + c * base[j]
            pol = new
        for i in range(2 * m + 1):
            tot[i] = tot[i] + pol[i]
    return [tot[m - k] * Fr((-1) ** k) for k in range(1, m + 1)]


def V_exact(r, s, ur, us_, H, m):
    n = m + 1
    v = Fr(1, 2) * ((r / s) ** m + (s / r) ** m)
    w = ur * us_.conj()                                       # e^{i(theta_r - theta_s)}
    for k in range(1, m + 1):
        q = (f_poly(k, r, H, m) / r ** m) / (f_poly(k, s, H, m) / s ** m)
        v += 2 * (1 - Fr(k, n)) * Fr(1, 2) * (q + 1 / q) * w.pw(k).a
    return v


def sides(rs, us, H, n):
    m = n - 1
    J = [j for j in range(n) if rs[j] > 0]
    E = E_from_function(rs, us, H, m)
    left = (n - len(J)) * sum(rs[i] ** (2 * m) for i in J)
    for a in range(len(J)):
        for b in range(a):
            i, j = J[a], J[b]
            left += 2 * rs[i] ** m * rs[j] ** m * V_exact(rs[i], rs[j], us[i], us[j], H, m)
    right = Q2(0)
    for k in range(1, m + 1):
        inner = Q2(0)
        for i in J:
            inner = inner + us[i].pw(-k) * (rs[i] ** (2 * m) / f_poly(k, rs[i], H, m))
        right = right + E[k - 1] * inner * (1 - Fr(k, n))
    return left, 2 * right.a, E


# (1), (2)
ok_id, ok_sign, cnt, npos = True, True, 0, 0
for n in range(2, 8):
    for trial in range(14):
        H = random.choice([Fr(0), Fr(1, 2), Fr(4), Fr(17, 3), Fr(-1, 3), Fr(-9, 10), Fr(-1)])
        rs = [Fr(random.randint(1, 12), random.randint(1, 6)) for _ in range(n)]
        if trial % 3 == 0:
            rs[random.randrange(n)] = Fr(0)
        if trial % 4 == 1 and n > 2:
            rs[1] = rs[0]
        us = [unit() for _ in range(n)]
        if all(r == 0 for r in rs):
            rs[0] = Fr(1)
        L, R, E = sides(rs, us, H, n)
        # E_k from the definition agrees with sum_j f_k(r_j) e^{ik theta_j}
        for k in range(1, n):
            e2 = Q2(0)
            for r, u in zip(rs, us):
                if r > 0:
                    e2 = e2 + u.pw(k) * f_poly(k, r, H, n - 1)
            ok_id = ok_id and (e2 - E[k - 1]).iszero()
        ok_id = ok_id and L == R
        ok_sign = ok_sign and L >= 0
        npos += (L > 0)
        cnt += 1
report("(1) identity of the remark on the constants: both sides equal, exactly", ok_id, f"({cnt} random x, n = 2..7, H in [-1, 17/3])")
report("(2) left-hand side >= 0", ok_sign, f"(positive in {npos} of {cnt} cases)")
sq = [Q2(1), Q2(0, 1), Q2(-1), Q2(0, -1)]
L, R, E = sides([Fr(3, 2)] * 4, sq, Fr(5, 7), 4)
report("(2) left-hand side = 0 at a square", L == 0 and R == 0 and all(e.iszero() for e in E))

# (3)
ok3 = True
for n in (4, 6, 8):
    m = n - 1
    for trial in range(6):
        R = Fr(random.randint(1, 9), random.randint(1, 9))
        H = -1 - R * R
        us = []
        for _ in range(n // 2):
            u = unit()
            us += [u, -u]
        E = E_from_function([R] * n, us, H, m)
        ok3 = ok3 and all(e.iszero() for e in E)
    u = unit()                                                # all pairs equal
    E = E_from_function([R] * n, [u, -u] * (n // 2), H, m)
    ok3 = ok3 and all(e.iszero() for e in E)
report("(3) n = 4, 6, 8, H < -1: pairs +-x on |x|^2 = -1-H give E_1 = ... = E_{n-1} = 0 exactly", ok3)
mp.mp.dps = 60
ok3 = True
for n in (3, 5, 7, 9):
    m = n - 1
    for H in (mp.mpf('-1.0001'), mp.mpf('-1.5'), mp.mpf(-7)):
        R = mp.sqrt(-1 - H)
        x = [R * mp.expjpi(mp.mpf(2 * j) / n + mp.mpf('0.137')) for j in range(n)]
        x[0] = -x[0]
        worst = mp.mpf(0)
        ths = [mp.pi * 2 * t / 29 for t in range(29)]
        vals = [sum((H + abs(mp.expj(th) - z) ** 2) ** m for z in x) for th in ths]
        spread = max(vals) - min(vals)
        ok3 = ok3 and spread < mp.mpf(10) ** (-50) * (1 + abs(vals[0]))
        # not a regular n-gon: the set {x_j / x_1} is not the set of n-th roots of unity
        ok3 = ok3 and any(abs((z / x[1]) ** n - 1) > mp.mpf('0.1') for z in x)
report("(3) n = 3, 5, 7, 9, H < -1: regular n-gon of radius sqrt(-1-H) with one vertex reflected gives a constant sum", ok3)

# (4)
ok4 = True
for _ in range(20):
    H = Fr(random.randint(-60, 60), random.randint(1, 9))
    rs = [Fr(random.randint(1, 9), random.randint(1, 5)) for _ in range(2)]
    us = [unit(), unit()]
    E = E_from_function(rs, us, H, 1)
    s = Q2(rs[0]) * us[0] + Q2(rs[1]) * us[1]
    ok4 = ok4 and (E[0] - s).iszero()
report("(4) n = 2: E_1(x;H) = x_1 + x_2 for every real H", ok4)

# (5)
vals = {}
for n in (3, 4, 5):
    m = n - 1
    vals[n] = 1 - 2 * sum((1 - Fr(k, n)) * Fr((m - k) ** 2, m * m) for k in range(1, m))
report("(5) 1 - 2 sum c_k (m-k)^2/m^2 = 2/3, 2/9 for n = 3, 4 (and negative for n = 5)",
       vals[3] == Fr(2, 3) and vals[4] == Fr(2, 9) and vals[5] < 0, str({k: str(v) for k, v in vals.items()}))

# (6)
ok6 = True
for n in range(2, 9):
    for _ in range(30):
        c = [Q2(Fr(random.randint(-9, 9)), Fr(random.randint(-9, 9))) for _ in range(n)]
        s2 = sum((z * z.conj()).a for z in c)
        if s2 == 0:
            continue
        tot = Q2(0)
        for z in c:
            tot = tot + z
        v0 = (tot * tot.conj()).a / s2                         # value at 0 of |P|^2 / mean
        alleq = all((z - c[0]).iszero() for z in c)
        ok6 = ok6 and v0 <= n and ((v0 == n) == alleq)
report("(6) |P|^2 with deg P <= n-1: value at 0 <= n * mean, equality only for constant coefficients (F_n)", ok6)

# (7)
ok7 = True
for n in range(4, 8):
    for p in range(1, n - 1):
        # q = p+1 <= n-1 points: a regular (p+1)-gon and n-p-1 points at the origin; checked with 60 digits
        q = p + 1
        x = [mp.mpf('0.8') * mp.expjpi(mp.mpf(2 * j) / q) for j in range(q)] + [mp.mpc(0)] * (n - q)
        for H in (mp.mpf(0), mp.mpf('0.5')):
            v = [sum((H + abs(mp.expj(th) - z) ** 2) ** p for z in x) for th in [mp.mpf(t) / 3 for t in range(20)]]
            ok7 = ok7 and max(v) - min(v) < mp.mpf(10) ** (-50)
rank_ok = True
for n in range(3, 9):
    for p in range(1, n - 1):
        # real rank of (E_1, ..., E_p) for exponent p at a regular n-gon (radius 1.3, H = 0.5)
        def Ep(z, p=p, H=0.5):
            out = []
            for k in range(1, p + 1):
                s = 0
                for w in z:
                    t = abs(w) ** 2
                    s += w ** k * sum(factorial(p) / (factorial(l) * factorial(l + k) * factorial(p - 2 * l - k)) * t ** l
                                      * (H + 1 + t) ** (p - 2 * l - k) for l in range(0, (p - k) // 2 + 1))
                out += [s.real, s.imag]
            return np.array(out)
        z0 = 1.3 * np.exp(2j * np.pi * np.arange(n) / n)
        J = np.zeros((2 * p, 2 * n))
        for i in range(2 * n):
            e = np.zeros(n, complex)
            e[i % n] = 1e-6 * (1 if i < n else 1j)
            J[:, i] = (Ep(z0 + e) - Ep(z0 - e)) / 2e-6
        sv = np.linalg.svd(J, compute_uv=False)
        rank_ok = rank_ok and sv[-1] > 1e-4 * sv[0]
report("(7) integer 1 <= p < n-1: regular (p+1)-gon plus n-p-1 points at the origin gives a constant sum", ok7)
report("(7) the differential of (E_1..E_p) at a regular n-gon has full rank 2p, so the solution set has dimension 2n-2p > 2 there",
       rank_ok, "(3 <= n <= 8)")

# (8) Proposition prop:elementary for the polynomials Q_j themselves: with q_k = (n-k) binom(m-k,j) binom(m+k,j) and rho = j/((m-j)(m+1)),
#     (m-j)(m+1) g_k = (m-j)(m+1)(q_k - q_{k+1}) - j (k q_k + (k+1) q_{k+1}) is an integer; exact chain g_0 >= ... >= g_{m-j} > 0
ok8, npairs = True, 0
for m in range(2, 101):
    n = m + 1
    for j in range(1, m):
        N = m - j
        q = [(n - k) * comb(m - k, j) * comb(m + k, j) for k in range(N + 1)] + [0]
        g = [N * n * (q[k] - q[k + 1]) - j * (k * q[k] + (k + 1) * q[k + 1]) for k in range(N + 1)]
        ok8 = ok8 and g[N] > 0 and all(g[k] >= g[k + 1] for k in range(N))
        npairs += 1
report("(8) chain g_0 >= ... >= g_{m-j} > 0 for the coefficients of Q_j, exactly, 1 <= j < m <= 100", ok8, f"({npairs} pairs)")

# (9) order of the two sides of the identity (1) near a regular n-gon: LHS ~ eps^2, E_k ~ eps and
#     B_k = sum_i r_i^(2m) e^{-ik theta_i}/f_k(r_i) ~ eps (B_k = 0 at a regular n-gon)
ok9, ratios = True, []
rnd = random.Random(3)


def fmp(k, r, H, m):
    return mp.fsum(mp.mpf(factorial(m)) / (factorial(l) * factorial(l + k) * factorial(m - 2 * l - k)) * r ** (2 * l + k)
                   * (H + 1 + r * r) ** (m - 2 * l - k) for l in range((m - k) // 2 + 1))


for n in (3, 4, 5, 6):
    m, H = n - 1, mp.mpf('0.5')
    v = [mp.mpc(rnd.gauss(0, 1), rnd.gauss(0, 1)) for _ in range(n)]
    out = []
    for e in (mp.mpf(10) ** -5, mp.mpf(10) ** -7):
        x = [mp.mpf('0.8') * mp.expjpi(mp.mpf(2 * j) / n) + e * v[j] for j in range(n)]
        r, u = [abs(z) for z in x], [z / abs(z) for z in x]
        Ek = [mp.fsum(fmp(k, r[j], H, m) * u[j] ** k for j in range(n)) for k in range(1, m + 1)]
        Bk = [mp.fsum(r[i] ** (2 * m) * mp.conj(u[i]) ** k / fmp(k, r[i], H, m) for i in range(n)) for k in range(1, m + 1)]
        L = 2 * mp.re(mp.fsum((1 - mp.mpf(k) / n) * Ek[k - 1] * Bk[k - 1] for k in range(1, m + 1)))
        out.append((L / e ** 2, max(abs(z) for z in Ek) / e, max(abs(z) for z in Bk) / e))
    ok9 = ok9 and all(abs(a / b - 1) < mp.mpf('0.01') and a > 0 for a, b in zip(*out))
report("(9) near a regular n-gon: left-hand side ~ dist^2, E_k ~ dist, inner sums on the right ~ dist", ok9, "(n = 3..6)")

# (10) the hypothesis 'continuous on [0,m^2]' is needed: phi = 1 on (0,m^2], phi(0) = 0 is completely monotone on (0,m^2), sum = F_n - 1
ok10 = all(1 + 2 * sum((1 - k / n) * np.cos(2 * np.pi * k / n) for k in range(1, n)) - 1 < -0.99 for n in range(2, 30))
report("(10) phi = 1 on (0,m^2], phi(0) = 0: the cosine sum is F_n - 1 = -1 at theta = 2 pi/n", ok10)

print(f"elapsed {time.time() - t0:.1f} s")
print("ALL PASS" if ok_all else "SOME CHECK FAILED")
sys.exit(0 if ok_all else 1)
