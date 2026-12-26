#!/usr/bin/env python3
"""A7-literature-recheck, script 3.   Khandhawit-Nikolov, "Constant sums of powers of distances on a circle"
(doi:10.5281/zenodo.25335617, 17 Dec 2026): independent test of every lemma that Theorem thm:main needs (issue 1).

SYMBOLIC : identities in the proof of their Lemma 3, the PDE for U = (2cosh y + 2cos t)^p, equation for h_k, Riccati equation.
EXACT    : their Lemma 3 for Q(x) = x^l is the case phi(nu) = (p^2-nu)^l of Theorem thm:cosine of the paper:
           c_k (p^2-k^2)^l = (1/(p+1)) sum_j j!^2 h_{l-j}(x_0,...,x_j) (coefficient of Q_j), x_i = i(2p-i),
           h = complete homogeneous symmetric polynomial (>= 0).  So positivity of all Q_j proves Lemma 3 a second time.
NUMERICAL: integral equation (7), bounds 0 <= b_k <= p-k, W_ij > 0 (60 digits), identity (3) and constancy on genuine solutions.
"""
import random
from fractions import Fraction as F
from math import comb, factorial
import mpmath as mp
import sympy as sp

# ------------------------------------------------------------------ symbolic
t, a, l, y, p, x = sp.symbols("t a l y p x", positive=True)
f = (1 - a * t) * (1 - t ** 2) ** l
g = a * (1 - t ** 2) ** l + 2 * l * t ** 3 * (1 - a * t) * (1 - t ** 2) ** (l - 1)
s1 = sp.simplify(sp.powsimp(sp.expand((-sp.diff(f, t) - 2 * l * t * f - g) / (1 - t ** 2) ** (l - 1)))) == 0
rhs = -a + 3 * t - 4 * a * t ** 2 - 2 * (l - 1) * t ** 3 * (1 - a * t) / (1 - t ** 2)
s2 = sp.simplify(sp.powsimp(sp.expand(sp.diff(g, t) / (2 * l * t * (1 - t ** 2) ** (l - 1)) - rhs))) == 0
s3 = sp.expand(sp.Rational(3, 4) * (1 + 4 * t ** 2) - 3 * t - sp.Rational(3, 4) * (1 - 2 * t) ** 2) == 0
D = 2 * sp.cosh(y) + 2 * sp.cos(x)
U = D ** p
pde = sp.diff(U, y, 2) + sp.diff(U, x, 2) - 2 * p * sp.cosh(y) / sp.sinh(y) * sp.diff(U, y) + p ** 2 * U
pde = sp.simplify(sp.expand(sp.simplify(pde / D ** (p - 2))).rewrite(sp.exp))
s4 = sp.simplify(pde) == 0
h = sp.Function("h")
b = sp.diff(h(y), y) / h(y)
hh = 2 * p * sp.coth(y) * sp.diff(h(y), y) - x * h(y)
ric = sp.diff(b, y) - 2 * p * sp.coth(y) * b + x + b ** 2
s5 = sp.simplify(ric.subs(sp.diff(h(y), y, 2), hh)) == 0
print("[symbolic] g = -f'-2ltf :", s1, "| g' formula :", s2, "| 3t <= (3/4)(1+4t^2) :", s3, "| PDE for U :", s4, "| Riccati :", s5)


# ------------------------------------------------------------------ exact: Lemma 3 as a case of thm:cosine
def c(A, B):
    return comb(A, B) if A >= B else 0


def hsym(xs, d):                 # complete homogeneous symmetric polynomial h_d(xs)
    if d < 0:
        return 0
    tab = [1] + [0] * d
    for z in xs:
        for i in range(1, d + 1):
            tab[i] += z * tab[i - 1]
    return tab[d]


err = cnt = 0
for P in range(1, 15):
    nodes = [i * (2 * P - i) for i in range(P + 1)]
    for L in range(0, 15):
        for k in range(P + 1):
            left = F(P + 1 - k, P + 1) * (P * P - k * k) ** L
            right = sum(F(factorial(j) ** 2 * hsym(nodes[:j + 1], L - j) * (P + 1 - k) * c(P - k, j) * c(P + k, j), P + 1)
                        for j in range(P + 1))
            err += left != right
            cnt += 1
print(f"[exact] Lemma 3 (Q = x^l) is thm:cosine with phi = (p^2-nu)^l: p <= 14, l <= 14, {cnt} coefficients, failures {err}")

# ------------------------------------------------------------------ numerical, 60 digits
mp.mp.dps = 60
random.seed(7)


def hk(P, k, Y):
    return sum(mp.mpf(comb(P, i)) * comb(P, i + k) * mp.exp((P - k - 2 * i) * Y) for i in range(P - k + 1))


def dhk(P, k, Y):
    return sum(mp.mpf(comb(P, i)) * comb(P, i + k) * (P - k - 2 * i) * mp.exp((P - k - 2 * i) * Y) for i in range(P - k + 1))


worst = mp.inf
for P in (1, 2, 3, 4, 7, 12, 25, 45):
    for L in (1, 2, 3, 10, 60, 250):
        w = [mp.mpf(P + 1 - k) / (P + 1) * mp.mpf(P * P - k * k) ** L for k in range(P + 1)]
        for q in range(0, 41):
            th = mp.pi * q / 40
            val = (w[0] + 2 * sum(w[k] * mp.cos(k * th) for k in range(1, P + 1))) / (w[0] if w[0] else 1)
            worst = min(worst, val)
print("[numerical] Lemma 3: smallest value of sum/w_0 over p <= 45, l <= 250, 41 angles:", mp.nstr(worst, 5))

mp.mp.dps = 30
dev = mp.mpf(0)
okb = True
for (P, k, Y) in [(2, 0, .3), (2, 1, 1), (5, 0, .1), (5, 3, .7), (9, 4, 1.5), (9, 9, .4), (14, 1, .25)]:
    Y = mp.mpf(Y)
    bf = lambda s: dhk(P, k, s) / hk(P, k, s)
    I = mp.quad(lambda s: (mp.sinh(Y) / mp.sinh(s)) ** (2 * P) * (P * P - k * k + bf(s) ** 2), [Y, Y + .5, Y + 1.5, Y + 4, Y + 40])
    dev = max(dev, abs(I - bf(Y)))
    okb &= 0 <= bf(Y) <= P - k
print("[numerical] equation (7), 7 parameter sets, 30 digits: largest deviation", mp.nstr(dev, 3), "| 0 <= b_k <= p-k :", okb)

mp.mp.dps = 60


def Yr(r, H):
    return mp.acosh((1 + H + r * r) / (2 * r))


def W(P, ri, rj, th, H):
    yi, yj = Yr(ri, H), Yr(rj, H)
    s = mp.cosh(P * mp.log(ri / rj))
    for k in range(1, P + 1):
        s += 2 * (1 - mp.mpf(k) / (P + 1)) * mp.cosh(mp.log(hk(P, k, yi) / hk(P, k, yj))) * mp.cos(k * th)
    return s


wmin = mp.inf
num = 0
for _ in range(1500):
    P = random.choice([1, 2, 3, 4, 5, 8, 13, 21, 30])
    H = mp.mpf(random.choice([0, 0, .01, .5, 3, 40]))
    ri = mp.exp(mp.mpf(random.uniform(-2, 2)))
    rj = ri * mp.exp(mp.mpf(random.choice([1e-6, 1e-3, .05, .3, 1, 2]) * random.choice([-1, 1])))
    th = mp.mpf(random.uniform(0, 3.14159265)) if random.random() < .6 else 2 * mp.pi * random.randint(1, P + 1) / (P + 1)
    v = W(P, ri, rj, th, H) / (mp.cosh(P * mp.log(ri / rj)) - 1)          # scale-free: must be > 0
    wmin = min(wmin, v)
    num += 1
print(f"[numerical] W_ij/(cosh(p log r_i/r_j)-1) at {num} points, p <= 30, H >= 0, 60 digits: minimum", mp.nstr(wmin, 5))

# genuine non-regular solutions: two concentric regular (p+1)-gons with different radii and phases, plus one point at the centre
dmax = d3 = mp.mpf(0)
for P in (1, 2, 3, 5, 8):
    for H in (0, mp.mpf("0.7")):
        N = P + 1
        r1, r2, f1, f2 = mp.mpf("0.6"), mp.mpf("1.9"), mp.mpf("0.2"), mp.mpf("1.1")
        pts = [(r1, f1 + 2 * mp.pi * j / N) for j in range(N)] + [(r2, f2 + 2 * mp.pi * j / N) for j in range(N)]
        S = [sum((H + 1 + r * r - 2 * r * mp.cos(th - ph)) ** P for r, ph in pts) for th in [mp.mpf(q) / 7 for q in range(9)]]
        dmax = max(dmax, (max(S) - min(S)) / S[0])
        lhs = sum((ri * rj) ** P * W(P, ri, rj, fi - fj, H) for ri, fi in pts for rj, fj in pts)
        rhs3 = len(pts) * sum(r ** (2 * P) for r, _ in pts)
        d3 = max(d3, abs(lhs / rhs3 - 1))
print("[numerical] two concentric (p+1)-gons: relative oscillation of the sum", mp.nstr(dmax, 3),
      "| identity (3) relative error", mp.nstr(d3, 3))

ok = s1 and s2 and s3 and s4 and s5 and err == 0 and worst > -mp.mpf(10) ** -50 and dev < mp.mpf(10) ** -15 and okb \
    and wmin > 0 and dmax < mp.mpf(10) ** -50 and d3 < mp.mpf(10) ** -50
print("RESULT:", "PASS - no error found in the lemmas of Khandhawit-Nikolov" if ok else "FAIL")
