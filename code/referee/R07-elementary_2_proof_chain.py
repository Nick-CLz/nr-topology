#!/usr/bin/env python3
"""
R07-elementary, part 2.  EXACT at sample points (rational arithmetic, fractions.Fraction).

Every inequality of the chain in the proof of Lemma lem:elementary is tested, in the
direction in which the proof uses it, at many admissible points (m, J, x, sigma_1..sigma_J):
  * m real (rational, integer and non-integer) >= 29, up to 10^6,
  * J in {2,3,4,5,10,50},
  * x random, x near 0, x near 1, x near sqrt(1-vartheta_m) (both sides), near 3/7, 3/5, 5/6,
    and near the zero of U,
  * sigma_j at the lower bound s_*, at 1, random in between, and mixtures.
The script counts how often every branch of the case distinction is visited.

Run:  python3 code/referee/R07-elementary_2_proof_chain.py
"""
import sys
import random
from fractions import Fraction as Fr
from math import isqrt

random.seed(20261227)
fails = []
visits = {}


def visit(k):
    visits[k] = visits.get(k, 0) + 1


def need(cond, msg, pt):
    if not cond:
        fails.append((msg, pt))


def frac_sqrt_near(v, den=10**9):
    """a rational close to sqrt(v) for a positive Fraction v"""
    n = isqrt((v.numerator * den * den) // v.denominator)
    return Fr(n, den)


def one_point(m, x, sig):
    pt = (m, x, tuple(sig))
    J = len(sig)
    a = m / (m + 1)
    de = 1 - a
    t = 1 - x * x
    th = (8 * m + 4) / (3 * m * m)
    ss = max(Fr(1, 2), th / (th + t))
    assert all(ss <= s <= 1 for s in sig), "point not admissible"
    sigma = sum(sig)
    D = (1 - a * x) / t
    U = 2 * a * x - 1 + 2 * x * x * D * sigma
    mu = sum(s * (1 + t - s) / (1 - x * x * s) for s in sig)
    q = sum(s * (2 - s) for s in sig)
    lhs = a * sigma + x * min(sigma * U, mu * U) - 2 * x * D * q

    # line 1276
    need(de == 1 / (m + 1) and de <= Fr(1, 30), "delta <= 1/30", pt)
    need(D > 0 and t * D == 1 - a * x, "D>0, tD=1-ax", pt)
    need(sigma >= 2 * ss >= 1, "sigma >= 2 s_* >= 1", pt)
    # line 1277-1280
    for s in sig:
        need(s * (2 - s) <= Fr(3, 2) * s, "s(2-s) <= 3s/2", pt)
        need(1 - x * x * s <= 1 + t - s <= Fr(3, 2) * (1 - x * x * s), "1-x^2s <= 1+t-s <= 3/2(1-x^2s)", pt)
    need(q <= Fr(3, 2) * sigma, "q <= 3 sigma/2", pt)
    need(sigma <= mu <= Fr(3, 2) * sigma, "sigma <= mu* <= 3 sigma/2", pt)

    if U < 0:
        visit("U<0")
        need(min(sigma * U, mu * U) == mu * U, "min = mu* U", pt)
        need(mu * U >= Fr(3, 2) * sigma * U, "mu* U >= 3/2 sigma U", pt)
        need(0 < -U <= 1 - 2 * a * x - 2 * x * x * D, "0 < -U <= 1-2ax-2x^2D", pt)
        low1 = sigma * (a - Fr(3, 2) * x * (1 - 2 * a * x - 2 * x * x * D) - 3 * x * D)
        low2 = sigma * (a - Fr(3, 2) * x + 3 * a * x * x - 3 * x * t * D)
        low3 = sigma * (a - Fr(9, 2) * x + 6 * a * x * x)
        need(lhs >= low1, "lhs >= sigma[first bracket]", pt)
        need(low1 == low2 == low3, "three brackets equal", pt)
        need(low3 > 0, "a - 9x/2 + 6ax^2 > 0", pt)
        need(Fr(81, 4) < 24 * a * a, "81/4 < 24a^2", pt)
    else:
        visit("U>=0")
        need(min(sigma * U, mu * U) == sigma * U, "min = sigma U", pt)
        S2 = sum(s * s for s in sig)
        need(q == 2 * sigma - S2, "q = 2 sigma - sum sigma_j^2", pt)
        need(S2 >= ss * sigma, "sum sigma_j^2 >= s_* sigma", pt)
        need(sigma * sigma >= 2 * ss * sigma, "sigma^2 >= 2 s_* sigma", pt)
        disp = sigma * (a * (1 + 2 * x * x) - x) - 2 * x * D * (2 * sigma - S2 - x * x * sigma * sigma)
        need(lhs == disp, "lhs equals displayed expression", pt)

    # E > 0 is claimed and proved for every x in (0,1), whatever the sign of U
    E = a * (1 + 2 * x * x) - x - 2 * x * D * (2 - ss * (1 + 2 * x * x))
    if U >= 0:
        need(lhs >= sigma * E, "lhs >= sigma E", pt)
    need(E > 0, "E > 0", pt)
    P = 1 - 3 * x + x * x + 4 * x ** 3
    R = 1 + 4 * x * x - 4 * x ** 4
    if t >= th:
        need(ss == Fr(1, 2), "(a): s_* = 1/2", pt)
        tE = t * E
        need(tE == a - 4 * x + 4 * a * x * x + 3 * x ** 3 - 4 * a * x ** 4, "(a): tE polynomial", pt)
        need(tE == (1 - x) * P - de * R, "(a): tE = (1-x)P - delta R", pt)
        need(x * x >= Fr(6, 7) * x - Fr(9, 49) and x ** 3 >= Fr(27, 49) * x - Fr(54, 343), "(a): tangents", pt)
        need(P >= Fr(64, 343) + Fr(3, 49) * x >= Fr(64, 343), "(a): P >= 64/343 + 3x/49", pt)
        need(R <= 2, "(a): R <= 2", pt)
        if x <= Fr(3, 5):
            visit("(a) x<=3/5")
            need(tE >= Fr(2, 5) * Fr(64, 343) - 2 * de >= Fr(128, 1715) - Fr(1, 15) > 0, "(a1) chain", pt)
        if Fr(3, 5) <= x <= Fr(5, 6):
            visit("(a) 3/5<=x<=5/6")
            need(P >= Fr(53, 125), "(a2): P >= P(3/5)", pt)
            need(tE >= Fr(1, 6) * Fr(53, 125) - 2 * de >= Fr(53, 750) - Fr(1, 15) == Fr(1, 250), "(a2) chain", pt)
        if x >= Fr(5, 6):
            visit("(a) x>=5/6")
            need(P >= Fr(163, 108) and R <= Fr(599, 324), "(a3): P >= P(5/6), R <= R(5/6)", pt)
            need(1 - x == t / (1 + x) > t / 2 >= th / 2 == (4 * m + 2) / (3 * m * m) > Fr(4, 3) * de, "(a3): 1-x > 4delta/3", pt)
            need(tE > de * (Fr(4, 3) * Fr(163, 108) - Fr(599, 324)) == Fr(53, 324) * de > 0, "(a3) chain", pt)
    else:
        need(th <= Fr(236, 2523) < Fr(1, 10), "(b): vartheta_m <= vartheta_29 < 1/10", pt)
        need(x * x > Fr(9, 10), "(b): x^2 > 9/10", pt)
        first = a * (1 + 2 * x * x) - x
        need(first > Fr(14, 5) * a - 1 >= Fr(128, 75), "(b): a(1+2x^2)-x > 14a/5-1 >= 128/75", pt)
        w = t / th
        need(0 < w < 1 and ss == 1 / (1 + w), "(b): s_* = 1/(1+w)", pt)
        need(1 + 2 * x * x == 3 - 2 * t and 2 * t < w / 5, "(b): 1+2x^2 = 3-2t, 2t < w/5", pt)
        br = 2 - ss * (1 + 2 * x * x)
        need(br == (2 * w + 2 * t - 1) / (1 + w) < (Fr(11, 5) * w - 1) / (1 + w) < Fr(3, 5), "(b): bracket chain", pt)
        if br <= 0:
            visit("(b) bracket<=0")
            need(E >= first > 0, "(b1): E >= a(1+2x^2)-x > 0", pt)
        else:
            visit("(b) bracket>0")
            need(w > Fr(5, 11), "(b2): w > 5/11", pt)
            need(1 - a * x == (1 - x) + de * x, "(b2): 1-ax = (1-x)+delta x", pt)
            need(2 * x * D == 2 * x / (1 + x) + 2 * de * x * x / t, "(b2): 2xD split", pt)
            need(2 * x * D < 1 + 2 * de / (w * th) < 1 + Fr(22, 5) * de / th < 1 + Fr(22, 5) * Fr(3, 8) == Fr(53, 20),
                 "(b2): 2xD < 53/20", pt)
            need(de / th == 3 * m * m / ((m + 1) * (8 * m + 4)) < Fr(3, 8), "(b2): delta/vartheta < 3/8", pt)
            need(E > Fr(128, 75) - Fr(53, 20) * Fr(3, 5) == Fr(7, 60) > 0, "(b2): E > 7/60", pt)
    need(lhs > 0, "ASSERTION OF THE LEMMA: lhs > 0", pt)
    return lhs / sigma


def rand_frac(lo, hi, den=10**6):
    k = random.randint(1, den - 1)
    return lo + (hi - lo) * Fr(k, den)


ms = [Fr(29), Fr(30), Fr(59, 2), Fr(29) + Fr(1, 10**6), Fr(317, 10), Fr(35), Fr(50), Fr(1001, 10),
      Fr(1000), Fr(10**6), Fr(2917, 100), Fr(64), Fr(10**4) + Fr(1, 3)]
Js = [2, 3, 4, 5, 10, 50]
count = 0
worst = None
for m in ms:
    a = m / (m + 1)
    th = (8 * m + 4) / (3 * m * m)
    xb = frac_sqrt_near(1 - th)                      # close to the boundary t = vartheta_m
    xs = []
    xs += [rand_frac(Fr(0), Fr(1)) for _ in range(60)]
    xs += [Fr(1, 10**k) for k in (1, 2, 3, 6, 9, 12)]
    xs += [1 - Fr(1, 10**k) for k in (1, 2, 3, 4, 5, 6, 9, 12)]
    xs += [xb + Fr(d, 10**7) for d in (-1000, -10, -1, 0, 1, 10, 1000) if 0 < xb + Fr(d, 10**7) < 1]
    xs += [xb + (1 - xb) * rand_frac(Fr(0), Fr(1)) for _ in range(40)]     # region (b)
    xs += [1 - (1 - xb) * rand_frac(Fr(5, 11), Fr(1)) / 2 for _ in range(10)]
    xs += [Fr(3, 7), Fr(3, 5), Fr(5, 6), Fr(3, 5) - Fr(1, 10**8), Fr(3, 5) + Fr(1, 10**8),
           Fr(5, 6) - Fr(1, 10**8), Fr(5, 6) + Fr(1, 10**8), Fr(12, 25), Fr(9, 20), Fr(2, 5), Fr(39, 100)]
    xs += [rand_frac(Fr(1, 5), Fr(11, 20)) for _ in range(40)]             # where U changes sign
    for x in xs:
        t = 1 - x * x
        ss = max(Fr(1, 2), th / (th + t))
        for J in Js:
            configs = [[ss] * J, [Fr(1)] * J, [ss] * (J - 1) + [Fr(1)], [ss] + [Fr(1)] * (J - 1)]
            configs.append([rand_frac(ss, Fr(1)) if ss < 1 else Fr(1) for _ in range(J)])
            configs.append([random.choice([ss, Fr(1), (ss + 1) / 2]) for _ in range(J)])
            for sig in configs:
                val = one_point(m, x, sig)
                count += 1
                if worst is None or val < worst[0]:
                    worst = (val, m, J, x, sig)

print("points tested (exact rational arithmetic):", count)
print("visits of the branches:")
for k in sorted(visits):
    print("   %-18s %d" % (k, visits[k]))
print("smallest lhs/sigma met: %.12f  at m=%s, J=%d, x=%s (%.6f), sigma_j in {%s}" % (
    float(worst[0]), worst[1], worst[2], worst[3], float(worst[3]), ", ".join(sorted({str(s) for s in worst[4]}))))
if fails:
    print("FAILURES:", len(fails))
    for f in fails[:20]:
        print("   ", f[0], " at m=%s x=%s sigma=%s" % (f[1][0], f[1][1], f[1][2][:4]))
else:
    print("ALL INEQUALITIES OF THE PROOF HOLD AT ALL TESTED POINTS")
required = ["U<0", "U>=0", "(a) x<=3/5", "(a) 3/5<=x<=5/6", "(a) x>=5/6", "(b) bracket<=0", "(b) bracket>0"]
missing = [k for k in required if k not in visits]
if missing:
    print("BRANCHES NOT VISITED:", missing)
sys.exit(1 if (fails or missing) else 0)
