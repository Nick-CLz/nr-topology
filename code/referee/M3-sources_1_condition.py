#!/usr/bin/env python3
"""M3-sources, part 1: which shifts are covered by the pair condition (C) of the note
"spherical-comonotone-rigidity" of 12 December 2026 (bibliography key Sniper of the paper)?

The note treats F(x) = sum_i q_i (2 cosh u_i - 2 x.v_i)^d on the unit circle, with q_i > 0, u_i >= 0, repetitions allowed,
under the pair condition
      (q_i G_i - q_j G_j) (q_i/G_i - q_j/G_j) >= 0 ,        G_i = g_0(u_i),                                           (C)
where g_0(u) is the constant Fourier coefficient of (2 cosh u + 2 cos t)^d.  For a distance potential it puts
A_i = 1 + r_i^2 + h_i, u_i = arcosh(A_i/(2 r_i)), q_i = c_i r_i^d, and remarks that "more generally A_i >= 2 r_i suffices".

With equal weights c_i = 1 and a common shift h this means:
  * A_i >= 2 r_i   <=>   h + (1-r_i)^2 >= 0   <=>   h + |z-x_i|^2 >= 0 for all |z| = 1   (hypothesis of thm:fourier);
  * q_i G_i = f_0(r_i) and q_i/G_i = r_i^(2d)/f_0(r_i), with f_0(r) = constant coefficient of (A + r(w+1/w))^d,
    so (C) says that f_0(r) and r^(-2d) f_0(r) are ordered in opposite directions: this is Lemma lem:f0 for p = d.

All tests are exact (rational numbers).  Fixed seed, one core, about one second.
"""
from fractions import Fraction as F
from math import comb
import random

rnd = random.Random(20261227)


def f0(r, h, d):
    """constant coefficient of (1+r^2+h + r(w+1/w))^d"""
    A = 1 + r * r + h
    return sum(comb(d, 2 * b) * comb(2 * b, b) * A ** (d - 2 * b) * r ** (2 * b) for b in range(d // 2 + 1))


def C(r, s, h, d):
    a, b = f0(r, h, d), f0(s, h, d)
    return (a - b) * (r ** (2 * d) / a - s ** (2 * d) / b)


def radius():
    return F(rnd.randint(1, 400), rnd.randint(1, 200))


def admissible(r, h):
    return h + (1 - r) ** 2 >= 0


# 1. identity q (2 cosh u - 2 cos t)^d = (h + |z - r e^{i t'}|^2)^d, that is A - 2 r cos t = h + 1 + r^2 - 2 r cos t: trivial.
#    Admissibility: A >= 2r  <=>  h + (1-r)^2 >= 0.
cnt = 0
for _ in range(4000):
    r, h = radius(), F(rnd.randint(-300, 200), 100)
    assert ((1 + r * r + h) >= 2 * r) == admissible(r, h)
    cnt += 1
print(f"ok  A >= 2r  <=>  h + (1-r)^2 >= 0: {cnt} cases")

# 2. (C) holds for every common shift h >= -1 and all admissible radii.  For r != s it is strict, except in the case h = -1, d = 1,
#    where f_0(r) = r^2 and r^(-2d) f_0(r) = 1, so that (C) holds with equality (which the note allows).
def check(r, s, h, d):
    c = C(r, s, h, d)
    assert (c == 0) if (h == -1 and d == 1) else (c > 0), (r, s, h, d)


for name, lo, hi in (("h = -1", -100, -100), ("-1 < h < 0", -99, -1), ("0 <= h <= 3", 0, 300)):
    cnt = 0
    while cnt < 6000:
        h, d, r, s = F(rnd.randint(lo, hi), 100), rnd.randint(1, 9), radius(), radius()
        if r == s or not (admissible(r, h) and admissible(s, h)):
            continue
        check(r, s, h, d)
        cnt += 1
    print(f"ok  (C) holds, equal weights, common shift {name}, d = 1..9: {cnt} admissible pairs")

# 3. pairs on different sides of the circle (r < 1 - sqrt(-h), s > 1 + sqrt(-h)) are included.
cnt = 0
for _ in range(200000):
    h, d, r, s = F(rnd.randint(-100, -1), 100), rnd.randint(1, 9), radius(), radius()
    if r < 1 < s and admissible(r, h) and admissible(s, h):
        check(r, s, h, d)
        cnt += 1
    if cnt == 3000:
        break
print(f"ok  among them pairs with r < 1 < s: {cnt}")

# 4. control: for h < -1 the condition fails for some admissible pairs.
bad = 0
for _ in range(20000):
    h, d, r, s = F(rnd.randint(-300, -101), 100), rnd.randint(1, 9), radius(), radius()
    if r != s and admissible(r, h) and admissible(s, h) and f0(r, h, d) > 0 and f0(s, h, d) > 0 and C(r, s, h, d) < 0:
        bad += 1
assert bad > 0
print(f"ok  control: for h < -1 the condition (C) fails for {bad} of 20000 random triples")

# 5. The sufficient condition of the note: A nondecreasing in r (always) and A/r^2 = 1 + (1+h)/r^2 nonincreasing <=> h >= -1.
for _ in range(2000):
    h = F(rnd.randint(-300, 300), 100)
    r, s = sorted((radius(), radius()))
    if r < s:
        assert ((1 + h + r * r) / r ** 2 >= (1 + h + s * s) / s ** 2) == (h >= -1)
print("ok  A/r^2 nonincreasing  <=>  h >= -1")
print("all checks passed")
