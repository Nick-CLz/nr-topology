"""
N3-slack_b_beta.py -- fact (b) of step 3 of notes/NEGATIVE-SHIFTS-handoff.md, exact rational arithmetic only.

 B1  g_k(2) = binom(2m, m+k)  and  beta_k(2) = 2 g_k'(2)/g_k(2) = (m^2-k^2)/(2m-1) = mu_k      (2 <= m <= 200, all k)
 B2  beta_k nondecreasing:  g^2 * (C d/dC) beta_k = g (C(Cg')') - (C g')^2 = sum_{i<j} a_i a_j (i-j)^2 C^(i+j),
     a polynomial with nonnegative coefficients (2 <= m <= 60, all k; both sides expanded exactly)
 B3  on a grid of rational C in [1e-9, 1e9]:  0 <= beta_k <= m-k,  beta_0 < m,  beta_k(C) <= mu_k for C <= 2,
     beta_k(C) >= mu_k for C >= 2, beta_k nondecreasing along the grid; limits: beta_k -> (m-k) mod 2 as C -> 0
     (2 <= m <= 60, all k)
 B4  m = 1: beta_0 = 1 = m (the strict inequality beta_0 < m needs m >= 2)
"""
import os
import sys
import importlib.util
from fractions import Fraction
from math import comb

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("n3lib", os.path.join(HERE, "N3-slack_lib.py"))
lib = importlib.util.module_from_spec(spec)
spec.loader.exec_module(lib)

bad = 0

# ---------------------------------------------------------------- B1
n1 = 0
for m in range(2, 201):
    for k in range(0, m + 1):
        co = lib.gk_coeffs(m, k)
        g2 = sum(c * 2 ** e for e, c in co.items())
        dg2 = sum(e * c * 2 ** e for e, c in co.items())          # C g'(C) at C = 2
        if g2 != comb(2 * m, m + k) or dg2 * (2 * m - 1) != (m * m - k * k) * g2:
            bad += 1
            print("B1 FAIL", m, k)
        n1 += 1
print("B1  g_k(2) = binom(2m,m+k), beta_k(2) = (m^2-k^2)/(2m-1): %d cases (m <= 200), exact" % n1)

# ---------------------------------------------------------------- B2
n2 = 0
for m in range(2, 61):
    for k in range(0, m + 1):
        co = lib.gk_coeffs(m, k)
        # left: g * (C d/dC)^2 g - (C g')^2
        left = {}
        for i, ai in co.items():
            for j, aj in co.items():
                left[i + j] = left.get(i + j, 0) + ai * aj * (j * j - i * j)
        right = {}
        es = sorted(co)
        for x in range(len(es)):
            for y in range(x + 1, len(es)):
                i, j = es[x], es[y]
                right[i + j] = right.get(i + j, 0) + co[i] * co[j] * (i - j) ** 2
        left = {e: c for e, c in left.items() if c != 0}
        if left != right or any(c < 0 for c in right.values()):
            bad += 1
            print("B2 FAIL", m, k)
        n2 += 1
print("B2  g^2 (C d/dC) beta_k has nonnegative coefficients (so beta_k is nondecreasing): %d cases (m <= 60), exact" % n2)

# ---------------------------------------------------------------- B3
grid = []
for e in range(-9, 10):
    for mant in (1, 2, 5):
        grid.append(Fraction(mant) * Fraction(10) ** e)
grid += [Fraction(i, 20) for i in range(1, 81)]
grid += [Fraction(2) - Fraction(1, 10 ** j) for j in (1, 2, 3, 6, 12)] + [Fraction(2) + Fraction(1, 10 ** j) for j in (1, 2, 3, 6, 12)]
grid = sorted(set(grid))
n3 = 0
min_gap0 = None
for m in range(2, 61):
    for k in range(0, m + 1):
        prev = None
        muk = lib.mu(m, k)
        for C in grid:
            b = lib.beta_exact(m, k, C)
            ok = (0 <= b <= m - k)
            if k == 0:
                ok = ok and b < m
            if C <= 2:
                ok = ok and b <= muk
            if C >= 2:
                ok = ok and b >= muk
            if prev is not None:
                ok = ok and b >= prev
            prev = b
            if not ok:
                bad += 1
                print("B3 FAIL", m, k, C)
            n3 += 1
        # limit C -> 0
        b0 = lib.beta_exact(m, k, Fraction(1, 10 ** 30))
        if abs(b0 - ((m - k) % 2)) > Fraction(1, 10 ** 50):
            bad += 1
            print("B3 limit FAIL", m, k)
    gap = m - lib.beta_exact(m, 0, Fraction(10 ** 9))
    if min_gap0 is None or gap < min_gap0[0]:
        min_gap0 = (gap, m)
print("B3  0 <= beta_k <= m-k, beta_0 < m, beta_k <= mu_k (C <= 2), >= mu_k (C >= 2), monotone on the grid: %d evaluations (m <= 60, %d grid points), exact"
      % (n3, len(grid)))
print("     smallest m - beta_0(1e9) over m <= 60: %.3e (m = %d)   [m - beta_0 ~ 2m(m-1)/C^2 > 0]" % (float(min_gap0[0]), min_gap0[1]))

# ---------------------------------------------------------------- B4
print("B4  m = 1: g_0 =", lib.gk_coeffs(1, 0), " beta_0 = 1 = m  (so 'beta_0 < m' needs m >= 2); m = 2: g_0 =", lib.gk_coeffs(2, 0))

print("BETA", "ALL OK" if bad == 0 else "FAILURES: %d" % bad)
sys.exit(0 if bad == 0 else 1)
