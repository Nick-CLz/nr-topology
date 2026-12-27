#!/usr/bin/env python3
"""R05-decomp, part 1: the sums of Lemma lem:slack in exact rational arithmetic.

For every m = n-1 with 2 <= m <= 2000 (Fractions, no floating point):

  Sigma_1 = sum' c_k * betabar_k,   Sigma_2 = sum' c_k * (m-k),
  sum' = sum over 0 < k < m with m-k odd,  c_k = 1-k/n,  betabar_k = (m^2-k^2)/(2m-1).

Checked for each m:
  (a) c_k = (j+1)/n with j = m-k, and Sigma_2 = (1/n) sum_{j odd, 1<=j<=m-1} j(j+1);
  (b) my closed forms of Sigma_2 and Sigma_1 (both parities of m);
  (c) betabar_k <= m-k for k <= m-1, hence Sigma_1 <= Sigma_2;
  (d) Hermite-Hadamard step: j(j+1) <= (1/2) int_{j-1}^{j+1} t(t+1) dt (the gap is exactly 1/3),
      and Sigma_2 <= m^2(2m+3)/(12n);
  (e) h/tau_1 = m - betabar_0 = m(m-1)/(2m-1);
  (f) (m^2-betabar_0^2)/2 = m^2(3m-1)(m-1)/(2(2m-1)^2);
  (g) the two displayed closed forms
        m^2(m-1)/(2m-1) - m^2(2m+3)/(6n) = m^2(2m^2-4m-3)/(6n(2m-1)),
        m^2(3m-1)(m-1)/(2(2m-1)^2) - m^2(2m+3)/(6n) = m^3(m^2-7m+1)/(6n(2m-1)^2);
  (h) the sign of the two final brackets, (1) with the bound of the paper, (2) with the exact sums.
Also betabar_k = beta_k(2) = (m^2-k^2)/(2m-1) (Lemma lem:KC) in exact integer arithmetic for m = 2..200.
Then the same identities symbolically in m (sympy).
"""
from fractions import Fraction as Fr
import sys
import time

t0 = time.time()
MMAX = 2000
bad = []
first_pos_paper = {1: None, 2: None}
neg_paper = {1: [], 2: []}
neg_exact = {1: [], 2: []}
min_gap2 = None
rows = []

for m in range(2, MMAX + 1):
    n = m + 1
    ks = [k for k in range(1, m) if (m - k) % 2 == 1]
    c = {k: Fr(n - k, n) for k in ks}
    bb = {k: Fr(m * m - k * k, 2 * m - 1) for k in range(0, m + 1)}
    S1 = sum((c[k] * bb[k] for k in ks), Fr(0))
    S2 = sum((c[k] * (m - k) for k in ks), Fr(0))

    # (a)
    for k in ks:
        j = m - k
        if c[k] != Fr(j + 1, n):
            bad.append((m, 'a', k))
    js = [j for j in range(1, m) if j % 2 == 1]
    if S2 != Fr(sum(j * (j + 1) for j in js), n):
        bad.append((m, 'a-sum'))
    if sorted(m - k for k in ks) != js:
        bad.append((m, 'a-range'))

    # (b) closed forms (derived by hand in the report)
    if m % 2 == 0:
        S2_closed = Fr(m * (m + 2) * (2 * m - 1), 12 * n)
        S1_closed = Fr(m * (m + 2) * (5 * m * m - 2 * m + 2), 24 * n * (2 * m - 1))
    else:
        S2_closed = Fr((m - 1) * (2 * m - 3), 12)
        S1_closed = Fr((m - 1) * (5 * m * m - 4 * m - 3), 24 * (2 * m - 1))
    if S2 != S2_closed:
        bad.append((m, 'b-S2', S2, S2_closed))
    if S1 != S1_closed:
        bad.append((m, 'b-S1', S1, S1_closed))

    # (c)
    for k in range(0, m):
        if not bb[k] <= m - k:
            bad.append((m, 'c', k))
    if not S1 <= S2:
        bad.append((m, 'c-sum'))

    # (d)
    for j in js:
        integral = Fr((j + 1) ** 3 - (j - 1) ** 3, 3) + Fr((j + 1) ** 2 - (j - 1) ** 2, 2)
        if Fr(integral, 2) - j * (j + 1) != Fr(1, 3):
            bad.append((m, 'd', j))
    bound = Fr(m * m * (2 * m + 3), 12 * n)
    if not S2 <= bound:
        bad.append((m, 'd-bound'))
    gap = bound - S2
    gap_closed = Fr(m, 6 * n) if m % 2 == 0 else Fr(6 * m * m + 2 * m - 3, 12 * n)
    if gap != gap_closed:
        bad.append((m, 'd-gap', gap, gap_closed))

    # (e), (f)
    b0 = bb[0]
    if m - b0 != Fr(m * (m - 1), 2 * m - 1):
        bad.append((m, 'e'))
    if (m * m - b0 * b0) / 2 != Fr(m * m * (3 * m - 1) * (m - 1), 2 * (2 * m - 1) ** 2):
        bad.append((m, 'f'))

    # (g)
    br2_paper = m * (m - b0) - Fr(m * m * (2 * m + 3), 6 * n)
    br1_paper = (m * m - b0 * b0) / 2 - Fr(m * m * (2 * m + 3), 6 * n)
    if m * (m - b0) != Fr(m * m * (m - 1), 2 * m - 1):
        bad.append((m, 'g0'))
    if br2_paper != Fr(m * m * (2 * m * m - 4 * m - 3), 6 * n * (2 * m - 1)):
        bad.append((m, 'g2'))
    if br1_paper != Fr(m ** 3 * (m * m - 7 * m + 1), 6 * n * (2 * m - 1) ** 2):
        bad.append((m, 'g1'))

    # (h)
    br2_exact = m * (m - b0) - 2 * S2
    br1_exact = (m * m - b0 * b0) / 2 - 2 * S1
    if not (br1_exact >= br1_paper and br2_exact >= br2_paper):
        bad.append((m, 'h-order'))
    if br1_paper <= 0:
        neg_paper[1].append(m)
    if br2_paper <= 0:
        neg_paper[2].append(m)
    if br1_exact <= 0:
        neg_exact[1].append(m)
    if br2_exact <= 0:
        neg_exact[2].append(m)
    if m <= 12 or m in (28, 29, 59, 2000):
        rows.append((m, S1, S2, br1_paper, br1_exact, br2_paper, br2_exact))

print('m = 2 ..', MMAX, ' exact (Fraction) checks; failures:', len(bad))
for b in bad[:20]:
    print('   FAIL', b)
print()
print('  m   Sigma_1            Sigma_2          bracket1(paper bound)  bracket1(exact sums)  bracket2(paper bound)  bracket2(exact sums)')
for (m, S1, S2, a1, a2, b1, b2) in rows:
    print('%4d  %-18s %-16s %+.6f              %+.6f             %+.6f              %+.6f'
          % (m, S1, S2, float(a1), float(a2), float(b1), float(b2)))
print()
print('bracket 1 = (m^2-bb0^2)/2 - 2 Sigma_1 ;  bracket 2 = m(m-bb0) - 2 Sigma_2')
print('m with bracket1 <= 0, bound of the paper :', neg_paper[1])
print('m with bracket2 <= 0, bound of the paper :', neg_paper[2])
print('m with bracket1 <= 0, exact sums         :', neg_exact[1])
print('m with bracket2 <= 0, exact sums         :', neg_exact[2])
print('=> with the bounds of the paper both brackets are positive exactly for m >= %d (n >= %d), m <= %d checked'
      % (max(neg_paper[1] + neg_paper[2]) + 1, max(neg_paper[1] + neg_paper[2]) + 2, MMAX))
print('=> with the exact sums both brackets are positive exactly for m >= %d (n >= %d), m <= %d checked'
      % (max(neg_exact[1] + neg_exact[2] + [1]) + 1, max(neg_exact[1] + neg_exact[2] + [1]) + 2, MMAX))

# ---------------------------------------------------------------- betabar_k = beta_k(2), exact
from math import comb, factorial
bad2 = 0
cnt2 = 0
for m in range(2, 201):
    fm = factorial(m)
    for k in range(0, m + 1):
        g = 0
        dg = 0
        for l in range((m - k) // 2 + 1):
            e = m - 2 * l - k
            co = fm // (factorial(l) * factorial(l + k) * factorial(e))
            g += co * 2 ** e
            dg += co * e * 2 ** e          # C g_k'(C) at C = 2
        cnt2 += 1
        if g != comb(2 * m, m + k) or Fr(dg, g) != Fr(m * m - k * k, 2 * m - 1):
            bad2 += 1
print()
print('beta_k(2) = (m^2-k^2)/(2m-1) and g_k(2) = binom(2m, m+k), exact integers, m = 2..200, all k: %d cases, failures %d'
      % (cnt2, bad2))
if bad2:
    bad.append(('beta_k(2)', bad2))

# ---------------------------------------------------------------- symbolic part
import sympy as sp

m, q, i = sp.symbols('m q i', positive=True)
n = m + 1
bb0 = m ** 2 / (2 * m - 1)
ident = []
ident.append(('h/tau_1', sp.simplify(m - bb0 - m * (m - 1) / (2 * m - 1))))
ident.append(('int_0^m t(t+1)dt /(2n)', sp.simplify(sp.integrate(sp.Symbol('t') * (sp.Symbol('t') + 1), (sp.Symbol('t'), 0, m)) / (2 * n)
                                                    - m ** 2 * (2 * m + 3) / (12 * n))))
ident.append(('(m^2-bb0^2)/2', sp.simplify((m ** 2 - bb0 ** 2) / 2 - m ** 2 * (3 * m - 1) * (m - 1) / (2 * (2 * m - 1) ** 2))))
ident.append(('bracket2', sp.simplify(m ** 2 * (m - 1) / (2 * m - 1) - m ** 2 * (2 * m + 3) / (6 * n)
                                      - m ** 2 * (2 * m ** 2 - 4 * m - 3) / (6 * n * (2 * m - 1)))))
ident.append(('bracket1', sp.simplify(m ** 2 * (3 * m - 1) * (m - 1) / (2 * (2 * m - 1) ** 2) - m ** 2 * (2 * m + 3) / (6 * n)
                                      - m ** 3 * (m ** 2 - 7 * m + 1) / (6 * n * (2 * m - 1) ** 2))))
# B + h = m tau and the expansion of h (B + h/2) - 2 tau_1 sum' c_k B_k
t1, t2, s1, s2 = sp.symbols('tau1 tau2 Sigma1 Sigma2', positive=True)
B = bb0 * t1 + m * t2
h = (m - bb0) * t1
ident.append(('B+h = m tau', sp.simplify(B + h - m * (t1 + t2))))
lhs = h * (B + h / 2) - 2 * t1 * (t1 * s1 + t2 * s2)
rhs = t1 * (t1 * ((m ** 2 - bb0 ** 2) / 2 - 2 * s1) + t2 * (m * (m - bb0) - 2 * s2))
ident.append(('insertion of h, B, B_k', sp.simplify(lhs - rhs)))
# closed forms of the sums over odd j = 2i-1, i = 1..q
j = 2 * i - 1
T2 = sp.factor(sp.summation(j * (j + 1), (i, 1, q)))
T1 = sp.factor(sp.summation(j * (j + 1) * (2 * m - j), (i, 1, q)))
print()
print('symbolic: sum_{i=1}^q j(j+1), j=2i-1          =', T2)
print('symbolic: sum_{i=1}^q j(j+1)(2m-j), j=2i-1    =', T1)
for par, qq in (('m even, q=m/2', m / 2), ('m odd, q=(m-1)/2', (m - 1) / 2)):
    S2c = sp.factor(sp.simplify(T2.subs(q, qq) / n))
    S1c = sp.factor(sp.simplify(T1.subs(q, qq) / (n * (2 * m - 1))))
    b1 = sp.factor(sp.simplify((m ** 2 - bb0 ** 2) / 2 - 2 * S1c))
    b2 = sp.factor(sp.simplify(m * (m - bb0) - 2 * S2c))
    print('  %-18s Sigma_2 = %s ;  Sigma_1 = %s' % (par, S2c, S1c))
    print('  %-18s exact bracket1 = %s ;  exact bracket2 = %s' % ('', b1, b2))
print()
ok = True
for name, val in ident:
    print('symbolic identity %-28s residual = %s' % (name, val))
    ok = ok and (val == 0)
print()
print('roots: 2m^2-4m-3 = 0 at m = %.4f ;  m^2-7m+1 = 0 at m = %.4f' % (float((4 + sp.sqrt(40)) / 4), float((7 + sp.sqrt(45)) / 2)))
print('ALL EXACT CHECKS PASSED' if (ok and not bad) else 'SOME CHECK FAILED')
print('time %.1f s' % (time.time() - t0))
sys.exit(0 if (ok and not bad) else 1)
