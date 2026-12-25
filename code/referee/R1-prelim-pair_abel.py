#!/usr/bin/env python3
"""R1-prelim-pair_abel.py -- referee checks for Lemma lem:convex (Section 4, eq:abel) of paper/main.tex.

   d_0 + 2 sum_{k>=1} d_k cos(k t) = sum_{j>=1} D_j S_j(t),   D_j = d_{j-1} - 2 d_j + d_{j+1},
   S_j(t) = sum_{|i|<j} (j-|i|) e^{i i t} = (sin(j t/2)/sin(t/2))^2.

  (L1) symbolic: for symbolic d_0..d_N (d_k = 0 for k > N) the coefficient of e^{ikt} on the right,
       sum_{j>k} (j-k) D_j, equals d_k for every k >= 0 and vanishes for k > N              [EXACT, N <= 12]
  (L2) the same in exact rational arithmetic for random finitely supported sequences, with the
       bookkeeping of the proof reproduced literally (coefficient of each d_i: 1, 2-2, (i+1-k)-2(i-k)+(i-1-k)) [EXACT]
  (L3) S_j: Laurent-polynomial form = |1+z+...+z^{j-1}|^2 (exact) = (sin(j t/2)/sin(t/2))^2 (MP); S_1 = 1;
       S_j(0) = j^2 by continuity                                                          [EXACT + MP]
  (L4) eq:abel as an identity of functions at random angles, including t near 0 and t = 0   [MP 50 digits]
  (L5) the lower bound: for random convex finitely supported sequences (all D_j >= 0) the cosine sum is >= D_1;
       and the bound can fail if a single D_j < 0 (so the hypothesis "all j >= 1" is used)   [MP / float]
  (L6) index conventions as used later (Theorem thm:A): D_m, D_n and D_j = 0 for j > n for the sequence
       d_k = (1-k/n) cosh((m-k) tau)                                                       [MP]
No absolute paths; nothing is read or written.  Runtime: a few seconds.
"""
import random
import sys
from fractions import Fraction

import mpmath as mp
import sympy as sp

FAILS = []


def report(name, ok, extra=''):
    print(('PASS  ' if ok else 'FAIL  ') + name + (('   ' + extra) if extra else ''))
    if not ok:
        FAILS.append(name)


# (L1) symbolic
ok = True
for N in range(0, 13):
    d = list(sp.symbols('d0:%d' % (N + 1))) + [sp.Integer(0)] * 4          # d_0..d_N, then zeros
    D = {j: d[j - 1] - 2 * d[j] + d[j + 1] for j in range(1, N + 3)}       # D_j = 0 for j >= N+2
    ok &= all(sp.expand(D[j]) == 0 for j in range(N + 2, N + 3))
    for k in range(0, N + 3):
        coeff = sp.expand(sum((j - k) * D[j] for j in range(k + 1, N + 3)))
        target = d[k] if k <= N else 0
        ok &= sp.expand(coeff - target) == 0
report('(L1) coefficient of e^{ikt} in sum_j D_j S_j is d_k (k >= 0), symbolic d_0..d_N, N = 0..12 [EXACT]', ok)

# (L2) literal bookkeeping of the proof, exact rationals
rng = random.Random(99)
ok = True
for trial in range(300):
    N = rng.randint(0, 25)
    d = [Fraction(rng.randint(-50, 50), rng.randint(1, 9)) for _ in range(N + 1)] + [Fraction(0)] * 5
    if trial % 7 == 0:
        d[0] = Fraction(0)
    D = [None] + [d[j - 1] - 2 * d[j] + d[j + 1] for j in range(1, N + 4)]
    for k in range(0, N + 2):
        total = sum((j - k) * D[j] for j in range(k + 1, N + 4))
        ok &= total == d[k]
        # coefficient of each d_i in sum_{j>k} (j-k)(d_{j-1} - 2 d_j + d_{j+1})
        for i in range(0, N + 3):
            cf = 0
            if i + 1 > k:
                cf += (i + 1 - k)                 # from j = i+1, term d_{j-1}
            if i > k:
                cf += -2 * (i - k)                # from j = i,   term -2 d_j
            if i - 1 > k:
                cf += (i - 1 - k)                 # from j = i-1, term d_{j+1}
            expect = 1 if i == k else 0
            ok &= cf == expect
report('(L2) exact rational check on 300 random finitely supported sequences + the proof\'s coefficient bookkeeping [EXACT]', ok)

# (L3) S_j
z = sp.symbols('z')
ok = True
for j in range(1, 13):
    lhs = sum((j - abs(i)) * z ** (i + j - 1) for i in range(-(j - 1), j))                   # times z^{j-1}
    rhs = sp.expand(sum(z ** a for a in range(j)) * sum(z ** (j - 1 - a) for a in range(j)))
    ok &= sp.expand(lhs - rhs) == 0
    ok &= lhs.subs(z, 1) == j * j                                                             # S_j(0) = j^2
report('(L3a) S_j = sum_{|i|<j}(j-|i|) z^i = |1+z+...+z^{j-1}|^2 on |z|=1; S_j(0) = j^2; S_1 = 1 [EXACT]', ok)

mp.mp.dps = 50
worst = mp.mpf(0)
for j in (1, 2, 3, 7, 40):
    for _ in range(20):
        t = mp.mpf(rng.uniform(-7, 7))
        a = mp.fsum((j - abs(i)) * mp.cos(i * t) for i in range(-(j - 1), j))
        b = (mp.sin(j * t / 2) / mp.sin(t / 2)) ** 2
        worst = max(worst, abs(a - b))
        if a < -mp.mpf(10) ** -40:
            FAILS.append('S_j >= 0')
report('(L3b) S_j(t) = (sin(jt/2)/sin(t/2))^2 >= 0 at random angles [MP]', worst < mp.mpf(10) ** -40, 'max abs err = ' + mp.nstr(worst, 3))


# (L4) eq:abel as functions
def S(j, t):
    s = mp.sin(t / 2)
    if s == 0:
        return mp.mpf(j) ** 2
    return (mp.sin(j * t / 2) / s) ** 2


worst = mp.mpf(0)
for trial in range(200):
    N = rng.randint(0, 30)
    d = [mp.mpf(rng.uniform(-3, 3)) for _ in range(N + 1)] + [mp.mpf(0)] * 5
    D = [None] + [d[j - 1] - 2 * d[j] + d[j + 1] for j in range(1, N + 4)]
    for t in [mp.mpf(rng.uniform(-7, 7)), mp.mpf(10) ** rng.uniform(-20, -3), mp.mpf(0), mp.pi, 2 * mp.pi / 3]:
        lhs = d[0] + 2 * mp.fsum(d[k] * mp.cos(k * t) for k in range(1, N + 1))
        rhs = mp.fsum(D[j] * S(j, t) for j in range(1, N + 4))
        scale = 1 + mp.fsum(abs(D[j]) * S(j, t) for j in range(1, N + 4))
        worst = max(worst, abs(lhs - rhs) / scale)
report('(L4) eq:abel at random angles, incl. t -> 0, t = 0, t = pi; 200 random real sequences of length <= 31 [MP]',
       worst < mp.mpf(10) ** -40, 'max scaled err = ' + mp.nstr(worst, 3))

# (L5) the lower bound D_1
worst_margin = mp.inf
for trial in range(300):
    N = rng.randint(1, 25)
    # convex sequence vanishing from N+1 on: prescribe D_1..D_{N+1} >= 0 and integrate twice from the right:
    #   d_k = sum_{j > k} (j - k) D_j
    Dp = [mp.mpf(0)] + [mp.mpf(rng.choice([0, rng.uniform(0, 2)])) for _ in range(N + 1)]
    d = [mp.fsum((j - k) * Dp[j] for j in range(k + 1, N + 2)) for k in range(0, N + 2)] + [mp.mpf(0)] * 3
    # consistency of the construction
    for j in range(1, N + 2):
        if abs(d[j - 1] - 2 * d[j] + d[j + 1] - Dp[j]) > mp.mpf(10) ** -40:
            FAILS.append('construction of convex sequence')
    for _ in range(40):
        t = mp.mpf(rng.uniform(0, 6.3))
        val = d[0] + 2 * mp.fsum(d[k] * mp.cos(k * t) for k in range(1, N + 2))
        worst_margin = min(worst_margin, val - Dp[1])
report('(L5a) convex finitely supported sequences: cosine sum >= D_1 (300 sequences x 40 angles) [MP]',
       worst_margin > -mp.mpf(10) ** -40, 'min(sum - D_1) = ' + mp.nstr(worst_margin, 3))

# the bound genuinely needs D_j >= 0 for ALL j >= 1 (including the last ones, D_{N+1} = d_N):
# d = (1, 0, 0.6): D_1 = 1.6, D_2 = -1.2, D_3 = 0.6;  at t = pi/2 the sum is 1 + 2*0.6*cos(pi) = -0.2 < D_1.
d = [mp.mpf(1), mp.mpf(0), mp.mpf('0.6'), mp.mpf(0), mp.mpf(0)]
val = d[0] + 2 * d[2] * mp.cos(2 * mp.pi / 2)
report('(L5b) with one negative D_j the conclusion can fail (d = (1, 0, 0.6): sum(pi/2) = -0.2 < D_1 = 1.6) [MP]',
       val < 0 and (d[0] - 2 * d[1] + d[2]) > 0 and (d[1] - 2 * d[2] + d[3]) < 0)

# (L6) the sequence of Theorem thm:A (index conventions only)
ok = True
for n in (2, 3, 4, 10, 61):
    m = n - 1
    for tau in (mp.mpf('1e-4'), mp.mpf('0.3'), mp.mpf(2)):
        d = [(1 - mp.mpf(k) / n) * mp.cosh((m - k) * tau) for k in range(0, n + 1)] + [mp.mpf(0)] * 4
        ok &= d[n] == 0 and abs(d[m] - mp.mpf(1) / n) < mp.mpf(10) ** -45 and abs(d[0] - mp.cosh(m * tau)) < mp.mpf(10) ** -40 * d[0]
        D = [None] + [d[j - 1] - 2 * d[j] + d[j + 1] for j in range(1, n + 3)]
        ok &= abs(D[n] - mp.mpf(1) / n) < mp.mpf(10) ** -45                                # D_n = d_m = 1/n
        ok &= abs(D[m] - (2 * (mp.cosh(tau) - 1) / n if m >= 2 else mp.cosh(tau) - 1)) < mp.mpf(10) ** -40 * (1 + abs(D[m]))
        ok &= D[n + 1] == 0 and D[n + 2] == 0
        ok &= all(D[j] >= 0 for j in range(1, n + 3))
        for t in [mp.mpf(rng.uniform(0, 6.3)) for _ in range(10)] + [mp.pi, 2 * mp.pi / n]:
            Vinf = d[0] + 2 * mp.fsum(d[k] * mp.cos(k * t) for k in range(1, n))
            rhs = mp.fsum(D[j] * S(j, t) for j in range(1, n + 3))
            ok &= abs(Vinf - rhs) < mp.mpf(10) ** -35 * (1 + abs(Vinf)) and Vinf >= D[1] * (1 - mp.mpf(10) ** -30)
report('(L6) Theorem A sequence: D_m = (2/n)(cosh tau - 1) (n>=3), D_n = 1/n, D_j = 0 (j>n), V_inf = sum D_j S_j >= D_1 [MP]', ok)

print()
print('FAILED CHECKS:', FAILS if FAILS else 'none')
sys.exit(1 if FAILS else 0)
