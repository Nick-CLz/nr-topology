#!/usr/bin/env python3
"""R9-explicit-rederive_lemma_zeros.py

Independent check of Lemma lem:zeros of paper/main.tex (Section 8).

EXACT part (sympy integers / rationals, Sturm sequences):
  (a) Jacobi identity  P_N^{(k,k)}(x) = ((x+1)/2)^N p_k((x-1)/(x+1)),  N = m-k, against sympy's own
      Jacobi polynomial (an implementation independent of the explicit formula quoted in the paper);
  (b) p_k has exactly N = m-k distinct real zeros, all in (-oo,0)  (Sturm count, exact; squarefree test);
  (c) sum of the zeros = -m(m-k)/(k+1)  (i.e. s_1(k) = m(m-k)/(k+1));
  (d) palindromic symmetry of the coefficients (b -> m-k-b);  leading coefficient binom(m,k);
  (e) h_k(0) = binom(2m, m-k);
  (f) the algebraic identity 2a/(a+x) - (2a/x - 2a^2/x^2) = 2a^3/(x^2 (a+x)).
NUMERICAL part (mpmath, 40 digits; NOT exact):
  (g) the three expressions for beta_k(y) agree:  (m-k) - h_k'/h_k  (from the exponential sum)
      and sum_i 2 a_i/(a_i + e^{2y})  (from numerically computed roots);
  (h) 2 s_1/e^{2y} - 2 s_1^2/e^{4y} <= beta_k(y) <= 2 s_1/e^{2y} on a grid of y in [-3, 12];
  (i) h_k' >= 0 on [0, oo) (grid) and h_k'(0) = 0.
"""
import sys
import time
from fractions import Fraction
from math import comb

import sympy as sp
import mpmath as mp

t0 = time.time()
x, t = sp.symbols('x t')
ok = True
nfail = 0


def check(cond, msg):
    global ok, nfail
    if not cond:
        ok = False
        nfail += 1
        if nfail <= 20:
            print("  FAIL:", msg)


def pk_coeffs(m, k):
    return [comb(m, b) * comb(m, b + k) for b in range(m - k + 1)]


# ---------------------------------------------------------------- exact part
N_JACOBI = 14      # (a) for all n <= N_JACOBI
N_STURM = 30       # (b)-(e) for all n <= N_STURM, all k
cnt_a = cnt_b = 0
for n in range(2, N_STURM + 1):
    m = n - 1
    for k in range(0, m + 1):
        N = m - k
        cf = pk_coeffs(m, k)
        P = sp.Poly(sum(c * t**b for b, c in enumerate(cf)), t, domain='ZZ')
        # (d)
        check(cf == cf[::-1], f"palindromic n={n} k={k}")
        check(cf[-1] == comb(m, k), f"leading coeff n={n} k={k}")
        # (e)
        check(sum(cf) == comb(2 * m, m - k), f"h_k(0) n={n} k={k}")
        # (c)
        if N >= 1:
            s1 = Fraction(cf[N - 1], cf[N])
            check(s1 == Fraction(m * (m - k), k + 1), f"sum of roots n={n} k={k}: {s1}")
        # (b) Sturm: number of distinct real roots in (-oo, 0) and in total
        if N >= 1:
            nneg = P.count_roots(-sp.oo, 0)
            nall = P.count_roots()
            sqf = sp.gcd(P, P.diff(t)).degree() == 0
            check(nneg == N and nall == N and sqf and cf[0] > 0,
                  f"real-rootedness n={n} k={k}: neg={nneg} all={nall} squarefree={sqf}")
            cnt_b += 1
        # (a)
        if n <= N_JACOBI:
            lhs = sp.expand(sp.jacobi(N, k, k, x))
            rhs = sp.expand(sum(c * ((x - 1) / 2)**b * ((x + 1) / 2)**(N - b) for b, c in enumerate(cf)))
            check(sp.expand(lhs - rhs) == 0, f"Jacobi identity n={n} k={k}")
            cnt_a += 1
print(f"[exact] Jacobi identity checked for {cnt_a} pairs (n<= {N_JACOBI}); "
      f"Sturm real-rootedness / sum of roots / symmetry for {cnt_b} pairs (n <= {N_STURM}).  t={time.time()-t0:.1f}s")

# a few larger n (exact Sturm), selected k
for n in (45, 64):
    m = n - 1
    for k in (0, 1, 2, m // 2, m - 2, m - 1):
        N = m - k
        cf = pk_coeffs(m, k)
        P = sp.Poly(sum(c * t**b for b, c in enumerate(cf)), t, domain='ZZ')
        nneg = P.count_roots(-sp.oo, 0)
        check(nneg == N, f"real-rootedness n={n} k={k}: neg={nneg} expected {N}")
        check(Fraction(cf[N - 1], cf[N]) == Fraction(m * (m - k), k + 1), f"sum of roots n={n} k={k}")
print(f"[exact] larger n in (45, 64), six values of k each: done.  t={time.time()-t0:.1f}s")

# (f)
a, X = sp.symbols('a X', positive=True)
check(sp.simplify(2 * a / (a + X) - (2 * a / X - 2 * a**2 / X**2) - 2 * a**3 / (X**2 * (a + X))) == 0,
      "algebraic identity (f)")
print("[exact] 2a/(a+x) - (2a/x - 2a^2/x^2) = 2a^3/(x^2(a+x))  (so the lower bound in (eq:beta) holds termwise)")

# ---------------------------------------------------------------- numerical part
mp.mp.dps = 40
worst_id = mp.mpf(0)
min_lo = mp.inf   # min of (beta - lower)/scale
min_up = mp.inf   # min of (upper - beta)/scale
min_hp = mp.inf
ys = [mp.mpf(v) / 4 for v in range(-12, 49)]          # y in [-3, 12]
for n in (3, 4, 5, 6, 8, 11, 16, 23):
    m = n - 1
    for k in range(0, m + 1):
        N = m - k
        cf = pk_coeffs(m, k)
        s1 = mp.mpf(m * (m - k)) / (k + 1)
        if N >= 1:
            roots = mp.polyroots([mp.mpf(c) for c in cf[::-1]], maxsteps=400, extraprec=600)
            avals = [-r.real for r in roots]
            check(all(abs(r.imag) < mp.mpf(10)**(-25) and r.real < 0 for r in roots), f"numeric roots n={n} k={k}")
        else:
            avals = []
        for y in ys:
            h = sum(c * mp.e**((2 * b + k - m) * y) for b, c in enumerate(cf))
            hp = sum(c * (2 * b + k - m) * mp.e**((2 * b + k - m) * y) for b, c in enumerate(cf))
            beta1 = N - hp / h
            beta2 = sum(2 * av / (av + mp.e**(2 * y)) for av in avals)
            worst_id = max(worst_id, abs(beta1 - beta2))
            E2 = mp.e**(2 * y)
            up = 2 * s1 / E2
            lo = up - 2 * s1**2 / E2**2
            scale = 1 + abs(up) + abs(lo)
            min_lo = min(min_lo, (beta1 - lo) / scale)
            min_up = min(min_up, (up - beta1) / scale)
            if y >= 0:
                min_hp = min(min_hp, hp / h)
            if y == 0:
                check(abs(hp) < mp.mpf(10)**(-30) * h, f"h_k'(0)=0 n={n} k={k}")
print(f"[mp 40 digits] max |beta(exp-sum) - beta(roots)| = {mp.nstr(worst_id, 5)}")
print(f"[mp 40 digits] min normalised (beta - lower bound) = {mp.nstr(min_lo, 5)}   (must be >= 0 up to rounding)")
print(f"[mp 40 digits] min normalised (upper bound - beta) = {mp.nstr(min_up, 5)}   (must be >= 0 up to rounding)")
print(f"[mp 40 digits] min h_k'/h_k on y in [0,12] = {mp.nstr(min_hp, 5)}   (must be >= 0)")
check(worst_id < mp.mpf(10)**(-20), "beta identity")
check(min_lo > -mp.mpf(10)**(-25), "beta lower bound")
check(min_up > -mp.mpf(10)**(-25), "beta upper bound")
check(min_hp > -mp.mpf(10)**(-25), "h_k' >= 0")

print("RESULT:", "ALL CHECKS PASSED" if ok else f"{nfail} FAILURES", f"  total time {time.time()-t0:.1f}s")
sys.exit(0 if ok else 1)
