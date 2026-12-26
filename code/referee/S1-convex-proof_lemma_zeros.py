#!/usr/bin/env python3
"""Referee S1-convex-proof: checks of Lemma lem:zeros (paper/main.tex, Section 8).

  p_k(t) = sum_{b=0}^{m-k} C(m,b) C(m,b+k) t^b,   h_k(y) = e^{-(m-k)y} p_k(e^{2y}),   s_1(k) = m(m-k)/(k+1).

EXACT checks (integers / Fractions / sympy over QQ):
  Z1  the explicit Jacobi formula quoted from Szego (4.3.2), with alpha = beta = k, N = m-k, against sympy's
      independent implementation jacobi(N, k, k, x); and  P_N^{(k,k)}(x) = ((x+1)/2)^N p_k((x-1)/(x+1)).
  Z2  p_k has exactly m-k distinct zeros in (-oo, 0) (Sturm sequences, squarefree test), and p_k(0) > 0.
  Z3  sum of the a_{k,i} = [t^{N-1}] p_k / [t^N] p_k = m(m-k)/(k+1); leading coefficient C(m,k); p_k palindromic.
  Z4  eq:beta, the two bounds, at exact rational x = e^{2y} (both x < 1 and x > 1):
      beta_k = 2 sum_b coef_b (m-k-b) x^b / p_k(x),   2 s_1/x - 2 s_1^2/x^2 <= beta_k <= 2 s_1/x,   beta_k >= 0.
  Z5  h_k' >= 0 on [0, oo): with x = 1 + a the polynomial sum_b coef_b (2b-(m-k)) x^b has only nonnegative
      coefficients in a (certificate), and it vanishes at x = 1.
  Z6  integral of the upper bound: int_{y2}^{y1} 2 s_1 e^{-2y} dy = s_1 U / X (sympy).
HIGH-PRECISION checks (mpmath, 60 digits; numerical evidence only):
  Z7  eq:beta, the identity: (m-k) - h_k'/h_k = sum_i 2 a_i/(a_i + e^{2y}) with the a_i from polyroots, y of
      both signs; and h_k(y) = C(m,k) prod_i (e^y + a_i e^{-y}).
"""
import os
import random
import sys
import time
from fractions import Fraction as Fr
from math import comb

import mpmath as mp
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..'))

FAIL = []


def check(name, ok, extra=""):
    print(f"  [{'ok' if ok else 'FAIL'}] {name}{(' -- ' + extra) if extra else ''}")
    if not ok:
        FAIL.append(name)


def pk(m, k):
    return [comb(m, b) * comb(m, b + k) for b in range(m - k + 1)]


def main():
    t0 = time.time()
    x, t = sp.symbols('x t')

    print("Z1  Jacobi formula (Szego (4.3.2) with alpha=beta=k) vs sympy.jacobi, and the substitution")
    bad1 = bad2 = cnt = 0
    for m in range(1, 13):
        for k in range(0, m + 1):
            N = m - k
            cnt += 1
            szego = sum(sp.binomial(N + k, N - v) * sp.binomial(N + k, v)
                        * ((x - 1) / 2)**v * ((x + 1) / 2)**(N - v) for v in range(N + 1))
            if sp.expand(szego - sp.jacobi(N, k, k, x)) != 0:
                bad1 += 1
            pkt = sum(c * t**b for b, c in enumerate(pk(m, k)))
            sub = sp.expand(sp.cancel(((x + 1) / 2)**N * pkt.subs(t, (x - 1) / (x + 1))))
            if sp.expand(sub - sp.expand(szego)) != 0:
                bad2 += 1
    check(f"sum formula == sympy jacobi(N,k,k,x), 1 <= m <= 12, all k ({cnt} cases)", bad1 == 0, f"violations {bad1}")
    check("((x+1)/2)^N p_k((x-1)/(x+1)) == the same polynomial", bad2 == 0, f"violations {bad2}")

    print("Z2  real negative simple zeros (Sturm), m <= 34")
    bad = cnt = 0
    for m in range(1, 35):
        for k in range(0, m + 1):
            N = m - k
            P = sp.Poly(list(reversed(pk(m, k))), t, domain='ZZ')
            cnt += 1
            if N == 0:
                if P.degree() != 0:
                    bad += 1
                continue
            if P.degree() != N or P.eval(0) <= 0:
                bad += 1
                continue
            if sp.gcd(P, P.diff(t)).degree() != 0:        # squarefree <=> distinct zeros
                bad += 1
                continue
            if P.count_roots(-sp.oo, 0) != N:              # number of distinct real roots in (-oo, 0]
                bad += 1
    check(f"p_k squarefree with exactly m-k zeros in (-oo,0), p_k(0) > 0; {cnt} pairs (m,k)", bad == 0,
          f"violations {bad}; t = {time.time() - t0:.1f}s")

    print("Z3  coefficient facts, m <= 400")
    bad = 0
    for m in range(1, 401):
        for k in range(0, m + 1):
            N = m - k
            lead = comb(m, N) * comb(m, m)
            if lead != comb(m, k):
                bad += 1
            if N >= 1:
                sub = comb(m, N - 1) * comb(m, N - 1 + k)
                if Fr(sub, lead) != Fr(m * (m - k), k + 1):
                    bad += 1
                if sub != comb(m, k + 1) * comb(m, m - 1):       # the paper's expression of the numerator
                    bad += 1
            if m <= 60:
                cf = pk(m, k)
                if cf != cf[::-1]:
                    bad += 1
    check("leading coeff C(m,k); s_1(k) = m(m-k)/(k+1); palindromic (m <= 60)", bad == 0, f"violations {bad}")

    print("Z4  bounds of eq:beta at exact rational x = e^{2y}")
    random.seed(20261226)
    xs = [Fr(1, 10**12), Fr(1, 10**6), Fr(1, 1000), Fr(1, 7), Fr(1, 2), Fr(999, 1000), Fr(1), Fr(1001, 1000),
          Fr(3, 2), Fr(2), Fr(9), Fr(26), Fr(115, 2), Fr(182), Fr(10**4), Fr(10**8), Fr(10**12)]
    xs += [Fr(random.randint(1, 10**6), random.randint(1, 10**4)) for _ in range(12)]
    bad = cnt = 0
    tight_up = None
    tight_lo = None
    for m in list(range(1, 31)) + [45, 60]:
        for k in range(0, m + 1):
            N = m - k
            cf = pk(m, k)
            s1 = Fr(m * (m - k), k + 1)
            for X in xs:
                pw = [Fr(1)]
                for _ in range(N):
                    pw.append(pw[-1] * X)
                den = sum(c * pw[b] for b, c in enumerate(cf))
                num = 2 * sum(c * (N - b) * pw[b] for b, c in enumerate(cf))
                beta = num / den
                up = 2 * s1 / X
                lo = 2 * s1 / X - 2 * s1 * s1 / (X * X)
                cnt += 1
                if not (lo <= beta <= up) or beta < 0:
                    bad += 1
                if k < m:
                    if not (beta < up) or not beta > 0:
                        bad += 1
                    r = beta / up
                    if tight_up is None or r > tight_up[0]:
                        tight_up = (r, m, k, X)
    check(f"lower <= beta_k <= upper, beta_k >= 0 (strict for k < m); {cnt} triples (m,k,x)", bad == 0,
          f"violations {bad}; largest beta/upper = {float(tight_up[0]):.12f} at (m,k,x) = "
          f"({tight_up[1]},{tight_up[2]},{float(tight_up[3]):.3g}); t = {time.time() - t0:.1f}s")

    print("Z5  h_k' >= 0 on [0,oo): shift certificate")
    a = sp.symbols('a')
    bad = 0
    for m in range(1, 41):
        for k in range(0, m + 1):
            N = m - k
            cf = pk(m, k)
            if sum(c * (2 * b - N) for b, c in enumerate(cf)) != 0:
                bad += 1
            # coefficients of sum_b c_b (2b-N) (1+a)^b in powers of a, by exact integer arithmetic
            co = [0] * (N + 1)
            for b, c in enumerate(cf):
                wgt = c * (2 * b - N)
                if wgt == 0:
                    continue
                for i in range(b + 1):
                    co[i] += wgt * comb(b, i)
            if any(v < 0 for v in co):
                bad += 1
            if N >= 1 and not any(v > 0 for v in co):
                bad += 1
    check("sum_b c_b (2b-(m-k)) (1+a)^b has coefficients >= 0 (and one > 0 if k < m), m <= 40", bad == 0,
          f"violations {bad}")

    print("Z6  integral of the upper bound")
    y, y1, y2, s = sp.symbols('y y1 y2 s', real=True)
    integ = sp.integrate(2 * s * sp.exp(-2 * y), (y, y2, y1))
    target = s * (1 - sp.exp(-2 * (y1 - y2))) / sp.exp(2 * y2)
    check("int_{y2}^{y1} 2 s e^{-2y} dy = s (1-e^{-2D}) / e^{2 y2}", sp.simplify(integ - target) == 0)

    print("Z7  eq:beta identity and the product formula (mpmath, 60 digits, NUMERICAL)")
    mp.mp.dps = 60
    worst = mp.mpf(0)
    worst_prod = mp.mpf(0)
    worst_sum = mp.mpf(0)
    cnt = 0
    rng = random.Random(7)
    for m in (2, 3, 4, 5, 7, 9, 12, 16):
        for k in range(0, m + 1):
            N = m - k
            cf = pk(m, k)
            if N == 0:
                roots = []
            else:
                roots = mp.polyroots([mp.mpf(c) for c in reversed(cf)], maxsteps=500, extraprec=400)
            if any(abs(mp.im(r)) > mp.mpf(10)**(-40) or mp.re(r) >= 0 for r in roots):
                FAIL.append("Z7 roots not real negative")
            aa = [-mp.re(r) for r in roots]
            if N >= 1:
                worst_sum = max(worst_sum, abs(sum(aa) - mp.mpf(m * (m - k)) / (k + 1)) / sum(aa))
            for _ in range(6):
                yy = mp.mpf(rng.uniform(-4, 6))
                h = sum(c * mp.exp((2 * b - N) * yy) for b, c in enumerate(cf))
                hp = sum(c * (2 * b - N) * mp.exp((2 * b - N) * yy) for b, c in enumerate(cf))
                lhs = N - hp / h
                rhs = sum(2 * ai / (ai + mp.exp(2 * yy)) for ai in aa)
                worst = max(worst, abs(lhs - rhs) / (1 + abs(lhs)))
                prod = mp.mpf(comb(m, k))
                for ai in aa:
                    prod *= mp.exp(yy) + ai * mp.exp(-yy)
                worst_prod = max(worst_prod, abs(prod - h) / h)
                cnt += 1
    check(f"identity eq:beta, {cnt} samples", worst < mp.mpf(10)**(-35), f"max rel. error {mp.nstr(worst, 3)}")
    check("h_k = C(m,k) prod (e^y + a_i e^{-y})", worst_prod < mp.mpf(10)**(-35),
          f"max rel. error {mp.nstr(worst_prod, 3)}")
    check("sum a_i = s_1(k) from the numerical roots", worst_sum < mp.mpf(10)**(-35),
          f"max rel. error {mp.nstr(worst_sum, 3)}")

    print(f"\ntotal time {time.time() - t0:.1f}s")
    print("ALL LEMMA CHECKS PASS" if not FAIL else f"FAILED: {FAIL}")
    return 0 if not FAIL else 1


if __name__ == "__main__":
    sys.exit(main())
