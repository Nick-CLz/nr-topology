#!/usr/bin/env python3
"""Referee F4-topology, script 1: the family Phi and the identity between E_k and Phi_k.

Object under review: paper/main.tex, Section 8.2 ("A compact family of systems").

Parts
  A (EXACT, symbolic)   the Fourier coefficient of e^{-ik theta} of (H+|e^{i theta}-x|^2)^m is
                        (-1)^k x^k sum_l gamma_{k,l} |x|^{2l} (H+1+|x|^2)^{m-2l-k}      (first display of 8.2)
  B (EXACT, symbolic)   per point: x^k sum_l gamma |x|^{2l}(H+1+|x|^2)^{m-2l-k}
                        = rho^k (1+H+rho^2)^{m-k} * (summand of Phi_k)                   (identity (8.3))
  C (EXACT, symbolic)   the three boundary specialisations of Phi_k used in Proposition 8.2
  D (EXACT)             Newton's identities: p_1=...=p_{n-1}=0 forces e_1=...=e_{n-1}=0
  E (NUMERICAL, 400 dps) (8.3) for whole configurations, E_k computed independently by a discrete
                        Fourier transform of the function on the circle, for H in (-1, 1e10] and
                        ||x|| in [1e-8, 1e8].  (The transform sums values of size D^m, D=1+H+||x||^2,
                        to obtain numbers of size ||x||^k D^{m-k}; for H=1e10, ||x||=1e-8, k=9 this
                        cancels 162 digits, hence the working precision of 400 digits.)
  F (NUMERICAL, 50 dps)  the identity stated in the remark on explicit stability estimates (Section 9),
                        which belongs to Theorem 1.3(ii)
The script needs no input files and writes nothing.
"""
import sys
import time
import random
from fractions import Fraction

import sympy as sp
import mpmath as mp

t0 = time.time()
ok_all = True


def gamma(m, k, l):
    return sp.factorial(m) / (sp.factorial(l) * sp.factorial(l + k) * sp.factorial(m - 2 * l - k))


# ---------------------------------------------------------------- Part A
print("Part A (EXACT): Fourier coefficients of (H+|z-x|^2)^m on |z|=1 versus the gamma_{k,l} formula")
z, x, xb, H = sp.symbols('z x xb H')
for n in range(2, 11):
    m = n - 1
    # (H+1+x xb - x/z - xb z)^m * z^m = ((H+1+x xb) z - x - xb z^2)^m
    P = sp.Poly(sp.expand(((H + 1 + x * xb) * z - x - xb * z ** 2) ** m), z)
    bad = 0
    for k in range(1, m + 1):
        coeff = P.coeff_monomial(z ** (m - k))          # coefficient of z^{-k}
        formula = (-1) ** k * x ** k * sum(gamma(m, k, l) * (x * xb) ** l * (H + 1 + x * xb) ** (m - 2 * l - k)
                                          for l in range(0, (m - k) // 2 + 1))
        if sp.expand(coeff - formula) != 0:
            bad += 1
    print(f"  n={n:2d}: {m} coefficients, mismatches = {bad}")
    ok_all &= (bad == 0)

# ---------------------------------------------------------------- Part B
print("Part B (EXACT): identity (8.3), one summand, symbolic in rho, H, u=a_j, ub=conj(a_j)")
rho, u, ub = sp.symbols('rho u ub', positive=True)
Hs = sp.symbols('H')
alpha = 1 / (1 + Hs)
beta = (1 + Hs) / (1 + Hs + rho ** 2)
for n in range(2, 11):
    m = n - 1
    bad = 0
    for k in range(1, m + 1):
        lhs = (rho * u) ** k * sum(gamma(m, k, l) * (rho ** 2 * u * ub) ** l * (Hs + 1 + rho ** 2 * u * ub) ** (m - 2 * l - k)
                                   for l in range(0, (m - k) // 2 + 1))
        phi = u ** k * sum(gamma(m, k, l) * alpha ** l * (beta * (1 - beta)) ** l * (u * ub) ** l
                           * (beta + (1 - beta) * u * ub) ** (m - 2 * l - k)
                           for l in range(0, (m - k) // 2 + 1))
        rhs = rho ** k * (1 + Hs + rho ** 2) ** (m - k) * phi
        d = sp.cancel(sp.together(lhs - rhs))
        if d != 0:
            bad += 1
    print(f"  n={n:2d}: mismatches = {bad}")
    ok_all &= (bad == 0)

# ---------------------------------------------------------------- Part C
print("Part C (EXACT): boundary specialisations of the summand of Phi_k")
al, be = sp.symbols('alpha beta')
bad = 0
for n in range(2, 11):
    m = n - 1
    for k in range(1, m + 1):
        phi = u ** k * sum(gamma(m, k, l) * al ** l * (be * (1 - be)) ** l * (u * ub) ** l
                           * (be + (1 - be) * u * ub) ** (m - 2 * l - k)
                           for l in range(0, (m - k) // 2 + 1))
        b = sp.binomial(m, k)
        # beta = 1: binom(m,k) u^k  (for every alpha)
        if sp.expand(phi.subs(be, 1) - b * u ** k) != 0:
            bad += 1
        # beta = 0: binom(m,k) u^k |u|^{2(m-k)}  (for every alpha)
        if sp.expand(phi.subs(be, 0) - b * u ** k * (u * ub) ** (m - k)) != 0:
            bad += 1
        # alpha = 0: binom(m,k) u^k (beta+(1-beta)|u|^2)^{m-k}
        if sp.expand(phi.subs(al, 0) - b * u ** k * (be + (1 - be) * u * ub) ** (m - k)) != 0:
            bad += 1
print(f"  n=2..10, all k: mismatches = {bad}")
ok_all &= (bad == 0)

# ---------------------------------------------------------------- Part D
print("Part D (EXACT): Newton's identities with p_1=...=p_{n-1}=0")
bad = 0
for n in range(2, 13):
    # k e_k = sum_{i=1}^k (-1)^{i-1} e_{k-i} p_i ; put p_i = 0 for i<n and p_n = P (free)
    Psym = sp.symbols('P')
    p = {i: 0 for i in range(1, n)}
    p[n] = Psym
    e = {0: sp.Integer(1)}
    for k in range(1, n + 1):
        e[k] = sp.Rational(1, k) * sum((-1) ** (i - 1) * e[k - i] * p[i] for i in range(1, k + 1))
    if any(e[k] != 0 for k in range(1, n)):
        bad += 1
    # prod (z-a_j) = z^n + (-1)^n e_n = z^n - c with c = (-1)^{n+1} e_n = p_n/n
    c = (-1) ** (n + 1) * e[n]
    if sp.simplify(c - Psym / n) != 0:
        bad += 1
print(f"  n=2..12: failures = {bad}   (so prod(z-a_j)=z^n-c with c=p_n/n, and c=0 iff all a_j=0)")
ok_all &= (bad == 0)
# a concrete exact instance: the n-th roots of c have vanishing power sums of orders 1..n-1 (sanity)
for n in (3, 4, 6):
    w = sp.exp(2 * sp.pi * sp.I / n)
    for k in range(1, n):
        s = sp.simplify(sum(sp.expand_complex(w ** (j * k)) for j in range(n)))
        ok_all &= (s == 0)

# ---------------------------------------------------------------- Part E
print("Part E (NUMERICAL, 400 digits): (8.3) for configurations, E_k from a DFT of the function on the circle")
mp.mp.dps = 400
rng = random.Random(20261226)


def E_by_dft(xs, Hval, m):
    """(-1)^k * (coefficient of e^{-ik theta}) of theta -> sum_j (H+|e^{i theta}-x_j|^2)^m, k=1..m."""
    N = 2 * m + 3
    vals = []
    for t in range(N):
        th = 2 * mp.pi * t / N
        zc = mp.e ** (1j * th)
        vals.append(sum((Hval + abs(zc - xj) ** 2) ** m for xj in xs))
    out = []
    for k in range(1, m + 1):
        ck = sum(vals[t] * mp.e ** (1j * k * 2 * mp.pi * t / N) for t in range(N)) / N   # coeff of e^{-ik theta}
        out.append((-1) ** k * ck)
    return out


def Phi(a, alpha_, beta_, m):
    out = []
    for k in range(1, m + 1):
        s = mp.mpc(0)
        for aj in a:
            t2 = abs(aj) ** 2
            inner = mp.mpf(0)
            for l in range(0, (m - k) // 2 + 1):
                g = mp.factorial(m) / (mp.factorial(l) * mp.factorial(l + k) * mp.factorial(m - 2 * l - k))
                inner += g * alpha_ ** l * (beta_ * (1 - beta_)) ** l * t2 ** l * (beta_ + (1 - beta_) * t2) ** (m - 2 * l - k)
            s += aj ** k * inner
        out.append(s)
    return out


worst = mp.mpf(0)
count = 0
for n in range(2, 11):
    m = n - 1
    for Hval in ('-0.9', '-0.3', '0', '1e-8', '1', '1e4', '1e10'):
        for scale in ('1e-8', '1e-3', '0.3', '1', '7', '1e3', '1e8'):
            Hv = mp.mpf(Hval)
            xs = [mp.mpc(rng.gauss(0, 1), rng.gauss(0, 1)) for _ in range(n)]
            if rng.random() < 0.3:
                xs[rng.randrange(n)] = mp.mpc(0)                # a point at the centre
            nrm = mp.sqrt(sum(abs(v) ** 2 for v in xs))
            xs = [v / nrm * mp.mpf(scale) for v in xs]
            nrm = mp.sqrt(sum(abs(v) ** 2 for v in xs))
            a = [v / nrm for v in xs]
            alpha_ = 1 / (1 + Hv)
            beta_ = (1 + Hv) / (1 + Hv + nrm ** 2)
            E = E_by_dft(xs, Hv, m)
            Ph = Phi(a, alpha_, beta_, m)
            D = 1 + Hv + nrm ** 2
            for k in range(1, m + 1):
                rhs = nrm ** k * D ** (m - k) * Ph[k - 1]
                # scale for the relative error: size of the single terms (no cancellation between points)
                size = sum(abs(v) ** k for v in xs) * D ** (m - k) * mp.binomial(m, k)
                err = abs(E[k - 1] - rhs) / size
                worst = max(worst, err)
                count += 1
print(f"  {count} coefficients compared, n=2..10, H in [-0.9, 1e10], ||x|| in [1e-8, 1e8]")
print(f"  largest relative discrepancy = {mp.nstr(worst, 5)}")
# The DFT sums terms of size D^m while E_k is of size ||x||^k D^{m-k}; the worst case in the grid
# (H=1e10, ||x||=1e-8, k=9) cancels 162 of the 400 digits.
ok_all &= (worst < mp.mpf(10) ** (-200))

# ---------------------------------------------------------------- Part F
print("Part F (NUMERICAL, 50 digits): the identity in the remark on explicit stability (Section 9, after Prop. 9.3)")
# (n-|J|) sum_{i in J} r_i^{2m} + sum_{pairs in J} 2 r_i^m r_j^m V(r_i,r_j,theta_i-theta_j)
#        = 2 Re sum_k c_k E_k(x;H) sum_{i in J} r_i^{2m} e^{-ik theta_i} / f_k(r_i)
mp.mp.dps = 50


def f_rad(k, r, Hv, m):
    return sum(mp.factorial(m) / (mp.factorial(l) * mp.factorial(l + k) * mp.factorial(m - 2 * l - k))
               * r ** (2 * l + k) * (Hv + 1 + r ** 2) ** (m - 2 * l - k) for l in range(0, (m - k) // 2 + 1))


worstF = mp.mpf(0)
cntF = 0
for n in range(2, 9):
    m = n - 1
    for Hval in ('0', '0.37', '12', '1e5'):
        for trial in range(3):
            Hv = mp.mpf(Hval)
            xs = [mp.mpc(rng.gauss(0, 1), rng.gauss(0, 1)) * mp.mpf(10) ** rng.uniform(-1, 1) for _ in range(n)]
            if trial == 1:
                xs[0] = mp.mpc(0)
            if trial == 2 and n > 2:
                xs[0] = mp.mpc(0)
                xs[1] = mp.mpc(0)
            J = [j for j in range(n) if xs[j] != 0]
            r = [abs(v) for v in xs]
            th = [mp.arg(v) if v != 0 else mp.mpf(0) for v in xs]
            E = [sum(f_rad(k, r[j], Hv, m) * mp.e ** (1j * k * th[j]) for j in J) for k in range(1, m + 1)]

            def V(ri, rj, t):
                out = mp.cosh(m * mp.log(ri / rj))
                for k in range(1, m + 1):
                    Lk = mp.log((f_rad(k, ri, Hv, m) / ri ** m) / (f_rad(k, rj, Hv, m) / rj ** m))
                    out += 2 * (1 - mp.mpf(k) / n) * mp.cosh(Lk) * mp.cos(k * t)
                return out

            lhs = (n - len(J)) * sum(r[i] ** (2 * m) for i in J)
            for ii in range(len(J)):
                for jj in range(ii + 1, len(J)):
                    i, j = J[ii], J[jj]
                    lhs += 2 * r[i] ** m * r[j] ** m * V(r[i], r[j], th[i] - th[j])
            rhs = 2 * mp.re(sum((1 - mp.mpf(k) / n) * E[k - 1]
                                * sum(r[i] ** (2 * m) * mp.e ** (-1j * k * th[i]) / f_rad(k, r[i], Hv, m) for i in J)
                                for k in range(1, m + 1)))
            worstF = max(worstF, abs(lhs - rhs) / abs(lhs))
            cntF += 1
            ok_all &= (lhs > 0)
print(f"  {cntF} configurations (n=2..8, H in 0..1e5, with 0, 1 or 2 points at the centre): largest relative discrepancy = {mp.nstr(worstF, 5)}")
ok_all &= (worstF < mp.mpf(10) ** (-40))

print(f"\nRESULT: {'ALL CHECKS PASSED' if ok_all else 'SOME CHECK FAILED'}   ({time.time() - t0:.1f} s)")
sys.exit(0 if ok_all else 1)
