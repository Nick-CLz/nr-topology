#!/usr/bin/env python3
"""A7-literature-recheck, script 1.   EXACT (integers and Fractions, no floating point).

Question (issue 2).  Are the polynomials Q_j of paper/proof.tex, eq:Q, together with the Newton reduction,
the "angular ladder" of AFTD, OP-3583 (15 December 2026)?

AFTD, blog post and Lean files Op3583AngularLadder / Op3583PlanarLadder / Op3583NewtonNonneg, dimension d = 2:
    K_0(cos t)   = |sum_{h=0}^p e^{iht}|^2 / (p+1)
    K_{k+1}      = ((p-k)^2 - A) K_k,     A = -d^2/dt^2,      0 <= k < p
    K_k(cos t)   = (k!)^2/(p+1) * Phi_t(T_n),  n = p-k,  T_n(r) = (n+k+1-r) R_{k+1}(n-r) R_{k+1}(n+r),
                   R_a(j) = prod_{h<j} (a+h)/(h+1)
    Newton nodes x_j = j (b+1-j),  b = 2p+d-3 = 2p-1,   i.e.  x_j = j(2p-j) = p^2 - (p-j)^2.
Paper:
    Q_j(t) = sum_{|k|<=m-j} (n-|k|) C(m-|k|,j) C(m+|k|,j) e^{ikt},   m = n-1,
    nodes nu_i = (m-i)^2,  products prod_{i<j} (nu_i - k^2) = j!^2 C(m-k,j) C(m+k,j).
"""
from fractions import Fraction as F
from math import comb, factorial
import random

PMAX = 45


def R(a, j):
    r = F(1)
    for h in range(j):
        r = r * (a + h) / (h + 1)
    return r


def c(a, b):                      # binomial that vanishes for b > a >= 0
    return comb(a, b) if a >= b else 0


fails = {"recursion=eqQ": 0, "closed form=eqQ": 0, "newton nodes": 0, "newton product": 0}
count = 0
for p in range(1, PMAX + 1):
    m, n = p, p + 1
    K = [F(p + 1 - r, p + 1) for r in range(p + 1)]            # Fourier coefficients of K_0
    nodes = [j * (2 * p - j) for j in range(p + 1)]
    if any(nodes[j] != p * p - (m - j) ** 2 for j in range(p + 1)):
        fails["newton nodes"] += 1
    for j in range(p + 1):
        for r in range(p + 1):
            q = (n - r) * c(m - r, j) * c(m + r, j)            # eq:Q
            if K[r] != F(factorial(j) ** 2 * q, p + 1):
                fails["recursion=eqQ"] += 1
            if r <= p - j:
                N = p - j
                T = (N + j + 1 - r) * R(j + 1, N - r) * R(j + 1, N + r)
                if T != q:
                    fails["closed form=eqQ"] += 1
            # Newton basis product at the AFTD node with index i = p - r, that is x = p^2 - r^2
            prod = 1
            for l in range(j):
                prod *= nodes[p - r] - nodes[l]
            if prod != factorial(j) ** 2 * c(m - r, j) * c(m + r, j):
                fails["newton product"] += 1
            count += 1
        if j < p:                                              # one step of the recursion
            K = [((p - j) ** 2 - r * r) * K[r] for r in range(p + 1)]
print(f"[1] AFTD ladder versus eq:Q, all p <= {PMAX}, all j, all frequencies: {count} coefficients, failures {fails}")

# --- negative control: a wrong shift of the ladder must be detected
p = 7
K = [F(p + 1 - r, p + 1) for r in range(p + 1)]
K = [((p - 1) ** 2 - r * r) * K[r] for r in range(p + 1)]
bad = sum(K[r] != F((p + 1 - r) * c(p - r, 1) * c(p + r, 1), p + 1) for r in range(p + 1))
print(f"[control] recursion started with (p-1)^2 instead of p^2: {bad} of {p+1} coefficients differ (must be > 0)")

# --- the reduction itself: eq:decomp is the Newton expansion; exact test with phi(nu) = 1/(nu+s) and phi = (m^2-nu)^l
random.seed(1)


def divided(xs, fs):
    t = list(fs)
    out = [t[0]]
    for o in range(1, len(xs)):
        t = [(t[i + 1] - t[i]) / (xs[i + o] - xs[i]) for i in range(len(t) - 1)]
        out.append(t[0])
    return out


err = neg = tests = 0
for m in range(1, 16):
    n = m + 1
    nu = [F((m - i) ** 2) for i in range(m + 1)]
    phis = [lambda v, s=F(random.randint(1, 50), random.randint(1, 9)): 1 / (v + s) for _ in range(3)]
    phis += [lambda v, l=l: (m * m - v) ** l for l in (1, 2, 5, 11)]
    for phi in phis:
        dd = divided(nu, [phi(v) for v in nu])
        a = [(-1) ** j * dd[j] for j in range(m + 1)]
        neg += sum(x < 0 for x in a)
        for k in range(m + 1):
            lhs = F(n - k, n) * phi(F(k * k))
            rhs = sum(factorial(j) ** 2 * a[j] * (n - k) * c(m - k, j) * c(m + k, j) for j in range(m + 1)) / n
            err += lhs != rhs
            tests += 1
print(f"[2] eq:decomp (Newton expansion) exact for 1/(nu+s) and (m^2-nu)^l, m <= 15: {tests} coefficients, "
      f"failures {err}, negative a_j {neg}")
ok = not any(fails.values()) and bad > 0 and err == 0 and neg == 0
print("RESULT:", "PASS - eq:Q is the AFTD ladder up to the factor (j!)^2/(p+1), with the same Newton nodes" if ok else "FAIL")
