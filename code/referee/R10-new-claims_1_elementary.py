#!/usr/bin/env python3
"""R10-new-claims, part 1: Proposition prop:elementary (Section 5.4) and the remark after it.

EXACT checks (sympy / fractions):
  (1) the closed formula for g_k and the closed formula for g_k - g_{k+1} are polynomial
      identities in N, k, lambda (after clearing denominators);
  (2) identity (eq:IF) as an identity of trigonometric polynomials, N <= 6, symbolic lambda;
  (3) (eq:QT): Q_j = (j+1) T_{m-j}^{j+1} for m <= 12;
  (4) q >= 0 and r >= 0 for all 0 <= k < N <= 400 (integers), as claimed in the proof;
  (5) the chain g_0 >= g_1 >= ... >= g_N > 0 from the DEFINITION of g_k (not from the closed
      formula), exact rationals, N <= 30, lambda in a list of rationals > 1 (also close to 1);
  (6) the remark: j!^2 Q_j = (d/dz1 d/dz2)^j u^2 at z1 = e^{i theta/2}, z2 = e^{-i theta/2}, m <= 7.
NUMERICAL checks (double precision, mpmath for a few):
  (7) T(theta) >= T(0) cos(theta/2)^(2N(N+lambda)/(lambda-1)) on a grid, many (N, lambda);
  (8) Q_j(theta) >= Q_j(0) cos(theta/2)^(2n(m-j)/j), 1 <= j < m <= 40;
  (9) monotonicity of cos(theta/2)^(-2/rho) T(theta) on [0, pi).
"""
import sys
import time
from fractions import Fraction as Fr
from math import comb, factorial

import numpy as np
import sympy as sp

t0 = time.time()
ok_all = True


def report(name, ok, extra=""):
    global ok_all
    ok_all = ok_all and bool(ok)
    print(f"[{'PASS' if ok else 'FAIL'}] {name} {extra}")


# ---------------------------------------------------------------- (1) closed formulas
N, k, lam = sp.symbols('N k lambda')
rho = (lam - 1) / (N * (N + lam))
R = (N - k) * (N + k + lam) / ((N - k + lam) * (N + k + 1))          # A_{k+1}/A_k
gk_def = 1 - R - rho * (k + (k + 1) * R)                              # g_k / A_k from the definition
gk_claim = (N + k + 1 + rho * k * (2 * k**2 + 2 * k - N)) / ((N - k + lam) * (N + k + 1))
d1 = sp.simplify(sp.together(gk_def - gk_claim))
report("(1a) closed formula for g_k is an identity", d1 == 0, f"difference = {d1}")

gk1_claim = gk_claim.subs(k, k + 1)                                   # g_{k+1}/A_{k+1}
diff_def = gk_def - R * gk1_claim                                     # (g_k - g_{k+1})/A_k
l = N - k
r_ = l**3 + k * l**2 - (2 * k + 1) * l + k * (k + 1) * (2 * k + 1)
q_ = N**2 - (3 * k + 1) * N + k * (2 * k + 1) * (k + 2)
diff_claim = 2 * (k + 1) * rho * (r_ + (lam - 1) * q_) / (
    (N - k + lam) * (N + k + 1) * (N - k - 1 + lam) * (N + k + 2))
d2 = sp.simplify(sp.together(diff_def - diff_claim))
report("(1b) closed formula for g_k - g_{k+1} is an identity", d2 == 0, f"difference = {d2}")
# the same with the definition of g_{k+1} instead of its closed formula
R1 = R.subs(k, k + 1)
gk1_def = 1 - R1 - rho * ((k + 1) + (k + 2) * R1)
d3 = sp.simplify(sp.together(gk_def - R * gk1_def - diff_claim))
report("(1c) the same, with g_{k+1} taken from the definition", d3 == 0, f"difference = {d3}")
# g_N = A_N (N+1)/(N+lambda)
d4 = sp.simplify(gk_claim.subs(k, N) - (N + 1) / (N + lam))
report("(1d) g_N = A_N (N+1)/(N+lambda)", d4 == 0)
# discriminant of q as polynomial in N
disc = sp.expand((3 * k + 1)**2 - 4 * k * (2 * k + 1) * (k + 2) - (1 - 2 * k - 11 * k**2 - 8 * k**3))
report("(1e) discriminant of q is 1-2k-11k^2-8k^3", disc == 0)


# ---------------------------------------------------------------- helpers with exact numbers
def poch(a, s):
    out = Fr(1) if not isinstance(a, sp.Basic) else sp.Integer(1)
    for i in range(s):
        out = out * (a + i)
    return out


def A_coeffs(Nn, lm):
    """A_k, k = 0..N+1 (A_{N+1} = 0), exact."""
    A = [poch(lm + 1, Nn - kk) / factorial(Nn - kk) * poch(lm, Nn + kk) / factorial(Nn + kk)
         for kk in range(Nn + 1)]
    A.append(0 * A[0])
    return A


# ---------------------------------------------------------------- (2) identity (eq:IF)
th = sp.symbols('theta', real=True)
ok = True
for Nn in range(1, 7):
    A = A_coeffs(Nn, lam)
    rh = (lam - 1) / (Nn * (Nn + lam))
    T = A[0] + 2 * sum(A[kk] * sp.cos(kk * th) for kk in range(1, Nn + 1))
    g = [A[kk] - A[kk + 1] - rh * (kk * A[kk] + (kk + 1) * A[kk + 1]) for kk in range(Nn + 1)]
    lhs = rh * sp.cos(th / 2) * sp.diff(T, th) + sp.sin(th / 2) * T
    rhs = sum(g[kk] * sp.sin((kk + sp.Rational(1, 2)) * th) for kk in range(Nn + 1))
    e = sp.simplify(sp.expand(sp.expand_trig(sp.expand((lhs - rhs).subs(th, 2 * sp.Symbol('x'))))))
    ok = ok and (e == 0)
report("(2) identity (eq:IF), N = 1..6, symbolic lambda", ok)

# ---------------------------------------------------------------- (3) (eq:QT)
ok = True
for m in range(1, 13):
    n = m + 1
    for j in range(0, m + 1):
        Nn, lm = m - j, Fr(j + 1)
        A = A_coeffs(Nn, lm)
        for kk in range(0, m - j + 1):
            qc = (n - kk) * comb(m - kk, j) * comb(m + kk, j)
            ok = ok and (qc == (j + 1) * A[kk])
report("(3) Q_j = (j+1) T_{m-j}^{j+1}, m <= 12", ok)

# ---------------------------------------------------------------- (4) q >= 0, r >= 0
ok = True
minq, minr = None, None
for Nn in range(1, 401):
    for kk in range(0, Nn):
        ll = Nn - kk
        rr = ll**3 + kk * ll**2 - (2 * kk + 1) * ll + kk * (kk + 1) * (2 * kk + 1)
        qq = Nn**2 - (3 * kk + 1) * Nn + kk * (2 * kk + 1) * (kk + 2)
        ok = ok and rr >= 0 and qq >= 0
        minq = qq if minq is None else min(minq, qq)
        minr = rr if minr is None else min(minr, rr)
report("(4) q >= 0 and r >= 0 for 0 <= k < N <= 400", ok, f"(min q = {minq}, min r = {minr})")

# ---------------------------------------------------------------- (5) chain from the definition
lams = [Fr(1001, 1000), Fr(101, 100), Fr(11, 10), Fr(5, 4), Fr(3, 2), Fr(2), Fr(5, 2), Fr(3), Fr(7, 2),
        Fr(5), Fr(10), Fr(37, 3), Fr(100), Fr(10**6)]
ok = True
cnt = 0
for Nn in range(1, 31):
    for lm in lams:
        A = A_coeffs(Nn, lm)
        rh = (lm - 1) / (Nn * (Nn + lm))
        g = [A[kk] - A[kk + 1] - rh * (kk * A[kk] + (kk + 1) * A[kk + 1]) for kk in range(Nn + 1)]
        ok = ok and all(g[i] >= g[i + 1] for i in range(Nn)) and g[Nn] > 0
        ok = ok and g[Nn] == A[Nn] * (Nn + 1) / (Nn + lm)
        cnt += 1
report("(5) g_0 >= ... >= g_N > 0 from the definition, exact", ok, f"({cnt} pairs (N, lambda))")

# ---------------------------------------------------------------- (6) the remark on Laplacians
z1, z2 = sp.symbols('z1 z2')
ok = True
for m in range(1, 8):
    n = m + 1
    u = sum(z1**a * z2**(m - a) for a in range(m + 1))
    w = sp.expand(u**2)
    for j in range(0, m + 1):
        if j > 0:
            w = sp.expand(sp.diff(w, z1, z2))
        # coefficient comparison: monomial z1^(m+k-j) z2^(m-k-j)  <->  e^{i k theta}
        P = sp.Poly(w, z1, z2)
        d = {mon: c for mon, c in P.terms()}
        for kk in range(-(m - j), m - j + 1):
            c = d.pop((m + kk - j, m - kk - j), 0)
            target = factorial(j)**2 * (n - abs(kk)) * comb(m - abs(kk), j) * comb(m + abs(kk), j)
            ok = ok and (c == target)
        ok = ok and all(c == 0 for c in d.values())
report("(6) j!^2 Q_j = (d1 d2)^j u^2 on z1 = e^{i th/2}, z2 = e^{-i th/2}, m <= 7", ok)


# ---------------------------------------------------------------- (7)-(9) numerical
def T_num(Nn, lm, theta):
    """T(theta)/A_0 and T(0)/A_0 (coefficients normalised by A_0, so nothing overflows)."""
    A = [1.0]
    for kk in range(Nn):
        A.append(A[-1] * (Nn - kk) * (Nn + kk + lm) / ((Nn - kk + lm) * (Nn + kk + 1)))
    T = A[0] * np.ones_like(theta)
    for kk in range(1, Nn + 1):
        T = T + 2 * A[kk] * np.cos(kk * theta)
    assert np.all(np.isfinite(T))
    return T, sum(A) * 2 - A[0]


theta = np.linspace(0.0, np.pi, 4001)
worst = np.inf
worst_case = None
mono_ok = True
ncase = 0
for Nn in list(range(1, 41)) + [60, 100]:
    for lm in [1.0001, 1.01, 1.1, 1.5, 2.0, 2.5, 3.0, 4.0, 7.3, 15.0, 40.0, 200.0, 1e4]:
        T, T0 = T_num(Nn, lm, theta)
        expo = 2 * Nn * (Nn + lm) / (lm - 1)
        c = np.cos(theta / 2)
        bound = T0 * c**expo
        # relative margin  (T - bound)/T0 ; rounding of T is ~1e-13 * T0 for the largest N
        margin = np.min((T - bound) / T0)
        if margin < worst:
            worst, worst_case = margin, (Nn, lm)
        # monotonicity of c^(-expo) T on [0, pi): test only where c^expo is not underflowing
        sel = c**expo > 1e-6
        f = T[sel] / (T0 * c[sel]**expo)
        mono_ok = mono_ok and np.all(np.diff(f) > -1e-7 * np.maximum(1.0, f[:-1]))
        ncase += 1
report("(7) T >= T(0) cos^(2N(N+lambda)/(lambda-1)) on 4001 points of [0, pi]", worst > -1e-9,
       f"({ncase} pairs; smallest (T-bound)/T(0) = {worst:.3e} at (N, lambda) = {worst_case})")
report("(9) cos(theta/2)^(-2/rho) T(theta) nondecreasing on the grid", mono_ok)

worstQ = np.inf
wq = None
for m in range(2, 41):
    n = m + 1
    for j in range(1, m):
        co = [float((n - kk) * comb(m - kk, j) * comb(m + kk, j)) for kk in range(0, m - j + 1)]
        Q = co[0] * np.ones_like(theta)
        for kk in range(1, m - j + 1):
            Q = Q + 2 * co[kk] * np.cos(kk * theta)
        Q0 = co[0] + 2 * sum(co[1:])
        margin = np.min((Q - Q0 * np.cos(theta / 2)**(2.0 * n * (m - j) / j)) / Q0)
        if margin < worstQ:
            worstQ, wq = margin, (n, j)
report("(8) Q_j >= Q_j(0) cos^(2n(m-j)/j), 1 <= j < m <= 40", worstQ > -1e-9,
       f"(smallest relative margin = {worstQ:.3e} at (n, j) = {wq})")

# how sharp is the exponent?  the true decay exponent at theta -> 0 is -T''(0)/T(0)*... ; print a few
print("    sharpness: ratio  log(T(theta)/T(0)) / log(cos(theta/2)^(2/rho))  at theta = 0.05, 1, 2, 3:")
for (Nn, lm) in [(1, 2.0), (3, 2.0), (5, 3.0), (10, 2.0), (10, 11.0), (30, 2.0)]:
    th4 = np.array([0.05, 1.0, 2.0, 3.0])
    T, T0 = T_num(Nn, lm, th4)
    expo = 2 * Nn * (Nn + lm) / (lm - 1)
    print(f"      N={Nn:3d} lambda={lm:5.1f}: ", np.array2string(np.log(T / T0) / (expo * np.log(np.cos(th4 / 2))), precision=4))

print(f"elapsed {time.time() - t0:.1f} s")
print("ALL PASS" if ok_all else "SOME CHECK FAILED")
sys.exit(0 if ok_all else 1)
