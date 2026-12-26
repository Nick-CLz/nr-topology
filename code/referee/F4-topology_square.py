#!/usr/bin/env python3
"""Referee F4-topology, script 4: the boundary of the parameter square in Proposition 8.2, and the use of
Theorem 1.2 there.

On the part of the boundary of Q = [0,1]^2 that is not covered by Theorem 1.1 or by Newton's identities
(beta = 0, or alpha = 0 and 0 < beta < 1) the proof applies Proposition 3.1 with
     f_k(r) = r^k (beta + (1-beta) r^2)^{m-k},    w(r) = r^m,
and claims, with eta(r) = log(beta/r + (1-beta) r), tau = |eta(r)-eta(s)|, ell = |log(r/s)|:
   (1) f_k/w = exp((m-k) eta), so V(r,s,theta) = cosh(m ell) + 2 sum_k c_k cosh((m-k) tau) cos(k theta)
   (2) tau <= ell
   (3) for tau > 0 the function phi(nu) = cosh((m - sqrt(nu)) tau) - 1 satisfies (1.1) with strict
       inequalities, hence   W_tau(theta) := sum_{|k|<=m} c_|k| phi(k^2) e^{ik theta} > 0
   (4) therefore V > 0 for r != s.

Parts of this script
  A (EXACT, rationals)  Newton coefficients a_j = (-1)^j phi[nu_0..nu_j] at the nodes nu_i = (m-i)^2 for
                        phi(nu_i) = cosh(i tau) - 1 with e^tau rational: a_0 = 0 and a_j > 0 (1 <= j <= m),
                        n = 2..60.  (a_m > 0 is what the strict statement of Theorem 1.2 uses.)
                        Also the decomposition (4.2) for this phi, coefficient by coefficient, and
                        (NUMERICAL) the resulting lower bound W_tau >= m!^2 a_m.
  B (EXACT, Sturm)      W_tau as a polynomial in x = cos(theta) with rational coefficients has no zero in
                        [-1,1] and is positive there, n = 2..16, five rational values of e^tau.
  C (EXACT, symbolic)   the derivatives of L(nu) = (m - sqrt(nu)) tau: sign (-1)^j for j = 1..12, and the
                        signs of (-1)^j phi^(j) at sample points (40 digits)
  D (NUMERICAL, double) (1): V from the definition (3.1) of Proposition 3.1 against the formula of the proof;
                        (2): tau <= ell, with equality only for beta = 0;  tau = 0 for r s = beta/(1-beta);
                        (4): min over theta of V for random r != s, beta in [0,1);
                        the margin  mu_n = min_{tau, theta} W_tau(theta)/(cosh(m tau) - 1).
The script needs no input files and writes nothing.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import sys
import time
import math
from fractions import Fraction

import numpy as np
import sympy as sp
import mpmath as mp

t0 = time.time()
ok_all = True

# ---------------------------------------------------------------- Part A
print("Part A (EXACT): Newton coefficients of phi = cosh((m - sqrt(nu)) tau) - 1 at the nodes (m-i)^2")
qs = [Fraction(1001, 1000), Fraction(101, 100), Fraction(11, 10), Fraction(3, 2), Fraction(2), Fraction(5), Fraction(100)]
bad = 0
bad_dec = 0
tested = 0
min_ratio = None
for n in list(range(2, 31)) + [40, 50, 60]:
    m = n - 1
    nodes = [Fraction((m - i) ** 2) for i in range(m + 1)]
    for q in qs:
        vals = [(q ** i + q ** (-i)) / 2 - 1 for i in range(m + 1)]        # phi(nu_i) = cosh(i tau) - 1
        # divided differences phi[nu_0..nu_j]
        dd = vals[:]
        coef = [dd[0]]
        for j in range(1, m + 1):
            dd = [(dd[i + 1] - dd[i]) / (nodes[i + j] - nodes[i]) for i in range(m + 1 - j)]
            coef.append(dd[0])
        a = [(-1) ** j * coef[j] for j in range(m + 1)]
        tested += 1
        if a[0] != 0 or any(a[j] <= 0 for j in range(1, m + 1)):
            bad += 1
        # the decomposition (4.2), coefficient of e^{ik theta}:  c_k phi(k^2) = (1/n) sum_j j!^2 a_j (n-k) C(m-k,j) C(m+k,j)
        if n <= 30:
            for k in range(0, m + 1):
                lhs = Fraction(n - k, n) * vals[m - k]
                rhs = sum(math.factorial(j) ** 2 * a[j] * (n - k) * math.comb(m - k, j) * math.comb(m + k, j)
                          for j in range(0, m - k + 1)) / n
                if lhs != rhs:
                    bad_dec += 1
        # lower bound used for strictness: W_tau(theta) >= m!^2 a_m  (term j = m of (4.2), Q_m = n)
        if n <= 12:
            th = np.linspace(0, np.pi, 2001)
            W = float(vals[m]) * np.ones_like(th)
            for k in range(1, m + 1):
                W = W + 2 * (n - k) / n * float(vals[m - k]) * np.cos(k * th)
            lb = float(math.factorial(m) ** 2 * a[m])
            min_ratio = min(min_ratio, W.min() / lb) if min_ratio is not None else W.min() / lb
print(f"  {tested} cases (n = 2..30, 40, 50, 60; e^tau in {[str(q) for q in qs]}): a_0 = 0 and a_1..a_m > 0: failures = {bad}")
print(f"  decomposition (4.2) for this phi, all coefficients, n <= 30 (EXACT): failures = {bad_dec}")
print(f"  n <= 12: min over cases of [min_theta W_tau] / [m!^2 a_m] = {min_ratio:.6g}   (must be >= 1; NUMERICAL, double)")
ok_all &= (bad == 0) and (bad_dec == 0) and (min_ratio >= 1 - 1e-9)

# ---------------------------------------------------------------- Part B
print("Part B (EXACT, Sturm): W_tau(theta) > 0 as a polynomial in cos(theta)")
xs = sp.symbols('x')
bad = 0
tested = 0
for n in range(2, 17):
    m = n - 1
    for q in (sp.Rational(101, 100), sp.Rational(11, 10), sp.Rational(3, 2), sp.Integer(2), sp.Integer(5)):
        ch = lambda i: (q ** i + q ** (-i)) / 2
        # W = (cosh(m tau) - 1) + 2 sum_{k=1}^m c_k (cosh((m-k) tau) - 1) T_k(x)
        W = (ch(m) - 1) + 2 * sum(sp.Rational(n - k, n) * (ch(m - k) - 1) * sp.chebyshevt(k, xs) for k in range(1, m + 1))
        Pw = sp.Poly(sp.expand(W), xs, domain='QQ')
        roots_in = Pw.count_roots(-1, 1) if Pw.degree() > 0 else 0
        val0 = Pw.eval(0)
        tested += 1
        if roots_in != 0 or val0 <= 0:
            bad += 1
print(f"  {tested} cases (n = 2..16, e^tau in 101/100, 11/10, 3/2, 2, 5): failures = {bad}")
ok_all &= (bad == 0)

# ---------------------------------------------------------------- Part C
print("Part C: complete monotonicity of L(nu) = (m - sqrt(nu)) tau and of phi = cosh(L) - 1")
nu, tau, mm = sp.symbols('nu tau m', positive=True)
L = (mm - sp.sqrt(nu)) * tau
bad = 0
for j in range(1, 13):
    d = sp.simplify(sp.diff(L, nu, j) * (-1) ** j / tau * nu ** (j - sp.Rational(1, 2)))
    # (-1)^j L^(j) = tau * const_j * nu^{1/2-j} with const_j > 0
    if not (d.is_number and d > 0):
        bad += 1
print(f"  (-1)^j L^(j)(nu) = tau * c_j * nu^(1/2-j) with c_j > 0 for j = 1..12: failures = {bad}   (EXACT, symbolic)")
ok_all &= (bad == 0)
mp.mp.dps = 40
bad = 0
cnt = 0
for m_ in (1, 2, 3, 5, 8):
    for tv in ('0.001', '0.3', '2'):
        f = lambda v, m_=m_, tv=tv: mp.cosh((m_ - mp.sqrt(v)) * mp.mpf(tv)) - 1
        for frac in ('0.01', '0.3', '0.7', '0.99'):
            v0 = mp.mpf(frac) * m_ ** 2
            for j in range(0, m_ + 1):
                dj = mp.diff(f, v0, j) if j > 0 else f(v0)
                cnt += 1
                if not ((-1) ** j * dj > 0):
                    bad += 1
print(f"  (-1)^j phi^(j) > 0 on (0, m^2), 0 <= j <= m, at {cnt} sample points (NUMERICAL, 40 digits): failures = {bad}")
ok_all &= (bad == 0)

# ---------------------------------------------------------------- Part D
print("Part D (NUMERICAL, double precision)")
rng = np.random.default_rng(99)


def V_definition(n, beta, r, s, th):
    """V from (3.1) with f_k(r) = r^k (beta+(1-beta) r^2)^{m-k}, w(r) = r^m  (logarithms of f_k and w are
    formed separately, to avoid overflow)."""
    m = n - 1
    logf = lambda k, r_: k * np.log(r_) + (m - k) * np.log(beta + (1 - beta) * r_ ** 2)
    logw = lambda r_: m * np.log(r_)
    out = np.cosh(logw(r) - logw(s))                    # (w(r)/w(s) + w(s)/w(r))/2
    for k in range(1, m + 1):
        Lk = (logf(k, r) - logw(r)) - (logf(k, s) - logw(s))
        out = out + 2 * (1 - k / n) * np.cosh(Lk) * np.cos(k * th)
    return out


def V_formula(n, ell, tau_, th):
    m = n - 1
    out = np.cosh(m * ell)
    for k in range(1, m + 1):
        out = out + 2 * (1 - k / n) * np.cosh((m - k) * tau_) * np.cos(k * th)
    return out


eta = lambda beta, r: np.log(beta / r + (1 - beta) * r)
theta = np.linspace(0, np.pi, 4001)

worst_formula = 0.0
worst_tau_minus_ell = -np.inf
min_V_rel = np.inf
cases = 0
for n in list(range(2, 13)) + [16, 24, 30]:
    m = n - 1
    for trial in range(400):
        beta = [0.0, 1e-9, 1e-3, 0.5, 1 - 1e-3, 1 - 1e-9, rng.random(), rng.random()][trial % 8]
        r = 10.0 ** rng.uniform(-2, 2)
        s = 10.0 ** rng.uniform(-2, 2)
        if trial % 5 == 0:
            s = r * (1 + 10.0 ** rng.uniform(-6, -1))           # r close to s
        if trial % 7 == 0 and 0 < beta < 1:
            s = beta / (1 - beta) / r                           # eta(r) = eta(s)
        if r == s:
            continue
        ell = abs(np.log(r / s))
        if m * ell > 600:                                       # cosh would overflow
            continue
        tau_ = abs(eta(beta, r) - eta(beta, s))
        worst_tau_minus_ell = max(worst_tau_minus_ell, (tau_ - ell) / ell)
        v1 = V_definition(n, beta, r, s, theta)
        v2 = V_formula(n, ell, tau_, theta)
        worst_formula = max(worst_formula, float(np.max(np.abs(v1 - v2)) / np.cosh(m * ell)))
        # V > 0, measured against cosh(m ell) - 1  (the size of V - F_n when tau = 0)
        min_V_rel = min(min_V_rel, float(v2.min() / (np.cosh(m * ell) - 1)))
        cases += 1
print(f"  {cases} random triples (n, beta, r != s), 4001 values of theta each:")
print(f"    (1) max |V_def - V_formula| / cosh(m ell)         = {worst_formula:.3g}")
print(f"    (2) max (tau - ell)/ell                            = {worst_tau_minus_ell:.3g}   (must be <= 0 up to rounding)")
print(f"    (4) min over all cases of min_theta V/(cosh(m ell)-1) = {min_V_rel:.6g}   (must be > 0)")
ok_all &= worst_formula < 1e-9 and worst_tau_minus_ell < 1e-9 and min_V_rel > 0

# equality tau = ell exactly for beta = 0, and tau = 0 on the hyperbola r s = beta/(1-beta)
r = 10.0 ** rng.uniform(-2, 2, 1000)
s = 10.0 ** rng.uniform(-2, 2, 1000)
eq0 = np.max(np.abs(np.abs(eta(0.0, r) - eta(0.0, s)) - np.abs(np.log(r / s))))
b = rng.uniform(0.01, 0.99, 1000)
s2 = b / (1 - b) / r
tau0 = np.max(np.abs(eta(b, r) - eta(b, s2)))
strict = np.min((np.abs(np.log(r / s)) - np.abs(eta(b, r) - eta(b, s))) / np.abs(np.log(r / s)))
print(f"    beta = 0: max |tau - ell| = {eq0:.3g};   on r s = beta/(1-beta): max tau = {tau0:.3g};"
      f"   0<beta<1: min (ell - tau)/ell = {strict:.3g} (> 0)")
ok_all &= eq0 < 1e-12 and tau0 < 1e-12 and strict > 0

# the margin mu_n = inf_{tau>0} min_theta W_tau(theta)/(cosh(m tau)-1)
print("    margin of the strict inequality (3):  mu_n = min over tau in [1e-3, 20] and theta of W_tau/(cosh(m tau)-1)")
taus = np.concatenate([10.0 ** np.linspace(-3, 0, 31), np.linspace(1.05, 20, 60)])
th = np.linspace(0, np.pi, 6001)
line = []
all_pos = True
for n in (2, 3, 4, 5, 6, 8, 10, 15, 20, 30, 40):
    m = n - 1
    mu = np.inf
    at = None
    for tv in taus:
        if m * tv > 600:
            continue
        W = (np.cosh(m * tv) - 1) * np.ones_like(th)
        for k in range(1, m + 1):
            W = W + 2 * (1 - k / n) * (np.cosh((m - k) * tv) - 1) * np.cos(k * th)
        val = W.min() / (np.cosh(m * tv) - 1)
        if val < mu:
            mu, at = val, tv
    all_pos &= mu > 0
    line.append(f"n={n}: {mu:.4g} (tau={at:.3g})")
print("      " + ";  ".join(line))
ok_all &= all_pos

print(f"\nRESULT: {'ALL CHECKS PASSED' if ok_all else 'SOME CHECK FAILED'}   ({time.time() - t0:.1f} s)")
sys.exit(0 if ok_all else 1)
