#!/usr/bin/env python3
"""R10-new-claims, part 2: Theorem thm:cosine (cosine sums of functions that are completely
monotone up to order m = n-1), search for counterexamples.

EXACT:
  (1) Q_j >= 0 on [-pi, pi] for 1 <= j < m <= MSTURM, by exact root counting (Sturm) in x = cos(theta);
  (2) identity (eq:decomp) for arbitrary rational values phi(k^2), m <= 12.
NUMERICAL (double precision, relative to the value at theta = 0):
  (3) truncated powers phi(nu) = (a - nu)_+^q, a in (0, m^2]:
        q >= m+1 and q = m + 1/2 : hypotheses of the theorem hold;
        q = m                   : phi^(m) does not exist at nu = a (outside the hypotheses);
        q = m-1                 : uniform limit of admissible functions (extreme rays);
        q = m-2, m-3/2          : only m-1 monotone  -> is the order m needed?
  (4) phi(nu) = (m^2 - nu)^q, real q (singular at m^2 if q is not an integer);
  (5) functions singular at 0: m^(2s) - nu^s, cosh((m - sqrt(nu)) tau) - 1; and exp(-t nu);
  (6) the quantitative inequality after Proposition prop:elementary, and the strictness statement;
  (7) a function whose derivative of order m exists everywhere in (0, m^2) but is discontinuous
      at an interpolation node (mpmath quadrature).
"""
import sys
import time
from fractions import Fraction as Fr
from math import comb, factorial
import random

import numpy as np
import sympy as sp
import mpmath as mp

t0 = time.time()
ok_all = True
MSTURM = 22


def report(name, ok, extra=""):
    global ok_all
    ok_all = ok_all and bool(ok)
    print(f"[{'PASS' if ok else 'FAIL'}] {name} {extra}")


# ------------------------------------------------------------------ (1) Sturm
x = sp.symbols('x')
cheb = [sp.Poly(sp.chebyshevt_poly(kk, x), x, domain='ZZ') for kk in range(MSTURM + 1)]
ok = True
nzero_at_pi = 0
npoly = 0
for m in range(2, MSTURM + 1):
    n = m + 1
    for j in range(1, m):
        P = sp.Poly(0, x, domain='ZZ')
        for kk in range(0, m - j + 1):
            c = (n - kk) * comb(m - kk, j) * comb(m + kk, j)
            P = P + (c if kk == 0 else 2 * c) * cheb[kk]
        # remove the factor (x+1)^mu
        mu = 0
        xp1 = sp.Poly(x + 1, x, domain='ZZ')
        while P.eval(-1) == 0:
            P = sp.div(P, xp1, domain='ZZ')[0]
            mu += 1
        nzero_at_pi += (mu > 0)
        nroots = P.count_roots(-1, 1)
        ok = ok and (nroots == 0) and (P.eval(1) > 0) and (P.eval(-1) > 0)
        npoly += 1
report(f"(1) Q_j = (1+cos)^mu * (polynomial without zeros on [-1,1], positive), 1 <= j < m <= {MSTURM}", ok,
       f"({npoly} polynomials, {nzero_at_pi} of them vanish at theta = pi)")


# ------------------------------------------------------------------ (2) identity (eq:decomp)
def newton_a(vals, m):
    """a_j = (-1)^j phi[nu_0..nu_j] for the nodes nu_i = (m-i)^2 ; vals[k] = phi(k^2)."""
    nodes = [(m - i) ** 2 for i in range(m + 1)]
    f = [vals[m - i] for i in range(m + 1)]
    dd = [f[0]]
    cur = f[:]
    for j in range(1, m + 1):
        cur = [(cur[i + 1] - cur[i]) / (nodes[i + j] - nodes[i]) for i in range(len(cur) - 1)]
        dd.append(cur[0])
    return [(-1) ** j * dd[j] for j in range(m + 1)]


random.seed(1)
ok = True
for m in range(1, 13):
    n = m + 1
    for trial in range(5):
        vals = [Fr(random.randint(-10**6, 10**6), random.randint(1, 10**3)) for _ in range(m + 1)]
        a = newton_a(vals, m)
        for kk in range(0, m + 1):
            lhs = Fr(n - kk, n) * vals[kk]
            rhs = sum(factorial(j) ** 2 * a[j] * (n - kk) * comb(m - kk, j) * comb(m + kk, j)
                      for j in range(0, m - kk + 1)) / n
            ok = ok and (lhs == rhs)
report("(2) identity (eq:decomp) for arbitrary rational node values, m <= 12", ok)

# ------------------------------------------------------------------ numerical helpers
theta = np.linspace(0.0, np.pi, 3001)


def cos_sum(vals, n):
    """sum_{|k|<=m} (1-|k|/n) vals[k] e^{ik theta}  on the grid."""
    m = n - 1
    S = vals[0] * np.ones_like(theta)
    for kk in range(1, m + 1):
        if vals[kk] != 0.0:
            S = S + 2 * (1 - kk / n) * vals[kk] * np.cos(kk * theta)
    return S


def rel_min(vals, n):
    S = cos_sum(vals, n)
    S0 = vals[0] + 2 * sum((1 - kk / n) * vals[kk] for kk in range(1, n))
    return np.min(S) / S0


# ------------------------------------------------------------------ (3) truncated powers
print("(3) truncated powers (a - nu)_+^q : min over a (grid of 400 values in (0, m^2], plus the nodes) and theta of S/S(0)")
print("      n | q=m+3      q=m+1      q=m+1/2    q=m        q=m-1      | q=m-3/2    q=m-2")
tp_ok = True
sharp_fail = {}
for n in range(2, 15):
    m = n - 1
    agrid = sorted(set(list(np.linspace(m * m / 400.0, m * m, 400)) + [float(k * k) for k in range(1, m + 1)]
                       + [k * k + 1e-6 for k in range(0, m)] + [k * k - 1e-6 for k in range(1, m + 1)]))
    row = []
    for q in [m + 3, m + 1, m + 0.5, m, m - 1, m - 1.5, m - 2]:
        if q < 0:
            row.append(None)
            continue
        best = np.inf
        for a in agrid:
            vals = [max(a - kk * kk, 0.0) ** q if (a - kk * kk > 0 or q > 0) else 0.0 for kk in range(0, m + 1)]
            if q == 0:
                vals = [1.0 if a - kk * kk > 0 else 0.0 for kk in range(0, m + 1)]
            best = min(best, rel_min(vals, n))
        row.append(best)
    for i in range(5):
        tp_ok = tp_ok and (row[i] is None or row[i] > -1e-12)
    sharp_fail[n] = (row[5], row[6])
    print(f"     {n:2d} | " + " ".join("    --    " if v is None else f"{v:10.3e}" for v in row[:5]) + " | "
          + " ".join("    --    " if v is None else f"{v:10.3e}" for v in row[5:]))
report("(3) no negative value for q >= m-1 (tolerance 1e-12 relative to S(0))", tp_ok)
print("     (for q < m-1 the hypotheses fail; negative entries in the last two columns show that fewer "
      "than m alternating derivatives do not suffice for that n)")

# ------------------------------------------------------------------ (4) (m^2 - nu)^q
print("(4) phi = (m^2 - nu)^q : min over theta of S/S(0);  hypotheses hold iff q in {0,1,..,m-2} or q >= m-1")
pw_ok = True
for n in range(2, 13):
    m = n - 1
    out = []
    for q in [m - 1, m - 1 + 1e-3, m - 0.5, m, m + 0.5, 2 * m + 0.25, 5.0 * m]:
        vals = [float(m * m - kk * kk) ** q for kk in range(0, m + 1)]
        v = rel_min(vals, n)
        pw_ok = pw_ok and v > -1e-12
        out.append(v)
    neg = []
    for q in np.arange(0.05, m - 1, 0.05):
        if abs(q - round(q)) < 1e-9:
            continue
        vals = [float(m * m - kk * kk) ** q for kk in range(0, m + 1)]
        v = rel_min(vals, n)
        if v < -1e-12:
            neg.append((round(float(q), 2), v))
    msg = "no negative value for non-integer q < m-1 (step 0.05)" if not neg else \
        f"NEGATIVE for {len(neg)} non-integer q < m-1, e.g. q={neg[0][0]}: {neg[0][1]:.2e}; largest such q = {neg[-1][0]}"
    print(f"     n={n:2d}: q>=m-1 minima " + " ".join(f"{v:9.2e}" for v in out) + " | " + msg)
report("(4) nonnegative for all tested q >= m-1", pw_ok)

# ------------------------------------------------------------------ (5) singular at 0, heat kernel
s5_ok = True
worst5 = np.inf
for n in range(2, 15):
    m = n - 1
    for s in [0.02, 0.1, 0.3, 0.5, 0.7, 0.9, 0.99]:
        vals = [float(m) ** (2 * s) - float(kk) ** (2 * s) for kk in range(0, m + 1)]
        v = rel_min(vals, n)
        worst5 = min(worst5, v)
    for tau in [1e-3, 0.1, 0.5, 1.0, 3.0, 10.0]:
        vals = [np.cosh((m - kk) * tau) - 1.0 for kk in range(0, m + 1)]
        v = rel_min(vals, n)
        worst5 = min(worst5, v)
    for t in [1e-3, 0.03, 0.3, 1.0, 5.0]:
        vals = [np.exp(-t * kk * kk) for kk in range(0, m + 1)]
        v = rel_min(vals, n)
        worst5 = min(worst5, v)
report("(5) m^(2s)-nu^s, cosh((m-sqrt(nu))tau)-1, exp(-t nu): nonnegative", worst5 > -1e-12,
       f"(smallest S/S(0) = {worst5:.3e})")

# ------------------------------------------------------------------ (6) quantitative inequality, strictness
mp.mp.dps = 60
q6_ok = True
strict_min = []
for n in range(2, 11):
    m = n - 1
    tests = {
        "(m^2-nu)^m": [mp.mpf(m * m - kk * kk) ** m for kk in range(m + 1)],
        "(m^2-nu)^(m+1/2)": [mp.mpf(m * m - kk * kk) ** (m + mp.mpf(1) / 2) for kk in range(m + 1)],
        "exp(-nu/7)": [mp.e ** (-mp.mpf(kk * kk) / 7) for kk in range(m + 1)],
        "cosh((m-sqrt nu)/2)-1": [mp.cosh(mp.mpf(m - kk) / 2) - 1 for kk in range(m + 1)],
    }
    for name, vals in tests.items():
        a = newton_a(vals, m)
        q6_ok = q6_ok and all(aj > -mp.mpf(10) ** (-40) for aj in a)
        Q0 = [sum((n - abs(kk)) * comb(m - abs(kk), j) * comb(m + abs(kk), j) for kk in range(-(m - j), m - j + 1))
              for j in range(m + 1)]
        worst = mp.inf
        for th in [mp.pi * i / 240 for i in range(0, 241)]:
            S = vals[0] + 2 * sum((1 - mp.mpf(kk) / n) * vals[kk] * mp.cos(kk * th) for kk in range(1, m + 1))
            low = factorial(m) ** 2 * a[m] + sum(
                factorial(j) ** 2 * a[j] * Q0[j] * mp.cos(th / 2) ** (mp.mpf(2 * n * (m - j)) / j) for j in range(1, m)) / n
            worst = min(worst, (S - low) / vals[0])
            if name == "(m^2-nu)^m":
                # a_m = 1: strict positivity with the bound m!^2 (equality occurs: n = 3, theta = pi, S = 4 = 2!^2)
                q6_ok = q6_ok and S >= factorial(m) ** 2 * (1 - mp.mpf(10) ** (-40))
                if n == 3 and th == mp.pi:
                    eq_case = S
        q6_ok = q6_ok and worst > -mp.mpf(10) ** (-40)
report("(6) quantitative inequality (60 digits, 241 values of theta), n <= 10, four functions; "
       "S >= m!^2 for phi = (m^2-nu)^m", q6_ok,
       f"(n = 3, phi = (4-nu)^2, theta = pi: S = {mp.nstr(eq_case, 20)} = 2!^2, so the constant m!^2 a_m is attained)")

# ------------------------------------------------------------------ (7) m-th derivative exists but is discontinuous
# theta_0(x) = 2x + x^2 sin(1/x): differentiable on R, theta_0' = 2 + 2x sin(1/x) - cos(1/x) in [1-2|x|, 3+2|x|],
# discontinuous at 0.  With w(x) = theta_0(eps x)/eps ... we use a small amplitude so that theta_0' > 0 on the interval:
# d(nu) := (-1)^(m-1) phi^(m-1)(nu) = K - [2(nu-a) + eps (nu-a)^2 sin(1/(nu-a))],  eps = 1/(2 m^2)  =>  -d' >= 2 - eps(2|x|+1) > 0,
# phi(nu) = int_nu^{m^2} (t-nu)^(m-2)/(m-2)! d(t) dt  (m >= 2); then (-1)^j phi^(j) >= 0 for j <= m and phi^(m) is discontinuous at a.
mp.mp.dps = 30
d7_ok = True
vals_report = []
for m, a in [(2, 1), (3, 1), (3, 4), (4, 4)]:
    n = m + 1
    eps = mp.mpf(1) / (2 * m * m)
    K = 2 * (m * m - a) + eps * (m * m) ** 2 + 1

    def dfun(t, a=a, eps=eps, K=K):
        xx = t - a
        if xx == 0:
            return K
        return K - (2 * xx + eps * xx * xx * mp.sin(1 / xx))

    vals = []
    for kk in range(m + 1):
        nu = kk * kk
        pts = sorted(set([nu, m * m] + ([a] if nu < a < m * m else [])))
        if nu == m * m:
            vals.append(mp.mpf(0))
            continue
        # split the oscillatory part near a
        integrand = lambda t, nu=nu: (t - nu) ** (m - 2) / factorial(m - 2) * dfun(t)
        val = mp.mpf(0)
        for lo, hi in zip(pts[:-1], pts[1:]):
            if lo == a or hi == a:
                # geometric subdivision towards the oscillation point
                sub = [a + (hi - a) * mp.mpf(2) ** (-i) for i in range(0, 40)] if lo == a else \
                      [a - (a - lo) * mp.mpf(2) ** (-i) for i in range(0, 40)]
                sub = sorted(set(sub))
                val += mp.quad(integrand, sub)
            else:
                val += mp.quad(integrand, [lo, hi])
        vals.append(val)
    fv = [float(v) for v in vals]
    v = rel_min(fv, n)
    aj = newton_a(vals, m)
    d7_ok = d7_ok and v > -1e-10 and all(x_ > -mp.mpf(10) ** (-8) for x_ in aj)
    vals_report.append((m, a, v, float(min(aj))))
report("(7) phi with discontinuous m-th derivative at a node: sum nonnegative, all a_j >= 0", d7_ok,
       " ".join(f"[m={m_},a={a_}: min S/S(0)={v_:.3e}, min a_j={aj_:.2e}]" for m_, a_, v_, aj_ in vals_report))

print(f"elapsed {time.time() - t0:.1f} s")
print("ALL PASS" if ok_all else "SOME CHECK FAILED")
sys.exit(0 if ok_all else 1)
