#!/usr/bin/env python3
"""R9-explicit-rederive_exact_rational.py

EXACT (python Fractions, no floating point) verification of the conclusion of Theorem thm:convex of
paper/main.tex on a family of rational test points, including the boundary X = e^{2 y_2} = 2 n^3.

If X = e^{2 y_2} and sigma = e^{-D} (D = y_1 - y_2) are rational, then, with t_2 = 1/X, t_1 = sigma^2/X and
p_k(t) = sum_b C(m,b) C(m,b+k) t^b (palindromic, so h_k(y) = e^{(m-k) y} p_k(e^{-2y})),
    R_k := h_k(y_1)/h_k(y_2) = sigma^{-(m-k)} p_k(t_1)/p_k(t_2)        is rational,
    u_k  = cosh L_k = (R_k + 1/R_k)/2,   d_0 = cosh(mD) = (sigma^m + sigma^{-m})/2      are rational,
hence every second difference D_j is an exact rational number.  We check, exactly:
  (1) R_k >= 1 (i.e. L_k >= 0) and R_{j-1} >= R_{j+1} (i.e. g_j >= 0);
  (2) u_{j-1} - 2 u_j + u_{j+1} >= 0 for 1 <= j <= m-1                       (Step 2 of the paper's proof);
  (3) the decomposition of D_j used in Step 3 (identity), D_j >= 0 for all j >= 1, D_1 > 0;
  (4) V_0 = d_0 + 2 sum d_k cos(k theta) >= D_1 and V_0 = sum_j D_j S_j(theta) (Lemma lem:convex) at the
      angles theta in {0, pi/3, pi/2, 2pi/3, pi}, where all cosines are rational.
The same is repeated for smaller X (not covered by the paper) in order to see exactly where things stop:
  X = (3/4) n^3  and  X = X_R9(n) := (n-1)(3n^2-13n+16)/4  (the threshold of the referee's own proof, see report).
"""
import sys
import time
from fractions import Fraction as Fr
from math import comb

t0 = time.time()
ok = True
nfail = 0


def check(cond, msg):
    global ok, nfail
    if not cond:
        ok = False
        nfail += 1
        if nfail <= 25:
            print("  FAIL:", msg)
    return cond


COS = {  # theta -> function k -> cos(k theta), exact
    '0': lambda k: Fr(1),
    'pi/3': lambda k: [Fr(1), Fr(1, 2), Fr(-1, 2), Fr(-1), Fr(-1, 2), Fr(1, 2)][k % 6],
    'pi/2': lambda k: [Fr(1), Fr(0), Fr(-1), Fr(0)][k % 4],
    '2pi/3': lambda k: [Fr(1), Fr(-1, 2), Fr(-1, 2)][k % 3],
    'pi': lambda k: Fr(1) if k % 2 == 0 else Fr(-1),
}


def second_differences(n, X, sigma):
    """exact rationals: returns (R, u, d, Dj) with Dj[j] for j = 1..n+1 (index 0 unused)."""
    m = n - 1
    t2 = Fr(1) / X
    t1 = sigma * sigma / X
    R = []
    for k in range(m + 1):
        N = m - k
        cf = [comb(m, b) * comb(m, b + k) for b in range(N + 1)]
        p1 = sum(c * t1**b for b, c in enumerate(cf))
        p2 = sum(c * t2**b for b, c in enumerate(cf))
        R.append(sigma**(-N) * p1 / p2)
    u = [(r + 1 / r) / 2 for r in R]
    d = [Fr(0)] * (n + 3)
    d[0] = (sigma**m + sigma**(-m)) / 2
    for k in range(1, m + 1):
        d[k] = Fr(n - k, n) * u[k]
    Dj = [None] + [d[j - 1] - 2 * d[j] + d[j + 1] for j in range(1, n + 2)]
    return R, u, d, Dj


def run(n, X, sigma, label, expect=True):
    """returns dict of booleans; if expect, failures are counted as errors."""
    m = n - 1
    R, u, d, Dj = second_differences(n, X, sigma)
    res = {}
    res['L>=0'] = all(r >= 1 for r in R)
    res['g>=0'] = all(R[j - 1] >= R[j + 1] for j in range(1, m))
    res['u convex'] = all(u[j - 1] - 2 * u[j] + u[j + 1] >= 0 for j in range(1, m))
    # Step 3 decomposition identities
    c = [Fr(n - k, n) for k in range(n + 1)]
    idok = True
    for j in range(2, m):
        idok &= (Dj[j] == c[j] * (u[j - 1] - 2 * u[j] + u[j + 1]) + Fr(1, n) * (u[j - 1] - u[j + 1]))
    idok &= (Dj[1] == (d[0] - u[0]) + c[1] * (u[0] - 2 * u[1] + u[2]) + Fr(1, n) * (u[0] - u[2]))
    idok &= (Dj[m] == Fr(2, n) * (u[m - 1] - 1))
    idok &= (Dj[n] == Fr(1, n)) and (Dj[n + 1] == 0)
    res['step3 identities'] = idok
    res['d0>u0'] = d[0] > u[0]
    res['D_j>=0'] = all(Dj[j] >= 0 for j in range(1, n + 2))
    res['D_1>0'] = Dj[1] > 0
    vok = True
    for name, cs in COS.items():
        V = d[0] + 2 * sum(d[k] * cs(k) for k in range(1, m + 1))
        # S_j(theta) = sum_{|i|<j} (j-|i|) cos(i theta)
        S = [None] + [j + 2 * sum((j - i) * cs(i) for i in range(1, j)) for j in range(1, n + 1)]
        vok &= (V == sum(Dj[j] * S[j] for j in range(1, n + 1)))
        if res['D_j>=0']:
            vok &= (V >= Dj[1])
    res['V identity & V>=D_1'] = vok
    if expect:
        for key, val in res.items():
            check(val, f"{label}: n={n} X={X} sigma={sigma}: {key}")
    return res, Dj


SIGMAS = [Fr(10**9 - 1, 10**9), Fr(999, 1000), Fr(99, 100), Fr(19, 20), Fr(9, 10), Fr(4, 5), Fr(2, 3), Fr(1, 2),
          Fr(3, 8), Fr(1, 3), Fr(1, 10), Fr(1, 1000), Fr(1, 10**9)]

# ------------------------------------------------------------------ the theorem: X = 2 n^3 and above
cnt = 0
minratio = None
for n in list(range(3, 31)) + [36, 44]:
    for X in (Fr(2 * n**3), Fr(2 * n**3) + Fr(1, 10**6), Fr(3 * n**3), Fr(20 * n**3)):
        for s in SIGMAS:
            res, Dj = run(n, X, s, "thm:convex")
            cnt += 1
    if time.time() - t0 > 100:
        print("  (time budget: stopping the first loop at n =", n, ")")
        break
print(f"[exact] Theorem thm:convex, X in {{2n^3, 2n^3+1e-6, 3n^3, 20n^3}}, 13 rational values of e^(-D) in "
      f"[1e-9, 1-1e-9]: {cnt} test points, all conclusions hold exactly: {ok}.   t={time.time()-t0:.1f}s")

# ------------------------------------------------------------------ below the paper's threshold
print("[exact] below the paper's threshold (not claimed in the paper; referee's bonus question):")
for label, Xfun in (("X = (3/4) n^3", lambda n: Fr(3 * n**3, 4)),
                    ("X = (n-1)(3n^2-13n+16)/4", lambda n: Fr((n - 1) * (3 * n * n - 13 * n + 16), 4))):
    allD = True
    allU = True
    firstU = None
    cnt2 = 0
    for n in range(4, 25):
        X = Xfun(n)
        if X < 1:
            continue
        for s in SIGMAS:
            res, Dj = run(n, X, s, label, expect=False)
            cnt2 += 1
            allD &= res['D_j>=0'] and res['D_1>0'] and res['V identity & V>=D_1']
            if not res['u convex']:
                allU = False
                if firstU is None:
                    firstU = (n, s)
    print(f"   {label}: {cnt2} points, n = 4..24:  D_j >= 0 for all j and V_0 >= D_1 > 0: {allD};"
          f"   u_k convex (paper's Step 2): {allU}" + (f" (first failure n={firstU[0]}, e^-D={firstU[1]})" if firstU else ""))
    check(allD, f"{label}: referee's own threshold claim")

print("RESULT:", "ALL CHECKS PASSED" if ok else f"{nfail} FAILURES", f"  total time {time.time()-t0:.1f}s")
sys.exit(0 if ok else 1)
