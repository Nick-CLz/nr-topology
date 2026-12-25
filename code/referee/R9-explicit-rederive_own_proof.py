#!/usr/bin/env python3
"""R9-explicit-rederive_own_proof.py

The referee's own (additive) proof of Theorem thm:convex, written BEFORE reading the paper's proof, checked
step by step (mpmath 50 digits + exact Fractions for the rational side conditions).  NOT a rigorous proof by
itself: the proof is the written argument in referee/R9-explicit-rederive.md; this script tests each line.

Notation: X = e^{2 y_2}, D = y_1 - y_2 > 0, U = 1 - e^{-2D}, Q = U/X, s_1(k) = m(m-k)/(k+1),
  delta_k = int beta_k in [0, s_1(k) Q],  L_k = (m-k) D - delta_k >= 0,
  d_k^0 = c_k cosh((m-k) D) (0 <= k <= n)  -- the "ideal" sequence of Theorem A, note d_0^0 = d_0 = cosh(mD),
  e_k   = d_k^0 - d_k = c_k [cosh((m-k)D) - cosh L_k]   (1 <= k <= m),  e_0 = 0, e_m = 0.
Claims tested:
  (O1) 0 <= e_k <= c_k delta_k sinh((m-k)D) <= c_k s_1(k) Q sinh((m-k)D);
  (O2) n D_j^0 = 2q (cosh D - 1) cosh((q-1)D) + 2 sinh D sinh((q-1)D),  q = n - j   (closed form of the ideal
       second difference), and  U sinh(qD) <= n D_j^0  for q >= 2;
  (O3) D_j = D_j^0 - e_{j-1} + 2 e_j - e_{j+1} >= D_j^0 (1 - (m/X) R_j)  for 1 <= j <= m-1, where
       R_j = [j >= 2] (n-j+1)(n-j)/j + (n-j-1)(n-j-2)/(j+2);
  (O4) (exact) R_j <= R_2 = (3n^2-13n+16)/4 for 1 <= j <= m-1 (n >= 4), R_1 = (n-2)(n-3)/3 < R_2,
       m R_2 < (3/4) n^3;  hence D_j >= 0 for all j and D_1 > 0 as soon as X >= X_R9(n) := (n-1)(3n^2-13n+16)/4;
       for n = 3: R_1 = 0, so (d_k) is convex for ALL y_1 > y_2 >= 0.
"""
import sys
import time
from fractions import Fraction as Fr
from math import comb

import mpmath as mp

mp.mp.dps = 50
t0 = time.time()
ok = True
nfail = 0
TOL = mp.mpf(10)**(-38)


def check(cond, msg):
    global ok, nfail
    if not cond:
        ok = False
        nfail += 1
        if nfail <= 25:
            print("  FAIL:", msg)
    return cond


def Rj(n, j):
    r = Fr((n - j - 1) * (n - j - 2), j + 2)
    if j >= 2:
        r += Fr((n - j + 1) * (n - j), j)
    return r


# (O4) exact
for n in range(3, 3001):
    m = n - 1
    if n == 3:
        check(Rj(3, 1) == 0, "R_1 = 0 for n = 3")
        continue
    R2 = Rj(n, 2)
    check(R2 == Fr(3 * n * n - 13 * n + 16, 4), f"R_2 closed form n={n}")
    check(Rj(n, 1) == Fr((n - 2) * (n - 3), 3) < R2, f"R_1 < R_2 n={n}")
    check(m * R2 < Fr(3 * n**3, 4), f"m R_2 < 3n^3/4 n={n}")
    if n <= 300:
        prev = R2
        for j in range(3, m):
            r = Rj(n, j)
            check(r <= prev, f"R_j decreasing n={n} j={j}")
            prev = r
print(f"[exact] (O4) for 3 <= n <= 3000 (monotonicity in j for n <= 300): {'ok' if ok else 'FAILED'}  t={time.time()-t0:.1f}s")


def logp_all(n, coef, tval):
    m = n - 1
    out = []
    for k in range(m + 1):
        acc = mp.mpf(0)
        for b in range(m - k, -1, -1):
            acc = acc * tval + coef[k][b]
        out.append(mp.log(acc))
    return out


DS = [mp.mpf(v) for v in ('1e-8', '1e-5', '1e-3', '0.01', '0.05', '0.2', '0.5', '1', '1.7', '3', '6', '12', '30')]
minslack = mp.inf
wslack = None
min_o2 = mp.inf
npairs = 0
for n in [3, 4, 5, 6, 7, 8, 10, 13, 17, 24, 33, 48, 70]:
    m = n - 1
    coef = [[mp.mpf(comb(m, b) * comb(m, b + k)) for b in range(m - k + 1)] for k in range(m + 1)]
    s1 = [mp.mpf(m * (m - k)) / (k + 1) for k in range(m + 1)]
    c = [mp.mpf(n - k) / n for k in range(n + 1)]
    XR9 = mp.mpf((n - 1) * (3 * n * n - 13 * n + 16)) / 4
    Xs = [max(XR9, mp.mpf(1)), mp.mpf(3 * n**3) / 4, mp.mpf(2 * n**3), mp.mpf(50 * n**3)]
    if n == 3:
        Xs = [mp.mpf(1), mp.mpf('1.5'), mp.mpf(4), mp.mpf(54)]          # any X >= 1 (y_2 >= 0) for n = 3
    for X in Xs:
        lp2 = logp_all(n, coef, 1 / X)
        for D in DS:
            npairs += 1
            tag = f"n={n} X={mp.nstr(X,8)} D={mp.nstr(D,6)}"
            lp1 = logp_all(n, coef, mp.exp(-2 * D) / X)
            delta = [lp2[k] - lp1[k] for k in range(m + 1)]
            L = [(m - k) * D - delta[k] for k in range(m + 1)]
            U = 1 - mp.exp(-2 * D)
            Q = U / X
            d0 = [c[k] * mp.cosh((m - k) * D) for k in range(n + 1)] + [mp.mpf(0), mp.mpf(0)]
            d = [mp.cosh(m * D)] + [c[k] * mp.cosh(L[k]) for k in range(1, m + 1)] + [mp.mpf(0)] * 3
            e = [d0[k] - d[k] for k in range(n + 2)]
            check(e[0] == 0 and abs(e[m]) <= TOL and e[n] == 0, "(O1) e_0 = e_m = e_n = 0 " + tag)
            for k in range(1, m + 1):
                b1 = c[k] * delta[k] * mp.sinh((m - k) * D)
                b2 = c[k] * s1[k] * Q * mp.sinh((m - k) * D)
                check(-TOL * d0[0] <= e[k] <= b1 * (1 + TOL) + TOL * 0 and b1 <= b2 * (1 + TOL), f"(O1) k={k} " + tag)
            for j in range(1, m):
                q = n - j
                D0 = d0[j - 1] - 2 * d0[j] + d0[j + 1]
                closed = (2 * q * (mp.cosh(D) - 1) * mp.cosh((q - 1) * D) + 2 * mp.sinh(D) * mp.sinh((q - 1) * D)) / n
                check(abs(D0 - closed) <= TOL * d0[0], f"(O2) closed form j={j} " + tag)
                check(U * mp.sinh(q * D) <= n * closed * (1 + TOL), f"(O2) U sinh(qD) <= n D_j^0 j={j} " + tag)
                min_o2 = min(min_o2, n * closed / (U * mp.sinh(q * D)))
                Dj = d[j - 1] - 2 * d[j] + d[j + 1]
                check(abs(Dj - (closed - e[j - 1] + 2 * e[j] - e[j + 1])) <= TOL * d0[0], f"(O3) decomposition j={j} " + tag)
                lowb = closed * (1 - mp.mpf(m) / X * mp.mpf(Rj(n, j).numerator) / Rj(n, j).denominator)
                check(Dj >= lowb - TOL * closed, f"(O3) lower bound j={j} " + tag)
                if X >= XR9:
                    check(Dj >= 0 and (j > 1 or Dj > 0), f"D_j >= 0 j={j} " + tag)
                    r = Dj / closed
                    if r < minslack:
                        minslack = r
                        wslack = (n, j, mp.nstr(X, 8), mp.nstr(D, 6))
            # boundary indices
            Dm = d[m - 1] - 2 * d[m] + d[m + 1]
            check(Dm >= 0 and d[m] == mp.mpf(1) / n, "D_m, D_n " + tag)
    if time.time() - t0 > 140:
        print("  (time budget reached at n =", n, ")")
        break
print(f"[mp 50 digits] {npairs} pairs: (O1), (O2), (O3) hold; min n D_j^0/(U sinh qD) = {mp.nstr(min_o2,8)} (>= 1);")
print(f"   min D_j/D_j^0 over X >= X_R9(n) = {mp.nstr(minslack,8)} at (n, j, X, D) = {wslack}  (> 0 means convex)")
print("RESULT:", "ALL CHECKS PASSED" if ok else f"{nfail} FAILURES", f"  total time {time.time()-t0:.1f}s")
sys.exit(0 if ok else 1)
