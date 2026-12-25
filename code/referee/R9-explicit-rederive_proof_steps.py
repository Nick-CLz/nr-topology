#!/usr/bin/env python3
"""R9-explicit-rederive_proof_steps.py

Line-by-line numerical verification (mpmath, 60 significant digits; NOT interval arithmetic, NOT exact) of every
displayed inequality in the paper's proof of Theorem thm:convex (paper/main.tex, Section 8), on a grid of
(n, X = e^{2 y_2}, D = y_1 - y_2) that includes the boundary X = 2 n^3 and both sides of the case split D = 1.

Quantities (paper's notation):
  delta_k = int_{y_2}^{y_1} beta_k = log p_k(t_2) - log p_k(t_1),  t_i = e^{-2 y_i}   (palindromic p_k),
  L_k = (m-k) D - delta_k,  u_k = cosh L_k,  g_j = (L_{j-1} - L_{j+1})/2,  eps_j = L_j - (L_{j-1}+L_{j+1})/2,
  Q = (1 - e^{-2D})/X,  Q_2 = (1 - e^{-4D})/(2 X^2),  Theta = 1 - m^2/X,  A_j = m(m+1)/(j(j+1)(j+2)).
Checks (labels as in the paper):
  [db]  s_1 Q - s_1^2 Q_2 <= delta_k <= s_1 Q                     (eq:deltabounds), and Q, Q_2 <= their min-bounds
  [gb]  g_j >= D - s_1(j-1) Q / 2 >= Theta D,  Theta >= 1 - 1/(2n) >= 5/6      (eq:gbound)
  [eb]  eps_j <= A_j Q + s_1(j)^2 Q_2                              (eq:epsbound)
  [st]  log cosh g_j >= eps_j tanh L_j  whenever eps_j > 0          (eq:star)
  [c1]  D <= 1: the whole displayed chain;   [c2]  D > 1: the whole displayed chain
  [s2]  u_{j-1} - 2u_j + u_{j+1} >= 0 (1 <= j <= m-1), via the product formula 2 cosh(L_j - eps_j) cosh g_j
  [s3]  the three decompositions of D_j in Step 3, D_j >= 0, D_1 > 0
  [V ]  V_0 = sum_j D_j S_j >= D_1 at theta = pi, at Fejer zeros 2 pi l/n and at a few other angles
Exact rational side conditions of the proof (constants) are verified with Fractions for 3 <= n <= 5000.
Also reported: how tight each step is (minimum of the relevant ratios over the grid).
"""
import sys
import time
from fractions import Fraction as Fr
from math import comb

import mpmath as mp

mp.mp.dps = 60
t0 = time.time()
ok = True
nfail = 0
TOL = mp.mpf(10)**(-45)


def check(cond, msg):
    global ok, nfail
    if not cond:
        ok = False
        nfail += 1
        if nfail <= 25:
            print("  FAIL:", msg)
    return cond


# ---------------------------------------------------------------------------------- exact constants
for n in range(3, 5001):
    m = n - 1
    X = 2 * n**3
    Theta = 1 - Fr(m * m, X)
    check(Theta >= 1 - Fr(1, 2 * n) >= Fr(5, 6), f"Theta n={n}")
    check(Fr((m - 1) * m * (m + 1), 6) < Fr(n**3, 6), f"(m-j)A_j bound n={n}")
    check(Fr(m * m * (m - 1)**3, 4) < Fr(n**5, 4), f"(m-j)s_1^2 bound n={n}")
    # D <= 1 chain constants
    lhs = Fr(2, X) * (Fr(n**3, 6) + Fr(n**5, 4) / X)
    check(lhs == Fr(1, 6) + Fr(1, 8 * n), f"2/X[...] n={n}")
    check(Fr(1, 6) + Fr(1, 8 * n) <= Fr(5, 24) < Fr(5, 12) * Theta**2, f"5/24 chain n={n}")
    # D > 1 chain constants
    A1 = Fr(m * (m + 1), 6)
    s11 = Fr(m * (m - 1), 2)
    check(A1 / X + s11**2 / (2 * X * X) < Fr(1, 12 * n) + Fr(1, 32 * n * n) <= Fr(1, 32) < Fr(125, 432),
          f"D>1 constants n={n}")
    if n <= 400:
        # monotonicity in j of (m-j)A_j, (m-j)s_1(j)^2, A_j, s_1(j), and the identity for A_j
        s1 = [Fr(m * (m - k), k + 1) for k in range(m + 1)]
        prevA = prevS = prevmA = prevmS = None
        for j in range(1, m):
            Aj = Fr(m * (m + 1), j * (j + 1) * (j + 2))
            check(Fr(1, 2) * (s1[j - 1] + s1[j + 1]) - s1[j] == Aj, f"A_j identity n={n} j={j}")
            check((m - j) * Aj <= Fr((m - 1) * m * (m + 1), 6), f"(m-j)A_j n={n} j={j}")
            check((m - j) * s1[j]**2 == Fr(m * m * (m - j)**3, (j + 1)**2) <= Fr(m * m * (m - 1)**3, 4),
                  f"(m-j)s_1(j)^2 n={n} j={j}")
            check(s1[j - 1] <= s1[0] == m * m, f"s_1(j-1)<=m^2 n={n} j={j}")
            if prevA is not None:
                check(Aj <= prevA and s1[j] <= prevS, f"monotone n={n} j={j}")
            prevA, prevS = Aj, s1[j]
check(Fr(5, 12) * Fr(25, 36) == Fr(125, 432) and Fr(125, 432) > Fr(5, 24), "125/432")
check(Fr(1, 36) + Fr(1, 288) == Fr(1, 32), "n=3 equality 1/(12n)+1/(32n^2) = 1/32")
print(f"[exact] rational side conditions of the proof for 3 <= n <= 5000 (j-dependent ones for n <= 400): "
      f"{'ok' if ok else 'FAILED'}   t={time.time()-t0:.1f}s")

# elementary function inequalities (mp grid): tanh t >= t - t^3/3 (t>=0);  log cosh t >= t^2/2 - t^4/12 (t >= 0);
# log cosh t >= 5 t^2/12 on [0,1];  log cosh(5/6) >= 125/432
mn1 = mn2 = mn3 = mp.inf
for i in range(1, 4001):
    tt = mp.mpf(i) / 400            # (0, 10]
    mn1 = min(mn1, (mp.tanh(tt) - tt + tt**3 / 3) / tt**5)
    mn2 = min(mn2, (mp.log(mp.cosh(tt)) - tt**2 / 2 + tt**4 / 12) / tt**6)
    if tt <= 1:
        mn3 = min(mn3, mp.log(mp.cosh(tt)) / tt**2 - mp.mpf(5) / 12)
check(mn1 > 0 and mn2 > 0 and mn3 > 0, "elementary inequalities")
check(mp.log(mp.cosh(mp.mpf(5) / 6)) >= mp.mpf(125) / 432, "log cosh(5/6)")
print(f"[mp] tanh t - t + t^3/3 >= 0, log cosh t - t^2/2 + t^4/12 >= 0 on (0,10], log cosh t >= 5t^2/12 on (0,1]: "
      f"min normalised margins {mp.nstr(mn1,4)}, {mp.nstr(mn2,4)}, {mp.nstr(mn3,4)};  "
      f"log cosh(5/6) = {mp.nstr(mp.log(mp.cosh(mp.mpf(5)/6)),8)} >= 125/432 = {mp.nstr(mp.mpf(125)/432,8)}")


# ---------------------------------------------------------------------------------- the grid
def logp_all(n, tval):
    """[log p_k(t)] for k = 0..m, p_k(t) = sum_b C(m,b)C(m,b+k) t^b (Horner)."""
    m = n - 1
    out = []
    for k in range(m + 1):
        N = m - k
        acc = mp.mpf(0)
        for b in range(N, -1, -1):
            acc = acc * tval + COEF[n][k][b]
        out.append(mp.log(acc))
    return out


COEF = {}
NS = [3, 4, 5, 6, 7, 8, 9, 10, 12, 15, 19, 24, 30, 40, 60, 90, 130]
for n in NS:
    m = n - 1
    COEF[n] = [[mp.mpf(comb(m, b) * comb(m, b + k)) for b in range(m - k + 1)] for k in range(m + 1)]

DS = [mp.mpf(10)**e for e in (-9, -7, -5, -4, -3)] + \
     [mp.mpf(v) for v in ('0.01', '0.03', '0.1', '0.2', '0.35', '0.5', '0.7', '0.85', '0.95', '0.999', '1',
                           '1.000001', '1.001', '1.05', '1.2', '1.5', '2', '3', '5', '8', '13', '21', '40', '80')]

tight = {'db_up': mp.inf, 'db_lo': mp.inf, 'gb': mp.inf, 'eb': mp.inf, 'st': mp.inf, 's2': mp.inf,
         'Dj/Dj0': mp.inf, 'c1': mp.inf, 'c2': mp.inf, 'V': mp.inf}
where = {}
neps_pos = neps_all = 0
npairs = 0
for n in NS:
    m = n - 1
    s1 = [mp.mpf(m * (m - k)) / (k + 1) for k in range(m + 1)]
    c = [mp.mpf(n - k) / n for k in range(n + 1)]
    Xs = [mp.mpf(2 * n**3), mp.mpf(2 * n**3) * (1 + mp.mpf(10)**(-12)), mp.mpf(3 * n**3), mp.mpf(30 * n**3),
          mp.mpf(10)**4 * n**3]
    for X in Xs:
        lp2 = logp_all(n, 1 / X)
        Theta = 1 - mp.mpf(m * m) / X
        for D in DS:
            npairs += 1
            tag = f"n={n} X/n^3={mp.nstr(X/n**3,6)} D={mp.nstr(D,8)}"
            lp1 = logp_all(n, mp.exp(-2 * D) / X)
            delta = [lp2[k] - lp1[k] for k in range(m + 1)]
            L = [(m - k) * D - delta[k] for k in range(m + 1)]
            u = [mp.cosh(v) for v in L]
            Q = (1 - mp.exp(-2 * D)) / X
            Q2 = (1 - mp.exp(-4 * D)) / (2 * X * X)
            check(Q <= min(1, 2 * D) / X and Q2 <= min(1, 4 * D) / (2 * X * X), "Q bounds " + tag)
            check(abs(delta[m]) == 0, "delta_m = 0 " + tag)
            # [db]
            for k in range(m + 1):
                up = s1[k] * Q
                lo = up - s1[k]**2 * Q2
                check(lo * (1 - TOL) - TOL * Q <= delta[k] <= up * (1 + TOL), f"[db] k={k} " + tag)
                check(L[k] >= 0, f"L_k >= 0 k={k} " + tag)
                if k < m:
                    tight['db_up'] = min(tight['db_up'], (up - delta[k]) / up)
                    tight['db_lo'] = min(tight['db_lo'], (delta[k] - lo) / up)
            for j in range(1, m):
                g = (L[j - 1] - L[j + 1]) / 2
                eps = L[j] - (L[j - 1] + L[j + 1]) / 2
                Aj = mp.mpf(m * (m + 1)) / (j * (j + 1) * (j + 2))
                # the two closed forms stated in the paper
                check(abs(g - (D - (delta[j - 1] - delta[j + 1]) / 2)) <= TOL * (1 + D), f"g formula j={j} " + tag)
                check(abs(eps - ((delta[j - 1] + delta[j + 1]) / 2 - delta[j])) <= TOL * (1 + D),
                      f"eps formula j={j} " + tag)
                # [gb]
                mid = D - s1[j - 1] * Q / 2
                check(g >= mid * (1 - TOL) and mid >= Theta * D * (1 - TOL), f"[gb] j={j} " + tag)
                tight['gb'] = min(tight['gb'], g / (Theta * D))
                # [eb]
                eb = Aj * Q + s1[j]**2 * Q2
                check(eps <= eb * (1 + TOL), f"[eb] j={j} " + tag)
                tight['eb'] = min(tight['eb'], (eb - eps) / eb)
                neps_all += 1
                # [s2] product formula and convexity of u
                check(abs(u[j - 1] + u[j + 1] - 2 * mp.cosh(L[j] - eps) * mp.cosh(g)) <= TOL * u[j - 1],
                      f"product formula j={j} " + tag)
                d2u = u[j - 1] - 2 * u[j] + u[j + 1]
                check(d2u >= 0, f"[s2] j={j} " + tag)
                tight['s2'] = min(tight['s2'], d2u / (u[j - 1] + u[j + 1]) / min(1, D * D))
                lcg = mp.log(mp.cosh(g))
                if eps > 0:
                    neps_pos += 1
                    rhs = eps * mp.tanh(L[j])
                    # integral inequality used: log cosh L_j - log cosh(L_j - eps) <= eps tanh L_j
                    check(mp.log(mp.cosh(L[j])) - mp.log(mp.cosh(L[j] - eps)) <= rhs * (1 + TOL), f"int tanh j={j} " + tag)
                    # [st]
                    check(lcg >= rhs, f"[st] j={j} " + tag)
                    r = lcg / rhs
                    if r < tight['st']:
                        tight['st'] = r
                        where['st'] = (n, j, mp.nstr(X / n**3, 6), mp.nstr(D, 6))
                    check(mp.tanh(L[j]) <= min(1, (m - j) * D), f"tanh bound j={j} " + tag)
                    if D <= 1:
                        # [c1] full chain (X >= 2 n^3 on this grid)
                        b1 = (2 * D * D / X) * ((m - j) * Aj + (m - j) * s1[j]**2 / X)
                        b2 = D * D * (mp.mpf(1) / 6 + mp.mpf(1) / (8 * n))
                        b3 = mp.mpf(5) / 24 * D * D
                        b4 = mp.mpf(5) / 12 * Theta**2 * D * D
                        b5 = mp.log(mp.cosh(Theta * D))
                        check(rhs <= b1 * (1 + TOL) and b1 < b2 and b2 <= b3 * (1 + TOL) and b3 < b4 and b4 <= b5 and
                              b5 <= lcg * (1 + TOL), f"[c1] j={j} " + tag)
                        tight['c1'] = min(tight['c1'], b4 / b2)
                    else:
                        # [c2]
                        b1 = mp.mpf(m * (m + 1)) / 6 / X + (mp.mpf(m * (m - 1)) / 2)**2 / (2 * X * X)
                        b2 = mp.mpf(1) / (12 * n) + mp.mpf(1) / (32 * n * n)
                        check(g >= Theta and lcg >= mp.log(mp.cosh(mp.mpf(5) / 6)) and rhs <= eps and
                              eps <= b1 * (1 + TOL) and b1 < b2 and b2 <= mp.mpf(1) / 32,
                              f"[c2] j={j} " + tag)
                        tight['c2'] = min(tight['c2'], mp.log(mp.cosh(mp.mpf(5) / 6)) / b1)
            # [s3]
            d = [mp.mpf(0)] * (n + 3)
            d[0] = mp.cosh(m * D)
            for k in range(1, m + 1):
                d[k] = c[k] * u[k]
            Dj = [None] + [d[j - 1] - 2 * d[j] + d[j + 1] for j in range(1, n + 2)]
            scale = d[0]
            for j in range(2, m):
                alt = c[j] * (u[j - 1] - 2 * u[j] + u[j + 1]) + (u[j - 1] - u[j + 1]) / n
                check(abs(Dj[j] - alt) <= TOL * scale, f"[s3] identity j={j} " + tag)
            alt1 = (d[0] - u[0]) + c[1] * (u[0] - 2 * u[1] + u[2]) + (u[0] - u[2]) / n
            check(abs(Dj[1] - alt1) <= TOL * scale, "[s3] identity j=1 " + tag)
            check(d[0] > u[0] and L[0] < m * D, "[s3] cosh(mD) > cosh L_0 " + tag)
            check(abs(Dj[m] - 2 * (u[m - 1] - 1) / n) <= TOL * scale and Dj[n] == mp.mpf(1) / n and Dj[n + 1] == 0,
                  "[s3] D_m, D_n " + tag)
            check(all(Dj[j] >= 0 for j in range(1, n + 2)) and Dj[1] > 0, "[s3] D_j >= 0, D_1 > 0 " + tag)
            # how much of the ideal second difference (delta = 0) survives
            for j in range(1, m):
                q = n - j
                D0 = (2 * q * (mp.cosh(D) - 1) * mp.cosh((q - 1) * D) + 2 * mp.sinh(D) * mp.sinh((q - 1) * D)) / n
                r = Dj[j] / D0
                if r < tight['Dj/Dj0']:
                    tight['Dj/Dj0'] = r
                    where['Dj/Dj0'] = (n, j, mp.nstr(X / n**3, 6), mp.nstr(D, 6))
            # [V]
            if n <= 40 or D in (DS[0], DS[7], DS[15], DS[22]):
                ls = list(range(1, n)) if n <= 40 else [1, 2, 3, n // 3, n // 2, n - 2, n - 1]
                thetas = [2 * mp.pi * l / n for l in ls] + [mp.pi, mp.mpf(0), mp.mpf('0.3'), mp.mpf('1.7'),
                                                             2 * mp.pi * (mp.mpf(1) + mp.mpf('0.37')) / n]
                for th in thetas:
                    V = d[0] + 2 * sum(d[k] * mp.cos(k * th) for k in range(1, m + 1))
                    sh = mp.sin(th / 2)
                    if abs(sh) < mp.mpf(10)**(-30):
                        S = [None] + [mp.mpf(j * j) for j in range(1, n + 1)]
                    else:
                        S = [None] + [(mp.sin(j * th / 2) / sh)**2 for j in range(1, n + 1)]
                    rep = sum(Dj[j] * S[j] for j in range(1, n + 1))
                    check(abs(V - rep) <= mp.mpf(10)**(-40) * scale * n * n, "[V] Abel identity " + tag)
                    check(V >= Dj[1] * (1 - mp.mpf(10)**(-30)), "[V] V >= D_1 " + tag)
                    tight['V'] = min(tight['V'], V / Dj[1])
    print(f"   n={n:4d} done, cumulative pairs {npairs}, failures so far {nfail}, t={time.time()-t0:.1f}s")
    if time.time() - t0 > 150:
        print("   (time budget reached; remaining n skipped)")
        break

print(f"[mp 60 digits] {npairs} pairs (n, X, D); X/n^3 in {{2, 2(1+1e-12), 3, 30, 1e4}}; D in [1e-9, 80] incl. 1, 1+1e-6")
print(f"   eps_j > 0 in {neps_pos} of {neps_all} (j, pair) cases")
print("   tightness (minimum over the grid; all must be >= 0, ratios >= 1):")
print(f"     (s_1 Q - delta_k)/(s_1 Q)             min = {mp.nstr(tight['db_up'], 6)}")
print(f"     (delta_k - lower)/(s_1 Q)             min = {mp.nstr(tight['db_lo'], 6)}")
print(f"     g_j/(Theta D)                         min = {mp.nstr(tight['gb'], 8)}   (>= 1)")
print(f"     (bound - eps_j)/bound in (eq:epsbound) min = {mp.nstr(tight['eb'], 6)}")
print(f"     log cosh g_j / (eps_j tanh L_j)       min = {mp.nstr(tight['st'], 8)}  at (n, j, X/n^3, D) = {where.get('st')}   (>= 1; this is (eq:star))")
print(f"     chain D<=1: (5/12)Theta^2 / (1/6+1/(8n)) min = {mp.nstr(tight['c1'], 8)}")
print(f"     chain D>1 : log cosh(5/6)/(A_1/X+s_1(1)^2/(2X^2)) min = {mp.nstr(tight['c2'], 8)}")
print(f"     D_j / D_j^0 (ideal, delta=0)          min = {mp.nstr(tight['Dj/Dj0'], 8)}  at {where.get('Dj/Dj0')}")
print(f"     V_0 / D_1                             min = {mp.nstr(tight['V'], 8)}   (>= 1)")
print("RESULT:", "ALL CHECKS PASSED" if ok else f"{nfail} FAILURES", f"  total time {time.time()-t0:.1f}s")
sys.exit(0 if ok else 1)
