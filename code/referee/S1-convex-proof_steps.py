#!/usr/bin/env python3
"""Referee S1-convex-proof: every displayed (in)equality of the proof of Theorem thm:convex, one by one,
in 60-digit arithmetic (mpmath), at real (irrational) parameter values and for n up to 200.

NUMERICAL EVIDENCE ONLY (60 significant digits, no interval arithmetic).  The exact counterpart for rational
parameters and n <= 40 is S1-convex-proof_exact.py.  Here the h_k are evaluated from the defining sum eq:hk in
the form h_k(y) = e^{(m-k)y} p_k(e^{-2y}) (Horner in u = e^{-2y} <= 1; this is eq:hk with b -> m-k-b);
nothing is shared with the integer model of the exact script.  delta_k and beta_k are computed without
cancellation: delta_k = log p_k(e^{-2 y_2}) - log p_k(e^{-2 y_1}),  beta_k = 2 u p_k'(u)/p_k(u).

For each (n, X = e^{2 y_2}, D) the script checks, and records the smallest relative margin of,

  b1/b2   eq:beta at y_2 and y_1:  2 s_1/x - 2 s_1^2/x^2 <= beta_k <= 2 s_1/x      (k < m; b0: beta_m = 0)
  d1      eq:deltabounds:  0 < delta_k            d2:  delta_k <= s_1(k) U / X     (k < m; d0: delta_m = 0)
  l1      0 <= L_k                                l2:  L_k <= (m-k) D
  q1      delta_k == int_{y_2}^{y_1} beta_k(y) dy  by numerical quadrature (mp.quad), small n only
  e0      e_0 = e_m = e_n = 0
  e1      0 <= e_k                                (1 <= k <= m-1)
  e2      e_k == c_k int_{L_k}^{(m-k)D} sinh      (identity, via cosh difference)
  e3      e_k <= c_k delta_k sinh((m-k)D)
  e4      c_k delta_k sinh((m-k)D) <= c_k s_1(k) (U/X) sinh((m-k)D)
  i1      n d^0_{j-1}, n d^0_j, n d^0_{j+1} formulas with q = n - j
  i2      eq:ideal (equality) and > 0
  s1..s3  Step 2: the three identities;  s4: the expansion of U sinh(qD);  s5: U sinh(qD) <= n Delta^0_j
  t1      Delta_j == Delta^0_j - e_{j-1} + 2 e_j - e_{j+1}
  t2      e_{j-1} <= m q (q+1)/(j X) Delta^0_j  (j >= 2)     t3: e_{j+1} <= m (q-1)(q-2)/((j+2) X) Delta^0_j
  r1      eq:Rj:  Delta_j >= Delta^0_j (1 - (m/X) R_j)
  c1      (X >= X_n) Delta_j >= 0, 1 <= j <= m-1     c2: Delta_1 >= Delta^0_1 (1 - R_1/R_2) > 0  (n >= 4)
  c3      Delta_m == (2/n)(cosh L_{m-1} - 1) >= 0    c4: Delta_n == 1/n
  v1      (X >= X_n) Abel identity of Lemma lem:convex: sum_j Delta_j S_j(theta) == V_0 from eq:VH
  v2      (X >= X_n) V_0(e^{y_1}, e^{y_2}, theta) >= Delta_1 on a grid of theta (incl. theta = 0, pi, Fejer zeros)

Grid: n in {3,4,5,6,7,8,10,13,19,30,41,60,100,200}; X in {X_n, X_n(1+1e-9), sqrt(2) X_n, pi X_n, 3n^3/4,
2n^3, 50n^3} and, for the steps that do not need X >= X_n, X in {1, e^{0.002}, 1.7, X_n/3, 0.9 X_n};
D in {1e-9, 1e-7, 1e-5, 1e-3, 0.01, 0.05, 0.2, 1/sqrt(3), 1, sqrt(2), 2.5, 4, 7, 12, 25, 40}
(for n = 200 a subset, to stay within the time limit).
"""
import os
import sys
import time

import mpmath as mp
from mpmath import mpf

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..'))

mp.mp.dps = 60
EQ_TOL = mpf(10) ** (-40)      # relative tolerance for equalities
SLACK = mpf(10) ** (-45)       # relative slack for inequalities

margins = {}
viol = {}


def rec(key, lhs, rhs, scale=None, strict=False):
    """Record the inequality lhs <= rhs.  margin = (rhs - lhs)/scale."""
    if scale is None:
        scale = max(abs(lhs), abs(rhs))
    if scale == 0:
        mrg = mpf(0)
    else:
        mrg = (rhs - lhs) / scale
    cur = margins.get(key)
    if cur is None or mrg < cur:
        margins[key] = mrg
    bad = (mrg < -SLACK) or (strict and not rhs > lhs)
    if bad:
        viol[key] = viol.get(key, 0) + 1


def req(key, a, b, scale=None):
    """Record the equality a == b."""
    if scale is None:
        scale = max(abs(a), abs(b))
    err = mpf(0) if scale == 0 else abs(a - b) / scale
    cur = margins.get(key)
    if cur is None or err > cur:
        margins[key] = err
    if err > EQ_TOL:
        viol[key] = viol.get(key, 0) + 1


def X_n(n):
    return mpf(1) if n == 3 else mpf((n - 1) * (3 * n * n - 13 * n + 16)) / 4


def R_j(n, j):
    if j == 1:
        return mpf((n - 2) * (n - 3)) / 3
    return mpf((n - j + 1) * (n - j)) / j + mpf((n - j - 1) * (n - j - 2)) / (j + 2)


class H:
    """log h_k(y), h_k'/h_k(y) from the defining sum eq:hk, for all k = 0..m."""

    def __init__(self, n):
        self.n = n
        self.m = m = n - 1
        row = [mp.binomial(m, b) for b in range(m + 1)]
        self.cf = [[row[b] * row[b + k] for b in range(m - k + 1)] for k in range(m + 1)]

    def eval(self, y, want_b=True):
        m = self.m
        x = mp.exp(2 * y)
        u = 1 / x
        logs, bs = [], []
        for k in range(m + 1):
            N = m - k
            cf = self.cf[k]
            # p_k(x) = x^N p_k(1/x) (palindromic); evaluate at u = 1/x <= 1 to avoid huge numbers
            p = mpf(0)
            dp = mpf(0)
            for b in range(N, -1, -1):
                dp = dp * u + p
                p = p * u + cf[b]
            # h_k(y) = e^{N y} p_k(e^{-2y});  h_k'/h_k = N - 2 u p_k'(u)/p_k(u), i.e. beta_k = 2 u p_k'(u)/p_k(u)
            # (beta_k is returned directly: forming N - h'/h would cancel up to 40 digits at large y)
            logs.append(mp.log(p))                    # log p_k(e^{-2y});  log h_k(y) = N y + this
            bs.append(2 * u * dp / p)
        return logs, bs


def one_case(n, hh, X, D, conclusion, thetas=None):
    m = n - 1
    y2 = mp.log(X) / 2
    y1 = y2 + D
    lh2, b2 = hh.eval(y2)      # b2[k] = beta_k(y_2)
    lh1, b1 = hh.eval(y1)      # b1[k] = beta_k(y_1)
    U = 1 - mp.exp(-2 * D)
    c = [1 - mpf(k) / n for k in range(n + 1)]
    s1 = [mpf(m * (m - k)) / (k + 1) for k in range(m + 1)]
    # log h_k(y) = (m-k) y + log p_k(e^{-2y}), hence delta_k = log p_k(e^{-2 y_2}) - log p_k(e^{-2 y_1})
    delta = [lh2[k] - lh1[k] for k in range(m + 1)]
    L = [(m - k) * D - delta[k] for k in range(m + 1)]
    # eq:beta at both ends
    for (bb, yy) in ((b2, y2), (b1, y1)):
        x = mp.exp(2 * yy)
        for k in range(m + 1):
            beta = bb[k]
            up = 2 * s1[k] / x
            lo = up - 2 * s1[k] ** 2 / x ** 2
            if k == m:                       # trivial case 0 <= 0 <= 0, kept out of the margin statistics
                req('b0 beta_m = 0', beta, mpf(0), scale=mpf(1))
                continue
            rec('b1 beta<=upper', beta, up, scale=up)
            rec('b2 lower<=beta', lo, beta, scale=up)
    # delta_k is computed without cancellation: delta_k = log p_k(u_2) - log p_k(u_1), u = e^{-2y}
    # (L[k] = (m-k) D - delta_k is then formed from it; see H.eval)
    for k in range(m + 1):
        bound = s1[k] * U / X
        if k == m:
            req('d0 delta_m = L_m = 0', delta[k], mpf(0), scale=mpf(1))
            req('d0 delta_m = L_m = 0', L[k], mpf(0), scale=mpf(1))
            continue
        rec('d1 0<=delta', mpf(0), delta[k], scale=bound, strict=True)
        rec('d2 delta<=s1 U/X', delta[k], bound, scale=bound)
        rec('l1 0<=L', mpf(0), L[k], scale=(m - k) * D)
        rec('l2 L<=(m-k)D', L[k], (m - k) * D, scale=(m - k) * D)
    coshL = [mp.cosh(L[k]) for k in range(m + 1)]
    d = [mp.cosh(m * D)] + [c[k] * coshL[k] for k in range(1, m + 1)] + [mpf(0), mpf(0)]
    ch = [mp.cosh(k * D) for k in range(n + 1)]
    sh = [mp.sinh(k * D) for k in range(n + 1)]
    d0 = [c[k] * ch[m - k] for k in range(0, m + 1)] + [c[n] * mp.cosh(-D), mpf(0)]
    e = [d0[k] - d[k] for k in range(n + 1)]
    req('e0 e_0=e_m=e_n=0', e[0], mpf(0), scale=d0[0])
    req('e0 e_0=e_m=e_n=0', e[m], mpf(0), scale=mpf(1))
    req('e0 e_0=e_m=e_n=0', e[n], mpf(0), scale=mpf(1))
    for k in range(1, m):
        N = m - k
        ref = c[k] * s1[k] * U / X * sh[N]
        rec('e1 0<=e_k', mpf(0), e[k], scale=ref)
        # int_{L_k}^{ND} sinh t dt, computed as 2 sinh((ND+L)/2) sinh((ND-L)/2) (no cancellation)
        integ = 2 * mp.sinh((N * D + L[k]) / 2) * mp.sinh((N * D - L[k]) / 2)
        # e[k] = d0 - d is a difference of nearly equal numbers; its natural error scale is d0[k]
        req('e2 e_k=c_k int sinh', e[k], c[k] * integ, scale=d0[k])
        mid = c[k] * delta[k] * sh[N]
        rec('e3 e_k<=c_k delta_k sinh', c[k] * integ, mid, scale=ref)
        rec('e4 ..<=c_k s1 (U/X) sinh', mid, ref, scale=ref)
        e[k] = c[k] * integ          # the accurate value is used below
    eD = mp.exp(-D)
    req('s1 U=2e^-D sinh D', U, 2 * eD * sh[1])
    req('s2 2e^-D cosh D=1+e^-2D', 2 * eD * ch[1], 1 + eD ** 2)
    chm1 = 2 * mp.sinh(D / 2) ** 2          # cosh D - 1 without cancellation
    req('s3 2e^-D sinh^2 D=(1+e^-D)^2(cosh D-1)', 2 * eD * sh[1] ** 2, (1 + eD) ** 2 * chm1)
    Dl = [None] * (n + 2)
    Dl0 = [None] * (n + 2)
    for j in range(1, m):
        q = n - j
        req('i1 n d0 formulas', n * d0[j - 1], (q + 1) * ch[q])
        req('i1 n d0 formulas', n * d0[j], q * ch[q - 1])
        req('i1 n d0 formulas', n * d0[j + 1], (q - 1) * ch[q - 2])
        closed = 2 * q * chm1 * ch[q - 1] + 2 * sh[1] * sh[q - 1]
        direct = n * (d0[j - 1] - 2 * d0[j] + d0[j + 1])
        req('i2 eq:ideal', direct, closed, scale=closed)
        rec('i2 eq:ideal > 0', mpf(0), closed, scale=closed, strict=True)
        D0 = closed / n
        Dl0[j] = D0
        req('s4 U sinh(qD) expansion', U * sh[q], (1 + eD ** 2) * sh[1] * sh[q - 1] + (1 + eD) ** 2 * chm1 * ch[q - 1])
        rec('s5 U sinh(qD)<=n Delta0', U * sh[q], closed, scale=closed)
        # Delta_j from the accurate defects (e_0 = e_m = 0 exactly)
        ejm = e[j - 1] if j - 1 >= 1 else mpf(0)
        ejp = e[j + 1] if j + 1 <= m - 1 else mpf(0)
        Dj_acc = D0 - ejm + 2 * e[j] - ejp
        Dj_dir = d[j - 1] - 2 * d[j] + d[j + 1]
        req('t1 Delta=Delta0-e+2e-e', Dj_dir, Dj_acc, scale=D0)
        Dl[j] = Dj_acc
        if j >= 2:
            rec('t2 e_{j-1}<=m q(q+1)/(jX) Delta0', ejm, mpf(m * q * (q + 1)) / (j * X) * D0, scale=D0)
        if j + 1 <= m - 1:
            rec('t3 e_{j+1}<=m(q-1)(q-2)/((j+2)X) Delta0', ejp, mpf(m * (q - 1) * (q - 2)) / ((j + 2) * X) * D0,
                scale=D0)
        else:                                # j = m-1: e_m = 0 and the bound is 0 (q = 2)
            req('t0 j=m-1: e_m = 0 = bound', mpf(m * (q - 1) * (q - 2)), mpf(0), scale=mpf(1))
        Rj = R_j(n, j)
        rec('r1 eq:Rj', D0 * (1 - m / X * Rj), Dj_acc, scale=D0)
        if conclusion:
            rec('c1 Delta_j>=0', mpf(0), Dj_acc, scale=D0, strict=(j == 1))
            if j == 1 and n >= 4:
                rec('c2 Delta_1>=Delta0_1(1-R_1/R_2)', D0 * (1 - R_j(n, 1) / R_j(n, 2)), Dj_acc, scale=D0)
    Dm = d[m - 1] - 2 * d[m] + d[m + 1]
    Dm_closed = mpf(2) / n * 2 * mp.sinh(L[m - 1] / 2) ** 2
    req('c3 Delta_m=(2/n)(cosh L_{m-1}-1)', Dm, Dm_closed, scale=mpf(1))
    rec('c3 Delta_m>=0', mpf(0), Dm_closed, scale=mpf(1))
    Dl[m] = Dm_closed
    Dl[n] = d[m]
    req('c4 Delta_n=1/n', d[n - 1] - 2 * d[n] + d[n + 1], mpf(1) / n)
    if conclusion and thetas is not None:
        for th in thetas:
            V = d[0] + 2 * sum(d[k] * mp.cos(k * th) for k in range(1, m + 1))
            s = mp.sin(th / 2)
            if abs(s) < mpf(10) ** (-50):
                Sj = [mpf(j) ** 2 for j in range(n + 1)]
            else:
                Sj = [(mp.sin(j * th / 2) / s) ** 2 for j in range(n + 1)]
            abel = sum(Dl[j] * Sj[j] for j in range(1, n + 1))
            req('v1 Abel sum == V_0', V, abel, scale=d[0])
            rec('v2 V_0>=Delta_1', Dl[1], V, scale=d[0], strict=True)
    return


def quad_check():
    """q1: delta_k == int_{y_2}^{y_1} beta_k(y) dy (quadrature), for small n."""
    worst = mpf(0)
    cnt = 0
    for n in (3, 4, 5, 8):
        hh = H(n)
        m = n - 1
        for X in (mpf(1), X_n(n), mpf(3 * n ** 3) / 4):
            y2 = mp.log(X) / 2
            for D in (mpf('1e-3'), mpf('0.2'), mpf(1), mpf(4)):
                y1 = y2 + D
                lh2, _ = hh.eval(y2)
                lh1, _ = hh.eval(y1)
                for k in range(0, m):
                    delta = lh2[k] - lh1[k]
                    pts = [y2 + D * i / 8 for i in range(9)]
                    integ = mp.quad(lambda yy, k=k: hh.eval(yy)[1][k], pts)
                    worst = max(worst, abs(integ - delta) / delta)
                    cnt += 1
    key = 'q1 delta=int beta (quadrature)'
    margins[key] = worst
    if worst > mpf(10) ** (-30):
        viol[key] = 1
    return cnt


def main():
    t0 = time.time()
    nq = quad_check()
    print(f"q1: {nq} quadratures done, max rel. error {mp.nstr(margins['q1 delta=int beta (quadrature)'], 3)}, "
          f"t = {time.time() - t0:.0f}s", flush=True)
    Ds_all = [mpf('1e-9'), mpf('1e-7'), mpf('1e-5'), mpf('1e-3'), mpf('0.01'), mpf('0.05'), mpf('0.2'),
              1 / mp.sqrt(3), mpf(1), mp.sqrt(2), mpf('2.5'), mpf(4), mpf(7), mpf(12), mpf(25), mpf(40)]
    ns = (3, 4, 5, 6, 7, 8, 10, 13, 19, 30, 41, 60, 100, 200)
    total = 0
    for n in ns:
        hh = H(n)
        xn = X_n(n)
        above = [xn, xn * (1 + mpf('1e-9')), mp.sqrt(2) * xn, mp.pi * xn, mpf(3 * n ** 3) / 4, mpf(2 * n ** 3),
                 mpf(50 * n ** 3)]
        below = [x for x in (mpf(1), mp.exp(mpf('0.002')), mpf('1.7'), xn / 3, xn * mpf('0.9')) if 1 <= x < xn]
        Ds = Ds_all
        if n >= 100:
            Ds = [Ds_all[i] for i in (0, 3, 6, 8, 10, 13)]
        if n == 200:
            above = [above[i] for i in (0, 1, 4)]
            below = below[:1] + below[-1:]
        thetas = [mpf(0), mp.pi, 2 * mp.pi / n, mp.pi * (1 + mpf(1) / n), mp.pi / 3, mpf('0.777'),
                  3 * mp.pi / n, 2 * mp.pi * (n // 2) / n]
        cnt = 0
        for X in above:
            for D in Ds:
                one_case(n, hh, X, D, True, thetas if n <= 60 else thetas[:4])
                cnt += 1
        for X in below:
            for D in Ds:
                one_case(n, hh, X, D, False)
                cnt += 1
        total += cnt
        print(f"n = {n:3d}: {cnt:3d} pairs (X, D) done, violations so far {sum(viol.values())}, "
              f"t = {time.time() - t0:.0f}s", flush=True)
    print(f"\n{total} triples (n, X, D); smallest relative margin of each inequality "
          f"(equalities: largest relative error):")
    for key in sorted(margins):
        print(f"  {key:45s} {mp.nstr(margins[key], 6):>14s}   violations: {viol.get(key, 0)}")
    ok = not viol
    print("ALL STEP CHECKS PASS" if ok else f"VIOLATIONS: {viol}")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
