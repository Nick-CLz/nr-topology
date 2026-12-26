#!/usr/bin/env python3
"""Referee S1-convex-proof: EXACT rational test of Theorem thm:convex and of every rational step of its proof.

For rational X = e^{2 y_2} and rational w = e^D > 1 all the quantities
    e^{L_k} = w^{-(m-k)} p_k(X w^2) / p_k(X),   cosh L_k,   cosh(kD), sinh(kD),   U = 1 - w^{-2}
are rational numbers, so the following statements are decided EXACTLY, by integer arithmetic only
(every inequality is cleared of its positive denominators and compared as integers):

  (C)   conclusion of the theorem for X >= X_n: Delta_j >= 0 (1 <= j <= m), Delta_1 > 0
  (L)   eq:deltabounds, the part 0 <= L_k <= (m-k) D                       (0 <= k <= m)
  (E0)  eq:defect: e_k >= 0                                               (1 <= k <= m-1)
  (E2)  eq:defect, last bound: e_k <= c_k s_1(k) (U/X) sinh((m-k)D)        (1 <= k <= m-1)
  (I)   eq:ideal: second difference of d^0 == closed form, and > 0         (1 <= j <= m-1)
  (S2)  Step 2: U sinh(qD) <= n Delta^0_j                                  (1 <= j <= m-1)
  (S3a) Step 3: e_{j-1} <= m q(q+1)/(jX) Delta^0_j                         (2 <= j <= m-1)
  (S3b) Step 3: e_{j+1} <= m (q-1)(q-2)/((j+2)X) Delta^0_j                 (1 <= j <= m-1)
  (R)   eq:Rj: Delta_j >= Delta^0_j (1 - (m/X) R_j)                        (1 <= j <= m-1)

The two statements that involve delta_k = (m-k)D - L_k (a logarithm of a rational number) are decided by
INTERVAL arithmetic (mpmath.iv, 80 digits, outward rounding; rigorous up to the correctness of mpmath.iv):

  (Dl)  eq:deltabounds: 0 <= delta_k <= s_1(k) U / X                       (0 <= k <= m)
  (E1)  eq:defect, middle bound: e_k <= c_k delta_k sinh((m-k)D)           (1 <= k <= m-1)

(L), (E*), (I), (S*), (R), (Dl) do not need X >= X_n; they are also tested at X < X_n (down to X = 1), where
the script only REPORTS whether the conclusion (C) happens to fail.

Grid: n = 3..40 (command line: nmin nmax), X in {X_n, X_n(1+1e-12), X_n(1+1e-6), X_n + 1/1000, 1.01 X_n,
1.5 X_n, 2 X_n, 10 X_n, 1000 X_n, 3n^3/4, 2n^3} (and below threshold: 1, 3/2, X_n/10, X_n/2, 0.999 X_n when
these are >= 1), w in {1 + 10^-e (e = 9..1), 6/5, 4/3, 3/2, 2, 5/2, 3, 4, 5, 7, 10, 20, 50, 100, 1e3, 1e4, 1e5,
1e6, 1e8, 1e10, 1e12} and 10 random rationals.

Self-tests: (T1) the integer model is compared with a 50-digit evaluation of the defining sums eq:hk;
(T2) for n = 8, X = 1, w = 1001/1000 the script must find Delta_2 < 0 (Remark rem:small of the paper).

Usage: python3 S1-convex-proof_exact.py [nmin nmax]      (default 3 30)
The full range n = 3..40 of the report is covered by three runs:  3 30,  31 36,  37 40
(CPU time for 13..40 in one run: 114 s on the idle machine, 222 s when it was busy; memory 25 MB).
"""
import os
import random
import sys
import time
from fractions import Fraction as Fr
from math import comb

import mpmath as mp
from mpmath import iv

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..'))

iv.dps = 80
mp.mp.dps = 50


def X_n(n):
    return Fr(1) if n == 3 else Fr((n - 1) * (3 * n * n - 13 * n + 16), 4)


def R_j(n, j):
    if j == 1:
        return Fr((n - 2) * (n - 3), 3)
    return Fr((n - j + 1) * (n - j), j) + Fr((n - j - 1) * (n - j - 2), j + 2)


def w_list():
    ws = [Fr(10**e + 1, 10**e) for e in range(9, 0, -1)]
    ws += [Fr(6, 5), Fr(4, 3), Fr(3, 2), Fr(2), Fr(5, 2), Fr(3), Fr(4), Fr(5), Fr(7), Fr(10), Fr(20), Fr(50),
           Fr(100), Fr(10**3), Fr(10**4), Fr(10**5), Fr(10**6), Fr(10**8), Fr(10**10), Fr(10**12)]
    rng = random.Random(20261226)
    for _ in range(10):
        e = rng.uniform(-7, 2.5)
        den = rng.randint(10**3, 10**4)
        num = max(1, int(round(10**e * den)))
        ws.append(1 + Fr(num, den))
    return ws


class Case:
    """All integer data for one triple (n, X, w)."""

    def __init__(self, n, X, w, coefs):
        m = n - 1
        self.n, self.m, self.X, self.w = n, m, X, w
        Xn_, Xd_ = X.numerator, X.denominator
        wn, wd = w.numerator, w.denominator
        self.Xn_, self.Xd_, self.wn, self.wd = Xn_, Xd_, wn, wd
        A = Xn_ * wn * wn
        B = Xd_ * wd * wd
        ww = wn * wd
        Ap, Bp, Xnp, Xdp, wwp, wnp, wdp = [1], [1], [1], [1], [1], [1], [1]
        for _ in range(m + 1):
            Ap.append(Ap[-1] * A)
            Bp.append(Bp[-1] * B)
            Xnp.append(Xnp[-1] * Xn_)
            Xdp.append(Xdp[-1] * Xd_)
            wwp.append(wwp[-1] * ww)
        for _ in range(2 * m + 2):
            wnp.append(wnp[-1] * wn)
            wdp.append(wdp[-1] * wd)
        self.wwp, self.wnp, self.wdp = wwp, wnp, wdp
        P, T, num, den = [], [], [], []
        for k in range(m + 1):
            N = m - k
            cf = coefs[k]
            Pk = sum(c * Ap[b] * Bp[N - b] for b, c in enumerate(cf))
            Qk = sum(c * Xnp[b] * Xdp[N - b] for b, c in enumerate(cf))
            Tk = wwp[N] * Qk
            P.append(Pk)
            T.append(Tk)
            num.append(Pk * Pk + Tk * Tk)
            den.append(2 * Pk * Tk)
        self.P, self.T = P, T
        # cosh L_k = num/den for 1 <= k <= m ; index 0 of the SEQUENCE is cosh(mD)
        self.numL0, self.denL0 = num[0], den[0]
        num = list(num)
        den = list(den)
        num[0] = wnp[2 * m] + wdp[2 * m]
        den[0] = 2 * wwp[m]
        self.num, self.den = num, den

    def ch2(self, k):          # 2 (wn wd)^k cosh(kD)
        return self.wnp[2 * k] + self.wdp[2 * k]

    def sh2(self, k):          # 2 (wn wd)^k sinh(kD)
        return self.wnp[2 * k] - self.wdp[2 * k]

    def S(self, j):            # n Delta_j = S / (den[j-1] den[j] den[j+1]),  1 <= j <= m-1
        n, num, den = self.n, self.num, self.den
        q = n - j
        return ((q + 1) * num[j - 1] * den[j] * den[j + 1] - 2 * q * num[j] * den[j - 1] * den[j + 1]
                + (q - 1) * num[j + 1] * den[j - 1] * den[j])

    def Z(self, j):            # n Delta^0_j = Z / (2 (wn wd)^q)
        q = self.n - j
        ww = self.wwp[1]
        return (q + 1) * self.ch2(q) - 2 * q * self.ch2(q - 1) * ww + (q - 1) * self.ch2(q - 2) * ww * ww

    def g(self, k):            # cosh((m-k)D) - cosh L_k = g / (2 (wn wd)^N den[k]),  1 <= k <= m
        N = self.m - k
        return self.ch2(N) * self.den[k] - 2 * self.wwp[N] * self.num[k]


def to_float(a, b):
    return float(mp.mpf(a) / mp.mpf(b))


def run_case(n, X, w, coefs, do_conclusion, stats, do_iv=True):
    c = Case(n, X, w, coefs)
    m, wn, wd, Xn_, Xd_ = c.m, c.wn, c.wd, c.Xn_, c.Xd_
    wwp, wnp, wdp, num, den, P, T = c.wwp, c.wnp, c.wdp, c.num, c.den, c.P, c.T
    dw2 = wn * wn - wd * wd
    v = stats['viol']
    # (L): 0 <= L_k <= (m-k) D for k = 0..m   (k = 0 uses the true L_0, not the sequence entry)
    for k in range(m + 1):
        N = m - k
        if not P[k] >= T[k]:
            v['L'] += 1
        if not P[k] * wdp[N] <= T[k] * wnp[N]:
            v['L'] += 1
        if k < m and not (P[k] > T[k] and P[k] * wdp[N] < T[k] * wnp[N]):
            v['Lstrict'] += 1
    # (E0), (E2), and interval checks (Dl), (E1)
    gs = [None] * (m + 1)
    for k in range(1, m + 1):
        gs[k] = c.g(k)
    if gs[m] != 0:
        v['e_m'] += 1
    for k in range(1, m):
        N = m - k
        if gs[k] < 0:
            v['E0'] += 1
        if not gs[k] * (k + 1) * wn * wn * Xn_ <= m * N * dw2 * Xd_ * c.sh2(N) * den[k]:
            v['E2'] += 1
    if do_iv:
        for k in range(0, m):
            N = m - k
            # delta_k = log( w^N / e^{L_k} ) = log( wn^N T_k / (wd^N P_k) )
            dl = iv.log(iv.mpf(wnp[N] * T[k]) / iv.mpf(wdp[N] * P[k]))
            bound = iv.mpf(m * N * dw2 * Xd_) / iv.mpf((k + 1) * wn * wn * Xn_)
            stats['iv_total'] += 1
            if not dl.a >= 0:
                # the enclosure of a positive number may touch 0 only by rounding; count as undecided
                stats['iv_undecided'] += 1
            if dl.b <= bound.a:
                pass
            elif dl.a > bound.b:
                v['Dl'] += 1
            else:
                stats['iv_undecided'] += 1
            if k >= 1:
                lhs = iv.mpf(gs[k]) / iv.mpf(den[k] * c.sh2(N))     # (cosh(ND) - cosh L_k)/sinh(ND)
                if lhs.b <= dl.a:
                    pass
                elif lhs.a > dl.b:
                    v['E1'] += 1
                else:
                    stats['iv_undecided'] += 1
    # steps for j = 1..m-1
    conclusion_fails = False
    for j in range(1, m):
        q = n - j
        Z = c.Z(j)
        closed = q * (wn - wd)**2 * c.ch2(q - 1) + dw2 * c.sh2(q - 1)
        if Z != closed or Z <= 0:
            v['I'] += 1
        if not dw2 * c.sh2(q) <= Z * wn * wn:
            v['S2'] += 1
        if j >= 2 and not gs[j - 1] * j * Xn_ <= m * q * Xd_ * Z * den[j - 1]:
            v['S3a'] += 1
        if not gs[j + 1] * wwp[2] * (j + 2) * Xn_ <= m * (q - 2) * Xd_ * Z * den[j + 1]:
            v['S3b'] += 1
        S = c.S(j)
        den3 = den[j - 1] * den[j] * den[j + 1]
        Rj = R_j(n, j)
        Rn_, Rd_ = Rj.numerator, Rj.denominator
        if not S * 2 * wwp[q] * Xn_ * Rd_ >= Z * (Xn_ * Rd_ - m * Rn_ * Xd_) * den3:
            v['R'] += 1
        neg = (S < 0) or (j == 1 and S <= 0)
        if neg:
            conclusion_fails = True
            if do_conclusion:
                v['C'] += 1
        if do_conclusion:
            ratio = (S * 2 * wwp[q], den3 * Z)
            key = 'min_at_Xn' if X == X_n(n) else 'min_above'
            cur = stats[key]
            if cur is None or ratio[0] * cur[0][1] < cur[0][0] * ratio[1]:
                stats[key] = (ratio, j, X, w)
            if j == 1:
                cur = stats['min_j1']
                if cur is None or ratio[0] * cur[0][1] < cur[0][0] * ratio[1]:
                    stats['min_j1'] = (ratio, j, X, w)
    # Delta_m = (2/n)(cosh L_{m-1} - 1) >= 0
    if num[m - 1] < den[m - 1] if m - 1 >= 1 else False:
        conclusion_fails = True
        if do_conclusion:
            v['C'] += 1
    return conclusion_fails


def selftests(coef_cache):
    ok = True
    # (T1) integer model vs mpmath evaluation of eq:hk
    rng = random.Random(5)
    worst = mp.mpf(0)
    for n in (3, 4, 6, 9, 14):
        m = n - 1
        coefs = coef_cache(n)
        for _ in range(3):
            X = Fr(rng.randint(10, 4000), rng.randint(1, 9))
            if X < 1:
                X = 1 / X
            w = 1 + Fr(rng.randint(1, 3000), rng.randint(1, 1000))
            c = Case(n, X, w, coefs)
            y2 = mp.log(mp.mpf(X.numerator) / X.denominator) / 2
            D = mp.log(mp.mpf(w.numerator) / w.denominator)
            y1 = y2 + D
            h = lambda k, y: sum(mp.binomial(m, b) * mp.binomial(m, b + k) * mp.exp((2 * b + k - m) * y)
                                 for b in range(m - k + 1))
            d = [mp.cosh(m * D)] + [(1 - mp.mpf(k) / n) * mp.cosh(mp.log(h(k, y1) / h(k, y2)))
                                    for k in range(1, m + 1)] + [mp.mpf(0)]
            for j in range(1, m):
                direct = d[j - 1] - 2 * d[j] + d[j + 1]
                model = mp.mpf(c.S(j)) / mp.mpf(c.den[j - 1] * c.den[j] * c.den[j + 1]) / n
                worst = max(worst, abs(direct - model) / abs(direct))
                d0 = [(1 - mp.mpf(k) / n) * mp.cosh((m - k) * D) for k in range(0, n + 1)]
                direct0 = d0[j - 1] - 2 * d0[j] + d0[j + 1]
                model0 = mp.mpf(c.Z(j)) / mp.mpf(2 * c.wwp[n - j]) / n
                worst = max(worst, abs(direct0 - model0) / abs(direct0))
    t1 = worst < mp.mpf(10)**(-40)
    print(f"  [{'ok' if t1 else 'FAIL'}] (T1) integer model == 50-digit evaluation of eq:hk, max rel. diff "
          f"{mp.nstr(worst, 3)}")
    ok &= t1
    # (T2) n = 8, X = 1, w = 1001/1000: Delta_2 < 0
    c = Case(8, Fr(1), Fr(1001, 1000), coef_cache(8))
    t2 = c.S(2) < 0
    val = to_float(c.S(2), c.den[1] * c.den[2] * c.den[3] * 8)
    print(f"  [{'ok' if t2 else 'FAIL'}] (T2) n = 8, X = 1, w = 1001/1000: Delta_2 = {val:.6e} < 0 "
          f"(the script can see a failure)")
    ok &= t2
    return ok


def main():
    nmin = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    nmax = int(sys.argv[2]) if len(sys.argv) > 2 else 30
    t0 = time.time()
    cache = {}

    def coef_cache(n):
        if n not in cache:
            m = n - 1
            cache[n] = [[comb(m, b) * comb(m, b + k) for b in range(m - k + 1)] for k in range(m + 1)]
        return cache[n]

    print("self-tests")
    ok = selftests(coef_cache)
    ws = w_list()
    print(f"grid: {len(ws)} values of w from {float(min(ws)) - 1:.1e}+1 to {float(max(ws)):.1e}")
    keys = ['C', 'L', 'Lstrict', 'e_m', 'E0', 'E2', 'I', 'S2', 'S3a', 'S3b', 'R', 'Dl', 'E1']
    total = {k: 0 for k in keys}
    tot_cases = tot_iv = tot_und = 0
    glob_min = None
    for n in range(nmin, nmax + 1):
        m = n - 1
        coefs = coef_cache(n)
        xn = X_n(n)
        above = [xn, xn * (1 + Fr(1, 10**12)), xn * (1 + Fr(1, 10**6)), xn + Fr(1, 1000), xn * Fr(101, 100),
                 xn * Fr(3, 2), xn * 2, xn * 10, xn * 1000, Fr(3 * n**3, 4), Fr(2 * n**3)]
        below = [x for x in (Fr(1), Fr(3, 2), xn / 10, xn / 2, xn * Fr(999, 1000)) if 1 <= x < xn]
        stats = {'viol': {k: 0 for k in keys}, 'min_at_Xn': None, 'min_above': None, 'min_j1': None,
                 'iv_total': 0, 'iv_undecided': 0}
        ncases = 0
        fails_below = 0
        for X in above:
            for w in ws:
                run_case(n, X, w, coefs, True, stats)
                ncases += 1
        for X in below:
            for w in ws:
                if run_case(n, X, w, coefs, False, stats):
                    fails_below += 1
                ncases += 1
        for k in keys:
            total[k] += stats['viol'][k]
        tot_cases += ncases
        tot_iv += stats['iv_total']
        tot_und += stats['iv_undecided']
        ma = stats['min_at_Xn']
        mj1 = stats['min_j1']
        r = to_float(*ma[0]) if ma else float('nan')
        r1 = to_float(*mj1[0]) if mj1 else float('nan')
        bound1 = 1.0 if n == 3 else float(1 - R_j(n, 1) / R_j(n, 2))
        if ma and (glob_min is None or r < glob_min[0]):
            glob_min = (r, n, ma[1], float(ma[3]))
        nv = sum(stats['viol'].values())
        print(f"n = {n:2d}: X_n = {float(xn):10.2f}, {ncases:4d} pairs (X,w), violations {nv}"
              f" | min Delta_j/Delta_j^0 at X = X_n: {r:.6f} (j = {ma[1]}, w = {float(ma[3]):.3g})"
              f" | min Delta_1/Delta_1^0 (X >= X_n): {r1:.6f} >= 1 - R_1/R_2 = {bound1:.6f}"
              f" | conclusion fails at {fails_below} of {len(below) * len(ws)} tested pairs with X < X_n"
              f" | t = {time.time() - t0:.0f}s", flush=True)
        if r1 < bound1:
            total['C'] += 1
    print()
    print(f"total: {tot_cases} triples (n, X, w), n = {nmin}..{nmax}")
    for k in keys:
        print(f"  violations of ({k}): {total[k]}")
    print(f"  interval checks (Dl), (E1): {tot_iv} values of delta_k enclosed, undecided comparisons: {tot_und}")
    if glob_min:
        print(f"  smallest Delta_j/Delta_j^0 at X = X_n over the grid: {glob_min[0]:.6f} "
              f"(n = {glob_min[1]}, j = {glob_min[2]}, w = {glob_min[3]:.3g})")
    allok = ok and sum(total.values()) == 0 and tot_und == 0
    print("ALL EXACT CHECKS PASS" if allok else "SOME CHECK FAILED OR WAS UNDECIDED")
    return 0 if allok else 1


if __name__ == "__main__":
    sys.exit(main())
