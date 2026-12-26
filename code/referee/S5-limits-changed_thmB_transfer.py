#!/usr/bin/env python3
"""S5-limits-changed_thmB_transfer.py  --  referee checks for Section 5.2 (thm:B) and Section 6
(thm:transfer, rem:nonstrict, cor:606) of paper/main.tex.   n in {2,3,4,7,19,100}; mpmath, 60 digits.

  [B1] thm:B: with phi_k(r) = r^k (alpha + r^2)^(m-k), r = sqrt(alpha) e^u, s = sqrt(alpha) e^v,
       sigma = log(cosh u / cosh v):  phi_k(r) = r^m (2 sqrt(alpha) cosh u)^(m-k);
       V_phi(r,s,th) [definition eq:V] = [cosh m(u-v) - cosh m sigma] + V_inf(sigma, th);
       |sigma| < |u - v| for u != v; bracket > 0; the case v = -u (sigma = 0, V_inf = F_n).
  [B2] thm:B: V_phi >= bracket + Delta_1(sigma) > 0 on random pairs, incl. nearly equal radii and Fejer zeros.
  [B3] limits stated in Section 5: f_k(L r)/L^(2m-k) -> C(m,k) r^(2m-k) (fixed H, L -> infinity), and
       f_k(sqrt(1+H) r)/(1+H)^(m-k/2) -> C(m,k) r^k (1+r^2)^(m-k) (H -> infinity); rate O(1/L^2), O(1/H).
  [B4] orthogonality reformulation: sum_j a_j^k |a_j|^(2(m-k)) = sum_j a_j^m conj(a_j)^(m-k) = <z^m, z^(m-k)>;
       for distinct points the monic orthogonal polynomial of degree m (Gram-Schmidt) is z^m iff S_inf holds
       (checked on a regular n-gon: yes; on a perturbed one: no).  n <= 19.
  [T1] thm:transfer: V_H(r,s,th) [definition eq:V with the multinomial f_k of eq:fk]
         = V_0(e^{Y_H(r)}, e^{Y_H(s)}, th) + [cosh(m log(r/s)) - cosh(m (Y_H(r) - Y_H(s)))];
       bracket >= 0, > 0 for H > 0 and r != s; for H = 0 bracket = 0 iff log r, log s have the same sign.
  [T2] case Y_H(r) = Y_H(s), r != s (i.e. r s = H + 1): first term = F_n(th), bracket = cosh(m log(r/s)) - 1.
  [T3] rem:nonstrict: e^{Y_H(r)} >= sqrt(H+1) + sqrt(H), equality exactly at r = sqrt(H+1); the mapped radii
       cover [sqrt(H+1)+sqrt(H), infinity).
  [T4] the bracket can be arbitrarily small relative to cosh(m log(r/s)) - 1 when H -> 0 or r,s -> 0/infinity
       (so strictness in thm:transfer is not uniform) -- recorded for information.
No absolute paths; nothing is written to disk.
"""
import os
import sys
import random
from math import comb, factorial

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..'))

mp.mp.dps = 60
NS = [2, 3, 4, 7, 19, 100]
random.seed(99)
FAIL = []
TOL = mp.mpf(10) ** -40


def check(name, ok, info=''):
    tag = 'ok  ' if ok else 'FAIL'
    if not ok:
        FAIL.append(name)
    print(f'  [{tag}] {name} {info}')


def rnd(a, b):
    return mp.mpf(random.uniform(a, b))


def c(n, k):
    return 1 - mp.mpf(k) / n


def fejer(n, th):
    return 1 + 2 * mp.fsum(c(n, k) * mp.cos(k * th) for k in range(1, n))


def K_def(n, pr, pR, th):
    return 1 + 2 * mp.fsum(c(n, k) * pr[k - 1] / pR[k - 1] * mp.cos(k * th) for k in range(1, n))


def V_def(n, pr, ps, th):
    return (ps[-1] ** 2 * K_def(n, pr, ps, th) + pr[-1] ** 2 * K_def(n, ps, pr, th)) / (2 * pr[-1] * ps[-1])


def Vinf(n, tau, th):
    m = n - 1
    return mp.cosh(m * tau) + 2 * mp.fsum(c(n, k) * mp.cosh((m - k) * tau) * mp.cos(k * th) for k in range(1, m + 1))


def Delta1(n, tau):
    m = n - 1
    return mp.cosh(m * tau) - 2 * c(n, 1) * mp.cosh((m - 1) * tau) + c(n, 2) * mp.cosh((m - 2) * tau)


def f_list(m, H, r):
    A = H + 1 + r * r
    return [mp.fsum(mp.mpf(factorial(m)) / (factorial(b) * factorial(b + k) * factorial(m - 2 * b - k))
                    * r ** (2 * b + k) * A ** (m - 2 * b - k) for b in range((m - k) // 2 + 1)) for k in range(1, m + 1)]


def hk(m, k, y):
    return mp.fsum(mp.mpf(comb(m, b) * comb(m, b + k)) * mp.exp((2 * b + k - m) * y) for b in range(m - k + 1))


def Y(H, r):
    return mp.acosh((H + 1 + r * r) / (2 * r))


def V0_mapped(n, y1, y2, th):
    """V_0(e^{y1}, e^{y2}, th) for y1, y2 >= 0, from eq:VH."""
    m = n - 1
    return mp.cosh(m * (y1 - y2)) + 2 * mp.fsum(c(n, k) * mp.cosh(mp.log(hk(m, k, y1) / hk(m, k, y2))) * mp.cos(k * th)
                                                 for k in range(1, m + 1))


# ------------------------------------------------------------------------------------------------ [B1], [B2]
print('== [B1]/[B2] thm:B')
for n in NS:
    m = n - 1
    w = mp.mpf(0)
    ok = True
    min_margin = mp.inf
    ntr = 12 if n <= 19 else 4
    for trial in range(ntr):
        alpha = mp.exp(rnd(-3, 3))
        u, v = rnd(-3, 3), rnd(-3, 3)
        if trial % 4 == 1:
            v = -u                                           # sigma = 0 although r != s
        if trial % 4 == 2:
            v = u + mp.mpf(10) ** random.randint(-12, -2)    # nearly equal radii
        th = rnd(-7, 7) if trial % 3 else 2 * mp.pi * random.randint(1, n - 1) / n     # Fejer zeros in a third of the trials
        r, s = mp.sqrt(alpha) * mp.exp(u), mp.sqrt(alpha) * mp.exp(v)
        pr = [r ** k * (alpha + r * r) ** (m - k) for k in range(1, m + 1)]
        ps = [s ** k * (alpha + s * s) ** (m - k) for k in range(1, m + 1)]
        # phi_k(r) = r^m (2 sqrt(alpha) cosh u)^(m-k)
        w = max(w, max(abs(pr[k - 1] / (r ** m * (2 * mp.sqrt(alpha) * mp.cosh(u)) ** (m - k)) - 1) for k in range(1, m + 1)))
        sigma = mp.log(mp.cosh(u) / mp.cosh(v))
        bracket = mp.cosh(m * (u - v)) - mp.cosh(m * sigma)
        V = V_def(n, pr, ps, th)
        rhs = bracket + Vinf(n, sigma, th)
        sc = mp.cosh(m * (u - v))
        w = max(w, abs(V - rhs) / sc)
        if not (abs(sigma) < abs(u - v)) or not bracket > 0:
            ok = False
        if trial % 4 == 1 and (abs(sigma) > TOL or abs(Vinf(n, sigma, th) - fejer(n, th)) > TOL * n):
            ok = False
        lower = bracket + Delta1(n, sigma)
        if not (V >= lower * (1 - mp.mpf(10) ** -30) - mp.mpf(10) ** -45 * sc and lower > 0 and V > 0):
            ok = False
        min_margin = min(min_margin, V / (mp.cosh(m * (u - v)) - 1))
    check(f'n={n:3d} B1/B2', ok and w < TOL, f'max rel err {mp.nstr(w, 3)}; min V/(cosh m(u-v) - 1) seen {mp.nstr(min_margin, 5)}')

# ------------------------------------------------------------------------------------------------ [B3]
print('== [B3] the two scaling limits of f_k')
for n in NS:
    m = n - 1
    r, H = mp.mpf('0.7'), mp.mpf('2.0')
    errs = []
    for L in [mp.mpf(10) ** 3, mp.mpf(10) ** 6]:
        fl = f_list(m, H, L * r)
        errs.append(max(abs(fl[k - 1] / L ** (2 * m - k) / (comb(m, k) * r ** (2 * m - k)) - 1) for k in range(1, m + 1)))
    errs2 = []
    for HH in [mp.mpf(10) ** 3, mp.mpf(10) ** 6]:
        fl = f_list(m, HH, mp.sqrt(1 + HH) * r)
        errs2.append(max(abs(fl[k - 1] / (1 + HH) ** (m - mp.mpf(k) / 2) / (comb(m, k) * r ** k * (1 + r * r) ** (m - k)) - 1)
                         for k in range(1, m + 1)))
    # rates: errors should scale like L^-2 and H^-1 (factor 10^6 between the two samples in both cases)
    # (for n = 2 both limits are exact, f_1 = r; for n = 3 the S_alpha limit is exact: the system IS S_{H+1})
    tiny = mp.mpf(10) ** -40
    rate_ok = (errs[1] < errs[0] * mp.mpf(10) ** -5 or errs[1] < tiny) and (errs2[1] < errs2[0] * mp.mpf(10) ** -2 or errs2[1] < tiny)
    check(f'n={n:3d} B3', rate_ok, f'S_inf limit rel err {mp.nstr(errs[0], 3)} -> {mp.nstr(errs[1], 3)}; '
          f'S_alpha limit {mp.nstr(errs2[0], 3)} -> {mp.nstr(errs2[1], 3)}')

# ------------------------------------------------------------------------------------------------ [B4]
print('== [B4] orthogonal-polynomial reformulation of S_inf')


def monic_op_coeffs(pts, m):
    """coefficients (low to high) of the monic polynomial of degree m orthogonal to 1, z, .., z^{m-1} in L^2(counting measure)."""
    G = mp.matrix(m, m)
    b = mp.matrix(m, 1)
    for i in range(m):
        for j in range(m):
            G[i, j] = mp.fsum(a ** j * mp.conj(a) ** i for a in pts)       # <z^j, z^i>
        b[i] = -mp.fsum(a ** m * mp.conj(a) ** i for a in pts)             # -<z^m, z^i>
    return mp.lu_solve(G, b)


for n in [2, 3, 4, 7, 19]:
    m = n - 1
    with mp.workdps(60 + 6 * n):
        # identity for an arbitrary configuration (with a zero and a repeated point when n allows)
        pts = [mp.mpc(rnd(-2, 2), rnd(-2, 2)) for _ in range(n)]
        if n >= 4:
            pts[0] = mp.mpc(0)
            pts[2] = pts[1]
        w = max(abs(mp.fsum(a ** k * abs(a) ** (2 * (m - k)) for a in pts) - mp.fsum(a ** m * mp.conj(a) ** (m - k) for a in pts))
                / (1 + abs(mp.fsum(abs(a) ** (2 * m - k) for a in pts))) for k in range(1, m + 1))
        poly = [mp.mpf('1.3') * mp.expjpi(mp.mpf('0.17') + mp.mpf(2 * j) / n) for j in range(n)]
        co = monic_op_coeffs(poly, m)
        on_polygon = max(abs(x) for x in co)                                # should vanish: the OP is z^m
        pert = [p * (1 + mp.mpf('0.05') * mp.mpc(rnd(-1, 1), rnd(-1, 1))) for p in poly]
        co2 = monic_op_coeffs(pert, m)
        off_polygon = max(abs(x) for x in co2)
        sinf_pert = max(abs(mp.fsum(a ** k * abs(a) ** (2 * (m - k)) for a in pert)) for k in range(1, m + 1))
    check(f'n={n:3d} B4', w < TOL and on_polygon < mp.mpf(10) ** -30 and off_polygon > mp.mpf(10) ** -6 and sinf_pert > mp.mpf(10) ** -6,
          f'identity err {mp.nstr(w, 2)}; max |lower coeff| of the monic OP: polygon {mp.nstr(on_polygon, 2)}, perturbed {mp.nstr(off_polygon, 2)}')

# ------------------------------------------------------------------------------------------------ [T1], [T2]
print('== [T1]/[T2] thm:transfer')
for n in NS:
    m = n - 1
    w = mp.mpf(0)
    ok = True
    Hs = [mp.mpf(0), mp.mpf('1e-9'), mp.mpf('0.3'), mp.mpf(7), mp.mpf(2000)]
    for H in Hs:
        ntr = 6 if n <= 19 else 2
        for trial in range(ntr):
            sq = mp.sqrt(H + 1)
            u, v = rnd(-2.5, 2.5), rnd(-2.5, 2.5)
            if trial % 3 == 1:
                v = -u                                          # r s = H + 1: equal mapped radii, r != s
            if trial % 6 == 2:
                v = u * (1 + mp.mpf(10) ** -9)                  # nearly equal radii
            r, s = sq * mp.exp(u), sq * mp.exp(v)
            th = rnd(-7, 7)
            VH = V_def(n, f_list(m, H, r), f_list(m, H, s), th)            # from the definition, multinomial f_k
            Yr, Ys = Y(H, r), Y(H, s)
            first = V0_mapped(n, Yr, Ys, th)
            bracket = mp.cosh(m * mp.log(r / s)) - mp.cosh(m * (Yr - Ys))
            sc = mp.cosh(m * mp.log(r / s))
            w = max(w, abs(VH - first - bracket) / sc)
            # sign of the bracket (evaluated stably: 2 sinh((a+b)/2) sinh((a-b)/2), a = m|log r/s|, b = m|Yr-Ys|)
            a_, b_ = m * abs(mp.log(r / s)), m * abs(Yr - Ys)
            br_stable = 2 * mp.sinh((a_ + b_) / 2) * mp.sinh((a_ - b_) / 2)
            if H > 0 and not br_stable > 0:
                ok = False
            if H == 0:
                same_sign = mp.log(r) * mp.log(s) > 0
                if same_sign and abs(a_ - b_) > mp.mpf(10) ** -45 * (1 + a_):
                    ok = False
                if (not same_sign) and not br_stable > 0:
                    ok = False
            if trial % 3 == 1:
                if abs(Yr - Ys) > mp.mpf(10) ** -25:            # arccosh loses digits near 1; equality of the mapped radii
                    ok = False
                if abs(first - fejer(n, th)) > mp.mpf(10) ** -20 * n or abs(bracket - (mp.cosh(m * mp.log(r / s)) - 1)) > mp.mpf(10) ** -20 * sc:
                    ok = False
    check(f'n={n:3d} T1/T2', ok and w < TOL, f'max rel err of eq:transfer {mp.nstr(w, 3)}')

# ------------------------------------------------------------------------------------------------ [T3]
print('== [T3] rem:nonstrict: range of the mapped radius')
ok = True
for H in [mp.mpf('1e-9'), mp.mpf('0.3'), mp.mpf(7), mp.mpf(2000)]:
    lo = mp.sqrt(H + 1) + mp.sqrt(H)
    for _ in range(300):
        r = mp.exp(rnd(-8, 8))
        if mp.exp(Y(H, r)) < lo * (1 - mp.mpf(10) ** -40):
            ok = False
    if abs(mp.exp(Y(H, mp.sqrt(H + 1))) - lo) > mp.mpf(10) ** -25 * lo:
        ok = False
    # surjectivity onto [lo, inf): the two preimages of a mapped radius R >= lo are the roots of r^2 - (R+1/R) r + H+1 = 0
    for R in [lo, lo * mp.mpf('1.5'), lo * 100]:
        disc = (R + 1 / R) ** 2 - 4 * (H + 1)
        if disc < -mp.mpf(10) ** -40:
            ok = False
        r1 = ((R + 1 / R) + mp.sqrt(max(disc, 0))) / 2
        if abs(mp.exp(Y(H, r1)) - R) > mp.mpf(10) ** -20 * R:
            ok = False
check('T3 e^{Y_H(r)} >= sqrt(H+1)+sqrt(H), equality at r = sqrt(H+1), range is [sqrt(H+1)+sqrt(H), inf)', ok)

# ------------------------------------------------------------------------------------------------ [T4]
print('== [T4] size of the bracket relative to cosh(m log(r/s)) - 1 (information)')
n = 7
m = n - 1
for H, u, v in [(mp.mpf('1e-6'), mp.mpf(1), mp.mpf('1.2')), (mp.mpf(1), mp.mpf(6), mp.mpf('6.2')), (mp.mpf(1), mp.mpf('0.1'), mp.mpf('0.3')),
                (mp.mpf(100), mp.mpf('0.1'), mp.mpf('0.3'))]:
    sq = mp.sqrt(H + 1)
    r, s = sq * mp.exp(u), sq * mp.exp(v)
    a_, b_ = m * abs(u - v), m * abs(Y(H, r) - Y(H, s))
    br = 2 * mp.sinh((a_ + b_) / 2) * mp.sinh((a_ - b_) / 2)
    print(f'  [info] n=7 H={mp.nstr(H, 3):>8} u={mp.nstr(u, 3)} v={mp.nstr(v, 3)}: bracket/(cosh(m log r/s) - 1) = {mp.nstr(br / (mp.cosh(a_) - 1), 6)}')

print()
print('RESULT:', 'ALL CHECKS PASSED' if not FAIL else f'{len(FAIL)} FAILED: {FAIL}')
