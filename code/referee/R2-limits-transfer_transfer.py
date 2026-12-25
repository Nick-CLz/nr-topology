#!/usr/bin/env python3
"""Referee R2-limits-transfer -- Theorem thm:transfer (Section 6 of paper/main.tex) and the facts it uses.

Tested (mpmath, 60 digits unless stated):
  (1) eq:fk: explicit sum  vs  numerical quadrature of (1/2pi) int (H+1+r^2+2r cos psi)^m cos(k psi) dpsi
      (n <= 7);  eq:hk: explicit sum vs quadrature;  Lemma lem:reduction: f_k(r) = r^m h_k(Y_H(r)).
  (2) eq:Ylip: |Y_H(r) - Y_H(s)| <= |log r - log s|, strict for H > 0, r != s; equality cases for H = 0;
      Y_H(r) >= arccosh sqrt(H+1) with equality at r = sqrt(H+1); Y_0 = |log r|; Y_H(r) = Y_H(s) iff r = s or
      r s = H + 1.
  (3) eq:transfer:  V_H(r,s,theta)  [Definition (eq:K),(eq:V) with phi = f_k at shift H, f_k from eq:fk]
                  = V_0(e^{Y_H(r)}, e^{Y_H(s)}, theta)  [same definition at shift 0, f_k from eq:fk with H = 0]
                    + [cosh(m log(r/s)) - cosh(m (Y_H(r) - Y_H(s)))]
      and eq:VH (cosh form with L_k);  n in {2,3,4,7,19,100}, H in {0, 1e-6, 0.3, 1, 7.5, 1000},
      random radii in [1e-3, 1e3], special pairs (r s = H+1; r = sqrt(H+1); r = 1; s = 1; r/s = 1 + 1e-12).
  (4) sign of the bracket: >= 0 always, > 0 if H > 0 and r != s; = 0 iff (H = 0 and (log r)(log s) >= 0) or r = s.
  (5) the case Y_H(r) = Y_H(s), r != s (i.e. r s = H+1): V_H = F_n(theta) + cosh(m log(r/s)) - 1 > 0, with
      equality V_H = cosh(m log(r/s)) - 1 at the Fejer zeros.
  (6) symmetry V_H(r,s,theta) = V_H(s,r,theta) (used silently when PC(n), stated for s < r, is applied).
  (8) consistency of Sections 5 and 6 for n = 3, where eq:fk has only the term b = 0, so that the shifted system
      IS S_alpha with alpha = H + 1: V_H (from f_k) = [cosh m(u-v) - cosh m sigma] + V_inf(sigma, theta) with
      r = sqrt(H+1) e^u, sigma = log(cosh u/cosh v) = log(cosh Y_H(r)/cosh Y_H(s)).   [mpmath, 60 digits]
  (7) FLOAT ONLY (nrcore, information): for n in {2,3,4,7} and H in {0, 0.5, 5, 50}, min of V_H over a grid of
      radius pairs and 8n angles is positive, and V_H >= V_0(mapped radii) there.
"""
import os
import sys
import time
import math
import random
from functools import lru_cache

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..'))     # code/nrcore.py (trusted helper)

NS = (2, 3, 4, 7, 19, 100)
FAIL = []


def check(cond, msg):
    if not cond:
        FAIL.append(msg)
        print("   *** FAIL:", msg)


def c(k, n):
    return mp.mpf(n - k) / n


@lru_cache(maxsize=None)
def fk_coeffs(m, k):
    """exact integer coefficients m!/(b! (b+k)! (m-2b-k)!), b = 0..floor((m-k)/2), of eq:fk (trinomial coefficients)"""
    fm = math.factorial(m)
    return tuple(fm // (math.factorial(b) * math.factorial(b + k) * math.factorial(m - 2 * b - k))
                 for b in range(0, (m - k) // 2 + 1))


def f_all(n, H, r):
    """[f_0(r), ..., f_m(r)] from the explicit sum in eq:fk (exact integer coefficients, tables of powers)"""
    m = n - 1
    r = mp.mpf(r)
    A = H + 1 + r * r
    rp, Ap = [mp.mpf(1)], [mp.mpf(1)]
    for _ in range(m):
        rp.append(rp[-1] * r)
        Ap.append(Ap[-1] * A)
    out = []
    for k in range(0, m + 1):
        cs = fk_coeffs(m, k)
        out.append(mp.fsum(cs[b] * rp[2 * b + k] * Ap[m - 2 * b - k] for b in range(len(cs))))
    return out


def h_all(n, y):
    """[h_0(y), ..., h_m(y)] from the explicit sum in eq:hk (exact integer binomials)"""
    m = n - 1
    E = {j: mp.e ** (j * y) for j in range(-m, m + 1)}
    return [mp.fsum(math.comb(m, b) * math.comb(m, b + k) * E[2 * b + k - m] for b in range(0, m - k + 1))
            for k in range(0, m + 1)]


def Y(H, r):
    return mp.acosh((H + 1 + r * r) / (2 * r))


def V_from_phis(n, pr, ps, theta):
    """Definition (eq:K),(eq:V): pr[k] = phi_k(r), ps[k] = phi_k(s), k = 0..m (k = 0 unused)."""
    m = n - 1
    Krs = 1 + 2 * mp.fsum(c(k, n) * pr[k] / ps[k] * mp.cos(k * theta) for k in range(1, m + 1))
    Ksr = 1 + 2 * mp.fsum(c(k, n) * ps[k] / pr[k] * mp.cos(k * theta) for k in range(1, m + 1))
    return (ps[m] ** 2 * Krs + pr[m] ** 2 * Ksr) / (2 * pr[m] * ps[m])


def fejer(n, th):
    s2 = mp.sin(th / 2)
    if abs(s2) < mp.mpf(10) ** (-45):
        return mp.mpf(n)
    return (mp.sin(n * th / 2) / s2) ** 2 / n


def part1():
    print("== (1) eq:fk and eq:hk (sum vs quadrature), Lemma lem:reduction f_k(r) = r^m h_k(Y_H(r)) ==")
    mp.mp.dps = 40
    rnd = random.Random(2)
    for n in (2, 3, 4, 7):
        m = n - 1
        eq = eh = mp.mpf(0)
        for _ in range(3):
            H = mp.mpf(rnd.choice([0, 0.3, 4.0]))
            r = mp.e ** mp.mpf(rnd.uniform(-1.5, 1.5))
            y = mp.mpf(rnd.uniform(-2, 2))
            fs = f_all(n, H, r)
            hs = h_all(n, y)
            for k in range(0, m + 1):
                qf = mp.quad(lambda p: (H + 1 + r * r + 2 * r * mp.cos(p)) ** m * mp.cos(k * p), mp.linspace(0, 2 * mp.pi, 9)) / (2 * mp.pi)
                qh = mp.quad(lambda p: (2 * mp.cosh(y) + 2 * mp.cos(p)) ** m * mp.cos(k * p), mp.linspace(0, 2 * mp.pi, 9)) / (2 * mp.pi)
                eq = max(eq, abs(qf / fs[k] - 1))
                eh = max(eh, abs(qh / hs[k] - 1))
        check(eq < mp.mpf(10) ** (-25) and eh < mp.mpf(10) ** (-25), f"(1) quad n={n}")
        print(f"   n={n}: eq:fk sum vs quadrature rel err {mp.nstr(eq, 3)};  eq:hk sum vs quadrature rel err {mp.nstr(eh, 3)}")
    mp.mp.dps = 60
    for n in NS:
        m = n - 1
        e = mp.mpf(0)
        ev = mp.mpf(0)
        for _ in range(6 if n < 50 else 2):
            H = mp.mpf(rnd.choice([0, 1e-6, 0.3, 1, 7.5, 1000]))
            r = mp.e ** mp.mpf(rnd.uniform(-5, 5))
            fs = f_all(n, H, r)
            y = Y(H, r)
            hs = h_all(n, y)
            for k in range(0, m + 1):
                e = max(e, abs(fs[k] / (r ** m * hs[k]) - 1))
            ev = max(ev, abs(hs[m] - 1), abs(h_all(n, -y)[0] / hs[0] - 1), abs(h_all(n, mp.mpf(0))[1 if m >= 1 else 0] / mp.binomial(2 * m, m - 1) - 1))
        check(e < mp.mpf(10) ** (-45) and ev < mp.mpf(10) ** (-45), f"(1) reduction n={n}")
        print(f"   n={n:4d}: max rel err of f_k(r) = r^m h_k(Y_H(r)), k = 0..m: {mp.nstr(e, 3)};  h_m = 1, h_k even, h_k(0) = C(2m,m-k): {mp.nstr(ev, 3)}")


def part2():
    print("== (2) eq:Ylip and the other statements of Lemma lem:reduction about Y_H   [mpmath, 60 digits] ==")
    mp.mp.dps = 60
    rnd = random.Random(9)
    bad = 0
    worst_pos = mp.mpf(0)            # largest ratio for H > 0
    cnt = 0
    for _ in range(30000):
        H = mp.mpf(0) if rnd.random() < 0.25 else mp.mpf(10) ** mp.mpf(rnd.uniform(-8, 6))
        r = mp.e ** mp.mpf(rnd.uniform(-9, 9))
        if rnd.random() < 0.3:
            s = r * mp.e ** (mp.mpf(10) ** mp.mpf(rnd.uniform(-20, -1)))
        else:
            s = mp.e ** mp.mpf(rnd.uniform(-9, 9))
        if r == s:
            continue
        cnt += 1
        dY = abs(Y(H, r) - Y(H, s))
        dl = abs(mp.log(r) - mp.log(s))
        if H > 0:
            if not dY < dl:
                bad += 1
            worst_pos = max(worst_pos, dY / dl)
        else:
            same_side = (mp.log(r) * mp.log(s) >= 0)
            if same_side:
                if abs(dY - dl) > mp.mpf(10) ** (-50) * (1 + dl):
                    bad += 1
            else:
                if not dY < dl:
                    bad += 1
    check(bad == 0, "(2) Lipschitz")
    print(f"   {cnt} random pairs (25% with H = 0, 30% near-diagonal): violations: {bad};  max ratio for H > 0: 1 - {mp.nstr(1 - worst_pos, 4)}")
    e = mp.mpf(0)
    ok = True
    for H in (mp.mpf(0), mp.mpf('1e-6'), mp.mpf('0.3'), mp.mpf(1), mp.mpf('7.5'), mp.mpf(1000)):
        ymin = mp.acosh(mp.sqrt(H + 1))
        e = max(e, abs(Y(H, mp.sqrt(H + 1)) - ymin))
        for _ in range(200):
            r = mp.e ** mp.mpf(rnd.uniform(-9, 9))
            ok &= Y(H, r) >= ymin - mp.mpf(10) ** (-50)
            # Y_H(r) = Y_H((H+1)/r)
            e = max(e, abs(Y(H, r) - Y(H, (H + 1) / r)))
            # e^{Y_H} >= sqrt(H+1) + sqrt(H)   (used in Theorem thm:explicitH)
            ok &= mp.e ** Y(H, r) >= (mp.sqrt(H + 1) + mp.sqrt(H)) * (1 - mp.mpf(10) ** (-50))
            if H == 0:
                e = max(e, abs(Y(H, r) - abs(mp.log(r))))
    check(ok and e < mp.mpf(10) ** (-50), "(2) Y_H facts")
    print(f"   Y_H >= arccosh sqrt(H+1) (equality at r = sqrt(H+1)), Y_H(r) = Y_H((H+1)/r), Y_0 = |log r|: ok = {ok}, max err {mp.nstr(e, 3)}")


def special_pairs(H, rnd):
    out = []
    for _ in range(4):
        out.append((mp.e ** mp.mpf(rnd.uniform(-7, 7)), mp.e ** mp.mpf(rnd.uniform(-7, 7)), 'random'))
    r = mp.e ** mp.mpf(rnd.uniform(0.1, 3))
    out.append((r, (H + 1) / r, 'rs=H+1'))
    out.append((mp.sqrt(H + 1), mp.mpf('2.5'), 'r=sqrt(H+1)'))
    out.append((mp.mpf(1), mp.mpf('0.4'), 'r=1'))
    out.append((mp.mpf('3.1'), mp.mpf(1), 's=1'))
    out.append((mp.mpf('1.7'), mp.mpf('1.7') * (1 + mp.mpf('1e-12')), 'near-diag'))
    out.append((mp.mpf('0.5'), mp.mpf('3'), 'opposite sides of 1'))
    return out


def part3456():
    print("== (3) eq:transfer and eq:VH; (4) sign of the bracket; (5) case Y_H(r) = Y_H(s), r != s; (6) symmetry   [mpmath, 60 digits] ==")
    mp.mp.dps = 60
    rnd = random.Random(31)
    for n in NS:
        t0 = time.time()
        m = n - 1
        e_tr = e_vh = e_sym = e_case = mp.mpf(0)
        bad_sign = 0
        cnt = 0
        min_br_pos = mp.inf
        Hs = (0, '1e-6', '0.3', 1, '7.5', 1000) if n < 50 else (0, '0.3', 1000)
        for Hs_ in Hs:
            H = mp.mpf(Hs_)
            pairs = special_pairs(H, rnd)
            if n >= 50:
                pairs = pairs[:2] + pairs[4:]
                pairs = [(r, s, t) for (r, s, t) in pairs if abs(mp.log(r / s)) * m < 1500]
            for (r, s, tag) in pairs:
                fr, fs = f_all(n, H, r), f_all(n, H, s)
                Yr, Ys = Y(H, r), Y(H, s)
                if tag == 'rs=H+1':
                    Ys = Yr                                 # exact equality of the mapped radii
                R, S = mp.e ** Yr, mp.e ** Ys
                f0R, f0S = f_all(n, mp.mpf(0), R), f_all(n, mp.mpf(0), S)
                hr, hs = h_all(n, Yr), h_all(n, Ys)
                bracket = mp.cosh(m * mp.log(r / s)) - mp.cosh(m * (Yr - Ys))
                scale = mp.cosh(m * mp.log(r / s))
                # (4) sign of the bracket
                if r != s:
                    if H > 0:
                        if not bracket > 0:
                            bad_sign += 1
                        min_br_pos = min(min_br_pos, bracket / (scale - 1))
                    else:
                        if mp.log(r) * mp.log(s) >= 0:
                            if abs(bracket) > mp.mpf(10) ** (-45) * scale:
                                bad_sign += 1
                        elif not bracket > 0:
                            bad_sign += 1
                thetas = [mp.mpf(rnd.uniform(0, 6.3)), 2 * mp.pi / n, mp.pi, mp.mpf(0)]
                for th in thetas:
                    cnt += 1
                    VH = V_from_phis(n, fr, fs, th)                        # shifted problem, raw definition
                    V0 = V_from_phis(n, f0R, f0S, th)                      # unshifted problem at mapped radii
                    e_tr = max(e_tr, abs(VH - (V0 + bracket)) / scale)
                    # eq:VH
                    vh = scale + 2 * mp.fsum(c(k, n) * mp.cosh(mp.log(hr[k] / hs[k])) * mp.cos(k * th) for k in range(1, m + 1))
                    e_vh = max(e_vh, abs(VH - vh) / scale)
                    e_sym = max(e_sym, abs(VH - V_from_phis(n, fs, fr, th)) / scale)
                    if tag == 'rs=H+1':
                        e_case = max(e_case, abs(VH - (fejer(n, th) + scale - 1)) / scale)
                        check(VH > 0, f"(5) positivity n={n} H={H}")
        check(e_tr < mp.mpf(10) ** (-45) and e_vh < mp.mpf(10) ** (-45) and e_sym < mp.mpf(10) ** (-45)
              and e_case < mp.mpf(10) ** (-45) and bad_sign == 0, f"(3)-(6) n={n}: {e_tr} {e_vh} {e_sym} {e_case} {bad_sign}")
        print(f"   n={n:4d}: {cnt} points; eq:transfer rel err {mp.nstr(e_tr, 3)}; eq:VH rel err {mp.nstr(e_vh, 3)}; symmetry {mp.nstr(e_sym, 3)}; "
              f"case rs=H+1: |V_H - (F_n + cosh(m log(r/s)) - 1)| rel {mp.nstr(e_case, 3)}; bracket sign violations {bad_sign}; "
              f"min bracket/(cosh-1) for H>0: {mp.nstr(min_br_pos, 3)}   [{time.time() - t0:.1f}s]")


def part7_float():
    print("== (7) FLOAT ONLY (nrcore): V_H > 0 and V_H >= V_0(mapped radii) on grids, n in {2,3,4,7} ==")
    import numpy as np
    import nrcore as nc
    for n in (2, 3, 4, 7):
        m = n - 1
        rows = []
        for H in (0.0, 0.5, 5.0, 50.0):
            lr = np.linspace(-4, 4, 81)
            rs = np.exp(lr) * np.sqrt(H + 1)
            Ys = nc.Ymap(H, rs)
            psi = nc.log_h(n, Ys)
            vmin = np.inf
            dmin = np.inf
            for i in range(len(rs)):
                for j in range(i):
                    lrat = np.log(rs[i] / rs[j])
                    if abs(lrat) < 1e-9:
                        continue
                    VH = nc.pair_V(n, psi[i], psi[j], lrat)                  # V_H / cosh(m log(r/s))
                    dY = Ys[i] - Ys[j]
                    if abs(dY) > 1e-9:
                        V0 = nc.pair_V(n, psi[i], psi[j], dY)                # V_0(mapped) / cosh(m dY)
                        # V_H - V_0 = cosh(m lrat) - cosh(m dY)  >= 0
                        diff = VH * np.cosh(m * lrat) - V0 * np.cosh(m * dY) - (np.cosh(m * lrat) - np.cosh(m * dY))
                        dmin = min(dmin, -np.max(np.abs(diff)) / np.cosh(m * lrat))
                    vmin = min(vmin, VH.min() * np.cosh(m * lrat) / (np.cosh(m * lrat) - 1))
            rows.append((H, vmin, -dmin))
        check(all(v > 0 for (_, v, _) in rows), f"(7) n={n}")
        print(f"   n={n}: " + ";  ".join(f"H={H:g}: min V_H/(cosh(m log(r/s))-1) = {v:.4f}, identity defect {d:.1e}" for (H, v, d) in rows))


def part8_n3():
    print("== (8) n = 3: shifted system = S_alpha with alpha = H+1; transfer decomposition vs Theorem B decomposition   [mpmath, 60 digits] ==")
    mp.mp.dps = 60
    rnd = random.Random(77)
    n, m = 3, 2
    worst = mp.mpf(0)
    for _ in range(40):
        H = mp.mpf(rnd.choice([0, 0.2, 1, 9, 400]))
        u = mp.mpf(rnd.uniform(-3, 3))
        v = mp.mpf(rnd.uniform(-3, 3))
        r = mp.sqrt(H + 1) * mp.e ** u
        s = mp.sqrt(H + 1) * mp.e ** v
        th = mp.mpf(rnd.uniform(0, 6.3))
        VH = V_from_phis(n, f_all(n, H, r), f_all(n, H, s), th)
        sigma = mp.log(mp.cosh(u) / mp.cosh(v))
        sig2 = mp.log(mp.cosh(Y(H, r)) / mp.cosh(Y(H, s)))
        Vinf = mp.cosh(m * sigma) + 2 * mp.fsum(c(k, n) * mp.cosh((m - k) * sigma) * mp.cos(k * th) for k in range(1, m + 1))
        VB = (mp.cosh(m * (u - v)) - mp.cosh(m * sigma)) + Vinf
        worst = max(worst, abs(VH - VB) / mp.cosh(m * (u - v)), abs(sigma - sig2))
    check(worst < mp.mpf(10) ** (-50), "(8) n=3")
    print(f"   40 random (H, r, s, theta): max defect {mp.nstr(worst, 3)}")


if __name__ == "__main__":
    t00 = time.time()
    part1()
    part2()
    part3456()
    part8_n3()
    part7_float()
    print(f"total time {time.time() - t00:.1f}s")
    print("RESULT:", "ALL CHECKS PASSED" if not FAIL else f"{len(FAIL)} FAILURES: {FAIL}")
