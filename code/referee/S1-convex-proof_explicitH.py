#!/usr/bin/env python3
"""Referee S1-convex-proof: checks for Corollary cor:pairsfar, Theorem thm:explicitH and Corollary cor:annulus
(paper/main.tex, Section 8), starting from the DEFINITIONS (eq:fk, eq:K, eq:V), not from the formulas the
proofs use.

All of this is NUMERICAL EVIDENCE (mpmath, 40 digits; no interval arithmetic), except H0 which is exact.

  H0  exact (Fractions): the hypothesis (sqrt(H+1)+sqrt(H))^2 >= X_n is equivalent to H >= (X_n-1)^2/(4 X_n);
      H >= X_n/4 and H >= 3n^3/16 are sufficient; for n = 3 every H >= 0 qualifies.
  H1  f_k of eq:fk (explicit sum) == Fourier integral (quadrature) == r^m h_k(Y_H(r))   (Lemma lem:reduction)
  H2  e^{Y_H(r)} >= sqrt(H+1) + sqrt(H), with equality at r = sqrt(H+1)
  H3  V_H from the definition eq:K/eq:V with phi = f  ==  eq:VH  ==  right-hand side of eq:transfer;
      bracket of eq:transfer >= 0, > 0 for H > 0 and r != s
  H4  Theorem thm:explicitH at the boundary of its hypothesis, H = (X_n-1)^2/(4X_n), and at X_n/4, 3n^3/16:
      V_H(r,s,theta) > 0 for r != s on a grid of theta, for random and special pairs (r,s):
      r/s = 1 + 1e-6;  r s = H+1 (equal mapped radii, r != s);  r = sqrt(H+1);  very small / very large radii.
      Also the quantitative form of the proof:  V_H >= Delta_1 + bracket  (Delta_1 of Theorem thm:convex at
      (max Y, min Y)) if the mapped radii differ, V_H = F_n + cosh(m log(r/s)) - 1 if they coincide.
  H5  Corollary cor:pairsfar: V_0(r,s,theta) > 0 for r != s with min(|log r|,|log s|) >= (1/2) log X_n, for
      both radii outside, both inside, and one on each side of the unit circle; s = 1/r.
      n = 3 (hypothesis void): all pairs r != s, including r = 1 or s = 1, and comparison with the closed
      form of min over theta.
  H6  The identity behind Proposition prop:criterion, for ARBITRARY configurations (not only solutions):
      sum_j K(r_j, r_i, theta_j - theta_i) = n + 2 sum_k c_k Re(e^{-ik theta_i} E_k(x)) / f_k(r_i)   (r_i > 0),
      including configurations with points at the origin and with repeated points; and that for a regular
      n-gon E_k = 0 (k = 1..m).  This is what Corollary cor:annulus uses for the nonzero points.
"""
import os
import random
import sys
import time
from fractions import Fraction as Fr

import mpmath as mp
from mpmath import mpf

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..'))

mp.mp.dps = 40
FAIL = []


def check(name, ok, extra=""):
    print(f"  [{'ok' if ok else 'FAIL'}] {name}{(' -- ' + extra) if extra else ''}", flush=True)
    if not ok:
        FAIL.append(name)


def X_n(n):
    return Fr(1) if n == 3 else Fr((n - 1) * (3 * n * n - 13 * n + 16), 4)


def f_all(n, H, r):
    """f_k(r), k = 0..m, from the explicit sum in eq:fk."""
    m = n - 1
    A = H + 1 + r * r
    out = []
    for k in range(m + 1):
        s = mpf(0)
        for b in range((m - k) // 2 + 1):
            s += mp.factorial(m) / (mp.factorial(b) * mp.factorial(b + k) * mp.factorial(m - 2 * b - k)) \
                * r ** (2 * b + k) * A ** (m - 2 * b - k)
        out.append(s)
    return out


def h_all(n, y):
    m = n - 1
    return [sum(mp.binomial(m, b) * mp.binomial(m, b + k) * mp.exp((2 * b + k - m) * y) for b in range(m - k + 1))
            for k in range(m + 1)]


def Y(H, r):
    return mp.acosh((H + 1 + r * r) / (2 * r))


def V_def(n, fr, fs, r, s, th):
    """V_f(r,s,theta) from eq:K and eq:V (phi_m(r) = r^m)."""
    m = n - 1
    Krs = 1 + 2 * sum((1 - mpf(k) / n) * fr[k] / fs[k] * mp.cos(k * th) for k in range(1, m + 1))
    Ksr = 1 + 2 * sum((1 - mpf(k) / n) * fs[k] / fr[k] * mp.cos(k * th) for k in range(1, m + 1))
    return (fs[m] ** 2 * Krs + fr[m] ** 2 * Ksr) / (2 * fr[m] * fs[m])


def fejer(n, th):
    s = mp.sin(th / 2)
    if abs(s) < mpf(10) ** (-30):
        return mpf(n)
    return (mp.sin(n * th / 2) / s) ** 2 / n


def Delta1(n, hy1, hy2, D):
    """Delta_1 = cosh(mD) - 2 c_1 cosh L_1 + c_2 cosh L_2 of Theorem thm:convex (n >= 3)."""
    m = n - 1
    L1 = mp.log(hy1[1] / hy2[1])
    L2 = mp.log(hy1[2] / hy2[2])
    return mp.cosh(m * D) - 2 * (1 - mpf(1) / n) * mp.cosh(L1) + (1 - mpf(2) / n) * mp.cosh(L2)


def thetas(n, extra=()):
    N = 8 * n
    ths = [2 * mp.pi * p / N for p in range(N // 2 + 1)]
    return ths + list(extra)


def main():
    t0 = time.time()
    rng = random.Random(2612)

    print("H0  hypothesis of thm:explicitH (exact)")
    ok = True
    for n in range(4, 400):
        x = X_n(n)
        h0 = (x - 1) ** 2 / (4 * x)
        # t(H)^2 = 2H + 1 + 2 sqrt(H(H+1)) >= x  <=>  2 sqrt(H(H+1)) >= x - 2H - 1.
        # at H = h0: x - 2 h0 - 1 = (x^2 - 1)/(2x) and 4 h0 (h0+1) = (x^2-1)^2/(4x^2): equality.
        if not (x - 2 * h0 - 1 == (x * x - 1) / (2 * x) and 4 * h0 * (h0 + 1) == ((x * x - 1) / (2 * x)) ** 2):
            ok = False
        if not (h0 < x / 4 < Fr(3 * n ** 3, 16)):
            ok = False
    check("t(H)^2 = X_n exactly at H = (X_n-1)^2/(4X_n); this is < X_n/4 < 3n^3/16 (4 <= n < 400)", ok)
    mp_ok = True
    for n in (4, 5, 8, 20, 100):
        x = X_n(n)
        h0 = mpf(x.numerator) / x.denominator
        h0 = (h0 - 1) ** 2 / (4 * h0)
        for fac, want in ((mpf('0.999999'), False), (mpf(1) + mpf(10) ** (-30), True), (mpf('1.000001'), True)):
            Hh = h0 * fac
            holds = (mp.sqrt(Hh + 1) + mp.sqrt(Hh)) ** 2 >= mpf(x.numerator) / x.denominator
            if holds != want:
                mp_ok = False
    check("the hypothesis fails just below and holds just above that value (40 digits)", mp_ok)
    check("n = 3: X_3 = 1 and (sqrt(H+1)+sqrt(H))^2 >= 1 for H in {0, 1e-9, 1, 100}",
          all((mp.sqrt(Hh + 1) + mp.sqrt(Hh)) ** 2 >= 1 for Hh in (mpf(0), mpf('1e-9'), mpf(1), mpf(100))))

    print("H1  f_k: explicit sum == Fourier integral == r^m h_k(Y_H(r))")
    worst_int = worst_red = mpf(0)
    for n in (3, 4, 6, 9):
        m = n - 1
        for _ in range(4):
            Hh = mpf(rng.choice([0, 0, 0.3, 2.5, 40]))
            r = mpf(rng.uniform(0.05, 6))
            fr = f_all(n, Hh, r)
            hy = h_all(n, Y(Hh, r))
            for k in range(m + 1):
                integ = mp.quad(lambda psi: (Hh + 1 + r * r + 2 * r * mp.cos(psi)) ** m * mp.cos(k * psi),
                                mp.linspace(0, 2 * mp.pi, 9)) / (2 * mp.pi)
                worst_int = max(worst_int, abs(integ - fr[k]) / fr[k])
                worst_red = max(worst_red, abs(r ** m * hy[k] - fr[k]) / fr[k])
    check("eq:fk sum == integral", worst_int < mpf(10) ** (-25), f"max rel. diff {mp.nstr(worst_int, 3)}")
    check("f_k(r) = r^m h_k(Y_H(r))", worst_red < mpf(10) ** (-30), f"max rel. diff {mp.nstr(worst_red, 3)}")

    print("H2  e^{Y_H(r)} >= sqrt(H+1)+sqrt(H)")
    bad = 0
    worst_eq = mpf(0)
    for _ in range(4000):
        Hh = mpf(10) ** rng.uniform(-6, 5) if rng.random() < 0.9 else mpf(0)
        r = mpf(10) ** rng.uniform(-8, 8)
        if mp.exp(Y(Hh, r)) < (mp.sqrt(Hh + 1) + mp.sqrt(Hh)) * (1 - mpf(10) ** (-30)):
            bad += 1
        r0 = mp.sqrt(Hh + 1)
        worst_eq = max(worst_eq, abs(mp.exp(Y(Hh, r0)) / (mp.sqrt(Hh + 1) + mp.sqrt(Hh)) - 1))
    check("inequality on 4000 random (H, r), H in [0, 1e5], r in [1e-8, 1e8]", bad == 0, f"violations {bad}")
    check("equality at r = sqrt(H+1)", worst_eq < mpf(10) ** (-18),
          f"max rel. diff {mp.nstr(worst_eq, 3)} (acosh near 1 loses half of the digits when H is tiny)")

    print("H3  eq:VH and eq:transfer against the definition eq:K / eq:V")
    w_def = w_tr = mpf(0)
    br_bad = 0
    cnt = 0
    for n in (3, 4, 5, 7, 10):
        m = n - 1
        for _ in range(12):
            Hh = mpf(rng.choice([0, 0, 0.01, 1.7, 30, 800]))
            r = mpf(10) ** rng.uniform(-1.5, 1.5)
            s = mpf(10) ** rng.uniform(-1.5, 1.5)
            fr, fs = f_all(n, Hh, r), f_all(n, Hh, s)
            Yr, Ys = Y(Hh, r), Y(Hh, s)
            hr, hs = h_all(n, Yr), h_all(n, Ys)
            for th in (mpf(0), mp.pi, mpf(rng.uniform(0, 6.28)), 2 * mp.pi / n):
                v_def = V_def(n, fr, fs, r, s, th)
                v_vh = mp.cosh(m * mp.log(r / s)) + 2 * sum((1 - mpf(k) / n) * mp.cosh(mp.log(hr[k] / hs[k]))
                                                             * mp.cos(k * th) for k in range(1, m + 1))
                # V_0 at the mapped radii, from the definition at H = 0
                R1, R2 = mp.exp(Yr), mp.exp(Ys)
                v0 = V_def(n, f_all(n, mpf(0), R1), f_all(n, mpf(0), R2), R1, R2, th)
                bracket = mp.cosh(m * mp.log(r / s)) - mp.cosh(m * (Yr - Ys))
                scale = mp.cosh(m * mp.log(r / s))
                w_def = max(w_def, abs(v_def - v_vh) / scale)
                w_tr = max(w_tr, abs(v_def - (v0 + bracket)) / scale)
                if bracket < -mpf(10) ** (-30) * scale or (Hh > 0 and not bracket > 0):
                    br_bad += 1
                cnt += 1
    check(f"definition == eq:VH ({cnt} samples)", w_def < mpf(10) ** (-30), f"max rel. diff {mp.nstr(w_def, 3)}")
    check("definition == V_0(e^Y(r), e^Y(s)) + bracket (eq:transfer)", w_tr < mpf(10) ** (-28),
          f"max rel. diff {mp.nstr(w_tr, 3)}")
    check("bracket >= 0, and > 0 when H > 0 (r != s)", br_bad == 0, f"violations {br_bad}")

    print("H4  thm:explicitH at and above the boundary of its hypothesis")
    for n in (3, 4, 5, 6, 8, 12):
        m = n - 1
        x = X_n(n)
        xm = mpf(x.numerator) / x.denominator
        Hs = [(xm - 1) ** 2 / (4 * xm), xm / 4, mpf(3 * n ** 3) / 16]
        if n == 3:
            Hs = [mpf(0), mpf('0.05'), mpf(1), mpf(3 * 27) / 16]
        minV = None
        min_slack = None
        bad = cnt = 0
        for Hh in Hs:
            r0 = mp.sqrt(Hh + 1)
            pairs = []
            for _ in range(14):
                pairs.append((r0 * mp.exp(mpf(rng.uniform(-5, 5))), r0 * mp.exp(mpf(rng.uniform(-5, 5)))))
            for _ in range(4):
                a = r0 * mp.exp(mpf(rng.uniform(-3, 3)))
                pairs.append((a, a * (1 + mpf('1e-6'))))            # nearly equal radii
                pairs.append((a, (Hh + 1) / a))                      # equal mapped radii (r s = H+1)
            pairs.append((r0, r0 * mpf('1.01')))                     # the innermost mapped radius
            pairs.append((r0 * mpf('1e-7'), r0 * mpf('3e6')))        # very small / very large
            pairs.append((r0 * mpf('1e-7'), r0 * mpf('1.0000001e-7')))
            for (r, s) in pairs:
                if r == s:
                    continue
                fr, fs = f_all(n, Hh, r), f_all(n, Hh, s)
                Yr, Ys = Y(Hh, r), Y(Hh, s)
                bracket = mp.cosh(m * mp.log(r / s)) - mp.cosh(m * (Yr - Ys))
                scale = mp.cosh(m * mp.log(r / s))
                same = abs(Yr - Ys) < mpf(10) ** (-25)
                if not same:
                    y1, y2 = max(Yr, Ys), min(Yr, Ys)
                    # hypothesis of thm:convex at the mapped radii (up to rounding at the boundary H)
                    if mp.exp(2 * y2) < xm * (1 - mpf(10) ** (-25)):
                        FAIL.append(f"H4: mapped radius below X_n (n={n})")
                    d1 = Delta1(n, h_all(n, y1), h_all(n, y2), y1 - y2)
                    if not d1 > 0:
                        bad += 1
                for th in thetas(n, extra=(2 * mp.pi / n, mp.pi * (1 + mpf(1) / n))):
                    v = V_def(n, fr, fs, r, s, th)
                    cnt += 1
                    if not v > 0:
                        bad += 1
                    if same:
                        target = fejer(n, th) + mp.cosh(m * mp.log(r / s)) - 1
                        if abs(v - target) > mpf(10) ** (-20) * scale:
                            bad += 1
                    else:
                        slack = (v - (d1 + bracket)) / scale
                        if slack < -mpf(10) ** (-25):
                            bad += 1
                        if min_slack is None or slack < min_slack:
                            min_slack = slack
                    rel = v / scale
                    if minV is None or rel < minV:
                        minV = rel
        check(f"n = {n:2d}: V_H > 0 and V_H >= Delta_1 + bracket; {cnt} evaluations, H in "
              f"{[mp.nstr(Hh, 6) for Hh in Hs]}", bad == 0,
              f"violations {bad}; min V_H/cosh(m log(r/s)) = {mp.nstr(minV, 4)}; "
              f"min (V_H - Delta_1 - bracket)/cosh = {mp.nstr(min_slack, 3)}; t = {time.time() - t0:.0f}s")

    print("H5  cor:pairsfar (H = 0)")
    for n in (3, 4, 5, 7, 10):
        m = n - 1
        x = X_n(n)
        ymin = mp.log(mpf(x.numerator) / x.denominator) / 2
        bad = cnt = 0
        minV = None
        pairs = []
        for _ in range(10):
            a = ymin + mpf(rng.expovariate(1.0))
            b = ymin + mpf(rng.expovariate(1.0))
            for sa, sb in ((1, 1), (-1, -1), (1, -1), (-1, 1)):
                pairs.append((mp.exp(sa * a), mp.exp(sb * b)))
            pairs.append((mp.exp(a), mp.exp(-a)))                    # s = 1/r
        pairs.append((mp.exp(ymin), mp.exp(ymin) * (1 + mpf('1e-6'))))   # on the boundary of the hypothesis
        pairs.append((mp.exp(ymin), mp.exp(-ymin)) if ymin > 0 else (mpf(1), mpf('1.000001')))
        if n == 3:
            pairs += [(mpf(1), mpf('1.000001')), (mpf(1), mpf(2)), (mpf('0.999'), mpf('1.001')),
                      (mpf('0.5'), mpf(2)), (mpf('1e-6'), mpf(1)), (mpf('0.3'), mpf('0.31'))]
        for (r, s) in pairs:
            if r == s:
                continue
            fr, fs = f_all(n, mpf(0), r), f_all(n, mpf(0), s)
            scale = mp.cosh(m * mp.log(r / s))
            vals = []
            for th in thetas(n, extra=(2 * mp.pi / n,)):
                v = V_def(n, fr, fs, r, s, th)
                vals.append(v)
                cnt += 1
                if not v > 0:
                    bad += 1
            if n == 3:
                # closed form of the minimum over theta: V = cosh(2 tau) + (4/3) c cos(th) + (2/3) cos(2 th)
                tau = mp.log(r / s)
                c = mp.cosh(mp.log(mp.cosh(mp.log(r)) / mp.cosh(mp.log(s))))
                vmin = mp.cosh(2 * tau) - mpf(2) / 3 - c * c / 3 if c <= 2 else mp.cosh(2 * tau) + mpf(2) / 3 - 4 * c / 3
                if not vmin > 0 or min(vals) < vmin - mpf(10) ** (-25) * scale:
                    bad += 1
            rel = min(vals) / scale
            if minV is None or rel < minV:
                minV = rel
        check(f"n = {n:2d}: V_0(r,s,theta) > 0 for {len(pairs)} pairs with min(|log r|,|log s|) >= (1/2) log X_n "
              f"({cnt} evaluations)", bad == 0, f"violations {bad}; min V_0/cosh = {mp.nstr(minV, 4)}")

    print("H6  the identity behind prop:criterion / cor:annulus, arbitrary configurations")
    worst = mpf(0)
    worst_poly = mpf(0)
    cnt = 0
    for n in (3, 4, 6, 8):
        m = n - 1
        for trial in range(6):
            Hh = mpf(rng.choice([0, 0.4, 7]))
            xs = [mp.mpc(rng.uniform(-2, 2), rng.uniform(-2, 2)) for _ in range(n)]
            if trial % 3 == 1:
                xs[0] = mp.mpc(0)                     # a point at the origin
                if n >= 4:
                    xs[1] = mp.mpc(0)
            if trial % 3 == 2:
                xs[1] = xs[0]                         # a repeated point
            rs = [abs(z) for z in xs]
            ths = [mp.arg(z) if z != 0 else mpf(0) for z in xs]
            fs = [f_all(n, Hh, r) if r > 0 else [mpf(0)] * (m + 1) for r in rs]
            E = [sum(fs[j][k] * mp.exp(1j * k * ths[j]) for j in range(n)) for k in range(m + 1)]
            for i in range(n):
                if rs[i] == 0:
                    continue
                lhs = mpf(0)
                for j in range(n):
                    if rs[j] == 0:
                        lhs += 1                      # K(0, R, .) = 1
                    else:
                        lhs += 1 + 2 * sum((1 - mpf(k) / n) * fs[j][k] / fs[i][k] * mp.cos(k * (ths[j] - ths[i]))
                                           for k in range(1, m + 1))
                rhs = n + 2 * sum((1 - mpf(k) / n) * mp.re(mp.exp(-1j * k * ths[i]) * E[k]) / fs[i][k]
                                  for k in range(1, m + 1))
                worst = max(worst, abs(lhs - rhs) / (1 + abs(lhs)))
                cnt += 1
        # regular n-gon: E_k = 0
        R0 = mpf(rng.uniform(0.3, 3))
        ph = mpf(rng.uniform(0, 1))
        Hh = mpf(rng.choice([0, 2.2]))
        fR = f_all(n, Hh, R0)
        for k in range(1, m + 1):
            Ek = sum(fR[k] * mp.exp(1j * k * (ph + 2 * mp.pi * l / n)) for l in range(n))
            worst_poly = max(worst_poly, abs(Ek) / (n * fR[k]))
    check(f"sum_j K(r_j,r_i,.) = n + 2 sum_k c_k Re(e^(-ik th_i) E_k)/f_k(r_i), {cnt} points", worst < mpf(10) ** (-30),
          f"max rel. diff {mp.nstr(worst, 3)}")
    check("regular n-gons solve the system (E_k = 0)", worst_poly < mpf(10) ** (-30),
          f"max |E_k|/(n f_k) = {mp.nstr(worst_poly, 3)}")

    print(f"\ntotal time {time.time() - t0:.0f}s")
    print("ALL CHECKS PASS" if not FAIL else f"FAILED: {FAIL}")
    return 0 if not FAIL else 1


if __name__ == "__main__":
    sys.exit(main())
