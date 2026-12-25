#!/usr/bin/env python3
"""R9-explicit-rederive_transfer_explicitH.py

Checks for Step 4 of the referee task: do Theorem thm:explicitH and Corollary cor:annulus follow?
mpmath (50 digits) for (T1)-(T5): NUMERICAL (not interval) but far from any rounding issue;
(T6) is a FLOAT64 search (falsification attempt, evidence only).

 (T1) f_k(r) = r^m h_k(Y_H(r))  with f_k from the multinomial sum (eq:fk) and h_k from (eq:hk)   [Lemma lem:reduction]
 (T2) V_H from the DEFINITION (eq:K)-(eq:V) with phi_k = f_k  equals  (eq:VH)  equals the right side of (eq:transfer);
      the bracket of (eq:transfer) is >= 0 and  > 0 for H > 0, r != s.
 (T3) e^{2 Y_H(r)} >= (sqrt(H+1)+sqrt(H))^2 >= 4H + 1  for all r;  equality in the first at r = sqrt(H+1);
      exact: (sqrt(H+1)+sqrt(H))^2 >= 2 n^3  <=>  H >= n^3/2 - 1/2 + 1/(8 n^3)   (so H >= n^3/2 has a little room).
 (T4) for H >= n^3/2: V_H(r,s,theta) > 0 for sampled r != s (including r s = H+1, where Y_H(r) = Y_H(s), and
      r/s = 1 +- 1e-6), theta on a grid containing the Fejer zeros; and V_H >= D_1 + bracket (the bound of the proof).
 (T5) bookkeeping of Proposition prop:criterion for configurations with points at the origin and repeated points:
      for ANY configuration x (not nec. a solution), N = {i : r_i > 0}, n' = |N|,
        sum_{pairs in N} 2 phi_m(r_i) phi_m(r_j) V(r_i,r_j,th_i-th_j) + (n-n') sum_{i in N} phi_m(r_i)^2
          = sum_{i in N} phi_m(r_i)^2 sum_k (2 c_k/phi_k(r_i)) Re( e^{-i k th_i} E_k(x) ),
      which reduces to (eq:pairidentity) when E(x) = 0.
 (T6) least-squares search for solutions of E(x; H) = 0 with H = n^3/2, n = 3,4,5,6, from random starts (including
      starts with repeated points and with points at the origin): every converged nonzero solution should be a
      regular n-gon.
"""
import os
import sys
import time
from math import comb, factorial

import mpmath as mp
import numpy as np
from scipy.optimize import least_squares

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import nrcore  # noqa: E402

mp.mp.dps = 50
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


def f_direct(n, H, r):
    """[f_k(r)], k = 0..m, from the multinomial sum (eq:fk)."""
    m = n - 1
    A = H + 1 + r * r
    out = []
    for k in range(m + 1):
        s = mp.mpf(0)
        for b in range((m - k) // 2 + 1):
            s += mp.mpf(factorial(m)) / (factorial(b) * factorial(b + k) * factorial(m - 2 * b - k)) * r**(2 * b + k) * A**(m - 2 * b - k)
        out.append(s)
    return out


def h_all(n, y):
    m = n - 1
    return [sum(comb(m, b) * comb(m, b + k) * mp.exp((2 * b + k - m) * y) for b in range(m - k + 1)) for k in range(m + 1)]


def YH(H, r):
    return mp.acosh((H + 1 + r * r) / (2 * r))


def V_def(n, fr, fs, th):
    """pair kernel from the definition (eq:K), (eq:V) with phi = f (lists k = 0..m)."""
    m = n - 1
    Krs = 1 + 2 * sum((1 - mp.mpf(k) / n) * fr[k] / fs[k] * mp.cos(k * th) for k in range(1, m + 1))
    Ksr = 1 + 2 * sum((1 - mp.mpf(k) / n) * fs[k] / fr[k] * mp.cos(k * th) for k in range(1, m + 1))
    return (fs[m]**2 * Krs + fr[m]**2 * Ksr) / (2 * fr[m] * fs[m])


rng = np.random.default_rng(20261225)
TOL = mp.mpf(10)**(-38)

# ---------------------------------------------------------------- (T1), (T2), (T3)
cnt = 0
minbr = mp.inf
for n in (3, 4, 5, 7, 10, 14):
    m = n - 1
    for H in (mp.mpf(0), mp.mpf('0.01'), mp.mpf(1), mp.mpf(n**3) / 2, mp.mpf(40 * n**3)):
        for _ in range(6):
            r = mp.sqrt(H + 1) * mp.exp(mp.mpf(float(rng.uniform(-3, 3))))
            s = mp.sqrt(H + 1) * mp.exp(mp.mpf(float(rng.uniform(-3, 3))))
            th = mp.mpf(float(rng.uniform(0, 2 * np.pi)))
            fr, fs = f_direct(n, H, r), f_direct(n, H, s)
            Yr, Ys = YH(H, r), YH(H, s)
            hr, hs = h_all(n, Yr), h_all(n, Ys)
            for k in range(m + 1):
                check(abs(fr[k] - r**m * hr[k]) <= TOL * fr[k], f"(T1) n={n} H={H} k={k}")
            check(abs(fr[m] - r**m) <= TOL * fr[m], "(T1) f_m = r^m")
            Vd = V_def(n, fr, fs, th)
            Lk = [mp.log(hr[k] / hs[k]) for k in range(m + 1)]
            Vvh = mp.cosh(m * mp.log(r / s)) + 2 * sum((1 - mp.mpf(k) / n) * mp.cosh(Lk[k]) * mp.cos(k * th) for k in range(1, m + 1))
            V0 = mp.cosh(m * (Yr - Ys)) + 2 * sum((1 - mp.mpf(k) / n) * mp.cosh(Lk[k]) * mp.cos(k * th) for k in range(1, m + 1))
            br = mp.cosh(m * mp.log(r / s)) - mp.cosh(m * (Yr - Ys))
            scale = mp.cosh(m * mp.log(r / s))
            check(abs(Vd - Vvh) <= TOL * scale * 10, f"(T2) definition vs (eq:VH) n={n} H={H}")
            check(abs(Vd - (V0 + br)) <= TOL * scale * 10, f"(T2) (eq:transfer) n={n} H={H}")
            check(br >= -TOL * scale and (H == 0 or br > 0), f"(T2) bracket sign n={n} H={H}")
            check(abs(Yr - Ys) <= abs(mp.log(r / s)) * (1 + TOL), "(T2) (eq:Ylip)")
            if H > 0:
                minbr = min(minbr, br / scale)
            E = (mp.sqrt(H + 1) + mp.sqrt(H))**2
            check(mp.exp(2 * Yr) >= E * (1 - TOL) and E >= 4 * H + 1 - TOL, f"(T3) n={n} H={H}")
            cnt += 1
    for H in (mp.mpf(n**3) / 2, mp.mpf('0.3')):
        check(abs(mp.exp(2 * YH(H, mp.sqrt(H + 1))) - (mp.sqrt(H + 1) + mp.sqrt(H))**2) <= TOL * (1 + 4 * H), "(T3) equality at sqrt(H+1)")
    Hmin = mp.mpf(n**3) / 2 - mp.mpf(1) / 2 + 1 / mp.mpf(8 * n**3)
    check(abs((mp.sqrt(Hmin + 1) + mp.sqrt(Hmin))**2 - 2 * n**3) <= TOL * n**3, f"(T3) exact minimal H n={n}")
print(f"[mp] (T1)-(T3): {cnt} random (n,H,r,s,theta) samples ok: {ok};  min bracket/cosh(m log r/s) for H>0: {mp.nstr(minbr,5)}   t={time.time()-t0:.1f}s")

# ---------------------------------------------------------------- (T4)
minV = mp.inf
minVrel = mp.inf
cnt = 0
for n in (3, 4, 5, 8, 12, 18):
    m = n - 1
    c = [1 - mp.mpf(k) / n for k in range(n + 1)]
    for H in (mp.mpf(n**3) / 2, mp.mpf(n**3) / 2 * (1 + mp.mpf(10)**(-9)), mp.mpf(n**3), mp.mpf(25 * n**3)):
        R0 = mp.sqrt(H + 1)
        pairs = []
        for _ in range(5):
            pairs.append((R0 * mp.exp(mp.mpf(float(rng.uniform(-4, 4)))), R0 * mp.exp(mp.mpf(float(rng.uniform(-4, 4))))))
        for u in ('0.5', '1e-3', '3', '1e-7'):
            rr = R0 * mp.exp(mp.mpf(u))
            pairs.append((rr, (H + 1) / rr))                      # Y_H(r) = Y_H(s), r != s
        for u in ('0', '0.7', '-2'):
            rr = R0 * mp.exp(mp.mpf(u))
            pairs.append((rr, rr * (1 + mp.mpf(10)**(-6))))        # near the diagonal
            pairs.append((rr, rr * (1 - mp.mpf(10)**(-6))))
        thetas = [2 * mp.pi * l / n for l in range(1, n)] + [mp.pi * p / (2 * n) for p in range(0, 4 * n + 1, 3)] + [mp.pi]
        for (r, s) in pairs:
            Yr, Ys = YH(H, r), YH(H, s)
            check(mp.exp(2 * min(Yr, Ys)) >= 2 * n**3 * (1 - TOL), "(T4) hypothesis e^{2Y} >= 2n^3")
            hr, hs = h_all(n, Yr), h_all(n, Ys)
            Lk = [mp.log(hr[k] / hs[k]) for k in range(m + 1)]
            d = [mp.cosh(m * (Yr - Ys))] + [c[k] * mp.cosh(Lk[k]) for k in range(1, m + 1)] + [mp.mpf(0), mp.mpf(0)]
            D1 = d[0] - 2 * d[1] + d[2]
            br = mp.cosh(m * mp.log(r / s)) - d[0]
            same = abs(Yr - Ys) <= mp.mpf(10)**(-40)
            if same:
                check(br > 0 and all(abs(v) <= mp.mpf(10)**(-35) for v in Lk), "(T4) equal Y: L_k = 0 and bracket > 0")
            else:
                check(D1 > 0, "(T4) D_1 > 0")
            for th in thetas:
                V = mp.cosh(m * mp.log(r / s)) + 2 * sum(d[k] * mp.cos(k * th) for k in range(1, m + 1))
                lower = br if same else D1 + br
                check(V > 0 and V >= lower * (1 - mp.mpf(10)**(-30)), f"(T4) V_H > 0 n={n} H={mp.nstr(H,8)} r={mp.nstr(r,6)} s={mp.nstr(s,6)} th={mp.nstr(th,5)}")
                minV = min(minV, V)
                minVrel = min(minVrel, V / (mp.cosh(m * mp.log(r / s)) - 1))
            cnt += 1
print(f"[mp] (T4): {cnt} pairs x angles (incl. all Fejer zeros): V_H > 0 everywhere: {ok};  min V_H = {mp.nstr(minV,6)}, "
      f"min V_H/(cosh(m log r/s) - 1) = {mp.nstr(minVrel,6)}   t={time.time()-t0:.1f}s")

# ---------------------------------------------------------------- (T5)
cnt = 0
for n in (3, 4, 6, 9):
    m = n - 1
    for H in (mp.mpf(0), mp.mpf(2), mp.mpf(n**3) / 2):
        for trial in range(4):
            r = [mp.mpf(float(v)) for v in np.exp(rng.uniform(-1.5, 2.5, n))]
            th = [mp.mpf(float(v)) for v in rng.uniform(0, 2 * np.pi, n)]
            if trial >= 1:
                r[0] = mp.mpf(0)                                   # a point at the origin
            if trial >= 2 and n >= 4:
                r[1] = mp.mpf(0)
            if trial >= 2:
                r[-1], th[-1] = r[-2], th[-2]                      # a repeated point
            if trial == 3:
                r[-2] = r[-1] = r[2 if n > 3 else 1]               # equal radii, different angles
            N = [i for i in range(n) if r[i] > 0]
            f = {i: f_direct(n, H, r[i]) for i in N}
            E = [None] + [sum(f[j][k] * mp.expjpi(k * th[j] / mp.pi) for j in N) for k in range(1, m + 1)]
            lhs = mp.mpf(0)
            for a_ in range(len(N)):
                for b_ in range(a_ + 1, len(N)):
                    i, j = N[a_], N[b_]
                    lhs += 2 * f[i][m] * f[j][m] * V_def(n, f[i], f[j], th[i] - th[j])
            lhs += (n - len(N)) * sum(f[i][m]**2 for i in N)
            rhs = sum(f[i][m]**2 * sum(2 * (1 - mp.mpf(k) / n) / f[i][k] * mp.re(mp.expjpi(-k * th[i] / mp.pi) * E[k])
                                       for k in range(1, m + 1)) for i in N)
            scale = sum(f[i][m]**2 for i in N) * n * n + abs(lhs)
            check(abs(lhs - rhs) <= mp.mpf(10)**(-30) * scale, f"(T5) n={n} H={H} trial={trial}: {mp.nstr(lhs,10)} vs {mp.nstr(rhs,10)}")
            cnt += 1
print(f"[mp] (T5): generalised pair identity (with zeros / repeated points) on {cnt} random configurations: {ok}   t={time.time()-t0:.1f}s")


# ---------------------------------------------------------------- (T6) float search
def residual(v, n, H):
    x = v[:n] + 1j * v[n:]
    m = n - 1
    r = np.abs(x)
    nz = r > 1e-300
    if not nz.any():
        return np.zeros(2 * m)
    lf = nrcore.log_f_direct(n, H, r[nz])            # (n', m+1)
    th = np.angle(x[nz])
    k = np.arange(1, m + 1)
    # scale equation k by (H+1)^(m-k) * R^k type factor to keep things O(1): divide by f_k at the rms radius
    R = np.sqrt((r**2).mean()) + 1e-300
    lref = nrcore.log_f_direct(n, H, [R])[0, 1:]
    Ek = (np.exp(lf[:, 1:] - lref[None, :]) * np.exp(1j * np.outer(th, k))).sum(axis=0)
    return np.r_[Ek.real, Ek.imag]


def is_polygon(x, tol=1e-6):
    n = len(x)
    r = np.abs(x)
    if r.max() < 1e-12:
        return False
    if (r.max() - r.min()) / r.max() > tol:
        return False
    ps = [abs((x / r.max())**k).sum() if False else abs(((x / r.max())**k).sum()) for k in range(1, n)]
    return max(ps) < tol * n


found_poly = found_zero = found_other = notconv = 0
others = []
for n in (3, 4, 5, 6):
    H = n**3 / 2
    R0 = np.sqrt(H + 1)
    for trial in range(60):
        kind = trial % 4
        x0 = R0 * np.exp(rng.uniform(-1.5, 1.5, n)) * np.exp(1j * rng.uniform(0, 2 * np.pi, n))
        if kind == 1:
            x0[0] = 0.0                                 # start with a point at the origin
        if kind == 2:
            x0[1] = x0[0]                               # start with a repeated point
        if kind == 3:
            x0 = x0 * 0.05                              # start near the zero configuration
        sol = least_squares(residual, np.r_[x0.real, x0.imag], args=(n, H), xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=4000)
        x = sol.x[:n] + 1j * sol.x[n:]
        res = np.abs(nrcore.E_residuals(x, H)).max() if np.abs(x).min() > 0 else np.inf
        rel = np.abs(x).max() / R0
        if rel < 1e-6:
            found_zero += 1
        elif res < 1e-9 and is_polygon(x):
            found_poly += 1
        elif res < 1e-9:
            found_other += 1
            others.append((n, x))
        else:
            notconv += 1
print(f"[float] (T6): H = n^3/2, n = 3..6, 240 random starts: converged to regular n-gon: {found_poly}; collapsed to 0: {found_zero}; "
      f"not converged (residual > 1e-9): {notconv}; converged NON-polygonal solutions: {found_other}")
check(found_other == 0, "(T6) a non-polygonal solution was found at H = n^3/2 !")
for (n, x) in others[:3]:
    print("   candidate counterexample:", n, x)

print("RESULT:", "ALL CHECKS PASSED" if ok else f"{nfail} FAILURES", f"  total time {time.time()-t0:.1f}s")
sys.exit(0 if ok else 1)
