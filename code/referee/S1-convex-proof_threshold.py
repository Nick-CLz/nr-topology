#!/usr/bin/env python3
"""Referee S1-convex-proof: where does the CONCLUSION of Theorem thm:convex really fail, and how far below
X_n = (n-1)(3n^2-13n+16)/4 is that?   n = 3..30.

The conclusion at (X, D) (X = e^{2 y_2}, D = y_1 - y_2 > 0) is: Delta_j >= 0 for 1 <= j <= m, Delta_1 > 0.
(Delta_m = (2/n)(cosh L_{m-1} - 1) >= 0 and Delta_n = 1/n always hold, so only 1 <= j <= m-1 matters.)
We use rho_j(X, D) := Delta_j / Delta_j^0 = 1 - (e_{j-1} - 2 e_j + e_{j+1}) / Delta_j^0, with
e_k = 2 c_k sinh((m-k)D - delta_k/2) sinh(delta_k/2), e_0 = e_m = 0 (no cancellation in this form), and its
limit as D -> 0,
    rho_j(X, 0) = I_j / I_j^0 = 1 - (eps_{j-1} - 2 eps_j + eps_{j+1}) / I_j^0,
    eps_k = c_k beta_k (2(m-k) - beta_k),   I_j^0 = 2 (3(n-j) - 2)/n,   beta_k = beta_k(y_2) of eq:beta.

Three levels of reliability:
 (A) FLOAT (double precision): scan of min_j rho_j on a grid of X in [1, X_n] (400 points, geometric) and
     D in [1e-3, 20] (140 points, geometric) plus the limit D -> 0.  Reported: the largest grid value of X at
     which some rho_j < 0, the index j and the value of D of the most negative entry, and whether the failing
     grid values of X form an initial segment [1, X*).
 (B) 40-DIGIT (mpmath): X0 := the largest zero of min_j rho_j(X, 0) in [1, X_n], by bisection.  This is the
     threshold of the infinitesimal (D -> 0) convexity; the scan (A) is used to check that no finite D >= 1e-3
     fails above it.
 (C) EXACT (integers): at rational X just below X0 the conclusion fails at w = 1 + 1e-9 (sign of the exact
     Delta_j), and at rational X just above X0 it holds for all 39 values of w of the exact script
     (w - 1 from 1e-9 to 1e12).
 (A') FLOAT: the smallest rho over all grid points with X > X0;  (B') 40 digits: min_j rho_j at X0(1 +- 1e-4)
     for D in {1e-8, ..., 3}.  Expected picture: Delta_j ~ (D^2/2) I_j(y_2 + D/2), so just below X0 the
     conclusion fails only for D < 2 (y* - y_2), and above X0 it does not fail.

 (D) EXACT: signs at X = 1, 1.001, X0/10, X0/2 for three small values of w - 1 (is the failure set the whole
     interval [1, X0)?).

Output per n: X0, X_n, X_n / X0, X0 / n^3 (= C_n^* of Remark rem:sharpconvex), e^{y*}/n^{3/2} = sqrt(X0/n^3).
For n <= 7 the script reports that no failure was found anywhere in X >= 1.

Usage: python3 S1-convex-proof_threshold.py [nmin nmax]     (default 3 30)
"""
import importlib.util
import os
import sys
import time
from fractions import Fraction as Fr
from math import comb

import mpmath as mp
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..'))

_spec = importlib.util.spec_from_file_location("s1_exact", os.path.join(HERE, "S1-convex-proof_exact.py"))
s1_exact = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(s1_exact)


def X_n(n):
    return 1.0 if n == 3 else (n - 1) * (3 * n * n - 13 * n + 16) / 4.0


def coefs(n):
    m = n - 1
    return [[comb(m, b) * comb(m, b + k) for b in range(m - k + 1)] for k in range(m + 1)]


def horner(cf, u):
    p = np.zeros_like(u)
    for c in reversed(cf):
        p = p * u + float(c)
    return p


def horner_d(cf, u):
    p = np.zeros_like(u)
    dp = np.zeros_like(u)
    for c in reversed(cf):
        dp = dp * u + p
        p = p * u + float(c)
    return p, dp


def rho_float(n, X, D, cfs):
    """rho[j-1, ix, id] for j = 1..m-1 (float64)."""
    m = n - 1
    u2 = 1.0 / X
    u1 = u2[:, None] * np.exp(-2.0 * D)[None, :]
    e = np.zeros((m + 1,) + u1.shape)
    for k in range(1, m):
        N = m - k
        p2 = horner(cfs[k], u2)[:, None]
        p1 = horner(cfs[k], u1)
        # delta_k = log p_k(u2) - log p_k(u1) = -log1p((p1 - p2)/p2), p1 <= p2
        delta = -np.log1p((p1 - p2) / p2)
        e[k] = 2.0 * (1.0 - k / n) * np.sinh(N * D[None, :] - delta / 2.0) * np.sinh(delta / 2.0)
    rho = np.empty((m - 1,) + u1.shape)
    for j in range(1, m):
        q = n - j
        D0 = (2.0 * q * 2.0 * np.sinh(D / 2.0)**2 * np.cosh((q - 1) * D) + 2.0 * np.sinh(D) * np.sinh((q - 1) * D)) / n
        rho[j - 1] = 1.0 - (e[j - 1] - 2.0 * e[j] + e[j + 1]) / D0[None, :]
    return rho


def rho0_float(n, X, cfs):
    """rho0[j-1, ix] = lim_{D->0} rho_j (float64)."""
    m = n - 1
    u = 1.0 / X
    eps = np.zeros((m + 1,) + u.shape)
    for k in range(1, m):
        N = m - k
        p, dp = horner_d(cfs[k], u)
        beta = 2.0 * u * dp / p
        eps[k] = (1.0 - k / n) * beta * (2.0 * N - beta)
    rho0 = np.empty((m - 1,) + u.shape)
    for j in range(1, m):
        q = n - j
        rho0[j - 1] = 1.0 - (eps[j - 1] - 2.0 * eps[j] + eps[j + 1]) / (2.0 * (3 * q - 2) / n)
    return rho0


def rho0_mp(n, X, cfs):
    """list of rho_j(X, 0), j = 1..m-1, in mp arithmetic."""
    m = n - 1
    u = 1 / mp.mpf(X)
    eps = [mp.mpf(0)] * (m + 1)
    for k in range(1, m):
        N = m - k
        p = mp.mpf(0)
        dp = mp.mpf(0)
        for c in reversed(cfs[k]):
            dp = dp * u + p
            p = p * u + c
        beta = 2 * u * dp / p
        eps[k] = (1 - mp.mpf(k) / n) * beta * (2 * N - beta)
    return [1 - (eps[j - 1] - 2 * eps[j] + eps[j + 1]) / (mp.mpf(2 * (3 * (n - j) - 2)) / n) for j in range(1, m)]


def rho_mp(n, X, D, cfs):
    """list of rho_j(X, D), j = 1..m-1, in mp arithmetic (no cancellation)."""
    m = n - 1
    X = mp.mpf(X)
    D = mp.mpf(D)
    u2 = 1 / X
    u1 = u2 * mp.exp(-2 * D)
    e = [mp.mpf(0)] * (m + 1)
    for k in range(1, m):
        N = m - k
        p1 = mp.mpf(0)
        p2 = mp.mpf(0)
        for c in reversed(cfs[k]):
            p1 = p1 * u1 + c
            p2 = p2 * u2 + c
        delta = mp.log(p2 / p1)
        e[k] = 2 * (1 - mp.mpf(k) / n) * mp.sinh(N * D - delta / 2) * mp.sinh(delta / 2)
    out = []
    for j in range(1, m):
        q = n - j
        D0 = (4 * q * mp.sinh(D / 2)**2 * mp.cosh((q - 1) * D) + 2 * mp.sinh(D) * mp.sinh((q - 1) * D)) / n
        out.append(1 - (e[j - 1] - 2 * e[j] + e[j + 1]) / D0)
    return out


def exact_signs(n, X, ws, cfs):
    """(number of w with some Delta_j < 0 or Delta_1 <= 0, total) at rational X; EXACT."""
    bad = 0
    which = set()
    for w in ws:
        c = s1_exact.Case(n, X, w, cfs)
        fail = False
        for j in range(1, n - 1):
            S = c.S(j)
            if S < 0 or (j == 1 and S <= 0):
                fail = True
                which.add(j)
        if fail:
            bad += 1
    return bad, len(ws), sorted(which)


def main():
    nmin = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    nmax = int(sys.argv[2]) if len(sys.argv) > 2 else 30
    mp.mp.dps = 40
    t0 = time.time()
    ws = s1_exact.w_list()
    D = np.geomspace(1e-3, 20.0, 140)
    print("  n      X_n   | (A) float scan: largest failing X on grid, worst (j, D), failing set initial segment?"
          " | (B) X0 (40 digits) | X_n/X0 | X0/n^3 | sqrt(X0/n^3) | (C) exact: fails below / holds above")
    rows = []
    for n in range(nmin, nmax + 1):
        m = n - 1
        cfs = coefs(n)
        xn = X_n(n)
        hi = max(xn, 4.0)
        X = np.unique(np.concatenate([np.geomspace(1.0, hi, 400), [xn]]))
        with np.errstate(over='ignore', invalid='ignore'):
            rho = rho_float(n, X, D, cfs)                 # (m-1, nx, nd)
            rho0 = rho0_float(n, X, cfs)                  # (m-1, nx)
        full = np.concatenate([rho0[:, :, None], rho], axis=2)   # D -> 0 first
        mn = full.min(axis=(0, 2))                        # per X
        TOLF = -1e-9
        failing = mn < TOLF
        # at X = 1 the limit D -> 0 of rho_j (j >= 2) is 0; ignore values that are 0 up to rounding there
        if failing.any():
            ix = np.where(failing)[0]
            Xfail = X[ix.max()]
            seg = bool(np.all(failing[:ix.max() + 1][1:]))       # all grid points in (1, Xfail] fail
            jj, ii, dd = np.unravel_index(np.argmin(full), full.shape)
            worst = (jj + 1, 0.0 if dd == 0 else D[dd - 1], X[ii], full[jj, ii, dd])
            # which D attains the failure at the largest failing X
            col = full[:, ix.max(), :]
            j2, d2 = np.unravel_index(np.argmin(col), col.shape)
            top = (j2 + 1, 0.0 if d2 == 0 else D[d2 - 1])
            # does any finite D of the grid fail at a grid X where the limit D -> 0 does not fail?
            lim_ok = rho0.min(axis=0) >= 0
            fin_fail = rho.min(axis=(0, 2)) < TOLF
            finite_only = int(np.sum(lim_ok & fin_fail))
        else:
            Xfail, seg, worst, top, finite_only = None, True, None, None, 0
        # (B) largest zero of min_j rho_j(X,0)
        X0 = None
        jstar = None
        if Xfail is not None:
            f = lambda x: min(rho0_mp(n, x, cfs))
            # bracket from a fine mp scan downward from X_n
            grid = [mp.mpf(xn) * (mp.mpf(1) / mp.mpf(xn)) ** (mp.mpf(i) / 600) for i in range(601)]
            a = b = None
            prev = grid[0]
            if f(prev) < 0:
                a = b = prev          # would mean failure at X_n itself
            else:
                for x in grid[1:]:
                    if f(x) < 0:
                        a, b = x, prev
                        break
                    prev = x
            if a is not None and a != b:
                for _ in range(120):
                    mid = (a + b) / 2
                    if f(mid) < 0:
                        a = mid
                    else:
                        b = mid
                X0 = b
                vals = rho0_mp(n, a, cfs)
                jstar = 1 + min(range(len(vals)), key=lambda i: vals[i])
            elif a is not None:
                X0 = a
        # (A') float: smallest rho over the grid points X > X0 (all D of the grid and the limit D -> 0)
        above_txt = ""
        if X0 is not None:
            sel = X > float(X0) * (1 + 1e-12)
            mabove = full[:, sel, :].min() if sel.any() else float('nan')
            # (B') 40 digits: just above and just below X0, small and moderate D
            Dsmall = ['1e-8', '1e-6', '1e-5', '1e-4', '1e-3', '1e-2', '0.1', '0.5', '1', '3']
            up = min(min(rho_mp(n, X0 * (1 + mp.mpf('1e-4')), d, cfs)) for d in Dsmall)
            dn = [min(rho_mp(n, X0 * (1 - mp.mpf('1e-4')), d, cfs)) for d in Dsmall]
            nneg = sum(1 for v in dn if v < 0)
            above_txt = (f" | min rho on grid X > X0: {mabove:.3e}; 40 digits: min rho at X0(1+1e-4) = "
                         f"{mp.nstr(up, 3)}, at X0(1-1e-4) negative for {nneg}/{len(Dsmall)} D "
                         f"(D <= {max([d for d, v in zip(Dsmall, dn) if v < 0], key=float) if nneg else '-'})")
        # (C) exact confirmation
        exact_txt = "-"
        if X0 is not None:
            lo = Fr(int(mp.floor(X0 * (1 - mp.mpf('1e-6')) * 10**9)), 10**9)
            hi_ = Fr(int(mp.ceil(X0 * (1 + mp.mpf('1e-6')) * 10**9)), 10**9)
            bl, tl, wl = exact_signs(n, lo, [Fr(10**9 + 1, 10**9)], cfs)
            bh, th, wh = exact_signs(n, hi_, ws, cfs)
            exact_txt = (f"X0(1-1e-6), w=1+1e-9: {'FAILS' if bl else 'holds'} (j={wl}); "
                         f"X0(1+1e-6): fails at {bh}/{th} w")
        elif Xfail is None:
            # no failure seen: confirm exactly at X = 1 and a few X
            tot = bad = 0
            for Xr in (Fr(1), Fr(1001, 1000), Fr(3, 2), Fr(3), Fr(10)):
                b_, t_, _ = exact_signs(n, Xr, ws, cfs)
                bad += b_
                tot += t_
            exact_txt = f"X in {{1, 1.001, 1.5, 3, 10}}: fails at {bad}/{tot} (X,w)"
        if X0 is not None:
            x0f = float(X0)
            print(f" {n:2d} {xn:10.2f} | Xfail = {Xfail:10.4f}, top (j={top[0]}, D={top[1]:.3g}), "
                  f"worst rho = {worst[3]:.4f} at (j={worst[0]}, D={worst[1]:.3g}, X={worst[2]:.3g}), "
                  f"segment: {seg}, finite-D-only failures: {finite_only}"
                  f" | X0 = {mp.nstr(X0, 12)} (j={jstar}) | {xn / x0f:8.3f} | {x0f / n**3:.5f} | "
                  f"{(x0f / n**3) ** 0.5:.4f} | {exact_txt}{above_txt} | t={time.time() - t0:.0f}s", flush=True)
            rows.append((n, xn, x0f, jstar))
        else:
            print(f" {n:2d} {xn:10.2f} | no failure on the grid (min rho = {mn.min():.4f}) | - | - | - | - | "
                  f"{exact_txt} | t={time.time() - t0:.0f}s", flush=True)
    # (D) EXACT: does the conclusion already fail at X = 1 (y_2 = 0)?  and at X0/2, X0/10 ?
    if rows:
        print("\n(D) exact signs at the bottom of the range (w in {1 + 1e-6, 1001/1000, 11/10}):")
        wsD = [Fr(10**6 + 1, 10**6), Fr(1001, 1000), Fr(11, 10)]
        for n, xn, x0, js in rows:
            cfs = coefs(n)
            txt = []
            for label, Xr in (("X=1", Fr(1)), ("X=1.001", Fr(1001, 1000)),
                              ("X=X0/10", max(Fr(1), Fr(int(x0 * 10**5), 10**6))),
                              ("X=X0/2", max(Fr(1), Fr(int(x0 * 10**6), 2 * 10**6)))):
                b_, t_, w_ = exact_signs(n, Xr, wsD, cfs)
                txt.append(f"{label}: fails for {b_}/{t_} w (j={w_})")
            print(f"  n = {n:2d}: " + "; ".join(txt), flush=True)
    if rows:
        print("\nsummary (n, X_n, X0, X_n/X0, X_n - X0, C_n^* = X0/n^3, failing j):")
        for n, xn, x0, js in rows:
            print(f"  {n:2d}  {xn:10.2f}  {x0:12.5f}  {xn / x0:8.3f}  {xn - x0:10.2f}  {x0 / n**3:.5f}  j={js}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
