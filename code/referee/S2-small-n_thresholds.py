#!/usr/bin/env python3
"""S2-small-n_thresholds.py -- referee S2-small-n: the convexity thresholds C_n^* quoted in Remark
rem:sharpconvex, in the Introduction and in Section sec:open of paper/main.tex
(e^{y_n^*}/n^{3/2} ~ 0.107, 0.194, 0.221, 0.228, 0.233, 0.2345, 0.235 for n = 8, 19, 50, 100, 300, 607, 1200,
i.e. C_n^* = (e^{y_n^*}/n^{3/2})^2 from ~0.011 to ~0.055).

For each n on the command line:
 (1) INFINITESIMAL threshold (D -> 0).  I_j(X) := lim 2 Delta_j / D^2 :
        I_1 = m^2 - 2 c_1 b_1^2 + c_2 b_2^2,   I_j = c_{j-1} b_{j-1}^2 - 2 c_j b_j^2 + c_{j+1} b_{j+1}^2  (2 <= j <= m),
     b_k = h_k'/h_k at e^{2y} = X (b_m = 0, c_n = 0).  All j are scanned in float64 (nrcore.log_h) on a
     geometric X-grid from 1 to 4 n^3; the largest zero of I_2 is then refined with mpmath (dps 40, bisection).
     Output: X^*, C^* = X^*/n^3, sqrt(C^*) = e^{y^*}/n^{3/2}; which j are ever negative; sign of I_2 on (1, X^*).
 (2) FINITE separations.  For mD in {0.001, 0.01, 0.1, 0.3, 1, 3, 10, 30}: the largest y_2 with a negative
     second difference (any j; float64 for the scan over all j, mpmath for the bisection on j = 2), reported as
     e^{y_2}/n^{3/2}.  The paper's experiment used the grid mD in {0.1, 0.3, 1, 3, 10, 30}.
 (3) Above the infinitesimal threshold: min over a (y_2, D) grid of Delta_j/Delta_j^0 (float64, all j), to see
     whether any finite D is non-convex above X^* (it should not be, if X^* is the true threshold).

float64 where stated (scans over all j), mpmath dps 40 for the roots.  The float64 parts are NUMERICAL EVIDENCE.
Usage: python3 S2-small-n_thresholds.py n1 [n2 ...]
"""
import os
import sys
import time
from math import comb

import mpmath as mp
import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import nrcore  # noqa: E402

_PK = {}


def pk(m, k):
    key = (m, k)
    if key not in _PK:
        _PK[key] = [comb(m, b) * comb(m, b + k) for b in range(m - k + 1)]
    return _PK[key]


def b_mp(m, k, X):
    """b_k at e^{2y} = X (mpf): 2 X p_k'(X)/p_k(X) - (m-k), Horner."""
    if k >= m:
        return mp.mpf(0)
    co = pk(m, k)
    d = m - k
    num = mp.mpf(0)
    den = mp.mpf(0)
    for b in range(d, -1, -1):
        den = den * X + co[b]
        num = num * X + b * co[b]
    return 2 * num / den - d


def I_mp(n, j, X):
    m = n - 1
    c = lambda k: mp.mpf(n - k) / n
    if j == 1:
        return m * m - 2 * c(1) * b_mp(m, 1, X) ** 2 + c(2) * b_mp(m, 2, X) ** 2
    return c(j - 1) * b_mp(m, j - 1, X) ** 2 - 2 * c(j) * b_mp(m, j, X) ** 2 + c(j + 1) * b_mp(m, j + 1, X) ** 2


def I_float_all(n, ys):
    """I_j(y) for j = 1..m on the array ys (float64, via nrcore.log_h)."""
    m = n - 1
    _, bk = nrcore.log_h(n, ys, want_b=True)          # (len, m+1)
    k = np.arange(m + 1)
    g = (1 - k / n)[None, :] * bk ** 2                # c_k b_k^2, k = 0..m
    g[:, 0] = m * m                                   # d_0 = cosh(mD)
    g = np.concatenate([g, np.zeros((len(ys), 1))], axis=1)   # k = n
    return g[:, :-2] - 2 * g[:, 1:-1] + g[:, 2:]       # columns j = 1..m


def logratio_mp(m, k, X, w):
    """L_k = log(h_k(y_1)/h_k(y_2)) for e^{2 y_2} = X, e^D = w (mpf)."""
    if k >= m:
        return mp.mpf(0)
    co = pk(m, k)
    d = m - k
    a1 = mp.mpf(0)
    a2 = mp.mpf(0)
    X1 = X * w * w
    for b in range(d, -1, -1):
        a1 = a1 * X1 + co[b]
        a2 = a2 * X + co[b]
    return mp.log(a1 / a2) - d * mp.log(w)


def delta_mp(n, j, X, w):
    m = n - 1
    D = mp.log(w)

    def dk(k):
        if k == 0:
            return mp.cosh(m * D)
        if k >= n:
            return mp.mpf(0)
        return (mp.mpf(n - k) / n) * mp.cosh(logratio_mp(m, k, X, w))
    return dk(j - 1) - 2 * dk(j) + dk(j + 1)


def delta_float_all(n, y2, D):
    """(Delta_j, Delta_j^0) for j = 1..m (float64)."""
    m = n - 1
    psi = nrcore.log_h(n, [y2, y2 + D])
    Lk = psi[1] - psi[0]
    k = np.arange(m + 1)
    d = (1 - k / n) * np.cosh(Lk)
    d[0] = np.cosh(m * D)
    d = np.concatenate([d, [0.0]])
    d0 = (1 - np.arange(n + 1) / n) * np.cosh((m - np.arange(n + 1)) * D)
    return d[:-2] - 2 * d[1:-1] + d[2:], d0[:-2] - 2 * d0[1:-1] + d0[2:]


def bisect(f, lo, hi, it=200, tol=None):
    """f(lo) < 0 <= f(hi) assumed; returns the sign change."""
    flo = f(lo)
    fhi = f(hi)
    assert flo < 0 and fhi >= 0, (flo, fhi)
    for _ in range(it):
        mid = (lo + hi) / 2
        if f(mid) < 0:
            lo = mid
        else:
            hi = mid
        if tol is not None and hi - lo < tol:
            break
    return (lo + hi) / 2


def run(n):
    t0 = time.time()
    m = n - 1
    mp.mp.dps = 40
    print("=" * 100)
    print("n = %d   (X_n of Theorem thm:convex = %.1f = %.4f n^3;  ceil(n^3/16) = %d)" % (
        n, (n - 1) * (3 * n * n - 13 * n + 16) / 4, (n - 1) * (3 * n * n - 13 * n + 16) / 4 / n ** 3, -(-n ** 3 // 16)))

    # ---- (1) infinitesimal threshold
    ymax = 0.5 * np.log(4.0 * n ** 3)
    npts1 = 1600 if n <= 100 else 600
    ys = np.linspace(0.0, ymax, npts1 + 1)[1:]
    Iall = I_float_all(n, ys)                          # (len, m)
    neg_js = [j + 1 for j in range(m) if (Iall[:, j] < -1e-9 * (1 + np.abs(Iall[:, j]).max())).any()]
    print("(1) indices j with I_j < 0 somewhere on y_2 in (0, log(4n^3)/2] (float64 scan, %d points): %s" % (npts1, neg_js))
    for j in neg_js:
        col = Iall[:, j - 1]
        idx = np.where(col < 0)[0]
        print("      j=%d: negative on grid points y_2 in [%.4f, %.4f] (X in [%.3f, %.3f]); contiguous: %s; min I_j = %.4f" % (
            j, ys[idx[0]], ys[idx[-1]], np.exp(2 * ys[idx[0]]), np.exp(2 * ys[idx[-1]]),
            bool((np.diff(idx) == 1).all()), col.min()))
    out = {}
    if 2 in neg_js:
        col = Iall[:, 1]
        idx = np.where(col < 0)[0]
        ylo, yhi = ys[idx[-1]], ys[min(idx[-1] + 1, len(ys) - 1)]
        f = lambda y: I_mp(n, 2, mp.exp(2 * y))
        ystar = bisect(f, mp.mpf(ylo), mp.mpf(yhi), it=110)
        Xstar = mp.exp(2 * ystar)
        Cstar = Xstar / n ** 3
        out["Xinf"] = Xstar
        print("    largest zero of I_2 (mpmath dps 40):  X^* = %s   C^* = X^*/n^3 = %s   e^{y^*}/n^{3/2} = %s" % (
            mp.nstr(Xstar, 12), mp.nstr(Cstar, 10), mp.nstr(mp.sqrt(Cstar), 10)))
        print("    I_2 just below / above: %s / %s ;  dI_2/dy at the zero ~ %s" % (
            mp.nstr(f(ystar - mp.mpf("1e-6")), 6), mp.nstr(f(ystar + mp.mpf("1e-6")), 6),
            mp.nstr((f(ystar + mp.mpf("1e-6")) - f(ystar - mp.mpf("1e-6"))) / mp.mpf("2e-6"), 8)))
        # other indices at and above the threshold
        yabove = np.linspace(float(ystar), ymax + 3.0, 400)
        Iab = I_float_all(n, yabove)
        jmin = int(np.argmin(Iab.min(axis=0))) + 1
        print("    for y_2 >= y^* (400 float points up to X = %.3g): min_j,y I_j = %.3e (at j = %d);  min over j != 2: %.4f" % (
            np.exp(2 * yabove[-1]), Iab.min(), jmin, np.delete(Iab, 1, axis=1).min()))
    else:
        print("    I_2 is never negative: no infinitesimal non-convexity.")

    # ---- (2) finite separations
    print("(2) largest y_2 with a negative second difference at fixed mD  (scan: float64, all j, %d points of y_2;" % (2000 if n <= 100 else 300))
    print("    root: mpmath bisection on Delta_2);  reported as e^{y_2}/n^{3/2} and as C = e^{2 y_2}/n^3")
    yscan = np.linspace(0.0, ymax, 2001 if n <= 100 else 301)
    mDs = (0.001, 0.01, 0.1, 0.3, 1.0, 3.0, 10.0, 30.0) if n <= 100 else (0.1, 0.3, 1.0, 3.0, 10.0, 30.0)
    for mD in mDs:
        D = mD / m
        last = None
        badj = set()
        for i, y2 in enumerate(yscan):
            dl, d0 = delta_float_all(n, y2, D)
            rel = dl[: m - 1] / d0[: m - 1]
            # a failure must exceed the float64 noise of a second difference of numbers of size cosh(mD)
            tol = np.maximum(1e-7, 2e-13 * np.cosh(mD) / d0[: m - 1])
            if (rel < -tol).any():
                last = i
                badj.update((np.where(rel < -tol)[0] + 1).tolist())
        if last is None:
            print("    mD = %-6g (D = %.3e): no negative second difference on the scan" % (mD, D))
            continue
        w = mp.exp(mp.mpf(D))
        f = lambda y: delta_mp(n, 2, mp.exp(2 * y), w)
        ylo = mp.mpf(yscan[last])
        yhi = mp.mpf(yscan[min(last + 1, len(yscan) - 1)])
        try:
            yst = bisect(f, ylo, yhi, it=90)
            print("    mD = %-6g (D = %.3e): failing j = %s; last failing y_2 -> e^{y_2}/n^{3/2} = %s, C = %s" % (
                mD, D, sorted(badj), mp.nstr(mp.exp(yst) / mp.mpf(n) ** 1.5, 8), mp.nstr(mp.exp(2 * yst) / n ** 3, 8)))
        except AssertionError as e:
            print("    mD = %-6g (D = %.3e): failing j = %s; last failing grid point e^{y_2}/n^{3/2} = %.6f "
                  "(mp bracket for j=2 not sign-changing: %s)" % (mD, D, sorted(badj), np.exp(yscan[last]) / n ** 1.5, e))

    # ---- (3) above the infinitesimal threshold, all D
    if "Xinf" in out:
        ystar = float(mp.log(out["Xinf"]) / 2)
        worst = (np.inf, None)
        for eps in (1e-4, 1e-3, 1e-2, 0.03, 0.1, 0.3, 1.0, 2.0):
            y2 = ystar + eps
            for mD in np.geomspace(0.02 if n <= 100 else 0.1, 60.0, 60 if n <= 100 else 30):
                dl, d0 = delta_float_all(n, y2, mD / m)
                rel = dl[: m - 1] / d0[: m - 1]
                jj = int(np.argmin(rel))
                if rel[jj] < worst[0]:
                    worst = (rel[jj], (eps, mD, jj + 1))
        print("(3) y_2 = y^* + eps, eps in {1e-4..2}, mD on a geometric grid up to 60 (from 0.02 for n <= 100, from 0.1 otherwise), all j (float64): "
              "min Delta_j/Delta_j^0 = %.3e at (eps, mD, j) = %s  -> %s" % (
                  worst[0], worst[1], "no non-convex pair above y^*" if worst[0] > -1e-7 else "NON-CONVEX PAIR ABOVE y^*"))
        # mp confirmation for j = 2 very close to the threshold and small D
        vals = []
        for eps in ("1e-6", "1e-4", "1e-2"):
            for mD in ("1e-4", "1e-2", "0.1", "1", "3"):
                X = out["Xinf"] * mp.exp(2 * mp.mpf(eps))
                w = mp.exp(mp.mpf(mD) / m)
                vals.append(delta_mp(n, 2, X, w) / (mp.log(w) ** 2 / 2))
        print("    mpmath, j = 2, y_2 = y^* + {1e-6, 1e-4, 1e-2}, mD in {1e-4, 1e-2, 0.1, 1, 3}: min 2 Delta_2/D^2 = %s (> 0: %s)" % (
            mp.nstr(min(vals), 6), min(vals) > 0))
    print("    [%.1f s]" % (time.time() - t0))
    sys.stdout.flush()


if __name__ == "__main__":
    for a in sys.argv[1:]:
        run(int(a))
