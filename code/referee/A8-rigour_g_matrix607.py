# Referee A8-rigour (g): matrix conditions that are STRONGER than the scalar inequality of the note, and their recorded failure at n = 607.
# A decomposition that also proved these (false) matrix conditions would be wrong.
#   Literature as recorded in reference/nr-conjecture/reports/preprints.md and notes/BRIEF.md:
#     - generator matrix B(y) = Toep(m, b_1(y),...,b_m(y)), b_k = (log h_k)':  PSD for all y iff n <= 606; at n = 607 it has a negative
#       eigenvalue at e^{-2y} = 221/730;
#     - paired matrix M = Toep(cosh mD, cosh L_1,..,cosh L_m): PSD for n <= 606, indefinite for n = 32769, first failure unresolved.
#   (notes/STATUS.md, section 6, attaches the number 607 to M; that is a misattribution, see G1.)
#   G1 [n ...]  smallest eigenvalue of M/(cosh mD - 1) over a grid of (y2, mD), then refined; double precision (NUMERICAL)
#   G2          the building blocks M_j = Toep( C(m-|k|,j) C(m+|k|,j) ) of the note's decomposition are NOT positive semidefinite,
#               although v* M_j v = Q_j(th) >= 0: exact leading minors for j = m-1
#   G3 [n ...]  smallest eigenvalue of B(y)/m, minimised over y; and the scalar v* B v/n = (m-b_0) + sum c_k b_k e^{ik th}, which the
#               note's method bounds below by m - b_0 > 0 (b(y;nu) is completely monotone in nu and >= 0 on [0,m^2])
# Usage: python3 A8-rigour_g_matrix607.py G1 606 607 | G2 | G3 604 605 606 607 608
import sys, time
from math import comb
import numpy as np
from scipy.linalg import eigh, toeplitz
from scipy.special import gammaln


def logh(n, ys):
    m = n - 1
    ys = np.atleast_1d(np.asarray(ys, float))
    j = np.arange(m + 1)
    lb = gammaln(m + 1) - gammaln(j + 1) - gammaln(m - j + 1)
    P = np.empty((len(ys), m + 1)); B = np.empty_like(P)
    for k in range(m + 1):
        b = np.arange(m - k + 1)
        e = (m - k - 2 * b).astype(float)
        T = (lb[b] + lb[b + k])[None, :] + np.outer(ys, e)
        M = T.max(1, keepdims=True)
        w = np.exp(T - M); s = w.sum(1)
        P[:, k] = np.log(s) + M[:, 0]
        B[:, k] = (w * e[None, :]).sum(1) / s
    B[:, m] = 0
    return P, B


def split_min(row, extra):
    """smallest eigenvalue of extra*11^T + Toep(row) via the symmetric/antisymmetric splitting; returns (sym, anti)"""
    N = len(row)
    h = N // 2
    T = toeplitz(row)
    A = T[:h, :h]; Bk = T[:h, N - h:][:, ::-1]
    anti = eigh(A - Bk, eigvals_only=True, subset_by_index=[0, 0])[0]
    if N % 2 == 0:
        S = A + Bk + 2 * extra
    else:
        S = np.empty((h + 1, h + 1))
        S[:h, :h] = A + Bk + 2 * extra
        S[:h, h] = S[h, :h] = np.sqrt(2) * (T[:h, h] + extra)
        S[h, h] = T[h, h] + extra
    sym = eigh(S, eigvals_only=True, subset_by_index=[0, 0])[0]
    return sym, anti


def lam(n, y, t):
    """t = mD; t = 0 means the limit D -> 0 (extra = large multiple of 11^T)"""
    m = n - 1
    if t == 0:
        _, B = logh(n, [y])
        r = (B[0] / m) ** 2
        ex = 1e4
    else:
        P, _ = logh(n, [y + t / m, y])
        L = P[0] - P[1]; L[m] = 0
        r = (np.sinh(L / 2) / np.sinh(t / 2)) ** 2
        ex = 1 / (2 * np.sinh(t / 2) ** 2)
    r[0] = 1.0
    return min(split_min(r, ex))


def G1(ns):
    for n in ns:
        n = int(n)
        t0 = time.time()
        best = (9,)
        for y in np.concatenate([[0.0], np.geomspace(0.05, 12, 13)]):
            for t in (0, 1, 3, 8, 20):
                v = lam(n, y, t)
                if v < best[0]:
                    best = (v, y, t)
        v, y, t = best
        # refine by coordinate search
        dy, dt = 0.3 * max(y, .1), 0.5 * max(t, 1)
        while dy > 2e-3 and time.time() - t0 < 50:
            imp = False
            for y2, t2 in ((y + dy, t), (max(y - dy, 0), t), (y, t + dt), (y, max(t - dt, 0))):
                w = lam(n, y2, t2)
                if w < v - 1e-15:
                    v, y, t, imp = w, y2, t2, True
                    break
            if not imp:
                dy /= 2; dt /= 2
        print(f"G1 n={n}: smallest eigenvalue of Toep(cosh mD, cosh L_1..cosh L_m)/(cosh mD-1) found: {v:+.4e} at y2={y:.4f}, mD={t:.4f}   [{time.time()-t0:.0f}s]")


def G2():
    import sympy as sp
    for m in (2, 3, 4, 5, 6, 8):
        neg = []
        for j in range(0, m + 1):
            row = [comb(m - k, j) * comb(m + k, j) for k in range(m + 1)]
            ev = np.linalg.eigvalsh(toeplitz(np.array(row, float) / row[0]))
            neg.append(ev[0])
        # exact witness for j = m-1: tridiagonal Toeplitz with ratio a=(m+1)/(2m); test vector (-1)^i sin((i+1)pi/(m+2)) ~ use exact det instead
        a = sp.Rational(m + 1, 2 * m)
        M = sp.zeros(m + 1, m + 1)
        for i in range(m + 1):
            M[i, i] = 1
            if i < m:
                M[i, i + 1] = M[i + 1, i] = a
        minors = [M[:s, :s].det() for s in range(1, m + 2)]
        print(f"G2 m={m}: smallest eigenvalues of M_j (scaled), j=0..m: {[f'{x:+.3f}' for x in neg]};  j=m-1 exact leading minors: {minors}")


def G3(ns):
    for n in ns:
        n = int(n); m = n - 1
        c = 1 - np.arange(m + 1) / n
        def ev(y):
            _, B = logh(n, [y])
            r = B[0] / m
            b0 = r[0]
            r = r.copy(); r[0] = 1.0
            A = np.zeros(4 * n + 1); A[:m + 1] = r * c
            sc = (np.fft.irfft(A, n=8 * n) * 8 * n).min()
            return min(split_min(r, 0.0)), sc, 1 - b0
        ys = np.linspace(0.3, 1.1, 17)
        v = [ev(y)[0] for y in ys]
        i = int(np.argmin(v))
        lo, hi = ys[max(i - 1, 0)], ys[min(i + 1, len(ys) - 1)]
        g = (np.sqrt(5) - 1) / 2
        x1, x2 = hi - g * (hi - lo), lo + g * (hi - lo)
        f1, f2 = ev(x1)[0], ev(x2)[0]
        for _ in range(18):
            if f1 < f2:
                hi, x2, f2 = x2, x1, f1
                x1 = hi - g * (hi - lo); f1 = ev(x1)[0]
            else:
                lo, x1, f1 = x1, x2, f2
                x2 = lo + g * (hi - lo); f2 = ev(x2)[0]
        y = (lo + hi) / 2
        e = ev(y); ys0 = 0.5 * np.log(730 / 221); e0 = ev(ys0)
        print(f"G3 n={n}: min over y of the smallest eigenvalue of Toep(m,b_1..b_m)/m = {e[0]:+.3e} at y={y:.4f}; at e^(-2y)=221/730: {e0[0]:+.3e}"
              f";  scalar (all 8n angles) at that y: {e0[1]:.4f} >= (m-b_0)/m = {e0[2]:.4f}: {e0[1] >= e0[2] - 1e-12}")


if __name__ == "__main__":
    t0 = time.time()
    if sys.argv[1] == "G3":
        G3(sys.argv[2:])
    elif sys.argv[1] == "G1":
        G1(sys.argv[2:])
    else:
        G2()
    print(f"   [{' '.join(sys.argv[1:])}: {time.time()-t0:.1f}s]")
