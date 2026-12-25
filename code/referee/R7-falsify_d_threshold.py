"""R7-falsify_d_threshold.py -- referee R7, part (d2): how far below the threshold e^{2 y_2} = 2 n^3 of
Theorem thm:convex does convexity of the sequence
     d_0 = cosh(m D), d_k = (1 - k/n) cosh L_k (1 <= k <= m), d_k = 0 (k >= n),   L_k = log(h_k(y_2 + D)/h_k(y_2))
first fail?   For each n the script computes
     X_c(n) := sup { X = e^{2 y_2} >= 1 :  D_j < 0 for some D > 0 and some j }       (D_j = d_{j-1} - 2 d_j + d_{j+1})
on a logarithmic X-grid of ratio 1.01 between 1 (y_2 = 0) and 2 n^3, with
   * the limit D -> 0:  D_j = (D^2/2) W_j(y_2) + O(D^3),  W_j = e_{j-1} - 2 e_j + e_{j+1},  e_0 = m^2,
     e_k = (1 - k/n) b_k(y_2)^2,  b_k = h_k'/h_k   (1 <= j <= m-1);
   * finite D: 40 values, logarithmically spaced in [1e-3, 20].
float64 scan (ratio recurrences, no overflow), then for every n <= 200 an mpmath (40 digits) confirmation:
   (i) at the largest failing grid point X_c the failing second difference is re-computed (must be < 0);
   (ii) at the next grid point 1.01 X_c all second differences are re-computed for 41 values of D (must be >= 0).
Hence, on the grid, X_c is bracketed within 1 per cent; this is NUMERICAL (a sup over D and X cannot be certified
by sampling).  Also printed: the comparison with the statements of the paper.
   * Version of the paper at the START of the round (rem:sharpconvex and Section 8, 'Convexity threshold'):
     "for 3 <= n <= 1200 ... threshold between 10^-2 n^3 and 10^-1 n^3"  and  e^{y*}/n^{3/2} in [0.11, 0.32].
   * Version at the END of the round: thm:convex has the threshold X_n = (n-1)(3n^2-13n+16)/4 (n >= 4), X_3 = 1,
     instead of 2 n^3;  rem:sharpconvex: failure for 8 <= n <= 1200 below C_n^* n^3, C_n^* from about 0.011 (n = 8)
     to about 0.055 (n = 1200), limit 1/18, failing index j = 2, no failure for 3 <= n <= 7.
   The X-grid [1, 2 n^3] contains [X_n, 2 n^3], so the scan also tests the strengthened theorem (in float64).

usage: python3 R7-falsify_d_threshold.py [--nmax 200] [--extra 300,607,1200] [--nomp]
"""
import os
import sys
import time
import math

import numpy as np
import mpmath as mp

args = sys.argv[1:]


def opt(name, default, typ):
    if name in args:
        return typ(args[args.index(name) + 1])
    return default


NMAX = opt('--nmax', 200, int)
NMIN = opt('--nmin', 3, int)
EXTRA = [int(v) for v in opt('--extra', '300,607,1200', str).split(',') if v]
DO_MP = '--nomp' not in args
t0 = time.time()
RATIO = 1.01
DGRID = 10.0 ** np.linspace(-3, math.log10(20.0), 40)


# ---------------------------------------------------------------------------------------------- float kernels
def logh(m, y):
    """lh[k] = log h_k(y), k = 0..m, for an array y (ratio form of the backward recurrence)."""
    c2 = 2 * np.cosh(y)
    lh = np.zeros((m + 1,) + y.shape)
    inv = np.zeros_like(y)                       # h_{k+1}/h_k, zero for k = m
    for k in range(m, 0, -1):
        R = ((m + k + 1) * inv + k * c2) / (m - k + 1)      # h_{k-1}/h_k
        lh[k - 1] = lh[k] + np.log(R)
        inv = 1.0 / R
    return lh


def beta(m, y):
    """beta[k] = (m-k) - h_k'(y)/h_k(y), k = 0..m (all terms of the recurrence positive; rescaled each step)."""
    z = np.exp(-2 * y)
    be = np.zeros((m + 1,) + y.shape)
    hk1 = np.zeros_like(y)       # hhat_{k+1}
    qk1 = np.zeros_like(y)
    hk = np.ones_like(y)         # hhat_k   (k = m)
    qk = np.zeros_like(y)
    for k in range(m, 0, -1):
        hn = ((m + k + 1) * z * hk1 + k * (1 + z) * hk) / (m - k + 1)
        qn = ((m + k + 1) * z * (qk1 + 2 * hk1) + k * (1 + z) * qk + 2 * k * z * hk) / (m - k + 1)
        be[k - 1] = qn / hn
        hk1, qk1 = hk / hn, qk / hn
        hk, qk = np.ones_like(y), qn / hn
    return be


def logcosh(x):
    x = np.abs(x)
    return x + np.log1p(np.exp(-2 * x)) - math.log(2.0)


def scan(n, X):
    """for the array X: returns  mu_fin[i, d] = min_j D_j/(d_{j-1}+2d_j+d_{j+1}) (finite D grid) with argmin j,
    and  w0[i] = min_{1<=j<=m-1} W_j / m^2 with argmin j."""
    m = n - 1
    y2 = 0.5 * np.log(X)
    # infinitesimal
    be = beta(m, y2)                                           # (m+1, NX)
    k = np.arange(m + 1)[:, None]
    b = (m - k) - be
    e = (1 - k / n) * b ** 2
    e[0] = float(m * m)
    e = np.concatenate([e, np.zeros((1,) + y2.shape)])          # e_n = 0
    if m >= 2:
        W = e[:-2] - 2 * e[1:-1] + e[2:]                        # j = 1..m-1 ... (index j-1), also j = m
        W = W[:m - 1]
        w0 = W.min(0) / (m * m)
        j0 = W.argmin(0) + 1
    else:
        w0 = np.full(y2.shape, np.inf)
        j0 = np.zeros(y2.shape, int)
    # finite D
    Y2 = y2[:, None]
    DD = DGRID[None, :]
    L = logh(m, Y2 + DD) - logh(m, Y2 + 0 * DD)                 # (m+1, NX, ND)
    c = (1 - np.arange(m + 1) / n)[:, None, None]
    ld = np.log(c) + logcosh(L)
    ld[0] = logcosh(m * DD) + 0 * Y2
    ninf = np.full((2,) + ld.shape[1:], -np.inf)
    ld = np.concatenate([ld, ninf])                             # d_n = d_{n+1} = 0
    a, bq, cq = ld[:-2], ld[1:-1], ld[2:]                       # j = 1..n
    M = np.maximum(np.maximum(a, bq), cq)
    ea, eb, ec = np.exp(a - M), np.exp(bq - M), np.exp(cq - M)
    mu = (ea - 2 * eb + ec) / (ea + 2 * eb + ec)
    return mu.min(0), mu.argmin(0) + 1, w0, j0, be


# ---------------------------------------------------------------------------------------------- mp kernels
def h_all(m, y):
    c2 = 2 * mp.cosh(y)
    h = [mp.mpf(0)] * (m + 2)
    h[m] = mp.mpf(1)
    for k in range(m, 0, -1):
        h[k - 1] = ((m + k + 1) * h[k + 1] + k * c2 * h[k]) / (m - k + 1)
    return h[:m + 1]


def mp_mu(n, X, D):
    """normalised second differences mu_j, j = 1..n, in mpmath."""
    m = n - 1
    y2 = mp.log(X) / 2
    h1 = h_all(m, y2 + D)
    h2 = h_all(m, y2)
    d = [mp.cosh(m * D)]
    for k in range(1, m + 1):
        rho = h1[k] / h2[k]
        d.append((n - k) * (rho + 1 / rho) / (2 * n))
    d += [mp.mpf(0), mp.mpf(0)]
    return [(d[j - 1] - 2 * d[j] + d[j + 1]) / (d[j - 1] + 2 * d[j] + d[j + 1]) for j in range(1, n + 1)]


# ---------------------------------------------------------------------------------------------- main loop
TOL_FIN = -1e-11        # float noise level of the normalised second differences
TOL_W = -1e-11
rows = []
lemma_dev = 0.0
print(f"{'n':>5s} {'X_c':>12s} {'X_c/n^3':>9s} {'X_c/(2n^3)':>10s} {'e^y_c/n^1.5':>11s} {'first failure':>14s} {'j':>4s} {'D':>8s}"
      f" {'X_c(D->0)/n^3':>13s} {'X_c(D>=1e-3)/n^3':>16s} {'fails at y2=0':>13s} {'mp check':>9s}")
for n in list(range(NMIN, NMAX + 1)) + EXTRA:
    m = n - 1
    NX = int(math.ceil(math.log(2.0 * n ** 3) / math.log(RATIO))) + 1
    X = RATIO ** np.arange(NX)
    X[-1] = min(X[-1], 2.0 * n ** 3)
    neg_fin = np.zeros(NX, bool)
    neg_w = np.zeros(NX, bool)
    best_fin = [None] * NX
    jw = np.zeros(NX, int)
    chunk = max(8, int(4e6 / (n * len(DGRID))))
    for s in range(0, NX, chunk):
        Xc = X[s:s + chunk]
        mu, jj, w0, j0, be = scan(n, Xc)
        neg_fin[s:s + chunk] = (mu < TOL_FIN).any(1)
        neg_w[s:s + chunk] = w0 < TOL_W
        jw[s:s + chunk] = j0
        for i in range(len(Xc)):
            d = int(mu[i].argmin())
            best_fin[s + i] = (float(mu[i, d]), int(jj[i, d]), float(DGRID[d]))
        # by-product: the two-sided bound of lem:zeros, eq:beta, for X >= 2 (where the lower bound is not vacuous)
        kk = np.arange(m + 1)[:, None]
        s1 = m * (m - kk) / (kk + 1.0)
        up = 2 * s1 / Xc[None, :]
        lo = up - 2 * s1 ** 2 / Xc[None, :] ** 2
        lemma_dev = max(lemma_dev, float(((be - up) / (up + 1e-300)).max()), float(((lo - be) / (up + 1e-300)).max()))
    neg = neg_fin | neg_w
    if not neg.any():
        rows.append((n, None))
        print(f"{n:5d} {'-- convex for all y_2 >= 0 and all D on the grids (no failure found) --':>90s}")
        continue
    ic = int(np.nonzero(neg)[0].max())
    Xc_ = X[ic]
    i_w = int(np.nonzero(neg_w)[0].max()) if neg_w.any() else None
    i_f = int(np.nonzero(neg_fin)[0].max()) if neg_fin.any() else None
    if i_w is not None and (i_f is None or i_w >= i_f):
        typ, jstar, Dstar = 'D->0', int(jw[ic]), 0.0
    else:
        typ, jstar, Dstar = 'finite D', best_fin[ic][1], best_fin[ic][2]
    contiguous = bool(neg[:ic + 1].all())
    mpres = ''
    if DO_MP and n <= NMAX:
        mp.mp.dps = 40
        # (i) failure at X_c
        Dv = mp.mpf('1e-6') if typ == 'D->0' else mp.mpf(Dstar)
        mu = mp_mu(n, mp.mpf(float(Xc_)), Dv)
        ok1 = mu[jstar - 1] < 0
        # (ii) no failure one grid step above
        ok2 = True
        if ic + 1 < NX:
            Xn = mp.mpf(float(X[ic + 1]))
            for Dv in [mp.mpf('1e-8')] + [mp.mpf(float(v)) for v in DGRID]:
                if min(mp_mu(n, Xn, Dv)) < 0:
                    ok2 = False
                    break
        mpres = ('ok' if ok1 else 'FAIL(i)') + ('/ok' if ok2 else '/FAIL(ii)')
    rows.append((n, Xc_, typ, jstar, Dstar, X[i_w] if i_w is not None else float('nan'),
                 X[i_f] if i_f is not None else float('nan'), bool(neg[0]), contiguous, mpres))
    if n <= 24 or n % 10 == 0 or n in EXTRA or n == NMAX:
        print(f"{n:5d} {Xc_:12.5g} {Xc_ / n ** 3:9.5f} {Xc_ / (2 * n ** 3):10.5f} {math.sqrt(Xc_) / n ** 1.5:11.4f} {typ:>14s} {jstar:4d} {Dstar:8.3g}"
              f" {(X[i_w] / n ** 3 if i_w is not None else float('nan')):13.5f} {(X[i_f] / n ** 3 if i_f is not None else float('nan')):16.5f}"
              f" {str(bool(neg[0])):>13s} {mpres:>9s}")

print(f"\n[elapsed {time.time() - t0:.1f}s]")
never = [r[0] for r in rows if r[1] is None]
fail = [r for r in rows if r[1] is not None]
print(f"n with NO failure of convexity anywhere (all y_2 >= 0, all D sampled): {never}")
if fail:
    rat = np.array([r[1] / r[0] ** 3 for r in fail])
    ns = np.array([r[0] for r in fail])
    print(f"n with a failure: {ns.min()}..{ns.max()} ({len(fail)} values).  X_c/n^3: min {rat.min():.5f} (n={ns[rat.argmin()]}),"
          f" max {rat.max():.5f} (n={ns[rat.argmax()]});  X_c/(2 n^3) = threshold of thm:convex is larger than needed by a factor"
          f" between {2 / rat.max():.1f} and {2 / rat.min():.1f}")
    Xn_thm = np.array([1.0 if a == 3 else (a - 1) * (3 * a * a - 13 * a + 16) / 4.0 for a in ns])
    Xc_arr = np.array([r[1] for r in fail])
    print(f"revised thm:convex (threshold X_n ~ 3n^3/4): largest failing grid point X_c < X_n for every n: {bool((Xc_arr < Xn_thm).all())};"
          f"  X_n/X_c between {(Xn_thm / Xc_arr).min():.1f} (n={ns[(Xn_thm / Xc_arr).argmin()]}) and {(Xn_thm / Xc_arr).max():.1f}"
          f" (n={ns[(Xn_thm / Xc_arr).argmax()]})")
    big = ns >= 50
    if big.any():
        print(f"for n >= 50: X_c/n^3 in [{rat[big].min():.5f}, {rat[big].max():.5f}]; e^(y_c)/n^(3/2) in"
              f" [{np.sqrt(rat[big].min()):.4f}, {np.sqrt(rat[big].max()):.4f}]")
    out_paper = [(int(a), float(b)) for a, b in zip(ns, rat) if not (1e-2 < b < 1e-1)]
    print(f"n for which X_c/n^3 is NOT in (0.01, 0.1) [claim of rem:sharpconvex for 3 <= n <= 1200]: "
          f"{[(a, round(b, 5)) for a, b in out_paper][:40]}{' ...' if len(out_paper) > 40 else ''}  (plus the n without any failure)")
    out_sec8 = [(int(a), round(float(math.sqrt(b)), 4)) for a, b in zip(ns, rat) if not (0.11 <= math.sqrt(b) <= 0.32)]
    print(f"n for which e^(y_c)/n^(3/2) is NOT in [0.11, 0.32] [Section 8, 'Convexity threshold']: {out_sec8[:40]}{' ...' if len(out_sec8) > 40 else ''}")
    types = {}
    for r in fail:
        types[r[2]] = types.get(r[2], 0) + 1
    print(f"type of the first failure (largest failing X): {types};  failing set contiguous down to y_2 = 0 for"
          f" {sum(1 for r in fail if r[8])} of {len(fail)} n;  fails already at y_2 = 0 for {sum(1 for r in fail if r[7])} n")
    if DO_MP:
        bad = [r[0] for r in fail if r[9] and r[9] != 'ok/ok']
        print(f"mpmath confirmation (40 digits) of the bracket [X_c, 1.01 X_c] for n <= {NMAX}: failures of the check: {bad}")
# ---------------------------------------------------------------------------------------------- small n in mpmath
# For the n without any failure in the float scan: dense mpmath scan (60 digits) including y_2 = 0 exactly and
# the corner y_2 -> 0, D -> 0, which float64 cannot resolve (there D_j = O(D^2 (2 y_2 + D)^2)).
from fractions import Fraction  # noqa: E402
print("\ncorner y_2 = 0, D -> 0 (exact rational arithmetic): L_k = kappa_k D^2/2 + O(D^4), kappa_k = h_k''(0)/h_k(0),")
print("   D_j = (D^4/8) Q_n(j) + O(D^6) for 2 <= j <= m-1,  Q_n(j) = c_{j-1} kappa_{j-1}^2 - 2 c_j kappa_j^2 + c_{j+1} kappa_{j+1}^2")
first_neg = None
kap_ok = True
for n in range(3, 41):
    m = n - 1
    kap = []
    for k in range(m + 1):
        num = sum(math.comb(m, b) * math.comb(m, b + k) * (2 * b + k - m) ** 2 for b in range(m - k + 1))
        den = sum(math.comb(m, b) * math.comb(m, b + k) for b in range(m - k + 1))
        kap.append(Fraction(num, den))
        kap_ok &= (kap[-1] == Fraction(m * m - k * k, 2 * m - 1))
    kap.append(Fraction(0))
    Q = {j: (1 - Fraction(j - 1, n)) * kap[j - 1] ** 2 - 2 * (1 - Fraction(j, n)) * kap[j] ** 2
         + (1 - Fraction(j + 1, n)) * kap[j + 1] ** 2 for j in range(2, m)}
    if Q:
        jm = min(Q, key=lambda j: Q[j])
        if n <= 12:
            print(f"   n={n:2d}: min_j Q_n(j) = {float(Q[jm]):10.5f} at j={jm}   (exact: {Q[jm]})")
        if Q[jm] < 0 and first_neg is None:
            first_neg = n
print(f"   kappa_k == (m^2-k^2)/(2m-1) exactly for all n <= 40: {kap_ok};  smallest n with some Q_n(j) < 0: {first_neg}")

small = [r[0] for r in rows if r[1] is None and r[0] <= 12]
if DO_MP and small:
    mp.mp.dps = 60
    y2s = [mp.mpf(0)] + [mp.mpf(10) ** (mp.mpf(-8) + i * mp.mpf('9.6') / 96) for i in range(97)]
    Ds = [mp.mpf(10) ** (mp.mpf(-10) + i * mp.mpf('11.8') / 59) for i in range(60)]
    print(f"\nmpmath (60 digits) scan for the n without failure: y_2 in {{0}} + 97 values in [1e-8, 39.8], D: 60 values in [1e-10, 63]")
    for n in small:
        nneg = 0
        worst = (mp.inf, None)
        for y2 in y2s:
            for D in Ds:
                mu = mp_mu(n, mp.exp(2 * y2), D)
                mn = min(mu)
                j = mu.index(mn) + 1
                if mn < 0:
                    nneg += 1
                sc = min(mp.mpf(1), D * D) * min(mp.mpf(1), (2 * y2 + D) ** 2)
                if mn / sc < worst[0]:
                    worst = (mn / sc, (mp.nstr(y2, 4), mp.nstr(D, 4), j))
        print(f"   n={n}: {len(y2s) * len(Ds)} pairs, negative second differences: {nneg};"
              f" min over pairs of min_j mu_j / [min(1,D^2) min(1,(2 y_2+D)^2)] = {mp.nstr(worst[0], 5)} at (y_2, D, j) = {worst[1]}")
print(f"by-product (float): eq:beta of lem:zeros, 2 s_1/X - 2 s_1^2/X^2 <= beta_k <= 2 s_1/X, all k, all grid X, all n:"
      f" max relative violation {lemma_dev:.2e} (<= ~1e-12 means none)")
print(f"total time {time.time() - t0:.1f}s")
