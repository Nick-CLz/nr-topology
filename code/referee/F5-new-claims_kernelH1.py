#!/usr/bin/env python3
"""
F5-new-claims_kernelH1.py  --  referee F5-new-claims

NUMERICAL checks (double precision) of the statements made after the proposition on negative shifts
about the pair kernel for H = -1, where C(r) = r, tau = |log(r/s)| = l and

    V(r,s,theta) = cosh(m tau) + 2 sum_{k=1}^m c_k cosh(L_k) cos(k theta),   L_k = log(g_k(r)/g_k(s)).

 (0) self-test: log g_k and beta_k from the backward recurrence
         (m-k+1) g_{k-1} = C k g_k + (m+k+1) g_{k+1},   g_m = 1, g_{m+1} = 0     (all terms positive)
     against the explicit polynomials.
 (1) the expansion  V = [cosh(m l) - cosh(m tau)] + F_n + sum_{i>=1} (1/(2i)!) sum_{|k|<m} c_k (m^2-k^2)^(2i) P_k^(2i) e^{ik theta}
     for random H >= -1 (identity check), and tau <= l.
 (2) "If C(r) and C(s) are at least 2, it follows from (core), since |L_0| <= m tau":
     check  V >= cosh(m tau) - cosh(L_0) + F_n(theta)  and  |L_0| < m tau (strictly) for r, s >= 2.
 (3) "If one of them is smaller than 2, the kernel for H = -1 was larger than (1/2)(cosh(m tau) - 1)":
     R(r,s) = min_theta V / (cosh(m tau) - 1) on a grid of (s, m tau), s = min(r,s) < 2, and for random pairs;
     theta on a grid of 16 n points (32 n for n <= 64).   The paper's claim is  R > 1/2.
     Also the limit tau -> 0:  rho(C) = min_j [ m^2 + 2 sum_k c_k beta_k(C)^2 cos(2 pi j k/n) ] / m^2.

Usage: python3 F5-new-claims_kernelH1.py [small|large|all]
   small: n = 3..40 (about 20 s);  large: n in {50,64,100,128,200,256,400,512,800,1000,1500,2000,2500} (about 40 s)
"""
import os
import sys
import time
from math import factorial

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
import numpy as np


def logg_and_beta(m, C):
    """log g_k(C) and beta_k(C) = C g_k'(C)/g_k(C) for k = 0..m; C an array of positive numbers."""
    C = np.asarray(C, dtype=float)
    nC = C.size
    logg = np.zeros((nC, m + 1))
    beta = np.zeros((nC, m + 1))
    a = np.ones(nC)          # g_k        (scaled so that a = 1 after every step)
    b = np.zeros(nC)         # g_{k+1}
    da = np.zeros(nC)        # d/dC of the same quantities, same scaling
    db = np.zeros(nC)
    ls = np.zeros(nC)
    for k in range(m, 0, -1):
        new = (C * k * a + (m + k + 1) * b) / (m - k + 1)
        dnew = (k * a + C * k * da + (m + k + 1) * db) / (m - k + 1)
        b, a = a, new
        db, da = da, dnew
        sc = a.copy()
        a = a / sc
        b = b / sc
        da = da / sc
        db = db / sc
        ls = ls + np.log(sc)
        logg[:, k - 1] = ls
        beta[:, k - 1] = C * da
    return logg, beta


def selftest():
    worst = 0.0
    for m in (2, 3, 7, 16, 28):
        f = [factorial(i) for i in range(m + 1)]
        Cs = np.array([0.01, 0.3, 0.745, 1.0, 2.0, 5.0, 40.0])
        lg, be = logg_and_beta(m, Cs)
        for k in range(m + 1):
            terms = [(m - 2 * l - k, f[m] // (f[l] * f[l + k] * f[m - 2 * l - k])) for l in range((m - k) // 2 + 1)]
            g = sum(c * Cs ** e for e, c in terms)
            dg = sum(c * e * Cs ** e for e, c in terms)
            worst = max(worst, np.abs(lg[:, k] - np.log(g)).max(), np.abs(be[:, k] - dg / g).max())
    print("(0) self-test of the recurrence: largest error %.2e" % worst)
    return worst < 1e-11


def fejer(n, theta):
    k = np.arange(1, n)
    return 1 + 2 * ((1 - k / n) * np.cos(np.outer(theta, k))).sum(axis=1)


def check_expansion(rng):
    """identity (1) for random n <= 12, H >= -1, r, s, theta."""
    worst = 0.0
    worst_tl = -1.0
    for _ in range(300):
        n = int(rng.integers(3, 13))
        m = n - 1
        H = float(rng.choice([-1.0, -0.9, -0.3, 0.0, 0.5, 4.0]))
        r, s = np.exp(rng.uniform(-1.5, 1.5, 2))
        th = rng.uniform(0, 2 * np.pi)
        Cr, Cs = (H + 1 + r * r) / r, (H + 1 + s * s) / s
        lg, _ = logg_and_beta(m, np.array([Cr, Cs]))
        L = lg[0] - lg[1]
        k = np.arange(m + 1)
        c = 1 - k / n
        ell = abs(np.log(r / s))
        tau = abs(np.log(Cr / Cs))
        worst_tl = max(worst_tl, tau - ell)
        V = np.cosh(m * ell) + 2 * (c[1:] * np.cosh(L[1:]) * np.cos(k[1:] * th)).sum()
        P = np.zeros(m)
        P[0] = tau / m
        P[1:] = np.abs(L[1:m]) / (m * m - k[1:m] ** 2)
        acc = np.cosh(m * ell) - np.cosh(m * tau) + fejer(n, np.array([th]))[0]
        term_fact = 1.0
        for i in range(1, 60):
            term_fact *= (2 * i - 1) * (2 * i)
            w = (m * m - k[:m] ** 2) ** (2.0 * i) * P ** (2.0 * i) / term_fact
            acc += w[0] + 2 * (c[1:m] * w[1:] * np.cos(k[1:m] * th)).sum()
        worst = max(worst, abs(acc - V) / max(1.0, abs(V)))
    print("(1) expansion of V (random H in {-1,-0.9,-0.3,0,0.5,4}, n<=12): largest relative discrepancy %.2e;"
          " largest tau - l = %.2e (must be <= 0)" % (worst, worst_tl))
    return worst < 1e-9 and worst_tl <= 1e-12


def ratio_min(n, s, mtau, mult):
    """R = min_theta V/(cosh(m tau)-1) at H=-1 for arrays s (smaller radius) and m*tau; also argmin theta."""
    m = n - 1
    tau = mtau / m
    r = s * np.exp(tau)
    lg_s, _ = logg_and_beta(m, s)
    lg_r, _ = logg_and_beta(m, r)
    L = np.abs(lg_r - lg_s)
    k = np.arange(m + 1)
    c = 1 - k / n
    mt = mtau[:, None]
    a = c * np.exp(L - mt) * (1 + np.exp(-2 * L)) / (1 + np.exp(-2 * mt))      # c_k cosh(L_k)/cosh(m tau)
    a[:, 0] = 1.0
    N = mult * n
    spec = np.zeros((a.shape[0], N // 2 + 1))
    spec[:, : m + 1] = a
    v = np.fft.irfft(spec, n=N, axis=1) * N            # V/cosh(m tau) on the grid 2 pi i/N
    vmin = v.min(axis=1)
    return vmin / (1 - 1 / np.cosh(mtau)), v.argmin(axis=1) * 2 * np.pi / N, L[:, 0]


def check_large_C(rng, ns):
    """(2): r, s >= 2 at H=-1:  V - [cosh(m tau) - cosh(L_0) + F_n] >= 0 and |L_0| < m tau."""
    worst = np.inf
    worst_gap = np.inf
    for n in ns:
        m = n - 1
        S = 300
        s = 2 * np.exp(rng.uniform(0, 3, S) ** 2 / 3)
        s[:20] = 2.0
        mtau = np.exp(rng.uniform(np.log(1e-2), np.log(40.0), S))
        tau = mtau / m
        r = s * np.exp(tau)
        lg_s, _ = logg_and_beta(m, s)
        lg_r, _ = logg_and_beta(m, r)
        L = np.abs(lg_r - lg_s)
        k = np.arange(m + 1)
        c = 1 - k / n
        N = 16 * n
        th = 2 * np.pi * np.arange(N) / N
        mt = mtau[:, None]
        a = c * np.exp(L - mt) * (1 + np.exp(-2 * L)) / (1 + np.exp(-2 * mt))
        # (core): sum_{|k|<=m} c_k (cosh L_k - 1) e^{ik theta} >= 0, normalised by cosh(m tau)
        a0 = a.copy()
        a0 -= c / np.cosh(mt)
        spec = np.zeros((S, N // 2 + 1))
        spec[:, : m + 1] = a0
        v = np.fft.irfft(spec, n=N, axis=1) * N
        scale = a0[:, 0] + 1e-300          # (cosh L_0 - 1)/cosh(m tau)
        worst = min(worst, (v.min(axis=1) / scale).min())
        worst_gap = min(worst_gap, ((mtau - L[:, 0]) / mtau).min())
    print("(2) r,s >= 2, n in %s: min over samples and theta of [sum c_k (cosh L_k - 1) e^{ik theta}]/(cosh L_0 - 1) = %.3e"
          " (>= 0 expected, up to rounding);  min of (m tau - |L_0|)/(m tau) = %.3e (> 0: strict)" % (list(ns), worst, worst_gap))
    return worst > -1e-9 and worst_gap > 0


def rho_inf(n, Cs):
    """limit tau->0: rho(C) = min_{j=1..n-1} [m^2 + 2 sum_{k=1}^{m-1} c_k beta_k(C)^2 cos(2 pi j k/n)]/m^2"""
    m = n - 1
    _, be = logg_and_beta(m, Cs)
    k = np.arange(m + 1)
    c = 1 - k / n
    a = c * be ** 2
    a[:, 0] = m * m
    spec = np.zeros((len(Cs), n // 2 + 1), dtype=complex)
    # values at theta_j = 2 pi j/n: use direct cosine sums (n <= 2500 -> at most 2500 x 2500 per C chunk)
    j = np.arange(1, n)
    out = np.empty(len(Cs))
    cosm = np.cos(2 * np.pi * np.outer(j, k[1:]) / n)             # (n-1, m)
    for i in range(len(Cs)):
        vals = a[i, 0] + 2 * cosm @ a[i, 1:]
        out[i] = vals.min() / (m * m)
    return out


def check_half(ns, rng, label):
    print("(3) %s: R = min_theta V/(cosh(m tau)-1) at H=-1, min(r,s) < 2" % label)
    print("      n    min R (grid)    at s       r         m*tau    theta/pi     min R (random)   min_C<2 rho(C)   [s]")
    ok = True
    overall = np.inf
    for n in ns:
        t0 = time.time()
        mult = 32 if n <= 64 else 16
        s_grid = np.concatenate([np.exp(np.linspace(np.log(1e-3), np.log(1.9), 24)), 2 - 2.0 ** -np.arange(4, 14)])
        mt_grid = np.exp(np.linspace(np.log(1e-3), np.log(100.0), 26))
        sg, mg = np.meshgrid(s_grid, mt_grid, indexing="ij")
        sg, mg = sg.ravel(), mg.ravel()
        best = (np.inf, 0, 0, 0)
        chunk = max(1, int(4e6 // (mult * n)))
        for i0 in range(0, sg.size, chunk):
            R, th, _ = ratio_min(n, sg[i0:i0 + chunk], mg[i0:i0 + chunk], mult)
            i = int(R.argmin())
            if R[i] < best[0]:
                best = (R[i], sg[i0 + i], mg[i0 + i], th[i])
        S = 2000 if n <= 400 else 600
        s = np.exp(rng.uniform(np.log(1e-3), np.log(2.0), S))
        mt = np.exp(rng.uniform(np.log(1e-3), np.log(100.0), S))
        bestr = np.inf
        for i0 in range(0, S, chunk):
            R, th, _ = ratio_min(n, s[i0:i0 + chunk], mt[i0:i0 + chunk], mult)
            bestr = min(bestr, R.min())
        Cs = np.concatenate([np.linspace(0.02, 1.98, 50), 2 - 2.0 ** -np.arange(6, 14)])
        if n > 600:
            Cs = np.concatenate([np.linspace(0.05, 1.95, 12), [2 - 2.0 ** -12]])
        rho = rho_inf(n, Cs).min()
        m = n - 1
        print("   %5d    %.5f       %.5f   %.5f   %8.4f   %.4f       %.5f          %.5f        %.1f"
              % (n, best[0], best[1], best[1] * np.exp(best[2] / m), best[2], best[3] / np.pi, bestr, rho, time.time() - t0),
              flush=True)
        overall = min(overall, best[0], bestr, rho)
        if min(best[0], bestr) <= 0.5:
            ok = False
    print("      smallest value found in this run: %.5f  (paper: > 1/2)" % overall)
    return ok


def main():
    which = sys.argv[1] if len(sys.argv) > 1 else "all"
    rng = np.random.default_rng(2026)
    ok = selftest()
    if which in ("small", "all"):
        ok &= check_expansion(rng)
        ok &= check_large_C(rng, range(3, 41))
        ok &= check_half(list(range(3, 41)), rng, "n = 3..40")
    if which in ("large", "all"):
        ok &= check_half([50, 64, 100, 128, 200, 256, 400, 512, 800, 1000, 1500, 2000, 2500], rng, "selected n up to 2500")
    print("RESULT:", "all checks passed" if ok else "SOME CHECK FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
