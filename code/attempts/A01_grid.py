#!/usr/bin/env python3
"""A01_grid.py -- numerical falsification attempt for V_inf > 0 (Theorem A of the brief).

V_inf(tau,th) = cosh(m tau) + 2 sum_{k=1}^m (1-k/n) cosh((m-k) tau) cos(k th),  m = n-1.

Part A (mpmath, 80 digits, n = 2..40): on the grid tau in TAUS, th = pi j/(8n) (j = 0..8n; contains every Fejer zero
        and the midpoints) evaluate V_inf directly and report
          - sign of all second differences D_j,
          - min over the grid of (V - F_n - D_1)/D_1          (claim: >= 0, i.e. V >= F_n + D_1),
          - min over the grid of V / (sinh(m tau) tanh(tau/2)) (claim: >= 1, the circulant/matrix bound),
          - max discrepancy between three formulas for V: direct, Lemma C (sum_j D_j S_{j-1}), Poisson periodisation.
Part B (n = 100, 607, 2000, 5000): float64 FFT scan with 16 n angles and 70 values of tau, D_1 from mpmath; then mpmath
        50-digit re-evaluation at the float minimisers and at Fejer zeros for tiny tau.
Part C: exact rational check of the Taylor coefficient W_inf: c_k (m-k)^2 = sum_{k<j<=m} (j-k)(6(n-j)-4)/n, and
        mp check of W_inf(2 pi l/n) = (2m - n/2)/sin^2(pi l/n)  (brief, section 3, "At infinity W = sigma_l (2m - n/2)").
"""
import time
import numpy as np
import mpmath as mp
from fractions import Fraction as Fr

t0 = time.time()
mp.mp.dps = 80          # Part A runs with 80 digits so that tau = 1e-12 (V - F_n ~ 1e-24) is still resolved to ~1e-50
TAUS = ['1e-12', '1e-8', '1e-5', '1e-3', '0.01', '0.02', '0.05', '0.1', '0.15', '0.2', '0.3', '0.4', '0.5', '0.7',
        '1', '1.5', '2', '3', '5', '8']


def dD(n, tau):
    m = n - 1
    d = [(1 - mp.mpf(k) / n) * mp.cosh((m - k) * tau) for k in range(0, n + 1)] + [mp.mpf(0)]
    d[n] = mp.mpf(0)
    D = [None] + [d[j - 1] - 2 * d[j] + d[j + 1] for j in range(1, n + 1)]
    return d, D


def V_direct(n, tau, th):
    m = n - 1
    return mp.cosh(m * tau) + 2 * mp.fsum((1 - mp.mpf(k) / n) * mp.cosh((m - k) * tau) * mp.cos(k * th) for k in range(1, m + 1))


def fejer(n, th):
    s = mp.sin(th / 2)
    if abs(s) < mp.mpf(10) ** (-40):
        return mp.mpf(n)
    return (mp.sin(n * th / 2) / s) ** 2 / n


def V_lemmaC(n, D, th):
    s = mp.sin(th / 2)
    if abs(s) < mp.mpf(10) ** (-40):
        return mp.fsum(D[j] * j * j for j in range(1, n + 1))
    return mp.fsum(D[j] * (mp.sin(j * th / 2) / s) ** 2 for j in range(1, n + 1))


def V_poisson(n, tau, th):
    m = n - 1
    rho = mp.exp(-abs(tau))
    one_minus_rho = -mp.expm1(-abs(tau))                     # stable for tiny tau
    tot = mp.mpf(0)
    for p in range(2 * m):
        phi = mp.pi * p / m
        # P_rho(phi) = (1-rho^2)/(1-2 rho cos(phi)+rho^2), written without cancellation
        P = one_minus_rho * (1 + rho) / (one_minus_rho ** 2 + 4 * rho * mp.sin(phi / 2) ** 2)
        tot += P * fejer(n, th + phi)
    return mp.sinh(m * abs(tau)) / (2 * m) * tot


print("== Part A: mpmath 80 digits, n = 2..40, grid = 20 tau x (8n+1) theta ==")
print("   n | all D_j>=0 | min (V-F_n-D_1)/D_1 | at (tau, theta/pi) | min V/(sinh(m tau)tanh(tau/2)) | max formula discrepancy (rel)")
gl_min_gap = mp.inf; gl_min_mat = mp.inf; gl_disc = mp.mpf(0); gl_allD = True; gl_minVratio = mp.inf
for n in range(2, 41):
    m = n - 1
    costab = [mp.cos(mp.pi * t / (8 * n)) for t in range(16 * n)]
    Ftab = [fejer(n, mp.pi * j / (8 * n)) for j in range(8 * n + 1)]
    allD = True; min_gap = mp.inf; arg_gap = None; min_mat = mp.inf; disc = mp.mpf(0); minVr = mp.inf
    for ts in TAUS:
        tau = mp.mpf(ts)
        d, D = dD(n, tau)
        allD &= all(D[j] >= 0 for j in range(1, n + 1))
        allD &= (D[1] > 0)
        matb = mp.sinh(m * tau) * mp.tanh(tau / 2)
        for j in range(8 * n + 1):
            V = d[0] + 2 * mp.fsum(d[k] * costab[(j * k) % (16 * n)] for k in range(1, m + 1))
            gap = (V - Ftab[j] - D[1]) / D[1]
            if gap < min_gap:
                min_gap = gap; arg_gap = (ts, mp.mpf(j) / (8 * n))
            min_mat = min(min_mat, V / matb)
            minVr = min(minVr, V / D[1])
            if j % 16 == 5 or j == 8 * n:
                th = mp.pi * j / (8 * n)
                v2 = V_lemmaC(n, D, th); v3 = V_poisson(n, tau, th)
                disc = max(disc, abs(V - v2) / V, abs(V - v3) / V)
    gl_min_gap = min(gl_min_gap, min_gap); gl_min_mat = min(gl_min_mat, min_mat); gl_disc = max(gl_disc, disc)
    gl_allD &= allD; gl_minVratio = min(gl_minVratio, minVr)
    if n <= 12 or n % 4 == 0 or n == 19:
        print(f"  {n:3d} | {str(allD):5s} | {mp.nstr(min_gap, 6):>14s} | ({arg_gap[0]}, {mp.nstr(arg_gap[1], 5)}) | {mp.nstr(min_mat, 8):>12s} | {mp.nstr(disc, 3)}")
print(f"   SUMMARY n=2..40: all D_j >= 0 and D_1 > 0: {gl_allD};  global min (V-F_n-D_1)/D_1 = {mp.nstr(gl_min_gap, 6)};  "
      f"global min V/D_1 = {mp.nstr(gl_minVratio, 8)};  global min V/(sinh(m tau) tanh(tau/2)) = {mp.nstr(gl_min_mat, 8)};  "
      f"max formula discrepancy = {mp.nstr(gl_disc, 3)}")
print(f"   [time {time.time() - t0:.1f} s]")

mp.mp.dps = 50
print("== Part B: large n, float64 FFT scan (16 n angles x 70 tau) + mpmath (50 digits) re-evaluation at the minimisers ==")
for n in (100, 607, 2000, 5000):
    m = n - 1
    N = 16 * n
    k = np.arange(0, m + 1)
    taus = np.concatenate([np.logspace(-4, np.log10(30.0 / m), 40), np.logspace(np.log10(30.0 / m), np.log10(6.0), 31)[1:]])
    worst = (np.inf, None, None); worst_gap = (np.inf, None, None); negatives = 0; worst_c = (np.inf, None, None)
    for tau in taus:
        # d_k / d_0 without overflow
        ratio = np.exp(-k * tau) * (1 + np.exp(-2 * (m - k) * tau)) / (1 + np.exp(-2 * m * tau))
        a = np.zeros(N); a[:m + 1] = (1 - k / n) * ratio; a[0] = 1.0
        Vn = 2 * np.fft.fft(a).real - 1.0                      # V / cosh(m tau) on theta_p = 2 pi p / N
        t_mp = mp.mpf(float(tau))
        d, D = None, None
        d0 = mp.cosh(m * t_mp)
        D1 = d0 - 2 * (1 - mp.mpf(1) / n) * mp.cosh((m - 1) * t_mp) + (1 - mp.mpf(2) / n) * mp.cosh((m - 2) * t_mp)
        D1n = float(D1 / d0)
        th = 2 * np.pi * np.arange(N) / N
        s = np.sin(th / 2); s[0] = 1.0
        Fn = (np.sin(n * th / 2) / s) ** 2 / n; Fn[0] = n
        Fnn = Fn / float(d0) if d0 < mp.mpf(10) ** 300 else 0.0 * Fn
        negatives += int((Vn <= 0).sum())
        r = Vn / D1n
        i = int(np.argmin(r))
        if r[i] < worst[0]:
            worst = (r[i], tau, i)
        g = (Vn - Fnn - D1n) / D1n
        i2 = int(np.argmin(g))
        if g[i2] < worst_gap[0]:
            worst_gap = (g[i2], tau, i2)
        # V / (cosh(m tau) - 1), the normalisation used in the brief's scans
        cm1 = float((d0 - 1) / d0)
        i3 = int(np.argmin(Vn))
        if Vn[i3] / cm1 < worst_c[0]:
            worst_c = (Vn[i3] / cm1, tau, i3)
    # mp re-evaluation at the float minimiser of V/D_1 and of the gap
    out = []
    for (val, tau, i) in (worst, worst_gap):
        t_mp = mp.mpf(float(tau)); th_mp = 2 * mp.pi * i / N
        V = V_direct(n, t_mp, th_mp)
        D1 = mp.cosh(m * t_mp) - 2 * (1 - mp.mpf(1) / n) * mp.cosh((m - 1) * t_mp) + (1 - mp.mpf(2) / n) * mp.cosh((m - 2) * t_mp)
        out.append((float(val), float(tau), i / N * 2, mp.nstr(V / D1, 12), mp.nstr((V - fejer(n, th_mp) - D1) / D1, 6)))
    print(f"   n={n}: float grid points with V<=0: {negatives};  min V/D_1 (float) = {out[0][0]:.6f} at tau={out[0][1]:.3e}, theta/pi={out[0][2]:.6f}"
          f"  [mp there: V/D_1 = {out[0][3]}]")
    print(f"          min (V-F_n-D_1)/D_1 (float) = {out[1][0]:.3e} at tau={out[1][1]:.3e}, theta/pi={out[1][2]:.6f}  [mp there: {out[1][4]}]")
    t_mp = mp.mpf(float(worst_c[1])); th_mp = 2 * mp.pi * worst_c[2] / N
    Vc = V_direct(n, t_mp, th_mp) / (mp.cosh(m * t_mp) - 1)
    print(f"          min V/(cosh(m tau)-1) (float) = {worst_c[0]:.6e} at tau={worst_c[1]:.3e}, theta/pi={2 * worst_c[2] / N:.6f}"
          f"  [mp there: {mp.nstr(Vc, 10)}];  (3n-4)/(2 m^2) = {(3 * n - 4) / (2 * m * m):.6e}")
    # mp at Fejer zeros for tiny tau: l around n/2 and l = 1, 2
    wmin = mp.inf; wneg = 0
    for ts in ('1e-10', '1e-6', '1e-3'):
        t_mp = mp.mpf(ts)
        D1 = mp.cosh(m * t_mp) - 2 * (1 - mp.mpf(1) / n) * mp.cosh((m - 1) * t_mp) + (1 - mp.mpf(2) / n) * mp.cosh((m - 2) * t_mp)
        for l in (1, 2, n // 3, n // 2 - 1, n // 2):
            V = V_direct(n, t_mp, 2 * mp.pi * l / n)
            wmin = min(wmin, V / D1); wneg += (V <= 0)
    l = n // 2; t_mp = mp.mpf('1e-10')
    D1 = mp.cosh(m * t_mp) - 2 * (1 - mp.mpf(1) / n) * mp.cosh((m - 1) * t_mp) + (1 - mp.mpf(2) / n) * mp.cosh((m - 2) * t_mp)
    ratio0 = V_direct(n, t_mp, 2 * mp.pi * l / n) / D1
    pred = (3 * n - 4) * n / (4 * (3 * n - 5)) / mp.sin(mp.pi * l / n) ** 2
    print(f"          mp, Fejer zeros l in (1,2,n/3,n/2-1,n/2), tau in (1e-10,1e-6,1e-3): #(V<=0) = {wneg}, min V/D_1 = {mp.nstr(wmin, 10)};"
          f"  at tau=1e-10, l=n//2: V/D_1 = {mp.nstr(ratio0, 10)} vs small-tau prediction sigma_l n(3n-4)/(4(3n-5)) = {mp.nstr(pred, 10)}   [time {time.time() - t0:.1f} s]")

print("== Part C: second-order Taylor coefficient W_inf ==")
bad = 0
for n in range(2, 121):
    m = n - 1
    for kk in range(0, n):
        lhs = Fr(n - kk, n) * (m - kk) ** 2
        rhs = sum(Fr((j - kk) * (6 * (n - j) - 4), n) for j in range(kk + 1, m + 1))
        bad += (lhs != rhs)
print(f"   exact: c_k (m-k)^2 == sum_(k<j<=m) (j-k)(6(n-j)-4)/n for n = 2..120, k = 0..m: violations = {bad}"
      f"   (so W_inf(theta) = sum_(j=1..m) [(6(n-j)-4)/n] S_(j-1)(theta) >= (6n-10)/n)")
worst = mp.mpf(0)
for n in (2, 3, 4, 7, 19, 100, 607):
    m = n - 1
    for l in sorted(set([1, 2, n // 2, n - 1]) - {0, n}):
        if l < 1 or l > n - 1: continue
        th = 2 * mp.pi * l / n
        W = m * m + 2 * mp.fsum((1 - mp.mpf(k) / n) * (m - k) ** 2 * mp.cos(k * th) for k in range(1, m + 1))
        pred = (2 * m - mp.mpf(n) / 2) / mp.sin(mp.pi * l / n) ** 2
        worst = max(worst, abs(W - pred) / pred)
print(f"   mp: max rel. |W_inf(2 pi l/n) - (2m - n/2)/sin^2(pi l/n)| over n in (2,3,4,7,19,100,607): {mp.nstr(worst, 3)}")
print(f"done in {time.time() - t0:.1f} s")
