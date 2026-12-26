"""S7-falsify_b_explicitH.py -- target (b): Theorem thm:explicitH at the boundary of its hypothesis.

The hypothesis is (sqrt(H+1) + sqrt(H))^2 >= X_n; the boundary value is H_b(n) = (X_n - 1)^2 / (4 X_n)
(H_b = 0, 16/9, 625/104, 12769/920 for n = 3, 4, 5, 6).

  python3 S7-falsify_b_explicitH.py hunt <n> [seed]
      Search for solutions of the shifted system eq:Ek that are not regular n-gons, at H = H_b and H = 1.1 H_b
      (n = 3: H = 0 and 0.1), with the hunter's own solver in three modes (free / fixed norm / deflated; see
      S7-falsify_lib.py), from random starts of nine kinds (Gaussian, very unequal moduli, clusters, exactly
      repeated points, points exactly at 0, perturbed polygons, (n-1)-gon plus a point, conjugation-symmetric,
      one or two far points).  Converged = relative residual max_k |E_k| / sum_j f_k(|x_j|) < 1e-12.
      Suspicious end states are refined with mpmath (50 digits) and tested against the DEFINITION of the problem
      (oscillation of sum_j (H + |z - x_j|^2)^(n-1) on the unit circle).           NUMERICAL EVIDENCE (float).

  python3 S7-falsify_b_explicitH.py kernel [nmin nmax]          (default 3 60)
      The inequality on which the theorem rests, tested directly at the boundary shift H_b for n = nmin..nmax in
      mpmath (>= 60 digits): V_H(r, s, theta) > 0 for r != s, computed from the definitions eq:fk, eq:K, eq:V
      (no reduction to H = 0), on theta = 2 pi p/(8n), for pairs that contain the extremal radius r = sqrt(H+1)
      (where e^{2 Y_H(r)} = X_n exactly), pairs with Y_H(r) = Y_H(s), and random pairs.  Also checked, coefficient
      by coefficient: the transfer identity eq:transfer / eq:VH, the sign of its bracket, e^{2 Y_H} >= X_n, and
      min_theta V_H >= Delta_1 + bracket (Theorem thm:convex + Lemma lem:convex).   NUMERICAL (high precision).
No absolute path, no user name.
"""
import importlib.util
import math
import os
import sys
import time
from fractions import Fraction

for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_v, '1')

import numpy as np
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('s7lib', os.path.join(HERE, 'S7-falsify_lib.py'))
L = importlib.util.module_from_spec(spec)
spec.loader.exec_module(L)

t0 = time.time()


def Xn(n):
    return Fraction(1) if n == 3 else Fraction((n - 1) * (3 * n * n - 13 * n + 16), 4)


def Hb(n):
    X = Xn(n)
    return (X - 1) ** 2 / (4 * X)


def run_hunt(n, seed):
    hb = Hb(n)
    Hs = [float(hb), 1.1 * float(hb)] if n > 3 else [0.0, 0.1]
    per = {3: dict(free=2500, slice=2500, deflate=2000), 4: dict(free=2500, slice=2500, deflate=2000),
           5: dict(free=1300, slice=1300, deflate=900), 6: dict(free=800, slice=800, deflate=550)}[n]
    print(f'target (b), n = {n}: X_n = {Xn(n)}, boundary shift H_b = {hb} = {float(hb):.6f}; seed {seed}')
    for H in Hs:
        chk = (math.sqrt(H + 1) + math.sqrt(H)) ** 2
        print(f' H = {H:.6f}: (sqrt(H+1)+sqrt(H))^2 = {chk:.6f}  (X_n = {float(Xn(n)):.6f})')
        acc = L.full_hunt(f'n={n} H={H:.4f}', n, 1.0, H + 1.0, math.sqrt(1 + H), per, seed, H=H, show_kinds=True)
        print('  ' + L.fmt_acc(f'(b) n={n} H={H:.4f}', acc) + f"; polygon classes reached {len(acc['classes'])} of "
              f'{math.factorial(n - 1)}', flush=True)
    print(f'time {time.time() - t0:.1f} s')


# ---------------------------------------------------------------------------------------------------------------
def fk_all(n, H, r):
    """f_k(r), k = 0..m, from eq:fk (mpmath)."""
    m = n - 1
    c = H + 1 + r * r
    out = []
    for k in range(0, m + 1):
        s = mp.mpf(0)
        for b in range(0, (m - k) // 2 + 1):
            s += L.gam(m, k, b) * r ** (2 * b + k) * c ** (m - 2 * b - k)
        out.append(s)
    return out


def hk_all(n, y):
    """h_k(y), k = 0..m, from eq:hk (mpmath)."""
    m = n - 1
    e2 = mp.exp(2 * y)
    out = []
    for k in range(0, m + 1):
        p = mp.mpf(0)
        for b in range(m - k, -1, -1):
            p = p * e2 + math.comb(m, b) * math.comb(m, b + k)
        out.append(mp.exp(-(m - k) * y) * p)
    return out


def run_kernel(nmin, nmax):
    rng = np.random.default_rng(11)
    worst_id = mp.mpf(0)
    min_ratio = None
    npairs = 0
    npts = 0
    nfail = 0
    min_margin = None
    print('target (b), kernel test at the boundary shift H_b(n).  Per n: pairs, min over pairs and theta of '
          'V_H/(Delta_1 + bracket), max coefficient error of the transfer identity')
    for n in range(nmin, nmax + 1):
        m = n - 1
        X = Xn(n)
        hbq = Hb(n)
        N = 8 * n
        pairs = []
        mp.mp.dps = 80
        us = [sgn * mp.mpf(u) for u in ('1e-6', '1e-3', '0.03', '0.3', '1', '3') for sgn in (1, -1)]
        Hm = mp.mpf(hbq.numerator) / hbq.denominator
        rstar = mp.sqrt(Hm + 1)
        for uu in us:
            pairs.append((rstar, rstar * mp.exp(uu), 'extremal'))
        for u in ('1e-3', '0.1', '1'):
            pairs.append((rstar * mp.exp(mp.mpf(u)), rstar * mp.exp(-mp.mpf(u)), 'equalY'))
        for i in range(24):
            spread = (2.5, 0.3, 0.02)[i % 3]                 # wide, moderate and very close to the extremal radius
            a, b = rng.uniform(-spread, spread, 2)
            pairs.append((rstar * mp.exp(mp.mpf(float(a))), rstar * mp.exp(mp.mpf(float(b))), 'random'))
        nmin_ratio = None
        nworst = mp.mpf(0)
        for (r, s, kind) in pairs:
            npairs += 1
            mp.mp.dps = 80 + int(m * abs(float(mp.log10(r / s)))) + 10
            ctab = [mp.cos(2 * mp.pi * q / N) for q in range(N)]
            fr = fk_all(n, Hm, r)
            fs = fk_all(n, Hm, s)
            # coefficients of V_H from eq:K and eq:V with phi = f
            pm_r, pm_s = fr[m], fs[m]
            a = [None] * (m + 1)
            a[0] = (pm_s ** 2 + pm_r ** 2) / (2 * pm_r * pm_s)
            for k in range(1, m + 1):
                ck = mp.mpf(n - k) / n
                a[k] = ck * (pm_s ** 2 * fr[k] / fs[k] + pm_r ** 2 * fs[k] / fr[k]) / (2 * pm_r * pm_s)
            # right-hand side of eq:transfer
            Yr = mp.acosh((Hm + 1 + r * r) / (2 * r))
            Ys = mp.acosh((Hm + 1 + s * s) / (2 * s))
            if mp.exp(2 * min(Yr, Ys)) < mp.mpf(X.numerator) / X.denominator * (1 - mp.mpf(10) ** (-60)):
                nfail += 1
                print(f'   !!! e^(2Y) < X_n at n={n}')
            hr = hk_all(n, Yr)
            hs = hk_all(n, Ys)
            d = [mp.cosh(m * (Yr - Ys))] + [mp.mpf(n - k) / n * mp.cosh(mp.log(hr[k] / hs[k])) for k in range(1, m + 1)]
            bracket = mp.cosh(m * mp.log(r / s)) - d[0]
            if bracket < -mp.mpf(10) ** (-60) * a[0]:
                nfail += 1
                print(f'   !!! negative bracket at n={n}')
            err = abs(a[0] - (d[0] + bracket)) / a[0]
            for k in range(1, m + 1):
                err = max(err, abs(a[k] - d[k]) / a[0])
            nworst = max(nworst, err)
            Delta1 = d[0] - 2 * d[1] + (d[2] if m >= 2 else 0)
            lower = Delta1 + bracket if kind != 'equalY' else bracket     # equal Y: V_0 = F_n >= 0 only
            vmin = None
            for p in range(N):
                V = a[0]
                for k in range(1, m + 1):
                    V += 2 * a[k] * ctab[(k * p) % N]
                npts += 1
                if vmin is None or V < vmin:
                    vmin = V
            if not vmin > 0:
                nfail += 1
                print(f'   !!! V_H <= 0 at n={n}, r={mp.nstr(r, 8)}, s={mp.nstr(s, 8)}: min {mp.nstr(vmin, 5)}')
            if lower <= 0:
                nfail += 1
                print(f'   !!! lower bound Delta_1 + bracket <= 0 at n={n} ({kind})')
            ratio = vmin / lower
            if ratio < 1 - mp.mpf(10) ** (-40):
                nfail += 1
                print(f'   !!! V_H < Delta_1 + bracket at n={n}, kind {kind}: ratio {mp.nstr(ratio, 8)}')
            if kind != 'equalY' and (nmin_ratio is None or ratio < nmin_ratio[0]):
                nmin_ratio = (ratio, kind, float(mp.log(s / r)))
            mg = vmin / a[0]
            if min_margin is None or mg < min_margin[0]:
                min_margin = (mg, n, kind, float(mp.log(s / r)))
        worst_id = max(worst_id, nworst)
        if min_ratio is None or nmin_ratio[0] < min_ratio[0]:
            min_ratio = nmin_ratio + (n,)
        if n <= 8 or n % 10 == 0:
            print(f'  n={n:2d}  H_b={float(hbq):12.4f}  pairs={len(pairs)}  min V_H/(Delta_1+bracket) - 1 = '
                  f'{mp.nstr(nmin_ratio[0] - 1, 6)} [{nmin_ratio[1]}, log(s/r)={nmin_ratio[2]:.2g}]  identity err '
                  f'{mp.nstr(nworst, 3)}   ({time.time() - t0:.0f} s)', flush=True)
    print(f'kernel totals: n = {nmin}..{nmax}, {npairs} pairs, {npts} (pair, theta) points, failures {nfail}')
    print(f'   max coefficient error of eq:transfer/eq:VH: {mp.nstr(worst_id, 3)}')
    print(f'   min over the pairs with Y_H(r) != Y_H(s) of V_H/(Delta_1 + bracket) - 1: {mp.nstr(min_ratio[0] - 1, 6)} '
          f'at n={min_ratio[3]} ({min_ratio[1]}, log(s/r)={min_ratio[2]:.3g})   [must be >= 0];')
    print('   for the pairs with Y_H(r) = Y_H(s) the test was V_H >= bracket (V_0 = F_n there), with equality at the Fejer zeros')
    print(f'   min over everything of V_H/cosh(m log(r/s)): {mp.nstr(min_margin[0], 6)} at n={min_margin[1]} '
          f'({min_margin[2]}, log(s/r)={min_margin[3]:.3g})')
    print(f'time {time.time() - t0:.1f} s')


if __name__ == '__main__':
    what = sys.argv[1] if len(sys.argv) > 1 else 'kernel'
    if what == 'hunt':
        run_hunt(int(sys.argv[2]), int(sys.argv[3]) if len(sys.argv) > 3 else 1)
    else:
        run_kernel(int(sys.argv[2]) if len(sys.argv) > 2 else 3, int(sys.argv[3]) if len(sys.argv) > 3 else 60)
