#!/usr/bin/env python3
"""R05-decomp, part 3: eq:LamL, Lemma lem:decomp, Lemma lem:slack (S > 0 and every link of its proof),
M >= 0 and V > 0, numerically for many pairs (C_1, C_2).

usage: python3 R05-decomp_kernel.py NMIN NMAX [grid|random|random2|extreme] [NPAIRS] [SEED]

  grid   : all 300 pairs C_1 > C_2 from a fixed list of 25 values of C (16 below 2, C = 2, 8 above 2);
  random : NPAIRS (default 20) random pairs per n; C_2 = 2*10^(-3u), tau = 10^(-3+3.7u'), C_1 = C_2 e^tau;
  extreme: 16 fixed pairs with very large or very small C or tau (C from 1e-8 to 1e6, tau from 1e-9 to 27.6);
  random2: NPAIRS random pairs per n; C_2 = 2*10^(-3u), log C_1 uniform in [log C_2, log 50]  (many pairs C_2 < 2 < C_1).

All quantities are computed from the definitions with mpmath (50 digits):
  L_k = log(g_k(C_1)/g_k(C_2)) from the polynomials g_k;
  Lambda_k = int tilde beta_k dC/C = log g_e(min(C_1,2);k^2) - log g_e(C_2;k^2) + [C_1>2] log(g_k(C_1)/g_k(2))  (C_2 < 2),
             = L_k (C_2 >= 2);  g_e by the hypergeometric form (checked against the series in part 2);
  V (eq:calV), F_n (eq:fejer, closed form), M (eq:Mdef), S (eq:slack).
Minima over theta: the coefficients are divided by the value at theta = 0 (all coefficients are >= 0, so this is the
sum of their absolute values), converted to double precision and evaluated by an FFT with 4096 points; the lowest
grid minima are refined by Newton's method.  The rounding error of this step is about 1e-13 in the normalised units.
"""
import os
import sys
import time
import random
import importlib.util

import numpy as np

here = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('r05lib', os.path.join(here, 'R05-decomp_lib.py'))
lib = importlib.util.module_from_spec(spec)
spec.loader.exec_module(lib)
import mpmath as mp
from fractions import Fraction as Fr

t0 = time.time()
NMIN = int(sys.argv[1]) if len(sys.argv) > 1 else 8
NMAX = int(sys.argv[2]) if len(sys.argv) > 2 else 12
MODE = sys.argv[3] if len(sys.argv) > 3 else 'grid'
NPAIRS = int(sys.argv[4]) if len(sys.argv) > 4 else 20
SEED = int(sys.argv[5]) if len(sys.argv) > 5 else 20261227
lib.set_dps(50)
TOL = mp.mpf(10) ** (-38)
RES = mp.mpf(10) ** (-36)     # differences L_k - Lambda_k below RES*max(1, m tau) are not resolved by 50 digits
NFFT = 4096
GRID = ['0.001', '0.01', '0.05', '0.1', '0.2', '0.35', '0.5', '0.745', '1', '1.25', '1.5', '1.7', '1.85', '1.95',
        '1.99', '1.999', '2', '2.001', '2.01', '2.1', '2.5', '3', '5', '10', '100']
EXTREME = [('1e6', '1e-6'), ('1e6', '1.999999'), ('2.000001', '1.999999'), ('2', '1e-8'), ('1e-7', '1e-8'),
           ('1.0000001', '1'), ('1e3', '2'), ('2.000000001', '2'), ('2', '1.999999999'), ('0.001000001', '0.001'),
           ('50', '49.99'), ('1e6', '0.3'), ('1.9999', '1e-5'), ('0.30000001', '0.3'), ('3', '1e-3'), ('1e4', '1.5')]
rng = random.Random(SEED)
fails = []


def trig_min(coef):
    """coef[k], k = 0..m (floats): minimum over theta of coef[0] + 2 sum_{k>=1} coef[k] cos(k theta)."""
    m = len(coef) - 1
    arr = np.zeros(NFFT)
    arr[0] = coef[0]
    arr[1:m + 1] = coef[1:]
    arr[NFFT - m:] = coef[1:][::-1]
    vals = np.fft.fft(arr).real
    half = vals[:NFFT // 2 + 1]
    idx = np.argsort(half)[:6]
    ks = np.arange(1, m + 1)
    c = np.asarray(coef[1:])
    best = float(half.min())
    for j in idx:
        th = 2 * np.pi * j / NFFT
        for _ in range(6):
            d1 = -2 * np.sum(c * ks * np.sin(ks * th))
            d2 = -2 * np.sum(c * ks * ks * np.cos(ks * th))
            if d2 <= 0:
                break
            step = d1 / d2
            if abs(step) > 2 * np.pi / NFFT:
                break
            th -= step
        v = coef[0] + 2 * np.sum(c * np.cos(ks * th))
        best = min(best, float(v))
    return best


def mp_min(coef, n):
    """the same minimum with mpmath, for the cases in which the normalised minimum is below 1e-9 and double precision
    cannot decide its sign: Newton's method started at the zeros 2 pi j/n of the Fejer kernel and at theta = pi.
    coef[k], k = 0..m, mp numbers."""
    m = len(coef) - 1
    best = mp.inf
    cands = [2 * mp.pi * j / n for j in range(1, n // 2 + 1)] + [mp.pi]
    for th in cands:
        for _ in range(8):
            d1 = -2 * sum(coef[k] * k * mp.sin(k * th) for k in range(1, m + 1))
            d2 = -2 * sum(coef[k] * k * k * mp.cos(k * th) for k in range(1, m + 1))
            if d2 <= 0:
                break
            step = d1 / d2
            if abs(step) > mp.pi / (2 * n):
                break
            th -= step
            if abs(step) < mp.mpf(10) ** (-20):
                break
        v = coef[0] + 2 * sum(coef[k] * mp.cos(k * th) for k in range(1, m + 1))
        best = min(best, v)
    return best


def sums_exact(m):
    n = m + 1
    ks = [k for k in range(1, m) if (m - k) % 2 == 1]
    S1 = sum((Fr(n - k, n) * Fr(m * m - k * k, 2 * m - 1) for k in ks), Fr(0))
    S2 = sum((Fr(n - k, n) * (m - k) for k in ks), Fr(0))
    return S1, S2


print('mode %s, n = %d..%d, 50 digits' % (MODE, NMIN, NMAX))
print('columns: n | pairs (C1<=2 / C2<2<C1 / C2>=2) | min S/(cosh(m tau)-1) | min S/LB (LB = lower bound in the proof of '
      'Lemma lem:slack, tau_1>0) | min_theta M/M(0) | min_theta V/V(0) | min (V-F_n-M-S)/V(0) | max |V-F_n-M-S - formula|/V(0) '
      '| #(k, pair) with m-k odd, C_2<2 for which 0 < L_k-Lambda_k < tau_1 is resolved by 50 digits and holds / all such (k, pair)')
for n in range(NMIN, NMAX + 1):
    m = n - 1
    pot = lib.Potentials(n)
    c = pot.c
    S1, S2 = sums_exact(m)
    bb = [mp.mpf(m * m - k * k) / (2 * m - 1) for k in range(m + 1)]
    br1 = (mp.mpf(m) ** 2 - bb[0] ** 2) / 2 - 2 * mp.mpf(S1.numerator) / S1.denominator
    br2 = m * (m - bb[0]) - 2 * mp.mpf(S2.numerator) / S2.denominator
    odd = [k for k in range(1, m) if (m - k) % 2 == 1]
    thetas = [mp.mpf(0), mp.pi, 2 * mp.pi / n, mp.pi / n, mp.mpf(1), mp.mpf('2.5'), mp.mpf('0.01')]
    cosk = [[mp.cos(k * th) for k in range(m + 1)] for th in thetas]
    fej = [lib.fejer(n, th) for th in thetas]

    if MODE == 'grid':
        pts = [mp.mpf(x) for x in GRID]
        data = [pot.at(C) for C in pts]
        pairs = [(i, j) for i in range(len(pts)) for j in range(len(pts)) if pts[i] > pts[j]]
        getpair = lambda ij: (pts[ij[0]], pts[ij[1]], data[ij[0]], data[ij[1]])
    elif MODE == 'extreme':
        pairs = [(mp.mpf(x), mp.mpf(y)) for (x, y) in EXTREME]
        getpair = lambda xy: (xy[0], xy[1], pot.at(xy[0]), pot.at(xy[1]))
    else:
        pairs = list(range(NPAIRS))

        def getpair(_):
            C2 = 2 * mp.mpf(10) ** (-3 * rng.random())
            if MODE == 'random':
                tau = mp.mpf(10) ** (-3 + 3.7 * rng.random())
            else:      # 'random2': log C_1 uniform between log C_2 and log 50
                tau = (mp.log(50) - mp.log(C2)) * mp.mpf(rng.random())
            C1 = C2 * mp.exp(tau)
            return C1, C2, pot.at(C1), pot.at(C2)

    cnt = [0, 0, 0]
    nmp = 0
    resolved = 0
    unresolved = 0
    minS = mp.inf
    minSLB = mp.inf
    minM = 1.0
    minV = 1.0
    minR = 1.0
    maxRerr = mp.mpf(0)
    argM = None
    for pr in pairs:
        C1, C2, d1, d2 = getpair(pr)
        tau = mp.log(C1 / C2)
        L = [d1[0][k] - d2[0][k] for k in range(m + 1)]
        Lam = [d1[1][k] - d2[1][k] for k in range(m + 1)]
        tau1 = mp.log(min(C1, mp.mpf(2)) / C2) if C2 < 2 else mp.mpf(0)
        tau2 = tau - tau1
        cnt[0 if C1 <= 2 else (1 if C2 < 2 else 2)] += 1
        scale = max(mp.mpf(1), m * tau)
        # ---- eq:LamL
        for k in range(m + 1):
            if not (-TOL * scale <= Lam[k] <= L[k] + TOL * scale and L[k] <= (m - k) * tau + TOL * scale):
                fails.append(('LamL-chain', n, k, C1, C2))
            if ((m - k) % 2 == 0 or C2 >= 2) and abs(Lam[k] - L[k]) > TOL * scale:
                fails.append(('LamL-equal', n, k, C1, C2, Lam[k] - L[k]))
            if (m - k) % 2 == 1 and C2 < 2:
                dd = L[k] - Lam[k]
                if abs(dd) <= RES * scale:
                    unresolved += 1          # L_k - Lambda_k is below the working precision
                elif not (dd > 0 and dd < tau1):
                    fails.append(('LamL-strict', n, k, C1, C2, dd, tau1))
                else:
                    resolved += 1
        if abs(Lam[m]) > TOL or abs(L[m]) > TOL:
            fails.append(('LamL-m', n, C1, C2))
        if m % 2 == 1 and C2 < 2 and abs(L[0] - Lam[0]) > RES * scale and not (Lam[0] < L[0]):
            fails.append(('Lam0<L0', n, C1, C2))
        if not (L[0] < m * tau):
            fails.append(('L0<m tau', n, C1, C2))
        # ---- coefficients
        chL = [mp.cosh(x) for x in L]
        chLam = [mp.cosh(x) for x in Lam]
        a = [c[k] * (mp.cosh(Lam[k]) - 1) for k in range(m + 1)]       # M
        v = [mp.cosh(m * tau)] + [c[k] * chL[k] for k in range(1, m + 1)]  # V
        # cosh L - cosh Lambda = 2 sinh((L+Lambda)/2) sinh((L-Lambda)/2): no cancellation beyond that in L - Lambda
        D = {k: max(L[k] - Lam[k], mp.mpf(0)) for k in odd}
        chdiff = {k: 2 * mp.sinh((L[k] + Lam[k]) / 2) * mp.sinh(D[k] / 2) for k in odd}
        dk = {k: c[k] * chdiff[k] for k in odd}
        S = mp.cosh(m * tau) - chLam[0] - 2 * sum(dk.values())
        M0 = a[0] + 2 * sum(a[1:])
        V0 = v[0] + 2 * sum(v[1:])
        # ---- S > 0
        if not S > 0:
            fails.append(('S<=0', n, C1, C2, S))
        minS = min(minS, S / (mp.cosh(m * tau) - 1))
        # ---- Lemma lem:slack, link by link
        if tau1 > 0:
            Bk = [bb[k] * tau1 + (m - k) * tau2 for k in range(m + 1)]
            B = Bk[0]
            h = (m - bb[0]) * tau1
            if abs(B + h - m * tau) > TOL * scale:
                fails.append(('B+h', n, C1, C2))
            for k in range(m + 1):
                if not (L[k] <= Bk[k] + TOL * scale and Bk[k] <= B + TOL * scale):
                    fails.append(('L<=B_k<=B', n, k, C1, C2))
            shB = mp.sinh(B)
            for k in odd:
                lhs = chdiff[k]
                mid1 = D[k] * mp.sinh(L[k])
                mid2 = tau1 * mp.sinh(Bk[k])
                rhs = tau1 * Bk[k] / B * shB
                if not (lhs <= mid1 * (1 + TOL) + TOL and mid1 <= mid2 * (1 + TOL) + TOL and mid2 <= rhs * (1 + TOL) + TOL):
                    fails.append(('mvt-chain', n, k, C1, C2))
            lhs = mp.cosh(m * tau) - chLam[0]
            mid = mp.cosh(B + h) - mp.cosh(B)
            rhs = shB / B * h * (B + h / 2)
            if not (lhs >= mid * (1 - TOL) - TOL and mid >= rhs * (1 - TOL) - TOL):
                fails.append(('cosh-chain', n, C1, C2))
            LB = tau1 * shB / B * (tau1 * br1 + tau2 * br2)
            if not S >= LB * (1 - TOL):
                fails.append(('S>=LB', n, C1, C2, S, LB))
            if LB > 0:
                minSLB = min(minSLB, S / LB)
            elif n >= 8:
                fails.append(('LB<=0', n, C1, C2, LB))
        elif not (C2 >= 2 and abs(S - (mp.cosh(m * tau) - chL[0])) <= mp.mpf(10) ** (-30) * (mp.cosh(m * tau) - chL[0])):
            fails.append(('tau1=0', n, C1, C2))
        # ---- Lemma lem:decomp at 7 values of theta (mp)
        for ti in range(len(thetas)):
            ck = cosk[ti]
            Vt = v[0] + 2 * sum(v[k] * ck[k] for k in range(1, m + 1))
            Mt = a[0] + 2 * sum(a[k] * ck[k] for k in range(1, m + 1))
            R = Vt - fej[ti] - Mt - S
            Rf = 2 * sum(dk[k] * (1 + ck[k]) for k in odd)
            maxRerr = max(maxRerr, abs(R - Rf) / V0)
            if R < -TOL * V0:
                fails.append(('decomp', n, C1, C2, ti, R / V0))
        # ---- minima over theta (double precision, normalised)
        af = [float(x / M0) for x in a]
        vf = [float(x / V0) for x in v]
        r0 = 2 * sum(dk.values())
        rf = [float(r0 / V0)] + [float(dk[k] / V0) if k in dk else 0.0 for k in range(1, m + 1)]
        mM = trig_min(af)
        mV = trig_min(vf)
        mR = trig_min(rf)
        if mV < 1e-9:      # tiny tau: V is F_n plus a term of order tau^2; decide the sign with 50 digits
            mV = float(mp_min([x / V0 for x in v], n))
            nmp += 1
        if mM < 1e-9:
            mM = float(mp_min([x / M0 for x in a], n))
            nmp += 1
        if mM < minM:
            minM = mM
            argM = (mp.nstr(C1, 8), mp.nstr(C2, 8))
        minV = min(minV, mV)
        minR = min(minR, mR)
        if mM < -1e-12:
            fails.append(('M<0', n, mp.nstr(C1, 12), mp.nstr(C2, 12), mM))
        if mV <= 0:
            fails.append(('V<=0', n, mp.nstr(C1, 12), mp.nstr(C2, 12), mV))
        if mR < -1e-12:
            fails.append(('R<0', n, mp.nstr(C1, 12), mp.nstr(C2, 12), mR))
    if maxRerr > mp.mpf(10) ** (-40):
        fails.append(('decomp-identity', n, maxRerr))
    print('%3d | %4d (%3d/%3d/%3d) | %-10s | %-10s | %.3e at C1=%s, C2=%s | %.3e | %+.1e | %s | %d/%d'
          % (n, sum(cnt), cnt[0], cnt[1], cnt[2], mp.nstr(minS, 6), mp.nstr(minSLB, 6), minM, argM[0], argM[1],
             minV, minR, mp.nstr(maxRerr, 2), resolved, resolved + unresolved) + (' | %d minima by mpmath' % nmp if nmp else ''))
    sys.stdout.flush()

print()
print('failures:', len(fails))
kinds = {}
for f in fails:
    kinds.setdefault((f[0], f[1]), []).append(f)
for key in sorted(kinds):
    print('   FAIL %-14s n=%-3d  count %d   first: %s' % (key[0], key[1], len(kinds[key]),
                                                         ', '.join(str(x) if not isinstance(x, mp.mpf) else mp.nstr(x, 10) for x in kinds[key][0][2:])))
print('time %.1f s' % (time.time() - t0))
sys.exit(1 if fails else 0)
