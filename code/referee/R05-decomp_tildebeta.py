#!/usr/bin/env python3
"""R05-decomp, part 2: the interpolated exponents (eq:tildebeta), numerically with 60 digits.

usage: python3 R05-decomp_tildebeta.py [NMIN NMAX]        (default 3 60)

 A1  g_k is the coefficient of w^k in (C+w+1/w)^m            (exact integers, m <= 9)
 A2  g_e: series of Lemma lem:even(i) against the 2F1 form     (two independent evaluations)
 A3  Lemma lem:even(ii): g_k = g_k(0) g_e(.;k^2) (m-k even),  g_k = g_k'(0) g_o(.;k^2) (m-k odd)
 A4  eq:tildebeta on a grid of C in (0,2), all k, all n in [NMIN,NMAX]:
       m-k even: tilde beta_k = beta_k;
       m-k odd : 0 < beta_k - tilde beta_k < 1, and beta_k - tilde beta_k = C (1-C^2/4)^(m-1/2)/(g_e g_o);
       0 <= tilde beta_k <= beta_k <= m-k;   k = m: both vanish;  k = 0 is treated like every other k.
 A5  behaviour at C = 2: tilde beta_k(2-) against beta_k(2) = (m^2-k^2)/(2m-1)  (is there a jump?),
     and at C -> 0 (beta_k -> 1, tilde beta_k -> 0 for m-k odd).
 A6  b_e against an independent integration of the Riccati equation eq:riccati (scipy, double precision).
 A7  0 < L_k - Lambda_k < tau_1 with 460 digits for pairs very close to C = 2 (where 50 digits do not resolve it).
"""
import os
import sys
import time
import importlib.util

here = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('r05lib', os.path.join(here, 'R05-decomp_lib.py'))
lib = importlib.util.module_from_spec(spec)
spec.loader.exec_module(lib)
import mpmath as mp

t0 = time.time()
NMIN = int(sys.argv[1]) if len(sys.argv) > 1 else 3
NMAX = int(sys.argv[2]) if len(sys.argv) > 2 else 60
lib.set_dps(60)
TOL = mp.mpf(10) ** (-45)
fails = []

# ---------------------------------------------------------------- A1
def laurent_power(m):
    """coefficients of (C+w+1/w)^m as dict {(deg_C, deg_w): int}."""
    poly = {(0, 0): 1}
    for _ in range(m):
        new = {}
        for (a, b), co in poly.items():
            for (da, db) in ((1, 0), (0, 1), (0, -1)):
                key = (a + da, b + db)
                new[key] = new.get(key, 0) + co
        poly = new
    return poly

cnt = 0
for m in range(2, 10):
    poly = laurent_power(m)
    for k in range(0, m + 1):
        mine = dict(lib.gamma_list(m, k))
        ref = {a: co for (a, b), co in poly.items() if b == k}
        cnt += 1
        if mine != ref:
            fails.append(('A1', m, k))
print('A1  g_k = [w^k](C+w+1/w)^m, exact, m = 2..9: %d polynomials compared, failures %d'
      % (cnt, len([f for f in fails if f[0] == 'A1'])))

# ---------------------------------------------------------------- A2, A3
worst2 = mp.mpf(0)
worst3 = mp.mpf(0)
cnt = 0
for n in (3, 4, 5, 8, 9, 14, 30, 31, 60):
    if not (NMIN <= n <= NMAX):
        continue
    m = n - 1
    for C in ('0.3', '1', '1.7', '1.9'):
        C = mp.mpf(C)
        for k in range(0, m + 1):
            g1, d1 = lib.ge_series(m, k * k, C)
            g2, d2 = lib.ge_hyp(m, k * k, C)
            e = max(abs(g1 - g2) / abs(g2), abs(d1 - d2) / max(abs(d2), 1))
            worst2 = max(worst2, e)
            gk, bk = lib.gk_and_beta(m, k, C)
            if (m - k) % 2 == 0:
                e3 = abs(gk / lib.gk_low(m, k) - g1) / abs(g1)
            else:
                go, dgo = lib.go_series(m, k * k, C)
                e3 = max(abs(gk / lib.gk_low(m, k) - go) / abs(go), abs(dgo / go - bk))
            worst3 = max(worst3, e3)
            cnt += 1
# a non-square nu as well
for (m, nu, C) in ((7, '10.3', '1.2'), (29, '500.25', '1.6'), (12, '0.5', '0.9')):
    g1, d1 = lib.ge_series(m, mp.mpf(nu), C)
    g2, d2 = lib.ge_hyp(m, mp.mpf(nu), C)
    worst2 = max(worst2, abs(g1 - g2) / abs(g2), abs(d1 - d2) / max(abs(d2), 1))
print('A2  series of Lemma lem:even(i) vs 2F1 form: %d cases, largest relative difference %s' % (cnt, mp.nstr(worst2, 3)))
print('A3  Lemma lem:even(ii) (g_k multiple of g_e resp. g_o; beta_k = b_e resp. b_o): largest relative difference %s' % mp.nstr(worst3, 3))
if worst2 > TOL or worst3 > TOL:
    fails.append(('A2/A3', worst2, worst3))

# ---------------------------------------------------------------- A4
GRID = ['0.0001', '0.001', '0.01', '0.05', '0.1', '0.2', '0.35', '0.5', '0.745', '1', '1.25', '1.5', '1.7',
        '1.85', '1.95', '1.99', '1.999', '1.999999']
print('A4  eq:tildebeta on C in', ', '.join(GRID))
print('      n   #(k,C)  max|beta-tb| (m-k even)   min d      max d     max|d - Wronskian formula|   max(tb/beta)  max beta/(m-k)   d<=1e-45')
tot = 0
for n in range(NMIN, NMAX + 1):
    m = n - 1
    e_even = mp.mpf(0)
    dmin = mp.mpf(10)
    dmax = mp.mpf(-10)
    e_wr = mp.mpf(0)
    r1 = mp.mpf(0)
    r2 = mp.mpf(0)
    tiny = 0
    cnt = 0
    for Cs in GRID:
        C = mp.mpf(Cs)
        for k in range(0, m + 1):
            gk, bk = lib.gk_and_beta(m, k, C)
            ge, dge = lib.ge_hyp(m, k * k, C)
            tb = dge / ge
            cnt += 1
            if not (bk <= (m - k) + TOL and tb >= -TOL and tb <= bk + TOL):
                fails.append(('A4-chain', n, k, Cs))
            if k == m:
                if not (tb == 0 and bk == 0):
                    fails.append(('A4-k=m', n, Cs, tb, bk))
                continue
            if tb <= 0:
                fails.append(('A4-pos', n, k, Cs))
            r1 = max(r1, tb / bk)
            r2 = max(r2, bk / (m - k))
            if (m - k) % 2 == 0:
                e_even = max(e_even, abs(bk - tb) / max(1, abs(bk)))
            else:
                d = bk - tb
                go = gk / lib.gk_low(m, k)
                dw = C * (1 - C * C / 4) ** (mp.mpf(2 * m - 1) / 2) / (ge * go)
                e_wr = max(e_wr, abs(d - dw))
                if not (dw > 0 and dw < 1):
                    fails.append(('A4-d-formula', n, k, Cs, dw))
                if dw > TOL:
                    # d is resolved by the working precision: test the inequality directly
                    if not (d > 0 and d < 1):
                        fails.append(('A4-d', n, k, Cs, d))
                    dmin = min(dmin, d)
                else:
                    tiny += 1
                dmax = max(dmax, d)
    tot += cnt
    if e_even > TOL or e_wr > TOL:
        fails.append(('A4-tol', n, e_even, e_wr))
    if n <= 10 or n % 10 == 0 or n in (29, 30, 31, NMAX):
        print('    %3d  %6d     %-10s            %-10s %-10s    %-10s              %-10s   %-10s     %d'
              % (n, cnt, mp.nstr(e_even, 3), mp.nstr(dmin, 3), mp.nstr(dmax, 8), mp.nstr(e_wr, 3),
                 mp.nstr(r1, 6), mp.nstr(r2, 6), tiny))
print('    total number of (n,k,C) tested: %d ; failures so far: %d' % (tot, len(fails)))
print('    (d = beta_k - tilde beta_k for m-k odd.  Where the Wronskian formula gives d <= 1e-45 the sign of d cannot be')
print('     seen with 60 digits; there only |d - formula| < 1e-45 is tested.  See A5 for one such case with 700 digits.)')

# ---------------------------------------------------------------- A5
print('A5  behaviour at C = 2 and at C = 0')
for (m, k) in ((2, 1), (7, 0), (7, 4), (8, 1), (29, 0), (29, 10), (30, 3), (59, 20), (59, 58)):
    if not (NMIN <= m + 1 <= NMAX):
        continue
    b2 = mp.mpf(m * m - k * k) / (2 * m - 1)
    beta2 = lib.gk_and_beta(m, k, 2)[1]
    line = []
    for j in (1, 2, 4, 8, 16, 30):
        C = 2 - mp.mpf(10) ** (-j)
        line.append(mp.nstr(lib.be_hyp(m, k * k, C) - b2, 3))
    g2, dg2 = lib.ge_hyp(m, k * k, 2)
    lim = dg2 / g2
    small = []
    for j in (1, 2, 4):
        C = mp.mpf(10) ** (-j)
        small.append(mp.nstr(lib.gk_and_beta(m, k, C)[1] - lib.be_hyp(m, k * k, C), 8))
    print('    m=%2d k=%2d (m-k %s): beta_k(2) = %s, (m^2-k^2)/(2m-1) = %s, 2F1 value of b_e at z=1: %s'
          % (m, k, 'odd ' if (m - k) % 2 else 'even', mp.nstr(beta2, 15), mp.nstr(b2, 15), mp.nstr(lim, 15)))
    print('         tilde beta_k(2-10^-j) - beta_k(2), j = 1,2,4,8,16,30: ' + '  '.join(line))
    print('         beta_k - tilde beta_k at C = 10^-1, 10^-2, 10^-4      : ' + '  '.join(small))
    if abs(beta2 - b2) > TOL or abs(lim - b2) > TOL:
        fails.append(('A5', m, k))
# non-square nu: limit (m^2-nu)/(2m-1)
for (m, nu) in ((7, '10.3'), (29, '500.25')):
    lim = lib.be_hyp(m, mp.mpf(nu), 2 - mp.mpf(10) ** (-30))
    print('    m=%2d nu=%s: b_e(2-1e-30;nu) = %s, (m^2-nu)/(2m-1) = %s'
          % (m, nu, mp.nstr(lim, 20), mp.nstr((m * m - mp.mpf(nu)) / (2 * m - 1), 20)))
# one case where d is far below 1e-45, with 700 digits
old = mp.mp.dps
mp.mp.dps = 700
m, k = 59, 20
C = mp.mpf('1.999999')
gk, bk = lib.gk_and_beta(m, k, C)
ge, dge = lib.ge_hyp(m, k * k, C)
d = bk - dge / ge
dw = C * (1 - C * C / 4) ** (mp.mpf(2 * m - 1) / 2) / (ge * gk / lib.gk_low(m, k))
print('    700 digits, m=59, k=20, C=1.999999: beta_k - tilde beta_k = %s, Wronskian formula %s, relative difference %s'
      % (mp.nstr(d, 10), mp.nstr(dw, 10), mp.nstr(abs(d - dw) / dw, 3)))
if not (d > 0 and abs(d - dw) < dw * mp.mpf(10) ** (-200)):
    fails.append(('A5-700', d, dw))
mp.mp.dps = old

# ---------------------------------------------------------------- A6
try:
    import numpy as np
    from scipy.integrate import solve_ivp
    worst = 0.0
    for (m, k) in ((7, 0), (7, 4), (12, 5), (29, 0), (29, 10), (30, 3), (59, 20)):
        v = float(m * m - k * k)

        def rhs(t, b):
            C = np.exp(t)
            rho = 4.0 / (C * C) - 1.0
            return (v - rho * b * b - (2 * m - 1 - rho) * b) / rho

        C0 = 0.25
        b0 = float(lib.ge_series(m, k * k, C0)[1] / lib.ge_series(m, k * k, C0)[0])
        pts = [0.745, 1.5, 1.9, 1.99]
        sol = solve_ivp(rhs, (np.log(C0), np.log(1.99)), [b0], method='Radau', rtol=1e-11, atol=1e-13,
                        t_eval=[np.log(x) for x in pts])
        for x, bnum in zip(pts, sol.y[0]):
            bref = float(lib.be_hyp(m, k * k, x))
            worst = max(worst, abs(bnum - bref) / max(1.0, abs(bref)))
    print('A6  Riccati equation eq:riccati integrated by scipy (Radau) from C=0.25 vs 2F1 form at C=0.745,1.5,1.9,1.99: largest relative difference %.2e' % worst)
    if worst > 1e-7:
        fails.append(('A6', worst))
except Exception as ex:   # pragma: no cover
    print('A6  skipped:', ex)

# ---------------------------------------------------------------- A7
# 0 < L_k - Lambda_k < tau_1 for pairs so close to 2 that 50 digits do not resolve the difference (cf. part 3)
old = mp.mp.dps
mp.mp.dps = 460
cnt = 0
smallest = mp.inf
for n in (31, 60):
    if not (NMIN <= n <= NMAX):
        continue
    m = n - 1
    for (C1s, C2s) in (('2', '1.999'), ('1.999', '1.99'), ('100', '1.95'), ('2.5', '1.999999')):
        C1 = mp.mpf(C1s)
        C2 = mp.mpf(C2s)
        Cm = min(C1, mp.mpf(2))
        tau1 = mp.log(Cm / C2)
        for k in range(0, m):
            if (m - k) % 2 == 0:
                continue
            # below 2:  L_k - Lambda_k = log(g_k(Cm)/g_k(C2)) - log(g_e(Cm;k^2)/g_e(C2;k^2));  above 2 the integrands agree
            dd = mp.log(lib.gk_and_beta(m, k, Cm)[0] / lib.gk_and_beta(m, k, C2)[0]) \
                - mp.log(lib.ge_hyp(m, k * k, Cm)[0] / lib.ge_hyp(m, k * k, C2)[0])
            cnt += 1
            smallest = min(smallest, dd)
            if not (dd > mp.mpf(10) ** (-420) and dd < tau1):
                fails.append(('A7', n, k, C1s, C2s, dd))
print('A7  460 digits: 0 < L_k - Lambda_k < tau_1 for n = 31, 60, all k with m-k odd (k = 0 included), pairs (2,1.999), (1.999,1.99), '
      '(100,1.95), (2.5,1.999999): %d cases, smallest difference %s' % (cnt, mp.nstr(smallest, 5)))
mp.mp.dps = old

print()
print('failures:', len(fails))
for f in fails[:30]:
    print('   FAIL', f)
print('time %.1f s' % (time.time() - t0))
sys.exit(1 if fails else 0)
