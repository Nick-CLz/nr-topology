#!/usr/bin/env python3
"""S5-limits-changed_vinf.py  --  referee checks for Section 4 (lem:convex) and Section 5.1
(lem:Vinf, thm:A, rem:poisson) of paper/main.tex.   n in {2,3,4,7,19,100}.

  [C1] lem:convex / eq:abel: d_0 + 2 sum d_k cos k th = sum_j Delta_j S_j(th) for random finitely supported
       rational sequences: EXACT comparison of all Fourier coefficients (Fraction), plus mpmath evaluation with
       the closed form (sin(j th/2)/sin(th/2))^2, and the reading S_j = j^2 at th in 2 pi Z.
  [C2] S_j: sum_{|l|<j}(j-|l|)e^{il th} = (sin(j th/2)/sin(th/2))^2, S_1 = 1                    mpmath 50 digits
  [V1] lem:Vinf: second differences of d_k = g(k) (k <= n), 0 (k > n), g(t) = (1-t/n) cosh((m-t) tau):
       Delta_j > 0 (1 <= j <= m-1), Delta_m = (2/n)(cosh tau - 1), Delta_n = 1/n, Delta_j = 0 (j > n);
       d_0 - 2 d_1 + d_2 = Delta_1(tau) as displayed; V_inf(tau,th) = sum_j Delta_j S_j(th) >= Delta_1(tau);
       V_inf(0,.) = F_n and Delta_1(0) = 0.                                                     mpmath 60 digits
  [V2] g'' formula (sympy, symbolic); g'' > 0 on [0,m]; g''(n) < 0 (g not convex on [m,n]).
  [V3] independent exact confirmation of Delta_1(tau) > 0: every Taylor coefficient of Delta_1 in tau^2 is a
       positive rational (first 80 coefficients, exact integers).
  [V4] smallest value of V_inf(tau,th)/Delta_1(tau) and of V_inf itself on a (tau, th) grid (float64 scan + mp
       re-evaluation at the minimiser): is the bound respected, is it attained?
  [Q1] rem:poisson: P_rho closed form; cosh((m-|k|)tau) = sinh(m tau) A_k for |k| <= m with A_k summed
       directly; A_k = (1/2m) sum_p P_rho(pi p/m) e^{i pi p k/m} for all k mod 2m.               mpmath 60 digits
  [Q2] eq:Vinfpoisson at random (tau, th); its right-hand side is a sum of nonnegative terms.     mpmath 60 digits
  [Q3] 'consecutive translates of F_n by pi/m have no common zero': exact arithmetic on the zero set
       (2 pi l/n + pi/m is a zero iff n | (2 l m + n) / ... ), plus the numerical value of
       min_l F_n(2 pi l/n + pi/m) and min_l F_n(2 pi l/n - pi/m); n = 2 treated separately.
  [Q4] Toeplitz matrix T = (cosh((m-|i-j|)tau))_{i,j=0..m}: (a) equals the principal submatrix (indices 0..m)
       of the circulant C = (sinh(m tau) A_{i-j}) on Z/2m, entry by entry (mp); (b) C v_p = lambda_p v_p with
       v_p = (e^{i pi p k/m})_k, lambda_p = sinh(m tau) P_rho(pi p/m) > 0 (mp); (c) T is positive definite:
       mp Cholesky succeeds; (d) lambda_min(T) >= min_p lambda_p = sinh(m tau) tanh(tau/2) (numpy float);
       (e) V_inf(tau,th) = (1/n) z^* T z with z = (e^{i j th})_{j=0..m} (mp).
No absolute paths; nothing is written to disk.
"""
import os
import sys
import random
from fractions import Fraction as Fr
from math import comb

import mpmath as mp
import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..'))

mp.mp.dps = 60
NS = [2, 3, 4, 7, 19, 100]
random.seed(777)
FAIL = []
TOL = mp.mpf(10) ** -40


def check(name, ok, info=''):
    tag = 'ok  ' if ok else 'FAIL'
    if not ok:
        FAIL.append(name)
    print(f'  [{tag}] {name} {info}')


def rnd(a, b):
    return mp.mpf(random.uniform(a, b))


def Sj_closed(j, th):
    s = mp.sin(th / 2)
    if abs(s) < mp.mpf(10) ** -50:
        return mp.mpf(j) ** 2                       # the reading at th in 2 pi Z
    return (mp.sin(j * th / 2) / s) ** 2


def fejer(n, th):
    return 1 + 2 * mp.fsum((1 - mp.mpf(k) / n) * mp.cos(k * th) for k in range(1, n))


# ----------------------------------------------------------------------------------------------- [C1], [C2]
print('== [C1] eq:abel, exact Fourier coefficients and mp evaluation')
ok_exact = True
w = mp.mpf(0)
for trial in range(200):
    L = random.randint(1, 12)                       # d_k = 0 for k >= L
    d = [Fr(random.randint(-50, 50), random.randint(1, 9)) for _ in range(L)] + [Fr(0)] * 3
    Delta = {j: d[j - 1] - 2 * d[j] + d[j + 1] for j in range(1, L + 2)}       # Delta_j = 0 for j > L+1
    # coefficient of e^{il th} on the right: sum_{j > |l|} (j - |l|) Delta_j
    for l in range(-(L + 2), L + 3):
        coef = sum((j - abs(l)) * Delta[j] for j in Delta if j > abs(l))
        want = d[abs(l)] if abs(l) < L else Fr(0)
        if coef != want:
            ok_exact = False
    if trial < 40:
        for th in [rnd(-7, 7), mp.mpf(0), 2 * mp.pi, -4 * mp.pi, mp.pi, mp.mpf('1e-30')]:
            lhs = mp.mpf(d[0].numerator) / d[0].denominator + 2 * mp.fsum(
                mp.mpf(d[k].numerator) / d[k].denominator * mp.cos(k * th) for k in range(1, L))
            rhs = mp.fsum(mp.mpf(Delta[j].numerator) / Delta[j].denominator * Sj_closed(j, th) for j in Delta)
            w = max(w, abs(lhs - rhs) / (1 + abs(lhs)))
check('C1 exact coefficients (200 random sequences)', ok_exact)
check('C1 mp evaluation incl. th = 0, 2 pi, -4 pi (limit j^2), pi, 1e-30', w < TOL, f'max scaled err {mp.nstr(w, 3)}')

print('== [C2] S_j closed form')
w = mp.mpf(0)
for j in [1, 2, 3, 7, 20, 100]:
    for _ in range(10):
        th = rnd(-7, 7)
        direct = mp.fsum((j - abs(l)) * mp.cos(l * th) for l in range(-(j - 1), j))
        w = max(w, abs(direct - Sj_closed(j, th)) / (1 + abs(direct)))
    w = max(w, abs(mp.fsum((j - abs(l)) for l in range(-(j - 1), j)) - mp.mpf(j) ** 2))
check('C2 S_j sum = closed form; S_j(0) = j^2; S_1 = 1', w < TOL and Sj_closed(1, mp.mpf('0.3')) == 1, f'max scaled err {mp.nstr(w, 3)}')


# ----------------------------------------------------------------------------------------------- [V1]
def d_seq(n, tau):
    """d_0..d_{n+2} of the proof of lem:Vinf."""
    m = n - 1
    d = [(1 - mp.mpf(k) / n) * mp.cosh((m - k) * tau) for k in range(n + 1)]
    return d + [mp.mpf(0), mp.mpf(0)]


def Vinf(n, tau, th):
    m = n - 1
    return mp.cosh(m * tau) + 2 * mp.fsum((1 - mp.mpf(k) / n) * mp.cosh((m - k) * tau) * mp.cos(k * th) for k in range(1, m + 1))


def Delta1_paper(n, tau):
    m = n - 1
    return mp.cosh(m * tau) - 2 * (1 - mp.mpf(1) / n) * mp.cosh((m - 1) * tau) + (1 - mp.mpf(2) / n) * mp.cosh((m - 2) * tau)


print('== [V1] second differences in the proof of lem:Vinf, and V_inf >= Delta_1')
TAUS = [mp.mpf(t) for t in ['1e-12', '1e-6', '1e-3', '0.01', '0.1', '0.5', '1', '3', '10']]
for n in NS:
    m = n - 1
    ok = True
    worst_rel = mp.mpf(0)
    min_ratio = mp.inf
    for tau in TAUS:
        d = d_seq(n, tau)
        Dl = {j: d[j - 1] - 2 * d[j] + d[j + 1] for j in range(1, n + 2)}
        scale = d[0]
        if any(Dl[j] <= 0 for j in range(1, m)):                       # 1 <= j <= m-1
            ok = False
        worst_rel = max(worst_rel, abs(Dl[m] - 2 * (mp.cosh(tau) - 1) / n) / scale, abs(Dl[n] - mp.mpf(1) / n), abs(Dl[n + 1]),
                        abs(Dl[1] - Delta1_paper(n, tau)) / scale)
        if not (Dl[m] > 0 and Dl[n] > 0 and Delta1_paper(n, tau) > 0):
            ok = False
        if abs(d[0] - mp.cosh(m * tau)) > 0 or abs(d[m] - mp.mpf(1) / n) > TOL or d[n] != 0:
            ok = False
        # V_inf - Delta_1 = sum_{j >= 2} Delta_j S_j >= 0 on a grid containing the Fejer zeros
        ths = [2 * mp.pi * q / (4 * n) for q in range(0, 4 * n + 1)] if n <= 19 else [2 * mp.pi * q / (2 * n) for q in range(0, 2 * n + 1, 7)]
        ths += [rnd(0, 2 * mp.pi) for _ in range(3)]
        for th in ths:
            V = Vinf(n, tau, th)
            viaabel = mp.fsum(Dl[j] * Sj_closed(j, th) for j in Dl)
            worst_rel = max(worst_rel, abs(V - viaabel) / scale)
            if V < Dl[1] * (1 - mp.mpf(10) ** -25) - mp.mpf(10) ** -45 * scale:
                ok = False
            min_ratio = min(min_ratio, V / Dl[1])
    # tau = 0
    z = max(abs(Vinf(n, mp.mpf(0), th) - fejer(n, th)) for th in [mp.mpf('0.3'), mp.mpf(2), mp.pi])
    check(f'n={n:3d} V1', ok and worst_rel < mp.mpf(10) ** -35 and z < TOL and abs(Delta1_paper(n, mp.mpf(0))) < TOL,
          f'max rel err {mp.nstr(worst_rel, 3)}; min over grid of V_inf/Delta_1 = {mp.nstr(min_ratio, 8)}')

# ----------------------------------------------------------------------------------------------- [V2]
print('== [V2] g\'\' (symbolic) and its sign')
t, tau, nn = sp.symbols('t tau n', positive=True)
mm = nn - 1
g = (1 - t / nn) * sp.cosh((mm - t) * tau)
claimed = (1 - t / nn) * tau ** 2 * sp.cosh((mm - t) * tau) + 2 * tau / nn * sp.sinh((mm - t) * tau)
check('V2 g\'\'(t) equals the displayed formula (sympy)', sp.simplify(sp.diff(g, t, 2) - claimed) == 0)
ok = True
for n in NS:
    m = n - 1
    for tv in TAUS:
        gpp = lambda x: (1 - x / n) * tv ** 2 * mp.cosh((m - x) * tv) + 2 * tv / n * mp.sinh((m - x) * tv)
        if any(gpp(mp.mpf(m) * q / 50) <= 0 for q in range(51)):
            ok = False
        if not gpp(mp.mpf(n)) < 0:
            ok = False
check('V2 g\'\' > 0 on [0,m] (51 points each), g\'\'(n) < 0, all n and tau in the list', ok)

# ----------------------------------------------------------------------------------------------- [V3]
print('== [V3] Taylor coefficients of Delta_1(tau): n * [m^{2i} - 2 c_1 (m-1)^{2i} + c_2 (m-2)^{2i}] > 0, exact')
for n in NS:
    m = n - 1
    okc = True
    first = None
    for i in range(1, 81):
        val = n * m ** (2 * i) - 2 * (n - 1) * (m - 1) ** (2 * i) + (n - 2) * (m - 2) ** (2 * i)      # integer
        if i == 1:
            first = val
        if val <= 0:
            okc = False
    val0 = n - 2 * (n - 1) + (n - 2)
    check(f'n={n:3d} V3 (order-0 coefficient = {val0}; n*coefficient of tau^2/2 = {first})', okc and val0 == 0)

# ----------------------------------------------------------------------------------------------- [V4]
print('== [V4] scan of V_inf/Delta_1 and of V_inf (float64 grid; mp re-evaluation at the minimiser)')
for n in NS:
    m = n - 1
    k = np.arange(0, m + 1)
    ck = 1 - k / n
    best = (np.inf, None, None)
    bestV = (np.inf, None, None)
    NTH = 16 * n if n <= 19 else 8 * n
    th = 2 * np.pi * np.arange(NTH + 1) / NTH
    cosk = np.cos(np.outer(k, th))                               # (m+1, NTH+1)
    for tv in np.concatenate([np.geomspace(1e-4, 1.0, 60) / max(1, m) * 5, np.geomspace(0.05, 3.0, 30)]):
        # normalised by cosh(m tau) to avoid overflow
        logc = np.logaddexp((m - k) * tv, -(m - k) * tv) - np.logaddexp(m * tv, -m * tv)
        coef = ck * np.exp(logc)
        coef[1:] *= 2
        Vn = coef @ cosk                                          # V_inf / cosh(m tau)
        D1 = 1 - 2 * ck[1] * np.exp(logc[1]) + (ck[2] * np.exp(logc[2]) if m >= 2 else 0.0)
        if n == 2:
            D1 = 1 - 1 / np.cosh(tv)
        j = int(np.argmin(Vn))
        if D1 > 1e-13 and Vn[j] / D1 < best[0]:
            best = (Vn[j] / D1, tv, th[j])
        if Vn[j] * np.cosh(min(m * tv, 700)) < bestV[0]:
            bestV = (Vn[j] * np.cosh(min(m * tv, 700)), tv, th[j])
    r, tv, thv = best
    rmp = Vinf(n, mp.mpf(tv), mp.mpf(thv)) / Delta1_paper(n, mp.mpf(tv))
    check(f'n={n:3d} V4 min V_inf/Delta_1 = {r:.6f} at tau={tv:.3g}, th/pi={thv / np.pi:.4f} (mp: {mp.nstr(rmp, 8)}); '
          f'min V_inf = {bestV[0]:.3e} at tau={bestV[1]:.3g}', r >= 1 - 1e-9 and bestV[0] > 0)


# ----------------------------------------------------------------------------------------------- [Q1], [Q2]
def P(rho, psi):
    return (1 - rho ** 2) / (1 - 2 * rho * mp.cos(psi) + rho ** 2)


def A_direct(m, k, rho, tau):
    """A_k = sum_j rho^{|k - 2 m j|}, summed until the terms are below 10^-70."""
    J = int(mp.ceil(170 / (2 * m * tau))) + 2
    return mp.fsum(rho ** abs(k - 2 * m * j) for j in range(-J, J + 1))


print('== [Q1] Poisson kernel, A_k and the finite Fourier inversion')
# A_k is as small as 1/sinh(m tau) while the inversion sum has terms of size (1+rho)/(1-rho): relative accuracy
# for the small A_k needs extra digits when m tau is large, so this block runs with 60 + 2n digits.
for n in NS:
    m = n - 1
    w = mp.mpf(0)
    with mp.workdps(60 + 2 * n):
        for tau_ in ['0.05', '0.3', '1.7'] if n <= 19 else ['0.05', '0.4']:
            tv = mp.mpf(tau_)
            rho = mp.exp(-tv)
            psi = rnd(0, 2 * mp.pi)
            Kmax = int(mp.ceil(170 / tv)) + 2
            series = mp.fsum(rho ** abs(kk) * mp.cos(kk * psi) for kk in range(-Kmax, Kmax + 1))
            w = max(w, abs(series - P(rho, psi)) / P(rho, psi))
            Pp = [P(rho, mp.pi * p / m) for p in range(2 * m)]
            ks = range(-m, m + 1) if n <= 19 else list(range(-m, m + 1, 9)) + [m, 0, 1, -1]
            for kk in ks:
                A = A_direct(m, kk, rho, tv)
                w = max(w, abs(mp.sinh(m * tv) * A - mp.cosh((m - abs(kk)) * tv)) / mp.cosh((m - abs(kk)) * tv))
                inv = mp.fsum(Pp[p] * mp.expjpi(mp.mpf(p * kk) / m) for p in range(2 * m)) / (2 * m)
                w = max(w, abs(inv - A) / A)
            # periodicity and evenness of A
            w = max(w, abs(A_direct(m, 3, rho, tv) - A_direct(m, 3 + 2 * m, rho, tv)), abs(A_direct(m, 1, rho, tv) - A_direct(m, -1, rho, tv)))
    check(f'n={n:3d} Q1 ({60 + 2 * n} digits)', w < mp.mpf(10) ** -45, f'max rel err {mp.nstr(w, 3)}')

print('== [Q2] eq:Vinfpoisson')
for n in NS:
    m = n - 1
    w = mp.mpf(0)
    allpos = True
    for _ in range(6 if n <= 19 else 3):
        tv, th = mp.exp(rnd(-4, 1)), rnd(-7, 7)
        rho = mp.exp(-tv)
        terms = [P(rho, mp.pi * p / m) * fejer(n, th + mp.pi * p / m) for p in range(2 * m)]
        if any(x < -mp.mpf(10) ** -40 for x in terms):
            allpos = False
        rhs = mp.sinh(m * tv) / (2 * m) * mp.fsum(terms)
        lhs = Vinf(n, tv, th)
        w = max(w, abs(lhs - rhs) / abs(lhs))
        # the closed form of P also reproduces tau < 0 (P_{1/rho} = -P_rho, sinh odd): record, not needed by the paper
        rhs_neg = mp.sinh(-m * tv) / (2 * m) * mp.fsum(P(1 / rho, mp.pi * p / m) * fejer(n, th + mp.pi * p / m) for p in range(2 * m))
        w = max(w, abs(lhs - rhs_neg) / abs(lhs))
    check(f'n={n:3d} Q2', w < mp.mpf(10) ** -40 and allpos, f'max rel err {mp.nstr(w, 3)}')

# ----------------------------------------------------------------------------------------------- [Q3]
print('== [Q3] consecutive translates of F_n by pi/m have no common zero')
for n in NS + [5, 6, 8, 9, 10, 12, 30, 606, 607]:
    m = n - 1
    # exact: theta = 2 pi l/n (n does not divide l) and theta + pi/m = 2 pi l'/n  <=>  n = 2 m (l' - l)  <=>  2m | n
    common_exact = (n % (2 * m) == 0)
    if common_exact:
        # n = 2: zeros are l odd; l' = l + n/(2m) = l + 1 is even, so theta + pi/m is in 2 pi Z: not a zero
        lprime_shift = n // (2 * m)
        still_zero = any(((l + lprime_shift) % n) != 0 for l in range(1, n))
    else:
        still_zero = False
    if n <= 100:
        mn = min(min(fejer(n, 2 * mp.pi * l / n + mp.pi / m), fejer(n, 2 * mp.pi * l / n - mp.pi / m)) for l in range(1, n))
        info = f'min_l F_n(2 pi l/n +- pi/m) = {mp.nstr(mn, 6)}'
        okn = mn > mp.mpf(10) ** -30
    else:
        info, okn = '(exact criterion only)', True
    check(f'n={n:3d} Q3 2m | n: {common_exact}; common zero of F_n(.) and F_n(. + pi/m): {still_zero}', (not still_zero) and okn, info)

# ----------------------------------------------------------------------------------------------- [Q4]
print('== [Q4] Toeplitz matrix, circulant on Z/2m, eigenvalues, positive definiteness')
for n in NS:
    m = n - 1
    for tau_ in (['0.02', '0.4', '2'] if n <= 19 else ['0.4']):
        tv = mp.mpf(tau_)
        rho = mp.exp(-tv)
        sh = mp.sinh(m * tv)
        Acirc = [A_direct(m, kk, rho, tv) for kk in range(2 * m)]                # A_k, k in Z/2m, summed directly
        # (a) principal submatrix
        wa = mp.mpf(0)
        for i in range(m + 1):
            for j in range(m + 1):
                wa = max(wa, abs(sh * Acirc[(i - j) % (2 * m)] - mp.cosh((m - abs(i - j)) * tv)) / mp.cosh(m * tv))
        # (b) eigenvectors of the circulant
        wb = mp.mpf(0)
        lam = [sh * P(rho, mp.pi * p / m) for p in range(2 * m)]
        plist = range(2 * m) if n <= 19 else [0, 1, 2, 50, 99, 100, 197]
        for p in plist:
            v = [mp.expjpi(mp.mpf(p * kk) / m) for kk in range(2 * m)]
            for i in (range(2 * m) if n <= 19 else [0, 1, 57, 99, 150, 197]):
                Cv = mp.fsum(sh * Acirc[(i - kk) % (2 * m)] * v[kk] for kk in range(2 * m))
                wb = max(wb, abs(Cv - lam[p] * v[i]) / lam[p])
        lam_min = min(lam)
        lam_min_claim = sh * mp.tanh(tv / 2)                                     # P_rho(pi) = (1-rho)/(1+rho)
        # (c) Cholesky in mp
        T = mp.matrix(m + 1, m + 1)
        for i in range(m + 1):
            for j in range(m + 1):
                T[i, j] = mp.cosh((m - abs(i - j)) * tv)
        with mp.workdps(60 + int(1.5 * n)):
            try:
                mp.cholesky(T)
                chol = True
            except Exception as e:
                chol = False
        # (d) float eigenvalues
        Tf = np.array([[float(mp.cosh((m - abs(i - j)) * tv)) for j in range(m + 1)] for i in range(m + 1)])
        ev_min = float(np.linalg.eigvalsh(Tf).min())
        cond_ok = ev_min >= float(lam_min_claim) * (1 - 1e-6) - 1e-9 * Tf.max()
        # (e) V_inf = (1/n) z^* T z
        th = rnd(0, 2 * mp.pi)
        z = [mp.expj(j * th) for j in range(m + 1)]
        quad = mp.fsum(mp.conj(z[i]) * T[i, j] * z[j] for i in range(m + 1) for j in range(m + 1)) / n
        we = abs(quad - Vinf(n, tv, th)) / abs(Vinf(n, tv, th))
        check(f'n={n:3d} tau={tau_:>4} Q4', wa < mp.mpf(10) ** -45 and wb < mp.mpf(10) ** -40 and chol and cond_ok
              and all(x > 0 for x in lam) and abs(lam_min - lam_min_claim) < mp.mpf(10) ** -40 * sh and we < mp.mpf(10) ** -40,
              f'submatrix err {mp.nstr(wa, 2)}, eigvec err {mp.nstr(wb, 2)}, Cholesky {chol}, '
              f'lambda_min(T) float {ev_min:.4e} >= sinh(m tau)tanh(tau/2) = {float(lam_min_claim):.4e}')

print()
print('RESULT:', 'ALL CHECKS PASSED' if not FAIL else f'{len(FAIL)} FAILED: {FAIL}')
