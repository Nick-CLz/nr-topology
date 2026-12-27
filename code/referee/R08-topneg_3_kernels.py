#!/usr/bin/env python3
"""
Referee R08-topneg, script 3 (NUMERICAL; identities with mpmath at 50 digits, grids in double precision).

The two kernel computations in the proof of Lemma lem:square2, and the kernel of the old edge s = 0.

 (a) beta = 1, 0 < s < 1.  With f_k(r) = r^k sum_l gamma_{k,l} c^l r^{2l}, w(r) = r^m, the kernel (eq:V) of
     Proposition prop:criterion is compared with calV(C_1,C_2,theta) of (eq:calV), where C(r) = 1/(sqrt(c) r)
     and g_k(C) is computed independently as the coefficient of w^k in (C + w + 1/w)^m.
     Also f_k(r)/w(r) = c^{(m-k)/2} g_k(C(r)), and for H = -1: f_k(r)/r^m = g_k(r) (extremal case, C(r) = r).
     Sanity (Theorem thm:kernelneg is taken as given): min of calV on a grid, n = 3..12 and n = 16, 24, 29, 30, 31, 40.
 (b) s = 1.  With f_k(r) = r^m (m-k even), r^{m-1}(beta+(1-beta) r^2) (m-k odd), w = r^m:
     the kernel (eq:V) against the closed form of the paper; the number of k with m-k odd; tau <= ell;
     cosh(m ell)-1 >= m^2 (cosh ell - 1); V >= cosh(m ell)-1-m(cosh ell-1) >= (m^2-m)(cosh ell-1) > 0.
 (c) s = 0 (limit systems of Section 8, used through Proposition prop:square): the kernel
     cosh(m ell) + 2 sum c_k cosh((m-k) tau) cos(k theta) with tau <= ell is positive on a grid.

No file is read or written.  Run time: about 7 s.
"""
import os
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'):
    os.environ.setdefault(_v, '1')          # one core only
import random
from math import factorial
import mpmath as mp
import numpy as np

random.seed(8)
mp.mp.dps = 50

def gamma(m, k, l):
    return factorial(m) // (factorial(l) * factorial(l + k) * factorial(m - 2 * l - k))

def g_by_expansion(C, m):
    """coefficients of w^k, k = 0..m, in (C + w + 1/w)^m, by repeated multiplication (no gamma formula)"""
    poly = {0: mp.mpf(1)}
    for _ in range(m):
        new = {}
        for e, cf in poly.items():
            for de, f in ((0, C), (1, 1), (-1, 1)):
                new[e + de] = new.get(e + de, 0) + cf * f
        poly = new
    return [poly[k] for k in range(m + 1)]

def ck(n, k):
    return mp.mpf(n - k) / n

def V_general(fr, fs, wr, ws, n, theta):
    """(eq:V): fr[k] = f_k(r), fs[k] = f_k(s), k = 1..m"""
    m = n - 1
    val = (wr / ws + ws / wr) / 2
    for k in range(1, m + 1):
        Lk = mp.log((fr[k] / wr) / (fs[k] / ws))
        val += 2 * ck(n, k) * mp.cosh(Lk) * mp.cos(k * theta)
    return val

def logu(lo, hi):
    return mp.mpf(10) ** mp.mpf(random.uniform(lo, hi))

all_ok = True
# ------------------------------------------------------------------ (a)
worst = mp.mpf(0); worst_f = mp.mpf(0); worst_h = mp.mpf(0); cnt = 0
for n in list(range(3, 13)) + [20, 31]:
    m = n - 1
    for _ in range(12):
        c = logu(-3, 3); r = logu(-2, 2); rp = logu(-2, 2); theta = mp.mpf(random.uniform(0, 6.3))
        f = lambda rr: [None] + [rr ** k * sum(gamma(m, k, l) * c ** l * rr ** (2 * l) for l in range((m - k) // 2 + 1))
                                 for k in range(1, m + 1)]
        fr, fs = f(r), f(rp)
        V = V_general(fr, fs, r ** m, rp ** m, n, theta)
        Cr, Cs = 1 / (mp.sqrt(c) * r), 1 / (mp.sqrt(c) * rp)
        C1, C2 = max(Cr, Cs), min(Cr, Cs)
        g1, g2 = g_by_expansion(C1, m), g_by_expansion(C2, m)
        tau = mp.log(C1 / C2)
        calV = mp.cosh(m * tau) + 2 * sum(ck(n, k) * mp.cosh(mp.log(g1[k] / g2[k])) * mp.cos(k * theta) for k in range(1, m + 1))
        worst = max(worst, abs(V - calV) / (abs(V) + mp.cosh(m * tau)))
        gr = g_by_expansion(Cr, m)
        for k in range(1, m + 1):
            worst_f = max(worst_f, abs(fr[k] / r ** m / (c ** (mp.mpf(m - k) / 2) * gr[k]) - 1))
        # H = -1: f_k(r) = sum_l gamma r^{2l+k} (r^2)^{m-2l-k};  f_k(r)/r^m = g_k(r)
        gH = g_by_expansion(r, m)
        for k in range(1, m + 1):
            fH = sum(gamma(m, k, l) * r ** (2 * l + k) * (r * r) ** (m - 2 * l - k) for l in range((m - k) // 2 + 1))
            worst_h = max(worst_h, abs(fH / r ** m / gH[k] - 1))
        cnt += 1
print(f"(a) beta=1: V(r,r',theta) = calV(C_1,C_2,theta), C = 1/(sqrt(c) r): {cnt} random cases, n = 3..31, "
      f"max rel. error {mp.nstr(worst, 3)}")
print(f"    f_k(r)/r^m = c^((m-k)/2) g_k(C(r)): max rel. error {mp.nstr(worst_f, 3)};  "
      f"H=-1: f_k(r)/r^m = g_k(r): max rel. error {mp.nstr(worst_h, 3)}")
all_ok = all_ok and worst < mp.mpf(10) ** -40 and worst_f < mp.mpf(10) ** -40 and worst_h < mp.mpf(10) ** -40

# sanity: positivity of calV on a grid (double precision, log-space evaluation)
def loggk_table(n, logC):
    """log g_k(C) for k = 0..m and an array of log C, stable for small and large C"""
    m = n - 1
    out = np.empty((m + 1, len(logC)))
    for k in range(m + 1):
        terms = np.array([np.log(float(gamma(m, k, l))) + (m - 2 * l - k) * logC for l in range((m - k) // 2 + 1)])
        mx = terms.max(axis=0)
        out[k] = mx + np.log(np.exp(terms - mx).sum(axis=0))
    return out

theta_grid = np.linspace(0, np.pi, 721)
minV = {}
for n in range(3, 13):
    m = n - 1
    logC = np.linspace(np.log(1e-3), np.log(1e3), 241)
    lg = loggk_table(n, logC)
    cosk = np.cos(np.outer(np.arange(1, m + 1), theta_grid))            # (m, T)
    cks = (n - np.arange(1, m + 1)) / n
    Fn = 1 + 2 * (cks[:, None] * cosk).sum(axis=0)
    best = np.inf; best_margin = np.inf
    for i in range(len(logC)):
        for j in range(i):
            tau = logC[i] - logC[j]
            L = lg[1:, i] - lg[1:, j]
            if m * tau > 600:
                continue
            Vv = np.cosh(m * tau) + 2 * ((cks * np.cosh(L))[:, None] * cosk).sum(axis=0)
            best = min(best, Vv.min())
            best_margin = min(best_margin, ((Vv - Fn) / (np.cosh(m * tau) - 1)).min())
    minV[n] = (best, best_margin)
    all_ok = all_ok and best > 0
print("    sanity, grid 241 values of C in [1e-3,1e3] x 721 theta:  n: min calV,  min (calV-F_n)/(cosh(m tau)-1)")
print("    " + "; ".join(f"{n}: {minV[n][0]:.3g}, {minV[n][1]:.3g}" for n in minV))
# the same sanity check for some larger n (coarser grid in C, finer in theta, plus pairs with small tau)
theta_fine = np.linspace(0, np.pi, 1441)
minV2 = {}
for n in (16, 24, 29, 30, 31, 40):
    m = n - 1
    base = np.linspace(np.log(1e-2), np.log(1e2), 121)
    cosk = np.cos(np.outer(np.arange(1, m + 1), theta_fine))
    cks = (n - np.arange(1, m + 1)) / n
    Fn = 1 + 2 * (cks @ cosk)
    pairs = [(base[i], base[j]) for i in range(len(base)) for j in range(i)]
    pairs += [(b + dt, b) for b in base for dt in (1e-3, 1e-2, 3e-2)]
    hi = np.array([p[0] for p in pairs]); lo = np.array([p[1] for p in pairs])
    lg_hi = loggk_table(n, hi); lg_lo = loggk_table(n, lo)
    best = np.inf; best_margin = np.inf
    for q in range(len(pairs)):
        tau = hi[q] - lo[q]
        L = lg_hi[1:, q] - lg_lo[1:, q]
        Vv = np.cosh(m * tau) + 2 * ((cks * np.cosh(L)) @ cosk)
        best = min(best, Vv.min())
        best_margin = min(best_margin, ((Vv - Fn) / (np.cosh(m * tau) - 1)).min())
    minV2[n] = (best, best_margin)
    all_ok = all_ok and best > 0
print("    larger n, 121 values of C in [1e-2,1e2] and pairs with tau = 1e-3, 1e-2, 3e-2, 1441 theta:")
print("    " + "; ".join(f"{n}: {minV2[n][0]:.3g}, {minV2[n][1]:.3g}" for n in minV2))

# ------------------------------------------------------------------ (b)
worst = mp.mpf(0); cnt = 0; ok_b = True; min_ratio = mp.inf
for n in list(range(3, 13)) + [20, 31]:
    m = n - 1
    odd = [k for k in range(1, m + 1) if (m - k) % 2 == 1]
    ok_b = ok_b and len(odd) == m // 2 and 2 * len(odd) <= m
    for beta in [mp.mpf(0), mp.mpf('0.3'), mp.mpf('0.5'), mp.mpf('0.97'), mp.mpf(1)] + [mp.mpf(random.random()) for _ in range(3)]:
        for _ in range(6):
            r = logu(-2, 2); rp = r * logu(-1.5, 1.5); theta = mp.mpf(random.uniform(0, 6.3))
            f = lambda rr: [None] + [(rr ** m if (m - k) % 2 == 0 else rr ** (m - 1) * (beta + (1 - beta) * rr * rr))
                                     for k in range(1, m + 1)]
            V = V_general(f(r), f(rp), r ** m, rp ** m, n, theta)
            eta = lambda rr: mp.log(beta / rr + (1 - beta) * rr)
            tau = abs(eta(r) - eta(rp)); ell = abs(mp.log(r / rp))
            Fn = 1 + 2 * sum(ck(n, k) * mp.cos(k * theta) for k in range(1, m + 1))
            closed = mp.cosh(m * ell) - 1 + Fn + 2 * (mp.cosh(tau) - 1) * sum(ck(n, k) * mp.cos(k * theta) for k in odd)
            worst = max(worst, abs(V - closed) / (abs(V) + mp.cosh(m * ell)))
            ok_b = ok_b and tau <= ell * (1 + mp.mpf(10) ** -40)
            lb1 = mp.cosh(m * ell) - 1 - m * (mp.cosh(ell) - 1)
            lb2 = (m * m - m) * (mp.cosh(ell) - 1)
            ok_b = ok_b and V >= lb1 * (1 - mp.mpf(10) ** -40) and lb1 >= lb2 * (1 - mp.mpf(10) ** -40) and lb2 > 0
            ok_b = ok_b and mp.cosh(m * ell) - 1 >= m * m * (mp.cosh(ell) - 1) * (1 - mp.mpf(10) ** -40)
            min_ratio = min(min_ratio, V / lb2)
            cnt += 1
print(f"(b) s=1: closed form of V: {cnt} random cases, n = 3..31, max rel. error {mp.nstr(worst, 3)};  "
      f"#(m-k odd) = floor(m/2), tau <= ell, V >= cosh(m ell)-1-m(cosh ell-1) >= (m^2-m)(cosh ell-1) > 0: "
      f"{'PASS' if ok_b else 'FAIL'};  min V/((m^2-m)(cosh ell-1)) = {mp.nstr(min_ratio, 5)}")
all_ok = all_ok and ok_b and worst < mp.mpf(10) ** -40

# grid minimisation over theta of the s = 1 kernel divided by the lower bound (double precision)
worst_ratio = np.inf
for n in range(3, 13):
    m = n - 1
    cks = (n - np.arange(1, m + 1)) / n
    cosk = np.cos(np.outer(np.arange(1, m + 1), theta_grid))
    Fn = 1 + 2 * (cks[:, None] * cosk).sum(axis=0)
    oddmask = ((m - np.arange(1, m + 1)) % 2 == 1)
    Sodd = ((cks * oddmask)[:, None] * cosk).sum(axis=0)
    for beta in np.linspace(0, 1, 11):
        for lr in np.linspace(-3, 3, 25):
            for lrp in np.linspace(-3, 3, 25):
                if lr == lrp:
                    continue
                r, rp = np.exp(lr), np.exp(lrp)
                ell = abs(lr - lrp)
                tau = abs(np.log(beta / r + (1 - beta) * r) - np.log(beta / rp + (1 - beta) * rp))
                Vv = np.cosh(m * ell) - 1 + Fn + 2 * (np.cosh(tau) - 1) * Sodd
                worst_ratio = min(worst_ratio, Vv.min() / ((m * m - m) * (np.cosh(ell) - 1)))
print(f"    grid (n = 3..12, 11 beta, 25x25 radii, 721 theta): min V / ((m^2-m)(cosh ell - 1)) = {worst_ratio:.4f}  (must be >= 1)")
all_ok = all_ok and worst_ratio >= 1 - 1e-9

# ------------------------------------------------------------------ (c)
minc = np.inf
for n in range(2, 13):
    m = n - 1
    cks = (n - np.arange(1, m + 1)) / n
    cosk = np.cos(np.outer(np.arange(1, m + 1), theta_grid))
    for ell in np.concatenate([np.linspace(0.01, 1, 34), np.linspace(1.1, 6, 25)]):
        for frac in np.linspace(0, 1, 21):
            tau = frac * ell
            Vv = np.cosh(m * ell) + 2 * ((cks * np.cosh((m - np.arange(1, m + 1)) * tau))[:, None] * cosk).sum(axis=0)
            minc = min(minc, Vv.min() / (np.cosh(m * ell) - 1))
print(f"(c) s=0 (Proposition prop:square): grid n = 2..12, 59 ell, 21 tau/ell, 721 theta: "
      f"min V/(cosh(m ell)-1) = {minc:.3g}  (must be > 0)")
all_ok = all_ok and minc > 0
print("ALL PASS" if all_ok else "SOME CHECK FAILED")
