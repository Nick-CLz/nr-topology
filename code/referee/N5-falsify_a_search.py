"""N5-falsify_a_search.py -- part (a): search for negative values of the kernel V of TARGET T.

usage: python3 N5-falsify_a_search.py m [seed] [seconds]

For C1 = p1/q > C2 = p2/q the polynomials g_k are evaluated exactly (integers, three-term recurrence
in k, cross-checked against the closed coefficients in the self test), the differences
g_k(C1) - g_k(C2) are formed exactly, and then
   R(theta) := V/(cosh(m tau) - 1) = F_n(theta)/(cosh(m tau) - 1) + W(theta),
   W = 1 + 2 sum_k d_k cos(k theta),   d_k = c_k (cosh L_k - 1)/(cosh(m tau) - 1)  in [0, 1],
is evaluated in double precision on a grid of 16m+1 points in [0, pi] (V is even in theta; this is
32m points per period) together with the zeros 2 pi j/n of the Fejer kernel and the midpoints between
them, followed by a local minimisation in theta (three nested local grids of 33 points at the two lowest
local minima of the grid values).
The records are recomputed with 60 digits from exact rational coefficients, and a Nelder-Mead
minimisation in (C2, tau, theta) is started from them.

V/(cosh(m tau)-1) and V/cosh(m tau) have the same sign as V.  As tau -> 0, V -> F_n(theta), which
vanishes at the Fejer zeros, so min V and min V/cosh(m tau) tend to 0 for trivial reasons; the
informative quantity is R.

Classes:  I: C1 <= 2;  II: C2 < 2 < C1;  III: C2 >= 2 (control; proved in the paper).
Pair generators (mode): rand (C2 in [1e-5, 20]), inv_m (C ~ 1/m), inv_sqrt (C ~ 1/sqrt m), toep (around C = 0.745),
strad (C2 < 2 < C1), tiny (tau in [1e-9, 1e-3]), large (tau in [6, 40]), near2, above (control).
"""
import importlib
import math
import os
import random
import sys
import time
from fractions import Fraction

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
L = importlib.import_module("N5-falsify_lib")
import numpy as np
import mpmath as mp
from scipy.optimize import minimize

m = int(sys.argv[1]) if len(sys.argv) > 1 else 29
seed = int(sys.argv[2]) if len(sys.argv) > 2 else 1
budget = float(sys.argv[3]) if len(sys.argv) > 3 else 45.0
n = m + 1
rng = random.Random(1000 * m + seed)
t_start = time.time()
BITS = 44


def dyadic_pair(C1, C2):
    """integers p1 > p2 > 0 and q = 2^e with p_i/q close to C_i (about BITS significant bits of C2)"""
    e = BITS - int(math.floor(math.log2(C2)))
    if e < 0:
        e = 0
    q = 1 << e
    p2 = max(1, round(C2 * q))
    p1 = round(C1 * q)
    if p1 <= p2:
        p1 = p2 + 1
    return p1, p2, q


# ---- theta grid -------------------------------------------------------------------------------
N = 16 * m
uni = np.linspace(0.0, math.pi, N + 1)
zeros = np.array([2 * math.pi * j / n for j in range(1, n // 2 + 1)])
mids = np.array([2 * math.pi * (j + 0.5) / n for j in range(0, n // 2) if 2 * math.pi * (j + 0.5) / n <= math.pi])
grid = np.concatenate([uni, zeros, mids])
is_zero = np.concatenate([np.zeros(len(uni), bool), np.ones(len(zeros), bool), np.zeros(len(mids), bool)])
order = np.argsort(grid)
grid = grid[order]
is_zero = is_zero[order]
ks = np.arange(0, m + 1)
COS = np.cos(np.outer(grid, ks))
FEJ = L.fejer(n, grid)
FEJ[is_zero] = 0.0


def fejer_vec(theta):
    """accurate F_n (also near its zeros), numpy array"""
    theta = np.asarray(theta, dtype=float)
    j = np.round(theta * n / (2 * math.pi))
    delta = theta - 2 * math.pi * j / n
    s = np.sin(theta / 2)
    out = np.full(theta.shape, float(n))
    ok = np.abs(s) > 1e-9
    out[ok] = (np.sin(n * delta[ok] / 2) / s[ok]) ** 2 / n
    return out


def R_vec(d, inv, theta):
    theta = np.atleast_1d(np.asarray(theta, dtype=float))
    w = 2.0 * np.cos(np.outer(theta, ks)).dot(d)
    if inv == 0.0:
        return w
    return fejer_vec(theta) * inv + w


def grid_min(d, inv):
    """minimum of R over the grid and local refinement; returns (Rmin, theta)"""
    if math.isinf(inv):
        vals = np.where(is_zero, 2.0 * COS.dot(d), np.inf)
        i = int(np.argmin(vals))
        return float(vals[i]), float(grid[i])
    vals = FEJ * inv + 2.0 * COS.dot(d)
    left = np.empty(len(vals), bool)
    right = np.empty(len(vals), bool)
    left[0] = True
    left[1:] = vals[1:] <= vals[:-1]
    right[-1] = True
    right[:-1] = vals[:-1] <= vals[1:]
    idx = np.nonzero(left & right)[0]
    idx = idx[np.argsort(vals[idx])][:2]
    best = (float('inf'), 0.0)
    for i in idx:
        i = int(i)
        lo = float(grid[max(i - 1, 0)])
        hi = float(grid[min(i + 1, len(grid) - 1)])
        bv, bt = float(vals[i]), float(grid[i])
        for _lvl in range(3):
            loc = np.linspace(lo, hi, 33)
            lv = R_vec(d, inv, loc)
            j = int(np.argmin(lv))
            if lv[j] < bv:
                bv, bt = float(lv[j]), float(loc[j])
            lo = float(loc[max(j - 1, 0)])
            hi = float(loc[min(j + 1, 32)])
        if bv < best[0]:
            best = (bv, bt)
    return best


# ---- pair generators ---------------------------------------------------------------------------
def logu(a, b):
    return math.exp(rng.uniform(math.log(a), math.log(b)))


def gen(mode):
    if mode == 'rand':
        C2 = logu(1e-5, 20)
        C1 = C2 * math.exp(logu(1e-4, 6))
    elif mode == 'inv_m':
        C2 = logu(0.01, 40) / m
        C1 = C2 * math.exp(logu(1e-3, 3))
    elif mode == 'inv_sqrt':
        C2 = logu(0.05, 40) / math.sqrt(m)
        C1 = C2 * math.exp(logu(1e-3, 3))
    elif mode == 'toep':
        r = rng.random()
        if r < 0.4:
            C2 = rng.uniform(0.55, 0.95)
            C1 = C2 * math.exp(logu(1e-6, 0.3))
        elif r < 0.7:
            C2 = 0.745 * math.exp(-logu(1e-4, 1.5))
            C1 = 0.745 * math.exp(logu(1e-4, 1.5))
        else:
            C2 = 0.745
            C1 = C2 * math.exp(logu(1e-6, 1.0))
    elif mode == 'strad':
        r = rng.random()
        if r < 0.35:
            C2 = 2 * math.exp(-logu(1e-6, 0.1))
            C1 = 2 * math.exp(logu(1e-6, 0.1))
        elif r < 0.7:
            C2 = rng.uniform(0.01, 2.0)
            C1 = 2 + logu(1e-3, 20)
        else:
            C2 = logu(1e-3, 2.0)
            C1 = 2 * math.exp(logu(1e-3, 3))
    elif mode == 'tiny':
        C2 = logu(1e-3, 20) if rng.random() < 0.7 else rng.uniform(0.05, 4)
        C1 = C2 * math.exp(logu(1e-9, 1e-3))
    elif mode == 'large':
        C2 = logu(1e-4, 5)
        C1 = C2 * math.exp(rng.uniform(6, 40))
    elif mode == 'near2':
        C2 = rng.uniform(1.8, 2.2)
        C1 = C2 * math.exp(logu(1e-5, 0.2))
    elif mode == 'above':
        C2 = 2 + logu(1e-4, 10) if rng.random() < 0.8 else 2.0
        C1 = C2 * math.exp(logu(1e-4, 4))
    else:
        raise ValueError(mode)
    return dyadic_pair(C1, C2)


def klass(p1, p2, q):
    if p1 <= 2 * q:
        return 'I'
    if p2 < 2 * q:
        return 'II'
    return 'III'


MODES = ['rand', 'inv_m', 'inv_sqrt', 'toep', 'strad', 'tiny', 'large', 'near2', 'above']
KEYS = MODES + ['class I', 'class II', 'class III']
stats = {key: dict(count=0, minR=float('inf'), argR=None, minV0=float('inf'), argV0=None,
                   minlogV=float('inf'), argV=None) for key in KEYS}
negatives = []

it = 0
search_budget = budget * 0.7
while time.time() - t_start < search_budget:
    md = MODES[it % len(MODES)]
    it += 1
    p1, p2, q = gen(md)
    d, inv, logA0 = L.coeffs_fast(m, p1, p2, q)
    Rmin, th = grid_min(d, inv)
    # V/cosh(m tau) = R (A0-1)/A0 ;  log V = log R + log(A0-1)
    if inv > 0 and not math.isinf(inv):
        h0 = 1.0 / inv
        V0 = Rmin * h0 / (1.0 + h0)
        logV = (math.log(Rmin) + math.log(h0)) if Rmin > 0 else float('-inf')
    elif inv == 0.0:
        V0 = Rmin
        logV = (math.log(Rmin) + logA0) if Rmin > 0 else float('-inf')
    else:
        V0 = 0.0
        logV = float('-inf')
    for key in (md, 'class ' + klass(p1, p2, q)):
        st = stats[key]
        st['count'] += 1
        if Rmin < st['minR']:
            st['minR'] = Rmin
            st['argR'] = (p1, p2, q, th)
        if V0 < st['minV0']:
            st['minV0'] = V0
            st['argV0'] = (p1, p2, q, th)
        if logV < st['minlogV']:
            st['minlogV'] = logV
            st['argV'] = (p1, p2, q, th)
    if Rmin <= 0:
        negatives.append((md, p1, p2, q, th, Rmin))

total = sum(stats[md]['count'] for md in MODES)
print("m = %d, n = %d, seed %d: %d pairs in %.1f s; theta grid %d points on [0,pi] + %d Fejer zeros + %d midpoints"
      % (m, n, seed, total, time.time() - t_start, N + 1, len(zeros), len(mids)))


def show(arg):
    p1, p2, q, th = arg
    return "C1=%.12g C2=%.12g tau=%.4g theta=%.8f" % (p1 / q, p2 / q, math.log(p1 / p2), th)


def exact_vals(arg, dps=60):
    p1, p2, q, th = arg
    A, rho = L.V_coeffs(m, Fraction(p1, q), Fraction(p2, q))
    return L.V_mp(m, A, th, dps=dps)


print("records per generator / class (double precision), then recomputed with 60 digits from exact rational coefficients")
maxdev = 0.0
for key in KEYS:
    st = stats[key]
    if st['count'] == 0:
        continue
    v, v0, vr = exact_vals(st['argR'])
    maxdev = max(maxdev, abs(float(vr) - st['minR']) / abs(st['minR']))
    print("%-9s %7d pairs" % (key, st['count']))
    print("    min V/(cosh(m tau)-1) = %.10g  [mp %s]  at %s" % (st['minR'], mp.nstr(vr, 12), show(st['argR'])))
    v, v0, vr = exact_vals(st['argV0'])
    print("    min V/cosh(m tau)     = %.6g  [mp %s]  at %s" % (st['minV0'], mp.nstr(v0, 8), show(st['argV0'])))
    v, v0, vr = exact_vals(st['argV'])
    print("    min V                 = %.6g  [mp %s]  at %s" % (math.exp(st['minlogV']) if st['minlogV'] < 700 else float('inf'),
                                                                mp.nstr(v, 8), show(st['argV'])))
print("largest relative deviation double/mp of the R-records: %.2e" % maxdev)

# ---- Nelder-Mead in (log C2, log tau, theta) ----------------------------------------------------
print("Nelder-Mead in (log C2, log tau, theta), objective V/(cosh(m tau)-1):")


def obj_factory(c2max):
    def obj(x):
        lc2, lt, th = x
        if lt > math.log(60) or lt < math.log(1e-9) or lc2 < math.log(1e-6) or lc2 > math.log(c2max):
            return 1e9
        C2 = math.exp(lc2)
        C1 = C2 * math.exp(math.exp(lt))
        p1, p2, q = dyadic_pair(C1, C2)
        d, inv, logA0 = L.coeffs_fast(m, p1, p2, q)
        if math.isinf(inv):
            return 1e9
        return float(R_vec(d, inv, [abs(th)])[0])
    return obj


starts = []
for key, c2max in (('class I', 1.9999999), ('class II', 1.9999999), ('class III', 1e4)):
    st = stats[key]
    if st['count']:
        starts.append((key, c2max, st['minR'], st['argR']))
for key, c2max, val, arg in starts:
    if time.time() - t_start > budget:
        print("  (time budget used up; remaining starts skipped)")
        break
    p1, p2, q, th = arg
    x0 = [math.log(p2 / q), math.log(max(math.log(p1 / p2), 1e-9)), th]
    res = minimize(obj_factory(c2max), x0, method='Nelder-Mead',
                   options={'xatol': 1e-8, 'fatol': 1e-13, 'maxfev': 600})
    lc2, lt, th2 = res.x
    p1n, p2n, qn = dyadic_pair(math.exp(lc2 + math.exp(lt)), math.exp(lc2))
    v, v0, vr = exact_vals((p1n, p2n, qn, abs(th2)))
    print("  from the record of %-9s (C2 <= %g): %.8g -> %.8g at %s ; mp: V/(cosh-1) = %s  %s"
          % (key, c2max, val, res.fun, show((p1n, p2n, qn, abs(th2))), mp.nstr(vr, 12),
             "NEGATIVE" if v <= 0 else "positive"))

print("pairs with a nonpositive double precision value: %d" % len(negatives))
for md, p1, p2, q, th, Rm in negatives[:20]:
    v, v0, vr = exact_vals((p1, p2, q, th), dps=60)
    v_2, v0_2, vr_2 = exact_vals((p1, p2, q, th), dps=120)
    print("  CANDIDATE %s C1=%d/%d C2=%d/%d theta=%.17g double R=%.6g ; 60 digits: V=%s ; 120 digits: V=%s"
          % (md, p1, q, p2, q, th, Rm, mp.nstr(v, 20), mp.nstr(v_2, 20)))
print("total time %.1f s" % (time.time() - t_start))
