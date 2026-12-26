"""N5-falsify_d_fourier.py -- part (d): the cosine transform statement of step 5 for the actual functions omega.

usage: python3 N5-falsify_d_fourier.py m [seed] [seconds]

  omega(x) = (1 - a x) prod_{j=1}^J A_j(x),  a = m/(m+1),
  A_j(x) = b_e(zeta_j; m^2 x^2)  (zeta_j < 2, even solution, power series)   or   A_j(x) = 1 - x^2,
  omega^(xi) = int_0^1 omega(x) cos(xi x) dx,
  sigma_j = -t A_j'/(2 x A_j) = -(m^2-nu) d/dnu log b_e(zeta_j; nu) at nu = m^2 x^2  (= 1 for 1 - x^2),
  lambda = 2 sum_j sigma_j(0),      G = -omega' - lambda x omega = omega [ a/(1-ax) + 2 x sigma/t - lambda x ].
Claims tested on 0 <= xi <= 400 (step 0.05):
  (1) omega^(xi) > 0;
  (2) exp(xi^2/(2 lambda)) omega^(xi) nondecreasing, i.e.  I(xi) := xi omega^(xi) + lambda (omega^)'(xi) >= 0
      (reported: rho = I/(xi omega^) = 1 + lambda (omega^)'/(xi omega^), must be >= 0), and directly the
      increments of log omega^(xi) + xi^2/(2 lambda) on the grid;
  (3) omega^(xi) >= omega^(0) exp(-xi^2/(2 lambda));
  (4) the hypothesis of the integrating factor lemma: G nonincreasing on [0,1] and G >= 0 (at the nodes).
Quadrature: composite Gauss-Legendre, 8 panels x 40 nodes on [0,1] (checked against 5 x 64 nodes).
b_e and its nu-derivative: differentiated power series in 384-bit fixed point arithmetic.
A pool of values zeta < 2 is prepared; tuples (J = 2, 3, 4, 6, 8; nB = number of factors 1 - x^2) are drawn
from it: random, all equal, clustered, extreme.  Odd J and J = 8 are for information (the chain needs even J >= 2).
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

m = int(sys.argv[1]) if len(sys.argv) > 1 else 29
seed = int(sys.argv[2]) if len(sys.argv) > 2 else 1
budget = float(sys.argv[3]) if len(sys.argv) > 3 else 55.0
n = m + 1
a = m / n
rng = random.Random(11000 * m + seed)
t_start = time.time()
PREC = 384


def composite_gl(panels, order):
    x, w = np.polynomial.legendre.leggauss(order)
    xs = []
    ws = []
    for p in range(panels):
        lo = p / panels
        hi = (p + 1) / panels
        xs.append(lo + (x + 1) * (hi - lo) / 2)
        ws.append(w * (hi - lo) / 2)
    return np.concatenate(xs), np.concatenate(ws)


X, W = composite_gl(8, 40)
T1 = 1.0 - X * X


def rat(x, bits=40):
    e = bits - int(math.floor(math.log2(x)))
    if e < 0:
        e = 0
    return Fraction(max(1, round(x * (1 << e))), 1 << e)


def profile(C, xs):
    """A(x)/A(0), sigma(x) at the nodes xs, and sigma(0), for a Fraction C < 2"""
    z = C * C / 4
    b0, s0 = L.be_sigma_float(m, 0, z, prec=PREC)
    A = np.empty(len(xs))
    S = np.empty(len(xs))
    mm = Fraction(m * m)
    for i, x in enumerate(xs):
        xf = Fraction(float(x))
        nu = mm * xf * xf
        b, s = L.be_sigma_float(m, nu, z, prec=PREC)
        A[i] = b / b0
        S[i] = s
    return A, S, s0


# ---- pool --------------------------------------------------------------------------------------
# (the list is processed in this order until 45% of the time budget is used)
fixed = [1e-3, 0.05, 0.745, 1.3, 1.9, 1.99999, 3.5 / m, 7.0 / m, 15.0 / m, 2.0 / math.sqrt(m)]
extra = [0.2, 1.0, 1.6, 1.99, 0.4, 1.0 / m, 25.0 / m, 5.0 / math.sqrt(m), 1e-4, 0.01, 0.1, 0.6, 1.8, 1.999, 1.999999,
         2.0 / m, 5.0 / m, 10.0 / m, 0.5 / m, 1.0 / math.sqrt(m)]
rand = [rng.uniform(0.02, 1.98) for _ in range(50)]
poolC = [rat(c) for c in fixed + extra + rand if c < 2]
pool = []
for C in poolC:
    if time.time() - t_start > budget * 0.45 and len(pool) >= 12:
        print("  (pool truncated to %d values by the time budget)" % len(pool))
        break
    pool.append((C,) + profile(C, X))
poolC = poolC[:len(pool)]
NP = len(pool)
PA = np.array([p[1] for p in pool] + [T1])            # last row: the polynomial factor 1 - x^2
PS = np.array([p[2] for p in pool] + [np.ones(len(X))])
PS0 = np.array([p[3] for p in pool] + [1.0])
POLY = NP
print("m = %d: pool of %d values of zeta below 2 (%.1f s); sigma(0) ranges over [%.4f, %.4f]; sigma(x) over [%.4f, %.4f]"
      % (m, NP, time.time() - t_start, PS0[:NP].min(), PS0[:NP].max(), PS[:NP].min(), PS[:NP].max()))
# sanity: (N1) 1/2 < sigma < 1 and sigma nondecreasing in x on the pool (step 7 (i), (iii))
theta_m = (8 * m + 4) / (3 * m * m)
lowb = np.maximum(0.5, theta_m / (theta_m + T1))
print("  pool sanity: min(sigma - 1/2) = %.3e, min(1 - sigma) = %.3e, min over pool of (sigma - max(1/2, theta_m/(theta_m+t))) = %.3e,"
      % ((PS[:NP] - 0.5).min(), (1 - PS[:NP]).min(), (PS[:NP] - lowb).min()))
order = np.argsort(X)
dS = np.diff(PS[:NP][:, order], axis=1)
print("               sigma nondecreasing in x: min increment %.3e ; sigma(x) >= sigma(0): %s"
      % (dS.min(), bool(np.all(PS[:NP] >= PS0[:NP, None] - 1e-12))))

# ---- transform matrices --------------------------------------------------------------------------
XI = np.arange(0, 400.0001, 0.05)
CM = np.cos(np.outer(XI, X)) * W                 # omega^(xi) = CM @ omega
SM = -np.sin(np.outer(XI, X)) * (W * X)          # (omega^)'(xi) = SM @ omega
Xs = X[order]


def make(kind, J):
    if kind == 'random':
        nB = rng.randrange(0, J)
        t = [POLY] * nB + [rng.randrange(NP) for _ in range(J - nB)]
    elif kind == 'allbelow':
        t = [rng.randrange(NP) for _ in range(J)]
    elif kind == 'equal':
        t = [rng.randrange(NP)] * J
    elif kind == 'onebelow':
        t = [POLY] * (J - 1) + [rng.randrange(NP)]
    elif kind == 'cluster':
        i0 = rng.randrange(NP)
        near = sorted(range(NP), key=lambda i: abs(float(poolC[i]) - float(poolC[i0])))[:3]
        t = [rng.choice(near) for _ in range(J)]
    elif kind == 'extreme':
        ext = [0, 1, 5, 6]          # 1e-3, 0.05, 1.99999, 3.5/m
        ext = [e for e in ext if e < NP]
        nB = rng.randrange(0, J)
        t = [POLY] * nB + [rng.choice(ext) for _ in range(J - nB)]
    elif kind == 'poly':
        t = [POLY] * J
    return t


KINDS = ['random', 'allbelow', 'equal', 'onebelow', 'cluster', 'extreme', 'poly']
PER = {'random': 400, 'allbelow': 400, 'equal': NP, 'onebelow': 150, 'cluster': 150, 'extreme': 150, 'poly': 1}
res = {}
viol = []
ntot = 0
JS = (2, 4, 6, 3, 8)
STATS = ('min_ratio0', 'min_tail', 'min_rho', 'min_lb', 'min_inc', 'maxdG', 'minG')
for J in JS:
    tuples = []
    kinds = []
    for kind in KINDS:
        if kind == 'equal':
            for i in range(NP):
                tuples.append([i] * J)
                kinds.append(kind)
        else:
            for _ in range(PER[kind]):
                tuples.append(make(kind, J))
                kinds.append(kind)
    tuples = np.array(tuples)
    ispoly = np.all(tuples == POLY, axis=1)
    ntot += int(np.sum(~ispoly))
    lamv = 2.0 * PS0[tuples].sum(axis=1)                                  # lambda
    OM = (1.0 - a * X)[None, :] * np.prod(PA[tuples], axis=1)             # omega at the nodes (A_j(0) = 1)
    SG = PS[tuples].sum(axis=1)                                           # sigma(x) at the nodes
    for grp in ('be', 'poly'):
        res[(J, grp)] = dict(min_ratio0=np.inf, min_tail=np.inf, min_rho=np.inf, min_lb=np.inf, min_inc=np.inf,
                             maxdG=-np.inf, minG=np.inf, arg_rho=None, arg_tail=None, minlam=np.inf, maxlam=-np.inf, count=0)
    for c0 in range(0, len(tuples), 200):
        sl = slice(c0, c0 + 200)
        om = OM[sl]
        lam = lamv[sl]
        F = om.dot(CM.T)                     # (tuples, xi): omega^(xi)
        Fp = om.dot(SM.T)                    # derivative in xi
        f0 = F[:, :1]
        ratio0 = (F / f0).min(axis=1)
        tail = (F[:, XI >= 10] * XI[XI >= 10] ** 2 / a).min(axis=1)
        with np.errstate(divide='ignore', invalid='ignore'):
            rho = 1.0 + lam[:, None] * Fp[:, 1:] / (XI[None, 1:] * F[:, 1:])
            logR = np.log(F) + XI[None, :] ** 2 / (2 * lam[:, None])
        inc = np.diff(logR, axis=1)
        # normalised increments of log R between grid points: divided by the increment of xi^2/(2 lambda); must be >= 0
        incn = inc / ((XI[None, 1:] ** 2 - XI[None, :-1] ** 2) / (2 * lam[:, None]))
        lb = logR - logR[:, :1]              # log(omega^(xi)/omega^(0)) + xi^2/(2 lambda) >= 0
        # G at the sorted nodes
        Gn = om * (a / (1 - a * X)[None, :] + 2 * X[None, :] * SG[sl] / T1[None, :] - lam[:, None] * X[None, :])
        Gs = Gn[:, order]
        dG = np.diff(Gs, axis=1).max(axis=1) / a
        arrs = dict(min_ratio0=ratio0, min_tail=tail, min_rho=rho.min(axis=1), min_lb=lb.min(axis=1),
                    min_inc=incn.min(axis=1), maxdG=dG, minG=Gs.min(axis=1) / a)
        for i in range(F.shape[0]):
            r = res[(J, 'poly' if ispoly[c0 + i] else 'be')]
            r['count'] += 1
            r['minlam'] = min(r['minlam'], float(lam[i]))
            r['maxlam'] = max(r['maxlam'], float(lam[i]))
            for q in STATS:
                v = float(arrs[q][i])
                if q == 'maxdG':
                    if v > r[q]:
                        r[q] = v
                elif v < r[q]:
                    r[q] = v
                    if q == 'min_rho':
                        r['arg_rho'] = (tuples[c0 + i].copy(), float(XI[1:][int(np.argmin(rho[i]))]), kinds[c0 + i])
                    if q == 'min_tail':
                        r['arg_tail'] = (tuples[c0 + i].copy(), kinds[c0 + i])
        bad = np.nonzero((F.min(axis=1) <= 0) | (rho.min(axis=1) < 0) | (lb.min(axis=1) < -1e-9) | (dG > 1e-12))[0]
        for i in bad:
            viol.append((J, tuples[c0 + i].copy(), kinds[c0 + i], float(F[i].min()), float(rho[i].min()), float(dG[i])))


def tname(t):
    return "(" + ", ".join("1-x^2" if i == POLY else "%.7g" % float(poolC[i]) for i in t) + ")"


print("%d tuples with at least one factor b_e (and the polynomial control (1-ax)(1-x^2)^J for each J); xi = 0, 0.05, .., 400" % ntot)
print("columns: J | group | tuples | lambda range | min omega^/omega^(0) | min xi^2 omega^/a (xi >= 10) | min rho | min normalised increment of log R |"
      " min [log(omega^/omega^(0)) + xi^2/(2 lambda)] | max increment of G/G(0) between nodes | min G/G(0)")
for J in JS:
    for grp in ('be', 'poly'):
        r = res[(J, grp)]
        print("  %d | %-4s | %5d | [%.3f, %.3f] | %.4e | %.4f | %.4f | %.4f | %.3e | %.3e | %.3e"
              % (J, grp, r['count'], r['minlam'], r['maxlam'], r['min_ratio0'], r['min_tail'], r['min_rho'], r['min_inc'], r['min_lb'], r['maxdG'], r['minG']))
for J in JS:
    r = res[(J, 'be')]
    print("  J=%d: smallest rho at zeta = %s (%s), xi = %.2f;  smallest xi^2 omega^/a at zeta = %s (%s)"
          % (J, tname(r['arg_rho'][0]), r['arg_rho'][2], r['arg_rho'][1], tname(r['arg_tail'][0]), r['arg_tail'][1]))
print("violations (omega^ <= 0, rho < 0, lower bound violated, or G increasing): %d" % len(viol))
for v in viol[:20]:
    print("  VIOLATION J=%d zeta=%s kind=%s min omega^=%.3e min rho=%.3e max dG=%.3e" % (v[0], tname(v[1]), v[2], v[3], v[4], v[5]))

# ---- quadrature check with another rule (5 x 64 nodes) for the first three pool values ---------------
if time.time() - t_start < budget * 0.85:
    X2, W2 = composite_gl(5, 64)
    sub = [0, min(2, NP - 1), min(5, NP - 1)]
    prof2 = [profile(poolC[i], X2) for i in sub[:2]]
    worstq = 0.0
    xis = np.array([0.0, 1.0, 7.3, 50.0, 199.9, 400.0])
    for (ia, pa) in zip(sub[:2], prof2):
        for (ib, pb) in zip(sub[:2], prof2):
            om1 = (1 - a * X) * PA[ia] * PA[ib]
            om2 = (1 - a * X2) * pa[0] * pb[0]
            f1 = (np.cos(np.outer(xis, X)) * W).dot(om1)
            f2 = (np.cos(np.outer(xis, X2)) * W2).dot(om2)
            worstq = max(worstq, float(np.max(np.abs(f1 - f2) / f1[0])))
    print("quadrature check (8x40 against 5x64 nodes, J = 2, xi up to 400): max |difference|/omega^(0) = %.2e" % worstq)
print("total time %.1f s" % (time.time() - t_start))
