"""N5-falsify_b_MS.py -- part (b): the two pieces M(theta) and S of step 2 of the chain, separately.

usage: python3 N5-falsify_b_MS.py m [seed] [seconds]

Definitions (handoff, step 2; m-k odd is the "odd class"):
  tb_k(C) = b_e(C; k^2) on (0,2)  (logarithmic derivative C g_e'/g_e of the EVEN solution g_e(.;k^2)),
          = beta_k(C) on [2, inf);
  Lambda_k = int_{C2}^{C1} tb_k dC/C
           = log g_e(min(C1,2);k^2)/g_e(min(C2,2);k^2) + log g_k(max(C1,2))/g_k(max(C2,2));
  for m-k even g_e(.;k^2) is a multiple of g_k, so Lambda_k = L_k; for m-k odd g_k is the odd solution and
  Lambda_k < L_k as soon as C2 < 2.  Note that k = 0 belongs to the odd class when m is odd.
  M(theta) = sum_{|k|<=m} c_|k| (cosh Lambda_|k| - 1) e^{ik theta},
  S = cosh(m tau) - cosh(Lambda_0) - 2 sum_{0<k<m, m-k odd} c_k (cosh L_k - cosh Lambda_k).
g_e is summed as a power series in z = C^2/4 (fixed point integers, 640 bits, truncation error < 2^-200
(2^-130 for m < 29); at C = 2 the series
converges too and was compared with Gauss's formula in the self test); g_k exactly.

Reported: min_theta M/M(0) and M/(cosh(m tau)-1); S/(cosh(m tau) - cosh Lambda_0); S/(cosh(m tau)-1);
the identity V - F_n - M - S = 2 sum_{odd class} c_k (cosh L_k - cosh Lambda_k)(1 + cos k theta);
0 <= Lambda_k <= L_k (L_k - Lambda_k is tested only where it exceeds the resolution 8 * 2^-TOL of the
truncated series: next to C = 2 it is of the order (1-C^2/4)^(m-1/2)); and the inequalities of step 3 of the handoff:
  (3a) L_k - Lambda_k <= q;   (3b) L_k <= B_k, Lambda_0 <= B;
  (3c) cosh L_k - cosh Lambda_k <= q sinh(B_k);
  (3d) S >= (q sinh B / B) [ q ((m^2-mu_0^2)/2 - 2 Sig1) + p (m(m-mu_0) - 2 Sig2) ].
Only pairs with C2 < 2 are used (for C2 >= 2: Lambda_k = L_k, S = cosh(m tau) - cosh L_0).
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

m = int(sys.argv[1]) if len(sys.argv) > 1 else 29
seed = int(sys.argv[2]) if len(sys.argv) > 2 else 1
budget = float(sys.argv[3]) if len(sys.argv) > 3 else 45.0
n = m + 1
rng = random.Random(7000 * m + seed)
t_start = time.time()
PREC = 640
TOL = 200 if m >= 29 else 130   # truncation of the series for g_e below 2^-TOL (g_e >= 1); near C = 2 the terms decay only like s^(-m-3/2)
mp.mp.prec = 400            # about 120 digits for the hyperbolic functions
BITS = 40

# theta grid (as in part (a))
N = 16 * m
uni = np.linspace(0.0, math.pi, N + 1)
zeros = np.array([2 * math.pi * j / n for j in range(1, n // 2 + 1)])
grid = np.sort(np.concatenate([uni, zeros]))
ks = np.arange(0, m + 1)
COS = np.cos(np.outer(grid, ks))
ck = [mp.mpf(n - k) / n for k in range(m + 1)]
mu = [mp.mpf(m * m - k * k) / (2 * m - 1) for k in range(m + 1)]
oddclass = [k for k in range(1, m) if (m - k) % 2 == 1]
Sig1 = sum(ck[k] * mu[k] for k in oddclass)
Sig2 = sum(ck[k] * (m - k) for k in oddclass)
lam = m - mu[0]
log2 = mp.log(2)
TWO = Fraction(2)


def ge_val(k, C):
    """g_e(C; k^2) as mpf, for a Fraction 0 < C <= 2"""
    (g, h), = L.ge_series(m, k * k, C * C / 4, prec=PREC, tol_bits=TOL)
    return mp.mpf(g) * mp.mpf(2) ** (-PREC)


def logu(a, b):
    return math.exp(rng.uniform(math.log(a), math.log(b)))


def rat(x):
    e = BITS - int(math.floor(math.log2(x)))
    if e < 0:
        e = 0
    return Fraction(max(1, round(x * (1 << e))), 1 << e)


def gen(mode):
    if mode == 'rand':
        C2 = logu(1e-4, 2.0)
        C1 = C2 * math.exp(logu(1e-4, 6))
    elif mode == 'inv_m':
        C2 = logu(0.01, 40) / m
        C1 = C2 * math.exp(logu(1e-3, 3))
    elif mode == 'inv_sqrt':
        C2 = logu(0.05, 10) / math.sqrt(m)
        C1 = C2 * math.exp(logu(1e-3, 3))
    elif mode == 'toep':
        C2 = 0.745 * math.exp(-logu(1e-5, 1.0))
        C1 = 0.745 * math.exp(logu(1e-5, 1.0))
    elif mode == 'strad':
        r = rng.random()
        if r < 0.4:
            C2 = 2 * math.exp(-logu(1e-6, 0.1))
            C1 = 2 * math.exp(logu(1e-6, 0.1))
        elif r < 0.7:
            C2 = rng.uniform(0.01, 2.0)
            C1 = 2 + logu(1e-3, 20)
        else:
            C2 = logu(1e-3, 2.0)
            C1 = 2 * math.exp(logu(1e-3, 3))
    elif mode == 'tiny':
        C2 = logu(1e-3, 2.0)
        C1 = C2 * math.exp(logu(1e-9, 1e-3))
    elif mode == 'large':
        C2 = logu(1e-4, 1.9)
        C1 = C2 * math.exp(rng.uniform(6, 30))
    elif mode == 'near2':
        C2 = rng.uniform(1.7, 1.99999)
        C1 = C2 * math.exp(logu(1e-5, 0.2))
    elif mode == 'below':
        C2 = rng.uniform(0.02, 1.9)
        C1 = rng.uniform(C2, 2.0)
    else:
        raise ValueError(mode)
    C2 = min(C2, 1.9999999)
    C1r, C2r = rat(C1), rat(C2)
    if C1r <= C2r:
        C1r = C2r * (1 + Fraction(1, 10 ** 9))
    return C1r, C2r


def frac(x):
    return mp.mpf(x.numerator) / mp.mpf(x.denominator)


def analyse(C1, C2):
    """all quantities for one pair (C2 < 2)"""
    g1 = L.g_exact(m, C1)
    g2 = L.g_exact(m, C2)
    tau = mp.log(frac(C1 / C2))
    Lk = [mp.log(frac(g1[k] / g2[k])) for k in range(m + 1)]
    Ca = min(C1, TWO)           # upper end of the part below 2
    if C1 > 2:
        gtwo = L.g_exact(m, TWO)
    Lam = list(Lk)
    for k in range(m + 1):
        if (m - k) % 2 == 1:
            lam_k = mp.log(ge_val(k, Ca) / ge_val(k, C2))
            if C1 > 2:
                lam_k += mp.log(frac(g1[k] / gtwo[k]))
            Lam[k] = lam_k
    q = mp.log(frac(Ca / C2))
    p = tau - q
    return tau, Lk, Lam, q, p


MODES = ['rand', 'inv_m', 'inv_sqrt', 'toep', 'strad', 'tiny', 'large', 'near2', 'below']
rec = dict(minM0=(float('inf'), None), minMh=(mp.inf, None), minS1=(float('inf'), None),
           minS2=(float('inf'), None), maxid=0.0, minLam=float('inf'), minDiff=float('inf'),
           max3a=-float('inf'), max3b=-float('inf'), max3c=-float('inf'), min3d=float('inf'), arg3d=None,
           maxLam0=-float('inf'), minDiffRel=float('inf'))
RES = mp.mpf(8) * mp.mpf(2) ** (-TOL)
nres = [0, 0]
count = {md: 0 for md in MODES}
viol = []
it = 0
while time.time() - t_start < budget * 0.85:
    md = MODES[it % len(MODES)]
    it += 1
    C1, C2 = gen(md)
    tau, Lk, Lam, q, p = analyse(C1, C2)
    count[md] += 1
    chm = mp.cosh(m * tau)
    h0 = chm - 1
    cl = [mp.cosh(x) - 1 for x in Lam]          # cosh Lambda_k - 1
    cL = [mp.cosh(x) - 1 for x in Lk]
    # --- M
    M0 = cl[0] + 2 * mp.fsum(ck[k] * cl[k] for k in range(1, m + 1))      # M(0) > 0
    coef = np.array([float(cl[0] / M0 / 2)] + [float(ck[k] * cl[k] / M0) for k in range(1, m + 1)])
    vals = 2.0 * COS.dot(coef)                                             # M(theta)/M(0)
    i = int(np.argmin(vals))
    # local refinement
    lo, hi = grid[max(i - 1, 0)], grid[min(i + 1, len(grid) - 1)]
    bv, bt = float(vals[i]), float(grid[i])
    for _ in range(3):
        loc = np.linspace(lo, hi, 33)
        lv = 2.0 * np.cos(np.outer(loc, ks)).dot(coef)
        j = int(np.argmin(lv))
        if lv[j] < bv:
            bv, bt = float(lv[j]), float(loc[j])
        lo, hi = loc[max(j - 1, 0)], loc[min(j + 1, 32)]
    # high precision value of M at the minimiser
    th = mp.mpf(bt)
    Mth = cl[0] + 2 * mp.fsum(ck[k] * cl[k] * mp.cos(k * th) for k in range(1, m + 1))
    r0 = float(Mth / M0)
    rh = Mth / h0                       # kept as mpf: for large tau it is below the range of floats
    if r0 < rec['minM0'][0]:
        rec['minM0'] = (r0, (C1, C2, bt))
    if rh < rec['minMh'][0]:
        rec['minMh'] = (rh, (C1, C2, bt))
    if Mth <= 0:
        viol.append(('M<0', C1, C2, bt, mp.nstr(Mth / M0, 15)))
    # --- S
    odd_sum = mp.fsum(ck[k] * (cL[k] - cl[k]) for k in oddclass)
    S = chm - (cl[0] + 1) - 2 * odd_sum
    den = chm - (cl[0] + 1)
    s1 = float(S / den)
    s2 = float(S / h0)
    if s1 < rec['minS1'][0]:
        rec['minS1'] = (s1, (C1, C2))
    if s2 < rec['minS2'][0]:
        rec['minS2'] = (s2, (C1, C2))
    if S <= 0:
        viol.append(('S<=0', C1, C2, None, mp.nstr(S / h0, 15)))
    # --- identity at three angles
    for tht in (mp.mpf(bt), mp.mpf('0.7'), mp.pi):
        V = chm + 2 * mp.fsum(ck[k] * (cL[k] + 1) * mp.cos(k * tht) for k in range(1, m + 1))
        Fn = 1 + 2 * mp.fsum(ck[k] * mp.cos(k * tht) for k in range(1, m + 1))
        Mt = cl[0] + 2 * mp.fsum(ck[k] * cl[k] * mp.cos(k * tht) for k in range(1, m + 1))
        rhs = 2 * mp.fsum(ck[k] * (cL[k] - cl[k]) * (1 + mp.cos(k * tht)) for k in oddclass)
        rec['maxid'] = max(rec['maxid'], float(abs(V - Fn - Mt - S - rhs) / chm))
    # --- 0 <= Lambda_k <= L_k
    for k in range(m + 1):
        if k < m:
            rec['minLam'] = min(rec['minLam'], float(Lam[k] / tau))
        if (m - k) % 2 == 1:
            dl = Lk[k] - Lam[k]
            rec['minDiff'] = min(rec['minDiff'], float(dl))
            # the series for g_e is truncated with an absolute error below 2^-TOL, so that differences below
            # RES = 8 * 2^-TOL are not resolved (near C = 2 the true difference is of order (1-C^2/4)^(m-1/2))
            if dl > RES:
                nres[0] += 1
                rec['minDiffRel'] = min(rec['minDiffRel'], float(dl / q))
            else:
                nres[1] += 1
            if Lam[k] < 0 or dl < -RES:
                viol.append(('order', C1, C2, k, mp.nstr(dl, 10)))
    # --- step 3 inequalities
    B = mu[0] * q + m * p
    for k in oddclass:
        Bk = mu[k] * q + (m - k) * p
        rec['max3a'] = max(rec['max3a'], float((Lk[k] - Lam[k] - q) / tau))
        rec['max3b'] = max(rec['max3b'], float((Lk[k] - Bk) / tau))
        lhs = cL[k] - cl[k]
        rhs = q * mp.sinh(Bk)
        if rhs > 0:
            rec['max3c'] = max(rec['max3c'], float(lhs / rhs))
        if Lk[k] - Lam[k] > q * (1 + mp.mpf(10) ** (-50)) or Lk[k] > Bk * (1 + mp.mpf(10) ** (-50)) or lhs > rhs * (1 + mp.mpf(10) ** (-50)):
            viol.append(('step3', C1, C2, k, mp.nstr((Lk[k] - Lam[k] - q) / tau, 8)))
    rec['maxLam0'] = max(rec['maxLam0'], float((Lam[0] - B) / tau))
    if Lam[0] > B * (1 + mp.mpf(10) ** (-50)):
        viol.append(('Lambda_0 > B', C1, C2, 0, mp.nstr((Lam[0] - B) / tau, 8)))
    bound = (q * mp.sinh(B) / B) * (q * ((m * m - mu[0] ** 2) / 2 - 2 * Sig1) + p * (m * (m - mu[0]) - 2 * Sig2))
    if bound > 0:
        r3 = float(S / bound)
        if r3 < rec['min3d']:
            rec['min3d'] = r3
            rec['arg3d'] = (C1, C2)
        if S < bound * (1 - mp.mpf(10) ** (-50)):
            viol.append(('3d', C1, C2, None, mp.nstr(S / bound, 10)))


def show(arg):
    C1, C2 = arg[0], arg[1]
    s = "C1=%.10g C2=%.10g tau=%.4g" % (float(C1), float(C2), math.log(float(C1) / float(C2)))
    if len(arg) > 2 and arg[2] is not None:
        s += " theta=%.6f" % arg[2]
    return s


tot = sum(count.values())
print("m = %d: %d pairs with C2 < 2 (%s) in %.1f s" % (m, tot, ", ".join("%s %d" % kv for kv in count.items()), time.time() - t_start))
print("min over pairs of min_theta M(theta)/M(0)            = %.6g  (times m^2: %.4f)   at %s"
      % (rec['minM0'][0], rec['minM0'][0] * m * m, show(rec['minM0'][1])))
print("min over pairs of min_theta M(theta)/(cosh(m tau)-1) = %s   at %s   (positive; small only because Lambda_k << m tau for large tau)"
      % (mp.nstr(rec['minMh'][0], 6), show(rec['minMh'][1])))
print("min S/(cosh(m tau) - cosh Lambda_0)                  = %.8g   at %s" % (rec['minS1'][0], show(rec['minS1'][1])))
print("min S/(cosh(m tau) - 1)                              = %.8g   at %s   [1 - m^2/(2m-1)^2 = %.6f]"
      % (rec['minS2'][0], show(rec['minS2'][1]), 1 - m * m / (2 * m - 1) ** 2))
print("identity V - F_n - M - S = 2 sum c_k (cosh L_k - cosh Lambda_k)(1 + cos k theta): max error / cosh(m tau) = %.2e" % rec['maxid'])
print("min Lambda_k/tau (k < m)              = %.3e  (must be >= 0)" % rec['minLam'])
print("L_k - Lambda_k, odd class: %d values above the resolution %.1e of the truncated series (all positive; min (L_k - Lambda_k)/q = %.3e),"
      % (nres[0], float(RES), rec['minDiffRel']))
print("      %d values not resolved (smallest computed value %.3e; these occur next to C = 2)" % (nres[1], rec['minDiff']))
print("step 3: max (L_k - Lambda_k - q)/tau  = %.3e  (must be <= 0)" % rec['max3a'])
print("step 3: max (L_k - B_k)/tau           = %.3e  (must be <= 0)" % rec['max3b'])
print("step 3: max (Lambda_0 - B)/tau        = %.3e  (must be <= 0)" % rec['maxLam0'])
print("step 3: max (cosh L_k - cosh Lambda_k)/(q sinh B_k) = %.6f  (must be <= 1)" % rec['max3c'])
print("step 3: min S / [explicit lower bound]              = %.6f  (must be >= 1)  at %s"
      % (rec['min3d'], show(rec['arg3d']) if rec['arg3d'] else "-"))
print("the two brackets of step 3: (m^2-mu_0^2)/2 - 2 Sig1 = %s,  m(m-mu_0) - 2 Sig2 = %s;  Sig2 <= m^2(2m+3)/(12(m+1)): %s"
      % (mp.nstr((m * m - mu[0] ** 2) / 2 - 2 * Sig1, 8), mp.nstr(m * (m - mu[0]) - 2 * Sig2, 8),
         Sig2 <= mp.mpf(m * m * (2 * m + 3)) / (12 * (m + 1))))
print("violations: %d" % len(viol))
for v in viol[:30]:
    print("  VIOLATION", v[0], "C1=%s C2=%s" % (v[1], v[2]), v[3], v[4])
print("total time %.1f s" % (time.time() - t_start))
