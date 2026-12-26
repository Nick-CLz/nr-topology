"""N5-falsify_c_MJ.py -- part (c): the products M_J of step 4 of the chain.

usage: python3 N5-falsify_c_MJ.py m [seed] [seconds]        (m >= 8: for smaller m the series at C = 1.999999 is too slow)

  M_J(theta; zeta_1..zeta_J) = sum_{|k|<=m} c_|k| prod_j tb_|k|(zeta_j) e^{ik theta},
  tb_k(C) = b_e(C; k^2) for 0 < C < 2 (even solution, power series),  = beta_k(C) for C >= 2
  (beta_k(2) = (m^2-k^2)/(2m-1)).
Claim (step 4/5/8): M_J >= 0 for all even J >= 2 and all tuples.  Tested for J = 2, 4, 6 (and, for
information, J = 3, 5, 8, which the chain does not need).

A pool of values of zeta is prepared for each m:
  below 2: fixed values (1e-4 .. 1.999999, among them 0.745, u/m, u/sqrt(m)) and random ones;
  at 2;  above 2: fixed (2.00001 .. 1000) and random.
Tuples: 9 kinds (all below; all above (control); mixed; with entries equal to 2; all equal; clustered;
one below, rest above; one above, rest below; extreme entries).  theta grid: 16m+1 points on [0, pi].
For the smallest values: local refinement in theta and recomputation with 50 digits (exact beta_k,
640-bit series for b_e).  Deterministic scans: all entries equal (J = 2, 4, 6) and all pairs (J = 2).
Large J (10, 20, 50; 6 tuples each) with 60 digits (a precaution: it turned out that the minimum is not small,
it is of the order 1/m^2 for every J, because omega has a corner at x = 0).
Also: the difference b_o - b_e of step 3(a) at integer nu = k^2, m-k odd, formed exactly.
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
budget = float(sys.argv[3]) if len(sys.argv) > 3 else 50.0
n = m + 1
rng = random.Random(9000 * m + seed)
nprng = np.random.default_rng(9000 * m + seed)
t_start = time.time()
mp.mp.dps = 50


def rat(x, bits=40):
    e = bits - int(math.floor(math.log2(x)))
    if e < 0:
        e = 0
    return Fraction(max(1, round(x * (1 << e))), 1 << e)


def tb_vector(C, prec=384):
    """(tb_k(C))_{k=0..m} as Fractions/ints ratio -> floats, plus tb_0 ; C a Fraction"""
    if C >= 2:
        b = L.beta_exact(m, C)
        return [float(x) for x in b]
    z = C * C / 4
    out = []
    for k in range(m + 1):
        (g, h), = L.ge_series(m, k * k, z, prec=prec, tol_bits=120)
        out.append(float(Fraction(h, g)))
    return out


def tb_vector_mp(C, prec=640):
    if C >= 2:
        b = L.beta_exact(m, C)
        return [L.frac_to_mp(x) for x in b]
    z = C * C / 4
    out = []
    for k in range(m + 1):
        (g, h), = L.ge_series(m, k * k, z, prec=prec, tol_bits=200 if m >= 29 else 130)
        out.append(mp.mpf(h) / mp.mpf(g))
    return out


# ---- pool -----------------------------------------------------------------------------------
below_fixed = [1e-4, 1e-3, 0.01, 0.05, 0.1, 0.2, 0.3, 0.5, 0.745, 1.0, 1.3, 1.6, 1.8, 1.9, 1.99, 1.999, 1.99999, 1.999999]
below_fixed += [u / m for u in (0.5, 1, 2, 3.5, 5, 7, 10, 15, 25)]
below_fixed += [u / math.sqrt(m) for u in (0.5, 1, 2, 4, 7)]
below_fixed = [c for c in below_fixed if c < 2]
n_rand_below = 60 if m <= 45 else 30
below_rand = [rng.uniform(0.01, 1.999) for _ in range(n_rand_below)] + \
             [math.exp(rng.uniform(math.log(1e-3), math.log(1.99))) for _ in range(n_rand_below // 3)]
above_fixed = [2.00001, 2.001, 2.05, 2.3, 3.0, 4.0, 5.99, 10.0, 30.0, 1000.0]
above_rand = [2 + math.exp(rng.uniform(math.log(1e-3), math.log(20))) for _ in range(30)]
pool_C = [rat(c) for c in below_fixed + below_rand] + [Fraction(2)] + [rat(c) for c in above_fixed + above_rand]
nb = len(below_fixed) + len(below_rand)
idx_below = list(range(nb))
idx_two = nb
idx_above = list(range(nb + 1, len(pool_C)))
T = np.empty((len(pool_C), m + 1))
tb0 = np.empty(len(pool_C))
maxdev_evenclass = 0.0
monotone_viol = 0
dmin, dmax, dneg = Fraction(2), Fraction(-2), Fraction(1)
RES3A = Fraction(1, 2 ** 190)
n3a = [0, 0, 0]
for i, C in enumerate(pool_C):
    v = tb_vector(C)
    if C < 2:
        # cross-check: for m-k even the series must give the polynomial value beta_k(C)
        b = L.beta_exact(m, C)
        for k in range(m % 2, m + 1, 2):
            ref = float(b[k])
            if ref > 0:
                maxdev_evenclass = max(maxdev_evenclass, abs(v[k] - ref) / ref)
        # step 3(a) of the chain: for m-k odd, beta_k = b_o(.;k^2) and 0 < b_o - b_e < 1 on (0,2).
        # The difference is of the order (1-C^2/4)^(m-1/2), so it is formed exactly (Fractions) from the
        # 512-bit series, which is truncated with an error below 2^-200 (only for C <= 1.99: nearer to 2
        # the difference is below this resolution and the series converges slowly).
        if C <= Fraction(199, 100):
            for k in range((m + 1) % 2, m, 2):
                (gg, hh), = L.ge_series(m, k * k, C * C / 4, prec=512, tol_bits=200)
                dd = b[k] - Fraction(hh, gg)
                if dd > RES3A:
                    n3a[0] += 1
                    dmin = min(dmin, dd)
                    dmax = max(dmax, dd)
                    if not (0 < dd < 1):
                        n3a[2] += 1
                else:
                    n3a[1] += 1
                    dneg = min(dneg, dd)
    for k in range(m):
        if not (v[k] > v[k + 1] >= 0):
            monotone_viol += 1
    tb0[i] = v[0]
    T[i] = np.array(v) / v[0]
t_pool = time.time() - t_start
print("m = %d: pool of %d values below 2, the value 2, %d values above 2 (%.1f s)" % (m, nb, len(idx_above), t_pool))
print("  cross-check b_e(C;k^2) = beta_k(C) for m-k even: max rel dev %.2e;  tb_k strictly decreasing in k: %d violations"
      % (maxdev_evenclass, monotone_viol))
print("  step 3(a): d = beta_k(C) - b_e(C;k^2) for m-k odd, C <= 1.99 in the pool: %d values above the resolution 2^-190, of which %d outside (0,1);"
      % (n3a[0], n3a[2]))
print("             min d = %.3e, min (1 - d) = %.3e;  %d values below the resolution (smallest computed value %.2e)"
      % (float(dmin), float(1 - dmax), n3a[1], float(dneg) if n3a[1] else 0.0))

# ---- theta grid ---------------------------------------------------------------------------------
N = 16 * m
grid = np.linspace(0.0, math.pi, N + 1)
zeros = np.array([2 * math.pi * j / n for j in range(1, n // 2 + 1)])
grid = np.sort(np.concatenate([grid, zeros]))
ks = np.arange(0, m + 1)
COS2 = 2.0 * np.cos(np.outer(grid, ks))
COS2[:, 0] = 1.0
cvec = np.array([(n - k) / n for k in range(m + 1)])


def batch_min(tuples):
    """tuples: int array (T, J) of pool indices.  Returns min_theta M_J/M_J(0) and argmin theta per tuple."""
    P = np.ones((tuples.shape[0], m + 1))
    for j in range(tuples.shape[1]):
        P *= T[tuples[:, j]]
    P *= cvec
    vals = P.dot(COS2.T)                 # (T, points):  M_J(theta)/prod tb_0
    v0 = vals[:, 0]                      # theta = 0
    i = np.argmin(vals, axis=1)
    return vals[np.arange(len(i)), i] / v0, grid[i], i


def make_tuples(kind, J, count):
    out = np.empty((count, J), dtype=int)
    for r in range(count):
        if kind == 'below':
            t = [rng.choice(idx_below) for _ in range(J)]
        elif kind == 'above':
            t = [rng.choice(idx_above + [idx_two]) for _ in range(J)]
        elif kind == 'mixed':
            t = [rng.choice(idx_below)] + [rng.choice(idx_above)] + [rng.randrange(len(pool_C)) for _ in range(J - 2)]
        elif kind == 'with2':
            t = [idx_two] + [rng.randrange(len(pool_C)) for _ in range(J - 1)]
        elif kind == 'equal':
            t = [rng.randrange(len(pool_C))] * J
        elif kind == 'cluster':
            i0 = rng.randrange(len(below_fixed), nb)
            # pool values close to pool_C[i0]
            near = sorted(idx_below, key=lambda i: abs(float(pool_C[i]) - float(pool_C[i0])))[:4]
            t = [rng.choice(near) for _ in range(J)]
        elif kind == 'onebelow':
            t = [rng.choice(idx_below)] + [rng.choice(idx_above + [idx_two]) for _ in range(J - 1)]
        elif kind == 'oneabove':
            t = [rng.choice(idx_above + [idx_two])] + [rng.choice(idx_below) for _ in range(J - 1)]
        elif kind == 'extreme':
            ext = [0, 1, len(below_fixed) - 1, len(below_fixed) - 2, idx_two, nb + 1, len(pool_C) - len(above_rand) - 1]
            t = [rng.choice(ext) for _ in range(J)]
        else:
            raise ValueError(kind)
        rng.shuffle(t)
        out[r] = t
    return out


KINDS = ['below', 'above', 'mixed', 'with2', 'equal', 'cluster', 'onebelow', 'oneabove', 'extreme']
per_kind = 3000
results = {}
worst = []          # (ratio, J, tuple indices, theta)
neg = 0
ntup = 0
for J in (2, 4, 6, 3, 5, 8):
    for kind in KINDS:
        tup = make_tuples(kind, J, per_kind if J in (2, 4, 6) else per_kind // 3)
        r, th, _ = batch_min(tup)
        ntup += len(r)
        i = int(np.argmin(r))
        results[(J, kind)] = (float(r[i]), tup[i].copy(), float(th[i]))
        neg += int(np.sum(r <= 0))
        for i2 in np.argsort(r)[:2]:
            worst.append((float(r[i2]), J, tup[i2].copy(), float(th[i2])))
print("random tuples: %d in total; nonpositive minima: %d" % (ntup, neg))
print("min over tuples of min_theta M_J(theta)/M_J(0)  [in brackets: times m^2]")
print("  %-9s" % "kind" + "".join("   J=%d              " % J for J in (2, 4, 6, 3, 5, 8)))
for kind in KINDS:
    print("  %-9s" % kind + "".join("   %.4e [%.3f]" % (results[(J, kind)][0], results[(J, kind)][0] * m * m) for J in (2, 4, 6, 3, 5, 8)))

# ---- deterministic scans ------------------------------------------------------------------------
scanC = [rat(c) for c in list(np.linspace(0.02, 1.98, 50)) + [u / m for u in np.linspace(0.5, 12, 24)] + [2.0] + list(np.linspace(2.04, 6.0, 25))]
scanC = sorted(set(scanC))
TS = np.empty((len(scanC), m + 1))
for i, C in enumerate(scanC):
    if time.time() - t_start > budget * 0.8:
        TS = TS[:i]
        scanC = scanC[:i]
        print("  (scan pool truncated to %d values by the time budget)" % i)
        break
    v = tb_vector(C)
    TS[i] = np.array(v) / v[0]
Tsave = T
T = TS
diag = {}
for J in (2, 4, 6):
    tup = np.repeat(np.arange(len(scanC))[:, None], J, axis=1)
    r, th, _ = batch_min(tup)
    i = int(np.argmin(r))
    diag[J] = (float(r[i]), float(scanC[i]), float(th[i]))
    neg += int(np.sum(r <= 0))
ii, jj = np.triu_indices(len(scanC))
tup = np.stack([ii, jj], axis=1)
r, th, _ = batch_min(tup)
i = int(np.argmin(r))
neg += int(np.sum(r <= 0))
print("scan, all entries equal (%d values of zeta in (0,6]):" % len(scanC))
for J in (2, 4, 6):
    print("   J=%d: min %.4e [%.3f / m^2] at zeta = %.5g (m zeta = %.3f), theta = %.5f" % (J, diag[J][0], diag[J][0] * m * m, diag[J][1], m * diag[J][1], diag[J][2]))
print("scan, J = 2, all %d pairs: min %.4e [%.3f / m^2] at zeta = (%.5g, %.5g), theta = %.5f"
      % (len(ii), float(r[i]), float(r[i]) * m * m, float(scanC[ii[i]]), float(scanC[jj[i]]), float(th[i])))
T = Tsave

# ---- high precision recomputation of the smallest random-tuple values ------------------------------
worst.sort(key=lambda w: w[0])
print("recomputation of the smallest values with 50 digits (exact beta_k, 640-bit series), after local refinement in theta:")
cache = {}
shown = 0
for ratio, J, tup, th in worst:
    if shown >= 6 or time.time() - t_start > budget:
        break
    key = tuple(sorted(int(i) for i in tup))
    if key in cache:
        continue
    cache[key] = 1
    vecs = [tb_vector_mp(pool_C[i]) for i in key]
    coef = [mp.mpf(n - k) / n * mp.fprod(v[k] for v in vecs) for k in range(m + 1)]
    M0 = coef[0] + 2 * mp.fsum(coef[1:])

    def Mth(t):
        return coef[0] + 2 * mp.fsum(coef[k] * mp.cos(k * t) for k in range(1, m + 1))
    # local refinement (golden section on [th - h, th + h], double precision coefficients)
    cf = np.array([float(c / M0) for c in coef])
    lo, hi = max(th - math.pi / N, 0.0), min(th + math.pi / N, math.pi)
    bt, bv = th, None
    for _ in range(4):
        loc = np.linspace(lo, hi, 41)
        lv = cf[0] + 2.0 * np.cos(np.outer(loc, ks[1:])).dot(cf[1:])
        j = int(np.argmin(lv))
        bt = float(loc[j])
        lo, hi = float(loc[max(j - 1, 0)]), float(loc[min(j + 1, 40)])
    val = Mth(mp.mpf(bt)) / M0
    print("   J=%d zeta = (%s): grid %.6e, refined (50 digits) %s at theta = %.8f  %s"
          % (J, ", ".join("%.6g" % float(pool_C[i]) for i in key), ratio, mp.nstr(val, 12), bt,
             "NEGATIVE" if val <= 0 else "positive"))
    shown += 1
# ---- large J with 60 digits -------------------------------------------------------------------------
# For large J one might expect the minimum of M_J/M_J(0) to be of the order exp(-(m theta)^2/(2 lambda)), far below
# double precision, so these cases are evaluated with 60 digits on a theta grid of 8m+1 points (and the zeros of F_n).
# (Result: the minimum is of the order 1/m^2 for every J; the transform decays only like a/xi^2.)
mp.mp.dps = 60
POLYV = [mp.mpf(m * m - k * k) / (2 * m - 1) for k in range(m + 1)]          # tb_k(2): the factor 1 - x^2
largeJ = []
zl = [rat(6.5 / m), rat(0.745), rat(1.9), rat(0.05)]
vz = [tb_vector_mp(c) for c in zl]
thetas = [mp.pi * i / (8 * m) for i in range(8 * m + 1)] + [2 * mp.pi * j / n for j in range(1, n // 2 + 1)]
COSM = None
for J in (10, 20, 50):
    cases = [("all entries %.4g" % float(zl[i]), [vz[i]] * J) for i in range(len(zl))]
    cases.append(("half %.4g, half 1-x^2" % float(zl[0]), [vz[0]] * (J // 2) + [POLYV] * (J // 2)))
    cases.append(("entries %.4g, %.4g, %.4g, %.4g in turn" % tuple(float(c) for c in zl), [vz[i % 4] for i in range(J)]))
    for name, vecs in cases:
        if time.time() - t_start > budget:
            break
        coef = [mp.mpf(n - k) / n * mp.fprod(v[k] / v[0] for v in vecs) for k in range(m + 1)]
        M0 = coef[0] + 2 * mp.fsum(coef[1:])
        if COSM is None:
            COSM = [[mp.cos(k * t) for k in range(m + 1)] for t in thetas]
        best = (mp.inf, None)
        for t, row in zip(thetas, COSM):
            val = (coef[0] + 2 * mp.fsum(coef[k] * row[k] for k in range(1, m + 1))) / M0
            if val < best[0]:
                best = (val, t)
        if best[0] <= 0:
            neg += 1
        largeJ.append((J, name, best))
print("large J, 60 digits, theta grid of %d points: min_theta M_J/M_J(0)" % len(thetas))
for J, name, best in largeJ:
    print("   J=%d, %s: %s at theta = %s  %s" % (J, name, mp.nstr(best[0], 6), mp.nstr(best[1], 8), "NEGATIVE" if best[0] <= 0 else "positive"))
print("nonpositive values found in all tests: %d" % neg)
print("total time %.1f s" % (time.time() - t_start))
