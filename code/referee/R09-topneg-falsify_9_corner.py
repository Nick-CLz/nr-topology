"""R09-topneg-falsify, part 3 (continued): the maximum of dist(a,R_n cap S)/|Psi|
at the corner (beta,s) = (0,0), where all searches of ..._3_stability.py find
the largest ratio.

usage:  python3 R09-topneg-falsify_9_corner.py n [nruns] [seed]

At (beta,s) = (0,0) only the term l = 0 remains and
      Psi_k(a;0,0) = binom(m,k) sum_j a_j^k |a_j|^(2(m-k)),   m = n-1.
This script does not use the library: objective, gradient and distance are
written down independently.  It maximises log dist - log|Psi| over S^(2n-1)
with L-BFGS-B from nruns random starts (half uniform on the sphere, a quarter
near regular n-gons, a quarter with random moduli close to n^(-1/2)) and lists
the different local maxima with the number of runs that reach them.  The best
one is evaluated again with 50 digits.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
import itertools
import sys
import time
from math import comb

import mpmath as mp
import numpy as np
from scipy.optimize import minimize

n = int(sys.argv[1]) if len(sys.argv) > 1 else 6
nruns = int(sys.argv[2]) if len(sys.argv) > 2 else 400
seed = int(sys.argv[3]) if len(sys.argv) > 3 else 9000 + n
m = n - 1
rng = np.random.default_rng(seed)
t0 = time.time()

# the labelled regular n-gons modulo rotation: a_j = u omega^(p_j)/sqrt(n), p_1 = 0
perms = np.array([(0,) + p for p in itertools.permutations(range(1, n))])
WP = np.exp(2j * np.pi * perms / n)                       # ((n-1)!, n)
BIN = np.array([comb(m, k) for k in range(1, m + 1)], float)


def nearest(a):
    """nearest regular n-gon of norm 1: maximise |<a, w>| over the classes w."""
    ip = WP.conj() @ a
    q = np.abs(ip).argmax()
    return ip[q] / abs(ip[q]) * WP[q] / np.sqrt(n)


def psi00(a):
    t = np.abs(a) ** 2
    return np.array([BIN[k - 1] * (a ** k * t ** (m - k)).sum() for k in range(1, m + 1)])


def objective(z):
    """-(log dist - log |Psi|) at a = z/|z| and its gradient."""
    r = np.linalg.norm(z)
    y = z / r
    a = y[:n] + 1j * y[n:]
    t = np.abs(a) ** 2
    b = nearest(a)
    d2 = (np.abs(a - b) ** 2).sum()
    F = psi00(a)
    N2 = (np.abs(F) ** 2).sum()
    if d2 < 1e-24 or N2 < 1e-300:
        return 0.0, np.zeros_like(z)
    # gradient of |Psi|^2/2 with respect to conj(a_j), times 2 (real gradient as a complex number)
    g = np.zeros(n, complex)
    for k in range(1, m + 1):
        c = BIN[k - 1]
        # d/da_j and d/dconj(a_j) of a^k (a conj a)^(m-k) = a^m conj(a)^(m-k)
        da = c * m * a ** (m - 1) * np.conj(a) ** (m - k)
        db = c * (m - k) * a ** m * (np.conj(a) ** (m - k - 1) if m - k >= 1 else 0.0)
        g += F[k - 1] * np.conj(da) + np.conj(F[k - 1]) * db
    gd = (a - b) / d2
    G = gd - g / N2
    gr = np.concatenate([G.real, G.imag])
    gr = (gr - y * (y @ gr)) / r
    return -(0.5 * np.log(d2) - 0.5 * np.log(N2)), -gr


# gradient check
z = rng.standard_normal(2 * n)
f0, g0 = objective(z)
num = np.array([(objective(z + 1e-6 * e)[0] - objective(z - 1e-6 * e)[0]) / 2e-6 for e in np.eye(2 * n)])
print("n = %d, %d runs, seed %d;  gradient check %.1e" % (n, nruns, seed, np.abs(num - g0).max()))

vals = []
coll = 0
for i in range(nruns):
    kind = i % 4
    if kind < 2:
        a = rng.standard_normal(n) + 1j * rng.standard_normal(n)
    elif kind == 2:
        v = rng.standard_normal(n) + 1j * rng.standard_normal(n)
        a = WP[rng.integers(len(WP))] / np.sqrt(n) + 10 ** rng.uniform(-2, 0) * v / np.linalg.norm(v)
    else:
        a = np.exp(rng.uniform(-0.3, 0.3, n)) * np.exp(2j * np.pi * rng.uniform(0, 1, n))
    res = minimize(objective, np.concatenate([a.real, a.imag]), jac=True, method="L-BFGS-B",
                   options=dict(maxiter=800, ftol=1e-15, gtol=1e-10))
    y = res.x / np.linalg.norm(res.x)
    a = y[:n] + 1j * y[n:]
    d = np.sqrt((np.abs(a - nearest(a)) ** 2).sum())
    if d < 1e-6:
        coll += 1
        continue
    vals.append((np.exp(-res.fun), d, a))
vals.sort(key=lambda t: -t[0])
groups = []
for v in vals:
    if groups and abs(groups[-1][0] - v[0]) < 1e-5 * v[0]:
        groups[-1][1] += 1
    else:
        groups.append([v[0], 1, v[1], v[2]])
print("  local maxima of the ratio (value: number of runs, distance to R_n): "
      + "; ".join("%.6f: %d, %.4f" % (g[0], g[1], g[2]) for g in groups[:8])
      + ("; ... %d values in all" % len(groups) if len(groups) > 8 else "") + ("; collapsed %d" % coll))
best = groups[0]
a = best[3]
a = a * np.exp(-1j * np.angle(a[np.abs(a).argmax()]))
o = np.argsort(np.mod(np.angle(a), 2 * np.pi))
print("  best point: |a_j| sqrt(n) = %s" % np.array2string(np.abs(a[o]) * np.sqrt(n), precision=5))
print("              arg a_j/(2 pi/n) = %s" % np.array2string(np.mod(np.angle(a[o]), 2 * np.pi) * n / (2 * np.pi), precision=4))

# 50 digits, from the definition
mp.mp.dps = 50
aa = [mp.mpc(float(v.real), float(v.imag)) for v in a]
nr = mp.sqrt(sum(abs(v) ** 2 for v in aa))
aa = [v / nr for v in aa]
N2 = mp.mpf(0)
for k in range(1, m + 1):
    N2 += abs(mp.binomial(m, k) * sum(v ** k * abs(v) ** (2 * (m - k)) for v in aa)) ** 2
ipbest = mp.mpf(0)
b = nearest(np.array([complex(v) for v in aa]))
p = np.round(np.angle(b / b[0]) * n / (2 * np.pi)).astype(int) % n
ip = sum(v * mp.expjpi(-mp.mpf(2) * int(q) / n) for v, q in zip(aa, p)) / mp.sqrt(n)
dist = mp.sqrt(2 - 2 * abs(ip))
print("  best ratio with 50 digits: %s  (dist %s, |Psi| %s)"
      % (mp.nstr(dist / mp.sqrt(N2), 15), mp.nstr(dist, 8), mp.nstr(mp.sqrt(N2), 8)))
print("  time %.1f s" % (time.time() - t0))
