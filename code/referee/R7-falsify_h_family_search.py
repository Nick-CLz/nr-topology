"""R7-falsify_h_family_search.py -- referee R7: search for zeros that are not polygon classes of the sections
sigma_mu of thm:index / thm:compact at RANDOM parameters mu = (eps, delta) of the closed rectangle
Q = [0,1] x [0,infinity]  (parts (a)-(c) use fixed lists of systems and shifts; this run fills the rectangle).

A zero a in S^(2n-1) of F(.; eps*delta, delta) with 0 < eps <= 1, 0 < delta < infinity is, by eq:normalise, a
solution of the shifted problem with H = 1/eps - 1 and norm sqrt((1+H)/delta); a non-polygonal one would be a
counterexample to NR(n, H) (for n <= 6 it would contradict the literature), and on the sides it would contradict
thm:A (delta = 0), thm:B (eps = 0) or Newton's identities (delta = infinity).

Parameters per start:  eps  ~ 45% U(0,1), 25% 10^U(-6,0), 20% exactly 1 (H = 0), 10% exactly 0;
                       delta ~ 90% 10^U(-7,7), 5% exactly 0, 5% exactly infinity (chart G, eta = 0).
Starts: the start families of R7-falsify_common.py (Gaussian, unequal moduli, clusters, near-repeated points, points
near 0, rings, conjugation-symmetric), normalised to the unit sphere.
Solver: batched Levenberg-Marquardt on the square system (relative residuals r_k = F_k/S_k, |a|^2 = 1) + Gauss-Newton
polish; converged means max_k |r_k| < 1e-12.  Float64.

NOTE on notation: in the revised paper the family is Phi(a; eps, s), s = delta/(1+delta), on the closed square
[0,1]^2 (eq:Phifamily, eq:normalise2).  The parameters (p, q) = (delta, 1)/(1+delta) = (s, 1-s) used below are exactly
that family; "delta = 0" is the side s = 0 and "delta = infinity" the side s = 1.

usage: python3 R7-falsify_h_family_search.py [n ...] [--starts N]
"""
import os
import sys
import time
import math

for _v in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'):
    os.environ.setdefault(_v, '1')
import importlib.util

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('r7common', os.path.join(HERE, 'R7-falsify_common.py'))
C = importlib.util.module_from_spec(spec)
spec.loader.exec_module(C)

args = sys.argv[1:]
NST = None
if '--starts' in args:
    i = args.index('--starts')
    NST = int(args[i + 1])
    del args[i:i + 2]
ns = [int(a) for a in args] or [3, 4, 5, 6]
t0 = time.time()
rng = np.random.default_rng(57721)
KINDS = ['gauss', 'unequal3', 'unequal6', 'cluster', 'nearrep', 'nearzero', 'rings', 'conj']

print(f"{'n':>3s} {'starts':>7s} {'conv':>7s} {'n-gons':>7s} {'OTHER':>6s} {'classes':>9s} {'min rel(nc)':>12s}   converged per parameter region"
      f" [interior | eps=1 | eps=0 | delta=0 | delta=inf]")
anomalies = []
for n in ns:
    m = n - 1
    B = NST or {3: 16000, 4: 16000, 5: 12000, 6: 8000}.get(n, 4000)
    u = rng.uniform(size=B)
    eps = np.where(u < 0.45, rng.uniform(size=B), np.where(u < 0.70, 10.0 ** rng.uniform(-6, 0, B), np.where(u < 0.90, 1.0, 0.0)))
    v = rng.uniform(size=B)
    delta = 10.0 ** rng.uniform(-7, 7, B)
    p = delta / (1 + delta)
    q = 1 / (1 + delta)
    p = np.where(v < 0.05, 0.0, np.where(v < 0.10, 1.0, p))
    q = np.where(v < 0.05, 1.0, np.where(v < 0.10, 0.0, q))
    region = np.where(v < 0.05, 3, np.where(v < 0.10, 4, np.where(eps == 1.0, 1, np.where(eps == 0.0, 2, 0))))
    x0 = np.concatenate([C.starts(rng, n, B // len(KINDS) + 1, kd) for kd in KINDS])[:B]
    x0 = C.normalise(x0[rng.permutation(B)])

    def make(idx):
        prof = C.prof_family(n, eps[idx][:, None], p[idx][:, None], q[idx][:, None])
        return lambda z: C.eval_system(z, prof, sphere=True, relative=True)

    fun = C.BatchFun(make, B)
    a, c, nit = C.solve_batch(fun, x0, maxit=600)
    prof_all = C.prof_family(n, eps[:, None], p[:, None], q[:, None])
    rel = C.rel_residual(a, prof_all)
    rel = np.where(np.abs(np.sum(np.abs(a) ** 2, axis=1) - 1) < 1e-9, rel, np.inf)
    conv, poly, other = C.summarise(a, rel, 1e-12)
    classes = {C.polygon_class(xx) for xx in a[poly]}
    nc = ~conv
    mn = rel[nc].min() if nc.any() else float('nan')
    per = " | ".join(f"{int((conv & (region == rg)).sum())}/{int((region == rg).sum())}" for rg in range(5))
    print(f"{n:3d} {B:7d} {conv.sum():7d} {poly.sum():7d} {other.sum():6d} {len(classes):4d}/{math.factorial(m):<4d} {mn:12.3e}   {per}"
          f"   [{time.time() - t0:.0f}s]")
    for i in np.where(other)[0]:
        anomalies.append((n, eps[i], p[i], q[i], a[i].copy(), rel[i]))
print()
if anomalies:
    print(f"ANOMALIES: {len(anomalies)} converged zeros that are not regular n-gons")
    for (n, e_, p_, q_, a_, r_) in anomalies[:20]:
        print(f"   n={n} eps={e_:.6g} (p,q)=({p_:.6g},{q_:.6g}) rel={r_:.2e} |a_j|={np.round(np.abs(a_), 6)} defect={C.polygon_defect(a_[None, :])[0]:.3e}")
else:
    print("no anomaly: every converged zero is a regular n-gon, for every sampled parameter of the closed rectangle")
print(f"total time {time.time() - t0:.1f}s")
