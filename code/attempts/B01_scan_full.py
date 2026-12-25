"""B01_scan_full.py -- float64 multi-start scan of the FULL system E_1 = .. = E_m = 0 in the three blow-up regimes.
NUMERICAL EVIDENCE only (it cannot prove absence of solutions); it is a consistency test of the compactness theorem:
every run that converges must be a regular n-gon, in particular in the regimes
   tiny  : all |x_j| ~ 1e-3 sqrt(1+H)            (d -> 0,   limit = power sums)
   mid   : all |x_j| ~ sqrt(1+H)                  (d ~ 1,    limit for H -> infinity = S_1)
   far   : all |x_j| ~ 1e3 sqrt(1+H)              (d -> inf, limit = S_inf)
   mixed : half of the points ~ 1e-2, half ~ 1e2  (tests "no partial escape")
   clust : mid with two almost coincident points  (tests the multiset stratum)
Unknowns are log-polar coordinates (log r_j, th_j); residual rho_k = E_k / sum_j f_k(r_j) (scale-aware, |rho_k| <= 1).
A run counts as converged if max_k |rho_k| < 1e-10.
"""
import sys, time
import os
import numpy as np
from scipy.optimize import least_squares

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import nrcore as nc

rng = np.random.default_rng(424242)
t0 = time.time()


def make_res(n, H):
    m = n - 1
    k = np.arange(1, m + 1)

    def res(v):
        lr = v[:n]; th = v[n:]
        r = np.exp(lr)
        Y = np.arccosh(np.maximum((H + 1 + r * r) / (2 * r), 1.0))
        lf = nc.log_h(n, Y)[:, 1:] + m * lr[:, None]
        M = lf.max(axis=0)
        wgt = np.exp(lf - M[None, :])
        E = (wgt * np.exp(1j * np.outer(th, k))).sum(axis=0) / wgt.sum(axis=0)
        return np.concatenate([E.real, E.imag])
    return res


def is_polygon(lr, th, tol=1e-6):
    n = len(lr)
    if lr.max() - lr.min() > tol:
        return False
    a = np.sort(np.mod(th, 2 * np.pi))
    gaps = np.diff(np.concatenate([a, [a[0] + 2 * np.pi]]))
    return np.abs(gaps - 2 * np.pi / n).max() < tol


print("  n      H    family  starts conv  polygons  non-polygon   min residual of non-converged runs   log10(radius/sqrt(1+H)) range of polygons found")
total_conv = total_poly = 0
for n, starts in ((4, 14), (5, 12), (6, 8)):
    for H in (0.0, 1.0, 100.0, 1e4):
        res = make_res(n, H)
        base = 0.5 * np.log(1 + H)
        for fam in ("tiny", "mid", "far", "mixed", "clust"):
            conv = poly = 0; stall = np.inf; rad = []
            for s in range(starts):
                spread = rng.uniform(-1.0, 1.0, n)
                if fam == "tiny":
                    lr0 = base + np.log(1e-3) + spread
                elif fam == "mid":
                    lr0 = base + spread
                elif fam == "far":
                    lr0 = base + np.log(1e3) + spread
                elif fam == "mixed":
                    lr0 = base + spread + np.where(np.arange(n) % 2 == 0, np.log(1e-2), np.log(1e2))
                else:
                    lr0 = base + spread
                th0 = rng.uniform(0, 2 * np.pi, n)
                if fam == "clust":
                    lr0[1] = lr0[0] + 1e-3 * rng.normal(); th0[1] = th0[0] + 1e-3 * rng.normal()
                sol = least_squares(res, np.concatenate([lr0, th0]), method='trf', xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=600)
                rr = np.abs(sol.fun).max()
                if rr < 1e-10:
                    conv += 1
                    if is_polygon(sol.x[:n], sol.x[n:]):
                        poly += 1
                        rad.append((sol.x[:n].mean() - base) / np.log(10))
                else:
                    stall = min(stall, rr)
            total_conv += conv; total_poly += poly
            rng_txt = f"[{min(rad):+.2f}, {max(rad):+.2f}]" if rad else "-"
            print(f"  {n}  {H:7.0f}  {fam:6s}  {starts:4d}  {conv:4d}  {poly:6d}  {conv - poly:8d}        {stall:.3f}        {rng_txt}")
    print(f"       [elapsed {time.time() - t0:.0f}s]")
print(f"RESULT: {total_conv} converged runs, {total_poly} regular n-gons, {total_conv - total_poly} non-polygon solutions  [total {time.time() - t0:.0f}s]")
