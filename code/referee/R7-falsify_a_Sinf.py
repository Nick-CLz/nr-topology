"""R7-falsify_a_Sinf.py -- referee R7, part (a): numerical attack on Theorem thm:A (rigidity at infinity).

Statement attacked:  every solution a in C^n \\ {0} of
        S_inf:   sum_j a_j^k |a_j|^(2(m-k)) = 0,   k = 1..m = n-1        (2n-2 real equations, 2n real unknowns)
is a regular n-gon centred at 0 (multiset form: repeated points and points at 0 are allowed).

What is done, for each n given on the command line (default 3 4 5 6 7); all float64 unless marked mpmath:
  A  generic multi-start: Levenberg-Marquardt (own batched implementation) on the RELATIVE residuals
     r_k = E_k / sum_j |a_j|^(2m-k)  plus the normalisation |a|^2 = 1, from 12 families of starts
     (Gaussian, moduli spread over 3 and 6 decades, clusters, nearly repeated points, exactly repeated points,
     points exactly at 0, points very near 0, C_d-symmetric rings, conjugation-symmetric, perturbed polygons,
     regular n'-gons with extra points).  A run is CONVERGED if max_k |r_k| < 1e-12 after Gauss-Newton polishing.
     Every converged end point is classified  regular n-gon / other.
  B  strata: for every multiplicity pattern (mu_1 >= ... >= mu_p), sum mu_i = n' <= n, other than (1^n)
     (p distinct nonzero points with multiplicities mu_i, and n - n' points at 0) the same LM minimises the
     relative residual of  sum_i mu_i a_i^k |a_i|^(2(m-k)) = 0, k = 1..m,  over the p points; the smallest
     residual found is reported.  thm:A says: no zero in any of these strata.
  C  deflation: minimise |r| / P, P = power-sum distance from the regular n-gons (zero exactly at the polygons);
     a non-polygonal solution would show up as a value 0.
  D  cross-check with independent solvers: D1 scipy/MINPACK (method lm) on the square system (relative residuals,
     |a| = 1, phase gauge); D2 scipy trf on the raw, un-normalised system, whose end points are classified
     zero (collapse to the trivial solution) / regular n-gon / other / not converged.
  E  mpmath: every 'other' is re-polished with 50 digits (none expected); 3 converged polygons per n are
     re-polished to confirm the pipeline (residual and polygon defect < 1e-40).

usage: python3 R7-falsify_a_Sinf.py [n ...] [--scale f]      (f multiplies the numbers of starts; default 1)
"""
import os
import sys
import time

for _v in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'):
    os.environ.setdefault(_v, '1')          # many tiny matrices: BLAS threads only add contention
import math
import importlib.util

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('r7common', os.path.join(HERE, 'R7-falsify_common.py'))
C = importlib.util.module_from_spec(spec)
spec.loader.exec_module(C)

args = sys.argv[1:]
scale = 1.0
if '--scale' in args:
    i = args.index('--scale')
    scale = float(args[i + 1])
    del args[i:i + 2]
NS = [int(a) for a in args] or [3, 4, 5, 6, 7]

KINDS = {'gauss': 6000, 'unequal3': 3000, 'unequal6': 2000, 'cluster': 2000, 'nearrep': 2000, 'rep': 2000,
         'zero': 2000, 'nearzero': 2000, 'rings': 2000, 'conj': 2000, 'nearpoly': 500, 'subpoly': 2000}
TOL = 1e-12
t_start = time.time()
anomalies = []

for n in NS:
    m = n - 1
    rng = np.random.default_rng(7000 + n)
    prof = C.prof_Sinf(n)
    fun = lambda z, prof=prof: C.eval_system(z, prof, sphere=True, relative=True)
    print(f"\n================ S_inf, n = {n}  ((n-1)! = {math.factorial(m)} labelled polygon classes) ================")
    # ---------------------------------------------------------------- A
    print("A  generic multi-start (LM on relative residual + |a|=1; converged: max_k|r_k| < 1e-12)")
    print(f"   {'starts':10s} {'N':>6s} {'conv':>6s} {'n-gon':>6s} {'other':>6s} {'notconv':>8s} {'min rel(notconv)':>17s}"
          f" {'max defect(n-gon)':>18s} {'median it':>9s}")
    classes = set()
    tot = dict(N=0, conv=0, poly=0, other=0)
    samples = []
    worst_nc = []
    for kind, B0 in KINDS.items():
        B = max(50, int(B0 * scale))
        x0 = C.normalise(C.starts(rng, n, B, kind))
        x, c, nit = C.solve_batch(fun, x0, maxit=600)
        rel = C.rel_residual(x, prof)
        conv, poly, other = C.summarise(x, rel, TOL)
        nc = ~conv
        for xx in x[poly]:
            classes.add(C.polygon_class(xx))
        dmax = C.polygon_defect(x[poly]).max() if poly.any() else float('nan')
        mn = rel[nc].min() if nc.any() else float('nan')
        print(f"   {kind:10s} {B:6d} {conv.sum():6d} {poly.sum():6d} {other.sum():6d} {nc.sum():8d} {mn:17.3e}"
              f" {dmax:18.2e} {int(np.median(nit)):9d}")
        tot['N'] += B
        tot['conv'] += int(conv.sum())
        tot['poly'] += int(poly.sum())
        tot['other'] += int(other.sum())
        for xx in x[other]:
            anomalies.append(('A', n, kind, xx.copy()))
        if poly.any() and len(samples) < 3:
            samples.append(x[poly][0].copy())
        if nc.any():
            j = np.argmin(np.where(nc, rel, np.inf))
            worst_nc.append((rel[j], kind, x[j].copy()))
    print(f"   TOTAL n={n}: starts {tot['N']}, converged {tot['conv']}, regular n-gons {tot['poly']}, OTHER {tot['other']};"
          f" distinct labelled polygon classes reached: {len(classes)} of {math.factorial(m)}")
    worst_nc.sort(key=lambda t: t[0])
    if worst_nc:
        rl, kd, xx = worst_nc[0]
        print(f"   smallest relative residual among non-converged runs: {rl:.3e} (start family {kd});"
              f" its polygon defect {C.polygon_defect(xx[None, :])[0]:.3e}, moduli {np.sort(np.abs(xx))}")
    # ---------------------------------------------------------------- B
    print("B  strata with repeated points / points at 0 (min over starts of max_k|r_k|; thm:A: must stay > 0)")
    Bs = max(50, int(600 * scale))
    gmin = (np.inf, None)
    lines = []
    for nprime in range(1, n + 1):
        for part in C.partitions(nprime):
            if nprime == n and len(part) == n:
                continue
            p = len(part)
            mult = np.zeros(n)
            mult[:p] = part
            if p == 1:
                best = 1.0
            else:
                x0 = np.zeros((Bs, n), complex)
                half = Bs // 2
                x0[:half, :p] = C.cgauss(rng, (half, p))
                x0[half:, :p] = 10.0 ** rng.uniform(-2, 0, (Bs - half, p)) * np.exp(2j * np.pi * rng.uniform(size=(Bs - half, p)))
                x0 = C.normalise(x0, mult)
                f = lambda z, prof=prof, mult=mult: C.eval_system(z, prof, mult=mult, sphere=True, relative=True)
                x, c, nit = C.solve_batch(f, x0, maxit=400)
                rel = C.rel_residual(x, prof, mult)
                rel = rel[np.isfinite(rel)]
                best = rel.min()
                if best < TOL:
                    anomalies.append(('B', n, part, x[np.argmin(C.rel_residual(x, prof, mult))].copy()))
            lines.append((best, part, n - nprime))
            if best < gmin[0]:
                gmin = (best, (part, n - nprime))
    lines.sort(key=lambda t: t[0])
    print(f"   {len(lines)} strata, {Bs} starts each. Smallest minima (multiplicities; number of points at 0):")
    for best, part, nz in lines[:6]:
        print(f"      min max_k|r_k| = {best:.4f}   mult {part}  zeros {nz}")
    print(f"   overall minimum over all strata: {gmin[0]:.4f} at {gmin[1]}")
    # ---------------------------------------------------------------- C
    print("C  deflated minimisation of psi = |r|_2 / P (P = power-sum distance from the regular n-gons)")
    fd = lambda z, prof=prof: C.eval_deflated(z, prof, sphere=True)
    Bd = max(50, int(1500 * scale))
    psi_all = []
    dfc_all = []
    for kind in ('gauss', 'unequal3', 'cluster', 'conj'):
        x0 = C.normalise(C.starts(rng, n, Bd, kind))
        z, c, nit = C.lm_batch(fd, C.x_to_z(x0), maxit=300)
        x = C.z_to_x(z)
        with np.errstate(all='ignore'):
            R, _ = C.eval_deflated(z, prof, sphere=False)
        psi = np.sqrt((R ** 2).sum(1))
        good = np.isfinite(psi)
        psi_all.append(psi[good])
        dfc_all.append(C.polygon_defect(x[good]))
    psi_all = np.concatenate(psi_all)
    dfc_all = np.concatenate(dfc_all)
    far = dfc_all > 1e-3
    print(f"   {psi_all.size} runs: min psi = {psi_all.min():.4f}, 1% quantile {np.quantile(psi_all, 0.01):.4f},"
          f" median {np.median(psi_all):.4f}; runs ending away from the polygons (defect > 1e-3): {far.sum()},"
          f" their min psi = {psi_all[far].min() if far.any() else float('nan'):.4f}")
    if psi_all.min() < 1e-6:
        anomalies.append(('C', n, 'deflated psi', psi_all.min()))
    # ---------------------------------------------------------------- D
    from scipy.optimize import least_squares
    Bq = max(20, int(150 * scale))
    x0 = C.normalise(np.concatenate([C.starts(rng, n, Bq, 'gauss'), C.starts(rng, n, Bq, 'unequal3')]))
    # D1: MINPACK (method lm) on the square system: relative residuals, |a|^2 = 1, phase gauge
    cnt = dict(poly=0, other=0, notconv=0)
    for xx0 in x0:
        g0 = np.concatenate([-xx0.imag, xx0.real])            # d/dz of Im sum conj(x0_j) x_j

        def sq(zz, g0=g0):
            r, J = C.eval_system(zz[None, :], prof, sphere=True, relative=True)
            return np.concatenate([r[0], [g0 @ zz]])

        def sqjac(zz, g0=g0):
            r, J = C.eval_system(zz[None, :], prof, sphere=True, relative=True)
            return np.vstack([J[0], g0[None, :]])
        sol = least_squares(sq, C.x_to_z(xx0), jac=sqjac, method='lm', xtol=1e-15, ftol=1e-15, gtol=1e-15,
                            max_nfev=2000)
        xx = C.z_to_x(sol.x)
        rl = C.rel_residual(xx[None, :], prof)[0]
        if np.isfinite(rl) and rl < TOL:
            if C.is_regular_polygon(xx[None, :])[0]:
                cnt['poly'] += 1
            else:
                cnt['other'] += 1
                anomalies.append(('D1', n, 'scipy-lm', xx.copy()))
        else:
            cnt['notconv'] += 1
    print(f"D1 scipy/MINPACK lm on the square system (relative residuals, |a|=1, phase gauge), {len(x0)} starts:"
          f" regular n-gon {cnt['poly']}, other {cnt['other']}, not converged {cnt['notconv']}")
    # D2: trf on the raw, un-normalised system (the trivial solution a = 0 is an attractor here)
    cnt = dict(zero=0, poly=0, other=0, notconv=0)

    def raw(zz):
        r, J = C.eval_system(zz[None, :], prof, relative=False)
        return r[0]

    def rawjac(zz):
        r, J = C.eval_system(zz[None, :], prof, relative=False)
        return J[0]
    for xx0 in x0:
        sol = least_squares(raw, C.x_to_z(xx0), jac=rawjac, method='trf', xtol=1e-15, ftol=1e-15, gtol=1e-15,
                            max_nfev=3000)
        xx = C.z_to_x(sol.x)
        rl = C.rel_residual(xx[None, :], prof)[0]
        if np.isfinite(rl) and rl < TOL:
            if C.is_regular_polygon(xx[None, :])[0]:
                cnt['poly'] += 1
            else:
                cnt['other'] += 1
                anomalies.append(('D2', n, 'scipy-trf', xx.copy()))
        elif np.linalg.norm(xx) < 1e-2:
            cnt['zero'] += 1
        else:
            cnt['notconv'] += 1
    print(f"D2 scipy trf on the raw un-normalised system, {len(x0)} starts with |a|=1: regular n-gon {cnt['poly']},"
          f" zero (collapsed to |a|<1e-2 with relative residual >= 1e-12) {cnt['zero']}, other {cnt['other']},"
          f" not converged {cnt['notconv']}")
    # ---------------------------------------------------------------- E
    import mpmath as mp
    out = []
    for xx in samples:
        xs, rel, it, last = C.mp_polish(xx, 'Sinf', None, dps=50)
        out.append(f"res {mp.nstr(rel, 3)} defect {mp.nstr(C.mp_polygon_defect(xs, 50), 3)}")
    print("E  mpmath (50 digits) re-polish of converged polygons: " + "; ".join(out))
    print(f"   [n={n} done, elapsed {time.time() - t_start:.1f}s]")

print("\n================ anomalies ================")
if not anomalies:
    print("none: no converged solution other than regular n-gons; no stratum minimum below 1e-12.")
else:
    import mpmath as mp
    for a in anomalies:
        print(a[:3])
        if isinstance(a[3], np.ndarray):
            xx = a[3]
            print("   x =", xx)
            try:
                xs, rel, it, last = C.mp_polish(xx, 'Sinf', None, dps=50)
                print("   mp polish: residual", mp.nstr(rel, 5), "defect", mp.nstr(C.mp_polygon_defect(xs, 50), 5),
                      "last step", mp.nstr(last, 3))
            except Exception as e:      # noqa: BLE001
                print("   mp polish failed:", repr(e))
print(f"total time {time.time() - t_start:.1f}s")
