"""R7-falsify_b_Salpha.py -- referee R7, part (b): numerical attack on Theorem thm:B (large-shift limit).

Statement attacked:  for alpha > 0 every solution x in C^n \\ {0} of
        S_alpha:   sum_j x_j^k (alpha + |x_j|^2)^(m-k) = 0,   k = 1..m = n-1
is a regular n-gon centred at 0 (multiset form).  Here alpha = 1 (other alpha are equivalent by scaling; a few
other values are run as a consistency check with --alphas).

For each n (default 3 4 5 6 7), float64 unless marked mpmath; see attack_system in R7-falsify_common.py:
  A1 slices of fixed norm rho = 10^U(-3,3): square system on the unit sphere (family eq:Ffamily, side eps = 0),
     LM on relative residuals from 12 families of starts; A2 the same starts with the norm left free (LM on the
     2n-2 equations in the original coordinates).  Converged (max_k |E_k|/S_k < 1e-12, evaluated with the direct
     formula of S_alpha) end points are classified regular n-gon / other.
  B  strata: every multiplicity pattern / number of points pinned at 0 (all norms): smallest residual found.
  C  deflation by the power-sum distance from the polygons.
  D  scipy cross-checks (MINPACK lm on the square slice system; trf on the raw system).
  E  mpmath re-polish (50 digits).

usage: python3 R7-falsify_b_Salpha.py [n ...] [--scale f] [--alphas a1,a2,...]
"""
import os
import sys
import time

for _v in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'):
    os.environ.setdefault(_v, '1')          # many tiny matrices: BLAS threads only add contention
import importlib.util

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('r7common', os.path.join(HERE, 'R7-falsify_common.py'))
C = importlib.util.module_from_spec(spec)
spec.loader.exec_module(C)

args = sys.argv[1:]
scale = 1.0
alphas = [1.0]
if '--scale' in args:
    i = args.index('--scale')
    scale = float(args[i + 1])
    del args[i:i + 2]
if '--alphas' in args:
    i = args.index('--alphas')
    alphas = [float(v) for v in args[i + 1].split(',')]
    del args[i:i + 2]
NS = [int(a) for a in args] or [3, 4, 5, 6, 7]

t0 = time.time()
anoms = []
summary = []
for n in NS:
    for alpha in alphas:
        rng = np.random.default_rng(8000 + n + int(1000 * alpha))
        label = f"S_alpha(alpha={alpha:g})"
        out = C.attack_system(n, label, C.prof_Salpha(n, alpha), C.slice_par_Salpha(alpha), np.sqrt(alpha), rng,
                              scale=scale, mp_kind='Salpha', mp_par=alpha)
        anoms += out['anomalies']
        summary.append((n, alpha, out['starts'], out['conv'], out['poly'], out['other'], len(out['classes']),
                        out.get('strata_min', float('nan')), out.get('psi_min', float('nan'))))
        print(f"   [n={n} alpha={alpha:g} done, elapsed {time.time() - t0:.1f}s]")

print("\n================ summary (generic multi-start A1+A2) ================")
print(f"{'n':>3s} {'alpha':>7s} {'starts':>7s} {'conv':>7s} {'n-gons':>7s} {'other':>6s} {'classes':>8s} {'strata min':>11s} {'min psi':>8s}")
for s in summary:
    print(f"{s[0]:3d} {s[1]:7g} {s[2]:7d} {s[3]:7d} {s[4]:7d} {s[5]:6d} {s[6]:8d} {s[7]:11.4f} {s[8]:8.4f}")
C.report_anomalies(anoms, lambda lab: ('Salpha', float(lab.split('=')[1].rstrip(')'))))
print(f"total time {time.time() - t0:.1f}s")
