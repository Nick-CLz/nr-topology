"""R5-index-structure_negH_zeros.py  --  referee side check for Section 9 (sec:degree).

FLOAT64 ONLY (numerical evidence).  Observation of the referee: the proof of Theorem thm:index uses only that the
radial profiles g_k(t) = sum_b gamma_{k,b} kappa^b t^b (delta+t)^(m-2b-k) have nonnegative coefficients, i.e. only
kappa >= 0 and delta >= 0, NOT eps = kappa/delta <= 1.  So (i)-(iii) hold verbatim for every (kappa, delta) in the
closed quadrant, i.e. also for shifts -1 <= H < 0 (H + 1 = delta/kappa).  This script looks for zeros of the
section a -> F(a; kappa, delta) on CP^{n-1} in that extended region (where the paper proves no rigidity) in order
to see whether non-polygonal zeros occur there; if they did, they would have to have total index 0.

Result of the run recorded in the report: for n = 4 and n = 5 and all parameter points below only the (n-1)!
polygon classes were found, each of index +1 (so the signed count is (n-1)!, as it must be).

Run:  python3 R5-index-structure_negH_zeros.py     (about 1-2 minutes)
"""
import importlib.util
import itertools
import math
import os
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("r5_zero_count", os.path.join(HERE, "R5-index-structure_zero_count.py"))
zc = importlib.util.module_from_spec(spec)
spec.loader.exec_module(zc)            # defines Section, report, ... ; its experiments run only under __main__

T0 = time.time()
print("== zeros of a -> F(a; kappa, delta) for kappa > delta, i.e. -1 <= H = delta/kappa - 1 < 0 ==")
for n, nstart, params in (
        (4, 1000, ((1.0, 0.0), (1.0, 0.01), (1.0, 0.1), (1.0, 0.5), (10.0, 0.0), (10.0, 1.0), (100.0, 1.0), (0.1, 0.0), (1000.0, 0.0))),
        (5, 1200, ((1.0, 0.0), (1.0, 0.1), (10.0, 1.0), (1000.0, 0.0)))):
    R = 1 / math.sqrt(n)
    base = R * np.exp(2j * np.pi * np.arange(n) / n)
    seeds = [base[[0] + list(p)] for p in itertools.permutations(range(1, n))]
    for kappa, delta in params:
        zc.report(f"n={n} kappa={kappa} delta={delta} (H={delta / kappa - 1:.3f})", zc.Section(n, 'F', kappa, delta),
                  nstart, math.factorial(n - 1), seeds=seeds)
    print(f"      [t={time.time() - T0:.0f}s]", flush=True)
print(f"total time {time.time() - T0:.0f}s")
