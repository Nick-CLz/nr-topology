"""S7-falsify_g_strata.py -- extra target (g): all shifts at once, and the degenerate strata.

  python3 S7-falsify_g_strata.py <n> [seed]          n in 3..7

Motivation.  Proposition prop:small (a) (n <= 7), Theorem thm:structure and Remark rem:collisions are statements
about ALL shifts H >= 0 and about solutions with repeated points or points at the origin (which are always
critical).  A search at a few fixed H, started from generic configurations, tests neither well.  Here:

Part 1 (generic configurations, random shift per start).  H is drawn for every start (15% H = 0, 70% log-uniform
  in [1e-3, 1e3], 15% uniform in [0, 1.2 X_n/4]); modes: fixed norm and deflated.  This scans the whole parameter
  square of Section 7.2 (shift and norm) for zeros of sigma_mu that are not polygon classes.

Part 2 (degenerate strata).  For every stratum (w, z) -- distinct nonzero points with multiplicities w, and z
  points at the origin, (w, z) != ((1,..,1), 0) -- the solver runs ON the stratum (unknowns: the distinct nonzero
  points; the equations are those of the n-point system), with a random shift per start, at fixed norm.  A
  regular n-gon does not lie on any of these strata, so "converged" here would mean a non-polygonal solution.
  For the two strata of codimension one in the solution count (one double point; one point at the origin) a
  solution could exist at isolated values of H only; the table of min residual per H-bin is printed to show
  that there is no dip.
  Part 2b repeats the strata search at H = 0 exactly (the original conjecture).

Every "converged" end state on a stratum and every suspicious end state of Part 1 would be refined with mpmath.
NUMERICAL EVIDENCE (float).  No absolute path, no user name.
"""
import importlib.util
import math
import os
import sys
import time
from fractions import Fraction

for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_v, '1')

import numpy as np
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('s7lib', os.path.join(HERE, 'S7-falsify_lib.py'))
L = importlib.util.module_from_spec(spec)
spec.loader.exec_module(L)

t0 = time.time()
n = int(sys.argv[1]) if len(sys.argv) > 1 else 4
seed = int(sys.argv[2]) if len(sys.argv) > 2 else 1


def Xn(n_):
    return Fraction(1) if n_ == 3 else Fraction((n_ - 1) * (3 * n_ * n_ - 13 * n_ + 16), 4)


Hlin = max(1.0, 1.2 * float(Xn(n)) / 4)
PER1 = {3: 4000, 4: 4000, 5: 3000, 6: 1800, 7: 1000}[n]
PER2 = {3: 1500, 4: 1200, 5: 800, 6: 450, 7: 260}[n]
BINS = [(-1.0, 0.0)] + [(10.0 ** e, 10.0 ** (e + 1)) for e in range(-3, 3)]


def refine_report(res, w, z):
    """mpmath refinement of suspicious end states (expanded to n points)."""
    nconf = 0
    for (rel, pm, kind, x, H) in sorted(res['suspicious'], key=lambda t_: t_[0])[:20]:
        xe = x if w is None else L.expand_multiset(x, w, n)
        xr, rr = L.mp_refine(n, 1, H + 1, xe, dps=50)
        xc = np.array([complex(v) for v in xr])
        pmr = float(L.polygon_measure(xc)[0])
        if rr < mp.mpf(10) ** (-38) and not (pmr < 1e-9 and bool(L.polygon_geometric(xc, tol=1e-6)[0])):
            nconf += 1
            osc = L.mp_circle_osc(n, H, xr)
            print(f'      !!! NON-POLYGONAL SOLUTION at H={H}: rel {mp.nstr(rr, 3)}, pm {pmr:.3e}, osc {mp.nstr(osc, 3)}\n'
                  f'          x = {list(xc)}')
    return nconf


print(f'target (g), n = {n}, seed {seed}: X_n/4 = {float(Xn(n)) / 4:.4f}; random shifts, linear part up to {Hlin:.3f}')
print('Part 1: generic configurations, random shift per start')
tot1 = dict(starts=0, converged=0, polygons=0, others=0, minrel=np.inf, minfar=np.inf, susp=0, conf=0)
classes = set()
for mode, per in (('slice', PER1), ('deflate', int(0.7 * PER1))):
    res = L.hunt_scan(n, per, 10 * seed + L.MODE_SEED[mode], mode=mode, Hmax_lin=Hlin)
    t = res['total']
    nconf = refine_report(res, None, 0) if res['suspicious'] else 0
    print(f"  [{mode}] starts {t['starts']}, converged {t['converged']}, polygons {t['polygons']}, others {t['others']}, "
          f"min rel.res. of non-polygon end states {t['minrel_np']:.3e} (pm>=0.05: {t['minrel_far']:.3e}), "
          f"suspicious {len(res['suspicious'])}, confirmed non-polygonal {nconf}   ({time.time() - t0:.0f} s)", flush=True)
    for key in ('starts', 'converged', 'polygons', 'others'):
        tot1[key] += t[key]
    tot1['minrel'] = min(tot1['minrel'], t['minrel_np'])
    tot1['minfar'] = min(tot1['minfar'], t['minrel_far'])
    tot1['susp'] += len(res['suspicious'])
    tot1['conf'] += nconf
    classes |= res['classes']
print(f"  TOTAL (g1) n={n}: starts {tot1['starts']}, converged {tot1['converged']}, polygons {tot1['polygons']}, others "
      f"{tot1['others']}, smallest rel.residual among non-polygon end states {tot1['minrel']:.3e} "
      f"(pm>=0.05: {tot1['minfar']:.3e}), confirmed non-polygonal solutions {tot1['conf']}; polygon classes "
      f"{len(classes)} of {math.factorial(n - 1)}")

for part, Hfixed in (('2 (random shift)', None), ('2b (H = 0)', 0.0)):
    print(f'Part {part}: degenerate strata (w = multiplicities of the distinct nonzero points, z = points at 0)')
    tot2 = dict(starts=0, converged=0, minrel=np.inf, conf=0)
    S = L.strata(n)
    codim1 = {}
    for (w, z) in S:
        per = PER2 if Hfixed is None else max(60, PER2 // 2)
        res = L.hunt_scan(n, per, 100 * seed + 7 * len(w) + z, mode='slice', w=w, Hmax_lin=Hlin, Hfixed=Hfixed)
        t = res['total']
        nconf = refine_report(res, w, z) if res['suspicious'] else 0
        b = res['best_np'][0] if res['best_np'] else (float('nan'), 0, '', None, float('nan'))
        tot2['starts'] += t['starts']
        tot2['converged'] += t['converged']
        tot2['minrel'] = min(tot2['minrel'], t['minrel_np'])
        tot2['conf'] += nconf
        flag = '' if t['converged'] == 0 else '   <-- CONVERGED ON A STRATUM'
        if len(w) >= n - 2 or t['converged'] or t['minrel_np'] < 0.2:
            print(f"   w={w}, z={z}: starts {t['starts']}, converged {t['converged']}, min rel.res. {t['minrel_np']:.4f} "
                  f"(at H={b[4]:.4g}){flag}")
        if len(w) == n - 1 and Hfixed is None:
            codim1[(w, z)] = res
    print(f"  TOTAL (g{part.split()[0]}) n={n}: {len(S)} strata, starts {tot2['starts']}, converged {tot2['converged']}, "
          f"smallest rel.residual {tot2['minrel']:.4f}, confirmed non-polygonal solutions {tot2['conf']}   "
          f"({time.time() - t0:.0f} s)", flush=True)
    for (w, z), res in codim1.items():
        row = []
        for (lo, hi) in BINS:
            sel = (res['H_np'] > lo) & (res['H_np'] <= hi) if lo < 0 else (res['H_np'] >= lo) & (res['H_np'] < hi)
            row.append(f"{res['rel_np'][sel].min():.3f}({int(sel.sum())})" if sel.any() else '-')
        print(f'   stratum w={w}, z={z}: min rel.res. per H-bin [H=0 | 1e-3..1e-2 | ... | 1e2..1e3]: ' + ' | '.join(row))
print(f'time {time.time() - t0:.1f} s')
