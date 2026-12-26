"""S7-falsify_c_small.py -- target (c): Proposition prop:small (a), n = 5, 6, 7.

  python3 S7-falsify_c_small.py <n> [seed]          n in {5, 6, 7} (3 and 4 are accepted as well)

For H in {0, 0.01, 0.3, 1, 3}: search for solutions x != 0 of the shifted system eq:Ek that are not regular
n-gons, with the hunter's own solver (S7-falsify_lib.py) in three modes (free / fixed norm / deflated) and from
nine kinds of starts (Gaussian, very unequal moduli, clusters, exactly repeated points, points exactly at 0,
perturbed polygons, (n-1)-gon plus a point, conjugation-symmetric, one or two far points).
A hit would contradict Proposition prop:small (a) (and the announced results of the two preprints); every
suspicious end state is therefore refined with mpmath at 50 digits and tested against the definition of the
problem before it is reported.
Output per (n, H, mode): starts, converged, polygons, others, smallest relative residual among the end states
that are not polygons.                                                             NUMERICAL EVIDENCE (float).
No absolute path, no user name.
"""
import importlib.util
import math
import os
import sys
import time

for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_v, '1')

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('s7lib', os.path.join(HERE, 'S7-falsify_lib.py'))
L = importlib.util.module_from_spec(spec)
spec.loader.exec_module(L)

t0 = time.time()
n = int(sys.argv[1]) if len(sys.argv) > 1 else 5
seed = int(sys.argv[2]) if len(sys.argv) > 2 else 1
PER = {3: dict(free=1500, slice=1500, deflate=1000), 4: dict(free=1500, slice=1500, deflate=1000),
       5: dict(free=1500, slice=1500, deflate=1000), 6: dict(free=900, slice=900, deflate=600),
       7: dict(free=550, slice=550, deflate=350)}[n]
print(f'target (c), n = {n}, seed {seed}; starts per kind: {PER}')
grand = L.new_totals()
classes = set()
for H in (0.0, 0.01, 0.3, 1.0, 3.0):
    acc = L.full_hunt(f'n={n} H={H}', n, 1.0, H + 1.0, math.sqrt(1 + H), PER, 100 * seed + int(round(1000 * H)) % 97,
                      H=H)
    print('  ' + L.fmt_acc(f'(c) n={n} H={H}', acc) + f"; polygon classes reached {len(acc['classes'])} of "
          f'{math.factorial(n - 1)}   ({time.time() - t0:.0f} s)', flush=True)
    for key in ('starts', 'converged', 'polygons', 'others', 'suspicious', 'confirmed_nonpolygon'):
        grand[key] += acc[key]
    grand['minrel_np'] = min(grand['minrel_np'], acc['minrel_np'])
    grand['minrel_far'] = min(grand['minrel_far'], acc['minrel_far'])
    classes |= acc['classes']
print(L.fmt_acc(f'(c) n={n}, all five H, seed {seed}', grand) + f'; polygon classes reached {len(classes)} of '
      f'{math.factorial(n - 1)}')
print(f'time {time.time() - t0:.1f} s')
