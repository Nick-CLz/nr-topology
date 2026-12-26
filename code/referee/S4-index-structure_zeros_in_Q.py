"""S4-index-structure_zeros_in_Q.py -- Theorem thm:index (i)-(iii) for the REWRITTEN one-chart family Phi(.;eps,s):
all zeros of sigma_mu on CP^{n-1} found by multi-start, for mu in the closed square Q (n = 3, 4: interior, the four
sides, the four corners; n = 5: three points with s > 0).

Expected (thm:index, and prop:small(a) for these n): exactly the (n-1)! polygon classes, each a nondegenerate zero of
index +1; total index (n-1)! = Euler number; N_mu empty.
Float only; a multi-start search cannot certify that no zero was missed (a missed polygon class would show up as a
total below (n-1)!; a non-polygonal zero would be reported).
"""
import importlib.util
import os
import sys
import time
from math import factorial

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
_s = importlib.util.spec_from_file_location('s4lib', os.path.join(HERE, 'S4-index-structure_lib.py'))
L = importlib.util.module_from_spec(_s)
_s.loader.exec_module(L)

t0 = time.time()
rng = np.random.default_rng(909)
ok_all = True


def check(name, cond):
    global ok_all
    ok_all &= bool(cond)
    print(('PASS ' if cond else 'FAIL ') + name)


plan = {
    3: ([(0, 0), (0, 1), (1, 0), (1, 1), (0.5, 0), (0.5, 1), (0, 0.5), (1, 0.5), (0.4, 0.6), (1, 0.05), (1, 0.95)], 120),
    4: ([(0, 0), (0, 1), (1, 0), (1, 1), (0.5, 0), (0.5, 1), (0, 0.5), (1, 0.5), (0.4, 0.6), (1, 0.05), (1, 0.95)], 260),
    # n = 5: the side s = 0 (S_inf) is avoided here, because the least-squares search converges very slowly there
    # (the system vanishes to high order at a_j = 0); that side is Theorem thm:A.
    5: ([(1, 0.5), (0.3, 0.7), (1, 0.1)], 900),
}
for n, (mus, tries) in plan.items():
    for (eps, s) in mus:
        par = L.params_Phi(eps, s)
        zs = L.find_zeros(n, par, tries, rng)
        npoly = 0
        nnon = 0
        signs = []
        mincond = 1.0
        for a in zs:
            D = L.intrinsic_matrix_np(a, par)
            sv = np.linalg.svd(D, compute_uv=False)
            mincond = min(mincond, sv[-1] / sv[0])
            signs.append(int(np.sign(np.linalg.det(D))))
            if L.poly_defect(a) < 1e-7:
                npoly += 1
            else:
                nnon += 1
        good = (npoly == factorial(n - 1) and nnon == 0 and all(q == 1 for q in signs))
        check('n=%d (eps,s)=(%g,%g): %d zeros = %d polygon classes + %d others; indices all +1: %s; total %+d; min cond %.1e  [%.0fs]'
              % (n, eps, s, len(zs), npoly, nnon, all(q == 1 for q in signs), sum(signs), mincond, time.time() - t0), good)

print('ALL PASS' if ok_all else 'SOME FAILED', '(float, multi-start; %.1f s)' % (time.time() - t0))
sys.exit(0 if ok_all else 1)
