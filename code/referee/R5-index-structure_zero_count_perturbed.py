"""R5-index-structure_zero_count_perturbed.py  --  referee check for Section 9 (sec:degree): Euler number with
zeros of BOTH signs, and the symmetry remark after Theorem thm:index.

FLOAT64 ONLY (numerical evidence, not proof).  Uses the multi-start Newton solver on CP^{n-1} of
R5-index-structure_zero_count.py (imported by path; its own experiments are not run).

 (c) weighted sections sum_j w_j a_j^k g_k(|a_j|^2) (w_j > 0 real, not all equal) for n = 3, 4: sections of the same
     bundle L_1 + ... + L_m; the signed count of zeros must be (n-1)!; conjugation maps zeros to zeros of the same index.
 (d) sections perturbed by non-holomorphic equivariant terms c * sum_j v_kj a_j^{k+1} conj(a_{j+1}) (real v):
     zeros of index -1 do appear for large c (n = 3 and n = 4); the signed count must still be (n-1)!, and conjugate
     zeros must have equal index (this tests the remark for m even and m odd with indices of both signs).

Completeness of the list of zeros is NOT guaranteed by the method; "min hits/zero" (how often the rarest zero was
found) is printed as an indication.

Run:  python3 R5-index-structure_zero_count_perturbed.py     (about 1-2 minutes)
"""
import importlib.util
import math
import os
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("r5_zero_count", os.path.join(HERE, "R5-index-structure_zero_count.py"))
zc = importlib.util.module_from_spec(spec)
spec.loader.exec_module(zc)            # defines Section, report, rng, ... ; its experiments run only under __main__

T0 = time.time()
# ---------------------------------------------------------------------------------------------------------------
print("== (c) weighted sections (real positive weights): same bundle, signed count must be (n-1)! ==")
for n, nstart in ((3, 800), (4, 2000)):
    ex = math.factorial(n - 1)
    for trial in range(2):
        w = zc.rng.uniform(0.4, 2.5, n)
        for kind, p1, p2, lab in (('F', 0.0, 0.0, "S_inf"), ('F', 1.0, 1.0, "H=0, delta=1"), ('F', 0.6, 3.0, "eps=0.2, delta=3")):
            zc.report(f"n={n} w={np.round(w, 2)} {lab}", zc.Section(n, kind, p1, p2, w=w), nstart, ex, check_conj=True)
    print(f"      [t={time.time()-T0:.0f}s]", flush=True)

# ---------------------------------------------------------------------------------------------------------------
print("== (d) non-holomorphic perturbations c * sum_j v_kj a_j^{k+1} conj(a_{j+1}): signed count must be (n-1)! ==")
for n, nstart, cs in ((3, 2500, (1.0, 12.0, 40.0)), (4, 2500, (15.0, 40.0))):
    ex = math.factorial(n - 1)
    v = zc.rng.uniform(-1, 1, (n - 1, n))
    for c in cs:
        zc.report(f"n={n} H=0, delta=1, c={c}", zc.Section(n, 'F', 1.0, 1.0, c=c, v=v), nstart, ex, check_conj=True)
    print(f"      [t={time.time()-T0:.0f}s]", flush=True)
print(f"total time {time.time()-T0:.0f}s")
