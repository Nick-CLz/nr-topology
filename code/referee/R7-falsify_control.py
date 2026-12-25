"""R7-falsify_control.py -- referee R7: POSITIVE CONTROL for the multi-start searches of parts (a)-(c).

A search that finds only regular polygons is evidence only if the same search does find non-polygonal zeros when
they exist.  Control problem: the WEIGHTED systems
        sum_j w_j x_j^k g_k(|x_j|^2) = 0,   k = 1..m,        w_j > 0 random (not all equal),
for the three profiles of the paper (S_inf; S_alpha, alpha = 1; NR(H), H = 0 and H = 1).  They are sections of the
same bundle L_1 + ... + L_m over CP^(n-1) (same equivariance), so by thm:index (i) the zeros on a slice of fixed
norm, counted with the sign of the determinant of the intrinsic derivative, must add up to (n-1)!; none of them is a
regular polygon when the weights are generic.

For n = 3, 4, 5 and each profile: 4000 Gaussian starts on the unit sphere (same batched LM, same tolerance 1e-12 as
in parts (a)-(c)); the converged end points are grouped into distinct zeros modulo rotation, and for each distinct
zero the index is computed exactly as in R7-falsify_f_index.py.
Printed: number of distinct zeros, numbers of index +1 / -1, the signed count (expected (n-1)!), and how many of the
zeros are regular polygons (expected 0).  Float64.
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

t0 = time.time()
rng = np.random.default_rng(1618)
NSTART = 4000


def real_basis(V):
    n, m = V.shape
    B = np.empty((2 * n, 2 * m))
    for l in range(m):
        v = V[:, l]
        B[:, 2 * l] = np.concatenate([v.real, v.imag])
        B[:, 2 * l + 1] = np.concatenate([-v.imag, v.real])
    return B


def index_at(n, prof, mult, a):
    V = C.cgauss(rng, (n, n - 1))
    V = V - np.outer(a, np.conj(a) @ V) / (np.conj(a) @ a)
    Qm, _ = np.linalg.qr(V)
    r, J = C.eval_system(C.x_to_z(a)[None, :], prof, mult=mult, relative=False)
    J = J[0]
    sc = np.array([np.linalg.norm(J[2 * k:2 * k + 2]) for k in range(n - 1)])
    M = (J / np.repeat(sc, 2)[:, None]) @ real_basis(Qm)
    s, ld = np.linalg.slogdet(M)
    return int(s), np.linalg.svd(M, compute_uv=False)[-1]


print(f"{'system':>22s} {'n':>3s} {'starts':>7s} {'conv':>6s} {'distinct zeros':>15s} {'index +1':>9s} {'index -1':>9s} {'signed count':>13s}"
      f" {'(n-1)!':>7s} {'polygons':>9s} {'min sing. value':>16s}")
all_ok = True
for n in (3, 4, 5):
    m = n - 1
    systems = [('weighted S_inf', (0.0, 0.0, 1.0)), ('weighted S_1 (rho=1)', (0.0, 0.5, 0.5)),
               ('weighted S_1 (rho=3)', (0.0, 0.1, 0.9)), ('weighted NR(0) (rho=1)', (1.0, 0.5, 0.5)),
               ('weighted NR(0) (rho=2)', (1.0, 0.2, 0.8)), ('weighted NR(1) (rho=2)', (0.5, 1 / 3, 2 / 3))]
    for name, (eps, p, q) in systems:
        w = np.exp(rng.uniform(-0.7, 0.7, n))
        prof = C.prof_family(n, eps, p, q)
        fun = lambda z, prof=prof, w=w: C.eval_system(z, prof, mult=w, sphere=True, relative=True)
        a0 = C.normalise(C.starts(rng, n, NSTART, 'gauss'))
        a, c, nit = C.solve_batch(fun, a0, maxit=600)
        rel = C.rel_residual(a, prof, w)
        conv = np.isfinite(rel) & (rel < 1e-12)
        sols = a[conv]
        # canonical representative modulo rotation: make the component of largest modulus real positive
        keys = {}
        for s_ in sols:
            j = int(np.argmax(np.abs(s_)))
            cnn = s_ * np.exp(-1j * np.angle(s_[j]))
            key = tuple(np.round(np.concatenate([cnn.real, cnn.imag]), 6))
            keys.setdefault(key, cnn)
        # merge keys that differ only by rounding
        reps = []
        for cnn in keys.values():
            if not any(np.abs(cnn - r_).max() < 1e-5 for r_ in reps):
                reps.append(cnn)
        plus = minus = 0
        smin = np.inf
        npoly = 0
        for r_ in reps:
            sgn, sv = index_at(n, prof, w, r_)
            plus += sgn > 0
            minus += sgn < 0
            smin = min(smin, sv)
            npoly += int(C.is_regular_polygon(r_[None, :])[0])
        ok = (plus - minus == math.factorial(m)) and npoly == 0
        all_ok &= ok
        print(f"{name:>22s} {n:3d} {NSTART:7d} {conv.sum():6d} {len(reps):15d} {plus:9d} {minus:9d} {plus - minus:13d}"
              f" {math.factorial(m):7d} {npoly:9d} {smin:16.3e}")
print(f"\ncontrol {'PASSED' if all_ok else 'NOT as expected'}: the search finds non-polygonal zeros when they exist, and their signed count"
      f" equals (n-1)! in every case: {all_ok}")
print(f"total time {time.time() - t0:.1f}s")
