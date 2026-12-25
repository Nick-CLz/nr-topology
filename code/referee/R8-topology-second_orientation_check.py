"""R8-topology-second_orientation_check.py

FLOAT (float64) check of an observation made in the referee report R8 about what "index" means in thm:index.

Setting: an S^1-equivariant C^1 map E : C^n -> C^m (m = n-1, E_k(e^{it} x) = e^{ikt} E_k(x)), and a zero x with
rank_R dE(x) = 2n-2.  Then K = ker dE(x) is a 2-plane containing i x; the zero set near x is a surface (the
rotation orbit times a curve).  K carries a canonical orientation:  or(K) + or(T) = or(C^n), where T is any
complement of K, oriented by pulling back the complex orientation of C^m through dE(x)|_T.

CLAIM (referee): let v in K be such that (v, i x) is a positively oriented basis of K.  Then the index of the zero
[x/|x|] of the section defined by E on the sphere of radius |x| (thm:index: sign of det of dE(x) restricted to
(C x)^perp, complex orientations) equals  sign <v, x>_R  = sign of d|x|^2 (v).
In words: the index in a norm slice is the sign of the derivative of the norm along the canonically oriented
solution curve; it is undefined exactly at the turning points of the norm (thm:structure (iv)).

Tested on the zeros (of both signs) of the perturbed test sections of R8-topology-second_zero_search.py, which
are restrictions to the unit sphere of equivariant polynomial maps on C^n, and on polygons of the paper's family.
"""
import os, sys, importlib.util
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_v, '1')
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('r8common', os.path.join(HERE, 'R8-topology-second_common.py'))
C = importlib.util.module_from_spec(spec); spec.loader.exec_module(C)
src = open(os.path.join(HERE, 'R8-topology-second_zero_search.py')).read().split("t0 = time.time()")[0]
ns = {'__file__': os.path.join(HERE, 'R8-topology-second_zero_search.py'), '__name__': 'r8zs'}
exec(compile(src, 'r8zs', 'exec'), ns)
Sec, find_zeros = ns['Sec'], ns['find_zeros']


def realvec(z):
    v = np.empty(2 * len(z)); v[0::2] = z.real; v[1::2] = z.imag
    return v


def check_zero(sec, x):
    """returns (index in the norm slice, sign predicted by the claim, smallest relevant singular value ratio)."""
    n = sec.n; m = sec.m
    _, A, B = sec.eval(x[None, :])
    J = C.real_jacobian(A[0], B[0])                       # 2m x 2n, complex-oriented coordinates on both sides
    U, sv, Vt = np.linalg.svd(J)
    K = Vt[2 * m:]                                        # orthonormal basis of ker J (2 vectors), rows
    T = Vt[:2 * m]                                        # orthonormal basis of the complement
    ix = realvec(1j * x); xr = realvec(x)
    assert np.linalg.norm(J @ ix) < 1e-8 * sv[0] * np.linalg.norm(ix)
    # v = unit vector of K orthogonal to i x
    e1 = ix / np.linalg.norm(ix)
    coords = K @ e1                                       # e1 in the basis K (e1 lies in K)
    v = K.T @ np.array([-coords[1], coords[0]])
    s_T = np.sign(np.linalg.det(J @ T.T))                 # orientation of T pulled back from C^m
    o = np.sign(np.linalg.det(np.vstack([v, ix, T]))) * s_T   # +1 iff (v, i x) is a positive basis of K
    v = o * v                                             # now (v, i x) is positively oriented
    pred = int(np.sign(v @ xr))
    M = sec.intrinsic(x)
    ind = int(np.sign(np.linalg.det(M)))
    return ind, pred, sv[2 * m - 1] / sv[0]


rng = np.random.default_rng(99)
ok = True
tot = {1: 0, -1: 0}
# (a) polygons of the paper's family
for n in (2, 3, 4, 5, 6):
    m = n - 1
    kk = np.arange(1, m + 1.0)
    for (e, d) in ((1.0, 1.0), (0.3, 0.05), (0.0, 0.4), (0.6, 0.0), (1.0, 30.0)):
        sec = Sec(n, C.profile_F(m, e * d, d), rowscale=(1 + d) ** (-(m - kk)))
        a = C.polygon(n, rng.permutation(n), rng.uniform(0, 6.28))
        ind, pred, gap = check_zero(sec, a)
        ok &= (ind == 1) and (pred == 1)
print(f"(a) polygons of the paper's family: index = predicted sign = +1 in all cases: {ok}")
# (b) zeros of both signs of generic equivariant maps
for n, starts in ((3, 1500), (4, 6000)):
    m = n - 1
    for c in (6.0, 20.0):
        for rep in range(2):
            W = rng.normal(size=(m, n)) + 1j * rng.normal(size=(m, n))
            V = rng.normal(size=(m, n, n)) + 1j * rng.normal(size=(m, n, n))
            sec = Sec(n, C.profile_F(m, 0.7, 0.8), W=W, V=V, c=c)
            zs, _ = find_zeros(sec, starts, rng)
            res = [check_zero(sec, z) for z in zs]
            agree = all(r[0] == r[1] for r in res)
            npos = sum(r[0] == 1 for r in res); nneg = sum(r[0] == -1 for r in res)
            tot[1] += npos; tot[-1] += nneg
            print(f"(b) n={n}, c={c}: {len(zs)} zeros (+1: {npos}, -1: {nneg}); index == sign of d|x|^2 along the "
                  f"canonically oriented curve for every zero: {agree}")
            ok &= agree
print(f"total zeros tested in (b): +1: {tot[1]}, -1: {tot[-1]}")
print("ALL OK" if ok else "CLAIM FAILED")
