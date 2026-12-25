"""R8-topology-second_extended_parameters.py

FLOAT (float64), EXPLORATORY.  The proof of thm:index (ii)/(iii) only uses that the radial profiles are positive
with nonnegative derivative, which holds for ALL (kappa, delta) in [0,inf)^2, not only for kappa = eps*delta with
eps <= 1.  The region eps = kappa/delta > 1 corresponds to shifts -1 < H < 0, outside the conjecture.
This script searches for zeros of  a -> F(a; kappa, delta)  on CP^{n-1} there (n = 4, 5) and, where non-polygon
zeros exist, checks the statement  "total index of the non-polygon zeros = 0"  in a NON-VACUOUS instance.
It also tests the claim of the remark after thm:index that complex conjugation and permutations preserve the index.

Nothing here is a proof; the multi-start search may miss zeros (the signed count is the consistency check).
"""
import os, sys, importlib.util, time
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_v, '1')
import numpy as np
from math import factorial

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('r8common', os.path.join(HERE, 'R8-topology-second_common.py'))
C = importlib.util.module_from_spec(spec); spec.loader.exec_module(C)


def load_search_tools():
    """Import Sec / find_zeros from the zero-search script without running its main part."""
    src = open(os.path.join(HERE, 'R8-topology-second_zero_search.py')).read()
    head = src.split("t0 = time.time()")[0]
    ns = {'__file__': os.path.join(HERE, 'R8-topology-second_zero_search.py'), '__name__': 'r8zs'}
    exec(compile(head, 'r8zs', 'exec'), ns)
    return ns['Sec'], ns['find_zeros']


Sec, find_zeros = load_search_tools()
rng = np.random.default_rng(4242)
t0 = time.time()


def classify(sec, zeros):
    out = []
    for a in zeros:
        M = sec.intrinsic(a)
        sv = np.linalg.svd(M, compute_uv=False)
        out.append((bool(C.is_polygon(a)), int(np.sign(np.linalg.det(M))), sv[-1] / sv[0]))
    return out


print("Zeros of a -> F(a; kappa, delta) on CP^{n-1};  eps = kappa/delta,  H = 1/eps - 1")
summary = []
for n, starts in ((4, 3000), (5, 9000)):
    m = n - 1
    kk = np.arange(1, m + 1.0)
    for delta in (0.0, 0.02, 0.1, 0.5, 2.0):
        for kappa in (0.02, 0.1, 0.5, 2.0, 10.0, 100.0):
            if n == 5 and (delta, kappa) not in ((0.0, 0.5), (0.02, 2.0), (0.1, 10.0), (0.5, 100.0), (0.1, 0.1), (2.0, 100.0)):
                continue
            scale = (1 + delta + kappa) ** (-(m - kk))
            sec = Sec(n, C.profile_F(m, kappa, delta), rowscale=scale)
            zs, nconv = find_zeros(sec, starts, rng)
            cl = classify(sec, zs)
            npoly = sum(c[0] for c in cl)
            nonp = [c for c in cl if not c[0]]
            sc_all = sum(c[1] for c in cl); sc_non = sum(c[1] for c in nonp)
            minsv = min((c[2] for c in cl), default=np.nan)
            Hval = (delta / kappa - 1.0)
            tag = "inside Q (H>=0)" if kappa <= delta else "outside Q (-1<=H<0)"
            print(f" n={n} delta={delta:<5} kappa={kappa:<6} H={Hval:+.3f} [{tag}]: zeros {len(cl)}, polygon {npoly}, "
                  f"non-polygon {len(nonp)} (+1: {sum(c[1] == 1 for c in nonp)}, -1: {sum(c[1] == -1 for c in nonp)}), "
                  f"signed total {sc_all} [(n-1)!={factorial(n - 1)}], min s_min/s_max {minsv:.1e}")
            summary.append((n, delta, kappa, len(nonp), sc_all, sc_non, npoly))
print(f"[{time.time() - t0:.0f} s]")
bad = [s for s in summary if s[4] != factorial(s[0] - 1) or s[6] != factorial(s[0] - 1)]
nonvac = [s for s in summary if s[3] > 0]
print(f"cases with signed total != (n-1)! or polygon count != (n-1)!: {len(bad)}")
print(f"cases with non-polygon zeros: {len(nonvac)}; in all of them the non-polygon indices sum to 0: "
      f"{all(s[5] == 0 for s in nonvac) if nonvac else 'n/a (none found)'}")
inQ = [s for s in nonvac if s[2] <= s[1]]
print(f"cases INSIDE Q (kappa <= delta, i.e. H >= 0) with non-polygon zeros: {len(inQ)}")

# ---- symmetry test: conjugation and permutations preserve the index -------------------------------------
print("Symmetries and the index (generic sections with REAL coefficients and S_n-invariant structure):")
okS = True
for n, starts in ((3, 1500), (4, 6000)):
    m = n - 1
    for c in (6.0, 20.0):
        # real weights and a real, permutation-invariant non-holomorphic perturbation:
        #   sum_{j,l} v_k a_j^{k+1} conj(a_l)   (V_kjl = v_k independent of j,l), W_kj = 1
        v = rng.normal(size=m)
        V = np.broadcast_to(v[:, None, None], (m, n, n)).copy()
        sec = Sec(n, C.profile_F(m, 0.7, 0.8), V=V, c=c)
        zs, _ = find_zeros(sec, starts, rng)
        cl = classify(sec, zs)
        signs = [x[1] for x in cl]
        # conjugate zero and a cyclically permuted zero must again be zeros with the same index
        same = True
        for a, s in zip(zs, signs):
            for b in (np.conj(a), np.roll(a, 1)):
                val, _, _ = sec.eval(b[None, :])
                Mb = sec.intrinsic(b)
                same &= (np.abs(val).max() < 1e-9) and (int(np.sign(np.linalg.det(Mb))) == s)
        print(f" n={n}, c={c}: zeros {len(zs)} (+1: {signs.count(1)}, -1: {signs.count(-1)}), signed total {sum(signs)}; "
              f"conjugation and permutation map zeros to zeros of the same index: {same}")
        okS &= same and (sum(signs) == factorial(n - 1))
print("symmetry test OK" if okS else "symmetry test FAILED")
print(f"[{time.time() - t0:.0f} s]")
