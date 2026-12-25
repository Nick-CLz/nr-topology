"""R8-topology-second_zero_search.py

FLOAT (float64) multi-start search for ALL zeros of sections of  L_1 + ... + L_m  over CP^{n-1}  (n = 3, 4, 5, 6),
with the local index (sign of the determinant of the intrinsic derivative, complex orientations) of every zero.

Part A: the sections sigma_mu of paper/main.tex (thm:index) at interior points, on the three sides and near the
        corners of Q (n = 6: one interior point and the sides delta = 0, eps = 0 only).  Expected if the paper is right (and NR(n,H) holds for these small n): exactly (n-1)! zeros,
        all polygon classes, all of index +1.
Part B: "generic" test sections of the SAME bundle (random complex weights plus a non-holomorphic equivariant
        perturbation  c * sum_{j,l} V_{kjl} a_j^{k+1} conj(a_l)).  These have zeros of both signs; the signed
        count must be the Euler number (n-1)!  (thm:index (i), and the orientation conventions used in (ii)).
This is numerical evidence only: a multi-start Newton search cannot certify that no zero was missed; the signed
count in Part B is a consistency check for completeness.

Method: batched clipped Newton on the square real system  (Re/Im sigma_k = 0, |a|^2 = 1, Im <c, a> = 0)  in the
2n real unknowns, c = the random starting point (gauge fixing of the S^1 action).
"""
import os, sys, importlib.util, time
# many tiny batched linear solves: multi-threaded BLAS is ~200x slower here, so force one thread
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_v, '1')
import numpy as np
from math import factorial

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('r8common', os.path.join(HERE, 'R8-topology-second_common.py'))
C = importlib.util.module_from_spec(spec); spec.loader.exec_module(C)


class Sec:
    """sigma_k(a) = s_k * [ sum_j W_kj a_j^k g_k(|a_j|^2) + c * sum_{j,l} V_kjl a_j^(k+1) conj(a_l) ]  (batched)."""

    def __init__(self, n, prof, rowscale=None, W=None, V=None, c=0.0):
        self.n = n; self.m = n - 1; self.prof = prof; self.V = V; self.c = c
        self.W = np.ones((self.m, n), complex) if W is None else W
        self.s = np.ones(self.m) if rowscale is None else np.asarray(rowscale, float)
        self.k = np.arange(1, self.m + 1)

    def eval(self, a):
        """a: (S, n) complex.  Returns value (S, m), A (S, m, n), B (S, m, n)."""
        S, n = a.shape; m = self.m
        t = np.abs(a) ** 2
        g, dg = self.prof(t.ravel())
        g = g.reshape(m, S, n).transpose(1, 0, 2); dg = dg.reshape(m, S, n).transpose(1, 0, 2)
        k = self.k[None, :, None]
        ak1 = a[:, None, :] ** (k - 1)
        ak = ak1 * a[:, None, :]
        W = self.W[None]
        val = (W * ak * g).sum(axis=2)
        A = W * ak1 * (k * g + t[:, None, :] * dg)
        B = W * ak * a[:, None, :] * dg
        if self.V is not None:
            akp = ak * a[:, None, :]
            val = val + self.c * np.einsum('kjl,skj,sl->sk', self.V, akp, np.conj(a))
            A = A + self.c * (k + 1) * ak * np.einsum('kjl,sl->skj', self.V, np.conj(a))
            B = B + self.c * np.einsum('kjl,skj->skl', self.V, akp)
        s = self.s[None, :]
        return s * val, s[:, :, None] * A, s[:, :, None] * B

    def intrinsic(self, a):
        _, A, B = self.eval(a[None, :])
        A = A[0]; B = B[0]
        Bas = C.complement_basis(a)
        m = self.m
        M = np.zeros((2 * m, 2 * m))
        for i in range(m):
            for cc, w in enumerate((Bas[:, i], 1j * Bas[:, i])):
                v = A @ w + B @ np.conj(w)
                M[0::2, 2 * i + cc] = v.real
                M[1::2, 2 * i + cc] = v.imag
        return M


def find_zeros(sec, nstarts, rng, iters=60, tol=1e-11):
    n = sec.n; m = sec.m
    c0 = rng.normal(size=(nstarts, n)) + 1j * rng.normal(size=(nstarts, n))
    c0 /= np.linalg.norm(c0, axis=1, keepdims=True)
    a = c0.copy()
    S = nstarts
    for _ in range(iters):
        val, A, B = sec.eval(a)
        R = np.empty((S, 2 * n))
        R[:, 0:2 * m:2] = val.real; R[:, 1:2 * m:2] = val.imag
        R[:, 2 * m] = (np.abs(a) ** 2).sum(axis=1) - 1.0
        R[:, 2 * m + 1] = (np.conj(c0) * a).sum(axis=1).imag
        J = np.empty((S, 2 * n, 2 * n))
        P = A + B; Q = 1j * (A - B)
        J[:, 0:2 * m:2, 0::2] = P.real; J[:, 1:2 * m:2, 0::2] = P.imag
        J[:, 0:2 * m:2, 1::2] = Q.real; J[:, 1:2 * m:2, 1::2] = Q.imag
        J[:, 2 * m, 0::2] = 2 * a.real; J[:, 2 * m, 1::2] = 2 * a.imag
        J[:, 2 * m + 1, 0::2] = -c0.imag; J[:, 2 * m + 1, 1::2] = c0.real
        J = J + 1e-13 * np.eye(2 * n)[None]
        good = np.isfinite(J).all(axis=(1, 2)) & np.isfinite(R).all(axis=1)
        J[~good] = np.eye(2 * n); R[~good] = 0.0
        try:
            dz = np.linalg.solve(J, -R[:, :, None])[:, :, 0]
        except np.linalg.LinAlgError:
            dz = np.stack([np.linalg.lstsq(J[i], -R[i], rcond=None)[0] for i in range(S)])
        nd = np.linalg.norm(dz, axis=1, keepdims=True)
        dz = dz * np.minimum(1.0, 0.4 / np.maximum(nd, 1e-300))
        a = a + dz[:, 0::2] + 1j * dz[:, 1::2]
        a[~good] = c0[~good]
    nrm = np.linalg.norm(a, axis=1)
    keep = np.isfinite(nrm) & (nrm > 0.5) & (nrm < 2.0)
    a = a[keep] / nrm[keep, None]
    val, _, _ = sec.eval(a)
    a = a[np.abs(val).max(axis=1) < tol]
    found = []
    for x in a:
        if not any(abs(abs(np.vdot(b, x)) - 1.0) < 1e-7 for b in found):
            found.append(x)
    return found, len(a)


def report(tag, sec, zeros, nconv, nstarts):
    n = sec.n
    npoly = 0; signs = []; minsv = np.inf
    for a in zeros:
        M = sec.intrinsic(a)
        sv = np.linalg.svd(M, compute_uv=False)
        minsv = min(minsv, sv[-1] / sv[0])
        signs.append(int(np.sign(np.linalg.det(M))))
        npoly += C.is_polygon(a)
    signs = np.array(signs)
    print(f"  {tag}: zeros = {len(zeros)} (polygon {npoly}, non-polygon {len(zeros) - npoly}); "
          f"index +1: {(signs == 1).sum()}, -1: {(signs == -1).sum()}, signed count = {signs.sum()} "
          f"[(n-1)! = {factorial(n - 1)}]; min s_min/s_max = {minsv:.1e}; converged starts {nconv}/{nstarts}")
    return len(zeros), npoly, int(signs.sum())


t0 = time.time()
rng = np.random.default_rng(777)
okA = True; okB = True
print("PART A: the sections sigma_mu of the paper")
STARTS_A = {3: 300, 4: 1200, 5: 5000, 6: 30000}
ncasesA = 0
for n in (3, 4, 5, 6):
    m = n - 1
    kk = np.arange(1, m + 1.0)
    mus = [('interior eps=1 (H=0), delta=1', 'F', 1.0, 1.0),
           ('interior eps=1 (H=0), delta=0.05', 'F', 1.0, 0.05),
           ('interior eps=1 (H=0), delta=30', 'F', 1.0, 30.0),
           ('interior eps=0.3, delta=0.5', 'F', 0.3, 0.5),
           ('side delta=0 (S_inf)', 'F', 0.6, 0.0),
           ('side eps=0 (S_delta), delta=0.4', 'F', 0.0, 0.4),
           ('side delta=inf (power sums)', 'G', 0.5, 0.0),
           ('near corner (eps,delta)=(1e-3,1e-3)', 'F', 1e-3, 1e-3),
           ('near corner (eps,eta)=(1e-3,1e-3)', 'G', 1e-3, 1e-3),
           ('near corner (eps,delta)=(1,1e-3)', 'F', 1.0, 1e-3),
           ('near corner (eps,eta)=(1,1e-3)', 'G', 1.0, 1e-3)]
    if n == 6:
        mus = [mus[0], mus[4], mus[5]]          # one interior point (H = 0) and the two limit sides
    print(f" n = {n}")
    for (tag, chart, e, p2) in mus:
        ncasesA += 1
        if chart == 'F':
            sec = Sec(n, C.profile_F(m, e * p2, p2), rowscale=(1 + p2) ** (-(m - kk)))
        else:
            sec = Sec(n, C.profile_G(m, e, p2), rowscale=(1 + p2) ** (-(m - kk)))
        zs, nconv = find_zeros(sec, STARTS_A[n], rng)
        nz, npoly, sc = report(tag, sec, zs, nconv, STARTS_A[n])
        okA &= (nz == factorial(n - 1)) and (npoly == nz) and (sc == factorial(n - 1))
print(f" Part A ({ncasesA} cases) {'OK: only the (n-1)! polygon classes, all of index +1' if okA else 'UNEXPECTED (see above)'}"
      f"   [{time.time() - t0:.0f} s]")

print("PART B: generic sections of the same bundle (signed count must be (n-1)!)")
rng = np.random.default_rng(778)        # independent stream, so that Part B does not depend on Part A
STARTS_B = {3: 1500, 4: 6000}
totB = {1: 0, -1: 0}
for n in (3, 4):
    m = n - 1
    print(f" n = {n}")
    for trial in range(5):
        W = rng.normal(size=(m, n)) + 1j * rng.normal(size=(m, n))
        V = rng.normal(size=(m, n, n)) + 1j * rng.normal(size=(m, n, n))
        cpert = [0.0, 0.5, 2.0, 6.0, 20.0][trial]
        sec = Sec(n, C.profile_F(m, 0.7, 0.8), W=W, V=V, c=cpert)
        zs1, nc1 = find_zeros(sec, STARTS_B[n], rng)
        zs2, nc2 = find_zeros(sec, STARTS_B[n], rng)
        same = len(zs1) == len(zs2) and all(any(abs(abs(np.vdot(b, a)) - 1) < 1e-6 for b in zs2) for a in zs1)
        nz, npoly, sc = report(f"random weights, perturbation c={cpert}", sec, zs1, nc1, STARTS_B[n])
        totB[1] += (nz + sc) // 2; totB[-1] += (nz - sc) // 2
        print(f"      two independent batches of starts found the same zero set: {same}")
        okB &= (sc == factorial(n - 1)) and same
print(f" Part B: zeros of index +1 in total: {totB[1]}, of index -1: {totB[-1]}")
print(f" Part B {'OK: signed count = (n-1)! in every case' if okB else 'MISMATCH (see above)'}   [{time.time() - t0:.0f} s]")
print("ALL OK" if (okA and okB) else "SOME CHECK FAILED / UNEXPECTED")
