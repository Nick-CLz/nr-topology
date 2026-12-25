"""R5-index-structure_zero_count.py  --  referee check for Section 9 (sec:degree): Euler number and indices.

FLOAT64 ONLY (numerical evidence, not proof).  Multi-start damped Newton on CP^{n-1} (iterates on the unit
sphere, steps in the complex orthogonal complement of the current point), zeros identified modulo S^1,
index = sign of the determinant of the intrinsic derivative in the complex orientations.

 (a) n = 2 toy: sigma(a) = a_1 + a_2 + c a_1^2 conj(a_2), a non-holomorphic section of L_1 = O(1) over CP^1.
     Zeros are found by multi-start Newton AND independently by a brute-force winding-number count in the chart;
     the signed count must be the Euler number 1 (also when zeros of index -1 are present).
 (b) the sections sigma_mu of the paper for n = 3, 4, 5 and several mu = (eps, delta) in Q (including the sides):
     zeros found, how many are polygon classes, their indices, total index (must be (n-1)!).
 (c), (d) weighted and non-holomorphically perturbed sections of the same bundle (zeros of index -1 occur):
     see the companion script R5-index-structure_zero_count_perturbed.py, which imports the solver from this file.
 (e) count of polygon classes: (n-1)! distinct points of CP^{n-1} for n = 2..7.

Run:  python3 R5-index-structure_zero_count.py     (about 1-2 minutes)
"""
import itertools
import math
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))  # code/ (nrcore lives there)

T0 = time.time()
rng = np.random.default_rng(20261225)


def gam(m, k, b):
    return math.factorial(m) / (math.factorial(b) * math.factorial(b + k) * math.factorial(m - 2 * b - k))


class Section:
    """sigma_k(a) = sum_j w_j a_j^k g_k(|a_j|^2) + c * sum_j v[k,j] a_j^{k+1} conj(a_{j+1}),  k = 1..m.
    kind 'F': g_k(t) = sum_b gam kappa^b t^b (delta+t)^(m-2b-k)   (p1,p2) = (kappa, delta)
    kind 'G': g_k(t) = sum_b gam (eps eta)^b t^b (1+eta t)^(m-2b-k)   (p1,p2) = (eps, eta)."""

    def __init__(self, n, kind, p1, p2, w=None, c=0.0, v=None):
        self.n, self.m, self.kind, self.p1, self.p2 = n, n - 1, kind, p1, p2
        self.w = np.ones(n) if w is None else np.asarray(w, float)
        self.c = c
        self.v = v

    def prof(self, k, t):
        m = self.m
        g = np.zeros_like(t)
        dg = np.zeros_like(t)
        for b in range((m - k) // 2 + 1):
            e = m - 2 * b - k
            if self.kind == 'F':
                base, cb, dbase = self.p2 + t, gam(m, k, b) * self.p1 ** b, 1.0
            else:
                base, cb, dbase = 1 + self.p2 * t, gam(m, k, b) * (self.p1 * self.p2) ** b, self.p2
            tb = t ** b
            g += cb * tb * base ** e
            d = np.zeros_like(t)
            if b > 0:
                d += b * t ** (b - 1) * base ** e
            if e > 0:
                d += tb * e * base ** (e - 1) * dbase
            dg += cb * d
        return g, dg

    def eval(self, a):
        """returns F (m,), A (m,n) = dF/da, B (m,n) = dF/d conj(a)."""
        n, m = self.n, self.m
        t = np.abs(a) ** 2
        F = np.zeros(m, complex)
        A = np.zeros((m, n), complex)
        B = np.zeros((m, n), complex)
        an = np.roll(a, -1)                      # a_{j+1}
        for k in range(1, m + 1):
            g, dg = self.prof(k, t)
            F[k - 1] = np.sum(self.w * a ** k * g)
            A[k - 1] = self.w * (k * a ** (k - 1) * g + a ** k * np.conj(a) * dg)
            B[k - 1] = self.w * a ** (k + 1) * dg
            if self.c != 0.0:
                vk = self.v[k - 1]
                F[k - 1] += self.c * np.sum(vk * a ** (k + 1) * np.conj(an))
                A[k - 1] += self.c * vk * (k + 1) * a ** k * np.conj(an)
                B[k - 1] += self.c * np.roll(vk * a ** (k + 1), 1)       # derivative w.r.t. conj(a_{j+1}) sits at index j+1
        return F, A, B


def complement(a):
    """unitary basis (n x m) of the complex orthogonal complement of the unit vector a."""
    n = len(a)
    Qm, _ = np.linalg.qr(np.column_stack([a, np.eye(n, dtype=complex)]))
    U = Qm[:, 1:n]
    # make sure the columns are orthogonal to a (QR does this) -- sanity
    return U


def real_jac(A, B, U):
    """real 2m x 2m matrix of c -> A U c + B conj(U c) in coordinates (Re c_1, Im c_1, ...) -> (Re F_1, Im F_1, ...)."""
    m = A.shape[0]
    AU = A @ U
    BU = B @ np.conj(U)
    P = AU + BU                 # derivative w.r.t. Re c_l
    Qm = 1j * (AU - BU)         # derivative w.r.t. Im c_l
    M = np.zeros((2 * m, 2 * m))
    M[0::2, 0::2] = P.real
    M[1::2, 0::2] = P.imag
    M[0::2, 1::2] = Qm.real
    M[1::2, 1::2] = Qm.imag
    return M


def newton(sec, a, maxit=80, tol=1e-13):
    a = a / np.linalg.norm(a)
    F, A, B = sec.eval(a)
    scale = None
    for _ in range(maxit):
        U = complement(a)
        M = real_jac(A, B, U)
        rhs = np.empty(2 * sec.m)
        rhs[0::2], rhs[1::2] = -F.real, -F.imag
        rs = np.abs(M).max(axis=1)
        rs[0::2] = rs[1::2] = np.maximum(rs[0::2], rs[1::2])      # same scale for Re and Im of each equation
        rs[rs == 0] = 1.0
        try:
            c = np.linalg.solve(M / rs[:, None], rhs / rs)
        except np.linalg.LinAlgError:
            return None
        cc = c[0::2] + 1j * c[1::2]
        rc = rs[0::2]                             # one scale per complex equation (row scale of its real part)
        nF = np.linalg.norm(F / rc)
        lam = 1.0
        ok = False
        while lam > 1e-4:
            b = a + lam * (U @ cc)
            b = b / np.linalg.norm(b)
            Fb, Ab, Bb = sec.eval(b)
            if np.linalg.norm(Fb / rc) < (1 - 0.3 * lam) * nF or np.linalg.norm(Fb / rc) < 1e-15:
                ok = True
                break
            lam *= 0.5
        if not ok:
            return None
        a, F, A, B = b, Fb, Ab, Bb
        if np.linalg.norm(lam * cc) < tol and np.linalg.norm(F / rc) < 1e-11:
            return a
    return None


def find_zeros(sec, nstart, seeds=None):
    n = sec.n
    zeros, hits = [], []
    starts = []
    if seeds is not None:
        starts += list(seeds)
    for _ in range(nstart):
        starts.append(rng.normal(size=n) + 1j * rng.normal(size=n))
    nconv = 0
    for s in starts:
        a = newton(sec, np.asarray(s, complex))
        if a is None:
            continue
        nconv += 1
        for i, z in enumerate(zeros):
            if abs(np.vdot(z, a)) > 1 - 1e-7:
                hits[i] += 1
                break
        else:
            zeros.append(a)
            hits.append(1)
    return zeros, hits, nconv


def index_of(sec, a):
    F, A, B = sec.eval(a)
    M = real_jac(A, B, complement(a))
    rs = np.abs(M).max(axis=1)
    Mn = M / rs[:, None]
    sv = np.linalg.svd(Mn, compute_uv=False)
    return int(np.sign(np.linalg.det(Mn))), sv[-1] / sv[0]


def is_polygon(a, tol=1e-7):
    """regular n-gon iff a != 0 and the power sums of orders 1..n-1 vanish (a on the unit sphere)."""
    n = len(a)
    return max(abs(np.sum(a ** k)) for k in range(1, n)) < tol


def report(name, sec, nstart, expect, check_conj=False, seeds=None):
    zeros, hits, nconv = find_zeros(sec, nstart, seeds)
    idx = [index_of(sec, z) for z in zeros]
    tot = sum(i for i, _ in idx)
    npoly = sum(is_polygon(z) for z in zeros)
    plus = sum(1 for i, _ in idx if i > 0)
    minus = sum(1 for i, _ in idx if i < 0)
    line = (f"   {name}: zeros {len(zeros)} (polygon classes {npoly}), index +1: {plus}, -1: {minus}, total {tot}"
            f" (expected {expect}) {'OK' if tot == expect else 'MISMATCH'};"
            f" min hits/zero {min(hits) if hits else 0}, converged {nconv}/{nstart + (len(seeds) if seeds is not None else 0)},"
            f" min s_min/s_max {min(c for _, c in idx):.1e}")
    if check_conj:
        bad = 0
        for z, (i, _) in zip(zeros, idx):
            zc = np.conj(z)
            j = [q for q, y in enumerate(zeros) if abs(np.vdot(y, zc)) > 1 - 1e-6]
            if len(j) != 1 or idx[j[0]][0] != i:
                bad += 1
        line += f"; conjugate zero present with equal index for all zeros: {bad == 0}"
    print(line, flush=True)
    return zeros, idx


class Toy:
    n, m = 2, 1

    def __init__(self, c):
        self.c = c

    def eval(self, a):
        F = np.array([a[0] + a[1] + self.c * a[0] ** 2 * np.conj(a[1])])
        A = np.array([[1 + 2 * self.c * a[0] * np.conj(a[1]), 1.0]], complex)
        B = np.array([[0.0, self.c * a[0] ** 2]], complex)
        return F, A, B


def toy_winding_count(c, rho, K=1500):
    """independent signed count of zeros: degree of phi/|phi| on small squares of a grid in both charts of CP^1.
    chart z = a_1/a_2: phi(z) = z + 1 + c z^2/(1+|z|^2) on |z| <= rho;   chart w = a_2/a_1: psi(w) = 1 + w + c conj(w)/(1+|w|^2) on |w| < 1/rho.
    (the frames are holomorphic and the chart change is holomorphic, so local degrees are the indices).
    rho must be chosen so that no zero lies within a cell of the circle |z| = rho; we run two values of rho."""
    def total_winding(fun, L):
        xs = np.linspace(-L, L, K)
        X, Y = np.meshgrid(xs, xs, indexing='ij')
        Z = X + 1j * Y
        V = fun(Z)
        ang = np.angle(V)

        def d(p, q):
            return (q - p + np.pi) % (2 * np.pi) - np.pi
        w = (d(ang[:-1, :-1], ang[1:, :-1]) + d(ang[1:, :-1], ang[1:, 1:]) + d(ang[1:, 1:], ang[:-1, 1:])
             + d(ang[:-1, 1:], ang[:-1, :-1])) / (2 * np.pi)
        w = np.rint(w).astype(int)
        cx = 0.25 * (Z[:-1, :-1] + Z[1:, :-1] + Z[1:, 1:] + Z[:-1, 1:])
        return w, cx
    w1, c1 = total_winding(lambda z: z + 1 + c * z ** 2 / (1 + np.abs(z) ** 2), rho * 1.01)
    w2, c2 = total_winding(lambda w: 1 + w + c * np.conj(w) / (1 + np.abs(w) ** 2), 1.01 / rho)
    in1 = np.abs(c1) <= rho
    in2 = np.abs(c2) < 1.0 / rho
    return int(w1[in1].sum() + w2[in2].sum()), int((w1[in1] > 0).sum() + (w2[in2] > 0).sum()), int((w1[in1] < 0).sum() + (w2[in2] < 0).sum())


def main():
    global T0
    T0 = time.time()
    # ---------------------------------------------------------------------------------------------------------------
    print("== (e) number of polygon classes in CP^{n-1} ==")
    for n in range(2, 8):
        R = 1 / math.sqrt(n)
        base = R * np.exp(2j * np.pi * np.arange(n) / n)
        classes = []
        for p in itertools.permutations(range(n)):
            a = base[list(p)]
            key = a / a[0]                           # normal form of the S^1-orbit (a_1 is never 0)
            key = tuple(np.round(key, 9))
            classes.append(key)
        print(f"   n={n}: labelled polygons modulo S^1: {len(set(classes))}   (n-1)! = {math.factorial(n-1)}")

    # ---------------------------------------------------------------------------------------------------------------
    print("== (a) n = 2: sigma = a_1 + a_2 + c a_1^2 conj(a_2), section of O(1) over CP^1 ==")

    for c in (0.0, 0.5, 2.0, 3.0, 4.5, 8.0, -3.0, 2.0 + 3.0j):
        sec = Toy(c)
        zeros, hits, nconv = find_zeros(sec, 400)
        idx = [index_of(sec, z)[0] for z in zeros]
        res = [toy_winding_count(c, rho) for rho in (1.37, 0.83)]
        conj = ""
        if np.isreal(c):          # real c: the section commutes with conjugation; conjugate zeros must have equal index
            okc = True
            nself = 0
            for z, i in zip(zeros, idx):
                j = [q for q, y in enumerate(zeros) if abs(np.vdot(y, np.conj(z))) > 1 - 1e-6]
                okc &= (len(j) == 1 and idx[j[0]] == i)
                nself += (len(j) == 1 and zeros[j[0]] is z)
            conj = f"; conjugation preserves index: {okc} (self-conjugate zeros: {nself})"
        print(f"   c={c}: Newton zeros {len(zeros)} with indices {sorted(idx, reverse=True)}, total {sum(idx)};"
              f"  winding-number count (two chart splittings): " + ", ".join(f"+{tp}/-{tm} total {tw}" for tw, tp, tm in res)
              + "   (Euler number 1)" + conj)

    # ---------------------------------------------------------------------------------------------------------------
    print("== (b) the sections sigma_mu of the paper ==")
    for n, nstart in ((3, 500), (4, 1000), (5, 1500)):
        R = 1 / math.sqrt(n)
        base = R * np.exp(2j * np.pi * np.arange(n) / n)
        seeds = [base[[0] + list(p)] for p in itertools.permutations(range(1, n))]       # the (n-1)! polygon classes
        ex = math.factorial(n - 1)
        mus = [('F', 0.0, 0.0, "delta=0 (S_inf)"), ('F', 0.0, 1.0, "eps=0, delta=1 (S_delta)"), ('G', 0.5, 0.0, "delta=inf (power sums)"),
               ('F', 1.0 * 0.05, 0.05, "eps=1 (H=0), delta=0.05"), ('F', 1.0 * 1.0, 1.0, "eps=1 (H=0), delta=1"),
               ('F', 1.0 * n, float(n), "eps=1 (H=0), delta=n (polygon of radius 1)"), ('F', 1.0 * 30.0, 30.0, "eps=1 (H=0), delta=30"),
               ('F', 0.3 * 2.0, 2.0, "eps=0.3, delta=2"), ('G', 0.8, 1e-3, "eps=0.8, delta=1e3 (rescaled)")]
        if n == 5:
            mus = [mus[0], mus[5], mus[7]]
        for kind, p1, p2, lab in mus:
            report(f"n={n} {lab}", Section(n, kind, p1, p2), nstart, ex, seeds=seeds)
        print(f"      [t={time.time()-T0:.0f}s]", flush=True)

    print(f"total time {time.time()-T0:.0f}s")


if __name__ == "__main__":
    main()
