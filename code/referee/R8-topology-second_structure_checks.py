"""R8-topology-second_structure_checks.py

FLOAT (float64) checks of the linear algebra behind Theorem thm:structure of paper/main.tex and of three
statements made in the referee report R8:

 (1) rotation direction: d_x E(x;H)[i x] = (i k E_k(x;H))_k, so i x is in the kernel at every solution;
     the real rank of d_x E is at most 2n-1 everywhere and at most 2n-2 at solutions.
 (2) collisions: if x_1 = x_2 then d_x E(x;H)[(v,-v,0,...,0)] = 0 for every v in C.  Hence at a SOLUTION with
     two equal entries the kernel contains i x and the 2-plane {(v,-v,0,..)}: rank <= 2n-3, i.e. every solution
     with a repeated point is automatically "degenerate" in the sense of thm:structure (iii).
     (Checked: the three vectors are linearly independent, and the rank of d_x E at random collision
     configurations is <= 2n-2 -- these are not solutions, so i x is not in the kernel there.)
 (3) the two notions of (non)degeneracy: at a solution x,
        rank_R d(E, |x|^2)(x) = 2n - 1 - dim ker( intrinsic derivative of sigma_mu at [x/|x|] ),
     so "rank < 2n-1" in thm:structure (iv) is exactly "degenerate zero of sigma_mu" in thm:index, while
     "rank d_x E < 2n-2" in (iii) is a stronger degeneracy.  Checked at polygons (rank 2n-1, rank d_xE = 2n-2).
 (4) the polygon test used to define X_n: power sums of orders 1..n-1 vanish exactly on {0} u {regular n-gons}
     (checked on polygons with random labelling/rotation/radius and on perturbed polygons).
 (5) the two notions of degeneracy are really different, and the rank identity of (3) holds at degenerate
     zeros as well.  No non-polygonal solution of the paper's system is known, so this is tested on SYNTHETIC
     S^1-equivariant maps Phi (Phi_k(e^{it}x) = e^{ikt}Phi_k(x), same shape as the paper's system plus equivariant
     correction terms) with a zero planted at a random point a0 of the unit sphere:
       case 0: generic zero            -> rank dPhi = 2n-2, rank d(Phi,|x|^2) = 2n-1, dim ker(intrinsic) = 0
       case 1: "turning point of the norm": one real direction w in (C a0)^perp put into the kernel
                                       -> rank dPhi = 2n-2 (NOT degenerate in the sense of thm:structure (iii)),
                                          rank d(Phi,|x|^2) = 2n-2 (degenerate zero of the section), dim ker = 1
       case 2: a complex direction C w in the kernel (the situation at a solution with a repeated point)
                                       -> rank dPhi = 2n-3, rank d(Phi,|x|^2) = 2n-3, dim ker = 2
     Jacobians by 4th-order central differences (relative accuracy about 1e-10), ranks with tolerance 1e-6.
"""
import os, sys, importlib.util
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('r8common', os.path.join(HERE, 'R8-topology-second_common.py'))
C = importlib.util.module_from_spec(spec); spec.loader.exec_module(C)

rng = np.random.default_rng(31415)
ok = True


def realvec(z):
    v = np.empty(2 * len(z)); v[0::2] = z.real; v[1::2] = z.imag
    return v


def num_rank(M, tol=1e-9):
    sv = np.linalg.svd(M, compute_uv=False)
    return int((sv > tol * sv[0]).sum()), sv


w1 = w2 = w3 = 0.0
for n in range(2, 9):
    m = n - 1
    k = np.arange(1, m + 1)
    for trial in range(60):
        H = float(rng.choice([0.0, 0.5, 3.0, 40.0]))
        prof = C.profile_F(m, 1.0, H + 1.0)            # E(x;H) = F(x; 1, H+1)
        # (1) rotation direction at arbitrary x
        x = (rng.normal(size=n) + 1j * rng.normal(size=n)) * rng.choice([0.3, 1.0, 2.5])
        A, B = C.wirtinger(x, prof)
        E = C.section(x, prof)
        lhs = A @ (1j * x) + B @ np.conj(1j * x)
        w1 = max(w1, np.abs(lhs - 1j * k * E).max() / max(np.abs(E).max(), 1e-300))
        r, _ = num_rank(C.real_jacobian(A, B))
        ok &= r <= 2 * n - 2 + 1
        # (2) collision configurations
        if n >= 3:
            y = x.copy(); y[1] = y[0]
            A, B = C.wirtinger(y, prof)
            v = rng.normal() + 1j * rng.normal()
            d = np.zeros(n, complex); d[0] = v; d[1] = -v
            Jy = C.real_jacobian(A, B)
            w2 = max(w2, np.abs(A @ d + B @ np.conj(d)).max() / np.linalg.norm(Jy, 2))
            r, sv = num_rank(Jy)
            ok &= r <= 2 * n - 2
            # independence of (1,-1,0..), (i,-i,0..), i y
            e1 = np.zeros(n, complex); e1[0] = 1; e1[1] = -1
            Kmat = np.stack([realvec(e1), realvec(1j * e1), realvec(1j * y)])
            ok &= num_rank(Kmat)[0] == 3
        # (3) at polygons: rank d_xE = 2n-2, rank d(E,|x|^2) = 2n-1, intrinsic derivative invertible
        R = rng.choice([0.2, 1.0, 4.0])
        perm = rng.permutation(n)
        p = np.sqrt(n) * R * C.polygon(n, perm, rng.uniform(0, 2 * np.pi))
        A, B = C.wirtinger(p, prof)
        # row scaling by positive constants (removes the trivial ill-conditioning between the rows E_k)
        J = C.real_jacobian(A, B)
        J = J / np.linalg.norm(J, axis=1, keepdims=True)
        r1, _ = num_rank(J)
        Jn = np.vstack([J, realvec(p)[None, :] / np.linalg.norm(p)])
        r2, _ = num_rank(Jn)
        a = p / np.linalg.norm(p)
        e_ = 1 / (1 + H); dlt = (1 + H) / np.linalg.norm(p) ** 2
        M = C.intrinsic_matrix(a, C.profile_F(m, e_ * dlt, dlt))
        M = M / np.linalg.norm(M, axis=1, keepdims=True)
        r3, _ = num_rank(M)
        good3 = (r1 == 2 * n - 2) and (r2 == 2 * n - 1) and (r3 == 2 * m) and (r2 == 2 * n - 1 - (2 * m - r3))
        if not good3:
            print(f"   rank anomaly: n={n} H={H} R={R}: ranks {r1},{r2},{r3}")
        ok &= good3
        gp, _ = prof(np.abs(p) ** 2)
        term_scale = (np.abs(p)[None, :] ** k[:, None] * gp).sum(axis=1)     # sum_j |x_j|^k g_k(|x_j|^2)
        w3 = max(w3, (np.abs(C.section(p, prof)) / term_scale).max())
        # (4) power-sum test
        ok &= C.is_polygon(p) and not C.is_polygon(p + 0.05 * R * (rng.normal(size=n) + 1j * rng.normal(size=n)))
print(f"(1) max rel. error of d_xE[i x] = (i k E_k)_k                 : {w1:.2e}")
print(f"(2) max |d_xE[(v,-v,0,..)]| / ||d_xE|| at collision points     : {w2:.2e}")
print(f"(3) polygons: rank d_xE = 2n-2, rank d(E,|x|^2) = 2n-1, intrinsic derivative invertible; max |E_k(polygon)| / sum_j |terms| = {w3:.2e}")
ok &= w1 < 1e-9 and w2 < 1e-12 and w3 < 1e-9


# ---------------------------------------------------------------------------------------------------------
# (5) synthetic equivariant maps with planted zeros of prescribed degeneracy
# ---------------------------------------------------------------------------------------------------------
def dirder(Phi, a, u, h=1e-4):
    """real-directional derivative d Phi(a)[u], 4th-order central difference"""
    return (8 * (Phi(a + h * u) - Phi(a - h * u)) - (Phi(a + 2 * h * u) - Phi(a - 2 * h * u))) / (12 * h)


def jac_fd(Phi, a):
    n = len(a); cols = []
    for j in range(n):
        for unit in (1.0, 1j):
            e = np.zeros(n, complex); e[j] = unit
            cols.append(realvec(dirder(Phi, a, e)))
    return np.array(cols).T                                   # 2m x 2n, columns (Re da_1, Im da_1, ...)


worst_rot = 0.0; ncase = [0, 0, 0]
for n in (3, 4, 5, 6):
    m = n - 1
    kk = np.arange(1, m + 1)
    for trial in range(8):
        W = rng.normal(size=(m, n)) + 1j * rng.normal(size=(m, n))
        V = rng.normal(size=(m, n, n)) + 1j * rng.normal(size=(m, n, n))
        prof = C.profile_F(m, 0.7, 0.8)
        l0, l1, l2, l3, l4 = (rng.normal(size=n) + 1j * rng.normal(size=n) for _ in range(5))
        a0 = rng.normal(size=n) + 1j * rng.normal(size=n); a0 /= np.linalg.norm(a0)
        Bas = C.complement_basis(a0)
        w = Bas @ (rng.normal(size=m) + 1j * rng.normal(size=m)); w /= np.linalg.norm(w)

        def Psi(x):
            return C.section(x, prof, W) + 0.8 * np.einsum('kjl,kj,l->k', V, x[None, :] ** (kk[:, None] + 1), np.conj(x))
        P0 = Psi(a0)

        def Phi0(x):                                           # zero planted at a0
            return Psi(x) - P0 * ((l0 @ x) / (l0 @ a0)) ** kk

        def q(x):                                              # weight k, q(a0) = 0, C-linear differential at a0
            return (l1 @ x) ** kk - ((l1 @ a0) / (l2 @ a0)) ** kk * (l2 @ x) ** kk

        def q2(x):                                             # weight k, q2(a0) = 0, antilinear differential at a0
            return (l1 @ x) ** (kk + 1) * np.conj((l3 @ x) - (l3 @ a0) / (l4 @ a0) * (l4 @ x))
        d_w = dirder(Phi0, a0, w); d_iw = dirder(Phi0, a0, 1j * w)
        Aw = (d_w - 1j * d_iw) / 2                              # C-linear part applied to w
        Bw = (d_w + 1j * d_iw) / 2                              # antilinear part applied to w
        lam1 = -d_w / dirder(q, a0, w)                          # case 1: kill the real direction w only
        lamA = -Aw / dirder(q, a0, w)                           # case 2: kill w and i w
        lamB = -Bw / dirder(q2, a0, w)
        maps = [Phi0,
                lambda x: Phi0(x) + lam1 * q(x),
                lambda x: Phi0(x) + lamA * q(x) + lamB * q2(x)]
        expect = [(2 * n - 2, 2 * n - 1, 0), (2 * n - 2, 2 * n - 2, 1), (2 * n - 3, 2 * n - 3, 2)]
        Bmat = np.array([realvec(c_) for i in range(m) for c_ in (Bas[:, i], 1j * Bas[:, i])]).T   # 2n x 2m
        for case, Phi in enumerate(maps):
            assert np.abs(Phi(a0)).max() < 1e-10
            th = 0.7
            assert np.abs(Phi(np.exp(1j * th) * (a0 + 0.1 * w)) - np.exp(1j * kk * th) * Phi(a0 + 0.1 * w)).max() < 1e-9
            J = jac_fd(Phi, a0)
            J = J / np.linalg.norm(J, axis=1, keepdims=True)
            worst_rot = max(worst_rot, np.abs(J @ realvec(1j * a0)).max())
            r1, _ = num_rank(J, 1e-6)
            r2, _ = num_rank(np.vstack([J, realvec(a0)[None, :]]), 1e-6)
            r3, _ = num_rank(J @ Bmat, 1e-6)
            got = (r1, r2, 2 * m - r3)
            good = got == expect[case] and r2 == 2 * n - 1 - (2 * m - r3)
            if not good:
                print(f"   (5) anomaly: n={n} trial={trial} case={case}: (rank dPhi, rank d(Phi,|x|^2), dim ker) = {got}, expected {expect[case]}")
            ok &= good; ncase[case] += good
print(f"(5) synthetic zeros, n = 3..6: case 0 (generic) {ncase[0]}/32, case 1 (norm turning point: rank dPhi = 2n-2 but "
      f"degenerate zero of the section) {ncase[1]}/32, case 2 (complex kernel direction, rank 2n-3) {ncase[2]}/32; "
      f"rank d(Phi,|x|^2) = 2n-1-dim ker in all; max |dPhi[i a0]| = {worst_rot:.1e}")
ok &= worst_rot < 1e-7
print("ALL OK" if ok else "SOME CHECK FAILED")
