"""S4-index-structure_lib.py -- shared helpers for the referee scripts S4-index-structure_*.py.

Everything is written from the formulas of paper/main.tex (eq:fk, eq:Ffamily, eq:Phifamily), independently of
code/nrcore.py; the scripts cross-check against nrcore where it applies.

A "profile system" is  F_k(x) = sum_j w_j x_j^k g_k(|x_j|^2),  k = 1..m,  with
    g_k(t) = sum_b gamma_{k,b} kappa^b t^b (d0 + c t)^(m-2b-k),  gamma_{k,b} = m!/(b!(b+k)!(m-2b-k)!).
  E(.;H)        : (kappa, d0, c) = (1, H+1, 1)            (eq:Epoly)
  Phi(.;eps,s)  : (kappa, d0, c) = (eps s (1-s), s, 1-s)  (eq:Phifamily)
The weights w_j are 1 in the paper; other weights are used only for the repeated-point experiments.

Load from a sibling script with
    import importlib.util, os
    _p = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'S4-index-structure_lib.py')
    _s = importlib.util.spec_from_file_location('s4lib', _p); L = importlib.util.module_from_spec(_s); _s.loader.exec_module(L)
"""
from math import factorial

import numpy as np


def gam(m, k, b):
    return factorial(m) // (factorial(b) * factorial(b + k) * factorial(m - 2 * b - k))


def params_E(H):
    return (1, H + 1, 1)


def params_Phi(eps, s):
    return (eps * s * (1 - s), s, 1 - s)


def profile(m, k, t, par):
    """(g_k(t), g_k'(t)) for the profile with parameters par = (kappa, d0, c). Works for float, complex, mpmath."""
    kappa, d0, c = par
    base = d0 + c * t
    g = 0
    gp = 0
    for b in range((m - k) // 2 + 1):
        e = m - 2 * b - k
        co = gam(m, k, b) * kappa ** b
        g = g + co * t ** b * base ** e
        if b > 0:
            gp = gp + co * b * t ** (b - 1) * base ** e
        if e > 0:
            gp = gp + co * t ** b * e * c * base ** (e - 1)
    return g, gp


def conj(z):
    return z.conjugate()


def sysval(x, par, w=None):
    """List [F_1, ..., F_m] for the list x of n complex numbers (m = n-1 unless w changes nothing about m)."""
    n = len(x)
    m = n - 1
    out = []
    for k in range(1, m + 1):
        s = 0
        for j in range(n):
            t = (x[j] * conj(x[j])).real
            g, _ = profile(m, k, t, par)
            wj = 1 if w is None else w[j]
            s = s + wj * x[j] ** k * g
        out.append(s)
    return out


def wirtinger(x, par, w=None):
    """A[k-1][j] = dF_k/dx_j, B[k-1][j] = dF_k/d(conj x_j)."""
    n = len(x)
    m = n - 1
    A = [[0] * n for _ in range(m)]
    B = [[0] * n for _ in range(m)]
    for k in range(1, m + 1):
        for j in range(n):
            z = x[j]
            t = (z * conj(z)).real
            g, gp = profile(m, k, t, par)
            wj = 1 if w is None else w[j]
            A[k - 1][j] = wj * (k * z ** (k - 1) * g + z ** k * conj(z) * gp)
            B[k - 1][j] = wj * (z ** (k + 1) * gp)
    return A, B


def real_jacobian(x, par, w=None, mp=None):
    """Real (2m) x (2n) Jacobian; rows (Re F_1, Im F_1, ...), columns (Re x_1, Im x_1, ...).
    Returns a numpy array (mp is None) or an mpmath matrix."""
    n = len(x)
    m = n - 1
    A, B = wirtinger(x, par, w)
    if mp is None:
        J = np.zeros((2 * m, 2 * n))
    else:
        J = mp.zeros(2 * m, 2 * n)
    I = 1j if mp is None else mp.mpc(0, 1)
    for k in range(m):
        for j in range(n):
            c1 = A[k][j] + B[k][j]            # direction 1
            c2 = I * (A[k][j] - B[k][j])      # direction i
            J[2 * k, 2 * j] = c1.real
            J[2 * k + 1, 2 * j] = c1.imag
            J[2 * k, 2 * j + 1] = c2.real
            J[2 * k + 1, 2 * j + 1] = c2.imag
    return J


def dsys(x, v, par, w=None):
    """Directional derivative dF(x)[v] as a list of m complex numbers."""
    A, B = wirtinger(x, par, w)
    n = len(x)
    return [sum(A[k][j] * v[j] + B[k][j] * conj(v[j]) for j in range(n)) for k in range(n - 1)]


def realvec(v):
    out = []
    for z in v:
        out.append(z.real)
        out.append(z.imag)
    return out


def normalise(x, H):
    """(a, eps, s, rho, delta) of eq:normalise2 for a float/complex numpy vector x."""
    rho2 = sum((z * conj(z)).real for z in x)
    rho = rho2 ** 0.5
    eps = 1 / (1 + H)
    delta = (1 + H) / rho2
    s = (1 + H) / (1 + H + rho2)
    a = [z / rho for z in x]
    return a, eps, s, rho, delta


def polygon(n, R=1.0, rot=0.0, perm=None, mp=None):
    """Labelled regular n-gon of radius R (numpy complex, or mpmath mpc if mp is given)."""
    if mp is None:
        pts = [R * np.exp(1j * (rot + 2 * np.pi * j / n)) for j in range(n)]
    else:
        pts = [R * mp.expjpi(mp.mpf(2 * j) / n) * mp.exp(mp.mpc(0, 1) * rot) for j in range(n)]
    if perm is not None:
        pts = [pts[p] for p in perm]
    return pts


def perp_basis_np(a):
    """Orthonormal complex basis (columns) of the complex orthogonal complement of a in C^n (numpy)."""
    a = np.asarray(a, complex).reshape(-1, 1)
    n = a.shape[0]
    M = np.hstack([a, np.eye(n, dtype=complex)])
    Q, _ = np.linalg.qr(M)
    U = Q[:, 1:n]
    # safety: orthogonality to a
    assert np.abs(a.conj().T @ U).max() < 1e-10 * max(1.0, np.linalg.norm(a))
    return U


def intrinsic_matrix_np(a, par, U=None, w=None):
    """Real 2m x 2m matrix of dF(a) restricted to (C a)^perp, in the complex-oriented bases
    (u_1, i u_1, ..., u_m, i u_m) and (e_1, i e_1, ..., e_m, i e_m)."""
    a = list(np.asarray(a, complex))
    n = len(a)
    m = n - 1
    if U is None:
        U = perp_basis_np(a)
    D = np.zeros((2 * m, 2 * m))
    for l in range(m):
        for q, fac in enumerate((1.0, 1j)):
            v = [fac * U[j, l] for j in range(n)]
            d = dsys(a, v, par, w)
            D[:, 2 * l + q] = realvec(d)
    return D


# ----------------------------------------------------------------------------------------------------------------
# zero finding on the unit sphere modulo S^1 (float; numerical evidence only)
# ----------------------------------------------------------------------------------------------------------------
def solve_on_sphere(n, par, a0, w=None, extra=None):
    """Least-squares/Newton solve of F(a) = 0, |a| = 1, Im<a0, a> = 0 (gauge), started at a0.
    extra(a) -> list of m complex numbers is added to the profile system (used for perturbed sections).
    Returns (a, residual)."""
    from scipy.optimize import least_squares
    a0 = np.asarray(a0, complex)
    a0 = a0 / np.linalg.norm(a0)

    def F(v):
        a = v[0::2] + 1j * v[1::2]
        val = sysval(list(a), par, w)
        if extra is not None:
            ex = extra(a)
            val = [val[k] + ex[k] for k in range(n - 1)]
        out = realvec(val)
        out.append(np.vdot(a, a).real - 1)
        out.append(np.vdot(a0, a).imag)
        return np.array(out, float)

    r = least_squares(F, np.array(realvec(list(a0)), float), xtol=1e-15, ftol=1e-15, gtol=1e-15)
    a = r.x[0::2] + 1j * r.x[1::2]
    return a, float(np.abs(F(r.x)).max())


def find_zeros(n, par, tries, rng, w=None, extra=None, tol=1e-11, sep=1e-6):
    """All zeros found from `tries` random starts, one representative per S^1-orbit."""
    zs = []
    for _ in range(tries):
        a0 = rng.normal(size=n) + 1j * rng.normal(size=n)
        a, res = solve_on_sphere(n, par, a0, w, extra)
        if res < tol and not any(abs(abs(np.vdot(a, b)) - 1) < sep for b in zs):
            zs.append(a)
    return zs


def poly_defect(a):
    """max_k |sum_j a_j^k|, k = 1..n-1: zero exactly for regular n-gons (and a = 0)."""
    a = np.asarray(a, complex)
    return max(abs(np.sum(a ** k)) for k in range(1, len(a)))


def row_normalised(J, floor=1e-12):
    """Scale the rows of a real Jacobian in complex pairs (Re F_k, Im F_k) by the norm of the pair (an odd last row,
    e.g. the gradient of |x|^2, is scaled alone).  Rank and kernel are unchanged.  A pair whose norm is below
    floor * (largest pair norm) is numerically zero and is left untouched: normalising it would turn rounding noise
    into a spurious unit row."""
    J = np.array(J, float)
    nrow = J.shape[0]
    groups = [(i, i + 2) for i in range(0, nrow - (nrow % 2), 2)]
    if nrow % 2:
        groups.append((nrow - 1, nrow))
    norms = [np.linalg.norm(J[a:b]) for a, b in groups]
    top = max(norms) if norms else 0.0
    for (a, b), nr in zip(groups, norms):
        if nr > floor * top:
            J[a:b] /= nr
    return J


def mp_row_normalised(J, mp, floor=None):
    """mpmath version of row_normalised (returns a new matrix)."""
    if floor is None:
        floor = mp.mpf(10) ** (-(mp.mp.dps // 2))
    J = J.copy()
    nrow = J.rows
    groups = [(i, i + 2) for i in range(0, nrow - (nrow % 2), 2)]
    if nrow % 2:
        groups.append((nrow - 1, nrow))
    norms = [mp.sqrt(sum(J[i, j] ** 2 for i in range(a, b) for j in range(J.cols))) for a, b in groups]
    top = max(norms)
    for (a, b), nr in zip(groups, norms):
        if nr > floor * top:
            for i in range(a, b):
                for j in range(J.cols):
                    J[i, j] /= nr
    return J


def mp_rank(J, mp, tol=None):
    """(rank, sorted singular values) of an mpmath matrix after pairwise row normalisation."""
    if tol is None:
        tol = mp.mpf(10) ** (-(2 * mp.mp.dps // 3))
    Jn = mp_row_normalised(J, mp)
    S = mp.svd_r(Jn, compute_uv=False)
    S = sorted([S[i] for i in range(len(S))], reverse=True)
    return sum(1 for q in S if q > tol * S[0]), S


def mp_aug_jacobian(x, par, mp, w=None):
    J = real_jacobian(x, par, w, mp=mp)
    A = mp.zeros(J.rows + 1, J.cols)
    for i in range(J.rows):
        for j in range(J.cols):
            A[i, j] = J[i, j]
    g = realvec([2 * z for z in x])
    for j in range(J.cols):
        A[J.rows, j] = g[j]
    return A


def rank_report(J, tol=1e-8):
    """(rank, singular values) of a float matrix after row normalisation."""
    sv = np.linalg.svd(row_normalised(J), compute_uv=False)
    return int((sv > tol * sv[0]).sum()), sv


def aug_jacobian(x, par, w=None):
    """Real Jacobian of x -> (F(x), |x|^2): (2m+1) x 2n."""
    J = real_jacobian(list(x), par, w)
    g = np.array(realvec([2 * z for z in x]), float)
    return np.vstack([J, g[None, :]])


def perp_basis_mp(a, mp):
    """Orthonormal complex basis (list of m vectors) of (C a)^perp, by Gram-Schmidt on the standard basis (mpmath)."""
    n = len(a)
    na = mp.sqrt(sum(abs(z) ** 2 for z in a))
    basis = [[z / na for z in a]]
    out = []
    # process the standard basis vectors in order of decreasing distance from the span built so far
    cands = [[mp.mpc(1) if i == j else mp.mpc(0) for i in range(n)] for j in range(n)]
    while len(out) < n - 1:
        best = None
        for c in cands:
            v = list(c)
            for b in basis:
                ip = sum(v[i] * b[i].conjugate() for i in range(n))      # <v, b>
                v = [v[i] - ip * b[i] for i in range(n)]
            nv = mp.sqrt(sum(abs(z) ** 2 for z in v))
            if best is None or nv > best[0]:
                best = (nv, v)
        nv, v = best
        v = [z / nv for z in v]
        basis.append(v)
        out.append(v)
    return out


def intrinsic_matrix_mp(a, par, mp, w=None):
    """mpmath version of intrinsic_matrix_np (a need not have unit norm; the basis is of (C a)^perp)."""
    n = len(a)
    m = n - 1
    U = perp_basis_mp(a, mp)
    D = mp.zeros(2 * m, 2 * m)
    for l in range(m):
        for q, fac in enumerate((mp.mpc(1), mp.mpc(0, 1))):
            d = dsys(a, [fac * U[l][j] for j in range(n)], par, w)
            col = realvec(d)
            for i in range(2 * m):
                D[i, 2 * l + q] = col[i]
    return D
