"""S7-falsify_lib.py -- independent numerics of the counterexample hunter S7 (second referee pass).

Written from the DEFINITIONS in paper/main.tex only (eq:fk, eq:Ek, eq:Sinf, eq:Salpha, eq:Ffamily, eq:Phifamily).
Nothing is imported from the scripts of the earlier hunter (R7).  code/nrcore.py is used by the callers only as a
cross-check of f_k / h_k, never inside the solvers.

Radial systems handled here have the shape of Lemma lem:nondeg,
    E_k(x) = sum_j x_j^k G_k(|x_j|^2),   k = 1..m = n-1,
with polynomial profiles G_k(t) = sum_d C[k-1, d] t^d of degree <= m-k:
    coef_family(n, kappa, delta):  G_k = sum_b gamma_{k,b} kappa^b t^b (delta + t)^(m-2b-k)       (eq:Ffamily)
        kappa = 1, delta = H+1   the shifted system (eq:Ek) = eq:Epoly
        kappa = 0, delta = alpha binom(m,k) * S_alpha (eq:Salpha);  delta = 0: binom(m,k) * S_inf (eq:Sinf)
    coef_phi(n, eps, s):           the compactified family Phi_k (eq:Phifamily)

Solver: batched Levenberg-Marquardt on the scale-free residual
    R_k = E_k / ( rho^k (cn + rho^2)^(m-k) ),   rho = ||x||,  cn = |delta|   (this is Phi_k up to constants, eq:PhiF)
with the exact Jacobian (Wirtinger derivatives; checked against finite differences in the self-test).
Three modes:
    'free'    2n-2 real equations in 2n real unknowns, nothing gauge-fixed (the damping handles the free directions);
    'slice'   the extra equation ||x||^2 = rho0^2 is added (zeros of the section sigma_mu on one slice);
    'deflate' slice mode with the residual multiplied by 1 + 1/eta(x), where
              eta = (1/m) sum_{k=1}^{m} |sum_j x_j^k|^2 / (n varrho^(2k)),  varrho^2 = ||x||^2/n,
              vanishes exactly on the regular n-gons (Newton's identities): the deflated residual has no zeros near
              the polygon family, so every start is forced to look for a NON-polygonal zero.
A known weakness of the free mode (found during testing, harmless): for n >= 5 many runs drift to infinity along a
valley whose limit is a nonzero local minimum of the merit function of S_inf; they are counted as not converged.

Float64 throughout, except the mp_* routines (mpmath, used to confirm suspicious end states and for spot checks).
The counts are NOT bit-reproducible: with the same seed, "converged" varies by a few units in 10^4 from run to run
(alignment-dependent rounding in the vectorised linear algebra changes the fate of a few borderline starts).
IMPORTANT: the BLAS thread variables must be set before numpy is imported (done below and in every caller);
with threads the batched 10x10 solves are slower by orders of magnitude on this machine.
No absolute path and no user name appears in this file.
"""
import math
import os

for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_v, '1')          # shared machine: one BLAS thread per script

import numpy as np
import mpmath as mp


# ----------------------------------------------------------------------------------------------------------------
# profiles
# ----------------------------------------------------------------------------------------------------------------
def gam(m, k, b):
    """gamma_{k,b} = m! / (b! (b+k)! (m-2b-k)!)  (a multinomial coefficient)."""
    return math.factorial(m) // (math.factorial(b) * math.factorial(b + k) * math.factorial(m - 2 * b - k))


def coef_family(n, kappa, delta):
    """C[k-1, d] = coefficient of t^d in G_k(t) = sum_b gamma_{k,b} kappa^b t^b (delta + t)^(m-2b-k)."""
    m = n - 1
    C = np.zeros((m, m))
    for k in range(1, m + 1):
        for b in range(0, (m - k) // 2 + 1):
            e = m - 2 * b - k
            g = gam(m, k, b) * (float(kappa) ** b)
            for i in range(e + 1):
                C[k - 1, b + i] += g * math.comb(e, i) * (float(delta) ** (e - i))
    return C


def coef_phi(n, eps, s):
    """C[k-1, d] for G_k(t) = sum_b gamma_{k,b} eps^b [s(1-s)]^b t^b (s + (1-s) t)^(m-2b-k)  (eq:Phifamily)."""
    m = n - 1
    C = np.zeros((m, m))
    for k in range(1, m + 1):
        for b in range(0, (m - k) // 2 + 1):
            e = m - 2 * b - k
            g = gam(m, k, b) * (float(eps * s * (1 - s)) ** b)
            for i in range(e + 1):
                C[k - 1, b + i] += g * math.comb(e, i) * (float(1 - s) ** i) * (float(s) ** (e - i))
    return C


# ----------------------------------------------------------------------------------------------------------------
# batched evaluation
# ----------------------------------------------------------------------------------------------------------------
def eval_sys(C, X, jac=True, want_pow=False, w=None):
    """X: (B, p) complex (p points; p = n for the ordinary problem).  C: (m, m) or (B, m, m) (per-start profiles).
    w: optional multiplicities (p,) -- the configuration is the multiset in which x_j is repeated w_j times.
    Returns E (B, m), F (B, m) with F_k = sum_j w_j |x_j|^k |G_k(t_j)|  (cancellation scale), and, if jac, the
    Wirtinger derivatives A = dE_k/dx_j, Bc = dE_k/d conj(x_j), both (B, m, p)."""
    Bn, p_ = X.shape
    m = C.shape[-1]
    Cb = C[None] if C.ndim == 2 else C
    t = X.real ** 2 + X.imag ** 2
    G = np.empty((Bn, m, p_))
    Gp = np.zeros((Bn, m, p_))
    G[:] = Cb[:, :, m - 1, None]
    tt = t[:, None, :]
    for d in range(m - 2, -1, -1):
        Gp = Gp * tt + G
        G = G * tt + Cb[:, :, d, None]
    P = np.empty((Bn, m + 2, p_), dtype=complex)
    P[:, 0] = 1.0
    for q in range(1, m + 2):
        P[:, q] = P[:, q - 1] * X
    Xk = P[:, 1:m + 1]
    if w is not None:
        G = G * w[None, None, :]
        Gp = Gp * w[None, None, :]
    E = (Xk * G).sum(axis=2)
    F = (np.abs(Xk) * np.abs(G)).sum(axis=2)
    if not jac:
        return (E, F, P) if want_pow else (E, F)
    kk = np.arange(1, m + 1)[None, :, None]
    A = P[:, 0:m] * (kk * G + tt * Gp)
    Bc = P[:, 2:m + 2] * Gp
    return (E, F, A, Bc, P) if want_pow else (E, F, A, Bc)


def resid_jac(C, X, cn, jac=True, rho0=None, wN=3.0, deflate=False, w=None):
    """Scale-free residual r = (Re R, Im R [, wN (rho^2/rho0^2 - 1)]),  R_k = M E_k / (rho^k (cn + rho^2)^(m-k)),
    rho^2 = sum_j w_j |x_j|^2, M = 1 (plain) or 1 + 1/eta (deflated), and its exact real Jacobian with respect to
    (Re x, Im x).  cn: scalar or array (B,).  Also returns the UN-deflated relative residual max_k |E_k| / F_k."""
    Bn, p_ = X.shape
    m = C.shape[-1]
    n = m + 1
    kk = np.arange(1, m + 1)
    out = eval_sys(C, X, jac=jac, want_pow=True, w=w)
    E, F, P = out[0], out[1], out[-1]
    wv = np.ones(p_) if w is None else w
    rho2 = ((X.real ** 2 + X.imag ** 2) * wv[None, :]).sum(axis=1)
    rho2 = np.maximum(rho2, 1e-300)
    cnv = np.broadcast_to(np.asarray(cn, float), (Bn,))
    sc = rho2[:, None] ** (kk[None, :] / 2.0) * (cnv[:, None] + rho2[:, None]) ** ((m - kk)[None, :])
    R = E / sc
    with np.errstate(divide='ignore', invalid='ignore'):
        rel = np.where(F > 0, np.abs(E) / F, np.inf).max(axis=1)
    Xw = X * wv[None, :]
    if jac:
        A, Bc = out[2], out[3]
        q = kk[None, :] / (2.0 * rho2[:, None]) + (m - kk)[None, :] / (cnv[:, None] + rho2[:, None])
        Rq = (R * q)[:, :, None]
        dx = A / sc[:, :, None] - Rq * np.conj(Xw)[:, None, :]
        dxb = Bc / sc[:, :, None] - Rq * Xw[:, None, :]
    if deflate:
        vr2 = rho2 / n
        pk = (P[:, 1:m + 1] * wv[None, None, :]).sum(axis=2)            # power sums p_k, (B, m)
        den = n * vr2[:, None] ** kk[None, :]                           # n varrho^(2k)
        ap2 = (pk.real ** 2 + pk.imag ** 2) / den
        eta = ap2.sum(axis=1) / m
        eta = np.maximum(eta, 1e-300)
        Mf = 1.0 + 1.0 / eta
        if jac:
            # d eta / d x_j  (Wirtinger);  d eta / d conj(x_j) is its conjugate
            t1 = np.einsum('bk,bkj->bj', np.conj(pk) * kk[None, :] / den, P[:, 0:m]) * wv[None, :]
            t2 = (ap2 * kk[None, :]).sum(axis=1) / vr2 / n
            eta_x = (t1 - t2[:, None] * np.conj(Xw)) / m
            dM = -eta_x / (eta ** 2)[:, None]
            dx = dx * Mf[:, None, None] + R[:, :, None] * dM[:, None, :]
            dxb = dxb * Mf[:, None, None] + R[:, :, None] * np.conj(dM)[:, None, :]
        R = R * Mf[:, None]
    r = np.concatenate([R.real, R.imag], axis=1)
    if rho0 is not None:
        r = np.concatenate([r, (wN * (rho2 / rho0 ** 2 - 1.0))[:, None]], axis=1)
    if not jac:
        return r, rel
    Ju = dx + dxb
    Jv = 1j * (dx - dxb)
    J = np.concatenate([np.concatenate([Ju.real, Jv.real], axis=2),
                        np.concatenate([Ju.imag, Jv.imag], axis=2)], axis=1)
    if rho0 is not None:
        gN = (2.0 * wN / rho0 ** 2)[:, None] * np.concatenate([Xw.real, Xw.imag], axis=1)
        J = np.concatenate([J, gN[:, None, :]], axis=1)
    return r, rel, J


def raw_jacobian(C, x):
    """Real Jacobian (2m x 2n) of x -> (Re E, Im E) at one configuration x (complex vector), unscaled."""
    X = np.asarray(x, complex)[None, :]
    E, F, A, Bc = eval_sys(C, X)
    Ju = A[0] + Bc[0]
    Jv = 1j * (A[0] - Bc[0])
    return np.block([[Ju.real, Jv.real], [Ju.imag, Jv.imag]])


def lm_solve(C, X0, cn, iters=300, lam0=1e-2, tol=1e-15, rho0=None, deflate=False, w=None):
    """Batched Levenberg-Marquardt.  rho0: None (free mode) or array (B,) of prescribed norms (slice mode).
    C may be (m, m) or per-start (B, m, m); cn scalar or (B,); w optional multiplicities (stratum search).
    Returns X (B, p), rel (B,) (un-deflated relative residual), merit (B,) = ||r||, number of iterations."""
    X = np.array(X0, dtype=complex)
    Bn, p_ = X.shape
    perC = (C.ndim == 3)
    cnv = np.broadcast_to(np.asarray(cn, float), (Bn,))
    lam = np.full(Bn, lam0)
    r, rel, J = resid_jac(C, X, cnv, rho0=rho0, deflate=deflate, w=w)
    f = (r * r).sum(axis=1)
    f = np.where(np.isfinite(f), f, np.inf)
    active = np.ones(Bn, dtype=bool)
    eye = np.eye(2 * p_)[None]
    it = 0
    fsnap = f.copy()
    for it in range(iters):
        if it > 0 and it % 30 == 0:
            # stagnation: the merit decreased by less than 1 per cent in 30 iterations and is not small.
            # (Convergence to a zero, even a degenerate one, is at least linear, so it is not cut off here.)
            active &= ~((f > 0.99 * fsnap) & (f > 1e-20))
            fsnap = f.copy()
        idx = np.nonzero(active)[0]
        if idx.size == 0:
            break
        Ja = J[idx]
        ra = r[idx]
        g = np.einsum('bij,bi->bj', Ja, ra)
        Am = np.einsum('bij,bik->bjk', Ja, Ja)
        dg = np.einsum('bii->bi', Am)
        damp = lam[idx][:, None] * (dg + 1e-10 * dg.max(axis=1, keepdims=True) + 1e-300)
        M = Am + damp[:, :, None] * eye
        okm = np.isfinite(M).all(axis=(1, 2)) & np.isfinite(g).all(axis=1)
        M[~okm] = eye[0]
        g[~okm] = 0.0
        try:
            step = np.linalg.solve(M, -g[:, :, None])[:, :, 0]
        except np.linalg.LinAlgError:
            step = np.zeros_like(g)
            for i in range(idx.size):
                try:
                    step[i] = np.linalg.solve(M[i], -g[i])
                except np.linalg.LinAlgError:
                    step[i] = 0.0
        bad = ~np.isfinite(step).all(axis=1)
        step[bad] = 0.0
        Xn = X[idx] + step[:, :p_] + 1j * step[:, p_:]
        rn, reln, Jn = resid_jac(C[idx] if perC else C, Xn, cnv[idx], rho0=None if rho0 is None else rho0[idx],
                                 deflate=deflate, w=w)
        fn = (rn * rn).sum(axis=1)
        acc = np.isfinite(fn) & (fn < f[idx]) & np.isfinite(Jn).all(axis=(1, 2))
        ia = idx[acc]
        X[ia] = Xn[acc]
        r[ia] = rn[acc]
        J[ia] = Jn[acc]
        rel[ia] = reln[acc]
        f[ia] = fn[acc]
        lam[ia] = np.maximum(lam[ia] / 5.0, 1e-14)
        ir = idx[~acc]
        lam[ir] = lam[ir] * 4.0
        # stopping: converged (and on the slice, if any), or damping exploded (stationary point of the merit)
        done = ((rel < tol) & ((f < 1e-26) if rho0 is not None and not deflate else True)) | (lam > 1e12) | (f < 1e-32)
        active &= ~done
    return X, rel, np.sqrt(f), it + 1


def merit_gradient_norm(C, X, cn, rho0=None, deflate=False, w=None):
    """||J^T r|| / ||r||: small at a stationary point of the merit function (used to describe near-solutions)."""
    r, rel, J = resid_jac(C, X, cn, rho0=rho0, deflate=deflate, w=w)
    g = np.einsum('bij,bi->bj', J, r)
    return np.linalg.norm(g, axis=1) / np.maximum(np.linalg.norm(r, axis=1), 1e-300)


def coef_family_batch(n, kappa, deltas):
    """Per-start profiles: stack of coef_family(n, kappa, delta) over an array of delta values, shape (B, m, m).
    (G_k is a polynomial in delta; the stack is assembled from its coefficient tensor.)"""
    m = n - 1
    deltas = np.asarray(deltas, float)
    T = np.zeros((m, m, m + 1))                      # T[k-1, d, p] = coefficient of t^d delta^p in G_k
    for k in range(1, m + 1):
        for b in range(0, (m - k) // 2 + 1):
            e = m - 2 * b - k
            g = gam(m, k, b) * (float(kappa) ** b)
            for i in range(e + 1):
                T[k - 1, b + i, e - i] += g * math.comb(e, i)
    pw = deltas[:, None] ** np.arange(m + 1)[None, :]
    return np.einsum('kdp,bp->bkd', T, pw)


# ----------------------------------------------------------------------------------------------------------------
# classification
# ----------------------------------------------------------------------------------------------------------------
def polygon_measure(X):
    """pm = max_{1<=k<=n-1} |sum_j x_j^k| / sum_j |x_j|^k.  For x != 0: pm = 0 iff x is a regular n-gon centred
    at 0 (Newton's identities), so pm is a distance-like quantity to the polygon family."""
    X = np.atleast_2d(np.asarray(X, complex))
    n = X.shape[1]
    pm = np.zeros(X.shape[0])
    P = np.ones_like(X)
    for k in range(1, n):
        P = P * X
        num = np.abs(P.sum(axis=1))
        den = np.abs(P).sum(axis=1)
        with np.errstate(divide='ignore', invalid='ignore'):
            pm = np.maximum(pm, np.where(den > 0, num / den, 1.0))
    return pm


def polygon_geometric(X, tol=1e-7):
    """Second, independent polygon test: all moduli equal and x_j^n all equal and the points pairwise distinct."""
    X = np.atleast_2d(np.asarray(X, complex))
    n = X.shape[1]
    r = np.abs(X)
    rm = r.mean(axis=1, keepdims=True)
    ok = (np.abs(r - rm) <= tol * rm).all(axis=1) & (rm[:, 0] > 0)
    with np.errstate(divide='ignore', invalid='ignore'):
        U = X / np.where(rm > 0, rm, 1.0)
    Un = U ** n
    ok &= (np.abs(Un - Un[:, :1]) <= n * tol * 10).all(axis=1)
    d = np.abs(U[:, :, None] - U[:, None, :]) + 10 * np.eye(n)[None]
    ok &= (d.min(axis=(1, 2)) > 0.5 * 2 * math.sin(math.pi / n))
    return ok


def polygon_class(x):
    """Label of the polygon class of a regular n-gon x (labelled): the permutation k_j with x_j = x_0 w^{k_j},
    normalised by k_0 = 0.  Returns a tuple (used to count how many of the (n-1)! classes were reached)."""
    x = np.asarray(x, complex)
    n = len(x)
    ang = np.angle(x / x[0])
    k = np.rint(ang * n / (2 * math.pi)).astype(int) % n
    return tuple(int(v) for v in k)


# ----------------------------------------------------------------------------------------------------------------
# random starts
# ----------------------------------------------------------------------------------------------------------------
START_TYPES = ('gauss', 'logmod', 'cluster', 'repeat', 'zeros', 'polypert', 'subpoly', 'symmetric', 'unequal')
DEFLATE_TYPES = ('gauss', 'logmod', 'cluster', 'repeat', 'zeros', 'subpoly', 'symmetric', 'unequal')


def make_starts(rng, n, B, scale, kind):
    """B starting configurations of the given kind; 'scale' is the natural length (sqrt(1+H) for the shifted system)."""
    s = scale * 10.0 ** rng.uniform(-1.5, 1.5, size=(B, 1))
    Z = (rng.normal(size=(B, n)) + 1j * rng.normal(size=(B, n))) / math.sqrt(2)
    if kind == 'gauss':
        return s * Z
    if kind == 'logmod':                       # very unequal moduli, 4 decades
        r = scale * 10.0 ** rng.uniform(-2, 2, size=(B, n))
        return r * np.exp(2j * math.pi * rng.uniform(size=(B, n)))
    if kind == 'unequal':                      # one or two points far away (or very close to 0), the rest O(s)
        X = s * Z
        fac = 10.0 ** (rng.choice([-3.0, -2.0, 2.0, 3.0], size=(B, 1)))
        X[:, :1] *= fac
        two = rng.uniform(size=B) < 0.4
        X[two, 1] *= fac[two, 0]
        return X
    if kind == 'cluster':                      # 1..3 tight clusters
        nc = rng.integers(1, 4, size=B)
        cent = s * (rng.normal(size=(B, 3)) + 1j * rng.normal(size=(B, 3))) / math.sqrt(2)
        lab = rng.integers(0, 3, size=(B, n)) % nc[:, None]
        pert = 10.0 ** rng.uniform(-4, -1, size=(B, 1))
        return np.take_along_axis(cent, lab, axis=1) + s * pert * Z
    if kind == 'repeat':                       # exactly repeated points: x_2 = x_1, sometimes more
        X = s * Z
        X[:, 1] = X[:, 0]
        u = rng.uniform(size=B)
        if n >= 4:
            a = u < 0.3
            X[a, 3] = X[a, 2]                  # two double points
        b = (u >= 0.3) & (u < 0.5)
        X[b, 2] = X[b, 0]                      # a triple point
        return X
    if kind == 'zeros':                        # 1 .. n-2 points exactly at the origin
        X = s * Z
        nz = rng.integers(1, max(2, n - 1), size=B)
        for i in range(B):
            X[i, rng.choice(n, size=nz[i], replace=False)] = 0.0
        return X
    if kind == 'polypert':                     # badly perturbed, relabelled regular n-gon
        X = np.empty((B, n), complex)
        for i in range(B):
            X[i] = np.exp(2j * math.pi * (rng.permutation(n) + rng.uniform()) / n)
        pert = 10.0 ** rng.uniform(-2, 0, size=(B, 1))
        return s * (X + pert * Z)
    if kind == 'subpoly':                      # regular (n-1)-gon plus one extra point, slightly perturbed
        X = np.empty((B, n), complex)
        for i in range(B):
            X[i, :n - 1] = np.exp(2j * math.pi * (np.arange(n - 1) + rng.uniform()) / (n - 1))
            X[i, n - 1] = rng.uniform(0, 3) * np.exp(2j * math.pi * rng.uniform())
            X[i] = X[i, rng.permutation(n)]
        pert = 10.0 ** rng.uniform(-3, -0.5, size=(B, 1))
        return s * (X + pert * Z)
    if kind == 'symmetric':                    # invariant under complex conjugation: real points and conjugate pairs
        X = s * Z
        npair = rng.integers(0, n // 2 + 1, size=B)
        for i in range(B):
            p = npair[i]
            X[i, 2 * p:] = X[i, 2 * p:].real * math.sqrt(2)
            X[i, 1:2 * p:2] = np.conj(X[i, 0:2 * p:2])
        return X
    raise ValueError(kind)


# ----------------------------------------------------------------------------------------------------------------
# one complete hunt
# ----------------------------------------------------------------------------------------------------------------
def hunt(C, cn, n, scale, per_kind, seed, mode='free', kinds=None, iters=300, tol_conv=1e-12, tol_poly=1e-7,
         chunk=6000, keep=5, decades=2.0):
    """Run the solver from per_kind starts of every kind.
    mode 'free' | 'slice' | 'deflate' (see the module docstring); in the last two the prescribed norm of each
    start is scale * 10^U(-decades, decades) and the start is rescaled to that norm.
    'converged' means UN-deflated relative residual max_k |E_k| / sum_j f_k(r_j) < tol_conv (and, on a slice,
    the norm constraint satisfied).  A converged end state is a 'polygon' if both polygon tests accept it.
    Returns a dict with counts, the polygon classes reached, the best non-polygonal end states and the list of
    suspicious end states (converged non-polygons, or rel < 1e-7 without being a polygon)."""
    rng = np.random.default_rng(seed)
    if kinds is None:
        kinds = DEFLATE_TYPES if mode == 'deflate' else START_TYPES
    tot = dict(starts=0, converged=0, polygons=0, others=0)
    bykind = {}
    classes = set()
    best_np = []
    suspicious = []
    min_rel_np = np.inf
    min_rel_far = np.inf            # among end states with pm >= 0.05 (clearly not near a polygon)
    for kind in kinds:
        cnt = dict(starts=0, converged=0, polygons=0, others=0, minrel_np=np.inf)
        done = 0
        while done < per_kind:
            Bn = min(chunk, per_kind - done)
            X0 = make_starts(rng, n, Bn, scale, kind)
            rho0 = None
            if mode in ('slice', 'deflate'):
                rho0 = scale * 10.0 ** rng.uniform(-decades, decades, size=Bn)
                nrm = np.sqrt((np.abs(X0) ** 2).sum(axis=1))
                X0 = X0 * (rho0 / np.maximum(nrm, 1e-300))[:, None]
            X, rel, mer, nit = lm_solve(C, X0, cn, iters=iters, rho0=rho0, deflate=(mode == 'deflate'))
            need = (rel >= tol_conv) & (rel < 1e-3)          # close to a zero but not converged: polish
            if need.any():
                X2, rel2, mer2, _ = lm_solve(C, X[need], cn, iters=800, lam0=1e-6,
                                             rho0=None if rho0 is None else rho0[need], deflate=(mode == 'deflate'))
                X[need], rel[need] = X2, rel2
            pm = polygon_measure(X)
            geo = polygon_geometric(X, tol=1e-6)
            conv = rel < tol_conv
            if rho0 is not None:
                nrm = np.sqrt((np.abs(X) ** 2).sum(axis=1))
                conv &= np.abs(nrm / rho0 - 1.0) < 1e-6
            poly = conv & (pm < tol_poly) & geo
            oth = conv & ~poly
            cnt['starts'] += Bn
            cnt['converged'] += int(conv.sum())
            cnt['polygons'] += int(poly.sum())
            cnt['others'] += int(oth.sum())
            for i in np.nonzero(poly)[0][:600]:
                classes.add(polygon_class(X[i]))
            npm = ~poly & np.isfinite(rel)
            if npm.any():
                relnp = np.where(npm, rel, np.inf)
                cnt['minrel_np'] = min(cnt['minrel_np'], float(relnp.min()))
                far = npm & (pm >= 0.05)
                if far.any():
                    min_rel_far = min(min_rel_far, float(rel[far].min()))
                order = np.argsort(relnp)[:keep]
                for i in order:
                    if np.isfinite(relnp[i]):
                        best_np.append((float(rel[i]), float(pm[i]), kind, X[i].copy()))
            for i in np.nonzero(oth | ((rel < 1e-7) & ~poly))[0]:
                suspicious.append((float(rel[i]), float(pm[i]), kind, X[i].copy()))
            done += Bn
        bykind[kind] = cnt
        for key in ('starts', 'converged', 'polygons', 'others'):
            tot[key] += cnt[key]
        min_rel_np = min(min_rel_np, cnt['minrel_np'])
    best_np.sort(key=lambda z: z[0])
    tot['minrel_np'] = min_rel_np
    tot['minrel_far'] = min_rel_far
    return dict(total=tot, bykind=bykind, classes=classes, best_np=best_np[:keep], suspicious=suspicious, mode=mode)


def fmt_total(tag, res):
    t = res['total']
    return (f"{tag} [{res['mode']}]: starts {t['starts']}, converged {t['converged']}, polygons {t['polygons']}, "
            f"others {t['others']}, min rel.res. of non-polygon end states {t['minrel_np']:.3e} "
            f"(with pm>=0.05: {t['minrel_far']:.3e}), classes {len(res['classes'])}, "
            f"suspicious {len(res['suspicious'])}")


def add_totals(acc, res):
    """Accumulate the totals of several hunts (acc is a dict created by new_totals())."""
    t = res['total']
    for key in ('starts', 'converged', 'polygons', 'others'):
        acc[key] += t[key]
    acc['minrel_np'] = min(acc['minrel_np'], t['minrel_np'])
    acc['minrel_far'] = min(acc['minrel_far'], t['minrel_far'])
    acc['suspicious'] += len(res['suspicious'])
    return acc


def new_totals():
    return dict(starts=0, converged=0, polygons=0, others=0, minrel_np=np.inf, minrel_far=np.inf, suspicious=0,
                confirmed_nonpolygon=0)


def fmt_acc(tag, acc):
    return (f"TOTAL {tag}: starts {acc['starts']}, converged {acc['converged']}, polygons {acc['polygons']}, "
            f"others {acc['others']}, smallest rel.residual among non-polygon end states {acc['minrel_np']:.3e} "
            f"(with pm>=0.05: {acc['minrel_far']:.3e}), suspicious {acc['suspicious']}, "
            f"mp-confirmed non-polygonal solutions {acc['confirmed_nonpolygon']}")


# ----------------------------------------------------------------------------------------------------------------
# mpmath: independent evaluation and refinement
# ----------------------------------------------------------------------------------------------------------------
def mp_E(n, kappa, delta, x):
    """E_k, k = 1..m, of the family eq:Ffamily in mpmath; also F_k = sum_j |x_j|^k G_k(|x_j|^2)."""
    m = n - 1
    E, F = [], []
    for k in range(1, m + 1):
        s = mp.mpc(0)
        f = mp.mpf(0)
        for xj in x:
            t = mp.re(xj) ** 2 + mp.im(xj) ** 2
            G = mp.mpf(0)
            for b in range(0, (m - k) // 2 + 1):
                G += gam(m, k, b) * mp.mpf(kappa) ** b * t ** b * (mp.mpf(delta) + t) ** (m - 2 * b - k)
            s += xj ** k * G
            f += abs(xj) ** k * abs(G)
        E.append(s)
        F.append(f)
    return E, F


def mp_rel(n, kappa, delta, x):
    E, F = mp_E(n, kappa, delta, x)
    return max(abs(e) / f if f > 0 else mp.inf for e, f in zip(E, F))


def mp_circle_osc(n, H, x, N=None):
    """Directly from the definition of the problem: oscillation (max-min)/mean of
    f_x(z) = sum_j (H + |z - x_j|^2)^(n-1) over N equispaced points of the unit circle (N >= 2n)."""
    m = n - 1
    N = N or 4 * n
    vals = []
    for p in range(N):
        z = mp.expjpi(mp.mpf(2 * p) / N)
        vals.append(sum((mp.mpf(H) + abs(z - xj) ** 2) ** m for xj in x))
    mean = sum(vals) / N
    return (max(vals) - min(vals)) / mean


def mp_jac(n, kappa, delta, x):
    """Real Jacobian (2m x 2n) of (Re E, Im E) in mpmath, by the Wirtinger formulas."""
    m = n - 1
    J = mp.zeros(2 * m, 2 * n)
    for k in range(1, m + 1):
        for j, xj in enumerate(x):
            t = mp.re(xj) ** 2 + mp.im(xj) ** 2
            G = mp.mpf(0)
            Gp = mp.mpf(0)
            for b in range(0, (m - k) // 2 + 1):
                e = m - 2 * b - k
                c = gam(m, k, b) * mp.mpf(kappa) ** b
                G += c * t ** b * (mp.mpf(delta) + t) ** e
                if b >= 1:
                    Gp += c * b * t ** (b - 1) * (mp.mpf(delta) + t) ** e
                if e >= 1:
                    Gp += c * t ** b * e * (mp.mpf(delta) + t) ** (e - 1)
            a = xj ** (k - 1) * (k * G + t * Gp)
            bc = xj ** (k + 1) * Gp
            du = a + bc
            dv = mp.mpc(0, 1) * (a - bc)
            J[k - 1, j] = mp.re(du)
            J[k - 1, n + j] = mp.re(dv)
            J[m + k - 1, j] = mp.im(du)
            J[m + k - 1, n + j] = mp.im(dv)
    return J


def mp_refine(n, kappa, delta, x0, steps=40, dps=50):
    """Damped least-squares Newton refinement in mpmath (works also at critical solutions, where the plain
    minimum-norm Newton step is singular).  Returns (x, relative residual)."""
    mp.mp.dps = dps
    m = n - 1
    x = [mp.mpc(complex(v)) for v in x0]
    lam = mp.mpf('1e-6')
    best = mp_rel(n, kappa, delta, x)
    for _ in range(steps):
        E, F = mp_E(n, kappa, delta, x)
        r = mp.matrix([mp.re(e) / f for e, f in zip(E, F)] + [mp.im(e) / f for e, f in zip(E, F)])
        J = mp_jac(n, kappa, delta, x)
        for k in range(m):
            for c in range(2 * n):
                J[k, c] /= F[k]
                J[m + k, c] /= F[k]
        M = J * J.T
        for i in range(2 * m):
            M[i, i] += lam * (M[i, i] + mp.mpf('1e-60'))
        try:
            y = mp.lu_solve(M, -r)
        except ZeroDivisionError:
            lam *= 100
            continue
        dx = J.T * y
        xn = [x[j] + mp.mpc(dx[j], dx[n + j]) for j in range(n)]
        rn = mp_rel(n, kappa, delta, xn)
        if rn < best:
            x, best = xn, rn
            lam = max(lam / 100, mp.mpf(10) ** (-dps))
        else:
            lam *= 100
            if lam > 1e20:
                break
        if best < mp.mpf(10) ** (-(dps - 8)):
            break
    return x, best


def sample_H(rng, B, Hmax_lin):
    """Random shifts: 15% H = 0, 70% log-uniform in [1e-3, 1e3], 15% uniform in [0, Hmax_lin]."""
    u = rng.uniform(size=B)
    return np.where(u < 0.15, 0.0,
                    np.where(u < 0.85, 10.0 ** rng.uniform(-3, 3, size=B), rng.uniform(0, Hmax_lin, size=B)))


def partitions(total, maxpart=None):
    """All partitions of 'total' as non-increasing tuples."""
    if maxpart is None:
        maxpart = total
    if total == 0:
        yield ()
        return
    for first in range(min(total, maxpart), 0, -1):
        for rest in partitions(total - first, first):
            yield (first,) + rest


def strata(n):
    """All degenerate strata of configurations of n points: (w, z) with multiplicities w (non-increasing, sum
    n - z) of the distinct NONZERO points and z points at the origin, excluding the generic stratum w = (1,..,1),
    z = 0.  At least one nonzero point."""
    out = []
    for z in range(0, n):
        for w in partitions(n - z):
            if z == 0 and all(v == 1 for v in w):
                continue
            out.append((w, z))
    return out


def hunt_scan(n, per_kind, seed, mode='slice', w=None, kinds=None, Hmax_lin=10.0, iters=300, decades=2.0,
              chunk=6000, tol_conv=1e-12, tol_poly=1e-7, keep=5, Hfixed=None):
    """Like hunt(), for the shifted system with a RANDOM shift H for every start (sample_H), or with the fixed
    shift Hfixed.  With multiplicities w (tuple of positive integers, sum <= n) the search runs on the stratum of
    configurations whose distinct nonzero points have these multiplicities, the remaining n - sum(w) points being
    at the origin; on such a stratum there are no regular n-gons, so every converged end state counts as 'other'.
    Returns counts, the lowest end states (rel, pm, kind, x, H) and the suspicious ones."""
    rng = np.random.default_rng(seed)
    generic = w is None
    p_ = n if generic else len(w)
    wv = None if generic else np.asarray(w, float)
    if kinds is None:
        if generic:
            kinds = DEFLATE_TYPES if mode == 'deflate' else START_TYPES
        else:
            kinds = ('gauss', 'logmod', 'cluster', 'symmetric', 'unequal') if p_ >= 2 else ('gauss',)
    tot = dict(starts=0, converged=0, polygons=0, others=0, minrel_np=np.inf, minrel_far=np.inf)
    best = []
    suspicious = []
    classes = set()
    H_all = []
    rel_all = []
    for kind in kinds:
        done = 0
        while done < per_kind:
            Bn = min(chunk, per_kind - done)
            H = sample_H(rng, Bn, Hmax_lin) if Hfixed is None else np.full(Bn, float(Hfixed))
            delta = H + 1.0
            scale = np.sqrt(delta)
            C = coef_family_batch(n, 1.0, delta)
            X0 = make_starts(rng, p_, Bn, 1.0, kind) * scale[:, None]
            rho0 = None
            if mode in ('slice', 'deflate'):
                rho0 = scale * 10.0 ** rng.uniform(-decades, decades, size=Bn)
                ww = np.ones(p_) if generic else wv
                nrm = np.sqrt((np.abs(X0) ** 2 * ww[None, :]).sum(axis=1))
                X0 = X0 * (rho0 / np.maximum(nrm, 1e-300))[:, None]
            X, rel, mer, nit = lm_solve(C, X0, delta, iters=iters, rho0=rho0, deflate=(mode == 'deflate'), w=wv)
            need = (rel >= tol_conv) & (rel < 1e-3)          # close to a zero but not converged: polish
            if need.any():
                X2, rel2, mer2, _ = lm_solve(C[need], X[need], delta[need], iters=800, lam0=1e-6,
                                             rho0=None if rho0 is None else rho0[need],
                                             deflate=(mode == 'deflate'), w=wv)
                X[need], rel[need] = X2, rel2
            conv = rel < tol_conv
            if rho0 is not None:
                ww = np.ones(p_) if generic else wv
                nrm = np.sqrt((np.abs(X) ** 2 * ww[None, :]).sum(axis=1))
                conv &= np.abs(nrm / rho0 - 1.0) < 1e-6
            if generic:
                pm = polygon_measure(X)
                poly = conv & (pm < tol_poly) & polygon_geometric(X, tol=1e-6)
                for i in np.nonzero(poly)[0][:600]:
                    classes.add(polygon_class(X[i]))
            else:
                pm = np.ones(Bn)
                poly = np.zeros(Bn, dtype=bool)
            oth = conv & ~poly
            tot['starts'] += Bn
            tot['converged'] += int(conv.sum())
            tot['polygons'] += int(poly.sum())
            tot['others'] += int(oth.sum())
            npm = ~poly & np.isfinite(rel)
            if npm.any():
                relnp = np.where(npm, rel, np.inf)
                tot['minrel_np'] = min(tot['minrel_np'], float(relnp.min()))
                far = npm & (pm >= 0.05)
                if far.any():
                    tot['minrel_far'] = min(tot['minrel_far'], float(rel[far].min()))
                for i in np.argsort(relnp)[:keep]:
                    if np.isfinite(relnp[i]):
                        best.append((float(rel[i]), float(pm[i]), kind, X[i].copy(), float(H[i])))
            for i in np.nonzero(oth | ((rel < 1e-7) & ~poly))[0]:
                suspicious.append((float(rel[i]), float(pm[i]), kind, X[i].copy(), float(H[i])))
            H_all.append(H[npm])
            rel_all.append(rel[npm])
            done += Bn
    best.sort(key=lambda t_: t_[0])
    return dict(total=tot, best_np=best[:keep], suspicious=suspicious, classes=classes, mode=mode, w=w,
                H_np=np.concatenate(H_all) if H_all else np.zeros(0),
                rel_np=np.concatenate(rel_all) if rel_all else np.zeros(0))


def expand_multiset(x, w, n):
    """The n-point configuration with x_j repeated w_j times and the remaining points at the origin."""
    out = []
    for xj, wj in zip(x, w):
        out += [complex(xj)] * int(wj)
    out += [0j] * (n - len(out))
    return np.array(out)


MODE_SEED = {'free': 0, 'slice': 1, 'deflate': 2}


def full_hunt(tag, n, kappa, delta, scale, per_kind, seed, modes=('free', 'slice', 'deflate'), H=None,
              decades=2.0, iters=300, acc=None, show_kinds=False):
    """Hunt for non-polygonal solutions of the family eq:Ffamily with parameters (kappa, delta) in the given modes.
    per_kind: dict mode -> number of starts per start kind.  Prints one line per mode; suspicious end states are
    refined with mpmath (50 digits) and reported.  Returns the accumulated totals (see new_totals)."""
    C = coef_family(n, kappa, delta)
    cn = abs(float(delta))
    if acc is None:
        acc = new_totals()
    classes = set()
    for mode in modes:
        if per_kind.get(mode, 0) <= 0:
            continue
        res = hunt(C, cn, n, scale, per_kind[mode], 1000 * seed + MODE_SEED[mode], mode=mode, decades=decades,
                   iters=iters)
        classes |= res['classes']
        print('  ' + fmt_total(tag, res), flush=True)
        if show_kinds:
            for kind, c in res['bykind'].items():
                print(f"      {kind:10s} starts {c['starts']:6d} converged {c['converged']:6d} polygons "
                      f"{c['polygons']:6d} others {c['others']:3d} min rel (non-polygon) {c['minrel_np']:.3e}")
        add_totals(acc, res)
        if res['suspicious']:
            npoly, nnot, confirmed = resolve_suspicious(n, kappa, delta, res['suspicious'], H=H)
            print(f"      suspicious end states: {len(res['suspicious'])}; refined with mpmath (up to 25): "
                  f"{npoly} are polygons, {nnot} are not solutions, {len(confirmed)} NON-POLYGONAL SOLUTIONS")
            for (xc, rr, pmr, osc, kind) in confirmed:
                acc['confirmed_nonpolygon'] += 1
                print(f"      !!! NON-POLYGONAL SOLUTION ({kind}): rel {mp.nstr(rr, 3)}, pm {pmr:.3e}, "
                      f"osc of f on the circle {None if osc is None else mp.nstr(osc, 3)}\n          x = {list(xc)}")
    acc.setdefault('classes', set())
    acc['classes'] |= classes
    return acc


def resolve_suspicious(n, kappa, delta, suspicious, limit=25, dps=50, H=None):
    """mpmath refinement of suspicious end states.  Returns (n_polygon, n_not_a_solution, confirmed) where
    'confirmed' lists (x, rel, pm[, oscillation of f on the circle]) of NON-polygonal solutions confirmed at
    'dps' digits (none are expected)."""
    npoly = nnot = 0
    confirmed = []
    order = sorted(range(len(suspicious)), key=lambda i: suspicious[i][0])[:limit]
    for i in order:
        rel, pm, kind, x = suspicious[i]
        xr, rr = mp_refine(n, kappa, delta, x, dps=dps)
        xc = np.array([complex(v) for v in xr])
        pmr = float(polygon_measure(xc)[0])
        if rr < mp.mpf(10) ** (-(dps - 12)):
            if pmr < 1e-9 and bool(polygon_geometric(xc, tol=1e-6)[0]):
                npoly += 1
            else:
                osc = mp_circle_osc(n, H, xr) if H is not None else None
                confirmed.append((xc, rr, pmr, osc, kind))
        else:
            nnot += 1
    return npoly, nnot, confirmed
