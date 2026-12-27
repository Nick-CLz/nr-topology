"""Common routines of the referee scripts R09-topneg-falsify_*.py.

Written independently of code/check_proof.py.  Everything is derived from the
statements in paper/main.tex:

  E_k(x;H)      = sum_j x_j^k sum_l gamma_{k,l} |x_j|^{2l} (H+1+|x_j|^2)^{m-2l-k}
  Psi_k(a;b,s)  = sum_j a_j^k sum_l gamma_{k,l} s^l (1-s)^{l_k-l} |a_j|^{2l}
                                   (b+(1-b)|a_j|^2)^{m-2l-k}
  gamma_{k,l}   = m!/(l! (l+k)! (m-2l-k)!),  m = n-1,  l_k = floor((m-k)/2).

Both are instances of the "general system"

  F_k(a) = sum_j a_j^k G_k(|a_j|^2),
  G_k(t) = sum_l gamma_{k,l} W_{k,l} t^l (P + Q t)^{m-2l-k}

with  (P,Q,W) = (H+1, 1, 1)                      for E,
      (P,Q,W) = (b, 1-b, s^l (1-s)^{l_k-l})      for Psi.

The module contains: a batched evaluation with Jacobian (numpy), a batched
Levenberg-Marquardt / minimum-norm Gauss-Newton solver, the exact distance to
the set of labelled regular n-gons, and an mpmath polisher.
"""
import itertools
import math

import numpy as np
import mpmath as mp


# --------------------------------------------------------------------------
# tables
# --------------------------------------------------------------------------
def gamma_table(n):
    """list of (k, l, e, gamma, lk) with e = m-2l-k, for 1 <= k <= m."""
    m = n - 1
    tab = []
    for k in range(1, m + 1):
        lk = (m - k) // 2
        for l in range(lk + 1):
            e = m - 2 * l - k
            g = math.factorial(m) // (math.factorial(l) * math.factorial(l + k) * math.factorial(e))
            tab.append((k, l, e, g, lk))
    return tab


_PERM_CACHE = {}


def perm_table(n):
    """complex array (n, (n-1)!) with columns conj(omega^{sigma(j)}), sigma(0)=0."""
    if n not in _PERM_CACHE:
        om = np.exp(2j * np.pi * np.arange(n) / n)
        cols = []
        for p in itertools.permutations(range(1, n)):
            sig = (0,) + p
            cols.append(np.conj(om[list(sig)]))
        _PERM_CACHE[n] = np.array(cols).T.copy()
    return _PERM_CACHE[n]


def dist_regular(x, chunk=4000):
    """Exact distance of x (complex (N,n)) to the cone R_n of labelled regular
    n-gons:  dist^2 = |x|^2 - max_sigma |<x, w_sigma>|^2 / n.
    Also returns dist(a, R_n cap S) for a = x/|x|:  2 - 2 max|<a,w>|/sqrt(n)."""
    x = np.atleast_2d(x)
    N, n = x.shape
    W = perm_table(n)
    arg = np.empty(N, dtype=int)
    for i in range(0, N, chunk):
        arg[i:i + chunk] = np.abs(x[i:i + chunk] @ W).argmax(axis=1)
    # the nearest points are computed explicitly, so that small distances are
    # accurate to rounding (the closed formula loses half of the digits)
    w = np.conj(W[:, arg]).T                      # (N,n): w_sigma
    ip = (x * np.conj(w)).sum(axis=1)             # <x, w_sigma>
    lam = ip / n
    d_cone = np.linalg.norm(x - lam[:, None] * w, axis=1)
    nx = np.linalg.norm(x, axis=1)
    with np.errstate(invalid="ignore", divide="ignore"):
        a = x / nx[:, None]
        ph = np.where(np.abs(ip) > 0, ip / np.abs(ip), 1.0)
        d_sph = np.linalg.norm(a - ph[:, None] * w / np.sqrt(n), axis=1)
    return d_cone, d_sph


def power_sum_defect(a):
    """max_k |sum_j a_j^k| for k=1..n-1 (a on the unit sphere): zero iff the
    multiset {a_j} is the root set of z^n - c."""
    a = np.atleast_2d(a)
    n = a.shape[1]
    p = np.ones_like(a)
    worst = np.zeros(a.shape[0])
    for k in range(1, n):
        p = p * a
        worst = np.maximum(worst, np.abs(p.sum(axis=1)))
    return worst


# --------------------------------------------------------------------------
# batched evaluation of the general system
# --------------------------------------------------------------------------
def eval_general(a, P, Q, W, n, jac=True):
    """a complex (N,n);  P, Q arrays (N,1) (or scalars);  W dict (k,l) -> array
    (N,1) or scalar (the weight W_{k,l}; gamma is supplied here).
    Returns F (N,m) and, if jac, A, B (N,m,n) with
        dF_k = sum_j A_kj da_j + B_kj d conj(a_j)."""
    m = n - 1
    N = a.shape[0]
    tau = a.real ** 2 + a.imag ** 2
    base = P + Q * tau
    apow = [np.ones_like(a)]
    for _ in range(m + 1):
        apow.append(apow[-1] * a)
    tpow = [np.ones_like(tau)]
    bpow = [np.ones_like(tau)]
    for _ in range(m):
        tpow.append(tpow[-1] * tau)
        bpow.append(bpow[-1] * base)
    F = np.zeros((N, m), dtype=complex)
    A = np.zeros((N, m, n), dtype=complex) if jac else None
    B = np.zeros((N, m, n), dtype=complex) if jac else None
    G = {}
    Gp = {}
    for (k, l, e, g, lk) in gamma_table(n):
        w = g * W[(k, l)]
        G[k] = G.get(k, 0.0) + w * tpow[l] * bpow[e]
        if jac:
            t = 0.0
            if l > 0:
                t = t + l * tpow[l - 1] * bpow[e]
            if e > 0:
                t = t + e * Q * tpow[l] * bpow[e - 1]
            Gp[k] = Gp.get(k, 0.0) + w * t
    for k in range(1, m + 1):
        F[:, k - 1] = (apow[k] * G[k]).sum(axis=1)
        if jac:
            A[:, k - 1, :] = apow[k - 1] * (k * G[k] + tau * Gp[k])
            B[:, k - 1, :] = apow[k + 1] * Gp[k]
    return (F, A, B) if jac else F


def weights_psi(n, beta, s):
    """beta, s arrays (N,1) or scalars."""
    W = {}
    for (k, l, e, g, lk) in gamma_table(n):
        W[(k, l)] = s ** l * (1.0 - s) ** (lk - l)
    return beta, 1.0 - beta, W


def weights_E(n, H):
    W = {}
    for (k, l, e, g, lk) in gamma_table(n):
        W[(k, l)] = 1.0
    return H + 1.0, 1.0, W


def chart(H, rho):
    """(H, rho=|x|) -> (beta, s, c, D) of Section 9.6 (H >= -1, rho > 0)."""
    D = 1.0 + H + rho ** 2
    beta = (1.0 + H) / D
    c = rho ** 2 / D ** 2
    s = c / (1.0 + c)
    return beta, s, c, D


def psi(a, beta, s, jac=False):
    n = a.shape[1]
    P, Q, W = weights_psi(n, beta, s)
    return eval_general(a, P, Q, W, n, jac=jac)


def E_direct(x, H, jac=False):
    n = x.shape[1]
    P, Q, W = weights_E(n, H)
    return eval_general(x, P, Q, W, n, jac=jac)


def E_fft(x, H, M=64):
    """Independent evaluation of E_k: (-1)^k E_k is the coefficient of
    exp(-ik theta) of sum_j (H+|exp(i theta)-x_j|^2)^(n-1); one point x (n,)."""
    n = len(x)
    th = 2 * np.pi * np.arange(M) / M
    z = np.exp(1j * th)
    f = ((H + np.abs(z[:, None] - x[None, :]) ** 2) ** (n - 1)).sum(axis=1)
    out = []
    for k in range(1, n):
        coef = (f * np.exp(1j * k * th)).mean()
        out.append((-1) ** k * coef)
    return np.array(out)


def row_scale(n, beta, s):
    """Positive constants by which the equations are multiplied in the
    searches:  n^(k/2) / G_k(1/n; beta, s),  where
        Psi_k = sum_j a_j^k G_k(|a_j|^2).
    On the unit sphere |a_j| ~ n^(-1/2); the unscaled Psi_k are of very
    different sizes, depending on k and on (beta,s).  The scaling does not
    change the zeros, only the conditioning of the least-squares problem.
    beta, s: arrays (N,) -> array (N,m)."""
    beta = np.asarray(beta, dtype=float).reshape(-1)
    s = np.asarray(s, dtype=float).reshape(-1)
    m = n - 1
    tau = 1.0 / n
    G = np.zeros((beta.shape[0], m))
    for (k, l, e, g, lk) in gamma_table(n):
        G[:, k - 1] += g * s ** l * (1.0 - s) ** (lk - l) * tau ** l * (beta + (1.0 - beta) * tau) ** e
    return n ** (np.arange(1, m + 1) / 2.0)[None, :] / G


def real_system(a, F, A, B, sphere_r2=None, rs=None):
    """real residual vector and Jacobian w.r.t. (Re a, Im a).  If sphere_r2 is
    given (array (N,) or scalar) the row (|a|^2 - r2)/2 is appended.  rs:
    optional array (m,) or (N,m) of positive row scales."""
    N, n = a.shape
    m = n - 1
    if rs is not None:
        rs = np.asarray(rs)
        if rs.ndim == 1:
            rs = rs[None, :]
        F = F * rs
        A = A * rs[:, :, None]
        B = B * rs[:, :, None]
    rows = 2 * m + (0 if sphere_r2 is None else 1)
    R = np.empty((N, rows))
    J = np.empty((N, rows, 2 * n))
    R[:, 0:2 * m:2] = F.real
    R[:, 1:2 * m:2] = F.imag
    S = A + B
    D = A - B
    J[:, 0:2 * m:2, :n] = S.real
    J[:, 0:2 * m:2, n:] = -D.imag
    J[:, 1:2 * m:2, :n] = S.imag
    J[:, 1:2 * m:2, n:] = D.real
    if sphere_r2 is not None:
        R[:, -1] = 0.5 * ((a.real ** 2 + a.imag ** 2).sum(axis=1) - sphere_r2)
        J[:, -1, :n] = a.real
        J[:, -1, n:] = a.imag
    return R, J


# --------------------------------------------------------------------------
# batched Levenberg-Marquardt with minimum-norm steps
# --------------------------------------------------------------------------
def lm_solve(fun, u0, maxit=300, ftol=1e-14, lam0=1e-2, lam_max=1e12):
    """Minimise |R(u)| for many starts at once.
    fun(u, idx) -> (R (K,r), J (K,r,d)) for the rows idx of the batch.
    Step: -J^T (J J^T + lam*tr*I)^{-1} R  (minimum-norm Gauss-Newton as lam->0;
    the rotation gauge needs no fixing).  Returns u, |R|, iterations used, lam."""
    u = np.array(u0, dtype=float)
    N = u.shape[0]
    idx_all = np.arange(N)
    R, J = fun(u, idx_all)
    r = R.shape[1]
    eye = np.eye(r)
    nR = np.linalg.norm(R, axis=1)
    lam = np.full(N, lam0)
    its = np.zeros(N, dtype=int)
    active = nR > ftol
    for it in range(maxit):
        idx = np.nonzero(active)[0]
        if idx.size == 0:
            break
        Ji = J[idx]
        Ri = R[idx]
        JJt = Ji @ Ji.transpose(0, 2, 1)
        tr = np.trace(JJt, axis1=1, axis2=2) / r + 1e-300
        M = JJt + (lam[idx] * tr)[:, None, None] * eye
        try:
            y = np.linalg.solve(M, Ri[:, :, None])[:, :, 0]
        except np.linalg.LinAlgError:
            y = np.zeros_like(Ri)
            for q in range(idx.size):
                y[q] = np.linalg.lstsq(M[q], Ri[q], rcond=None)[0]
        step = -(Ji.transpose(0, 2, 1) @ y[:, :, None])[:, :, 0]
        un = u[idx] + step
        Rn, Jn = fun(un, idx)
        nRn = np.linalg.norm(Rn, axis=1)
        ok = np.isfinite(nRn) & (nRn < nR[idx])
        acc = idx[ok]
        u[acc] = un[ok]
        R[acc] = Rn[ok]
        J[acc] = Jn[ok]
        nR[acc] = nRn[ok]
        lam[acc] = np.maximum(lam[acc] / 5.0, 1e-16)
        rej = idx[~ok]
        lam[rej] = lam[rej] * 4.0
        its[idx] += 1
        active[idx] = (nR[idx] > ftol) & (lam[idx] < lam_max)
    return u, nR, its, lam


def make_fun_psi(n, beta, s, sphere_r2=1.0, rs=None):
    """residual function for Psi(.;beta,s) on the unit sphere; beta, s arrays (N,)."""
    beta = np.asarray(beta, dtype=float).reshape(-1, 1)
    s = np.asarray(s, dtype=float).reshape(-1, 1)

    def fun(u, idx):
        a = u[:, :n] + 1j * u[:, n:]
        P, Q, W = weights_psi(n, beta[idx], s[idx])
        F, A, B = eval_general(a, P, Q, W, n)
        rsi = rs[idx] if (rs is not None and np.ndim(rs) == 2) else rs
        return real_system(a, F, A, B, sphere_r2=sphere_r2, rs=rsi)

    return fun


def make_fun_general(n, P, Q, W, sphere_r2=None, rs=None):
    """residual function for a general system with per-start parameters
    P, Q arrays (N,), W dict (k,l)->array (N,) or scalar."""
    P = np.asarray(P, dtype=float).reshape(-1, 1)
    Q = np.asarray(Q, dtype=float).reshape(-1, 1) * np.ones_like(P)
    Wc = {}
    for key, val in W.items():
        Wc[key] = np.asarray(val, dtype=float).reshape(-1, 1) * np.ones_like(P)
    r2 = None if sphere_r2 is None else np.asarray(sphere_r2, dtype=float) * np.ones(P.shape[0])

    def fun(u, idx):
        a = u[:, :n] + 1j * u[:, n:]
        Wi = {key: val[idx] for key, val in Wc.items()}
        F, A, B = eval_general(a, P[idx], Q[idx], Wi, n)
        rsi = rs[idx] if (rs is not None and np.ndim(rs) == 2) else rs
        return real_system(a, F, A, B, sphere_r2=None if r2 is None else r2[idx], rs=rsi)

    return fun


def psi_param_derivs(a, beta, s):
    """dPsi/dbeta and dPsi/ds (complex (N,m) each); beta, s arrays (N,1)."""
    N, n = a.shape
    m = n - 1
    tau = a.real ** 2 + a.imag ** 2
    base = beta + (1.0 - beta) * tau
    apow = [np.ones_like(a)]
    for _ in range(m):
        apow.append(apow[-1] * a)
    dB = np.zeros((N, m), dtype=complex)
    dS = np.zeros((N, m), dtype=complex)
    for (k, l, e, g, lk) in gamma_table(n):
        w = s ** l * (1.0 - s) ** (lk - l)
        if e > 0:
            dB[:, k - 1] += (apow[k] * (g * w * tau ** l * e * base ** (e - 1) * (1.0 - tau))).sum(axis=1)
        ws = 0.0
        if l > 0:
            ws = ws + l * s ** (l - 1) * (1.0 - s) ** (lk - l)
        if lk - l > 0:
            ws = ws - (lk - l) * s ** l * (1.0 - s) ** (lk - l - 1)
        dS[:, k - 1] += (apow[k] * (g * ws * tau ** l * base ** e)).sum(axis=1)
    return dB, dS


def make_fun_psi_free(n, H, rs=None):
    """Residual for the unknowns (Re a, Im a, t), rho = exp(t) = |x| free:
    Psi(a; beta(H,rho), s(H,rho)) = 0 and |a|^2 = 1.  H array (N,), H >= -1.
    d beta/dt = -2 beta (1-beta),  d s/dt = 2 s (1-s) (2 beta - 1).
    rs: fixed row scales (they are NOT functions of t here)."""
    H = np.asarray(H, dtype=float).reshape(-1, 1)

    def fun(u, idx):
        a = u[:, :n] + 1j * u[:, n:2 * n]
        t = np.clip(u[:, 2 * n:2 * n + 1], -80.0, 80.0)
        rho = np.exp(t)
        beta, s, c, D = chart(H[idx], rho)
        P, Q, W = weights_psi(n, beta, s)
        F, A, B = eval_general(a, P, Q, W, n)
        rsi = rs[idx] if (rs is not None and np.ndim(rs) == 2) else rs
        R, J0 = real_system(a, F, A, B, sphere_r2=1.0, rs=rsi)
        dB, dS = psi_param_derivs(a, beta, s)
        dt = dB * (-2.0 * beta * (1.0 - beta)) + dS * (2.0 * s * (1.0 - s) * (2.0 * beta - 1.0))
        if rsi is not None:
            dt = dt * (rsi if np.ndim(rsi) == 2 else rsi[None, :])
        m = n - 1
        J = np.zeros((J0.shape[0], J0.shape[1], 2 * n + 1))
        J[:, :, :2 * n] = J0
        J[:, 0:2 * m:2, 2 * n] = dt.real
        J[:, 1:2 * m:2, 2 * n] = dt.imag
        return R, J

    return fun


def to_u(a):
    return np.concatenate([a.real, a.imag], axis=1)


def to_a(u):
    n = u.shape[1] // 2
    return u[:, :n] + 1j * u[:, n:]


# --------------------------------------------------------------------------
# mpmath: evaluation and polishing of one point
# --------------------------------------------------------------------------
def mp_eval_general(a, P, Q, W, n, jac=True):
    """a list of mpc; P, Q mpf; W dict (k,l)->mpf.  Returns F (list of mpc) and
    the real Jacobian (2m x 2n mp.matrix) w.r.t. (Re a, Im a)."""
    m = n - 1
    tau = [mp.re(z) ** 2 + mp.im(z) ** 2 for z in a]
    base = [P + Q * t for t in tau]
    F = []
    Jm = mp.zeros(2 * m, 2 * n) if jac else None
    tab = gamma_table(n)
    for k in range(1, m + 1):
        Fk = mp.mpc(0)
        for j in range(n):
            G = mp.mpf(0)
            Gp = mp.mpf(0)
            for (kk, l, e, g, lk) in tab:
                if kk != k:
                    continue
                w = g * W[(k, l)]
                G += w * tau[j] ** l * base[j] ** e
                if jac:
                    t = mp.mpf(0)
                    if l > 0:
                        t += l * tau[j] ** (l - 1) * base[j] ** e
                    if e > 0:
                        t += e * Q * tau[j] ** l * base[j] ** (e - 1)
                    Gp += w * t
            Fk += a[j] ** k * G
            if jac:
                Akj = a[j] ** (k - 1) * (k * G + tau[j] * Gp)
                Bkj = a[j] ** (k + 1) * Gp
                Sx = Akj + Bkj
                Dx = Akj - Bkj
                Jm[2 * k - 2, j] = mp.re(Sx)
                Jm[2 * k - 2, n + j] = -mp.im(Dx)
                Jm[2 * k - 1, j] = mp.im(Sx)
                Jm[2 * k - 1, n + j] = mp.re(Dx)
        F.append(Fk)
    return (F, Jm) if jac else F


def mp_weights_psi(n, beta, s):
    W = {}
    for (k, l, e, g, lk) in gamma_table(n):
        W[(k, l)] = mp.mpf(s) ** l * (1 - mp.mpf(s)) ** (lk - l)
    return mp.mpf(beta), 1 - mp.mpf(beta), W


def mp_weights_E(n, H):
    W = {}
    for (k, l, e, g, lk) in gamma_table(n):
        W[(k, l)] = mp.mpf(1)
    return mp.mpf(H) + 1, mp.mpf(1), W


def mp_polish(a0, P, Q, W, n, sphere_r2=None, maxit=40, tol=None, scale=None):
    """Newton iteration with minimum-norm steps in mpmath.  a0: iterable of
    complex/mpc.  scale: list of m positive mpf by which the equations are
    divided (optional).  Returns (a, residual norm, iterations, converged)."""
    m = n - 1
    if tol is None:
        tol = mp.mpf(10) ** (-(mp.mp.dps - 6))
    a = [mp.mpc(z) for z in a0]
    last = None
    for it in range(maxit):
        F, Jm = mp_eval_general(a, P, Q, W, n)
        rows = 2 * m + (0 if sphere_r2 is None else 1)
        R = mp.zeros(rows, 1)
        J = mp.zeros(rows, 2 * n)
        for k in range(m):
            sc = mp.mpf(1) if scale is None else 1 / scale[k]
            R[2 * k] = mp.re(F[k]) * sc
            R[2 * k + 1] = mp.im(F[k]) * sc
            for j in range(2 * n):
                J[2 * k, j] = Jm[2 * k, j] * sc
                J[2 * k + 1, j] = Jm[2 * k + 1, j] * sc
        if sphere_r2 is not None:
            R[rows - 1] = (sum(mp.re(z) ** 2 + mp.im(z) ** 2 for z in a) - sphere_r2) / 2
            for j in range(n):
                J[rows - 1, j] = mp.re(a[j])
                J[rows - 1, n + j] = mp.im(a[j])
        nR = mp.norm(R)
        if nR < tol:
            return a, nR, it, True
        JJt = J * J.T
        try:
            y = mp.lu_solve(JJt, R)
        except ZeroDivisionError:
            return a, nR, it, False
        step = -(J.T * y)
        a = [a[j] + mp.mpc(step[j], step[n + j]) for j in range(n)]
        last = nR
    F = mp_eval_general(a, P, Q, W, n, jac=False)
    nR = mp.sqrt(sum(abs(f) ** 2 for f in F))
    return a, nR, maxit, nR < tol


def mp_dist_regular_sphere(a):
    """distance of a/|a| to R_n cap S in mpmath (all (n-1)! labellings)."""
    n = len(a)
    nrm = mp.sqrt(sum(abs(z) ** 2 for z in a))
    om = [mp.expjpi(mp.mpf(2 * j) / n) for j in range(n)]
    best = mp.mpf(0)
    for p in itertools.permutations(range(1, n)):
        sig = (0,) + p
        v = abs(sum(a[j] * mp.conj(om[sig[j]]) for j in range(n)))
        if v > best:
            best = v
    d2 = 2 - 2 * best / (mp.sqrt(n) * nrm)
    return mp.sqrt(d2) if d2 > 0 else mp.mpf(0)


def mp_power_sum_defect(a):
    """max_k |sum_j (a_j/|a|)^k|, k=1..n-1."""
    n = len(a)
    nrm = mp.sqrt(sum(abs(z) ** 2 for z in a))
    return max(abs(sum((z / nrm) ** k for z in a)) for k in range(1, n))


# --------------------------------------------------------------------------
# random starts
# --------------------------------------------------------------------------
def random_sphere(rng, N, n):
    a = rng.standard_normal((N, n)) + 1j * rng.standard_normal((N, n))
    return a / np.linalg.norm(a, axis=1, keepdims=True)


def gen_starts_x(rng, n, h, Nc, lo=-2.0, hi=2.0):
    """Starting configurations in the x-variables, by categories.
    h is the half-width of the annulus | |x_j| - 1 | < h around the unit circle
    (h = sqrt(-H) for -1 <= H < 0).  Returns a list of (label, x (Nc,n))."""
    out = []

    def ang(k=n):
        return np.exp(2j * np.pi * rng.uniform(0, 1, (Nc, k)))

    def near(k=n):
        return np.abs(1.0 + h * rng.uniform(-1, 1, (Nc, k)))

    def logu(k=n, lo_=lo, hi_=hi):
        return 10 ** rng.uniform(lo_, hi_, (Nc, k))

    def either(k=n):
        return np.where(rng.random((Nc, k)) < 0.5, near(k), logu(k))

    # 0: uniform on spheres of radius 10^[-3,3]
    out.append(("sphere", random_sphere(rng, Nc, n) * 10 ** rng.uniform(-3, 3, (Nc, 1))))
    # 1: all points in the annulus
    out.append(("annulus", near() * ang()))
    # 2: some points in the annulus, the others anywhere
    out.append(("mixed", either() * ang()))
    # 3: 1..n-2 points exactly at 0
    x = either() * ang()
    for i in range(Nc):
        kz = rng.integers(1, max(2, n - 1))
        x[i, rng.choice(n, kz, replace=False)] = 0
    out.append(("zeros", x))
    # 4: repeated points (2 or 3 distinct values); half of them exactly repeated
    x = np.empty((Nc, n), dtype=complex)
    vals = either(3) * ang(3)
    for i in range(Nc):
        q = 2 if (n == 3 or rng.random() < 0.5) else 3
        lab = rng.integers(0, q, n)
        lab[:q] = np.arange(q)
        rng.shuffle(lab)
        x[i] = vals[i, lab]
    pert = 1.0 + 1e-3 * (rng.standard_normal((Nc, n)) + 1j * rng.standard_normal((Nc, n)))
    pert[: Nc // 2] = 1.0
    out.append(("repeated", x * pert))
    # 5: points exactly on the unit circle (all of them, or a subset of >= 2)
    r = either()
    for i in range(Nc):
        if i % 2 == 0:
            r[i, :] = 1.0
        else:
            r[i, rng.choice(n, rng.integers(2, n + 1), replace=False)] = 1.0
    out.append(("on-circle", r * ang()))
    # 6: regular angles, two radii
    r2 = either(2)
    lab = rng.integers(0, 2, (Nc, n))
    lab[:, 0] = 0
    lab[:, 1] = 1
    for i in range(Nc):
        rng.shuffle(lab[i])
    r = np.where(lab == 0, r2[:, :1], r2[:, 1:])
    eps = 0.05 * rng.standard_normal((Nc, n))
    eps[: Nc // 2] = 0.0
    th = 2 * np.pi * np.arange(n)[None, :] / n + eps + 2 * np.pi * rng.uniform(0, 1, (Nc, 1))
    out.append(("two-radii", r * np.exp(1j * th)))
    # 7: regular n'-gon (n' < n) and the other points at 0 or elsewhere
    x = np.zeros((Nc, n), dtype=complex)
    rr = either(1)[:, 0]
    oth = either() * ang()
    for i in range(Nc):
        npr = rng.integers(2, n)
        idx = rng.permutation(n)
        x[i, idx[:npr]] = rr[i] * np.exp(2j * np.pi * (np.arange(npr) / npr + rng.uniform()))
        if i % 2 == 1:
            x[i, idx[npr:]] = oth[i, idx[npr:]]
    pert = 1.0 + 1e-2 * (rng.standard_normal((Nc, n)) + 1j * rng.standard_normal((Nc, n)))
    pert[: Nc // 2] = 1.0
    out.append(("sub-polygon", x * pert))
    # 8: radii 1-h or 1+h (the summand H+|z-x_j|^2 touches zero on the circle)
    sg = np.where(rng.random((Nc, n)) < 0.5, -1.0, 1.0)
    r = np.abs(1.0 + h * sg)
    out.append(("tangent", r * ang()))
    return out


def load_lib_path():
    import os
    return os.path.dirname(os.path.abspath(__file__))
