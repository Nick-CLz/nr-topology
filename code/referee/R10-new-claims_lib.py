#!/usr/bin/env python3
"""R10-new-claims: common routines for the least-squares searches (parts 4, 5, 6).

The system for integer exponent p = m = n-1 and real shift H (paper, Sections 8.2 and 9.6):
    E_k(x;H) = sum_j x_j^k G_k(|x_j|^2),   G_k(t) = sum_l gamma_{k,l} t^l (H+1+t)^(m-2l-k),   1 <= k <= m,
    gamma_{k,l} = m!/(l! (l+k)! (m-2l-k)!),   0 <= l <= l_k = floor((m-k)/2).
(-1)^k E_k is the coefficient of e^{-ik theta} of sum_j (H+|e^{i theta}-x_j|^2)^m.

Normalised residual (the functions Psi_k of (eq:Psi), by (eq:EPsi)):
    Psi_k = E_k / ( ||x||^k D^(m-k) (1+c)^(l_k) ),   D = |1+H| + ||x||^2,   c = ||x||^2 / D^2 .
For H >= -1 this is exactly the paper's Psi_k(a; beta, s); for H < -1 (used as a positive control only)
it is just a positive normalisation.

Everything is vectorised over a batch of B configurations; a configuration is a real vector
(Re x_1..Re x_n, Im x_1..Im x_n).
"""
from itertools import permutations
from math import factorial

import numpy as np


def gammas(n):
    m = n - 1
    g = {}
    for k in range(1, m + 1):
        for l in range(0, (m - k) // 2 + 1):
            g[(k, l)] = factorial(m) // (factorial(l) * factorial(l + k) * factorial(m - 2 * l - k))
    return g


def E_and_jac(X, n, H, want_jac=True):
    """X: (B, 2n) real.  Returns E (B, m) complex and, if wanted, dE/du (B, m, n), dE/dv (B, m, n)."""
    m = n - 1
    B = X.shape[0]
    x = X[:, :n] + 1j * X[:, n:]
    t = (x.real ** 2 + x.imag ** 2)
    h1 = H + 1.0
    b = h1 + t
    g = gammas(n)
    E = np.empty((B, m), dtype=complex)
    if want_jac:
        dEu = np.empty((B, m, n), dtype=complex)
        dEv = np.empty((B, m, n), dtype=complex)
    for k in range(1, m + 1):
        G = np.zeros_like(t)
        dG = np.zeros_like(t)
        for l in range(0, (m - k) // 2 + 1):
            e = m - 2 * l - k
            c = g[(k, l)]
            tl = t ** l if l > 0 else 1.0
            be = b ** e if e > 0 else 1.0
            G = G + c * tl * be
            if want_jac:
                if l > 0:
                    dG = dG + c * l * (t ** (l - 1) if l > 1 else 1.0) * be
                if e > 0:
                    dG = dG + c * e * tl * (b ** (e - 1) if e > 1 else 1.0)
        xk1 = x ** (k - 1) if k > 1 else np.ones_like(x)
        xk = xk1 * x
        E[:, k - 1] = np.sum(xk * G, axis=1)
        if want_jac:
            Ex = k * xk1 * G + xk * np.conj(x) * dG          # d/dx_j
            Exb = xk * x * dG                                # d/d(conj x_j)
            dEu[:, k - 1, :] = Ex + Exb
            dEv[:, k - 1, :] = 1j * (Ex - Exb)
    if want_jac:
        return E, dEu, dEv
    return E


def norm_factors(X, n, H):
    """N_k (B, m) and d log N_k / d(||x||^2) (B, m)."""
    m = n - 1
    R2 = np.sum(X ** 2, axis=1)
    D = abs(1.0 + H) + R2
    c = R2 / D ** 2
    dc = (D - 2 * R2) / D ** 3
    ks = np.arange(1, m + 1)
    lk = (m - ks) // 2
    logN = 0.5 * ks[None, :] * np.log(R2)[:, None] + (m - ks)[None, :] * np.log(D)[:, None] \
        + lk[None, :] * np.log1p(c)[:, None]
    dlogN = 0.5 * ks[None, :] / R2[:, None] + (m - ks)[None, :] / D[:, None] + lk[None, :] * (dc / (1 + c))[:, None]
    return np.exp(logN), dlogN


def residual(X, n, H):
    """Psi as a real vector (B, 2m)."""
    E = E_and_jac(X, n, H, want_jac=False)
    N, _ = norm_factors(X, n, H)
    P = E / N
    return np.concatenate([P.real, P.imag], axis=1)


def residual_and_jac(X, n, H):
    m = n - 1
    E, dEu, dEv = E_and_jac(X, n, H, want_jac=True)
    N, dlogN = norm_factors(X, n, H)
    P = E / N
    u = X[:, :n]
    v = X[:, n:]
    dPu = dEu / N[:, :, None] - P[:, :, None] * dlogN[:, :, None] * (2 * u)[:, None, :]
    dPv = dEv / N[:, :, None] - P[:, :, None] * dlogN[:, :, None] * (2 * v)[:, None, :]
    dP = np.concatenate([dPu, dPv], axis=2)                    # (B, m, 2n) complex
    r = np.concatenate([P.real, P.imag], axis=1)
    J = np.concatenate([dP.real, dP.imag], axis=1)             # (B, 2m, 2n)
    return r, J


def fd_jac(fun, X, h=1e-6):
    """central differences, for functions without analytic Jacobian; fun: (B, d) -> (B, q)."""
    B, d = X.shape
    scale = np.sqrt(np.mean(X ** 2, axis=1)) + 1e-300
    cols = []
    for i in range(d):
        Xp = X.copy()
        Xm = X.copy()
        Xp[:, i] += h * scale
        Xm[:, i] -= h * scale
        cols.append((fun(Xp) - fun(Xm)) / (2 * h * scale)[:, None])
    return np.stack(cols, axis=2)


def lm_batch(fun_jac, X0, iters=200, mu0=1e-2, proj=None):
    """Batched Levenberg-Marquardt with Marquardt scaling.  fun_jac(X) -> (r, J).  Returns X, r.
    proj: optional map applied to every trial point (e.g. to keep a parametrisation in range)."""
    X = X0.copy()
    r, J = fun_jac(X)
    cost = np.sum(r ** 2, axis=1)
    B, d = X.shape
    mu = np.full(B, mu0)
    eye = np.eye(d)[None, :, :]
    for it in range(iters):
        JT = np.transpose(J, (0, 2, 1))
        A = JT @ J
        g = (JT @ r[:, :, None])[:, :, 0]
        dg = np.einsum('bii->bi', A)
        dmax = np.max(dg, axis=1) + 1e-300
        Ad = A + mu[:, None, None] * (dg[:, :, None] * eye) + (1e-13 * dmax)[:, None, None] * eye
        try:
            step = -np.linalg.solve(Ad, g[:, :, None])[:, :, 0]
        except np.linalg.LinAlgError:
            step = -np.stack([np.linalg.lstsq(Ad[i], g[i], rcond=None)[0] for i in range(B)])
        Xn = X + step
        if proj is not None:
            Xn = proj(Xn)
        rn, Jn = fun_jac(Xn)
        cn = np.sum(rn ** 2, axis=1)
        acc = np.isfinite(cn) & (cn < cost)
        X[acc] = Xn[acc]
        r[acc] = rn[acc]
        J[acc] = Jn[acc]
        cost[acc] = cn[acc]
        mu = np.where(acc, mu / 3.0, mu * 4.0)
        mu = np.clip(mu, 1e-14, 1e10)
    return X, r


_perm_cache = {}


def regular_templates(n):
    """rows: the (n-1)! labelled regular n-gons with first vertex 1, normalised to the unit sphere."""
    if n not in _perm_cache:
        w = np.exp(2j * np.pi * np.arange(n) / n)
        rows = [np.concatenate([[w[0]], w[list(p)]]) for p in permutations(range(1, n))]
        _perm_cache[n] = np.array(rows) / np.sqrt(n)
    return _perm_cache[n]


def dist_regular(X, n):
    """dist(a, R_n cap S) for a = x/||x||  (exact: min over labellings and rotations)."""
    x = X[:, :n] + 1j * X[:, n:]
    a = x / np.sqrt(np.sum(np.abs(x) ** 2, axis=1))[:, None]
    T = regular_templates(n)                       # (P, n)
    ip = np.abs(a @ np.conj(T).T)                  # (B, P) = |<a, b>|
    best = np.max(ip, axis=1)
    return np.sqrt(np.maximum(2.0 - 2.0 * best, 0.0))


def random_starts(rng, B, n, H):
    """A mixed family of starting configurations (rows: Re x, Im x)."""
    kinds = rng.integers(0, 6, size=B)
    x = np.empty((B, n), dtype=complex)
    w = np.exp(2j * np.pi * np.arange(n) / n)
    for i in range(B):
        kd = kinds[i]
        if kd == 0:                                # complex Gaussian
            z = rng.normal(size=n) + 1j * rng.normal(size=n)
        elif kd == 1:                              # radii spread over three decades
            z = 10 ** rng.uniform(-1.5, 1.5, size=n) * np.exp(2j * np.pi * rng.uniform(size=n))
        elif kd == 2:                              # equal radii, random angles
            z = np.exp(2j * np.pi * rng.uniform(size=n))
        elif kd == 3:                              # regular polygon with some vertices reflected or moved
            z = w.copy()
            for j in rng.choice(n, size=rng.integers(1, n), replace=False):
                z[j] = -z[j] if rng.uniform() < 0.5 else z[j] * 10 ** rng.uniform(-1, 1)
            z = z * (1 + 0.05 * (rng.normal(size=n) + 1j * rng.normal(size=n)))
        elif kd == 4:                              # clusters: pairs of nearly coincident or antipodal points
            base = np.exp(2j * np.pi * rng.uniform(size=n)) * 10 ** rng.uniform(-0.5, 0.5, size=n)
            z = base.copy()
            for j in range(1, n):
                if rng.uniform() < 0.5:
                    z[j] = z[j - 1] * rng.choice([1.0, -1.0]) * (1 + 0.02 * rng.normal())
        else:                                      # some points at (almost) the origin
            z = rng.normal(size=n) + 1j * rng.normal(size=n)
            z[rng.choice(n, size=rng.integers(1, max(2, n - 1)), replace=False)] *= 1e-3
        z = z / np.sqrt(np.sum(np.abs(z) ** 2))
        x[i] = z
    scale0 = np.sqrt(abs(1.0 + H)) if abs(1.0 + H) > 1e-9 else 1.0
    rho = scale0 * 10 ** rng.uniform(-1.5, 1.5, size=B)
    x = x * rho[:, None]
    return np.concatenate([x.real, x.imag], axis=1)
