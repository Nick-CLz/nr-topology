#!/usr/bin/env python3
"""R10-new-claims: second library (real exponents, ratio residual / distance, active-set Levenberg-Marquardt).
Used by parts 4b and 6.  Replaces the FFT evaluation of an earlier version of part 6, which was inaccurate
for small ||x||.

Real exponent p > 0, shift H > -1, admissible radii r (H + (1-r)^2 >= 0).  With A = H + 1 + r^2 and z = 4 r^2/A^2 <= 1
    f_k(r) = (-1)^k/(2 pi) int_0^{2 pi} (A - 2 r cos psi)^p cos(k psi) dpsi
           = binom(p,k) r^k A^(p-k) 2F1((k-p)/2, (k-p+1)/2; k+1; z)            (every integer k >= 0)
(binomial expansion of (1 - (2r/A) cos psi)^p; compared with quadrature in part 6).  Hence
    E_k(x) = sum_j f_k(|x_j|) e^{ik arg x_j} = binom(p,k) sum_j x_j^k G_k(|x_j|^2),   G_k(t) = A^(p-k) 2F1(...; 4t/A^2),
and the Fourier coefficient of e^{-ik theta} of sum_j (H + |e^{i theta} - x_j|^2)^p is (-1)^k E_k(x).
Normalised residual:  eps_k = E_k / ( ||x||^k D^(p-k) ),  D = 1 + H + ||x||^2.
"""
import numpy as np
from scipy.special import binom, hyp2f1


def eps_real(X, n, p, H, K, want_jac=True):
    """X (B, 2n).  Returns r (B, 2K) = (Re eps_1.., Im eps_1..) and the Jacobian (B, 2K, 2n)."""
    B = X.shape[0]
    x = X[:, :n] + 1j * X[:, n:]
    t = x.real ** 2 + x.imag ** 2
    R2 = t.sum(axis=1)
    R = np.sqrt(R2)
    D = 1.0 + H + R2
    A = 1.0 + H + t
    z = np.minimum(4.0 * t / A ** 2, 1.0)
    dz = 4.0 * (1.0 + H - t) / A ** 3
    a = x / R[:, None]
    q = A / D[:, None]
    P = np.empty((B, K), dtype=complex)
    if want_jac:
        Pu = np.empty((B, K, n), dtype=complex)
        Pv = np.empty((B, K, n), dtype=complex)
    for k in range(1, K + 1):
        al, be, c = (k - p) / 2.0, (k - p + 1.0) / 2.0, k + 1.0
        F = hyp2f1(al, be, c, z)
        w = q ** (p - k)
        bk = binom(p, k)
        ak1 = a ** (k - 1) if k > 1 else np.ones_like(a)
        ak = ak1 * a
        S = bk * ak * w * F                                   # terms of eps_k
        P[:, k - 1] = S.sum(axis=1)
        if want_jac:
            dF = al * be / c * hyp2f1(al + 1.0, be + 1.0, c + 1.0, z)
            # derivative of x^k G(t)/(R^k D^(p-k)) in x_j and conj(x_j), R and D fixed
            dG = bk * w * ((p - k) / A * F + dF * dz)          # d/dt of  bk (A/D)^(p-k) F
            Ex = bk * k * ak1 * w * F / R[:, None] + ak * np.conj(x) * dG
            Exb = ak * x * dG
            # derivative of the normalisation
            dlog = -(0.5 * k / R2 + (p - k) / D)               # d/d(R^2) of log(1/(R^k D^(p-k)))
            Pu[:, k - 1, :] = Ex + Exb + P[:, k - 1][:, None] * dlog[:, None] * 2.0 * x.real
            Pv[:, k - 1, :] = 1j * (Ex - Exb) + P[:, k - 1][:, None] * dlog[:, None] * 2.0 * x.imag
    r = np.concatenate([P.real, P.imag], axis=1)
    if not want_jac:
        return r
    dP = np.concatenate([Pu, Pv], axis=2)
    return r, np.concatenate([dP.real, dP.imag], axis=1)


def dist_and_grad(X, n, T):
    """delta = dist(x/||x||, R_n cap S) and its gradient with respect to X;  T = regular_templates(n) (rows)."""
    x = X[:, :n] + 1j * X[:, n:]
    R = np.sqrt(np.sum(np.abs(x) ** 2, axis=1))
    ip = x @ np.conj(T).T                                      # (B, P)
    j = np.argmax(np.abs(ip), axis=1)
    s = ip[np.arange(len(j)), j]
    b = T[j]                                                   # (B, n)
    ab = np.abs(s)
    c = np.minimum(ab / R, 1.0)
    delta = np.sqrt(np.maximum(2.0 - 2.0 * c, 0.0))
    ph = np.conj(s) / np.maximum(ab, 1e-300)
    gu = np.real(ph[:, None] * np.conj(b))
    gv = np.real(1j * ph[:, None] * np.conj(b))
    gc = np.concatenate([gu, gv], axis=1) / R[:, None] - (ab / R ** 3)[:, None] * X
    grad = -gc / np.maximum(delta, 1e-12)[:, None]
    return delta, grad


def lm_active(fun_jac, X0, iters=200, mu0=1e-2, tol=1e-13, proj=None):
    """Batched Levenberg-Marquardt in which converged rows are frozen.  fun_jac(X, idx) -> (r, J)."""
    X = X0.copy()
    B, d = X.shape
    idx = np.arange(B)
    r, J = fun_jac(X, idx)
    cost = np.sum(r ** 2, axis=1)
    mu = np.full(B, mu0)
    eye = np.eye(d)[None, :, :]
    active = np.ones(B, dtype=bool)
    small = np.zeros(B, dtype=int)
    for _ in range(iters):
        ia = np.where(active)[0]
        if ia.size == 0:
            break
        Ja, ra = J[ia], r[ia]
        JT = np.transpose(Ja, (0, 2, 1))
        A = JT @ Ja
        g = (JT @ ra[:, :, None])[:, :, 0]
        dg = np.einsum('bii->bi', A)
        dmax = np.max(dg, axis=1) + 1e-300
        Ad = A + mu[ia][:, None, None] * (dg[:, :, None] * eye) + (1e-13 * dmax)[:, None, None] * eye
        step = -np.linalg.solve(Ad, g[:, :, None])[:, :, 0]
        Xn = X[ia] + step
        if proj is not None:
            Xn = proj(Xn, ia)
        rn, Jn = fun_jac(Xn, ia)
        cn = np.sum(rn ** 2, axis=1)
        acc = np.isfinite(cn) & (cn < cost[ia]) & np.isfinite(Jn).all(axis=(1, 2))
        k = ia[acc]
        dec = (cost[ia] - cn)[acc] / np.maximum(cost[k], 1e-300)
        X[k], r[k], J[k], cost[k] = Xn[acc], rn[acc], Jn[acc], cn[acc]
        small[k] = np.where(dec < 1e-11, small[k] + 1, 0)
        mu[ia] = np.clip(np.where(acc, mu[ia] / 3.0, mu[ia] * 4.0), 1e-14, 1e12)
        active[cost < tol ** 2] = False
        active[small >= 4] = False
        active[mu >= 1e11] = False
    return X, r
