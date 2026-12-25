"""nrcore.py -- small trusted numerics core for the Nikolov-Rafailov project (written in this session).

Notation (n >= 2 points, m = n-1, shift H >= 0, unit circle):
  f(z)   = sum_j (H + |z - x_j|^2)^m            must be constant on |z| = 1
  E_k(x) = sum_j f_k(|x_j|) e^{i k arg x_j},    k = 1..m     (f constant  <=>  E_1 = ... = E_m = 0)
  f_k(r) = r^k G_k(r^2) = k-th Fourier coefficient of phi -> (H + 1 + r^2 + 2 r cos phi)^m      (f_m(r) = r^m)
  h_k(y) = sum_b C(m,b) C(m,b+k) e^{(2b+k-m) y} = k-th Fourier coefficient of (2 cosh y + 2 cos phi)^m  (even in y)
  exact:   f_k(r) = r^m h_k(Y_H(r)),   cosh Y_H(r) = (H + 1 + r^2)/(2 r);   at H = 0, Y_0(r) = |log r|.
Pair test (Khandhawit weight lambda(r) = r^{2m}):
  V_H(r,s,th)/(2 (rs)^m) = cosh(m log(r/s)) + 2 sum_{k=1}^m (1 - k/n) cosh(psi_k(Y_r) - psi_k(Y_s)) cos(k th),  psi_k = log h_k.
All functions use logs to avoid overflow.  Float64 only; use mpmath variants for anything delicate.
"""
import numpy as np
from scipy.special import gammaln, logsumexp


def logbinom(m):
    j = np.arange(m + 1)
    return gammaln(m + 1) - gammaln(j + 1) - gammaln(m - j + 1)


def log_h(n, ys, want_b=False):
    """psi[i,k] = log h_k(ys[i]) for k = 0..m; optionally also b[i,k] = d/dy log h_k."""
    m = n - 1
    ys = np.atleast_1d(np.asarray(ys, float))
    lb = logbinom(m)
    psi = np.empty((len(ys), m + 1))
    bk = np.empty((len(ys), m + 1)) if want_b else None
    for k in range(m + 1):
        bb = np.arange(0, m - k + 1)
        e = (2 * bb + k - m).astype(float)
        T = (lb[bb] + lb[bb + k])[None, :] + np.outer(ys, e)
        ls = logsumexp(T, axis=1)
        psi[:, k] = ls
        if want_b:
            bk[:, k] = (np.exp(T - ls[:, None]) * e[None, :]).sum(axis=1)
    return (psi, bk) if want_b else psi


def log_f_direct(n, H, rs):
    """log f_k(r), k = 0..m, straight from the multinomial sum (independent of log_h; used for cross-checks)."""
    m = n - 1
    rs = np.atleast_1d(np.asarray(rs, float))
    out = np.empty((len(rs), m + 1))
    lt = 2 * np.log(rs)
    lA = np.log(H + 1 + rs**2)
    for k in range(m + 1):
        b = np.arange(0, (m - k) // 2 + 1)
        c = gammaln(m + 1) - gammaln(b + k + 1) - gammaln(b + 1) - gammaln(m - 2 * b - k + 1)
        T = c[None, :] + np.outer(lt, b) + np.outer(lA, m - 2 * b - k)
        out[:, k] = logsumexp(T, axis=1) + k * np.log(rs)
    return out


def Ymap(H, r):
    r = np.asarray(r, float)
    return np.arccosh((H + 1 + r**2) / (2 * r))


def logcosh(x):
    x = np.abs(x)
    return x + np.log1p(np.exp(-2 * x)) - np.log(2.0)


def fejer(n, th):
    th = np.asarray(th, float)
    s = np.sin(th / 2)
    with np.errstate(divide='ignore', invalid='ignore'):
        v = (np.sin(n * th / 2) / s) ** 2 / n
    return np.where(np.abs(s) < 1e-14, float(n), v)


def pair_V(n, psi1, psi2, logratio, N=None):
    """Normalised pair term V/(2 (rs)^m cosh(m*logratio)) on theta_p = 2 pi p/N, p = 0..N-1.
    psi1, psi2: rows of log_h at the two (mapped) radii; logratio = log(r/s) (so the k=0 coefficient is cosh(m*logratio))."""
    m = n - 1
    N = N or 8 * n
    k = np.arange(m + 1)
    D = m * logratio
    a = np.zeros(N)
    a[:m + 1] = (1 - k / n) * np.exp(logcosh(psi1 - psi2) - logcosh(D))
    a[0] = 1.0
    return 2 * np.fft.fft(a).real - 1.0


def E_residuals(x, H=0.0):
    """E_k(x)/scale_k for k = 1..m, where scale_k = sum_j f_k(|x_j|); x complex array with nonzero entries."""
    x = np.asarray(x, complex)
    n = len(x); m = n - 1
    r = np.abs(x); th = np.angle(x)
    lf = log_f_direct(n, H, r)            # (n, m+1)
    k = np.arange(1, m + 1)
    L = lf[:, 1:]
    M = L.max(axis=0)
    w = np.exp(L - M[None, :])
    num = (w * np.exp(1j * np.outer(th, k))).sum(axis=0)
    return num / w.sum(axis=0)


def f_on_circle(x, H=0.0, N=720):
    """f(z) on the unit circle relative to its mean (direct evaluation; for small n only)."""
    x = np.asarray(x, complex)
    m = len(x) - 1
    z = np.exp(2j * np.pi * np.arange(N) / N)
    v = ((H + np.abs(z[:, None] - x[None, :])**2) ** m).sum(axis=1)
    return v / v.mean()
