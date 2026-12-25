"""A06_lib.py -- helper routines for task A06 (near-diagonal criterion W(y, th_l) > 0).

Notation: n >= 3, m = n-1, h_k(y) = sum_b C(m,b) C(m,b+k) e^{(2b+k-m)y}, b_k = h_k'/h_k (k = 0..m), c_k = 1 - k/n,
   W(y, th) = m^2 + 2 sum_{k=1}^m c_k b_k(y)^2 cos(k th),      A(y, th) = b_0 + 2 sum_{k=1}^m c_k b_k(y) cos(k th).

Exact tools used (all derived in the report, section "Argument"):
  (R1) sinh(y) h_k' = (m-k) cosh(y) h_k - (m+k+1) h_{k+1}                    [ladder relation]
  (R2) Moebius recurrence, c = coth y:   b_{k-1} = (m-k+1) ((m+k) - c b_k) / ((m+k) c - b_k),   b_m = 0.
       All quantities in (R2) are positive for y > 0 (0 <= b_k <= (m-k) tanh y), so the downward recurrence
       has no cancellation in the denominator and only mild cancellation in the numerator.
  (R3) Fejer-zero symmetrisation:  sum_{|k|<=m} c_k g(|k|) w^{lk} = sum_{k=0}^{n-1} G(k) w^{lk},  w = e^{2 pi i/n},
       G(0) = g(0), G(k) = (1-k/n) g(k) + (k/n) g(n-k).
"""
import numpy as np


def b_table(n, ys):
    """b[i,k] = b_k(ys[i]), k = 0..m, by the downward Moebius recurrence (R2).  float64.  ys > 0."""
    m = n - 1
    ys = np.atleast_1d(np.asarray(ys, float))
    c = 1.0 / np.tanh(ys)
    b = np.zeros((len(ys), n))
    for k in range(m, 0, -1):
        bk = b[:, k]
        b[:, k - 1] = (m - k + 1) * ((m + k) - c * bk) / ((m + k) * c - bk)
    return b


def b_table_tanhform(n, ys):
    """Same as b_table but in the variable t = tanh y (better for small y):
       b_{k-1} = (m-k+1) ((m+k) t - b_k) / ((m+k) - t b_k)."""
    m = n - 1
    ys = np.atleast_1d(np.asarray(ys, float))
    t = np.tanh(ys)
    b = np.zeros((len(ys), n))
    for k in range(m, 0, -1):
        bk = b[:, k]
        b[:, k - 1] = (m - k + 1) * ((m + k) * t - bk) / ((m + k) - t * bk)
    return b


def symmetrise(g, boost0=None):
    """G(k) = (1-k/n) g(k) + (k/n) g(n-k), k = 1..n-1; G(0) = g(0) or boost0.   g has shape (..., n)."""
    n = g.shape[-1]
    k = np.arange(n)
    G = np.empty_like(g)
    G[..., 1:] = (1 - k[1:] / n) * g[..., 1:] + (k[1:] / n) * g[..., :0:-1]
    G[..., 0] = g[..., 0] if boost0 is None else boost0
    return G


def W_table(n, ys, b=None):
    """W[i,l] = W(ys[i], 2 pi l/n), l = 0..n-1 (l = 0 included for completeness), and A[i,l] likewise."""
    m = n - 1
    if b is None:
        b = b_table(n, ys)
    G2 = symmetrise(b * b, boost0=float(m * m))
    G1 = symmetrise(b)
    W = np.fft.fft(G2, axis=-1).real
    A = np.fft.fft(G1, axis=-1).real
    return W, A, b


def W_direct(n, y, th, b=None):
    """W(y, th) for arbitrary th by the defining cosine sum (float64)."""
    m = n - 1
    if b is None:
        b = b_table(n, [y])[0]
    k = np.arange(1, n)
    return m * m + 2 * ((1 - k / n) * b[1:] ** 2 * np.cos(k * th)).sum()
