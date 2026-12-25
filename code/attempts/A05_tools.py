"""A05_tools.py -- helpers for attempt A05 (explicit large-radius theorem via the Z_{2m} positive representation).

Notation: n >= 3, m = n-1, h_k(y) = sum_b C(m,b) C(m,b+k) e^{(2b+k-m) y}  (k = 0..m),  psi_k = log h_k,  b_k = psi_k',
N_k = m - k - b_k >= 0.   For y1 > y2 >= 0, tau = y1 - y2:
    L_k = psi_k(y1) - psi_k(y2),  t_0 = cosh(m tau), t_k = cosh(L_k) (1 <= k <= m; t_m = 1),
    T_p = t_0 + 2 sum_{k=1}^{m-1} t_k cos(pi p k/m) + (-1)^p            (DFT on Z_{2m}, p = 0..2m-1)
    Tinf_p = sinh(m tau) sinh(tau) / (cosh(tau) - cos(pi p/m))          (the same with L_k replaced by (m-k) tau)
    Vtilde(th) = t_0 + 2 sum_{k=1}^m (1-k/n) t_k cos(k th) = (1/2m) sum_p T_p F_n(th - pi p/m).

Two independent evaluators of psi_k, b_k:
  * float64, O(m) per radius, from the backward three-term recurrence
        (m+k+1) h_{k+1} + 2k cosh(y) h_k - (m-k+1) h_{k-1} = 0   (all terms positive when run downwards => stable);
  * mpmath, straight from the defining sum (slow, exact up to working precision).
"""
import numpy as np
import mpmath as mp


# ---------------------------------------------------------------- float64, recurrence
def psi_b_rec(n, ys):
    """Return (psi, b): arrays of shape (len(ys), m+1), psi[i,k] = log h_k(ys[i]), b[i,k] = d/dy log h_k(ys[i])."""
    m = n - 1
    ys = np.atleast_1d(np.asarray(ys, float))
    ch, sh = np.cosh(ys), np.sinh(ys)
    lr = np.zeros((len(ys), m + 2))      # lr[:,k] = log rho_k,  rho_k = h_{k-1}/h_k,  k = 1..m
    sg = np.zeros((len(ys), m + 2))      # sg[:,k] = d/dy log rho_k = b_{k-1} - b_k
    inv_next = np.zeros(len(ys))         # 1/rho_{k+1}   (0 for k = m)
    sg_next = np.zeros(len(ys))
    for k in range(m, 0, -1):
        rho = (2 * k * ch + (m + k + 1) * inv_next) / (m - k + 1)
        drho = (2 * k * sh - (m + k + 1) * sg_next * inv_next) / (m - k + 1)
        lr[:, k] = np.log(rho)
        sg[:, k] = drho / rho
        inv_next = 1.0 / rho
        sg_next = sg[:, k]
    # psi_k = sum_{j>k} log rho_j ; b_k = sum_{j>k} sg_j
    psi = np.cumsum(lr[:, ::-1], axis=1)[:, ::-1]   # psi_full[:,k] = sum_{j>=k} lr_j
    b = np.cumsum(sg[:, ::-1], axis=1)[:, ::-1]
    return psi[:, 1:m + 2], b[:, 1:m + 2]           # index k -> sum_{j>=k+1}


def T_normalised(n, psi1, psi2, tau):
    """T_p/(cosh(m tau) - 1) for p = 1..m (float64, FFT on Z_{2m}); uses T_p = sum_{k in Z_2m} (t_k - 1) e^{i pi p k/m}, p != 0."""
    m = n - 1
    L = psi1 - psi2
    D = m * tau
    if D < 600:
        r = (np.sinh(L / 2) / np.sinh(D / 2)) ** 2
    else:
        r = np.exp(np.abs(L) - D)
    a = np.zeros(2 * m)
    a[0] = 1.0
    a[1:m] = r[1:m]
    a[m + 1:] = r[1:m][::-1]
    return np.fft.fft(a).real[1:m + 1]


def Tinf_normalised(n, tau):
    """Tinf_p/(cosh(m tau) - 1), p = 1..m."""
    m = n - 1
    p = np.arange(1, m + 1)
    s2 = np.sin(np.pi * p / (2 * m)) ** 2
    D = m * tau
    den = 2 * np.sinh(tau / 2) ** 2 + 2 * s2
    if D < 600:
        return np.sinh(D) * np.sinh(tau) / den / (np.cosh(D) - 1)
    return np.sinh(tau) / den


# ---------------------------------------------------------------- mpmath, direct sums
def mp_logbinom_table(m):
    return [mp.log(mp.binomial(m, j)) for j in range(m + 1)]


def mp_psi_b(n, y, lb=None):
    """Lists psi[k], b[k], k = 0..m, at the mp number y (direct evaluation of the defining sum)."""
    m = n - 1
    y = mp.mpf(y)
    if lb is None:
        lb = mp_logbinom_table(m)
    psi, bb = [], []
    for k in range(m + 1):
        ex = [lb[b] + lb[b + k] + (2 * b + k - m) * y for b in range(m - k + 1)]
        M = max(ex)
        w = [mp.exp(e - M) for e in ex]
        S = mp.fsum(w)
        psi.append(M + mp.log(S))
        bb.append(mp.fsum(w[b] * (2 * b + k - m) for b in range(m - k + 1)) / S)
    return psi, bb


def mp_T(n, psi1, psi2, tau):
    """Exact-definition T_p, p = 0..2m-1 (mp numbers), and Tinf_p."""
    m = n - 1
    tau = mp.mpf(tau)
    t = [mp.cosh(m * tau)] + [mp.cosh(psi1[k] - psi2[k]) for k in range(1, m + 1)]
    T, Tinf = [], []
    for p in range(2 * m):
        T.append(t[0] + 2 * mp.fsum(t[k] * mp.cos(mp.pi * p * k / m) for k in range(1, m)) + (-1) ** p)
        Tinf.append(mp.sinh(m * tau) * mp.sinh(tau) / (mp.cosh(tau) - mp.cos(mp.pi * p / m)))
    return t, T, Tinf


def mp_fejer(n, th):
    th = mp.mpf(th)
    s = mp.sin(th / 2)
    if abs(s) < mp.mpf(10) ** (-mp.mp.dps + 5):
        return mp.mpf(n)
    return (mp.sin(n * th / 2) / s) ** 2 / n
