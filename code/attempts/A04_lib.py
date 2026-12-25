"""A04_lib.py -- helper functions for researcher A04 (explicit large-radius convexity).

Notation: n >= 3, m = n-1, c_k = 1 - k/n,
  h_k(y) = sum_b C(m,b) C(m,b+k) e^{(2b+k-m) y}          (k = 0..m),   b_k = h_k'/h_k,
  u = 1/(4 cosh^2 y),  tau_k = m(m+1)/(k(k+1)) - 1,
  N_k(u) = sum_s (m-k)! k! / ((m-k-2s)! s! (k+s)!) u^s  (so h_k = C(m,k) (2 cosh y)^(m-k) N_k(u)),
  g_k = N_{k-1}/N_k = 1 + theta_k,  theta_k = tau_k u / (1 + theta_{k+1}),  theta_m = 0,
  W_k = u N_k'/N_k,  omega_k = W_{k-1} - W_k = (theta_k/(1+theta_k)) (1 - omega_{k+1}),  omega_m = 0.
Everything here is mpmath (arbitrary precision); nothing is float64.
"""
import mpmath as mp


def h_table(n, y):
    """[h_0(y), ..., h_m(y)] by the backward recurrence
       h_{k-1} = ((m+k+1) h_{k+1} + 2 k cosh(y) h_k)/(m-k+1),  h_m = 1, h_{m+1} = 0  (all terms positive: stable)."""
    m = n - 1
    y = mp.mpf(y)
    ch = mp.cosh(y)
    h = [mp.mpf(0)] * (m + 2)
    h[m] = mp.mpf(1)
    for k in range(m, 0, -1):
        h[k - 1] = ((m + k + 1) * h[k + 1] + 2 * k * ch * h[k]) / (m - k + 1)
    return h[:m + 1]


def h_direct(n, k, y):
    """h_k(y) straight from the definition (independent of the recurrence)."""
    m = n - 1
    y = mp.mpf(y)
    return mp.fsum(mp.binomial(m, b) * mp.binomial(m, b + k) * mp.exp((2 * b + k - m) * y) for b in range(m - k + 1))


def logh_and_b(n, y):
    """(log h_k(y))_k and (b_k(y))_k, k = 0..m, by the backward recurrence and its y-derivative."""
    m = n - 1
    y = mp.mpf(y)
    ch, sh = mp.cosh(y), mp.sinh(y)
    h = [mp.mpf(0)] * (m + 2)
    hp = [mp.mpf(0)] * (m + 2)
    h[m] = mp.mpf(1)
    for k in range(m, 0, -1):
        h[k - 1] = ((m + k + 1) * h[k + 1] + 2 * k * ch * h[k]) / (m - k + 1)
        hp[k - 1] = ((m + k + 1) * hp[k + 1] + 2 * k * (ch * hp[k] + sh * h[k])) / (m - k + 1)
    return [mp.log(h[k]) for k in range(m + 1)], [hp[k] / h[k] for k in range(m + 1)]


def tau(m, k):
    return mp.mpf(m * (m + 1)) / (k * (k + 1)) - 1


def theta_omega(m, u):
    """theta_k(u), omega_k(u) for k = 1..m (index 0 unused), from the continued fraction."""
    u = mp.mpf(u)
    th = [mp.mpf(0)] * (m + 2)
    om = [mp.mpf(0)] * (m + 2)
    for k in range(m - 1, 0, -1):
        th[k] = tau(m, k) * u / (1 + th[k + 1])
        om[k] = th[k] / (1 + th[k]) * (1 - om[k + 1])
    return th, om


def N_coefs(m, k):
    """exact integer/rational coefficients of N_k(u) as mp numbers."""
    return [mp.factorial(m - k) * mp.factorial(k) / (mp.factorial(m - k - 2 * s) * mp.factorial(s) * mp.factorial(k + s))
            for s in range((m - k) // 2 + 1)]


def N_and_W(m, k, u):
    c = N_coefs(m, k)
    u = mp.mpf(u)
    N = mp.fsum(c[s] * u ** s for s in range(len(c)))
    Np = mp.fsum(s * c[s] * u ** (s - 1) for s in range(1, len(c)))
    return N, u * Np / N


def pair_sequence(n, y1, y2, d0_arg=None):
    """d_0 = cosh(m (y1-y2)) (or cosh(d0_arg) if given), d_k = c_k cosh(L_k) (1 <= k <= m), then zeros.
       Returns (D, d, L) with D[j-1] = D_j = d_{j-1} - 2 d_j + d_{j+1}, j = 1..n."""
    m = n - 1
    y1 = mp.mpf(y1); y2 = mp.mpf(y2)
    h1 = h_table(n, y1); h2 = h_table(n, y2)
    L = [mp.log(h1[k] / h2[k]) for k in range(m + 1)]
    a0 = m * (y1 - y2) if d0_arg is None else mp.mpf(d0_arg)
    d = [mp.cosh(a0)] + [(1 - mp.mpf(k) / n) * mp.cosh(L[k]) for k in range(1, m + 1)] + [mp.mpf(0), mp.mpf(0)]
    D = [d[j - 1] - 2 * d[j] + d[j + 1] for j in range(1, n + 1)]
    return D, d, L


def inf_sequence(n, y):
    """infinitesimal (tau -> 0) pair sequence: e_0 = m^2, e_k = c_k b_k(y)^2; returns second differences j = 1..m."""
    m = n - 1
    _, b = logh_and_b(n, y)
    e = [mp.mpf(m) ** 2] + [(1 - mp.mpf(k) / n) * b[k] ** 2 for k in range(1, m + 1)] + [mp.mpf(0)]
    return [e[j - 1] - 2 * e[j] + e[j + 1] for j in range(1, m + 1)]
