"""Common functions for the N4-assembly verification scripts (written independently of the provers' scripts).

Notation of notes/NEGATIVE-SHIFTS-handoff.md:
  g_k(C)      = [w^k] (C + w + 1/w)^m = sum_l gamma_{k,l} C^(m-2l-k),  beta_k = C g_k'/g_k
  u(y;kappa)  = e^{(m-kappa) y} 2F1(-m, kappa-m; kappa+1; e^{-2y})   (p = m, terminating series)
  psi         = u / sinh^m y,  b(y;nu) = d/dy log u(y; sqrt nu),  chi = m coth y - b
  g_e(C;nu)   = sum_s z^s/(2s)! prod_{i<s} ((m-2i)^2 - nu),  z = C^2/4   (even solution, |C| < 2)
  g_o(C;nu)   = C sum_s z^s/(2s+1)! prod_{i<s} ((m-1-2i)^2 - nu)        (odd solution)
  b_e, b_o    = C d/dC log g_e, g_o
"""
from fractions import Fraction
from math import factorial
import mpmath as mp


# ---------------------------------------------------------------- polynomials g_k
def gamma_kl(m, k, l):
    return factorial(m) // (factorial(l) * factorial(l + k) * factorial(m - 2 * l - k))


def gk_coeffs(m, k):
    """dict exponent -> integer coefficient of g_k."""
    return {m - 2 * l - k: gamma_kl(m, k, l) for l in range((m - k) // 2 + 1)}


def gk(m, k, C):
    """g_k(C); exact if C is a Fraction/int, mp otherwise."""
    return sum(c * C ** e for e, c in gk_coeffs(m, k).items())


def gk_prime_times_C(m, k, C):
    return sum(c * e * C ** e for e, c in gk_coeffs(m, k).items())


def beta_k(m, k, C):
    return gk_prime_times_C(m, k, C) / gk(m, k, C)


# ---------------------------------------------------------------- u, psi, b, chi for p = m (C >= 2 side)
def u_coeffs(m, kappa):
    """a_l = (-m)_l (kappa-m)_l / ((kappa+1)_l l!),  l = 0..m  (kappa real or complex mp number)."""
    a = [mp.mpf(1)]
    for l in range(1, m + 1):
        a.append(a[-1] * (-m + l - 1) * (kappa - m + l - 1) / ((kappa + l) * l))
    return a


def u_and_dy(m, kappa, y):
    """(u, du/dy) at y for the parameter kappa."""
    a = u_coeffs(m, kappa)
    q = mp.exp(-2 * y)
    s0 = mp.mpf(0)
    s1 = mp.mpf(0)
    ql = mp.mpf(1)
    for l in range(m + 1):
        s0 += a[l] * ql
        s1 += a[l] * ql * (m - kappa - 2 * l)
        ql *= q
    e = mp.exp((m - kappa) * y)
    return e * s0, e * s1


def b_y(m, nu, y):
    """b(y;nu) = d/dy log u(y; sqrt(nu)),  nu >= 0."""
    kappa = mp.sqrt(nu)
    u, du = u_and_dy(m, kappa, y)
    return du / u


def psi_abs2_on_cut(m, w, y):
    """|psi(y; i w)|^2 for real w >= 0."""
    u, _ = u_and_dy(m, mp.mpc(0, w), y)
    return (abs(u) / mp.sinh(y) ** m) ** 2


def rho_y(m, s, y):
    """rho_y(s) = 4^m sqrt(s) / (pi (s+m^2) |psi(y; i sqrt s)|^2)."""
    w = mp.sqrt(s)
    return mp.mpf(4) ** m * w / (mp.pi * (s + m * m) * psi_abs2_on_cut(m, w, y))


# ---------------------------------------------------------------- even / odd solutions for |C| < 2, with nu-jets
def ge_jets(m, C, nu, order=2, tol_digits=None):
    """Returns (D, N) where D = [g_e, d_nu g_e, d_nu^2 g_e], N = the same jets of C d/dC g_e."""
    z = mp.mpf(C) ** 2 / 4
    nu = mp.mpf(nu)
    tol = mp.mpf(10) ** (-(tol_digits or (mp.mp.dps + 5)))
    P = [mp.mpf(1), mp.mpf(0), mp.mpf(0)]  # jets of prod_{i<s} (d_i - nu)
    c = mp.mpf(1)                          # z^s/(2s)!
    D = [mp.mpf(0)] * 3
    N = [mp.mpf(0)] * 3
    s = 0
    small = 0
    while True:
        for j in range(3):
            D[j] += c * P[j]
            N[j] += 2 * s * c * P[j]
        mag = max(abs(c * P[0]), abs(c * P[1]), abs(c * P[2])) * (2 * s + 1)
        d = (m - 2 * s) ** 2 - nu
        P = [P[0] * d, P[1] * d - P[0], P[2] * d - 2 * P[1]]
        c = c * z / ((2 * s + 1) * (2 * s + 2))
        s += 1
        if P[0] == 0 and P[1] == 0 and P[2] == 0:
            break
        if s > m and mag < tol:
            small += 1
            if small > 8:
                break
        else:
            small = 0
        if s > 200000:
            raise RuntimeError("series for g_e did not converge")
    return D[: order + 1], N[: order + 1]


def go_jets(m, C, nu):
    """(g_o, C d/dC g_o) (no nu-derivatives)."""
    C = mp.mpf(C)
    z = C ** 2 / 4
    nu = mp.mpf(nu)
    tol = mp.mpf(10) ** (-(mp.mp.dps + 5))
    P = mp.mpf(1)
    c = mp.mpf(1)
    D = mp.mpf(0)
    N = mp.mpf(0)
    s = 0
    small = 0
    while True:
        D += c * P
        N += (2 * s + 1) * c * P
        mag = abs(c * P) * (2 * s + 2)
        P *= (m - 1 - 2 * s) ** 2 - nu
        c = c * z / ((2 * s + 2) * (2 * s + 3))
        s += 1
        if P == 0:
            break
        if s > m and mag < tol:
            small += 1
            if small > 8:
                break
        else:
            small = 0
    return C * D, C * N


def be_jets(m, C, nu):
    """(b_e, d_nu b_e, d_nu^2 b_e) at (C, nu), 0 < C < 2."""
    D, N = ge_jets(m, C, nu, 2)
    b = N[0] / D[0]
    b1 = (N[1] - b * D[1]) / D[0]
    b2 = (N[2] - 2 * b1 * D[1] - b * D[2]) / D[0]
    return b, b1, b2


def be(m, C, nu):
    D, N = ge_jets(m, C, nu, 0)
    return N[0] / D[0]


def bo(m, C, nu):
    g, n = go_jets(m, C, nu)
    return n / g


def sigma_e(m, C, nu):
    """sigma(C;nu) = -(m^2-nu) d_nu log b_e  (nu < m^2)."""
    b, b1, _ = be_jets(m, C, nu)
    return -(m * m - nu) * b1 / b


def tbeta(m, k, C):
    """The interpolated exponent tilde beta_k(C): b_e(C;k^2) for C < 2, beta_k(C) for C >= 2."""
    C = mp.mpf(C)
    if C < 2:
        if k == m:
            return mp.mpf(0)
        return be(m, C, k * k)
    return beta_k(m, k, C)


# ---------------------------------------------------------------- the profile omega and its derivative
def A_factor(m, zeta, x):
    """(A_j(x), A_j'(x), A_j''(x)) for one factor: zeta < 2 -> b_e(zeta; m^2 x^2); zeta >= 2 -> 1 - x^2."""
    x = mp.mpf(x)
    if zeta is None or zeta >= 2:
        return 1 - x * x, -2 * x, mp.mpf(-2)
    nu = (m * x) ** 2
    b, b1, b2 = be_jets(m, zeta, nu)
    # d/dx = 2 m^2 x d/dnu
    return b, 2 * m * m * x * b1, 2 * m * m * b1 + (2 * m * m * x) ** 2 * b2


def omega_jets(m, zetas, x):
    """(omega, omega', omega'') at x for omega = (1 - a x) prod_j A_j, a = m/(m+1)."""
    a = mp.mpf(m) / (m + 1)
    x = mp.mpf(x)
    vals = [A_factor(m, z, x) for z in zetas]
    A = mp.mpf(1)
    A1 = mp.mpf(0)
    A2 = mp.mpf(0)
    for (f, f1, f2) in vals:       # product rule, one factor at a time
        A, A1, A2 = A * f, A1 * f + A * f1, A2 * f + 2 * A1 * f1 + A * f2
    w = (1 - a * x) * A
    w1 = -a * A + (1 - a * x) * A1
    w2 = -2 * a * A1 + (1 - a * x) * A2
    return w, w1, w2


def sigma0(m, zeta):
    """sigma_j(0) for one factor."""
    if zeta is None or zeta >= 2:
        return mp.mpf(1)
    return sigma_e(m, zeta, 0)
