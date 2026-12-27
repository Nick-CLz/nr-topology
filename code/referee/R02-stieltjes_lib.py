"""R02-stieltjes: common functions (own implementation, referee code).

u(y;kappa)   = e^{(p-kappa)y} 2F1(-p, kappa-p; kappa+1; e^{-2y})          (eq:u of the paper)
psi(y;kappa) = u / sinh^p y = 2^p e^{-kappa y} (1-w)^{-p} F(w;kappa),  w = e^{-2y}
X(kappa)     = -psi'/psi = kappa + 2pw/(1-w) + 2w F_w/F
b(y;nu)      = d/dy log u(y; sqrt(nu)) = p coth y - X(sqrt(nu))

The hypergeometric series is summed directly (own code); mpmath.hyp2f1 is used
only in the scripts as an independent cross-check.
"""
from mpmath import mp, mpf, mpc, exp, sinh, cosh, sqrt, pi, log


def series_F(p, kappa, w, nder=2):
    """F, F_w, F_ww for F(w) = 2F1(-p, kappa-p; kappa+1; w), |w|<1, by direct summation.
    nder = 0: only F is accumulated (the other two entries are None)."""
    p = mpf(p)
    w = mpf(w)
    tol = mpf(10) ** (-(mp.dps + 8)) * (1 - w) ** 3
    t = mpf(1)          # t_l = a_l w^l
    F = mpf(0)
    F1 = mpf(0)         # sum l a_l w^l      (divided by w at the end)
    F2 = mpf(0)         # sum l(l-1) a_l w^l (divided by w^2 at the end)
    l = 0
    small = 0
    while True:
        F += t
        if nder >= 1:
            F1 += l * t
        if nder >= 2:
            F2 += (l * (l - 1)) * t
        t = t * ((l - p) * w / (l + 1)) * ((kappa - p + l) / (kappa + 1 + l))
        l += 1
        if t == 0:
            break
        if abs(t) * (l + 1) ** 2 < tol:
            small += 1
            if small > 3:
                break
        else:
            small = 0
        if l > 400000:
            raise RuntimeError("series did not converge")
    if nder == 0:
        return F, None, None
    if nder == 1:
        return F, F1 / w, None
    return F, F1 / w, F2 / (w * w)


def psi_abs2(p, y, t):
    """|psi(y; i t)|^2 for real t (only F is summed)."""
    p = mpf(p)
    y = mpf(y)
    w = exp(-2 * y)
    F, _, _ = series_F(p, mpc(0, t), w, nder=0)
    return mpf(4) ** p * (1 - w) ** (-2 * p) * abs(F) ** 2


def psi_all(p, y, kappa):
    """psi, psi', psi'' (derivatives in y) at (y; kappa)."""
    p = mpf(p)
    y = mpf(y)
    w = exp(-2 * y)
    F, F1, F2 = series_F(p, kappa, w)
    om = 1 - w
    Phi = om ** (-p) * F
    Phi1 = om ** (-p) * (F1 + p * F / om)
    Phi2 = om ** (-p) * (F2 + 2 * p * F1 / om + p * (p + 1) * F / om ** 2)
    pref = mpf(2) ** p * exp(-kappa * y)
    psi = pref * Phi
    dpsi = pref * (-kappa * Phi - 2 * w * Phi1)
    d2psi = pref * (kappa ** 2 * Phi + 4 * kappa * w * Phi1 + 4 * w * Phi1 + 4 * w * w * Phi2)
    return psi, dpsi, d2psi


def X_of(p, y, kappa):
    """X(kappa) = -psi'(y;kappa)/psi(y;kappa)."""
    p = mpf(p)
    y = mpf(y)
    w = exp(-2 * y)
    F, F1, _ = series_F(p, kappa, w, nder=1)
    return kappa + 2 * p * w / (1 - w) + 2 * w * F1 / F


def b_of(p, y, nu):
    """b(y;nu) = d/dy log u(y; sqrt(nu)), nu >= 0, straight from the series of u."""
    p = mpf(p)
    y = mpf(y)
    kappa = sqrt(mpf(nu))
    w = exp(-2 * y)
    F, F1, _ = series_F(p, kappa, w, nder=1)
    return (p - kappa) - 2 * w * F1 / F


def de_nodes(h, tmax_exp=None):
    """Double-exponential rule for int_0^infty f(t) dt:  t = exp((pi/2) sinh x).
    Returns list of (t, weight)."""
    if tmax_exp is None:
        tmax_exp = mp.dps + 12
    # choose X with (pi/2) sinh X ~ tmax_exp * ln 10
    from mpmath import asinh, ln
    Xmax = asinh(2 * tmax_exp * ln(10) / pi)
    n = int(Xmax / h) + 1
    nodes = []
    for j in range(-n, n + 1):
        x = j * h
        t = exp(pi / 2 * sinh(x))
        wgt = h * t * pi / 2 * cosh(x)
        nodes.append((t, wgt))
    return nodes


def density_table(p, y, h):
    """Table of (t, weight, D(t)) with D(t) = 4^p / |psi(y; i t)|^2  (so that
    Im X(i t) = t * D(t) by the Wronskian identity claimed in the paper)."""
    p = mpf(p)
    tab = []
    for (t, wgt) in de_nodes(h):
        D = mpf(4) ** p / psi_abs2(p, y, t)
        tab.append((t, wgt, D))
    return tab


def stieltjes_rhs(p, tab, nu):
    """(p^2 - nu) * int_0^infty rho_y(s)/(s+nu) ds with s = t^2:
       rho_y(s) ds/(s+nu) = (2/pi) t^2 D(t) / ((t^2+p^2)(t^2+nu)) dt."""
    p = mpf(p)
    nu = mpf(nu) if not isinstance(nu, mpc) else nu
    tot = mpf(0)
    for (t, wgt, D) in tab:
        t2 = t * t
        tot += wgt * 2 / pi * t2 * D / ((t2 + p * p) * (t2 + nu))
    return (p * p - nu) * tot
