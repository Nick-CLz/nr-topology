"""R7-falsify_common.py -- shared code of referee R7 (counterexample hunter).

Independent implementations (written by the referee; nothing here is taken from the author's scripts):
  * radial profiles g_k(t) of the three systems of the paper, each written directly from its definition,
      S_inf   : g_k(t) = t^(m-k)                                   (eq:Sinf)
      S_alpha : g_k(t) = (alpha + t)^(m-k)                         (eq:Salpha)
      NR(H)   : g_k(t) = sum_b gamma_{k,b} t^b (H+1+t)^(m-2b-k)    (eq:fk,  f_k(r) = r^k g_k(r^2))
    and of the two-parameter family eq:Ffamily in homogeneous parameters (eps, p, q):
      g_k(t) = sum_b gamma_{k,b} (eps p q)^b t^b (p + q t)^(m-2b-k);
      (p,q) = (delta,1) is F_k(.; eps*delta, delta);  (p,q) = (1,eta) is G_k(.; eps, eta);
  * the complex equations E_k(x) = sum_j mult_j x_j^k g_k(|x_j|^2), k = 1..m, their real Jacobian (Wirtinger
    calculus), and the RELATIVE residual r_k = E_k / S_k,  S_k = sum_j mult_j |x_j|^k g_k(|x_j|^2)  (|r_k| <= 1);
  * a batched Levenberg-Marquardt solver (many starts at once, numpy), a Gauss-Newton polisher,
    a classifier (regular n-gon / other), start generators, and an mpmath Newton polisher.

Real coordinates: z = (Re x_1..Re x_n, Im x_1..Im x_n).  Rows of the residual: (Re r_1, Im r_1, ..., Re r_m, Im r_m).
Float64 unless a function name starts with mp_.
"""
import os
import sys
import math
import importlib.util

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
CODE_DIR = os.path.normpath(os.path.join(HERE, os.pardir))
if CODE_DIR not in sys.path:
    sys.path.insert(0, CODE_DIR)


# --------------------------------------------------------------------------------------------------------------
# coefficients
# --------------------------------------------------------------------------------------------------------------
def gamma_kb(m, k, b):
    """gamma_{k,b} = m! / (b! (b+k)! (m-2b-k)!)   (multinomial coefficient, an integer)."""
    return math.factorial(m) // (math.factorial(b) * math.factorial(b + k) * math.factorial(m - 2 * b - k))


def gamma_table(m):
    return {k: [gamma_kb(m, k, b) for b in range((m - k) // 2 + 1)] for k in range(1, m + 1)}


# --------------------------------------------------------------------------------------------------------------
# profiles: prof(t) -> (g, gp) with g[k-1] = g_k(t), gp[k-1] = g_k'(t); t any array
# --------------------------------------------------------------------------------------------------------------
def prof_Sinf(n):
    m = n - 1

    def prof(t):
        g = np.empty((m,) + t.shape)
        gp = np.empty_like(g)
        for k in range(1, m + 1):
            e = m - k
            g[k - 1] = t ** e
            gp[k - 1] = e * t ** (e - 1) if e >= 1 else 0.0
        return g, gp
    return prof


def prof_Salpha(n, alpha):
    m = n - 1

    def prof(t):
        g = np.empty((m,) + t.shape)
        gp = np.empty_like(g)
        for k in range(1, m + 1):
            e = m - k
            g[k - 1] = (alpha + t) ** e
            gp[k - 1] = e * (alpha + t) ** (e - 1) if e >= 1 else 0.0
        return g, gp
    return prof


def prof_NR(n, H):
    """f_k(r) = r^k g_k(r^2), eq:fk of the paper, written directly."""
    m = n - 1
    tab = gamma_table(m)

    def prof(t):
        A = H + 1.0 + t
        g = np.zeros((m,) + t.shape)
        gp = np.zeros_like(g)
        for k in range(1, m + 1):
            for b, gam in enumerate(tab[k]):
                e = m - 2 * b - k
                tb = t ** b
                Ae = A ** e
                g[k - 1] += gam * tb * Ae
                d = 0.0
                if b >= 1:
                    d = d + b * t ** (b - 1) * Ae
                if e >= 1:
                    d = d + tb * e * A ** (e - 1)
                gp[k - 1] += gam * d
        return g, gp
    return prof


def prof_family(n, eps, p, q):
    """eq:Ffamily in homogeneous parameters. eps, p, q: scalars or arrays broadcastable against t."""
    m = n - 1
    tab = gamma_table(m)
    eps = np.asarray(eps, float)
    p = np.asarray(p, float)
    q = np.asarray(q, float)

    def prof(t):
        kap = eps * p * q
        base = p + q * t
        g = np.zeros((m,) + np.broadcast(t, kap).shape)
        gp = np.zeros_like(g)
        for k in range(1, m + 1):
            for b, gam in enumerate(tab[k]):
                e = m - 2 * b - k
                tb = t ** b
                kb = kap ** b
                be = base ** e
                g[k - 1] += gam * kb * tb * be
                d = 0.0
                if b >= 1:
                    d = d + b * t ** (b - 1) * be
                if e >= 1:
                    d = d + tb * e * q * base ** (e - 1)
                gp[k - 1] += gam * kb * d
        return g, gp
    return prof


# --------------------------------------------------------------------------------------------------------------
# equations, Jacobian
# --------------------------------------------------------------------------------------------------------------
def z_to_x(z):
    n = z.shape[-1] // 2
    return z[..., :n] + 1j * z[..., n:]


def x_to_z(x):
    x = np.asarray(x, complex)
    return np.concatenate([x.real, x.imag], axis=-1)


def eval_E(x, prof, mult=1.0):
    """E_k (complex, shape (B,m)) and S_k (real, shape (B,m)) for x of shape (B,n)."""
    t = x.real ** 2 + x.imag ** 2
    g, _ = prof(t)
    m = g.shape[0]
    ax = np.sqrt(t)
    E = np.empty(x.shape[:-1] + (m,), complex)
    S = np.empty(x.shape[:-1] + (m,), float)
    for k in range(1, m + 1):
        gk = g[k - 1] * mult
        E[..., k - 1] = (x ** k * gk).sum(-1)
        S[..., k - 1] = (ax ** k * gk).sum(-1)
    return E, S


def rel_residual(x, prof, mult=1.0):
    """max_k |E_k| / S_k  (scale-free measure of cancellation), shape (B,)."""
    E, S = eval_E(x, prof, mult)
    return (np.abs(E) / S).max(-1)


def eval_system(z, prof, mult=None, sphere=False, relative=True, scale=None):
    """residual r (B,M) and Jacobian J (B,M,2n).  M = 2m (+1 if sphere: sum_{mult>0} |x_j|^2 - 1).
    relative=True : r_k = E_k/S_k.   relative=False: r_k = E_k/scale_k  (scale: (B,m) or (m,), default 1)."""
    B, N2 = z.shape
    n = N2 // 2
    m = n - 1
    xr = z[:, :n]
    xi = z[:, n:]
    x = xr + 1j * xi
    t = xr * xr + xi * xi
    g, gp = prof(t)
    if mult is None:
        mult = np.ones(n)
    mult = np.asarray(mult, float)
    M = 2 * m + (1 if sphere else 0)
    r = np.empty((B, M))
    J = np.empty((B, M, N2))
    ax = np.sqrt(t)
    xc = np.conj(x)
    xk1 = np.ones_like(x)                            # x^(k-1), updated incrementally
    ak = np.ones_like(t)                             # |x|^k
    with np.errstate(divide='ignore', invalid='ignore'):
        ak2 = np.where(t > 0, 1.0 / ax, 0.0)         # |x|^(k-2)  (k = 1: 1/|x|, set to 0 at the origin)
    for k in range(1, m + 1):
        gk = g[k - 1] * mult
        gpk = gp[k - 1] * mult
        xk = xk1 * x
        ak = ak * ax
        E = (xk * gk).sum(1)
        dEa = k * xk1 * gk + xk * xc * gpk          # d/dx_j   (Wirtinger)
        dEb = xk * x * gpk                           # d/dconj(x_j)
        dEx = dEa + dEb
        dEy = 1j * (dEa - dEb)
        if relative:
            S = (ak * gk).sum(1)
            dphi = 0.5 * k * ak2 * gk + ak * gpk     # d/dt of t^(k/2) g_k(t)
            dSx = 2 * xr * dphi
            dSy = 2 * xi * dphi
            rk = E / S
            drx = (dEx - rk[:, None] * dSx) / S[:, None]
            dry = (dEy - rk[:, None] * dSy) / S[:, None]
        else:
            if scale is None:
                rk, drx, dry = E, dEx, dEy
            else:
                sk = np.asarray(scale, float)[..., k - 1]      # scalar or (B,)
                rk = E / sk
                if np.ndim(sk) == 0:
                    drx, dry = dEx / sk, dEy / sk
                else:
                    drx, dry = dEx / sk[:, None], dEy / sk[:, None]
        xk1 = xk
        ak2 = np.ones_like(t) if k == 1 else ak2 * ax
        r[:, 2 * k - 2] = rk.real
        r[:, 2 * k - 1] = rk.imag
        J[:, 2 * k - 2, :n] = drx.real
        J[:, 2 * k - 2, n:] = dry.real
        J[:, 2 * k - 1, :n] = drx.imag
        J[:, 2 * k - 1, n:] = dry.imag
    if sphere:
        w = (mult > 0).astype(float)
        r[:, -1] = (t * w).sum(1) - 1.0
        J[:, -1, :n] = 2 * xr * w
        J[:, -1, n:] = 2 * xi * w
    return r, J


def power_sum_defl(z, mult=None):
    """P(x) = sqrt(sum_k |q_k|^2), q_k = (sum_j mult_j x_j^k)/(sum_j mult_j |x_j|^k), k=1..m, and its gradient (B,2n).
    For mult = 1 and x != 0:  P = 0  <=>  x is a regular n-gon (Newton's identities)."""
    B, N2 = z.shape
    n = N2 // 2
    m = n - 1
    xr = z[:, :n]
    xi = z[:, n:]
    x = xr + 1j * xi
    t = xr * xr + xi * xi
    ax = np.sqrt(t)
    if mult is None:
        mult = np.ones(n)
    mult = np.asarray(mult, float)
    P2 = np.zeros(B)
    gx = np.zeros((B, n))
    gy = np.zeros((B, n))
    for k in range(1, m + 1):
        xk1 = x ** (k - 1)
        pk = (xk1 * x * mult).sum(1)
        ak = ax ** k
        Nk = (ak * mult).sum(1)
        qk = pk / Nk
        if k >= 2:
            ak2 = ax ** (k - 2)
        else:
            with np.errstate(divide='ignore', invalid='ignore'):
                ak2 = np.where(t > 0, 1.0 / ax, 0.0)
        dpx = k * xk1 * mult
        dpy = 1j * dpx
        dNx = k * ak2 * xr * mult
        dNy = k * ak2 * xi * mult
        dqx = (dpx - qk[:, None] * dNx) / Nk[:, None]
        dqy = (dpy - qk[:, None] * dNy) / Nk[:, None]
        P2 += np.abs(qk) ** 2
        gx += (np.conj(qk)[:, None] * dqx).real
        gy += (np.conj(qk)[:, None] * dqy).real
    P = np.sqrt(P2)
    with np.errstate(divide='ignore', invalid='ignore'):
        grad = np.concatenate([gx, gy], axis=1) / P[:, None]
    return P, grad


def eval_deflated(z, prof, mult=None, sphere=True):
    """deflated residual R = r / P (r relative residual, P the power-sum distance from the polygons).
    R has no zero at the regular polygons (r and P vanish to the same order there)."""
    r, J = eval_system(z, prof, mult=mult, sphere=False, relative=True)
    P, gP = power_sum_defl(z, mult)
    R = r / P[:, None]
    JR = J / P[:, None, None] - r[:, :, None] * gP[:, None, :] / (P ** 2)[:, None, None]
    if sphere:
        B, N2 = z.shape
        n = N2 // 2
        w = np.ones(n) if mult is None else (np.asarray(mult, float) > 0).astype(float)
        t = z[:, :n] ** 2 + z[:, n:] ** 2
        con = ((t * w).sum(1) - 1.0)[:, None]
        Jc = np.concatenate([2 * z[:, :n] * w, 2 * z[:, n:] * w], axis=1)[:, None, :]
        R = np.concatenate([R, con], axis=1)
        JR = np.concatenate([JR, Jc], axis=1)
    return R, JR


# --------------------------------------------------------------------------------------------------------------
# batched Levenberg-Marquardt
# --------------------------------------------------------------------------------------------------------------
def lm_batch(fun, z0, maxit=400, lam0=1e-2, lam_min=1e-13, lam_max=1e10, ctol=1e-29, chunk=20):
    """Levenberg-Marquardt for a batch of starts. fun(z) -> (r (B,M), J (B,M,N)). Returns z, cost=|r|^2, nit."""
    z = np.array(z0, float)
    B, N = z.shape
    with np.errstate(all='ignore'):
        r, J = fun(z)
    c = (r * r).sum(1)
    bad = ~np.isfinite(c)
    c[bad] = np.inf
    lam = np.full(B, lam0)
    I = np.eye(N)
    nit = np.zeros(B, int)
    active = np.isfinite(c) & (c > ctol)
    for it in range(maxit):
        idx = np.nonzero(active)[0]
        if idx.size == 0:
            break
        Ja = J[idx]
        ra = r[idx]
        g = np.einsum('bij,bi->bj', Ja, ra)
        A = np.einsum('bij,bik->bjk', Ja, Ja)
        A = A + lam[idx][:, None, None] * I
        try:
            step = -np.linalg.solve(A, g[..., None])[..., 0]
        except np.linalg.LinAlgError:
            step = np.zeros_like(g)
            for ii in range(idx.size):
                try:
                    step[ii] = -np.linalg.solve(A[ii], g[ii])
                except np.linalg.LinAlgError:
                    step[ii] = 0.0
        zn = z[idx] + step
        with np.errstate(all='ignore'):
            rn, Jn = fun_sub(fun, zn, idx)
        cn = (rn * rn).sum(1)
        ok = np.isfinite(cn) & (cn < c[idx]) & np.isfinite(Jn).all(axis=(1, 2))
        io = idx[ok]
        z[io] = zn[ok]
        r[io] = rn[ok]
        J[io] = Jn[ok]
        c[io] = cn[ok]
        lam[io] = np.maximum(lam[io] / 6.0, lam_min)
        ib = idx[~ok]
        lam[ib] = lam[ib] * 5.0
        nit[idx] += 1
        active[idx] = (c[idx] > ctol) & (lam[idx] < lam_max)
    return z, c, nit


def fun_sub(fun, zn, idx):
    """call fun on a subset; fun may carry per-start data (attribute 'take') -- see BatchFun."""
    if hasattr(fun, 'take'):
        return fun.take(idx)(zn)
    return fun(zn)


class BatchFun:
    """wraps eval_system with per-start arrays (profile parameters / multiplicities) so that lm_batch can
    evaluate on subsets of the batch.  make(idx) must return a function z -> (r, J) for the starts idx."""

    def __init__(self, make, B):
        self.make = make
        self.B = B
        self._full = make(np.arange(B))

    def __call__(self, z):
        return self._full(z)

    def take(self, idx):
        return self.make(idx)


def gn_polish(fun, z, c, nsteps=8, rcond=1e-9, only_below=1e-6):
    """minimal-norm Gauss-Newton steps (pseudo-inverse) on the starts with cost < only_below."""
    z = z.copy()
    c = c.copy()
    for _ in range(nsteps):
        idx = np.nonzero(np.isfinite(c) & (c < only_below) & (c > 1e-31))[0]
        if idx.size == 0:
            break
        with np.errstate(all='ignore'):
            r, J = fun_sub(fun, z[idx], idx)
        if not np.isfinite(J).all():
            good = np.isfinite(J).all(axis=(1, 2)) & np.isfinite(r).all(axis=1)
            idx = idx[good]
            r = r[good]
            J = J[good]
            if idx.size == 0:
                break
        step = -np.einsum('bij,bj->bi', np.linalg.pinv(J, rcond=rcond), r)
        zn = z[idx] + step
        with np.errstate(all='ignore'):
            rn, _ = fun_sub(fun, zn, idx)
        cn = (rn * rn).sum(1)
        ok = np.isfinite(cn) & (cn < c[idx])
        z[idx[ok]] = zn[ok]
        c[idx[ok]] = cn[ok]
        if not ok.any():
            break
    return z, c


# --------------------------------------------------------------------------------------------------------------
# classification
# --------------------------------------------------------------------------------------------------------------
def polygon_defect(x):
    """scale-free distance of the list x (shape (B,n)) from the set of regular n-gons centred at 0:
       max( spread of the moduli / max modulus ,  max_{k=1..n-1} |sum_j x_j^k| / sum_j |x_j|^k ).
       It is 0 exactly for regular n-gons (x != 0)."""
    x = np.asarray(x, complex)
    n = x.shape[-1]
    ax = np.abs(x)
    R = ax.max(-1)
    spread = (R - ax.min(-1)) / R
    q = np.zeros(x.shape[:-1])
    for k in range(1, n):
        q = np.maximum(q, np.abs((x ** k).sum(-1)) / (ax ** k).sum(-1))
    return np.maximum(spread, q)


def is_regular_polygon(x, tol=1e-6):
    """True iff: all moduli equal within tol (relative), the n numbers (x_j/R)^n agree within tol*n, and the
    points are pairwise separated by at least half the side of the n-gon."""
    x = np.asarray(x, complex)
    n = x.shape[-1]
    ax = np.abs(x)
    R = ax.max(-1)
    okr = (R - ax.min(-1)) <= tol * R
    u = (x / R[..., None]) ** n
    oku = np.abs(u - u[..., :1]).max(-1) <= tol * n
    d = np.abs(x[..., :, None] - x[..., None, :]) + 10.0 * R[..., None, None] * np.eye(n)
    okd = d.min(axis=(-1, -2)) >= R * math.sin(math.pi / n)
    return okr & oku & okd


def polygon_class(x):
    """label of a labelled regular n-gon modulo rotation: the order of the indices by increasing angle, starting
    from index 0.  There are (n-1)! possible values."""
    ang = np.angle(x / x[0]) % (2 * np.pi)
    ang[0] = 0.0
    return tuple(int(i) for i in np.argsort(ang, kind='stable'))


def solve_batch(fun, x0, maxit=500, polish=True):
    """LM from the starts x0 (complex (B,n)) followed by Gauss-Newton polishing. Returns x, cost, nit."""
    z, c, nit = lm_batch(fun, x_to_z(x0), maxit=maxit)
    if polish:
        z, c = gn_polish(fun, z, c)
    return z_to_x(z), c, nit


def summarise(x, rel, tol=1e-12):
    """classification of the end points of a batch: converged (rel < tol) -> polygon / other; else not converged."""
    conv = np.isfinite(rel) & (rel < tol)
    poly = np.zeros(len(rel), bool)
    if conv.any():
        poly[conv] = is_regular_polygon(x[conv])
    other = conv & ~poly
    return conv, poly, other


# --------------------------------------------------------------------------------------------------------------
# start generators (complex arrays (B,n)); none of them is normalised
# --------------------------------------------------------------------------------------------------------------
def cgauss(rng, shape):
    return rng.normal(size=shape) + 1j * rng.normal(size=shape)


def starts(rng, n, B, kind):
    if kind == 'gauss':
        return cgauss(rng, (B, n))
    if kind == 'unequal3':                       # moduli spread over 3 decades
        return 10.0 ** rng.uniform(-3, 0, (B, n)) * np.exp(2j * np.pi * rng.uniform(size=(B, n)))
    if kind == 'unequal6':                       # moduli spread over 6 decades
        return 10.0 ** rng.uniform(-6, 0, (B, n)) * np.exp(2j * np.pi * rng.uniform(size=(B, n)))
    if kind == 'cluster':                        # 1..3 tight clusters
        x = np.empty((B, n), complex)
        for b in range(B):
            c = rng.integers(1, 4)
            cen = cgauss(rng, c)
            lab = rng.integers(0, c, n)
            x[b] = cen[lab] + 10.0 ** rng.uniform(-4, -1) * cgauss(rng, n)
        return x
    if kind == 'nearrep':                        # some points nearly repeated (1e-6 .. 1e-3)
        x = cgauss(rng, (B, n))
        for b in range(B):
            c = rng.integers(1, n)               # number of distinct values
            lab = np.concatenate([np.arange(c), rng.integers(0, c, n - c)])
            x[b] = x[b, lab] * (1 + 10.0 ** rng.uniform(-6, -3) * cgauss(rng, n))
        return x
    if kind == 'rep':                            # exactly repeated points (at least one repetition)
        x = cgauss(rng, (B, n))
        for b in range(B):
            c = rng.integers(1, n)
            lab = np.concatenate([np.arange(c), rng.integers(0, c, n - c)])
            x[b] = x[b, lab]
        return x
    if kind == 'zero':                           # 1..n-1 points exactly at the origin
        x = cgauss(rng, (B, n))
        for b in range(B):
            c = rng.integers(1, n)
            x[b, rng.permutation(n)[:c]] = 0.0
        return x
    if kind == 'nearzero':                       # 1..n-1 points very close to the origin
        x = cgauss(rng, (B, n))
        for b in range(B):
            c = rng.integers(1, n)
            x[b, rng.permutation(n)[:c]] *= 10.0 ** rng.uniform(-10, -3)
        return x
    if kind == 'rings':                          # C_d-symmetric: q rings of d points, rest at 0 or generic
        x = np.zeros((B, n), complex)
        for b in range(B):
            d = rng.integers(2, n + 1)
            q = rng.integers(1, n // d + 1)
            rad = 10.0 ** rng.uniform(-1, 1, q)
            ph = rng.uniform(0, 2 * np.pi, q)
            pts = (rad[:, None] * np.exp(1j * (ph[:, None] + 2 * np.pi * np.arange(d)[None, :] / d))).ravel()
            rest = n - d * q
            tail = np.zeros(rest, complex) if rng.uniform() < 0.5 else cgauss(rng, rest)
            x[b] = np.concatenate([pts, tail])
        return x
    if kind == 'conj':                           # symmetric under complex conjugation
        x = np.zeros((B, n), complex)
        for b in range(B):
            npair = rng.integers(0, n // 2 + 1)
            w = cgauss(rng, npair)
            real = rng.normal(size=n - 2 * npair)
            x[b] = np.concatenate([w, np.conj(w), real])
        return x
    if kind == 'nearpoly':                       # perturbed regular n-gons
        base = np.exp(2j * np.pi * np.arange(n) / n)[None, :]
        return base * np.exp(10.0 ** rng.uniform(-3, -0.3, (B, 1)) * cgauss(rng, (B, n)))
    if kind == 'subpoly':                        # regular n'-gon (n' < n) plus extra points (0, centre cluster, or far)
        x = np.zeros((B, n), complex)
        for b in range(B):
            n1 = rng.integers(2, n)
            pts = np.exp(2j * np.pi * (np.arange(n1) + rng.uniform()) / n1)
            mode = rng.integers(0, 4)
            if mode == 0:
                tail = np.zeros(n - n1, complex)
            elif mode == 1:
                tail = 1e-3 * cgauss(rng, n - n1)
            elif mode == 2:
                n2 = n - n1
                tail = 10.0 ** rng.uniform(-1, 1) * np.exp(2j * np.pi * (np.arange(n2) + rng.uniform()) / n2)
            else:
                tail = 10.0 ** rng.uniform(0, 2) * cgauss(rng, n - n1)
            x[b] = np.concatenate([pts, tail])
        return x
    raise ValueError(kind)


ALL_KINDS = ['gauss', 'unequal3', 'unequal6', 'cluster', 'nearrep', 'rep', 'zero', 'nearzero', 'rings', 'conj',
             'nearpoly', 'subpoly']


def normalise(x, mult=None):
    """scale every row to sum_{mult>0} |x_j|^2 = 1 (rows that are identically 0 get a random direction 1)."""
    x = np.array(x, complex)
    w = 1.0 if mult is None else (np.asarray(mult) > 0)
    nrm = np.sqrt((np.abs(x) ** 2 * w).sum(-1))
    nrm[nrm == 0] = 1.0
    return x / nrm[..., None]


def partitions(n, maxpart=None):
    """all partitions of n as non-increasing tuples."""
    if maxpart is None:
        maxpart = n
    if n == 0:
        yield ()
        return
    for a in range(min(n, maxpart), 0, -1):
        for rest in partitions(n - a, a):
            yield (a,) + rest


# --------------------------------------------------------------------------------------------------------------
# direct evaluation of the definition (independent of eq:fk): Fourier coefficients of f_x on the unit circle
# --------------------------------------------------------------------------------------------------------------
def fourier_def(x, H, N=None):
    """c_k = (1/N) sum_p f_x(e^{2 pi i p/N}) e^{-2 pi i k p/N}, k = 0..m, f_x(z) = sum_j (H+|z-x_j|^2)^m.
    Exact up to rounding for N >= 2m+1 (f_x is a trigonometric polynomial of degree m). x: (n,) complex."""
    x = np.asarray(x, complex)
    n = x.size
    m = n - 1
    N = N or (4 * m + 8)
    zc = np.exp(2j * np.pi * np.arange(N) / N)
    f = ((H + np.abs(zc[:, None] - x[None, :]) ** 2) ** m).sum(1)
    c = np.fft.fft(f) / N
    return c[:m + 1]


def circle_oscillation(x, H, N=None):
    """(max - min)/mean of f_x on the unit circle (N-point sample), the quantity of the conjecture itself."""
    x = np.asarray(x, complex)
    m = x.size - 1
    N = N or 64 * (m + 1)
    zc = np.exp(2j * np.pi * np.arange(N) / N)
    f = ((H + np.abs(zc[:, None] - x[None, :]) ** 2) ** m).sum(1)
    return (f.max() - f.min()) / f.mean()


# --------------------------------------------------------------------------------------------------------------
# mpmath: Newton polishing of a solution of the square system (equations + fixed norm + phase gauge)
# --------------------------------------------------------------------------------------------------------------
def mp_profile(kind, n, par):
    """returns function t -> (list g_k, list g_k'), k = 1..m, in mpmath."""
    import mpmath as mp
    m = n - 1
    tab = gamma_table(m)
    if kind == 'Sinf':
        def prof(t):
            return ([t ** (m - k) for k in range(1, m + 1)],
                    [(m - k) * t ** (m - k - 1) if m - k >= 1 else mp.mpf(0) for k in range(1, m + 1)])
    elif kind == 'Salpha':
        al = mp.mpf(par)

        def prof(t):
            return ([(al + t) ** (m - k) for k in range(1, m + 1)],
                    [(m - k) * (al + t) ** (m - k - 1) if m - k >= 1 else mp.mpf(0) for k in range(1, m + 1)])
    elif kind == 'NR':
        Hh = mp.mpf(par)

        def prof(t):
            A = Hh + 1 + t
            g = []
            gp = []
            for k in range(1, m + 1):
                s = mp.mpf(0)
                sp = mp.mpf(0)
                for b, gam in enumerate(tab[k]):
                    e = m - 2 * b - k
                    s += gam * t ** b * A ** e
                    d = mp.mpf(0)
                    if b >= 1:
                        d += b * t ** (b - 1) * A ** e
                    if e >= 1:
                        d += t ** b * e * A ** (e - 1)
                    sp += gam * d
                g.append(s)
                gp.append(sp)
            return g, gp
    elif kind == 'family':
        eps, p, q = [mp.mpf(v) for v in par]

        def prof(t):
            kap = eps * p * q
            base = p + q * t
            g = []
            gp = []
            for k in range(1, m + 1):
                s = mp.mpf(0)
                sp = mp.mpf(0)
                for b, gam in enumerate(tab[k]):
                    e = m - 2 * b - k
                    s += gam * kap ** b * t ** b * base ** e
                    d = mp.mpf(0)
                    if b >= 1:
                        d += b * t ** (b - 1) * base ** e
                    if e >= 1:
                        d += t ** b * e * q * base ** (e - 1)
                    sp += gam * kap ** b * d
                gp.append(sp)
                g.append(s)
            return g, gp
    else:
        raise ValueError(kind)
    return prof


def mp_E_and_jac(xs, prof, mult=None):
    """xs: list of mpc. returns E (list of mpc, k=1..m), S (list of mpf), and the real Jacobian of
    (Re E_1, Im E_1, ..) w.r.t. (Re x_1..Re x_n, Im x_1..Im x_n) as an mp.matrix (2m x 2n)."""
    import mpmath as mp
    n = len(xs)
    m = n - 1
    if mult is None:
        mult = [1] * n
    E = [mp.mpc(0)] * m
    S = [mp.mpf(0)] * m
    J = mp.matrix(2 * m, 2 * n)
    for j, x in enumerate(xs):
        if mult[j] == 0:
            continue
        t = x.real ** 2 + x.imag ** 2
        g, gp = prof(t)
        ax = mp.sqrt(t)
        for k in range(1, m + 1):
            gk = g[k - 1] * mult[j]
            gpk = gp[k - 1] * mult[j]
            xk1 = x ** (k - 1)
            xk = xk1 * x
            E[k - 1] += xk * gk
            S[k - 1] += ax ** k * gk
            dEa = k * xk1 * gk + xk * mp.conj(x) * gpk
            dEb = xk * x * gpk
            dEx = dEa + dEb
            dEy = 1j * (dEa - dEb)
            J[2 * k - 2, j] = dEx.real
            J[2 * k - 1, j] = dEx.imag
            J[2 * k - 2, n + j] = dEy.real
            J[2 * k - 1, n + j] = dEy.imag
    return E, S, J


def mp_polish(x0, kind, par, dps=50, maxit=40, mult=None, verbose=False):
    """Newton iteration in mpmath for the square system
         E_k(x)/S_k(x0) = 0 (k=1..m),  sum|x_j|^2 = sum|x0_j|^2,  Im sum conj(x0_j) x_j = 0.
    Returns (list of mpc, relative residual max_k |E_k|/S_k as mpf, number of iterations, last step size)."""
    import mpmath as mp
    old = mp.mp.dps
    mp.mp.dps = dps + 10
    try:
        n = len(x0)
        m = n - 1
        prof = mp_profile(kind, n, par)
        x0m = [mp.mpc(complex(v)) if not isinstance(v, mp.mpc) else v for v in x0]
        xs = list(x0m)
        rho2 = sum(abs(v) ** 2 for v in x0m)
        _, S0, _ = mp_E_and_jac(x0m, prof, mult)
        last = mp.inf
        it = 0
        for it in range(1, maxit + 1):
            E, S, J = mp_E_and_jac(xs, prof, mult)
            A = mp.matrix(2 * n, 2 * n)
            rhs = mp.matrix(2 * n, 1)
            for k in range(m):
                for c in range(2 * n):
                    A[2 * k, c] = J[2 * k, c] / S0[k]
                    A[2 * k + 1, c] = J[2 * k + 1, c] / S0[k]
                rhs[2 * k] = E[k].real / S0[k]
                rhs[2 * k + 1] = E[k].imag / S0[k]
            for j in range(n):
                A[2 * m, j] = 2 * xs[j].real / rho2
                A[2 * m, n + j] = 2 * xs[j].imag / rho2
                A[2 * m + 1, j] = -x0m[j].imag / rho2
                A[2 * m + 1, n + j] = x0m[j].real / rho2
            rhs[2 * m] = (sum(abs(v) ** 2 for v in xs) - rho2) / rho2
            rhs[2 * m + 1] = sum((mp.conj(a) * b).imag for a, b in zip(x0m, xs)) / rho2
            try:
                d = mp.lu_solve(A, rhs)
            except ZeroDivisionError:
                break
            xs = [xs[j] - mp.mpc(d[j], d[n + j]) for j in range(n)]
            last = max(abs(d[i]) for i in range(2 * n))
            if verbose:
                print('   mp newton it', it, 'step', mp.nstr(last, 5))
            if last < mp.mpf(10) ** (-(dps + 5)):
                break
        E, S, _ = mp_E_and_jac(xs, prof, mult)
        rel = max(abs(E[k]) / S[k] for k in range(m))
        return xs, rel, it, last
    finally:
        mp.mp.dps = old


def mp_polygon_defect(xs, dps=50):
    """as polygon_defect, in mpmath."""
    import mpmath as mp
    old = mp.mp.dps
    mp.mp.dps = dps + 10
    try:
        n = len(xs)
        ax = [abs(v) for v in xs]
        R = max(ax)
        d = (R - min(ax)) / R
        for k in range(1, n):
            d = max(d, abs(sum(v ** k for v in xs)) / sum(a ** k for a in ax))
        return d
    finally:
        mp.mp.dps = old


def load_nrcore():
    import nrcore
    return nrcore


def fmt(v):
    return f"{v:.3e}"


# --------------------------------------------------------------------------------------------------------------
# generic counterexample search for the non-homogeneous systems  S_alpha  and  NR(H)
# --------------------------------------------------------------------------------------------------------------
KINDS_DEFAULT = {'gauss': 3000, 'unequal3': 1500, 'unequal6': 800, 'cluster': 800, 'nearrep': 800, 'rep': 600,
                 'zero': 600, 'nearzero': 800, 'rings': 800, 'conj': 800, 'nearpoly': 200, 'subpoly': 800}


def slice_par_Salpha(alpha):
    def par(rho):
        d = alpha / rho ** 2
        return np.zeros_like(d), d / (1 + d), 1 / (1 + d)
    return par


def slice_par_NR(H):
    def par(rho):
        d = (1.0 + H) / rho ** 2
        return np.full_like(d, 1.0 / (1.0 + H)), d / (1 + d), 1 / (1 + d)
    return par


def attack_system(n, label, direct_prof, slice_par, rho_nat, rng, scale=1.0, tol=1e-12, kinds=None,
                  mp_kind=None, mp_par=None, H_def=None, parts='ABCDE', decades=3.0, verbose=True):
    """Searches for solutions of  sum_j x_j^k g_k(|x_j|^2) = 0 (k=1..m)  that are not regular n-gons.
       direct_prof : the profile in the original coordinates (independent formula; used for every final check)
       slice_par   : rho -> (eps, p, q): parameters of eq:Ffamily such that a = x/rho, |a| = 1 solves the family
                     system iff x solves the original system (eq:normalise of the paper)
       rho_nat     : natural length scale (sqrt(alpha), sqrt(1+H)); norms are sampled as rho_nat * 10^U(-decades, decades)
    Parts: A1 slices of fixed norm (square system on the sphere), A2 free norm (underdetermined LM in the original
    coordinates), B strata (multiplicities, points pinned at 0), C deflation on slices, D scipy cross-checks,
    E mpmath re-polish.  Returns a dict with counts and the list of anomalies."""
    import math as _m
    m = n - 1
    kinds = kinds or KINDS_DEFAULT
    out = dict(label=label, n=n, starts=0, conv=0, poly=0, other=0, anomalies=[], classes=set())
    pr = print if verbose else (lambda *a, **k: None)
    pr(f"\n================ {label}, n = {n}  ((n-1)! = {_m.factorial(m)} labelled polygon classes per norm) ================")
    samples = []

    def slice_fun(eps, p, q, deflated=False):
        def make(idx):
            prof = prof_family(n, eps[idx][:, None], p[idx][:, None], q[idx][:, None])
            if deflated:
                return lambda z: eval_deflated(z, prof, sphere=True)
            return lambda z: eval_system(z, prof, sphere=True, relative=True)
        return BatchFun(make, len(eps))

    def free_fun(rho, mult=None):
        def make(idx):
            rh = rho[idx][:, None]

            def f(zeta):
                r, J = eval_system(zeta * rh, direct_prof, mult=mult, relative=True)
                return r, J * rh[:, :, None]
            return f
        return BatchFun(make, len(rho))

    def tally(tag, kind, x, rel, nit, rho):
        conv, poly, other = summarise(x, rel, tol)
        nc = ~conv
        for xx in x[poly]:
            out['classes'].add(polygon_class(xx))
        dmax = polygon_defect(x[poly]).max() if poly.any() else float('nan')
        mn = rel[nc].min() if nc.any() else float('nan')
        if poly.any():
            Rr = np.abs(x[poly]).max(1) / rho_nat
            rr = f"{Rr.min():9.2e} {Rr.max():9.2e}"
        else:
            rr = f"{'nan':>9s} {'nan':>9s}"
        pr(f"   {tag:3s}{kind:10s} {len(rel):6d} {conv.sum():6d} {poly.sum():6d} {other.sum():6d} {nc.sum():8d} {mn:12.3e}"
           f" {dmax:11.2e} {rr} {int(np.median(nit)):5d}")
        out['starts'] += len(rel)
        out['conv'] += int(conv.sum())
        out['poly'] += int(poly.sum())
        out['other'] += int(other.sum())
        for xx in x[other]:
            out['anomalies'].append((tag, label, n, kind, xx.copy()))
        if poly.any() and len(samples) < 2:
            samples.append(x[poly][0].copy())
        if H_def is not None and poly.any():
            # the definition itself: oscillation of f_x on the unit circle, for a few converged solutions
            for xx in x[poly][:3]:
                out['osc'] = max(out.get('osc', 0.0), circle_oscillation(xx, H_def))
        return (mn, kind, x[np.argmin(np.where(nc, rel, np.inf))].copy()) if nc.any() else None

    head = (f"   {'':3s}{'starts':10s} {'N':>6s} {'conv':>6s} {'n-gon':>6s} {'other':>6s} {'notconv':>8s} {'min rel(nc)':>12s}"
            f" {'max defect':>11s} {'Rmin/nat':>9s} {'Rmax/nat':>9s} {'it':>5s}")
    worst = []
    if 'A' in parts:
        pr("A1 slices |x| = rho fixed (unit-sphere form of eq:normalise), A2 free norm (original coordinates);"
           " converged: max_k|E_k|/S_k < 1e-12 in the original coordinates")
        pr(head)
        for kind, B0 in kinds.items():
            B = max(40, int(B0 * scale))
            a0 = normalise(starts(rng, n, B, kind))
            rho = rho_nat * 10.0 ** rng.uniform(-decades, decades, B)
            eps, p, q = slice_par(rho)
            a, c, nit = solve_batch(slice_fun(eps, p, q), a0, maxit=600)
            x = a * rho[:, None]
            with np.errstate(all='ignore'):
                rel = rel_residual(x, direct_prof)
            rel[~np.isfinite(rel)] = np.inf
            w = tally('A1 ', kind, x, rel, nit, rho)
            if w:
                worst.append(w)
        for kind, B0 in kinds.items():
            B = max(40, int(B0 * scale * 0.5))
            a0 = normalise(starts(rng, n, B, kind))
            rho = rho_nat * 10.0 ** rng.uniform(-decades, decades, B)
            zeta, c, nit = solve_batch(free_fun(rho), a0, maxit=600)
            x = zeta * rho[:, None]
            with np.errstate(all='ignore'):
                rel = rel_residual(x, direct_prof)
            rel[~np.isfinite(rel)] = np.inf
            w = tally('A2 ', kind, x, rel, nit, rho)
            if w:
                worst.append(w)
        pr(f"   TOTAL: starts {out['starts']}, converged {out['conv']}, regular n-gons {out['poly']}, OTHER {out['other']};"
           f" distinct labelled polygon classes reached: {len(out['classes'])} of {_m.factorial(m)}"
           + (f"; max oscillation of f_x on the unit circle over sampled converged solutions: {out.get('osc', float('nan')):.2e}"
              if H_def is not None else ''))
        if worst:
            worst.sort(key=lambda t: t[0])
            rl, kd, xx = worst[0]
            pr(f"   smallest relative residual among non-converged runs: {rl:.3e} (family {kd}); polygon defect"
               f" {polygon_defect(xx[None, :])[0]:.3e}; moduli/rho_nat {np.sort(np.abs(xx)) / rho_nat}")
            out['min_nc'] = rl
            # follow-up of the non-converged runs with the smallest residuals (one per start family, three families):
            # LM is continued from the end point, on the slice through it, with a ten times larger iteration budget.
            # A run that was merely slow ends at a regular n-gon; a local minimum of |r| stays where it is.
            out['followup'] = []
            for (rl_, kd_, x_) in worst[:3]:
                if not np.isfinite(rl_) or not np.all(np.isfinite(x_)) or np.linalg.norm(x_) == 0:
                    continue
                rho_ = np.array([np.linalg.norm(x_)])
                e_, p_, q_ = slice_par(rho_)
                a_, c_, nit_ = solve_batch(slice_fun(e_, p_, q_), (x_ / rho_[0])[None, :], maxit=6000)
                xx_ = a_ * rho_[:, None]
                with np.errstate(all='ignore'):
                    rel_ = rel_residual(xx_, direct_prof)
                r2 = float(rel_[0]) if np.isfinite(rel_[0]) else float('inf')
                isp = bool(r2 < tol and is_regular_polygon(xx_)[0])
                if r2 < tol and not isp:
                    out['anomalies'].append(('A-followup', label, n, kd_, xx_[0].copy()))
                out['followup'].append((rl_, kd_, r2, isp))
                pr(f"      follow-up ({kd_}, residual {rl_:.3e}): after {int(nit_[0])} more LM iterations residual {r2:.3e}, polygon defect"
                   f" {polygon_defect(xx_)[0]:.2e} -> " + ('regular n-gon (the run was slow, not a new solution)' if isp else
                                                           ('CONVERGED TO A NON-POLYGON' if r2 < tol else 'stays at a positive local minimum of the residual')))
    if 'B' in parts:
        Bs = max(40, int(400 * scale))
        lines = []
        for nprime in range(1, n + 1):
            for part in partitions(nprime):
                if nprime == n and len(part) == n:
                    continue
                pp = len(part)
                mult = np.zeros(n)
                mult[:pp] = part
                if pp == 1:
                    best = 1.0
                else:
                    x0 = np.zeros((Bs, n), complex)
                    half = Bs // 2
                    x0[:half, :pp] = cgauss(rng, (half, pp))
                    x0[half:, :pp] = 10.0 ** rng.uniform(-2, 0, (Bs - half, pp)) * np.exp(2j * np.pi * rng.uniform(size=(Bs - half, pp)))
                    x0 = normalise(x0, mult)
                    rho = rho_nat * 10.0 ** rng.uniform(-2, 2, Bs)
                    zeta, c, nit = solve_batch(free_fun(rho, mult), x0, maxit=400)
                    x = zeta * rho[:, None]
                    with np.errstate(all='ignore'):
                        rel = rel_residual(x, direct_prof, mult)
                    rel[~np.isfinite(rel)] = np.inf
                    best = rel.min()
                    if best < tol:
                        out['anomalies'].append(('B', label, n, part, x[np.argmin(rel)].copy()))
                lines.append((best, part, n - nprime))
        lines.sort(key=lambda t: t[0])
        out['strata_min'] = lines[0][0]
        pr(f"B  {len(lines)} strata (multiplicities; points pinned at 0), {Bs} starts each, free norm: overall min of"
           f" max_k|r_k| = {lines[0][0]:.4f} at mult {lines[0][1]} zeros {lines[0][2]};"
           f" next: {lines[1][0]:.4f} {lines[1][1]}/{lines[1][2]}, {lines[2][0]:.4f} {lines[2][1]}/{lines[2][2]}")
    if 'C' in parts:
        Bd = max(40, int(800 * scale))
        psi_all = []
        dfc_all = []
        for kind in ('gauss', 'unequal3', 'cluster', 'conj'):
            a0 = normalise(starts(rng, n, Bd, kind))
            rho = rho_nat * 10.0 ** rng.uniform(-decades, decades, Bd)
            eps, p, q = slice_par(rho)
            fd = slice_fun(eps, p, q, deflated=True)
            z, c, nit = lm_batch(fd, x_to_z(a0), maxit=300)
            with np.errstate(all='ignore'):
                prof = prof_family(n, eps[:, None], p[:, None], q[:, None])
                R, _ = eval_deflated(z, prof, sphere=False)
            psi = np.sqrt((R ** 2).sum(1))
            good = np.isfinite(psi)
            psi_all.append(psi[good])
            dfc_all.append(polygon_defect(z_to_x(z)[good]))
        psi_all = np.concatenate(psi_all)
        dfc_all = np.concatenate(dfc_all)
        far = dfc_all > 1e-3
        out['psi_min'] = psi_all.min()
        pr(f"C  deflation psi = |r|_2/P on slices, {psi_all.size} runs: min psi = {psi_all.min():.4f}, 1% quantile"
           f" {np.quantile(psi_all, 0.01):.4f}, median {np.median(psi_all):.4f}; ending away from polygons (defect > 1e-3):"
           f" {far.sum()}, their min psi = {psi_all[far].min() if far.any() else float('nan'):.4f}")
        if psi_all.min() < 1e-6:
            out['anomalies'].append(('C', label, n, 'deflated psi', psi_all.min()))
    if 'D' in parts:
        from scipy.optimize import least_squares
        Bq = max(10, int(60 * scale))
        cnt = dict(poly=0, other=0, notconv=0)
        a0s = normalise(np.concatenate([starts(rng, n, Bq, 'gauss'), starts(rng, n, Bq, 'unequal3')]))
        rhos = rho_nat * 10.0 ** rng.uniform(-decades, decades, len(a0s))
        for a0, rho in zip(a0s, rhos):
            eps, p, q = slice_par(np.array([rho]))
            prof = prof_family(n, eps[0], p[0], q[0])
            g0 = np.concatenate([-a0.imag, a0.real])

            def sq(zz, prof=prof, g0=g0):
                r, J = eval_system(zz[None, :], prof, sphere=True, relative=True)
                return np.concatenate([r[0], [g0 @ zz]])

            def sqjac(zz, prof=prof, g0=g0):
                r, J = eval_system(zz[None, :], prof, sphere=True, relative=True)
                return np.vstack([J[0], g0[None, :]])
            sol = least_squares(sq, x_to_z(a0), jac=sqjac, method='lm', xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=2000)
            xx = z_to_x(sol.x) * rho
            rl = rel_residual(xx[None, :], direct_prof)[0]
            if np.isfinite(rl) and rl < tol:
                if is_regular_polygon(xx[None, :])[0]:
                    cnt['poly'] += 1
                else:
                    cnt['other'] += 1
                    out['anomalies'].append(('D1', label, n, 'scipy-lm', xx.copy()))
            else:
                cnt['notconv'] += 1
        pr(f"D1 scipy/MINPACK lm, square slice system, {len(a0s)} starts: regular n-gon {cnt['poly']}, other {cnt['other']},"
           f" not converged {cnt['notconv']}")
        cnt = dict(zero=0, poly=0, other=0, notconv=0)

        def raw(zz):
            r, J = eval_system(zz[None, :], direct_prof, relative=False)
            return r[0]

        def rawjac(zz):
            r, J = eval_system(zz[None, :], direct_prof, relative=False)
            return J[0]
        rhos = rho_nat * 10.0 ** rng.uniform(-1, 1, len(a0s))
        for a0, rho in zip(a0s, rhos):
            sol = least_squares(raw, x_to_z(a0 * rho), jac=rawjac, method='trf', x_scale='jac', xtol=1e-15, ftol=1e-15,
                                gtol=1e-15, max_nfev=3000)
            xx = z_to_x(sol.x)
            with np.errstate(all='ignore'):
                rl = rel_residual(xx[None, :], direct_prof)[0]
            if np.isfinite(rl) and rl < tol:
                if is_regular_polygon(xx[None, :])[0]:
                    cnt['poly'] += 1
                else:
                    cnt['other'] += 1
                    out['anomalies'].append(('D2', label, n, 'scipy-trf', xx.copy()))
            elif np.linalg.norm(xx) < 1e-3 * rho:
                cnt['zero'] += 1
            else:
                cnt['notconv'] += 1
        pr(f"D2 scipy trf, raw un-normalised system, {len(a0s)} starts: regular n-gon {cnt['poly']}, zero (collapsed) {cnt['zero']},"
           f" other {cnt['other']}, not converged {cnt['notconv']}")
    if 'E' in parts and mp_kind is not None:
        import mpmath as mp
        res = []
        for xx in samples:
            xs, rel, it, last = mp_polish(xx, mp_kind, mp_par, dps=50)
            res.append(f"res {mp.nstr(rel, 3)} defect {mp.nstr(mp_polygon_defect(xs, 50), 3)}")
        pr("E  mpmath (50 digits) re-polish of converged polygons: " + "; ".join(res))
    return out


def report_anomalies(all_anoms, mp_info=None):
    """prints the anomalies of attack_system; mp_info: function(label) -> (mp_kind, mp_par) for re-polishing."""
    print("\n================ anomalies ================")
    if not all_anoms:
        print("none: no converged solution other than regular n-gons; no stratum minimum below 1e-12; no deflated zero.")
        return
    import mpmath as mp
    for a in all_anoms:
        print(a[:4])
        if isinstance(a[4], np.ndarray):
            xx = a[4]
            print("   x =", xx)
            if mp_info is not None:
                try:
                    kind, par = mp_info(a[1])
                    xs, rel, it, last = mp_polish(xx, kind, par, dps=50)
                    print("   mp polish (50 digits): residual", mp.nstr(rel, 5), "polygon defect",
                          mp.nstr(mp_polygon_defect(xs, 50), 5), "last Newton step", mp.nstr(last, 3))
                    print("   polished x =", [mp.nstr(v, 40) for v in xs])
                except Exception as e:      # noqa: BLE001
                    print("   mp polish failed:", repr(e))
        else:
            print("   value", a[4])
