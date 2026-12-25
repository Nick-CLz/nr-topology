"""B05_lib.py -- helper library for task B05 (monotone quantities / Pohozaev-type identities).

Weighted Nikolov-Rafailov system (n points, m = n-1, shift H >= 0, weights w_j > 0):
    f(z) = sum_j w_j (H + |z - x_j|^2)^m      constant on |z| = 1
    <=>  E_k = sum_j w_j x_j^k G_k(|x_j|^2) = 0,  k = 1..m,
    G_k(t) = sum_b m!/((b+k)! b! (m-2b-k)!) t^b (H+1+t)^(m-2b-k).
Float64, meant for small n (n <= 7).  Everything here is re-derived in the report; nothing is imported from the archive.
"""
import itertools
import numpy as np
from math import factorial


def G_all(n, H, t):
    """G[k,j], dG[k,j] = G_k(t_j), G_k'(t_j) for k = 0..m (t: 1-d array)."""
    m = n - 1
    t = np.atleast_1d(np.asarray(t, float))
    A = H + 1.0 + t
    G = np.zeros((m + 1, len(t)))
    dG = np.zeros((m + 1, len(t)))
    for k in range(m + 1):
        for b in range((m - k) // 2 + 1):
            e = m - 2 * b - k
            cf = factorial(m) / (factorial(b + k) * factorial(b) * factorial(e))
            G[k] += cf * t**b * A**e
            if b > 0:
                dG[k] += cf * b * t**(b - 1) * A**e
            if e > 0:
                dG[k] += cf * t**b * e * A**(e - 1)
    return G, dG


def E_all(x, w, H):
    """E_k for k = 0..m (E_0 = c = value of f on the circle when E_1..E_m = 0)."""
    x = np.asarray(x, complex)
    n = len(x); m = n - 1
    t = np.abs(x)**2
    G, _ = G_all(n, H, t)
    return np.array([(w * x**k * G[k]).sum() for k in range(m + 1)])


def f_circle(x, w, H, N=256, rho=1.0):
    """f on the circle |z| = rho, direct evaluation."""
    x = np.asarray(x, complex); m = len(x) - 1
    z = rho * np.exp(2j * np.pi * np.arange(N) / N)
    return (w[None, :] * (H + np.abs(z[:, None] - x[None, :])**2)**m).sum(axis=1)


# ---------------------------------------------------------------------------------------------------------
# coordinates u = (L_1..L_n, th_2..th_n), L = log r, th_1 = 0 (rotation gauge); 2n-1 real unknowns.
# equations: rho_k = E_k / S_k (k = 1..m), S_k = sum_j w_j r_j^k G_k(t_j); 2n-2 real equations.
# ---------------------------------------------------------------------------------------------------------
def u_to_x(u, n):
    L = u[:n]
    th = np.concatenate([[0.0], u[n:]])
    return np.exp(L + 1j * th)


def x_to_u(x):
    x = np.asarray(x, complex)
    x = x * np.exp(-1j * np.angle(x[0]))
    th = np.angle(x)
    return np.concatenate([np.log(np.abs(x)), th[1:]])


def F_and_J(u, w, H, n, want_J=True):
    """Scale-aware residual F (real, length 2m) and the matrix J = d(E_k)/S_k w.r.t. u (exact Jacobian of F at zeros of F).
    Also returns the 'full' matrix rows for k = 0 (dE_0, unscaled by S_0... scaled by S_0) as J0 (1 x (2n-1))."""
    m = n - 1
    L = u[:n]
    th = np.concatenate([[0.0], u[n:]])
    r = np.exp(L); t = r * r
    G, dG = G_all(n, H, t)
    F = np.zeros(2 * m)
    J = np.zeros((2 * m, 2 * n - 1))
    J0 = np.zeros(2 * n - 1)
    S0 = (w * G[0]).sum()
    J0[:n] = w * 2 * t * dG[0] / S0          # d c / d L_j  / c
    for k in range(1, m + 1):
        fk = r**k * G[k]
        S = (w * fk).sum()
        ph = np.exp(1j * k * th)
        Ek = (w * fk * ph).sum()
        F[2 * k - 2] = Ek.real / S
        F[2 * k - 1] = Ek.imag / S
        if want_J:
            dL = w * ph * r**k * (k * G[k] + 2 * t * dG[k]) / S      # dE_k/dL_j / S
            dth = 1j * k * w * fk * ph / S                           # dE_k/dth_j / S
            J[2 * k - 2, :n] = dL.real; J[2 * k - 1, :n] = dL.imag
            J[2 * k - 2, n:] = dth.real[1:]; J[2 * k - 1, n:] = dth.imag[1:]
    return F, J, J0


def null_vec(J):
    """unit null vector of a (N-1) x N matrix (smallest right singular vector) and the two smallest singular values ratio info."""
    U, s, Vt = np.linalg.svd(J)
    return Vt[-1], s


def newton_fixed_L1(u, w, H, n, tol=1e-13, itmax=60):
    """Solve F = 0 with L_1 held fixed (square system in the other 2n-2 unknowns)."""
    u = u.copy()
    for it in range(itmax):
        F, J, _ = F_and_J(u, w, H, n)
        if np.abs(F).max() < tol:
            return u, True
        try:
            d = np.linalg.solve(J[:, 1:], -F)
        except np.linalg.LinAlgError:
            return u, False
        # damping in log-radius / angle
        sc = max(1.0, np.abs(d).max() / 0.5)
        u[1:] += d / sc
    F, _, _ = F_and_J(u, w, H, n)
    return u, np.abs(F).max() < 1e-10


def corrector(u_pred, tvec, w, H, n, tol=1e-12, itmax=12):
    """Newton corrector for pseudo-arclength: F(u) = 0, tvec.(u - u_pred) = 0."""
    u = u_pred.copy()
    for it in range(itmax):
        F, J, _ = F_and_J(u, w, H, n)
        R = np.concatenate([F, [tvec @ (u - u_pred)]])
        if np.abs(R).max() < tol:
            return u, True, it
        M = np.vstack([J, tvec[None, :]])
        try:
            d = np.linalg.solve(M, -R)
        except np.linalg.LinAlgError:
            return u, False, it
        if np.abs(d).max() > 1.0:
            return u, False, it
        u = u + d
    F, _, _ = F_and_J(u, w, H, n)
    return u, np.abs(F).max() < 1e-10, itmax


def continue_curve(u0, w, H, n, Lmax=4.0, h0=0.02, hmax=0.05, hmin=1e-7, maxsteps=40000, direction=+1, stop=None):
    """Pseudo-arclength continuation of the solution curve through u0 (a zero of F) in u-space.
    Runs until max_j L_j > Lmax or min_j ... (curve leaves the box |L_j| <= Lmax in the direction of travel)
    Returns list of points (array) and tangents (array, oriented along the direction of travel)."""
    F, J, _ = F_and_J(u0, w, H, n)
    tv, s = null_vec(J)
    # orient: direction=+1 means L_1 increasing initially
    if tv[0] * direction < 0:
        tv = -tv
    us = [u0.copy()]; ts = [tv.copy()]; svals = [s[-2] / s[0]]
    u = u0.copy(); h = h0
    for step in range(maxsteps):
        ok = False
        while h >= hmin:
            up = u + h * tv
            un, ok, its = corrector(up, tv, w, H, n)
            if ok:
                Fn, Jn, _ = F_and_J(un, w, H, n)
                tn, sn = null_vec(Jn)
                if tn @ tv < 0:
                    tn = -tn
                if tn @ tv < 0.9:      # turning too fast: refine
                    ok = False
            if ok:
                break
            h *= 0.5
        if not ok:
            return np.array(us), np.array(ts), np.array(svals), 'stalled'
        u = un; tv = tn
        us.append(u.copy()); ts.append(tv.copy()); svals.append(sn[-2] / sn[0])
        if its <= 3:
            h = min(hmax, h * 1.5)
        Ls = u[:n]
        if stop is not None:
            if stop(u):
                return np.array(us), np.array(ts), np.array(svals), 'exit'
        elif Ls.max() > Lmax or Ls.min() < -Lmax - 2.0 or np.abs(Ls).max() > Lmax + 6:
            return np.array(us), np.array(ts), np.array(svals), 'exit'
    return np.array(us), np.array(ts), np.array(svals), 'maxsteps'


# ---------------------------------------------------------------------------------------------------------
# small end: weighted power-sum system  sum_j w_j a_j^k = 0 (k = 1..n-1), a_1 = 1; exactly (n-1)! simple solutions.
# ---------------------------------------------------------------------------------------------------------
def powersum_solutions(w, nsteps=400):
    """Track the (n-1)! labelled n-th-roots-of-unity solutions from w = 1 to the target weights (straight path)."""
    w = np.asarray(w, float)
    n = len(w)
    zeta = np.exp(2j * np.pi * np.arange(n) / n)
    sols = []
    ks = np.arange(1, n)

    def Fp(a_rest, ww):
        a = np.concatenate([[1.0 + 0j], a_rest])
        return np.array([(ww * a**k).sum() for k in ks])

    def Jp(a_rest, ww):
        return np.array([k * ww[1:] * a_rest**(k - 1) for k in ks])

    for perm in itertools.permutations(range(1, n)):
        a = zeta[list(perm)].astype(complex)
        good = True
        for i in range(1, nsteps + 1):
            tau = i / nsteps
            ww = (1 - tau) + tau * w
            for it in range(30):
                Fv = Fp(a, ww)
                if np.abs(Fv).max() < 1e-13:
                    break
                a = a - np.linalg.solve(Jp(a, ww), Fv)
            if np.abs(Fp(a, ww)).max() > 1e-9:
                good = False
                break
        if good:
            sols.append(np.concatenate([[1.0 + 0j], a]))
    return sols


def start_from_small(a, w, H, n, L1):
    """Newton-correct the small-scale ansatz x = e^{L1} a to a true solution with L_1 = L1."""
    u = x_to_u(np.exp(L1) * np.asarray(a))
    u, ok = newton_fixed_L1(u, w, H, n)
    return u, ok


def quantities(u, w, H, n):
    """Candidate monotone quantities at a configuration."""
    x = u_to_x(u, n); m = n - 1
    r = np.abs(x); t = r * r
    G, dG = G_all(n, H, t)
    q = {}
    q['c'] = (w * G[0]).sum()                                # value of f on the circle
    q['sum_f0'] = G[0].sum()                                 # unweighted sum of f_0(r_j)
    q['f(0)'] = (w * (H + t)**m).sum()
    q['sum_w_t'] = (w * t).sum()
    q['sum_t'] = t.sum()
    q['max_r'] = r.max()
    q['min_r'] = r.min()
    q['prod_r'] = np.exp(np.log(r).sum())
    q['lap_f(0)'] = (w * (m * (H + t)**(m - 1) + m * (m - 1) * t * (H + t)**(max(m - 2, 0)))).sum() * 4
    q['|hol_hess|'] = abs((w * np.conj(x)**2 * (H + t)**(max(m - 2, 0))).sum()) * m * (m - 1)
    q['|com|'] = abs((w * x).sum())
    return q
