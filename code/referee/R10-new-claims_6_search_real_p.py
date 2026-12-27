#!/usr/bin/env python3
"""R10-new-claims, part 6: least-squares searches for the non-integer exponents
        p in {n-1+0.01, n-0.5, n+0.3}      (and the control p = n-2),
shifts H in {0, 0.5, 4} and, with admissible radii only (| |x_j| - 1 | >= sqrt(-H)), H in {-0.3, -0.9}.

usage:  python3 R10-new-claims_6_search_real_p.py n mode [B]        n = 3, 4, 5, 6;  mode = zeros | min

Normalised residual  eps_k = E_k / (||x||^k D^(p-k)),  D = 1 + H + ||x||^2,  computed from the closed form of f_k in
R10-new-claims_lib2.py (no FFT, analytic Jacobian).  (-1)^k E_k is the coefficient of e^{-ik theta} of
F(theta) = sum_j (H + |e^{i theta} - x_j|^2)^p.
For H < 0 the radii are parametrised by  |x_j| = sqrt(1+H) exp(+-(u0 + w_j^2)),  cosh u0 = 1/sqrt(1+H), which runs through
exactly the admissible radii; the signs are chosen at random and stay fixed during a run.

mode zeros (Theorem thm:fourier): equations eps_1 = ... = eps_{n-1} = 0; all zeros must be regular n-gons.
        Control: p = n-2, where other zeros exist and must be found.
mode min   (second statement of Theorem thm:main): minimise |(eps_1, ..., eps_n)|.  The paper says that F is never
        constant; so the minimum must be positive.  Two values are reported for every (p, H): the smallest one
        without restriction, and the smallest one at distance delta >= 0.1 from the regular n-gons in the unit sphere
        (penalty method).  At regular n-gons the residual is |eps_n|, with infimum n^(1-n/2) |binom(p,n)| for ||x|| -> 0
        (if p < n) or its value for ||x|| -> infinity (if p > n).
NUMERICAL, double precision; the best points are re-evaluated with mpmath (30 digits) through (eq:hkseries).
"""
import importlib.util
import os
import sys
import time

import numpy as np
import mpmath as mp

here = os.path.dirname(os.path.abspath(__file__))


def load(name, fn):
    spec = importlib.util.spec_from_file_location(name, os.path.join(here, fn))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


lib = load("r10lib", "R10-new-claims_lib.py")
lib2 = load("r10lib2", "R10-new-claims_lib2.py")

n = int(sys.argv[1]) if len(sys.argv) > 1 else 3
mode = sys.argv[2] if len(sys.argv) > 2 else "zeros"
B = int(sys.argv[3]) if len(sys.argv) > 3 else ({3: 600, 4: 500, 5: 300, 6: 200} if mode == "zeros"
                                                 else {3: 300, 4: 250, 5: 160, 6: 100}).get(n, 100)
m = n - 1
T = lib.regular_templates(n)
rng = np.random.default_rng(4000 + n + (100 if mode == "min" else 0))
t0 = time.time()
ok_all = True
print(f"n = {n}, mode = {mode}, B = {B} starts per (p, H)")

# ---------------------------------------------------------------- mpmath reference: (eq:hkseries)
mp.mp.dps = 30


def eps_exact(xrow, p, H, K):
    x = [mp.mpc(xrow[j], xrow[n + j]) for j in range(n)]
    H = mp.mpf(H)
    p = mp.mpf(p)
    R2 = sum(abs(z) ** 2 for z in x)
    D = 1 + H + R2
    out = []
    for k in range(1, K + 1):
        Ek = mp.mpc(0)
        for z in x:
            r = abs(z)
            if r == 0:
                continue
            ch = (H + 1 + r * r) / (2 * r)
            if ch <= 1:
                hk = mp.gamma(2 * p + 1) * mp.rgamma(p + k + 1) * mp.rgamma(p - k + 1)
            else:
                y = mp.acosh(ch)
                hk = mp.binomial(p, k) * mp.e ** ((p - k) * y) * mp.hyp2f1(-p, k - p, k + 1, mp.e ** (-2 * y))
            Ek += r ** p * hk * (z / r) ** k
        out.append(Ek / (mp.sqrt(R2) ** k * D ** (p - k)))
    return out


def norm_exact(xrow, p, H, K):
    return float(mp.sqrt(sum(abs(e) ** 2 for e in eps_exact(xrow, p, H, K))))


# ---------------------------------------------------------------- parametrisations
class Plain:
    """H >= 0: the unknowns are Re x, Im x."""

    def __init__(self, H, Bn):
        self.H = H
        self.s0 = np.sqrt(1.0 + H)

    def start(self, Bn):
        return lib.random_starts(rng, Bn, n, self.H)

    def to_x(self, Q, idx):
        return Q, None

    def proj(self, Q, idx):
        nrm = np.sqrt(np.sum(Q ** 2, axis=1))
        return Q * (np.clip(nrm, 1e-4 * self.s0, 1e4 * self.s0) / nrm)[:, None]


class Admissible:
    """-1 < H < 0: unknowns (w_j, theta_j), |x_j| = sqrt(1+H) exp(sg_j (u0 + w_j^2))."""

    def __init__(self, H, Bn):
        self.H = H
        self.s0 = np.sqrt(1.0 + H)
        self.u0 = np.arccosh(1.0 / self.s0)
        kind = rng.integers(0, 3, size=Bn)
        sg = rng.choice([-1.0, 1.0], size=(Bn, n))
        sg[kind == 0] = 1.0
        sg[kind == 1] = -1.0
        self.sg = sg

    def start(self, Bn):
        w = np.sqrt(rng.exponential(scale=1.0, size=(Bn, n)) * 10 ** rng.uniform(-2, 0.7, size=(Bn, 1)))
        th = 2 * np.pi * rng.uniform(size=(Bn, n))
        near = rng.uniform(size=Bn) < 0.3
        th[near] = 2 * np.pi * np.arange(n) / n + 0.3 * rng.normal(size=(int(near.sum()), n))
        return np.concatenate([w, th], axis=1)

    def to_x(self, Q, idx):
        w, th = Q[:, :n], Q[:, n:]
        r = self.s0 * np.exp(self.sg[idx] * (self.u0 + w ** 2))
        x = r * np.exp(1j * th)
        dr = 2.0 * w * self.sg[idx] * r
        return np.concatenate([x.real, x.imag], axis=1), (dr * np.cos(th), dr * np.sin(th), -x.imag, x.real)

    def proj(self, Q, idx):
        Q = Q.copy()
        Q[:, :n] = np.clip(Q[:, :n], -3.0, 3.0)
        return Q


def chain(J, ch):
    if ch is None:
        return J
    cw, sw, ct, st = ch
    Ju, Jv = J[:, :, :n], J[:, :, n:]
    return np.concatenate([Ju * cw[:, None, :] + Jv * sw[:, None, :], Ju * ct[:, None, :] + Jv * st[:, None, :]], axis=2)


def make_fun(par, p, H, K, delta0=None, weight=10.0):
    def fj(Q, idx):
        X, ch = par.to_x(Q, idx)
        r, J = lib2.eps_real(X, n, p, H, K)
        if delta0 is not None:
            d, gd = lib2.dist_and_grad(X, n, T)
            pen = weight * np.maximum(0.0, 1.0 - d / delta0)
            gp = np.where((d < delta0)[:, None], -weight / delta0 * gd, 0.0)
            r = np.concatenate([r, pen[:, None]], axis=1)
            J = np.concatenate([J, gp[:, None, :]], axis=1)
        return r, chain(J, ch)
    return fj


def parametrisation(H, Bn):
    return Plain(H, Bn) if H >= 0 else Admissible(H, Bn)


# ---------------------------------------------------------------- self-tests
def selftest():
    global ok_all
    worst_f, worst_j = 0.0, 0.0
    for (p, H) in [(m + 0.01, 0.5), (n - 0.5, 4.0), (n + 0.3, 0.0), (n - 0.5, -0.3), (n + 0.3, -0.9)]:
        K = n
        par = parametrisation(H, 6)
        Q = par.start(6)
        X, _ = par.to_x(Q, np.arange(6))
        r = lib2.eps_real(X, n, p, H, K, want_jac=False)
        for i in range(6):
            ex = eps_exact(X[i], p, H, K)
            for k in range(K):
                worst_f = max(worst_f, abs(complex(ex[k]) - (r[i, k] + 1j * r[i, K + k])))
        for d0 in (None, 2.0):
            fj = make_fun(par, p, H, K, delta0=d0)
            r, J = fj(Q, np.arange(6))
            Jfd = np.empty_like(J)
            for i in range(2 * n):
                h = 1e-6 * (1e-3 + np.abs(Q[:, i]))
                Qp, Qm = Q.copy(), Q.copy()
                Qp[:, i] += h
                Qm[:, i] -= h
                Jfd[:, :, i] = (fj(Qp, np.arange(6))[0] - fj(Qm, np.arange(6))[0]) / (2 * h)[:, None]
            sc = np.max(np.abs(J), axis=(1, 2))
            err = np.max(np.abs(J - Jfd), axis=(1, 2)) / sc
            if d0 is not None:
                # the distance is not differentiable where two labelled regular n-gons are equally near: skip such rows
                a = X[:, :n] + 1j * X[:, n:]
                ip = np.sort(np.abs(a @ np.conj(T).T), axis=1) / np.linalg.norm(X, axis=1)[:, None]
                err = err[ip[:, -1] - ip[:, -2] > 1e-3]
            if err.size:
                worst_j = max(worst_j, np.max(err))
    # one direct quadrature of the function itself (independent of all series)
    X = lib.random_starts(rng, 3, n, 0.5)
    p, H = mp.mpf(n) - mp.mpf('0.5'), mp.mpf('0.5')
    worst_q = 0.0
    r = lib2.eps_real(X, n, float(p), float(H), n, want_jac=False)
    for i in range(3):
        x = [mp.mpc(X[i, j], X[i, n + j]) for j in range(n)]
        R2 = sum(abs(z) ** 2 for z in x)
        D = 1 + H + R2
        for k in (1, n):
            f = lambda th: sum((H + abs(mp.expj(th) - z) ** 2) ** p for z in x) * mp.expj(k * th)
            c = mp.quad(f, mp.linspace(0, 2 * mp.pi, 25)) / (2 * mp.pi)
            worst_q = max(worst_q, abs(complex((-1) ** k * c / (mp.sqrt(R2) ** k * D ** (p - k))) - (r[i, k - 1] + 1j * r[i, n + k - 1])))
    ok1, ok2, ok3 = worst_f < 1e-11, worst_j < 1e-5, worst_q < 1e-9
    print(f"[{'PASS' if ok1 else 'FAIL'}] self-test: closed form of eps_k against (eq:hkseries) with mpmath: max abs. difference {worst_f:.2e}")
    print(f"[{'PASS' if ok3 else 'FAIL'}] self-test: eps_1, eps_n against quadrature of the function itself: {worst_q:.2e}")
    print(f"[{'PASS' if ok2 else 'FAIL'}] self-test: analytic Jacobians against central differences: {worst_j:.2e}")
    ok_all = ok_all and ok1 and ok2 and ok3


# ---------------------------------------------------------------- mode zeros
def run_zeros(p, H, control=False):
    global ok_all
    par = parametrisation(H, B)
    Q, r = lib2.lm_active(make_fun(par, p, H, m), par.start(B), iters=250, proj=par.proj)
    X, _ = par.to_x(Q, np.arange(B))
    res = np.linalg.norm(r, axis=1)
    # runs that are not finished: for H < 0 the parametrisation by w_j is singular at the end points |x_j| = 1 -+ sqrt(-H) of the
    # admissible set, where convergence is slow; such points are polished in the coordinates Re x, Im x
    unf = np.where((res >= 1e-9) & (res < 1e-3))[0]
    if unf.size and not control:
        Xp, rp = lib2.lm_active(lambda Z, idx: lib2.eps_real(Z, n, p, H, m), X[unf], iters=300)
        gap = (np.max(np.sqrt(max(-H, 0.0)) - np.abs(np.hypot(Xp[:, :n], Xp[:, n:]) - 1.0)) if H < 0 else 0.0)
        print(f"      ({unf.size} unfinished runs polished: residuals {res[unf].min():.1e} .. {res[unf].max():.1e} -> "
              f"{np.linalg.norm(rp, axis=1).max():.1e}; largest violation of admissibility {max(gap, 0.0):.1e})")
        X[unf] = Xp
        res[unf] = np.linalg.norm(rp, axis=1)
    delta = lib.dist_regular(X, n)
    zero = res < 1e-9
    reg = zero & (delta < 1e-6)
    non = zero & (delta >= 1e-6)
    oth = ~zero
    line = (f"   p = {p:5.2f}, H = {H:5.2f}: zeros: regular {int(reg.sum()):4d}, NON-regular {int(non.sum()):4d}; "
            f"other end points {int(oth.sum()):4d}")
    if oth.any():
        j = np.where(oth)[0][np.argmin(res[oth])]
        line += f" (smallest residual {res[j]:.4e} at delta = {delta[j]:.3f}, ||x|| = {np.linalg.norm(X[j]):.2e})"
    print(line)
    if non.any():
        j = np.where(non)[0][np.argmax(delta[non])]
        exn = norm_exact(X[j], p, H, m)
        x = X[j, :n] + 1j * X[j, n:]
        print(f"      non-regular zero: delta = {delta[j]:.4f}, residual {res[j]:.2e}, (mpmath) {exn:.2e}; (|x_j|, arg/pi): "
              + ", ".join(f"({abs(z):.4f}, {np.angle(z) / np.pi:+.4f})" for z in x))
        if not control:
            ok_all = False
            print("      *** COUNTEREXAMPLE CANDIDATE to Theorem thm:fourier ***")
    if control and not non.any():
        ok_all = False
        print("      (control failed: no non-regular zero found)")


# ---------------------------------------------------------------- mode min
def regular_value(p, H):
    """min over the radius of |eps_n| at regular n-gons; H < 0: admissible radii only"""
    w = np.exp(2j * np.pi * np.arange(n) / n)
    rad = np.sqrt(1 + H) * 10 ** np.linspace(-4, 4, 801)
    if H < 0:
        rad = rad[np.abs(rad - 1) >= np.sqrt(-H)]
        rad = np.concatenate([rad, [1 - np.sqrt(-H), 1 + np.sqrt(-H)]])
    Z = np.concatenate([np.real(rad[:, None] * w[None, :]), np.imag(rad[:, None] * w[None, :])], axis=1)
    r = np.linalg.norm(lib2.eps_real(Z, n, p, H, n, want_jac=False), axis=1)
    j = np.argmin(r)
    return r[j], rad[j]


def run_min(p, H):
    global ok_all
    out = []
    for d0 in (None, 0.1):
        par = parametrisation(H, B)
        Q, r = lib2.lm_active(make_fun(par, p, H, n, delta0=d0), par.start(B), iters=250, proj=par.proj)
        X, _ = par.to_x(Q, np.arange(B))
        res = np.linalg.norm(r[:, :2 * n], axis=1)
        delta = lib.dist_regular(X, n)
        sel = np.arange(B) if d0 is None else np.where(delta >= 0.98 * d0)[0]
        j = sel[np.argmin(res[sel])]
        exn = norm_exact(X[j], p, H, n)
        out.append((res[j], exn, delta[j], np.linalg.norm(X[j]) / np.sqrt(1 + H), len(sel)))
        if not (exn > 1e-9 and abs(exn - res[j]) < 1e-9):
            ok_all = False
            print("      *** residual zero, or double precision and mpmath disagree ***", res[j], exn)
    regv, regr = regular_value(p, H)
    a, b = out
    print(f"   p = {p:5.2f}, H = {H:5.2f}: unrestricted {a[0]:.6e} (delta {a[2]:.1e}, ||x||/s0 {a[3]:.1e}) | "
          f"delta >= 0.1: {b[0]:.6e} (delta {b[2]:.3f}, ||x||/s0 {b[3]:.1e}, {b[4]} runs) | "
          f"regular n-gons: {regv:.6e} (radius {regr:.2g}); limit for radius -> 0: {n ** (1 - n / 2) * abs(float(mp.binomial(p, n))):.6e}")


selftest()
ps = [m + 0.01, n - 0.5, n + 0.3]
if mode == "zeros":
    print("--- Theorem thm:fourier: zeros of (eps_1..eps_{n-1}); every zero must be a regular n-gon")
    for p in ps:
        for H in [0.0, 0.5, 4.0, -0.3, -0.9]:
            run_zeros(p, H)
    if n >= 3:
        print("--- control: integer p = n-2 < n-1 (other zeros exist; the search must find them)")
        for H in [0.0, 0.5]:
            run_zeros(float(n - 2), H, control=True)
else:
    print("--- second statement of Theorem thm:main: smallest |(eps_1..eps_n)|; no x != 0 makes the sum constant if p > n-1")
    print("    (for H < 0 with admissible radii the paper makes no such statement; the same argument applies)")
    for p in ps:
        for H in [0.0, 0.5, 4.0, -0.3, -0.9]:
            run_min(p, H)
print(f"elapsed {time.time() - t0:.1f} s")
print("ALL PASS" if ok_all else "SOME CHECK FAILED / CANDIDATE FOUND")
sys.exit(0 if ok_all else 1)
