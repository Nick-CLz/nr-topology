#!/usr/bin/env python3
"""R10-new-claims, part 6: least-squares searches for non-integer exponents
        p in {n-1+0.01, n-0.5, n+0.3}      (and the control p = n-2),
shifts H in {0, 0.5, 4} and, with admissible radii only (| |x_j| - 1 | >= sqrt(-H)), H in {-0.3, -0.9}.

usage:  python3 R10-new-claims_6_search_real_p.py n mode [B]        n = 3, 4, 5, 6;  mode = zeros | min

The function F(theta) = sum_j (H + |e^{i theta} - x_j|^2)^p is sampled at M equidistant points and its Fourier
coefficients c_k (of e^{-ik theta}) are computed by FFT, together with their exact derivatives with respect to x
(FFT of the derivative of F).  Normalised residual:  eps_k = c_k / (||x||^k D^(p-k)),  D = 1 + H + ||x||^2.

mode zeros (Theorem thm:fourier): unknowns x in C^n, equations eps_1 = ... = eps_{n-1} = 0.
        The theorem says that all zeros are regular n-gons.  Control: p = n-2, where other zeros exist.
mode min   (second statement of Theorem thm:main): minimise |(eps_1, ..., eps_{2n})|; the paper says that the
        function is never constant, so the minimum must be positive; it is compared with the smallest value
        that occurs at regular n-gons (where only eps_n and eps_{2n} are different from zero).
NUMERICAL, double precision; the best points are re-evaluated with mpmath (30 digits) through (eq:hkseries).
"""
import importlib.util
import os
import sys
import time

import numpy as np
import mpmath as mp

here = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("r10lib", os.path.join(here, "R10-new-claims_lib.py"))
lib = importlib.util.module_from_spec(spec)
spec.loader.exec_module(lib)

n = int(sys.argv[1]) if len(sys.argv) > 1 else 3
mode = sys.argv[2] if len(sys.argv) > 2 else "zeros"
B = int(sys.argv[3]) if len(sys.argv) > 3 else {3: 600, 4: 600, 5: 450, 6: 350}.get(n, 300)
m = n - 1
rng = np.random.default_rng(4000 + n + (100 if mode == "min" else 0))
t0 = time.time()
ok_all = True
print(f"n = {n}, mode = {mode}, B = {B}")


def make_res_jac(p, H, K, M):
    th = 2 * np.pi * np.arange(M) / M
    cs, sn = np.cos(th), np.sin(th)
    ks = np.arange(1, K + 1)

    def res_jac(X):
        Bn = X.shape[0]
        u, v = X[:, :n], X[:, n:]
        du = cs[None, None, :] - u[:, :, None]                       # (B, n, M)
        dv = sn[None, None, :] - v[:, :, None]
        base = np.maximum(H + du * du + dv * dv, 0.0)
        bp1 = base ** (p - 1.0)
        F = np.sum(bp1 * base, axis=1)                               # (B, M)
        # coefficient of e^{-ik theta}: (1/M) sum_t F(theta_t) e^{+ik theta_t} = conj(fft(F))[k]/M  (F real)
        c = np.conj(np.fft.rfft(F, axis=1))[:, 1:K + 1] / M          # (B, K)
        dFu = -2.0 * p * bp1 * du                                    # (B, n, M)
        dFv = -2.0 * p * bp1 * dv
        dcu = np.conj(np.fft.rfft(dFu, axis=2))[:, :, 1:K + 1] / M   # (B, n, K)
        dcv = np.conj(np.fft.rfft(dFv, axis=2))[:, :, 1:K + 1] / M
        R2 = np.sum(X ** 2, axis=1)
        D = 1.0 + H + R2
        logN = 0.5 * ks[None, :] * np.log(R2)[:, None] + (p - ks)[None, :] * np.log(D)[:, None]
        dlogN = 0.5 * ks[None, :] / R2[:, None] + (p - ks)[None, :] / D[:, None]
        N = np.exp(logN)
        e = c / N                                                    # (B, K)
        deu = np.transpose(dcu, (0, 2, 1)) / N[:, :, None] - e[:, :, None] * dlogN[:, :, None] * (2 * u)[:, None, :]
        dev = np.transpose(dcv, (0, 2, 1)) / N[:, :, None] - e[:, :, None] * dlogN[:, :, None] * (2 * v)[:, None, :]
        de = np.concatenate([deu, dev], axis=2)                      # (B, K, 2n)
        r = np.concatenate([e.real, e.imag], axis=1)
        J = np.concatenate([de.real, de.imag], axis=1)
        return r, J
    return res_jac


def make_proj(H):
    """keeps ||x|| in a window and, for H < 0, the radii in the admissible set."""
    s0 = np.sqrt(1.0 + H)
    lo, hi = s0 * 1e-3, s0 * 1e3
    hh = np.sqrt(-H) if H < 0 else 0.0

    def proj(Z):
        Z = Z.copy()
        if H < 0:
            x = Z[:, :n] + 1j * Z[:, n:]
            r = np.abs(x)
            bad = np.abs(r - 1.0) < hh
            rnew = np.where(r >= 1.0, 1.0 + hh, 1.0 - hh)
            fac = np.where(bad, rnew / np.maximum(r, 1e-300), 1.0)
            x = x * fac
            Z = np.concatenate([x.real, x.imag], axis=1)
        nrm = np.sqrt(np.sum(Z ** 2, axis=1))
        Z = Z * (np.clip(nrm, lo, hi) / nrm)[:, None]
        return Z
    return proj


# ---------------------------------------------------------------- mpmath reference
mp.mp.dps = 30


def eps_exact(xrow, p, H, K):
    """eps_k, k = 1..K, through f_k(r) = r^p h_k(Y(r)) and (eq:hkseries) (y = 0: Gamma formula)."""
    x = [mp.mpc(xrow[j], xrow[n + j]) for j in range(n)]
    R2 = sum(abs(z) ** 2 for z in x)
    D = 1 + mp.mpf(H) + R2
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
        out.append((-1) ** k * Ek / (mp.sqrt(R2) ** k * D ** (p - k)))
    return out


def selftest():
    global ok_all
    worst_f, worst_j = 0.0, 0.0
    for (p, H, M) in [(m + 0.01, 0.5, 256), (n - 0.5, 4.0, 256), (n + 0.3, 0.0, 1024), (n - 0.5, -0.3, 1024)]:
        K = 2 * n
        rj = make_res_jac(p, H, K, M)
        X = make_proj(H)(lib.random_starts(rng, 6, n, H))
        r, J = rj(X)
        for i in range(3):
            ex = eps_exact(X[i], mp.mpf(p), H, K)
            for k in range(K):
                worst_f = max(worst_f, abs(complex(ex[k]) - (r[i, k] + 1j * r[i, K + k])))
        Jfd = lib.fd_jac(lambda Z: rj(Z)[0], X, h=1e-6)
        worst_j = max(worst_j, np.max(np.abs(J - Jfd)) / np.max(np.abs(J)))
    ok1, ok2 = worst_f < 1e-8, worst_j < 1e-5
    print(f"[{'PASS' if ok1 else 'FAIL'}] self-test: FFT coefficients against (eq:hkseries) with mpmath: max abs. difference {worst_f:.2e}")
    print(f"[{'PASS' if ok2 else 'FAIL'}] self-test: FFT Jacobian against central differences: {worst_j:.2e}")
    ok_all = ok_all and ok1 and ok2


def starts(H, Bn):
    return make_proj(H)(lib.random_starts(rng, Bn, n, H))


def run_zeros(p, H, control=False):
    global ok_all
    K = m
    M = 256 if H >= 0.5 else 512
    rj = make_res_jac(p, H, K, M)
    X, r = lib.lm_batch(rj, starts(H, B), iters=150, proj=make_proj(H))
    res = np.linalg.norm(r, axis=1)
    delta = lib.dist_regular(X, n)
    zero = res < 1e-8
    reg = zero & (delta < 1e-5)
    non = zero & (delta >= 1e-5)
    oth = ~zero
    line = (f"   p = {p:5.2f}, H = {H:5.2f}: zeros: regular {int(reg.sum()):4d}, NON-regular {int(non.sum()):4d}; "
            f"other end points {int(oth.sum()):4d}")
    if oth.any():
        j = np.where(oth)[0][np.argmin(res[oth])]
        line += f" (smallest residual {res[j]:.3e} at delta = {delta[j]:.3f}, ||x|| = {np.linalg.norm(X[j]):.2e})"
    print(line)
    if non.any():
        j = np.where(non)[0][np.argmax(delta[non])]
        ex = eps_exact(X[j], mp.mpf(p), H, K)
        exn = float(mp.sqrt(sum(abs(e) ** 2 for e in ex)))
        x = X[j, :n] + 1j * X[j, n:]
        print(f"      non-regular zero: delta = {delta[j]:.4f}, residual (FFT) {res[j]:.2e}, (mpmath) {exn:.2e}; (|x_j|, arg/pi): "
              + ", ".join(f"({abs(z):.4f}, {np.angle(z) / np.pi:+.4f})" for z in x))
        if not control:
            ok_all = False
            print("      *** COUNTEREXAMPLE CANDIDATE to Theorem thm:fourier ***")
    if control and not non.any():
        ok_all = False
        print("      (control failed: no non-regular zero found)")


def regular_value(p, H, K):
    """min over the radius of |(eps_n, eps_2n)| at regular n-gons (mpmath), and the two limits r -> 0, infinity."""
    w = np.exp(2j * np.pi * np.arange(n) / n)
    best = (mp.inf, None)
    for rad in [mp.mpf(10) ** (mp.mpf(i) / 8) for i in range(-24, 25)]:
        z = np.concatenate([(float(rad) * w).real, (float(rad) * w).imag])
        ex = eps_exact(z, mp.mpf(p), H, K)
        val = mp.sqrt(sum(abs(e) ** 2 for e in ex))
        if val < best[0]:
            best = (val, rad)
    return float(best[0]), float(best[1])


def run_min(p, H):
    global ok_all
    K = 2 * n
    M = 256 if H >= 0.5 else 1024
    rj = make_res_jac(p, H, K, M)
    Bn = max(B // 2, 100)
    X, r = lib.lm_batch(rj, starts(H, Bn), iters=150, proj=make_proj(H))
    res = np.linalg.norm(r, axis=1)
    delta = lib.dist_regular(X, n)
    j = np.argmin(res)
    ex = eps_exact(X[j], mp.mpf(p), H, K)
    exn = float(mp.sqrt(sum(abs(e) ** 2 for e in ex)))
    regv, regr = regular_value(p, H, K)
    s0 = np.sqrt(1 + H)
    print(f"   p = {p:5.2f}, H = {H:5.2f}: smallest |eps_1..eps_2n| found = {res[j]:.6e} (mpmath: {exn:.6e}) at delta = {delta[j]:.2e}, "
          f"||x||/s0 = {np.linalg.norm(X[j]) / s0:.2e}; runs within 1% of it: {int(np.sum(res < 1.01 * res[j]))}/{Bn}; "
          f"smallest value at regular n-gons, radius 10^-3..10^3: {regv:.6e} (r = {regr:.3g})")
    if not (exn > 1e-9):
        ok_all = False
        print("      *** residual zero: a constant sum for p > n-1 ? ***")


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
    print("--- second statement of Theorem thm:main: no x != 0 makes the sum constant if p > n-1")
    for p in ps:
        for H in [0.0, 0.5, 4.0]:
            run_min(p, H)
print(f"elapsed {time.time() - t0:.1f} s")
print("ALL PASS" if ok_all else "SOME CHECK FAILED / CANDIDATE FOUND")
sys.exit(0 if ok_all else 1)
