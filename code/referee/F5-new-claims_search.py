#!/usr/bin/env python3
"""
F5-new-claims_search.py  --  referee F5-new-claims

Numerical search for counterexamples to the main theorem and to its extensions
(real exponents, vanishing of the Fourier coefficients of orders 1..n-1 only, negative shifts).

Unknowns: x_j = r_j e^{i theta_j}, r_j > 0 (j = 1..n).
Residual: eps_k = E_k / N_k (k = 1..K),

    E_k = sum_j f_k(r_j) e^{i k theta_j},      N_k = sum_j f_k(r_j) > 0,
    f_k(r) = (-1)^k/(2 pi) * int_0^{2 pi} (H+1+r^2-2 r cos psi)^p cos(k psi) dpsi,

so that (-1)^k E_k is the Fourier coefficient of order -k of  sum_j (H+|e^{i t}-x_j|^2)^p, and
|eps_k| <= 1 is a scale-free measure of its size (eps_k is a convex combination of the e^{ik theta_j}).
Points that tend to 0 or to infinity relative to the others drop out of eps or dominate it; so the
normalisation does not create spurious small residuals.

f_k and f_k' are evaluated without cancellation:
   integer p:      f_k(r) = sum_l gamma_{k,l} r^(2l+k) (H+1+r^2)^(p-2l-k)   (positive terms if H >= -1);
   non-integer p:  f_k(r) = binom(p,k) r^p q^(k-p) 2F1(-p,k-p;k+1;q^2),  q+1/q = (H+1+r^2)/r,  if q^2 < 0.9,
                   and the trapezoidal rule with 1024 nodes otherwise (error O(1024^(-2p-1)) at worst, p >= 2).
The two evaluations are compared with each other in a self-test.

Method: Levenberg-Marquardt with minimum norm steps and analytic Jacobian from many random starts
(one numpy batch).  An end point is called REGULAR if its relative distance to the nearest labelled
regular n-gon is < 1e-6.  Reported: the number of regular end points and the smallest ||eps|| among the
end points that are NOT regular.  A non-regular end point with ||eps|| ~ 1e-13 would be a counterexample.

Positive controls (the search must find non-regular zeros where they exist):
   H = -2 (< -1), p = n-1 (there N_k is replaced by sum_j r_j^k (1+|H|+r_j^2)^(p-k));  integer p = n-2 < n-1.

Usage: python3 F5-new-claims_search.py [int|real|above|control|selftest] [n ...]
   int     : p = n-1, H in {-1, -0.9, -0.3, 0, 0.5, 4}, all configurations
   real    : non-integer p >= n-1; H in {0, 0.5, 4} all configurations, H in {-0.9, -0.3} admissible ones
   above   : p > n-1 (integer and not), orders 1..n (or 1..p): no zeros at all are expected
   control : positive controls
Every call with one or two values of n takes less than a minute.
"""
import os
import sys
import time
from itertools import permutations
from math import factorial

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
import numpy as np
from scipy.special import hyp2f1, binom

QNODES = 1024


class System:
    def __init__(self, n, H, p, K, admissible=None, smooth_norm=False):
        self.n, self.H, self.p, self.K = n, float(H), float(p), K
        self.ks = np.arange(1, K + 1)
        self.integer_p = abs(p - round(p)) < 1e-14
        self.adm = admissible                 # None or (S, n) array of +-1 (outer / inner admissible branch)
        self.h = np.sqrt(-H) if H < 0 else 0.0
        self.smooth_norm = smooth_norm
        if self.integer_p:
            P = int(round(p))
            self.P = P
            f = [factorial(i) for i in range(P + 1)]
            self.gam = {k: [(l, f[P] // (f[l] * f[l + k] * f[P - 2 * l - k])) for l in range((P - k) // 2 + 1)]
                        for k in range(1, K + 1)}
        else:
            psi = 2 * np.pi * np.arange(QNODES) / QNODES
            self.cospsi = np.cos(psi)
            self.ctab = np.cos(np.outer(psi, self.ks)) * ((-1.0) ** self.ks) / QNODES

    # ---- parametrisation of the radii ----
    def radii(self, t):
        if self.adm is None:
            r = np.exp(t)
            return r, r
        h = self.h
        out = self.adm > 0
        r_out = (1 + h) * (1 + t * t)
        d_out = (1 + h) * 2 * t
        r_in = (1 - h) / (1 + t * t)
        d_in = -(1 - h) * 2 * t / (1 + t * t) ** 2
        return np.where(out, r_out, r_in), np.where(out, d_out, d_in)

    # ---- radial functions ----
    def fk_int(self, r):
        P, H = self.P, self.H
        A = H + 1 + r * r
        f = np.zeros(r.shape + (self.K,))
        df = np.zeros(r.shape + (self.K,))
        for k in range(1, self.K + 1):
            for l, g in self.gam[k]:
                a = 2 * l + k
                e = P - 2 * l - k
                ra1 = r ** (a - 1)
                if e == 0:
                    f[..., k - 1] += g * ra1 * r
                    df[..., k - 1] += g * a * ra1
                else:
                    Ae1 = A ** (e - 1)
                    f[..., k - 1] += g * ra1 * r * Ae1 * A
                    df[..., k - 1] += g * (a * ra1 * Ae1 * A + ra1 * r * e * Ae1 * 2 * r)
        return f, df

    def fk_series(self, r):
        p, H = self.p, self.H
        C = (H + 1 + r * r) / r
        q = 2.0 / (C + np.sqrt(np.maximum(C * C - 4.0, 0.0)))
        z = q * q
        dC = 1 - (H + 1) / (r * r)
        f = np.zeros(r.shape + (self.K,))
        df = np.zeros(r.shape + (self.K,))
        with np.errstate(divide="ignore", invalid="ignore"):      # z = 1 is handled by fk_quad afterwards
            dq = dC * z / (z - 1.0)
            for k in range(1, self.K + 1):
                a, b, c = -p, k - p, k + 1.0
                F = hyp2f1(a, b, c, z)
                dF = a * b / c * hyp2f1(a + 1, b + 1, c + 1, z)
                co = binom(p, k)
                qk = q ** (k - p)
                f[..., k - 1] = co * r ** p * qk * F
                df[..., k - 1] = co * (p * r ** (p - 1) * qk * F
                                       + r ** p * ((k - p) * qk / q * F + qk * dF * 2 * q) * dq)
        return f, df, z

    def fk_quad(self, r):
        p, H = self.p, self.H
        base = (H + 1 + r * r)[..., None] - 2 * r[..., None] * self.cospsi
        base = np.maximum(base, 0.0)
        bp1 = np.power(base, p - 1)
        f = (bp1 * base) @ self.ctab
        df = p * ((bp1 * (2 * r[..., None] - 2 * self.cospsi)) @ self.ctab)
        return f, df

    def fk(self, r):
        if self.integer_p:
            return self.fk_int(r)
        f, df, z = self.fk_series(r)
        near = z >= 0.9
        if near.any():
            fq, dfq = self.fk_quad(r[near])
            f[near] = fq
            df[near] = dfq
        return f, df

    def residual_jac(self, u):
        n, K, p, H = self.n, self.K, self.p, self.H
        t, th = u[:, :n], u[:, n:]
        r, drdt = self.radii(t)
        f, df = self.fk(r)                                    # (S, n, K)
        ph = np.exp(1j * th[..., None] * self.ks)             # (S, n, K)
        if self.smooth_norm:
            c = 1 + abs(H) + r * r
            Nk_j = r[..., None] ** self.ks * c[..., None] ** (p - self.ks)
            dN_j = (self.ks * r[..., None] ** (self.ks - 1) * c[..., None] ** (p - self.ks)
                    + r[..., None] ** self.ks * (p - self.ks) * c[..., None] ** (p - self.ks - 1) * 2 * r[..., None])
        else:
            Nk_j, dN_j = f, df
        N = Nk_j.sum(axis=1)                                  # (S, K)
        E = (f * ph).sum(axis=1)
        eps = E / N
        res = np.concatenate([eps.real, eps.imag], axis=1)
        de_dr = (df * ph - eps[:, None, :] * dN_j) / N[:, None, :]
        de_dt = de_dr * drdt[..., None]
        de_dth = (1j * self.ks) * f * ph / N[:, None, :]
        Jc = np.transpose(np.concatenate([de_dt, de_dth], axis=1), (0, 2, 1))     # (S, K, 2n)
        J = np.concatenate([Jc.real, Jc.imag], axis=1)                            # (S, 2K, 2n)
        return res, J

    def points(self, u):
        n = self.n
        r, _ = self.radii(u[:, :n])
        return r * np.exp(1j * u[:, n:])

    def restrict(self, idx):
        s = System.__new__(System)
        s.__dict__.update(self.__dict__)
        if self.adm is not None:
            s.adm = self.adm[idx]
        return s


def lm_batch(sysm, u0, iters=250, tol=1e-30):
    u = u0.copy()
    S = u.shape[0]
    res, J = sysm.residual_jac(u)
    cost = (res ** 2).sum(axis=1)
    mu = np.full(S, 1e-2)
    eye = np.eye(res.shape[1])
    for it in range(iters):
        Jt = np.transpose(J, (0, 2, 1))
        JJt = J @ Jt
        scale = np.trace(JJt, axis1=1, axis2=2) / res.shape[1] + 1e-300
        A = JJt + (mu * scale)[:, None, None] * eye
        y = np.linalg.solve(A, res[..., None])[..., 0]
        step = -(Jt @ y[..., None])[..., 0]                 # minimum norm Levenberg-Marquardt step
        nrm = np.linalg.norm(step, axis=1)
        fac = np.minimum(1.0, 2.0 / (nrm + 1e-300))
        un = u + step * fac[:, None]
        resn, Jn = sysm.residual_jac(un)
        costn = (resn ** 2).sum(axis=1)
        good = np.isfinite(costn) & (costn < cost)
        u[good] = un[good]
        res[good] = resn[good]
        J[good] = Jn[good]
        cost[good] = costn[good]
        mu = np.where(good, np.maximum(mu * 0.2, 1e-12), np.minimum(mu * 5.0, 1e10))
        if cost.max() < tol:
            break
    return u, cost


def solve(sysm, u0, iters2=1500):
    """two stages: all starts, then the starts that have not converged are iterated much longer"""
    u, cost = lm_batch(sysm, u0, iters=200)
    todo = np.where(cost > 1e-26)[0]
    if len(todo):
        u2, c2 = lm_batch(sysm.restrict(todo), u[todo], iters=iters2)
        u[todo] = u2
        cost[todo] = c2
    return u, np.sqrt(cost)


def dist_regular(x):
    S, n = x.shape
    w = np.exp(-2j * np.pi * np.arange(n) / n)
    best = np.zeros(S)
    for perm in permutations(range(1, n)):
        sig = [0] + list(perm)
        best = np.maximum(best, np.abs((x * w[sig]).sum(axis=1)))
    nx2 = (np.abs(x) ** 2).sum(axis=1)
    return np.sqrt(np.maximum(nx2 - best ** 2 / n, 0.0) / nx2)


def starts(rng, sysm, S):
    n = sysm.n
    th = rng.uniform(0, 2 * np.pi, (S, n))
    if sysm.adm is None:
        common = rng.uniform(np.log(0.05), np.log(20.0), (S, 1))
        spread = rng.normal(0, 1, (S, n)) * rng.choice([0.05, 0.3, 1.0, 2.0], (S, 1))
        t = common + spread
        q = S // 6
        base = 2 * np.pi * np.arange(n) / n
        th[:q] = base + rng.normal(0, 0.3, (q, n))
        th[:q, 0] += np.pi                                   # near a regular n-gon with one vertex flipped
        small = rng.random((S, n)) < 0.08                    # some points close to the origin
        small[:, 0] = False
        t = np.where(small, t - 6.0, t)
    else:
        t = np.abs(rng.normal(0, 1.0, (S, n))) * rng.choice([0.1, 0.5, 1.5], (S, 1))
    return np.concatenate([t, th], axis=1)


def fmt_r(v):
    return "[" + " ".join("%.3g" % a for a in np.sort(np.abs(v))) + "]"


def run_case(n, H, p, K, S, seed, admissible=False, label="", smooth_norm=False):
    rng = np.random.default_rng(seed)
    adm = None
    if admissible:
        # one third of the starts: all points outside the annulus; one third: all inside; one third: mixed
        adm = rng.choice([-1, 1], (S, n))
        adm[: S // 3] = 1
        adm[S // 3: 2 * (S // 3)] = -1
    sysm = System(n, H, p, K, adm, smooth_norm)
    u0 = starts(rng, sysm, S)
    t0 = time.time()
    u, r = solve(sysm, u0, iters2=300 if admissible else 1500)
    x = sysm.points(u)
    d = dist_regular(x)
    reg = d < 1e-6
    nreg = int(reg.sum())
    other = ~reg
    maxreg = r[reg].max() if nreg else float("nan")
    if other.any():
        i = np.where(other)[0][np.argmin(r[other])]
        msg = ("%d non-regular end points, smallest ||eps|| = %.3e (rel. distance to regular n-gons %.2e, radii %s)"
               % (int(other.sum()), r[i], d[i], fmt_r(x[i])))
        best_other = r[i]
    else:
        msg = "no non-regular end point"
        best_other = np.inf
    print("n=%d H=%+.2f p=%-5g K=%d %s starts=%d: %d regular end points (max ||eps|| there %.1e); %s [%.1fs]"
          % (n, H, p, K, label, S, nreg, maxreg, msg, time.time() - t0), flush=True)
    return nreg, best_other


def selftest():
    rng = np.random.default_rng(1)
    worst = 0.0
    for (n, H, p) in [(4, 0.0, 3.5), (4, 0.5, 3.05), (5, 4.0, 5.7), (3, -0.3, 2.5), (6, 0.0, 5.5)]:
        s = System(n, H, p, n)
        h = np.sqrt(-H) if H < 0 else 0.0
        r = np.concatenate([rng.uniform(1 + h + 0.02, 1 + h + 0.6, 6), rng.uniform(1 + h + 0.6, 4, 6)])
        f1, d1, z = s.fk_series(r)
        f2, d2 = s.fk_quad(r)
        e = max(np.abs(f1 / f2 - 1).max(), np.abs((d1 - d2) / (np.abs(d2) + np.abs(f2))).max())
        worst = max(worst, e)
        # derivative against central differences
        hh = 1e-6
        fp, _, _ = s.fk_series(r + hh)
        fm, _, _ = s.fk_series(r - hh)
        e2 = np.abs(((fp - fm) / (2 * hh) - d1) / (np.abs(d1) + np.abs(f1))).max()
        worst = max(worst, e2)
    # integer p: polynomial formula against quadrature
    for (n, H) in [(4, 0.5), (6, -0.3), (5, -1.0)]:
        s = System(n, H, n - 1, n - 1)
        r = rng.uniform(0.2, 3, 8)
        f1, d1 = s.fk_int(r)
        psi = 2 * np.pi * np.arange(64) / 64
        base = (H + 1 + r * r)[:, None] - 2 * r[:, None] * np.cos(psi)
        ct = np.cos(np.outer(psi, s.ks)) * ((-1.0) ** s.ks) / 64
        f2 = (base ** (n - 1)) @ ct
        d2 = (n - 1) * ((base ** (n - 2) * (2 * r[:, None] - 2 * np.cos(psi))) @ ct)
        worst = max(worst, np.abs(f1 - f2).max() / np.abs(f2).max(), np.abs(d1 - d2).max() / np.abs(d2).max())
    print("selftest: largest relative discrepancy between the evaluations of f_k, f_k': %.2e" % worst)
    return worst < 1e-8


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else "int"
    ns = [int(a) for a in sys.argv[2:]] or [3, 4, 5, 6]
    worst = np.inf
    if mode == "selftest":
        return 0 if selftest() else 1
    if mode == "int":
        for n in ns:
            for H in (-1.0, -0.9, -0.3, 0.0, 0.5, 4.0):
                _, b = run_case(n, H, n - 1, n - 1, 1200, seed=1000 * n + int(10 * (H + 2)))
                worst = min(worst, b)
        print("mode int, n in %s: smallest ||eps|| over all non-regular end points: %.3e" % (ns, worst))
    elif mode == "real":
        for n in ns:
            for dp in (0.5, 0.05, 1.7):
                p = n - 1 + dp
                for H in (0.0, 0.5, 4.0):
                    _, b = run_case(n, H, p, n - 1, 400, seed=77 * n + int(100 * dp) + int(10 * H))
                    worst = min(worst, b)
                for H in (-0.9, -0.3):
                    _, b = run_case(n, H, p, n - 1, 120, seed=99 * n + int(100 * dp) + int(-10 * H),
                                    admissible=True, label="(admissible radii)")
                    worst = min(worst, b)
        print("mode real, n in %s: smallest ||eps|| over all non-regular end points: %.3e" % (ns, worst))
    elif mode == "above":
        for n in ns:
            for p in (n - 1 + 0.5, n - 1 + 0.05, float(n), float(n + 1)):
                for H in (0.0, 0.5, 4.0):
                    integer_p = abs(p - round(p)) < 1e-14
                    K = int(round(p)) if integer_p else n
                    S = 400
                    rng = np.random.default_rng(31 * n + int(100 * p) + int(10 * H))
                    sysm = System(n, H, p, K)
                    u0 = starts(rng, sysm, S)
                    t0 = time.time()
                    u, cost = lm_batch(sysm, u0, iters=300)
                    r = np.sqrt(cost)
                    i = int(np.argmin(r))
                    x = sysm.points(u)
                    print("n=%d H=%+.2f p=%-5g orders 1..%d starts=%d: smallest ||eps|| reached = %.3e (radii %s) [%.1fs]"
                          % (n, H, p, K, S, r[i], fmt_r(x[i]), time.time() - t0), flush=True)
                    worst = min(worst, r[i])
        print("mode above, n in %s: smallest ||eps|| reached: %.3e (a value ~1e-13 would contradict the theorem)" % (ns, worst))
    elif mode == "control":
        for n in ns:
            run_case(n, -2.0, n - 1, n - 1, 1200, seed=5 * n, label="CONTROL H<-1", smooth_norm=True)
            if n >= 4:
                run_case(n, 0.5, n - 2, n - 2, 600, seed=7 * n, label="CONTROL p=n-2")
        print("mode control: non-regular zeros (||eps|| ~ 1e-15) must appear above")
    return 0


if __name__ == "__main__":
    sys.exit(main())
