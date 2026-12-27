"""R09-topneg-falsify, part 8: a second search that shares no code and no
formula with the library (the library is used only at the end, to polish the
candidates that MINPACK left unfinished).

usage:  python3 R09-topneg-falsify_8_second_solver.py n [Nstart] [seed] [H ...]

The function  f(z) = sum_j (H+|z-x_j|^2)^(n-1)  is sampled at M = 2n nodes on
the unit circle (it is a trigonometric polynomial of degree <= n-1, so it is
constant iff the M samples are equal); unknown x in C^n = R^{2n}.
Residuals:  (f(z_q) - mean f)/S  (S = mean over q, j of |H+|z_q-x_j|^2|^(n-1)
times n at the start) and (|x|^2 - rho^2)/rho^2, i.e. the norm is fixed.
Solver: MINPACK's Levenberg-Marquardt (scipy.optimize.least_squares, 'lm')
with the analytic Jacobian.
Starts (points near the unit circle on purpose):  all |x_j| in the annulus
||x_j|-1| < 1.5 sqrt(|H|); all |x_j| = 1; some x_j = 0; repeated points; pairs
+-x; |x_j| in (0,2.5).
Classification: x is called a regular n-gon if, after sorting by argument, the
moduli agree and the arguments differ by 2 pi/n, both within 1e-6.
A start counts as converged if sup_q |f(z_q) - mean f| / S < 1e-12.
Candidates: ALL starts that stop with a residual >= 1e-12.  Each of them is
continued with the Levenberg-Marquardt solver of the library (scaled equations
Psi = 0 or, for H < -1, E = 0 on the same sphere) and, if that converges,
polished with 40 digits; the outcomes are counted (the first three with a
residual < 1e-4 are printed).
Default H: the eight values of the task and the control H = -1.1, where zeros
other than regular n-gons must be found.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
import importlib.util
import sys
import time

import mpmath as mp
import numpy as np
from scipy.optimize import least_squares

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("r09lib", os.path.join(HERE, "R09-topneg-falsify_lib.py"))
L = importlib.util.module_from_spec(spec)
spec.loader.exec_module(L)
mp.mp.dps = 40

n = int(sys.argv[1]) if len(sys.argv) > 1 else 3
Nst = int(sys.argv[2]) if len(sys.argv) > 2 else 600
seed = int(sys.argv[3]) if len(sys.argv) > 3 else 8000 + n
HS = [float(v) for v in sys.argv[4:]] or [-1.0, -0.999, -0.99, -0.9, -0.7, -0.5, -0.3, -0.1, -1.1]
m = n - 1
M = 2 * n
z = np.exp(2j * np.pi * (np.arange(M) + 0.25) / M)
rng = np.random.default_rng(seed)


def residual(u, H, rho2, S):
    x = u[:n] + 1j * u[n:]
    b = H + np.abs(z[:, None] - x[None, :]) ** 2
    f = (b ** m).sum(axis=1)
    return np.concatenate([(f - f.mean()) / S, [(np.abs(x) ** 2).sum() / rho2 - 1.0]])


def jacobian(u, H, rho2, S):
    x = u[:n] + 1j * u[n:]
    d = x[None, :] - z[:, None]
    b = H + np.abs(d) ** 2
    g = m * b ** (m - 1) * 2.0
    J = np.concatenate([g * d.real, g * d.imag], axis=1)
    J = (J - J.mean(axis=0, keepdims=True)) / S
    return np.concatenate([J, (2 * u / rho2)[None, :]], axis=0)


def start(kind, H):
    w = 1.5 * np.sqrt(abs(H))
    th = np.exp(2j * np.pi * rng.random(n))
    if kind == 0:
        return np.abs(1 + w * rng.uniform(-1, 1, n)) * th
    if kind == 1:
        return th
    if kind == 2:
        x = np.abs(1 + w * rng.uniform(-1, 1, n)) * th
        x[rng.choice(n, rng.integers(1, n - 1), replace=False)] = 0
        return x + 1e-3 * (rng.standard_normal(n) + 1j * rng.standard_normal(n)) * rng.integers(0, 2)
    if kind == 3:
        x = 2.0 * rng.random(n) * th
        i = rng.integers(0, n, n)
        return x[np.minimum(i, rng.integers(1, n))] + 1e-3 * (rng.standard_normal(n) + 1j * rng.standard_normal(n)) * rng.integers(0, 2)
    if kind == 4:
        x = (0.3 + 1.7 * rng.random(n)) * th
        for j in range(0, n - 1, 2):
            x[j + 1] = -x[j]
        return x + 1e-2 * (rng.standard_normal(n) + 1j * rng.standard_normal(n))
    return 2.5 * rng.random(n) * th


def is_regular(x):
    r = np.abs(x)
    if r.min() < 1e-9:
        return False, 1.0
    a = np.sort(np.mod(np.angle(x / x[0]) + 1e-3, 2 * np.pi))
    gaps = np.diff(np.concatenate([a, [a[0] + 2 * np.pi]]))
    dev = max(np.ptp(r) / r.mean(), np.abs(gaps - 2 * np.pi / n).max())
    return dev < 1e-6, dev


def finish(x, H):
    """continue an unfinished candidate (see the header)."""
    rho = np.linalg.norm(x)
    a = (x / rho)[None, :]
    if H >= -1:
        beta, s, c, D = L.chart(H, np.array([rho]))
        rs = L.row_scale(n, beta, s)
        fun = L.make_fun_psi(n, beta, s, rs=rs)
        P, Q, W = L.mp_weights_psi(n, mp.mpf(beta[0]), mp.mpf(s[0]))
    else:
        rho2 = rho ** 2
        W0 = {(k, l): np.array([rho2 ** l]) for (k, l, e, g, lk) in L.gamma_table(n)}
        G = np.zeros((1, m))
        for (k, l, e, g, lk) in L.gamma_table(n):
            G[0, k - 1] += g * (rho2 / n) ** l * (abs(1 + H) + rho2 / n) ** e
        rs = n ** (np.arange(1, m + 1) / 2.0)[None, :] / G
        fun = L.make_fun_general(n, [1 + H], [rho2], W0, sphere_r2=1.0, rs=rs)
        P, Q = mp.mpf(1 + H), mp.mpf(rho2)
        W = {key: mp.mpf(v[0]) for key, v in W0.items()}
    u0 = L.to_u(a)
    r0 = np.linalg.norm(fun(u0, np.array([0]))[0][0])
    u, res, its, lam = L.lm_solve(fun, u0, maxit=5000, ftol=2e-14)
    out = "scaled residual %.2e -> %.2e" % (r0, res[0])
    if res[0] < 1e-10:
        am, r_, it, conv = L.mp_polish(L.to_a(u)[0], P, Q, W, n, sphere_r2=mp.mpf(1), maxit=60, scale=[1 / mp.mpf(v) for v in rs[0]])
        ps = L.mp_power_sum_defect(am)
        out += "; 40 digits: residual %s, power-sum defect %s: %s" % (
            mp.nstr(r_, 3), mp.nstr(ps, 3), "regular n-gon" if ps < mp.mpf(10) ** -30 else "ZERO, NOT REGULAR")
        return out, ("reg" if ps < mp.mpf(10) ** -30 else "non"), res[0]
    return out + ": no zero (positive local minimum)", "min", res[0]


print("n = %d, %d starts per H, seed %d (second solver)" % (n, Nst, seed))
t00 = time.time()
# derivative check
u = rng.standard_normal(2 * n)
J = jacobian(u, -0.4, 2.0, 3.0)
Jn = np.array([(residual(u + 1e-6 * e, -0.4, 2.0, 3.0) - residual(u - 1e-6 * e, -0.4, 2.0, 3.0)) / 2e-6 for e in np.eye(2 * n)]).T
print("  Jacobian check: %.1e" % (np.abs(J - Jn).max() / np.abs(J).max()))
for H in HS:
    t0 = time.time()
    nconv = nreg = nnon = 0
    mindist = np.inf
    worstreg = 0.0
    smallest_bad = np.inf
    ex = []
    cand = []
    for i in range(Nst):
        x0 = start(i % 6, H)
        if np.linalg.norm(x0) < 1e-6:
            continue
        rho2 = (np.abs(x0) ** 2).sum()
        b = H + np.abs(z[:, None] - x0[None, :]) ** 2
        S = (np.abs(b) ** m).mean() * n
        sol = least_squares(residual, np.concatenate([x0.real, x0.imag]), jac=jacobian, args=(H, rho2, S),
                            method="lm", xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=2000)
        x = sol.x[:n] + 1j * sol.x[n:]
        res = np.abs(sol.fun).max()
        if res < 1e-12:
            nconv += 1
            reg, dev = is_regular(x)
            if reg:
                nreg += 1
                worstreg = max(worstreg, dev)
            else:
                nnon += 1
                if len(ex) < 2:
                    ex.append((np.sqrt(rho2), dev, x))
        else:
            smallest_bad = min(smallest_bad, res)
            cand.append((res, x))
    print("  H = %-7g converged %d/%d: regular n-gon %d, NOT regular %d; smallest sup-residual of the others %.2e; largest irregularity of the regular ones %.1e  (%.1f s)"
          % (H, nconv, Nst, nreg, nnon, smallest_bad, worstreg, time.time() - t0))
    for (rho, dev, x) in ex:
        print("       e.g. |x| = %.6f (= %.4f sqrt(n(-1-H))), irregularity %.3f, |x_j| = %s"
              % (rho, rho / np.sqrt(n * abs(-1 - H)) if H != -1 else float("nan"), dev, np.array2string(np.sort(np.abs(x)), precision=5)))
    tally = dict(reg=0, non=0, min=0)
    shown = 0
    minres = np.inf
    for (res, x) in cand:
        txt, cls, rs_ = finish(x, H)
        tally[cls] += 1
        if cls == "min":
            minres = min(minres, rs_)
        if (res < 1e-4 and shown < 3) or cls == "non":
            shown += 1
            print("       candidate with sup-residual %.2e, |x| = %.5f, |x_j| = %s: %s"
                  % (res, np.linalg.norm(x), np.array2string(np.sort(np.abs(x)), precision=4), txt))
    if cand:
        print("       unfinished starts: %d; after continuation: regular n-gons %d, OTHER ZEROS %d, no zero %d (smallest scaled residual of these %.2e)"
              % (len(cand), tally["reg"], tally["non"], tally["min"], minres))
print("time %.1f s" % (time.time() - t00))
