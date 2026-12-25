"""R8-topology-second_collision_search.py

FLOAT (float64) search for solutions WITH REPEATED POINTS of the two-parameter family of paper/main.tex
(eq:Ffamily, eq:normalise), n = 4, 5, over the whole closed parameter rectangle.

Why: a solution with a repeated point always has rank d_xE <= 2n-3 (it is "degenerate" in the sense of
thm:structure (iii), see R8-topology-second_structure_checks.py), so it is a singular zero of the section
sigma_mu; Newton searches at fixed mu (R8-topology-second_zero_search.py) are not a reliable detector of such
zeros, and for a fixed multiplicity pattern they are expected only at isolated parameter values.  Here the
parameters are unknowns as well.

For a multiplicity pattern w = (w_1, ..., w_p), sum w_j = n, p < n, we look for b in C^p and (eps, s) in [0,1]^2
with
      sum_j w_j b_j^k ghat_k(|b_j|^2; eps, s) = 0   (k = 1..m),        sum_j w_j |b_j|^2 = 1,
where ghat_k(t; eps, s) = sum_b gamma_{k,b} eps^b [s(1-s)]^b t^b [s + (1-s) t]^(m-2b-k) is the normalised
polynomial family ( = (1+delta)^-(m-k) * profile of F_k(.; eps delta, delta), s = delta/(1+delta); the identity
is checked exactly in R8-topology-second_family_identities.py, item 7).  s = 0 is the side delta = 0 (S_inf),
eps = 0 the side S_delta, s = 1 the side delta = infinity (power sums), eps = 1 is H = 0.

Method: bounded least squares (scipy, trf) from random starts; reported is the smallest residual max_k |sigma_k|
reached.  A zero would be a counterexample to NR(n,H) in the multiset form (interior) or to thm:A / thm:B
(sides).  Controls: (a) the pattern (1,...,1), where the regular n-gons are zeros for every (eps, s), must reach
residual ~ 1e-12; (b) a planted zero (the family minus its value at a random point) must be found.
This is numerical evidence only; a local optimiser proves nothing about the absence of zeros.
"""
import os, sys, time
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_v, '1')
import numpy as np
from math import factorial
from scipy.optimize import least_squares


def gam(m, k, b):
    return factorial(m) // (factorial(b) * factorial(b + k) * factorial(m - 2 * b - k))


def sigma_hat(b, w, eps, s, m):
    """(sum_j w_j b_j^k ghat_k(|b_j|^2; eps, s))_{k=1..m}"""
    t = np.abs(b) ** 2
    q = s * (1.0 - s)
    lin = s + (1.0 - s) * t
    out = np.empty(m, complex)
    for k in range(1, m + 1):
        g = np.zeros_like(t)
        for bb in range((m - k) // 2 + 1):
            g += gam(m, k, bb) * (eps * q) ** bb * t ** bb * lin ** (m - 2 * bb - k)
        out[k - 1] = (w * b ** k * g).sum()
    return out


def make_fun(w, m, c0, shift=None):
    p = len(w)

    def fun(u):
        b = u[0:2 * p:2] + 1j * u[1:2 * p:2]
        eps, s = u[2 * p], u[2 * p + 1]
        nb = np.sqrt((w * np.abs(b) ** 2).sum())
        bn = b / nb                                            # the section is evaluated ON the weighted sphere,
        val = sigma_hat(bn, w, eps, s, m)                      # so the two extra residuals can always be made 0
        if shift is not None:                                  # and the minimum is min |sigma_hat|^2 on the sphere
            val = val - shift
        r = np.empty(2 * m + 2)
        r[0:2 * m:2] = val.real; r[1:2 * m:2] = val.imag
        r[2 * m] = nb - 1.0
        r[2 * m + 1] = (np.conj(c0) * w * bn).sum().imag      # gauge fixing of the rotation
        return r
    return fun


def search(n, w, nstarts, rng, shift=None):
    """returns (smallest residual max|sigma_hat| at a point of weighted norm 1, its parameters, #starts below 1e-8)"""
    m = n - 1
    w = np.asarray(w, float); p = len(w)
    best = (np.inf, None, None); nzero = 0
    lo = np.r_[-np.inf * np.ones(2 * p), 0.0, 0.0]
    hi = np.r_[np.inf * np.ones(2 * p), 1.0, 1.0]
    for _ in range(nstarts):
        b0 = rng.normal(size=p) + 1j * rng.normal(size=p)
        b0 /= np.sqrt((w * np.abs(b0) ** 2).sum())
        u0 = np.empty(2 * p + 2)
        u0[0:2 * p:2] = b0.real; u0[1:2 * p:2] = b0.imag
        u0[2 * p:] = rng.uniform(0.02, 0.98, size=2)
        sol = least_squares(make_fun(w, m, b0, shift), u0, bounds=(lo, hi), method='trf',
                            xtol=1e-14, ftol=1e-14, gtol=1e-14, max_nfev=400)
        u = sol.x
        b = u[0:2 * p:2] + 1j * u[1:2 * p:2]
        b = b / np.sqrt((w * np.abs(b) ** 2).sum())
        val = sigma_hat(b, w, u[2 * p], u[2 * p + 1], m)
        if shift is not None:
            val = val - shift
        res = np.abs(val).max()
        nzero += res < 1e-8
        if res < best[0]:
            best = (res, (u[2 * p], u[2 * p + 1]), b)
    return best, nzero


t0 = time.time()
rng = np.random.default_rng(4242)
ok = True
PATTERNS = {4: [(2, 1, 1), (2, 2), (3, 1)],
            5: [(2, 1, 1, 1), (2, 2, 1), (3, 1, 1), (3, 2), (4, 1)]}
STARTS = {4: 250, 5: 160}

print("control (a): distinct points, pattern (1,...,1) -- zeros (regular n-gons) exist for every (eps, s)")
for n in (4, 5):
    best, nzero = search(n, (1,) * n, 40, rng)
    print(f"  n = {n}: smallest residual {best[0]:.1e}; starts reaching < 1e-8: {nzero}/40")
    ok &= best[0] < 1e-10 and nzero > 0

print("control (b): planted zero in the square collision system (family minus its value at a random point)")
for n, w in ((4, (2, 1, 1)), (5, (2, 1, 1, 1))):
    m = n - 1
    wv = np.asarray(w, float)
    bp = rng.normal(size=len(w)) + 1j * rng.normal(size=len(w))
    bp /= np.sqrt((wv * np.abs(bp) ** 2).sum())
    ep, sp_ = rng.uniform(0.2, 0.8, size=2)
    shift = sigma_hat(bp, wv, ep, sp_, m)
    best, nzero = search(n, w, 60, rng, shift=shift)
    print(f"  n = {n}, pattern {w}: |planted value| = {np.abs(shift).max():.2f}; smallest residual {best[0]:.1e}; "
          f"starts reaching < 1e-8: {nzero}/60")
    ok &= best[0] < 1e-9 and nzero > 0

print("search: solutions with repeated points, (eps, s) in [0,1]^2 free")
found_any = False
for n in (4, 5):
    for w in PATTERNS[n]:
        best, nzero = search(n, w, STARTS[n], rng)
        e_, s_ = best[1]
        dmin = min(abs(best[2][i] - best[2][j]) for i in range(len(w)) for j in range(i))
        print(f"  n = {n}, multiplicities {w}: smallest residual max|sigma| = {best[0]:.3e} at (eps, s) = "
              f"({e_:.3f}, {s_:.3f}), min |b_i| = {np.abs(best[2]).min():.2e}, min |b_i - b_j| = {dmin:.2e}; "
              f"starts reaching < 1e-8: {nzero}/{STARTS[n]}")
        found_any |= nzero > 0
print(f"  zeros with repeated points found: {'YES (see above)' if found_any else 'none'}   [{time.time() - t0:.0f} s]")
print("ALL OK (controls passed; no zero with repeated points found)" if (ok and not found_any)
      else "CONTROL FAILED or ZERO FOUND (see above)")
