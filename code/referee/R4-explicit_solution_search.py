"""R4-explicit: end-to-end falsification attempt for Theorem thm:explicitH  (FLOAT ONLY -- numerical evidence).

Theorem thm:explicitH says: for n >= 3 and H >= n^3/2 every solution x != 0 of E_1 = ... = E_m = 0 is a regular n-gon
(multisets allowed).  Here we simply try to FIND other solutions: for n in {3,4,5,6} and H in {n^3/2, 2 n^3},
random starting configurations (independent radii, log-uniform around sqrt(1+H), some starts with coinciding or
nearly-zero points) are refined by a trust-region least-squares solver on the 2n real equations
      Re/Im of E_k(x)/sum_j f_k(|x_j|)  (k = 1..m),     Im x_1 = 0,     log(||x||/rho) = 0   (rho = norm of the start),
with E_k(x) = sum_j x_j^k G_k(|x_j|^2), f_k(r) = r^k G_k(r^2) evaluated from the multinomial formula (eq:fk)
(independent of h_k, Y_H and the pair kernel).  (MINPACK's 'lm' is NOT used: its forward-difference step
degenerates when a coordinate tends to 0, which happens for even n, where a vertex lies on the real axis.)
Every converged point (max |normalised residual| < 1e-11) is classified: regular n-gon iff all |x_j| agree to 1e-7
and the power sums p_k = sum_j x_j^k, 1 <= k <= m, vanish to 1e-7 (relative).
A converged NON-polygon would contradict the theorem (up to float accuracy) -- none is expected.
As a control of the search itself the same is done at H = 0 (where the conjecture is known for these n).

Run:  python3 R4-explicit_solution_search.py
"""
import sys
import time
from math import factorial

import numpy as np
from scipy.optimize import least_squares


def gammas(m):
    g = {}
    for k in range(1, m + 1):
        g[k] = [(b, factorial(m) / (factorial(b) * factorial(b + k) * factorial(m - 2 * b - k)))
                for b in range((m - k) // 2 + 1)]
    return g


def residual(v, n, H, g, rho):
    m = n - 1
    x = v[:n] + 1j * v[n:]
    r = np.abs(x)
    A = H + 1 + r * r
    E = np.empty(m, complex)
    for k in range(1, m + 1):
        G = np.zeros(n)
        for b, c in g[k]:
            G += c * r ** (2 * b) * A ** (m - 2 * b - k)      # G_k(r^2) = f_k(r)/r^k   (eq:fk)
        E[k - 1] = (x ** k * G).sum() / (r ** k * G).sum()
    return np.r_[E.real, E.imag, v[n] / rho, np.log(np.linalg.norm(x) / rho)]


def is_polygon(x, tol=1e-7):
    n = len(x)
    r = np.abs(x)
    if r.min() <= 0 or (r.max() - r.min()) > tol * r.max():
        return False
    R = r.mean()
    ps = [abs((x ** k).sum()) / (n * R ** k) for k in range(1, n)]
    return max(ps) < tol


def run(n, H, nstart, rng):
    m = n - 1
    g = gammas(m)
    conv = 0
    poly = 0
    nonpoly = []
    for it in range(nstart):
        scale = np.sqrt(1 + H)
        mode = it % 4
        if mode == 0:        # independent radii over 3 decades
            r = scale * np.exp(rng.uniform(-2.5, 2.5, n))
        elif mode == 1:      # radii close to a common value (near a polygon radius, random angles)
            r = scale * np.exp(rng.uniform(-2, 2)) * np.exp(rng.normal(0, 0.3, n))
        elif mode == 2:      # two clusters of radii
            r = scale * np.exp(np.where(rng.random(n) < 0.5, rng.uniform(-2, 0), rng.uniform(0, 2)))
        else:                # some points nearly at the origin / coinciding points
            r = scale * np.exp(rng.uniform(-1.5, 1.5, n))
            r[rng.integers(0, n)] *= 1e-3
        th = rng.uniform(0, 2 * np.pi, n)
        if mode == 3 and n >= 4:
            th[1] = th[2]
            r[1] = r[2]
        th[0] = 0.0
        x0 = r * np.exp(1j * th)
        rho = np.linalg.norm(x0)
        v0 = np.r_[x0.real, x0.imag]
        try:
            sol = least_squares(residual, v0, args=(n, H, g, rho), method='trf', jac='3-point', x_scale=rho,
                                xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=400)
        except Exception:
            continue
        res = np.abs(sol.fun).max()
        if res < 1e-11:
            conv += 1
            x = sol.x[:n] + 1j * sol.x[n:]
            if is_polygon(x):
                poly += 1
            else:
                nonpoly.append((res, x))
    return conv, poly, nonpoly


if __name__ == '__main__':
    t0 = time.time()
    rng = np.random.default_rng(8)
    total_nonpoly = 0
    for n in (3, 4, 5, 6):
        for H in (n ** 3 / 2, 2.0 * n ** 3, 0.0):
            nstart = 240 if n <= 5 else 160
            conv, poly, nonpoly = run(n, H, nstart, rng)
            tag = 'theorem range' if H >= n ** 3 / 2 else 'control (H=0)'
            print(f'n={n} H={H:8.1f} [{tag}]: starts={nstart}, converged={conv}, regular n-gons={poly}, '
                  f'converged non-polygons={len(nonpoly)}   [{time.time() - t0:.0f} s]')
            for res, x in nonpoly[:3]:
                print('    NON-POLYGON candidate: residual', res, ' |x| =', np.round(np.abs(x), 6),
                      ' arg =', np.round(np.angle(x), 6))
            if H >= n ** 3 / 2:
                total_nonpoly += len(nonpoly)
    print(f'non-polygonal solutions found in the range of Theorem thm:explicitH: {total_nonpoly}')
    sys.exit(1 if total_nonpoly else 0)
