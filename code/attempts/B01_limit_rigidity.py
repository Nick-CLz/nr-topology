"""B01_limit_rigidity.py -- checks of the multiset forms of Theorem A (S_inf) and Theorem B (S_alpha).

Limit systems (alpha >= 0; alpha = 0 is S_inf):   E_k(a) = sum_j f_k(|a_j|) e^{i k th_j} = 0,  k = 1..m,
      f_k(r) = r^k (alpha + r^2)^(m-k)      (points at 0 contribute nothing).

PART A (mpmath, 40 digits)
 (A1) Lemma C: d_0 + 2 sum_k d_k cos(k th) = sum_j D_j S_{j-1}(th) for random finitely supported d.
 (A2) d_k = c_k cosh((m-k) tau): all second differences D_j >= 0, D_m = (2/n)(cosh tau - 1), D_n = 1/n,
      V_inf(tau,th) >= D_1(tau) >= tau^2 cosh((m-1) tau) on a grid.
 (A3) the multiset pair identity, for ARBITRARY configurations (zeros and coincident points included):
          sum_{i<j in J} P_ij = -(n - n') sum_{i in J} r_i^(2m) + sum_{i in J} r_i^(2m) * 2 sum_k c_k Re(e^{-i k th_i} E_k)/f_k(r_i)
      with J = {j : a_j != 0}, n' = |J|, P_ij = r_i^(2m) K(r_j,r_i,th) + r_j^(2m) K(r_i,r_j,th).
 (A4) P_ij/(2 (r_i r_j)^m) = cosh(m tau) + 2 sum c_k cosh((m-k) sigma) cos(k th)
                            >= [cosh(m tau) - cosh(m sigma)] + D_1(sigma) > 0  for r_i != r_j,
      tau = log(r_i/r_j), sigma = phi(r_i) - phi(r_j), phi(r) = log(alpha/r + r), |sigma| <= |tau|;
      and P_ii-type value 2 n r^(2m) > 0 for coincident nonzero points.
PART B (float64, scipy least squares, scale-aware residual rho_k = E_k / sum_j f_k(|a_j|)):
 (B1) random-start solutions of S_inf, S_alpha (alpha = 0.05, 1, 20), n = 3..7: all converged runs are regular n-gons.
 (B2) every multiset pattern (multiplicities mu with fewer than n distinct points; total mass n' <= n, the
      missing n - n' points sitting at 0): smallest residual found stays away from 0.
"""
import sys, time
import numpy as np
import mpmath as mp
from scipy.optimize import least_squares
from sympy.utilities.iterables import partitions

t_start = time.time()
rng = np.random.default_rng(20261225)


# ------------------------------------------------------------------ PART A
def partA():
    mp.mp.dps = 40
    ok = True
    # (A1)
    worst = mp.mpf(0)
    for trial in range(40):
        N = int(rng.integers(2, 25))
        d = [mp.mpf(float(v)) for v in rng.normal(size=N)] + [mp.mpf(0)] * 3
        D = [d[j - 1] - 2 * d[j] + d[j + 1] for j in range(1, N + 1)]
        for th in [mp.mpf(float(v)) for v in rng.uniform(0.01, 6.27, 5)]:
            lhs = d[0] + 2 * sum(d[k] * mp.cos(k * th) for k in range(1, N))
            rhs = sum(D[j - 1] * (mp.sin(j * th / 2) / mp.sin(th / 2)) ** 2 for j in range(1, N + 1))
            worst = max(worst, abs(lhs - rhs))
    print(f"  (A1) Lemma C identity, 200 random tests: max |lhs - rhs| = {mp.nstr(worst, 3)}")
    ok &= worst < mp.mpf(10) ** (-30)
    # (A2)
    for n in (3, 4, 5, 6, 7, 19, 100, 607):
        m = n - 1
        conv = True; minrat = mp.inf; minD1 = mp.inf
        for tau in ('1e-8', '1e-4', '0.01', '0.1', '0.5', '1', '2.5'):
            T = mp.mpf(tau)
            d = [mp.cosh(m * T)] + [(1 - mp.mpf(k) / n) * mp.cosh((m - k) * T) for k in range(1, n + 1)] + [mp.mpf(0)] * 2
            D = [d[j - 1] - 2 * d[j] + d[j + 1] for j in range(1, n + 1)]
            conv &= all(v >= 0 for v in D)
            conv &= abs(D[m - 1] - 2 * (mp.cosh(T) - 1) / n) < mp.mpf(10) ** (-25) * (1 + abs(D[m - 1]))
            conv &= abs(D[n - 1] - mp.mpf(1) / n) < mp.mpf(10) ** (-25)
            minD1 = min(minD1, D[0] / (T ** 2 * mp.cosh((m - 1) * T)))
            ths = [2 * mp.pi * l / n for l in range(1, n)][:: max(1, n // 30)] + [mp.pi, mp.pi * (1 - mp.mpf(1) / n)] \
                + [mp.pi * j / (3 * n) for j in range(1, 6 * n, max(1, n // 20))]
            for th in ths:
                V = d[0] + 2 * sum(d[k] * mp.cos(k * th) for k in range(1, n))
                minrat = min(minrat, V / D[0])
        print(f"  (A2) n={n}: D_j >= 0 and D_m, D_n formulas: {conv};  min V_inf/D_1 = {mp.nstr(minrat, 6)} (>= 1);"
              f"  min D_1/(tau^2 cosh((m-1)tau)) = {mp.nstr(minD1, 6)} (>= 1)")
        ok &= conv and minrat >= 1 and minD1 >= 1
    # (A3), (A4)
    worst3 = mp.mpf(0); worst4 = mp.inf; worstsig = mp.mpf(0); npairs = 0
    for n in (3, 4, 5, 6, 9, 14):
        m = n - 1
        c = [1 - mp.mpf(k) / n for k in range(0, n + 1)]
        for alpha in (0, mp.mpf('0.3'), 1, 10):
            for trial in range(6):
                r = [mp.mpf(float(v)) for v in np.exp(rng.uniform(-1.5, 1.5, n))]
                th = [mp.mpf(float(v)) for v in rng.uniform(0, 2 * np.pi, n)]
                if trial % 3 == 1:       # put some points at 0
                    for j in rng.choice(n, size=int(rng.integers(1, n - 1)), replace=False):
                        r[j] = mp.mpf(0)
                if trial % 3 == 2:       # coincident points
                    r[1], th[1] = r[0], th[0]
                    if n > 4:
                        r[3], th[3] = r[2], th[2]
                J = [j for j in range(n) if r[j] != 0]
                npr = len(J)
                f = lambda k, rr: rr ** k * (alpha + rr ** 2) ** (m - k)
                E = [sum(f(k, r[j]) * mp.expj(k * th[j]) for j in J) for k in range(0, m + 1)]
                K = lambda rj, ri, dth: 1 + 2 * sum(c[k] * f(k, rj) / f(k, ri) * mp.cos(k * dth) for k in range(1, m + 1))
                lhs = mp.mpf(0)
                for ii in range(npr):
                    for jj in range(ii + 1, npr):
                        i, j = J[ii], J[jj]
                        P = r[i] ** (2 * m) * K(r[j], r[i], th[j] - th[i]) + r[j] ** (2 * m) * K(r[i], r[j], th[i] - th[j])
                        lhs += P
                        # (A4)
                        tau = mp.log(r[i] / r[j])
                        phi = lambda rr: mp.log(alpha / rr + rr)
                        sig = phi(r[i]) - phi(r[j])
                        worstsig = max(worstsig, abs(sig) - abs(tau))
                        val = P / (2 * (r[i] * r[j]) ** m)
                        closed = mp.cosh(m * tau) + 2 * sum(c[k] * mp.cosh((m - k) * sig) * mp.cos(k * (th[i] - th[j])) for k in range(1, m + 1))
                        worst3 = max(worst3, abs(val - closed) / (1 + abs(closed)))
                        if r[i] != r[j]:
                            D1 = mp.cosh(m * sig) - 2 * c[1] * mp.cosh((m - 1) * sig) + c[2] * mp.cosh((m - 2) * sig)
                            bound = (mp.cosh(m * tau) - mp.cosh(m * sig)) + D1
                            worst4 = min(worst4, val / bound)
                            npairs += 1
                        else:
                            worst3 = max(worst3, abs(val - n))       # coincident: F_n(0) = n
                rhs = -(n - npr) * sum(r[i] ** (2 * m) for i in J) \
                    + sum(r[i] ** (2 * m) * 2 * sum(c[k] * (mp.expj(-k * th[i]) * E[k]).real / f(k, r[i]) for k in range(1, m + 1)) for i in J)
                worst3 = max(worst3, abs(lhs - rhs) / (1 + abs(lhs) + abs(rhs)))
    print(f"  (A3) multiset pair identity incl. zeros/coincidences (144 configs, n = 3..14, alpha = 0, 0.3, 1, 10): max rel. defect = {mp.nstr(worst3, 3)}")
    print(f"  (A4) {npairs} pairs with r_i != r_j: min P_ij/(2(r_i r_j)^m) / ([cosh(m tau)-cosh(m sigma)] + D_1(sigma)) = {mp.nstr(worst4, 6)} (>= 1);"
          f"  max(|sigma| - |tau|) = {mp.nstr(worstsig, 3)} (<= 0)")
    ok &= worst3 < mp.mpf(10) ** (-25) and worst4 >= 1 and worstsig <= mp.mpf(10) ** (-30)
    return ok


# ------------------------------------------------------------------ PART B
def make_res(n, alpha, mu):
    """scale-aware residual for points y_1..y_p with multiplicities mu (sum mu = n' <= n; other points at 0)."""
    m = n - 1
    k = np.arange(1, m + 1)
    mu = np.asarray(mu, float)

    def res(v):
        y = v[0::2] + 1j * v[1::2]
        r = np.abs(y) + 1e-300
        lf = np.outer(np.log(r), k) + np.outer(np.log(alpha + r ** 2), m - k) if alpha > 0 else np.outer(np.log(r), 2 * m - k)
        M = lf.max(axis=0)
        wgt = mu[:, None] * np.exp(lf - M[None, :])
        E = (wgt * np.exp(1j * np.outer(np.angle(y), k))).sum(axis=0) / wgt.sum(axis=0)
        return np.concatenate([E.real, E.imag])
    return res


def is_polygon(y, tol=1e-6):
    n = len(y)
    r = np.abs(y)
    if r.min() <= 0 or (r.max() - r.min()) / r.max() > tol:
        return False
    a = np.sort(np.angle(y))
    gaps = np.diff(np.concatenate([a, [a[0] + 2 * np.pi]]))
    return np.abs(gaps - 2 * np.pi / n).max() < tol


def partB(budget):
    ok = True
    print("  (B1) full configurations: system, n, starts, converged (res < 1e-10), regular n-gons among converged, smallest residual of a non-converged run")
    for alpha, name in ((0.0, "S_inf       "), (1.0, "S_alpha a=1 "), (0.05, "S_alpha a=.05"), (20.0, "S_alpha a=20")):
        for n in (3, 4, 5, 6, 7):
            starts = 120 if n <= 5 else 60
            res = make_res(n, alpha, np.ones(n))
            conv = 0; poly = 0; stall = np.inf
            for s in range(starts):
                y0 = np.exp(rng.uniform(-1.2, 1.2, n)) * np.exp(1j * rng.uniform(0, 2 * np.pi, n))
                if s % 4 == 3:       # near-coincident start
                    y0[1] = y0[0] * (1 + 1e-3 * rng.normal())
                v0 = np.column_stack([y0.real, y0.imag]).ravel()
                sol = least_squares(res, v0, method='trf', xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=400)
                rr = np.abs(sol.fun).max()
                y = sol.x[0::2] + 1j * sol.x[1::2]
                if rr < 1e-10:
                    conv += 1
                    poly += is_polygon(y)
                else:
                    stall = min(stall, rr)
            print(f"       {name} n={n}: {starts:4d} {conv:4d} {poly:4d}   {stall:.3f}")
            ok &= (conv == poly) and conv > 0
            if time.time() - t_start > budget:
                print("       (time budget reached, stopping B1 early)"); break
    print("  (B2) multiset patterns (multiplicity vectors with p < n distinct nonzero points, mass n' <= n): minimal residual max_k|rho_k| over starts")
    for alpha, name in ((0.0, "S_inf      "), (1.0, "S_alpha a=1")):
        for n in (3, 4, 5, 6):
            pats = []
            for npr in range(1, n + 1):
                for part in partitions(npr):
                    mu = sorted([kk for kk, v in part.items() for _ in range(v)], reverse=True)
                    if len(mu) < n:
                        pats.append(mu)
            best = np.inf; bestpat = None
            for mu in pats:
                p = len(mu)
                res = make_res(n, alpha, mu)
                if p == 1:
                    rr = np.abs(res(np.array([1.0, 0.0]))).max(); loc = rr
                else:
                    loc = np.inf
                    for s in range(12 if n <= 5 else 6):
                        y0 = np.exp(rng.uniform(-1.0, 1.0, p)) * np.exp(1j * rng.uniform(0, 2 * np.pi, p))
                        v0 = np.column_stack([y0.real, y0.imag]).ravel()
                        sol = least_squares(res, v0, method='trf', xtol=1e-14, ftol=1e-14, gtol=1e-14, max_nfev=300)
                        loc = min(loc, np.abs(sol.fun).max())
                if loc < best:
                    best, bestpat = loc, mu
            print(f"       {name} n={n}: {len(pats):3d} patterns, smallest residual over all patterns and starts = {best:.3f}  (pattern {bestpat})")
            ok &= best > 1e-3
            if time.time() - t_start > budget:
                print("       (time budget reached, stopping B2 early)"); break
    return ok


if __name__ == "__main__":
    print("PART A (mpmath, 40 digits)")
    okA = partA()
    print(f"  [part A time {time.time() - t_start:.1f}s]")
    print("PART B (float64 least squares; NUMERICAL EVIDENCE only)")
    okB = partB(budget=150)
    print(f"RESULT: part A {'passed' if okA else 'FAILED'}; part B {'consistent with Theorems A, B' if okB else 'INCONSISTENT'}  [total {time.time() - t_start:.1f}s]")
