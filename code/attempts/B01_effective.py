"""B01_effective.py -- checks for the effective (explicit-constant) version, Theorem E of the B01 report.

Notation: m = n-1, c_k = 1 - k/n, q_b = C(m,b) C(m,b+k), h_k(y) = sum_b q_b e^{(2b+k-m) y}, b_k = h_k'/h_k,
  S_n = sum_{k=1}^{m-1} c_k (m-k)^2/(k+1),  T_n = 4 m S_n,  y*_n = (1/2) log T_n,  kappa_n = cosh(y*_n),
  V_0(e^{y1}, e^{y2}, th) = cosh(m D) + 2 sum_k c_k cosh(L_k) cos(k th),  D = y1 - y2,  L_k = log h_k(y1) - log h_k(y2).
Claims checked:
 (E1) EXACT (integers): (m-k-b) q_b (k+1) <= m (m-k) q_{b+1} for 0 <= b <= m-k-1, equality iff b = m-k-1  (n = 3..80).
      mpmath: 0 <= b_k(y) <= m-k and m-k-b_k(y) <= 2 e^{-2y} m (m-k)/(k+1) on a grid.
 (E2) mpmath: f_k(r) = r^m h_k(Y_H(r)) (f_k from the multinomial formula), |Y_H(r)-Y_H(s)| <= |log(r/s)|,
      the pair identity for the shifted system on arbitrary configurations (E2b),
      |L_k| <= (m-k)|log(r/s)|, |V_H| <= n cosh(m D), and V_H > e^{m|D|}(1/2 - 2/(rho-1)) for rho = max(r,s)/min(r,s).
 (E3) mpmath: core inequality  V_0(e^{y1},e^{y2},th) >= D^2 cosh((m-1)D) (1 - T_n e^{-2 min(y1,y2)})  for ALL y1,y2 >= 0
      (the right side is positive exactly when e^{2 min y} > T_n), and the error estimate behind it:
      2 sum_k c_k (cosh((m-k)D) - cosh L_k) <= T_n e^{-2 min y} D^2 cosh((m-1)D).
 (E4) table of the explicit constants; S_n < m^2 log m.
 (E5) float64: for H = H_0(n) = kappa_n^2 - 1, V_H(r,s,th) >= 0 on random pairs, and it vanishes only at r = s.
 (E6) float64, small n: multi-start least squares for the full system at H just above H_0(n) returns only polygons.
"""
import sys, time, math
import os
import numpy as np
import mpmath as mp
from scipy.optimize import least_squares

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import nrcore as nc

t0 = time.time()
rng = np.random.default_rng(1225)


def S_of(n):
    m = n - 1
    return sum((1 - mp.mpf(k) / n) * (m - k) ** 2 / mp.mpf(k + 1) for k in range(1, m))


def h_all(n, y):
    """h_k(y), k = 0..m, and h_k'(y) in mpmath (sums of positive terms, no cancellation for h)."""
    m = n - 1
    binom = [mp.binomial(m, j) for j in range(m + 1)]
    ey = mp.exp(y)
    pw = {e: ey ** e for e in range(-m, m + 1)}
    hs, hps = [], []
    for k in range(m + 1):
        s = mp.mpf(0); sp_ = mp.mpf(0)
        for b in range(m - k + 1):
            e = 2 * b + k - m
            term = binom[b] * binom[b + k] * pw[e]
            s += term; sp_ += e * term
        hs.append(s); hps.append(sp_)
    return hs, hps


def E1():
    ok = True
    for n in range(3, 81):
        m = n - 1
        for k in range(1, m):
            q = [math.comb(m, b) * math.comb(m, b + k) for b in range(m - k + 1)]
            for b in range(m - k):
                lhs = (m - k - b) * q[b] * (k + 1)
                rhs = m * (m - k) * q[b + 1]
                ok &= lhs <= rhs and ((lhs == rhs) == (b == m - k - 1))
            ok &= all(q[b] == q[m - k - b] for b in range(m - k + 1))     # palindromic => h_k even
    print(f"  (E1) exact coefficient inequality and palindromy, n = 3..80, all k, b: {ok}")
    mp.mp.dps = 40
    worst = mp.mpf(0); okb = True
    for n in (3, 4, 7, 19, 60, 150):
        m = n - 1
        for y in ('0', '0.001', '0.05', '0.3', '1', '2', '4', '8'):
            Y = mp.mpf(y)
            hs, hps = h_all(n, Y)
            for k in range(1, m):
                bk = hps[k] / hs[k]
                okb &= (bk >= -mp.mpf(10) ** (-30)) and (bk <= m - k)
                ratio = (m - k - bk) / (2 * mp.exp(-2 * Y) * m * (m - k) / mp.mpf(k + 1))
                worst = max(worst, ratio)
    print(f"  (E1) mpmath: 0 <= b_k <= m-k: {okb};  max (m-k-b_k) / (2 e^(-2y) m (m-k)/(k+1)) = {mp.nstr(worst, 8)} (<= 1)")
    return ok and okb and worst <= 1


def E2():
    mp.mp.dps = 40
    worst_red = mp.mpf(0); worst_lip = -mp.inf; worst_L = -mp.inf; worst_abs = mp.mpf(0); worst_far = mp.inf; nfar = 0
    for n in (3, 4, 6, 11, 25):
        m = n - 1
        c = [1 - mp.mpf(k) / n for k in range(n + 1)]
        for trial in range(30):
            H = mp.mpf(float(10 ** rng.uniform(-3, 3))) if trial % 5 else mp.mpf(0)
            r = mp.mpf(float(np.exp(rng.uniform(-4, 4)))); s = mp.mpf(float(np.exp(rng.uniform(-4, 4))))
            if trial % 3 == 0:
                s = r * mp.mpf(float(np.exp(rng.uniform(-0.3, 0.3))))

            def fk(k, rr):
                tt = rr * rr
                return rr ** k * sum(mp.factorial(m) / (mp.factorial(b + k) * mp.factorial(b) * mp.factorial(m - 2 * b - k))
                                     * tt ** b * (H + 1 + tt) ** (m - 2 * b - k) for b in range((m - k) // 2 + 1))
            Yr = mp.acosh((H + 1 + r * r) / (2 * r)); Ys = mp.acosh((H + 1 + s * s) / (2 * s))
            hr, _ = h_all(n, Yr); hs_, _ = h_all(n, Ys)
            D = mp.log(r / s)
            worst_lip = max(worst_lip, abs(Yr - Ys) - abs(D))
            Ls = []
            for k in range(1, m + 1):
                fr = fk(k, r); fs = fk(k, s)
                worst_red = max(worst_red, abs(fr / (r ** m * hr[k]) - 1), abs(fs / (s ** m * hs_[k]) - 1))
                L = mp.log(fr / r ** m) - mp.log(fs / s ** m)
                Ls.append(L)
                worst_L = max(worst_L, abs(L) - (m - k) * abs(D))
            for th in [mp.mpf(float(v)) for v in rng.uniform(0, 2 * np.pi, 6)] + [mp.pi, 2 * mp.pi / n]:
                V = mp.cosh(m * D) + 2 * sum(c[k] * mp.cosh(Ls[k - 1]) * mp.cos(k * th) for k in range(1, m + 1))
                worst_abs = max(worst_abs, abs(V) / (n * mp.cosh(m * D)))
                rho = mp.exp(abs(D))
                if rho >= 5:
                    nfar += 1
                    worst_far = min(worst_far, V / mp.exp(m * abs(D)) - (mp.mpf(1) / 2 - 2 / (rho - 1)))
    # (E2b) pair identity for the full system with shift H, arbitrary configurations (zeros / coincidences included):
    #   sum_{i<j in J} 2 (r_i r_j)^m V_H(r_i,r_j,th_i-th_j) = -(n-n') sum_J r_i^(2m) + sum_J r_i^(2m) 2 sum_k c_k Re(e^{-ik th_i} E_k)/f_k(r_i)
    worst_id = mp.mpf(0)
    for n in (3, 4, 5, 8):
        m = n - 1
        c = [1 - mp.mpf(k) / n for k in range(n + 1)]
        for trial in range(9):
            H = mp.mpf(float(10 ** rng.uniform(-2, 2))) if trial % 4 else mp.mpf(0)
            r = [mp.mpf(float(v)) for v in np.exp(rng.uniform(-1.5, 1.5, n))]
            th = [mp.mpf(float(v)) for v in rng.uniform(0, 2 * np.pi, n)]
            if trial % 3 == 1:
                r[0] = mp.mpf(0)
            if trial % 3 == 2:
                r[1], th[1] = r[0], th[0]

            def fk(k, rr):
                tt = rr * rr
                return rr ** k * sum(mp.factorial(m) / (mp.factorial(b + k) * mp.factorial(b) * mp.factorial(m - 2 * b - k))
                                     * tt ** b * (H + 1 + tt) ** (m - 2 * b - k) for b in range((m - k) // 2 + 1))
            J = [j for j in range(n) if r[j] != 0]
            E = [None] + [sum(fk(k, r[j]) * mp.expj(k * th[j]) for j in J) for k in range(1, m + 1)]
            lhs = mp.mpf(0)
            for ii in range(len(J)):
                for jj in range(ii + 1, len(J)):
                    i, j = J[ii], J[jj]
                    D = mp.log(r[i] / r[j])
                    V = mp.cosh(m * D) + 2 * sum(c[k] * mp.cosh(mp.log(fk(k, r[i]) / r[i] ** m) - mp.log(fk(k, r[j]) / r[j] ** m))
                                                 * mp.cos(k * (th[i] - th[j])) for k in range(1, m + 1))
                    lhs += 2 * (r[i] * r[j]) ** m * V
            rhs = -(n - len(J)) * sum(r[i] ** (2 * m) for i in J) \
                + sum(r[i] ** (2 * m) * 2 * sum(c[k] * (mp.expj(-k * th[i]) * E[k]).real / fk(k, r[i]) for k in range(1, m + 1)) for i in J)
            worst_id = max(worst_id, abs(lhs - rhs) / (1 + abs(lhs) + abs(rhs)))
    print(f"  (E2b) pair identity for the shifted system, 36 arbitrary configurations with zeros/coincidences: max rel. defect = {mp.nstr(worst_id, 3)}")
    print(f"  (E2) max |f_k/(r^m h_k(Y_H)) - 1| = {mp.nstr(worst_red, 3)};  max(|Y_r-Y_s| - |log r/s|) = {mp.nstr(worst_lip, 3)} (<= 0);"
          f"  max(|L_k| - (m-k)|D|) = {mp.nstr(worst_L, 3)} (<= 0)")
    print(f"       max |V_H|/(n cosh(mD)) = {mp.nstr(worst_abs, 6)} (<= 1);  far pairs (rho >= 5, {nfar} samples):"
          f" min [V_H e^(-m|D|) - (1/2 - 2/(rho-1))] = {mp.nstr(worst_far, 4)} (> 0)")
    return worst_red < mp.mpf(10) ** (-30) and worst_lip <= mp.mpf(10) ** (-30) and worst_L <= mp.mpf(10) ** (-30) \
        and worst_abs <= 1 and worst_far > 0 and worst_id < mp.mpf(10) ** (-30)


def E3():
    mp.mp.dps = 50
    ok = True
    for n, ygrid, dgrid in ((3, 14, 12), (4, 14, 12), (5, 12, 12), (10, 10, 10), (19, 9, 10), (60, 7, 8), (200, 6, 7)):
        m = n - 1
        c = [1 - mp.mpf(k) / n for k in range(n + 1)]
        S = S_of(n); T = 4 * m * S; ystar = mp.log(T) / 2
        ys = [ystar * mp.mpf(j) / 4 for j in range(0, ygrid)]                 # from 0 to well above y*
        Ds = [mp.mpf(10) ** (-6 + 6.5 * j / (dgrid - 1)) for j in range(dgrid)]   # D from 1e-6 to ~3
        ths = [2 * mp.pi * l / n for l in range(1, n)][:: max(1, n // 12)] + [mp.pi, mp.pi * (1 - mp.mpf(1) / n), mp.mpf('0.3') / n,
                                                                              mp.mpf(3) / n, mp.mpf(1), mp.mpf(2)]
        cache = {}

        def logh(y):
            if y not in cache:
                hs, _ = h_all(n, y)
                cache[y] = [mp.log(v) for v in hs]
            return cache[y]
        min_slack = mp.inf       # min of  V_0/(D^2 cosh((m-1)D)) - (1 - T e^{-2 y2})   (must be >= 0)
        min_above = mp.inf       # min of  V_0/(D^2 cosh((m-1)D))  over y2 >= y*          (must be > 0)
        min_any = mp.inf         # min of V_0/(D^2 cosh((m-1)D)) over the whole grid (information only)
        max_err = mp.mpf(0)      # max of  [2 sum_k c_k (cosh((m-k)D) - cosh L_k)] / (T e^{-2 y2} D^2 cosh((m-1)D))   (must be <= 1)
        for y2 in ys:
            l2 = logh(y2)
            for D in Ds:
                y1 = y2 + D
                l1 = logh(y1)
                L = [l1[k] - l2[k] for k in range(m + 1)]
                norm = D ** 2 * mp.cosh((m - 1) * D)
                err = 2 * sum(c[k] * (mp.cosh((m - k) * D) - mp.cosh(L[k])) for k in range(1, m))
                max_err = max(max_err, err / (T * mp.exp(-2 * y2) * norm))
                for th in ths:
                    V = mp.cosh(m * D) + 2 * sum(c[k] * mp.cosh(L[k]) * mp.cos(k * th) for k in range(1, m + 1))
                    q = V / norm
                    min_any = min(min_any, q)
                    min_slack = min(min_slack, q - (1 - T * mp.exp(-2 * y2)))
                    if y2 >= ystar:
                        min_above = min(min_above, q)
        print(f"  (E3) n={n}: T_n = {mp.nstr(T, 8)}, y* = {mp.nstr(ystar, 6)};  min [V_0/(D^2 cosh((m-1)D)) - (1 - T_n e^(-2 y2))] = {mp.nstr(min_slack, 5)} (>= 0);"
              f"  min over y2 >= y*: {mp.nstr(min_above, 5)} (> 0);  min over whole grid (incl. y2 < y*): {mp.nstr(min_any, 5)};"
              f"  max error/bound = {mp.nstr(max_err, 5)} (<= 1)")
        ok &= min_slack >= 0 and min_above > 0 and max_err <= 1
    return ok


def E4():
    mp.mp.dps = 30
    print("  (E4)      n        S_n      m^2 log m    H_0(n)=kappa^2-1    m^3 log m     y*_n   kappa_n   C(n)=24.5 kappa   c_0(n)=1/(2 kappa)")
    ok = True
    for n in (3, 4, 5, 10, 19, 50, 100, 607, 1000, 10000):
        m = n - 1
        S = S_of(n); T = 4 * m * S; ys = mp.log(T) / 2; kap = mp.cosh(ys)
        H0 = kap ** 2 - 1
        ok &= S < m * m * mp.log(m) and H0 < m ** 3 * mp.log(m)
        print(f"       {n:6d}  {mp.nstr(S, 7):>12}  {mp.nstr(m * m * mp.log(m), 7):>12}  {mp.nstr(H0, 7):>14}  {mp.nstr(m ** 3 * mp.log(m), 7):>14}"
              f"  {mp.nstr(ys, 5):>7}  {mp.nstr(kap, 6):>9}  {mp.nstr(24.5 * kap, 6):>10}  {mp.nstr(1 / (2 * kap), 4):>10}")
    return ok


def E5():
    ok = True
    for n in (3, 5, 19, 100, 607):
        m = n - 1
        mp.mp.dps = 30
        S = S_of(n); kap = float(mp.cosh(mp.log(4 * m * S) / 2)); H0 = kap ** 2 - 1
        N = 8 * n
        worst = np.inf; worst_off = np.inf
        for Hf in (1.0, 1.5, 10.0):
            H = H0 * Hf
            # radii around sqrt(1+H) in log scale, pairs close together and far apart
            u = np.concatenate([rng.uniform(-3, 3, 60), rng.uniform(-0.02, 0.02, 40)])
            r = np.sqrt(1 + H) * np.exp(u)
            psi = nc.log_h(n, nc.Ymap(H, r))
            for trial in range(400):
                i, j = rng.integers(0, len(r), 2)
                if i == j:
                    continue
                lr = np.log(r[i] / r[j])
                V = nc.pair_V(n, psi[i], psi[j], lr, N)          # V / cosh(m log(r/s)) on the angle grid
                worst = min(worst, V.min())
                if abs(lr) > 1e-3:
                    worst_off = min(worst_off, V.min() / np.tanh(m * abs(lr) / 2) ** 2)
        print(f"  (E5) n={n}: H_0 = {H0:.6g};  min V_H/cosh(mD) over random pairs, H in {{1, 1.5, 10}}*H_0: {worst:.3e} (>= -1e-12);"
              f"  min over |D| > 1e-3 of V_H/(cosh(mD) tanh^2(mD/2)): {worst_off:.3e} (> 0)")
        ok &= worst > -1e-11 and worst_off > 0
    return ok


def E6():
    ok = True
    for n in (3, 4, 5):
        m = n - 1
        mp.mp.dps = 30
        S = S_of(n); kap = float(mp.cosh(mp.log(4 * m * S) / 2)); H = kap ** 2 - 1 + 1e-9
        k = np.arange(1, m + 1)

        def res(v):
            x = v[0::2] + 1j * v[1::2]
            rr = np.abs(x) + 1e-300
            lf = nc.log_f_direct(n, H, rr)[:, 1:]
            M = lf.max(axis=0)
            wgt = np.exp(lf - M[None, :])
            E = (wgt * np.exp(1j * np.outer(np.angle(x), k))).sum(axis=0) / wgt.sum(axis=0)
            return np.concatenate([E.real, E.imag])
        conv = poly = 0; starts = 150
        for s in range(starts):
            x0 = np.sqrt(1 + H) * np.exp(rng.uniform(-1.5, 1.5, n)) * np.exp(1j * rng.uniform(0, 2 * np.pi, n))
            v0 = np.column_stack([x0.real, x0.imag]).ravel()
            sol = least_squares(res, v0, method='trf', xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=500)
            if np.abs(sol.fun).max() < 1e-10:
                conv += 1
                x = sol.x[0::2] + 1j * sol.x[1::2]
                rr = np.abs(x); a = np.sort(np.angle(x)); gaps = np.diff(np.concatenate([a, [a[0] + 2 * np.pi]]))
                poly += ((rr.max() - rr.min()) / rr.max() < 1e-6) and (np.abs(gaps - 2 * np.pi / n).max() < 1e-6)
        print(f"  (E6) n={n}, H = H_0(n) = {H:.5f}: {starts} starts, {conv} converged, {poly} regular n-gons")
        ok &= conv == poly and conv > 0
    return ok


if __name__ == "__main__":
    results = []
    for name, fn in (("E1", E1), ("E2", E2), ("E3", E3), ("E4", E4), ("E5", E5), ("E6", E6)):
        tt = time.time()
        r = fn()
        results.append((name, r))
        print(f"       [{name} done in {time.time() - tt:.1f}s]")
    print("RESULT:", ", ".join(f"{a}: {'ok' if b else 'FAIL'}" for a, b in results), f" [total {time.time() - t0:.1f}s]")
