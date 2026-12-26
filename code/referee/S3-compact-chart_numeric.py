#!/usr/bin/env python3
"""
S3-compact-chart_numeric.py -- referee S3-compact-chart: NUMERICAL checks of eq:Epoly, eq:PhiF, eq:normalise,
eq:normalise2 and of the chart (x,H) -> (a,eps,s), using the trusted helper code/nrcore.py for E_k.

 (N1) float64: E_k(x;H) computed from nrcore.log_f_direct  versus
        F_k(x;1,H+1)                                         (eq:Epoly)
        ||x||^{2m-k} F_k(a; eps*delta, delta)                (eq:normalise)
        ||x||^{2m-k} (1+delta)^{m-k} Phi_k(a; eps, s)        (eq:PhiF + eq:normalise2)
      and nrcore.E_residuals versus the same normalised quantity computed from Phi.
 (N2) the coefficient of e^{-ik phi} of f_x on the unit circle equals (-1)^k E_k (lem:fourier):
      float64 FFT (error measured against max|f_x|, the scale at which an FFT is accurate) and an exact
      N-point DFT in 50-digit mpmath (error measured against sum_j f_k(|x_j|)).
 (N3) mpmath, 220 digits: E_k from the INTEGRAL definition eq:fk (exact trapezoid rule for a trigonometric
      polynomial) versus the three expressions above; includes points at the origin, repeated points,
      H = 0, huge H, tiny and huge norms.  (220 digits because the integral loses up to about
      k*log10((H+1+r^2)/r) digits by cancellation; with 50 digits the extreme cases r ~ 1e-6, H = 1e8 are
      pure rounding noise -- this is a property of the quadrature, not of the identities.)
 (N4) the chart, 50-digit mpmath: round trip (x,H) -> (a,eps,s) -> (x,H); ranges eps in (0,1], s in (0,1);
      ||x||/sqrt(1+H) = sqrt((1-s)/s) and its monotonicity (direction of the inequalities for c_n, C_n).
      (In float64 the round trip loses digits through 1-s when s is close to 1; hence mpmath.)
 (N5) polygons are zeros of Phi(.;eps,s) for ALL real (eps,s) (also outside Q), and Phi(0;eps,s) = 0.
Float-only checks are labelled 'float'; the mpmath ones state their precision.
"""
import os
import sys
import math
import time
import numpy as np
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..'))
import nrcore  # noqa: E402

FAILS = []


def gam(m, k, b):
    return math.factorial(m) // (math.factorial(b) * math.factorial(b + k) * math.factorial(m - 2 * b - k))


def F_family(a, kap, dlt, one=1.0):
    """F_k(a; kappa, delta), k = 1..m   (eq:Ffamily); works for numpy complex arrays and for mpmath lists"""
    n = len(a)
    m = n - 1
    out = []
    for k in range(1, m + 1):
        tot = 0 * one
        for aj in a:
            t = (aj.real**2 + aj.imag**2) if not isinstance(aj, mp.mpc) else (mp.re(aj)**2 + mp.im(aj)**2)
            inner = 0 * one
            for b in range((m - k) // 2 + 1):
                inner += gam(m, k, b) * kap**b * t**b * (dlt + t)**(m - 2 * b - k)
            tot += aj**k * inner
        out.append(tot)
    return out


def Phi_family(a, e, s, one=1.0):
    """Phi_k(a; eps, s), k = 1..m   (eq:Phifamily)"""
    n = len(a)
    m = n - 1
    out = []
    for k in range(1, m + 1):
        tot = 0 * one
        for aj in a:
            t = (aj.real**2 + aj.imag**2) if not isinstance(aj, mp.mpc) else (mp.re(aj)**2 + mp.im(aj)**2)
            inner = 0 * one
            for b in range((m - k) // 2 + 1):
                inner += gam(m, k, b) * e**b * (s * (1 - s))**b * t**b * (s + (1 - s) * t)**(m - 2 * b - k)
            tot += aj**k * inner
        out.append(tot)
    return out


def E_nrcore(x, H):
    """E_k(x;H), k = 1..m, from nrcore.log_f_direct (needs nonzero points)"""
    x = np.asarray(x, complex)
    n = len(x)
    lf = nrcore.log_f_direct(n, H, np.abs(x))          # (n, m+1): log f_k(r_j)
    k = np.arange(1, n)
    return (np.exp(lf[:, 1:]) * np.exp(1j * np.outer(np.angle(x), k))).sum(axis=0)


def relerr(u, v):
    u = np.asarray(u, complex)
    v = np.asarray(v, complex)
    sc = np.maximum(np.abs(u), np.abs(v))
    sc = np.where(sc == 0, 1.0, sc)
    return float(np.max(np.abs(u - v) / sc))


def n1_float(rng):
    worst = dict(Epoly=0.0, normalise=0.0, normalise2=0.0, resid=0.0)
    cnt = 0
    for n in (3, 4, 5, 6, 7, 10, 19):
        m = n - 1
        for H in (0.0, 0.3, 5.0, 100.0, 1e4):
            for scale in (0.05, 0.5, 1.0, 3.0, 40.0):
                for _ in range(6):
                    x = scale * (rng.normal(size=n) + 1j * rng.normal(size=n))
                    E = E_nrcore(x, H)
                    # relative errors are measured against sum_j f_k(|x_j|) (the natural scale of E_k):
                    lf = nrcore.log_f_direct(n, H, np.abs(x))
                    scl = np.exp(lf[:, 1:]).sum(axis=0)
                    nx = np.linalg.norm(x)
                    a = x / nx
                    e = 1.0 / (1.0 + H)
                    d = (1.0 + H) / nx**2
                    s = (1.0 + H) / (1.0 + H + nx**2)
                    k = np.arange(1, n)
                    F0 = np.array(F_family(x, 1.0, H + 1.0))
                    F1 = nx**(2 * m - k) * np.array(F_family(a, e * d, d))
                    F2 = nx**(2 * m - k) * (1 + d)**(m - k) * np.array(Phi_family(a, e, s))
                    worst['Epoly'] = max(worst['Epoly'], float(np.max(np.abs(E - F0) / scl)))
                    worst['normalise'] = max(worst['normalise'], float(np.max(np.abs(E - F1) / scl)))
                    worst['normalise2'] = max(worst['normalise2'], float(np.max(np.abs(E - F2) / scl)))
                    # nrcore.E_residuals = E_k / sum_j f_k(|x_j|);  same normalised quantity from Phi:
                    ph = np.array(Phi_family(a, e, s))
                    den = np.array(Phi_family(np.abs(a).astype(complex), e, s)).real   # sum_j |a_j|^k g_k(|a_j|^2)
                    worst['resid'] = max(worst['resid'], float(np.max(np.abs(nrcore.E_residuals(x, H) - ph / den))))
                    cnt += 1
    print(f'(N1) float, {cnt} random (n,H,x): max error relative to sum_j f_k(|x_j|):')
    for kk, v in worst.items():
        print(f'       {kk:11s} {v:.2e}')
        if v > 1e-9:
            FAILS.append('N1 ' + kk)


def n2_fft(rng):
    worst = 0.0
    for n in (3, 4, 5, 6, 7, 9):
        m = n - 1
        for H in (0.0, 0.7, 12.0):
            for _ in range(5):
                x = rng.normal(size=n) + 1j * rng.normal(size=n)
                N = 4 * n
                zz = np.exp(2j * np.pi * np.arange(N) / N)
                f = ((H + np.abs(zz[:, None] - x[None, :])**2)**m).sum(axis=1)
                c = np.fft.fft(f) / N
                E = E_nrcore(x, H)
                k = np.arange(1, n)
                # numpy: c[q] = (1/N) sum_p f(phi_p) e^{-i q phi_p} = coefficient of e^{+i q phi} of f.
                got_minus = c[(-k) % N]          # coefficient of e^{-ik phi}
                got_plus = c[k]                  # coefficient of e^{+ik phi}
                sc = np.max(np.abs(f))
                worst = max(worst, float(np.max(np.abs(got_minus - (-1.0)**k * E)) / sc))
                worst = max(worst, float(np.max(np.abs(got_plus - np.conj((-1.0)**k * E))) / sc))
    print(f'(N2) float FFT: |coeff of e^(-ik phi) of f_x - (-1)^k E_k| / max|f_x|, max = {worst:.2e}')
    if worst > 1e-11:
        FAILS.append('N2 float')
    # 50-digit exact DFT, error against the natural scale sum_j f_k(|x_j|)
    mp.mp.dps = 50
    rng2 = np.random.default_rng(99)
    worst_mp = mp.mpf(0)
    for n in (3, 4, 5, 6, 7):
        m = n - 1
        for H in (mp.mpf(0), mp.mpf('0.7'), mp.mpf(12)):
            xx = [mp.mpc(float(u), float(v)) for u, v in zip(rng2.normal(size=n), rng2.normal(size=n))]
            N = 2 * m + 3
            F0 = F_family(xx, mp.mpf(1), H + 1, mp.mpf(1))        # = E_k by eq:Epoly (checked in N3)
            for k in range(1, m + 1):
                cm = mp.mpc(0)
                for p in range(N):
                    zp = mp.expjpi(mp.mpf(2 * p) / N)
                    fval = sum((H + abs(zp - c)**2)**m for c in xx)
                    cm += fval * zp**k                              # extracts the coefficient of z^{-k}
                cm /= N
                scl = sum(fk_integral(m, k, abs(c), H) for c in xx)
                worst_mp = max(worst_mp, abs(cm - (-1)**k * F0[k - 1]) / scl)
    print(f'     mpmath 50 digits, exact DFT: max relative error {mp.nstr(worst_mp, 3)}')
    if worst_mp > mp.mpf('1e-40'):
        FAILS.append('N2 mp')


def fk_integral(m, k, r, H):
    """f_k(r) from the integral in eq:fk; the N-point rule is exact for N > m + k (trig. polynomial of degree m)."""
    N = 2 * m + 3
    tot = mp.mpf(0)
    for p in range(N):
        psi = 2 * mp.pi * p / N
        tot += (H + 1 + r**2 + 2 * r * mp.cos(psi))**m * mp.cos(k * psi)
    return tot / N


def n3_mp():
    mp.mp.dps = 220
    rng = np.random.default_rng(20261226)
    worst = dict(Epoly=mp.mpf(0), normalise=mp.mpf(0), normalise2=mp.mpf(0))
    cases = 0
    one = mp.mpf(1)
    for n in (3, 4, 5, 6, 7):
        m = n - 1
        configs = []
        for _ in range(4):
            configs.append([mp.mpc(float(u), float(v)) for u, v in zip(rng.normal(size=n), rng.normal(size=n))])
        # edge cases: a point at the origin, a repeated point, all radii equal (not a polygon), tiny / huge norm
        c0 = [mp.mpc(float(u), float(v)) for u, v in zip(rng.normal(size=n), rng.normal(size=n))]
        e1 = list(c0); e1[0] = mp.mpc(0)
        e2 = list(c0); e2[1] = e2[0]
        e3 = [mp.expjpi(2 * mp.mpf(float(th))) for th in rng.uniform(size=n)]
        e4 = [mp.mpf('1e-6') * c for c in c0]
        e5 = [mp.mpf('1e6') * c for c in c0]
        e6 = [mp.mpc(0)] * (n - 1) + [mp.mpc('0.3', '-1.1')]
        configs += [e1, e2, e3, e4, e5, e6]
        for xx in configs:
            for H in (mp.mpf(0), mp.mpf('0.37'), mp.mpf(25), mp.mpf('1e8')):
                nx = mp.sqrt(sum(abs(c)**2 for c in xx))
                a = [c / nx for c in xx]
                e = 1 / (1 + H)
                d = (1 + H) / nx**2
                s = (1 + H) / (1 + H + nx**2)
                assert 0 < e <= 1 and 0 < s < 1
                F0 = F_family(xx, one, H + 1, one)
                F1 = F_family(a, e * d, d, one)
                F2 = Phi_family(a, e, s, one)
                for k in range(1, m + 1):
                    Ek = mp.mpc(0)
                    scl = mp.mpf(0)
                    for c in xx:
                        rj = abs(c)
                        fk = fk_integral(m, k, rj, H)
                        scl += fk
                        if rj != 0:
                            Ek += fk * (c / rj)**k
                    worst['Epoly'] = max(worst['Epoly'], abs(Ek - F0[k - 1]) / scl)
                    worst['normalise'] = max(worst['normalise'], abs(Ek - nx**(2 * m - k) * F1[k - 1]) / scl)
                    worst['normalise2'] = max(worst['normalise2'],
                                              abs(Ek - nx**(2 * m - k) * (1 + d)**(m - k) * F2[k - 1]) / scl)
                cases += 1
    print(f'(N3) mpmath 220 digits, {cases} cases (random + origin + repeated + equal radii + tiny/huge norm, '
          f'H in {{0, 0.37, 25, 1e8}}), E_k from the integral eq:fk:')
    for kk, v in worst.items():
        print(f'       {kk:11s} max relative error {mp.nstr(v, 3)}')
        if v > mp.mpf('1e-100'):
            FAILS.append('N3 ' + kk)
    mp.mp.dps = 50


def n4_chart(rng):
    mp.mp.dps = 50
    worst = mp.mpf(0)
    for _ in range(600):
        n = int(rng.integers(2, 9))
        sc = mp.mpf(10)**mp.mpf(float(rng.uniform(-3, 3)))
        x = [sc * mp.mpc(float(u), float(v)) for u, v in zip(rng.normal(size=n), rng.normal(size=n))]
        H = mp.mpf(0) if rng.uniform() < 0.2 else mp.mpf(10)**mp.mpf(float(rng.uniform(-3, 5)))
        nx = mp.sqrt(sum(abs(c)**2 for c in x))
        a = [c / nx for c in x]
        e = 1 / (1 + H)
        s = (1 + H) / (1 + H + nx**2)
        na = mp.sqrt(sum(abs(c)**2 for c in a))
        if not ((0 < e <= 1) and (0 < s < 1) and abs(na - 1) < mp.mpf('1e-45')):
            FAILS.append('N4 range')
        Hb = 1 / e - 1
        lam = mp.sqrt((1 - s) / (e * s))
        worst = max(worst, abs(Hb - H) / (1 + H), max(abs(lam * ai - xi) for ai, xi in zip(a, x)) / nx)
        worst = max(worst, abs(nx / mp.sqrt(1 + H) - mp.sqrt((1 - s) / s)) / (nx / mp.sqrt(1 + H)))
    print(f'(N4) mpmath 50 digits: chart round trip (x,H)->(a,eps,s)->(x,H) and ||x||/sqrt(1+H) = sqrt((1-s)/s): '
          f'max relative error {mp.nstr(worst, 3)}')
    if worst > mp.mpf('1e-40'):
        FAILS.append('N4')
    ss = np.linspace(1e-6, 1 - 1e-6, 100001)
    q = np.sqrt((1 - ss) / ss)
    dec = bool(np.all(np.diff(q) < 0))
    print(f'       s -> sqrt((1-s)/s) strictly decreasing on (0,1): {dec}   '
          f"(so s <= s'' gives ||x|| >= c_n sqrt(1+H), s >= s' gives ||x|| <= C_n sqrt(1+H))")
    if not dec:
        FAILS.append('N4 monotone')
    print('       eps = 1/(1+H) >= eps_n  <=>  H <= 1/eps_n - 1 = H_n  (eps decreasing in H)')


def n5_polygons(rng):
    worst = 0.0
    for n in range(2, 10):
        for _ in range(40):
            R = 10.0**rng.uniform(-2, 2)
            perm = rng.permutation(n)
            a = R * np.exp(1j * (rng.uniform(0, 2 * np.pi) + 2 * np.pi * perm / n))
            e, s = rng.uniform(-3, 3), rng.uniform(-3, 3)      # ALL real parameters, also outside Q
            ph = np.array(Phi_family(a, e, s))
            scl = np.array(Phi_family(np.abs(a).astype(complex), abs(e), s)).real
            scl = np.maximum(np.abs(scl), R**np.arange(1, n))
            worst = max(worst, float(np.max(np.abs(ph) / (np.abs(scl) + 1e-300))))
        z0 = np.zeros(n, complex)
        if np.max(np.abs(np.array(Phi_family(z0, rng.uniform(-3, 3), rng.uniform(-3, 3))))) != 0:
            FAILS.append('N5 zero config')
    print(f'(N5) float: regular n-gons (any radius, rotation, labelling) in Phi(.;eps,s) for random REAL '
          f'(eps,s) in [-3,3]^2: max normalised residual {worst:.2e};  Phi(0;eps,s) = 0 exactly')
    if worst > 1e-8:
        FAILS.append('N5')


def main():
    t0 = time.time()
    rng = np.random.default_rng(7)
    n1_float(rng)
    n2_fft(rng)
    n3_mp()
    n4_chart(rng)
    n5_polygons(rng)
    print(f'total time {time.time() - t0:.1f}s')
    if FAILS:
        print('FAILED:', FAILS)
        sys.exit(1)
    print('ALL NUMERICAL CHECKS PASSED')


if __name__ == '__main__':
    main()
