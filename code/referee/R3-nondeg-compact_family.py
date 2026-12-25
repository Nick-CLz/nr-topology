"""Referee R3-nondeg-compact -- script 2: the family (eq:Ffamily), homogeneity, normalisation (eq:normalise),
the chart at delta = infinity (G_k), the three boundary systems, admissibility of the profiles.

PART S (exact, sympy, n = 2..9): polynomial identities, with a and conj(a) treated as independent symbols
(|a|^2 = a*abar), for the one-point summand   phi_k(a; kappa, delta) = a^k sum_b gamma_{k,b} kappa^b |a|^2b (delta+|a|^2)^(m-2b-k):
  S1  coefficient of z^(-k) in (H + |z - x|^2)^m restricted to |z| = 1, i.e. in (H+1+x xbar - xbar z - x/z)^m,
      equals (-1)^k phi_k(x; 1, H+1)             [so F(x;1,H+1) = 0  <=>  f_x constant on the unit circle]
  S2  homogeneity  phi_k(lam a; lam^2 kappa, lam^2 delta) = lam^(2m-k) phi_k(a; kappa, delta)
  S3  G-chart      psi_k(a; eps, eta) = eta^(m-k) phi_k(a; eps/eta, 1/eta)
  S4  boundary systems  phi_k(a;0,0), phi_k(a;0,delta), psi_k(a;eps,0)
  S5  profiles: g_k(t) = sum_b gamma_{k,b} kappa^b t^b (delta+t)^(m-2b-k) and its G-analogue have only
      nonnegative coefficients as polynomials in (t, kappa, delta) resp. (t, eps, eta); the b = 0 part is
      binom(m,k) (delta+t)^(m-k) resp. binom(m,k) (1+eta t)^(m-k)  (positivity on t > 0 on the closed rectangle).
PART N (float64, uses the trusted helper code/nrcore.py):
  N1  E_k(x) from nrcore.log_f_direct  ==  F_k(x; 1, H+1)   (direct implementation of eq:Ffamily)
  N2  E_k(x) from nrcore.log_h + nrcore.Ymap (f_k = r^m h_k(Y_H(r)))  ==  F_k(x; 1, H+1)
  N3  nrcore.E_residuals(x, H) == F_k(x;1,H+1) / sum_j f_k(|x_j|)
  N4  DFT of f_x on the unit circle: coefficient of e^{-ik phi} == (-1)^k F_k(x;1,H+1)   (this one in 50-digit
      mpmath arithmetic: in float64 the high-order coefficients drown in the rounding error of the mean for large H)
  N5  eq:normalise: F_k(x;1,H+1) == ||x||^(2m-k) F_k(a; eps*delta, delta), a = x/||x||, eps = 1/(1+H), delta = (1+H)/||x||^2
  N6  (x,H) -> (a,eps,delta) -> (x,H) round trip (homeomorphism onto S x (0,1] x (0,inf))
  N7  G_k(a;eps,eta) == eta^(m-k) F_k(a; eps/eta, 1/eta) and G(a;eps,eta) -> binom(m,k) p_k(a) as eta -> 0
  N8  configurations with some x_j = 0 (the family is a polynomial; nrcore needs nonzero entries, so the zero
      points are simply dropped there)
Run time: well under a minute.
"""
import os
import sys
from math import comb, factorial

import mpmath as mp
import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..'))
import nrcore as nc  # noqa: E402


def gamma(m, k, b):
    return factorial(m) // (factorial(b) * factorial(b + k) * factorial(m - 2 * b - k))


# ----------------------------------------------------------------------------------------------------------
# float implementations of eq:Ffamily and of G
# ----------------------------------------------------------------------------------------------------------
def F_family(a, kappa, delta):
    a = np.asarray(a, complex); n = len(a); m = n - 1
    t = np.abs(a) ** 2
    out = np.zeros(m, complex)
    for k in range(1, m + 1):
        s = np.zeros(n)
        for b in range((m - k) // 2 + 1):
            s = s + gamma(m, k, b) * kappa ** b * t ** b * (delta + t) ** (m - 2 * b - k)
        out[k - 1] = (a ** k * s).sum()
    return out


def G_family(a, eps, eta):
    a = np.asarray(a, complex); n = len(a); m = n - 1
    t = np.abs(a) ** 2
    out = np.zeros(m, complex)
    for k in range(1, m + 1):
        s = np.zeros(n)
        for b in range((m - k) // 2 + 1):
            s = s + gamma(m, k, b) * (eps * eta) ** b * t ** b * (1 + eta * t) ** (m - 2 * b - k)
        out[k - 1] = (a ** k * s).sum()
    return out


def dft_check_mp(x, H):
    """max_k |(-1)^k c_{-k}[f_x] - F_k(x;1,H+1)| / sum_j f_k(r_j), computed with 50 digits.
    f_x is a trigonometric polynomial of degree m, so the N-point DFT with N = 2m+3 is exact."""
    mp.mp.dps = 50
    n = len(x); m = n - 1
    xs = [mp.mpc(complex(v).real, complex(v).imag) for v in x]
    Hm = mp.mpf(float(H))
    N = 2 * m + 3
    zs = [mp.exp(2 * mp.pi * mp.mpc(0, 1) * p / N) for p in range(N)]
    fx = [mp.fsum((Hm + abs(zp - xj) ** 2) ** m for xj in xs) for zp in zs]
    worst = mp.mpf(0)
    for k in range(1, m + 1):
        c_minus_k = mp.fsum(fx[p] * zs[p] ** k for p in range(N)) / N        # coefficient of e^{-ik phi}
        Fk = mp.mpc(0); sc = mp.mpf(0)
        for xj in xs:
            t = abs(xj) ** 2
            g = mp.fsum(gamma(m, k, b) * t ** b * (Hm + 1 + t) ** (m - 2 * b - k) for b in range((m - k) // 2 + 1))
            Fk += xj ** k * g; sc += abs(xj) ** k * g
        worst = max(worst, abs((-1) ** k * c_minus_k - Fk) / sc)
    return float(worst)


def part_symbolic():
    print("== PART S: exact polynomial identities (sympy), n = 2..9 ==")
    a, ab, kap, dl, lam, eps, eta, H, z, t = sp.symbols('a abar kappa delta lambda epsilon eta H z t')
    all_ok = True
    for n in range(2, 10):
        m = n - 1
        res = []
        # S1: Laurent expansion of (H + |z-x|^2)^m on |z| = 1
        base = sp.expand((H + 1 + a * ab - ab * z - a / z) ** m * z ** m)       # polynomial in z, degree 2m
        pz = sp.Poly(base, z)
        ok1 = True
        for k in range(1, m + 1):
            phi = a ** k * sum(gamma(m, k, b) * kap ** b * (a * ab) ** b * (dl + a * ab) ** (m - 2 * b - k)
                               for b in range((m - k) // 2 + 1))
            coeff = pz.coeff_monomial(z ** (m - k))                              # coefficient of z^(-k)
            ok1 &= sp.expand(coeff - (-1) ** k * phi.subs({kap: 1, dl: H + 1})) == 0
        res.append(ok1)
        ok2 = ok3 = ok4 = ok5 = True
        for k in range(1, m + 1):
            phi = a ** k * sum(gamma(m, k, b) * kap ** b * (a * ab) ** b * (dl + a * ab) ** (m - 2 * b - k)
                               for b in range((m - k) // 2 + 1))
            psi = a ** k * sum(gamma(m, k, b) * (eps * eta) ** b * (a * ab) ** b * (1 + eta * a * ab) ** (m - 2 * b - k)
                               for b in range((m - k) // 2 + 1))
            # S2 homogeneity
            lhs = phi.subs({a: lam * a, ab: lam * ab, kap: lam ** 2 * kap, dl: lam ** 2 * dl}, simultaneous=True)
            ok2 &= sp.expand(lhs - lam ** (2 * m - k) * phi) == 0
            # S3 G-chart
            rhs = eta ** (m - k) * phi.subs({kap: eps / eta, dl: 1 / eta}, simultaneous=True)
            ok3 &= sp.simplify(sp.expand(psi) - sp.expand(sp.together(rhs))) == 0
            # S4 boundary systems
            ok4 &= sp.expand(phi.subs({kap: 0, dl: 0}) - comb(m, k) * a ** k * (a * ab) ** (m - k)) == 0
            ok4 &= sp.expand(phi.subs({kap: 0}) - comb(m, k) * a ** k * (dl + a * ab) ** (m - k)) == 0
            ok4 &= sp.expand(psi.subs({eta: 0}) - comb(m, k) * a ** k) == 0
            # S5 profile coefficients
            g = sum(gamma(m, k, b) * kap ** b * t ** b * (dl + t) ** (m - 2 * b - k) for b in range((m - k) // 2 + 1))
            gG = sum(gamma(m, k, b) * (eps * eta) ** b * t ** b * (1 + eta * t) ** (m - 2 * b - k)
                     for b in range((m - k) // 2 + 1))
            ok5 &= all(c >= 0 for c in sp.Poly(sp.expand(g), t, kap, dl).coeffs())
            ok5 &= all(c >= 0 for c in sp.Poly(sp.expand(gG), t, eps, eta).coeffs())
            ok5 &= sp.expand(g.subs(kap, 0) - comb(m, k) * (dl + t) ** (m - k)) == 0
            ok5 &= sp.expand(gG.subs(eps, 0) - comb(m, k) * (1 + eta * t) ** (m - k)) == 0
            ok5 &= gamma(m, k, 0) == comb(m, k) and gamma(m, m, 0) == 1
        res += [ok2, ok3, ok4, ok5]
        all_ok &= all(res)
        print(f"   n={n}: S1 Laurent coefficient {res[0]} | S2 homogeneity {res[1]} | S3 G-chart {res[2]} | "
              f"S4 boundary systems {res[3]} | S5 profiles {res[4]}")
    print("   RESULT PART S:", "all exact identities hold" if all_ok else "SOME IDENTITY FAILED")
    return all_ok


def part_numeric():
    print("== PART N: float64 checks against code/nrcore.py ==")
    rng = np.random.default_rng(7)
    w1 = w2 = w3 = w4 = w5 = w6 = w7 = 0.0
    cnt = 0
    for n in range(2, 13):
        m = n - 1
        k = np.arange(1, m + 1)
        for H in (0.0, 1e-3, 0.37, 1.0, 5.5, 60.0, 1e3):
            for _ in range(6):
                r = np.exp(rng.uniform(-1.5, 1.5, n)) * np.sqrt(1 + H) ** rng.uniform(0, 1)
                th = rng.uniform(0, 2 * np.pi, n)
                x = r * np.exp(1j * th)
                Fv = F_family(x, 1.0, H + 1.0)
                # N1
                lf = nc.log_f_direct(n, H, r)                       # (n, m+1)
                E1 = (np.exp(lf[:, 1:]) * np.exp(1j * np.outer(th, k))).sum(axis=0)
                scale = np.exp(lf[:, 1:]).sum(axis=0)
                w1 = max(w1, np.abs(E1 - Fv).max() if False else (np.abs(E1 - Fv) / scale).max())
                # N2
                lh = nc.log_h(n, nc.Ymap(H, r)) + m * np.log(r)[:, None]
                E2 = (np.exp(lh[:, 1:]) * np.exp(1j * np.outer(th, k))).sum(axis=0)
                w2 = max(w2, (np.abs(E2 - Fv) / scale).max())
                # N3
                w3 = max(w3, np.abs(nc.E_residuals(x, H) - Fv / scale).max())
                # N4: DFT of f_x on the circle, in 50-digit arithmetic (in float64 the coefficients of high order
                #     are far below the rounding error of the mean of f_x when H is large)
                if n <= 9 and cnt % 3 == 0:
                    w4 = max(w4, dft_check_mp(x, H))
                # N5 / N6
                nx = np.linalg.norm(x); a = x / nx; eps = 1 / (1 + H); dl = (1 + H) / nx ** 2
                Fa = F_family(a, eps * dl, dl)
                w5 = max(w5, (np.abs(Fv - nx ** (2 * m - k) * Fa) / scale).max())
                x_back = a / np.sqrt(eps * dl); H_back = 1 / eps - 1
                w6 = max(w6, np.abs(x_back - x).max() / nx, abs(H_back - H) / (1 + H))
                assert abs(np.linalg.norm(a) - 1) < 1e-12 and 0 < eps <= 1 and dl > 0
                # N7
                et = 1 / dl
                Gv = G_family(a, eps, et)
                w7 = max(w7, (np.abs(Gv - et ** (m - k) * Fa) / (np.abs(Gv) + 1e-300)).max()
                         if np.all(np.abs(Gv) > 1e-8) else 0.0)
                cnt += 1
    print(f"   {cnt} random configurations, n = 2..12, H in [0, 1000]:")
    print(f"   N1 max |E_k(nrcore.log_f_direct) - F_k(x;1,H+1)| / sum_j f_k(r_j)   = {w1:.2e}")
    print(f"   N2 max |E_k(nrcore.log_h, Ymap)  - F_k(x;1,H+1)| / sum_j f_k(r_j)   = {w2:.2e}")
    print(f"   N3 max |nrcore.E_residuals - F_k/sum_j f_k|                         = {w3:.2e}")
    print(f"   N4 max |(-1)^k c_(-k)[f_x] - F_k(x;1,H+1)| / sum_j f_k(r_j)  (50 digits, n<=9, every 3rd sample) = {w4:.2e}")
    print(f"   N5 max |F_k(x;1,H+1) - ||x||^(2m-k) F_k(a;eps*delta,delta)| / scale = {w5:.2e}")
    print(f"   N6 max round-trip error of (x,H) -> (a,eps,delta) -> (x,H)          = {w6:.2e}")
    print(f"   N7 max rel. error of G_k(a;eps,eta) = eta^(m-k) F_k(a;eps/eta,1/eta) = {w7:.2e}")
    ok = max(w1, w2, w3, w4, w5, w6, w7) < 1e-9

    # N7b: G(a; eps, eta) -> binom(m,k) p_k(a) as eta -> 0 (continuity of the chart at delta = infinity)
    n = 6; m = 5
    a = rng.normal(size=n) + 1j * rng.normal(size=n); a /= np.linalg.norm(a)
    pk = np.array([comb(m, kk) * (a ** kk).sum() for kk in range(1, m + 1)])
    errs = [np.abs(G_family(a, 0.7, et) - pk).max() for et in (1e-2, 1e-4, 1e-6, 0.0)]
    print(f"   N7b n=6: |G(a;0.7,eta) - binom(m,k) p_k(a)| for eta = 1e-2, 1e-4, 1e-6, 0: "
          + ", ".join(f"{e:.1e}" for e in errs))
    ok &= errs[-1] < 1e-14 and errs[2] < 1e-4
    # the same statement in the F-chart: F_k(a; eps*delta, delta) / delta^(m-k) -> binom(m,k) p_k(a) as delta -> inf
    errs = [np.abs(F_family(a, 0.7 * dl, dl) / dl ** (m - np.arange(1, m + 1)) - pk).max() for dl in (1e2, 1e4, 1e6)]
    print(f"        |F(a;0.7 delta,delta)/delta^(m-k) - binom(m,k) p_k(a)| for delta = 1e2, 1e4, 1e6: "
          + ", ".join(f"{e:.1e}" for e in errs))

    # N8: zero points
    w8 = 0.0
    for n in (3, 4, 6, 9):
        m = n - 1; k = np.arange(1, m + 1)
        for H in (0.0, 2.0):
            x = np.exp(rng.uniform(-1, 1, n) + 1j * rng.uniform(0, 6.28, n))
            nz = rng.integers(1, n)                 # number of zero points, at least one nonzero point stays
            x[:nz] = 0
            Fv = F_family(x, 1.0, H + 1.0)
            xs = x[nz:]
            # nrcore with the zero points dropped: f_k(0) = 0 for k >= 1, but the exponent m must stay n-1
            lf = nc.log_f_direct(n, H, np.abs(xs))
            E = (np.exp(lf[:, 1:]) * np.exp(1j * np.outer(np.angle(xs), k))).sum(axis=0)
            w8 = max(w8, (np.abs(E - Fv) / np.exp(lf[:, 1:]).sum(axis=0)).max())
    print(f"   N8 configurations with zero points: max rel. error = {w8:.2e}")
    ok &= w8 < 1e-10
    print("   RESULT PART N:", "all float checks passed" if ok else "SOME CHECK FAILED")
    return ok


if __name__ == '__main__':
    ok_s = part_symbolic()
    ok_n = part_numeric()
    sys.exit(0 if (ok_s and ok_n) else 1)
