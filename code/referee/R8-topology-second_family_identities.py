"""R8-topology-second_family_identities.py

EXACT (sympy, polynomial identities) checks of the algebra behind the two-parameter compactification of
paper/main.tex, Section 7.2 (eq:Ffamily, eq:normalise, the function G, the three sides), for n = 2..8,
plus two float cross-checks against the trusted helper code/nrcore.py.

All identities are term-wise in the point index j, so they are checked for the one-point summand
  a^k g_k(t; kappa, delta),  t = |a|^2,  g_k = sum_b gamma_{k,b} kappa^b t^b (delta+t)^(m-2b-k).

Items (1)-(6) concern the F/G charts of the 939-line version of the paper; items (7), (8) concern the single
polynomial family Phi(a; eps, s) on the square [0,1]^2 which the revised (1137-line) version uses instead
(eq:Phifamily, eq:PhiF, eq:normalise2, the three sides, and the identity used in the proof of lem:rank).
"""
import os, sys, importlib.util
import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..'))
import nrcore  # trusted helper

spec = importlib.util.spec_from_file_location('r8common', os.path.join(HERE, 'R8-topology-second_common.py'))
C = importlib.util.module_from_spec(spec); spec.loader.exec_module(C)

t, kap, dl, eps, eta, lam, H, r, w = sp.symbols('t kappa delta epsilon eta lambda H r w', positive=True)
ok_all = True


def g_F(m, k, kappa, delta, tt):
    return sum(C.gam(m, k, b) * kappa ** b * tt ** b * (delta + tt) ** (m - 2 * b - k) for b in range((m - k) // 2 + 1))


def g_G(m, k, e, et, tt):
    return sum(C.gam(m, k, b) * (e * et) ** b * tt ** b * (1 + et * tt) ** (m - 2 * b - k) for b in range((m - k) // 2 + 1))


for n in range(2, 9):
    m = n - 1
    res = {}
    # (1) eq:fk: coefficient of w^k in (H+1+r^2 + r(w+1/w))^m  ==  r^k g_k(r^2; 1, H+1)
    expr = sp.expand((H + 1 + r ** 2 + r * (w + 1 / w)) ** m * w ** m)   # polynomial in w
    pol = sp.Poly(expr, w)
    c1 = True
    for k in range(1, m + 1):
        coeff = pol.coeff_monomial(w ** (m + k))
        c1 &= sp.expand(coeff - r ** k * g_F(m, k, 1, H + 1, r ** 2)) == 0
    res['fourier coefficient = F(x;1,H+1) summand'] = c1
    # (2) scaling F_k(lam a; lam^2 kappa, lam^2 delta) = lam^(2m-k) F_k(a; kappa, delta)
    c2 = all(sp.expand(lam ** k * g_F(m, k, lam ** 2 * kap, lam ** 2 * dl, lam ** 2 * t) - lam ** (2 * m - k) * g_F(m, k, kap, dl, t)) == 0
             for k in range(1, m + 1))
    res['scaling law'] = c2
    # (3) G_k(a; eps, eta) = eta^(m-k) F_k(a; eps/eta, 1/eta)
    c3 = all(sp.simplify(g_G(m, k, eps, eta, t) - eta ** (m - k) * g_F(m, k, eps / eta, 1 / eta, t)) == 0 for k in range(1, m + 1))
    res['G = eta^(m-k) F(eps/eta, 1/eta)'] = c3
    # (3') hence F_k(a; eps*delta, delta) = delta^(m-k) G_k(a; eps, 1/delta)
    c3b = all(sp.simplify(g_F(m, k, eps * dl, dl, t) - dl ** (m - k) * g_G(m, k, eps, 1 / dl, t)) == 0 for k in range(1, m + 1))
    res['F(eps*delta,delta) = delta^(m-k) G(eps,1/delta)'] = c3b
    # (4) the three sides
    c4 = all(sp.expand(g_F(m, k, 0, 0, t) - sp.binomial(m, k) * t ** (m - k)) == 0 and
             sp.expand(g_F(m, k, 0, dl, t) - sp.binomial(m, k) * (dl + t) ** (m - k)) == 0 and
             sp.expand(g_F(m, k, eps * 0, 0, t) - sp.binomial(m, k) * t ** (m - k)) == 0 and
             sp.expand(g_G(m, k, eps, 0, t) - sp.binomial(m, k)) == 0 for k in range(1, m + 1))
    res['three sides: S_inf, S_delta, power sums'] = c4
    # (5) profiles have nonnegative coefficients (as polynomials in t, kappa, delta resp. t, eps, eta) and the
    #     b = 0 term gamma_{k,0} (delta+t)^(m-k) resp. gamma_{k,0}(1+eta t)^(m-k) is present: positivity on t>0
    c5 = True
    for k in range(1, m + 1):
        pF = sp.Poly(sp.expand(g_F(m, k, kap, dl, t)), t, kap, dl)
        pG = sp.Poly(sp.expand(g_G(m, k, eps, eta, t)), t, eps, eta)
        c5 &= all(c > 0 for c in pF.coeffs()) and all(c > 0 for c in pG.coeffs())
        c5 &= pF.coeff_monomial(t ** (m - k)) == sp.binomial(m, k)          # survives kappa = delta = 0
        c5 &= pG.coeff_monomial(1) == sp.binomial(m, k)                     # survives eta = 0
    res['profiles: positive coefficients, positive on t>0 on the closed rectangle'] = c5
    # (6) regular n-gons are zeros for ALL real parameters (needed in lem:local with Lambda = R^2):
    #     F_k(lam x*) = lam^k R^k g_k(|lam|^2 R^2) sum_j omega^{jk}, and sum_j omega^{jk} = 0 for 1 <= k <= m.
    #     Exact check: the polynomial sum_j X^{(jk mod n)} is divisible by the n-th cyclotomic polynomial.
    X = sp.Symbol('X')
    cyc = sp.cyclotomic_poly(n, X)
    c6 = all(sp.rem(sum(X ** ((j * k) % n) for j in range(n)), cyc, X) == 0 for k in range(1, m + 1))
    res['sum_j omega^{jk} = 0, 1<=k<=m'] = c6
    # (7) referee's suggestion: ONE polynomial family over the compact square (eps, s) in [0,1]^2, s = delta/(1+delta):
    #     (1+delta)^-(m-k) g_k(t; eps*delta, delta) = sum_b gamma eps^b [s(1-s)]^b t^b [s + (1-s) t]^(m-2b-k)
    s_ = sp.Symbol('s', positive=True)
    c7 = True
    for k in range(1, m + 1):
        ghat = sum(C.gam(m, k, b) * eps ** b * (s_ * (1 - s_)) ** b * t ** b * (s_ + (1 - s_) * t) ** (m - 2 * b - k)
                   for b in range((m - k) // 2 + 1))
        lhs = (1 + dl) ** (-(m - k)) * g_F(m, k, eps * dl, dl, t)
        c7 &= sp.simplify(lhs - ghat.subs(s_, dl / (1 + dl))) == 0
        c7 &= sp.expand(ghat.subs(s_, 0) - sp.binomial(m, k) * t ** (m - k)) == 0      # S_inf at s = 0
        c7 &= sp.expand(ghat.subs(s_, 1) - sp.binomial(m, k)) == 0                     # power sums at s = 1
    res['normalised family is polynomial in (eps, s) on [0,1]^2'] = c7
    # (8) the revised paper's family Phi (eq:Phifamily): side eps = 0 is S_alpha with alpha = s/(1-s) up to
    #     (1-s)^(m-k); coefficients in t are polynomials in eps, s, u = 1-s with positive coefficients and the
    #     b = 0 term gamma_{k,0}(s + u t)^(m-k) is present; and the identity in the proof of lem:rank,
    #     E_k(rho a'; H) = rho^(2m-k) (1+delta)^(m-k) Phi_k(a'; eps, s),  eps = 1/(1+H), delta = (1+H)/rho^2,
    #     s = delta/(1+delta), for ALL a' (not only on the sphere).
    u_, rho = sp.symbols('u rho', positive=True)
    c8 = True
    for k in range(1, m + 1):
        ghat = lambda e_, s__, one_minus_s, tt: sum(C.gam(m, k, b) * e_ ** b * (s__ * one_minus_s) ** b * tt ** b
                                                    * (s__ + one_minus_s * tt) ** (m - 2 * b - k)
                                                    for b in range((m - k) // 2 + 1))
        c8 &= sp.expand(ghat(0, s_, 1 - s_, t) - sp.binomial(m, k) * (s_ + (1 - s_) * t) ** (m - k)) == 0
        al = sp.Symbol('alpha', positive=True)
        c8 &= sp.simplify(ghat(0, al / (1 + al), 1 / (1 + al), t) - sp.binomial(m, k) * (1 + al) ** (-(m - k)) * (al + t) ** (m - k)) == 0
        pP = sp.Poly(sp.expand(ghat(eps, s_, u_, t)), t, eps, s_, u_)
        c8 &= all(c > 0 for c in pP.coeffs())
        c8 &= sp.expand(ghat(eps, s_, u_, t).subs(eps, 0) - sp.binomial(m, k) * (s_ + u_ * t) ** (m - k)) == 0
        dd = (1 + H) / rho ** 2
        lhs = rho ** k * g_F(m, k, 1, H + 1, rho ** 2 * t)
        rhs = rho ** (2 * m - k) * (1 + dd) ** (m - k) * ghat(1 / (1 + H), dd / (1 + dd), 1 / (1 + dd), t)
        c8 &= sp.simplify(lhs - rhs) == 0
    res['Phi family: side eps=0 = S_alpha, positive coefficients, lem:rank identity'] = c8
    for name, val in res.items():
        ok_all &= bool(val)
    print(f"n={n}: " + "; ".join(f"{name}: {'OK' if val else 'FAIL'}" for name, val in res.items()))

# ---- float cross-checks -------------------------------------------------------------------------------
rng = np.random.default_rng(12345)
worst_fft = 0.0; worst_core = 0.0; worst_norm = 0.0; worst_homeo = 0.0
for n in range(2, 9):
    m = n - 1
    for trial in range(40):
        Hh = float(rng.choice([0.0, 0.3, 2.0, 17.0]))
        x = (rng.normal(size=n) + 1j * rng.normal(size=n)) * rng.choice([0.2, 1.0, 3.0])
        if trial % 5 == 0:
            x[0] = 0.0                       # a point at the origin
        if trial % 7 == 0 and n >= 3:
            x[1] = x[2]                      # a repeated point
        if np.linalg.norm(x) == 0:
            continue
        Fx = C.section(x, C.profile_F(m, 1.0, Hh + 1.0))
        # (a) against the Fourier coefficients of f_x on the unit circle: coefficient of e^{-ik phi} is (-1)^k E_k
        N = 256
        phi = 2 * np.pi * np.arange(N) / N
        z = np.exp(1j * phi)
        fx = ((Hh + np.abs(z[:, None] - x[None, :]) ** 2) ** m).sum(axis=1)
        coef = np.fft.fft(fx) / N            # coef[p] = coefficient of e^{+i p phi}
        scale = np.abs(fx).max()
        for k in range(1, m + 1):
            worst_fft = max(worst_fft, abs(coef[(-k) % N] - (-1) ** k * Fx[k - 1]) / scale)
        # (b) against nrcore.E_residuals (needs nonzero entries)
        if np.all(np.abs(x) > 0):
            lf = nrcore.log_f_direct(n, Hh, np.abs(x))[:, 1:]
            scale_k = np.exp(lf).sum(axis=0)
            worst_core = max(worst_core, np.abs(Fx / scale_k - nrcore.E_residuals(x, Hh)).max())
        # (c) eq:normalise: F(x;1,H+1) = ||x||^(2m-k) F(a; eps*delta, delta)
        nx = np.linalg.norm(x); a = x / nx; e = 1 / (1 + Hh); d = (1 + Hh) / nx ** 2
        Fa = C.section(a, C.profile_F(m, e * d, d))
        k = np.arange(1, m + 1)
        worst_norm = max(worst_norm, np.abs(Fx - nx ** (2 * m - k) * Fa).max() / np.abs(Fx).max())
        # (d) homeomorphism round trip (x,H) -> (a,eps,delta) -> (x,H)
        xb = a / np.sqrt(e * d); Hb = 1 / e - 1
        worst_homeo = max(worst_homeo, np.abs(xb - x).max() + abs(Hb - Hh))
        # (e) eq:normalise2 of the revised paper: s = (1+H)/(1+H+||x||^2), inverse x = sqrt((1-s)/(eps s)) a
        ss = (1 + Hh) / (1 + Hh + nx ** 2)
        worst_homeo = max(worst_homeo, abs(ss - d / (1 + d)) + np.abs(np.sqrt((1 - ss) / (e * ss)) * a - x).max())
print(f"float: max |FFT coeff - (-1)^k F_k(x;1,H+1)| / max f      = {worst_fft:.2e}")
print(f"float: max |F_k/scale_k - nrcore.E_residuals|              = {worst_core:.2e}")
print(f"float: max rel. error in eq:normalise                      = {worst_norm:.2e}")
print(f"float: max round-trip error of the homeomorphisms (delta and s forms) = {worst_homeo:.2e}")
ok_all &= worst_fft < 1e-10 and worst_core < 1e-10 and worst_norm < 1e-10 and worst_homeo < 1e-10
print("ALL OK" if ok_all else "SOME CHECK FAILED")
