"""N4-assembly: the earlier results of the paper that steps 4, 5 use (Lemma lem:ode for p = m and complex kappa), and the
facts about b_e needed for the hypotheses of step 5 (positivity of sigma, analyticity).

1. sympy, m = 1..5, symbolic kappa (so the identities hold for complex kappa, which Remark rem:second needs):
     u'' - 2m coth(y) u' + (m^2 - kappa^2) u = 0,   psi'' = (kappa^2 + m(m+1)/sinh^2 y) psi,  psi = u/sinh^m y,
     u(y; m) = 1  (so b(y; m^2) = 0).
2. sympy, symbolic m and nu: for any solution g of (C^2-4) g'' + (1-2m) C g' + (m^2-nu) g = 0,
     Psi(phi) = g(2 cos phi)/sin^m(phi) satisfies Psi'' = (m(m+1)/sin^2(phi) - nu) Psi,
     Theta(z) = g(2 sqrt z) satisfies z(1-z) Theta'' + (1/2 + (m-1) z) Theta' = (m^2-nu)/4 Theta.
3. numerics: d/dnu b_e(C;nu) < 0 for all real nu < m(m+1) (hence sigma(C;nu) > 0 for nu < m^2, in particular lambda > 0,
   independently of step 7); proof: W = Psi d_nu Psi' - Psi' d_nu Psi has W' = -Psi^2, W(pi/2) = 0, and
   b_e = -cot(phi) (Psi'/Psi + m cot(phi)).  Checked: the identity for d_nu b_e via a quadrature of Psi^2, and the sign on a grid.
4. numerics: sigma(C;0) - 1/2 > 0 for m in {29, 30, 100, 1000, 10000} on a grid of u = m C and at C = m^(-1/2)
   (limit m -> infinity at fixed u: 1/2 + (u/2)/sinh(u)); so J <= lambda <= 2J.
"""
import math
import importlib
import mpmath as mp
import sympy as sp

L = importlib.import_module("N4-assembly_lib")


def part1():
    ok = True
    E = sp.symbols("E", positive=True)       # E = e^y,  d/dy = E d/dE
    kap = sp.symbols("kappa")
    D = lambda f: sp.diff(f, E) * E
    coth = (E ** 2 + 1) / (E ** 2 - 1)
    sinh = (E - 1 / E) / 2
    for m in range(1, 6):
        a = [sp.Integer(1)]
        for l in range(1, m + 1):
            a.append(a[-1] * (-m + l - 1) * (kap - m + l - 1) / ((kap + l) * l))
        # u = E^(m-kappa) U with U rational in E; for f = E^(m-kappa) R:  f' = E^(m-kappa) ((m-kappa) R + D R)
        U = sum(a[l] * E ** (-2 * l) for l in range(m + 1))
        d1 = lambda R: (m - kap) * R + D(R)
        ode = d1(d1(U)) - 2 * m * coth * d1(U) + (m * m - kap ** 2) * U
        if sp.cancel(sp.together(ode)) != 0:
            ok = False
            print("  lem:ode(i) fails for m =", m)
        R = U / sinh ** m
        ode2 = d1(d1(R)) - (kap ** 2 + m * (m + 1) / sinh ** 2) * R
        if sp.cancel(sp.together(ode2)) != 0:
            ok = False
            print("  lem:ode(ii) fails for m =", m)
        if sp.cancel(sp.together(U.subs(kap, m) - 1)) != 0:
            ok = False
            print("  u(y;m) != 1 for m =", m)
    print("1. lem:ode (i), (ii) and u(y;m) = 1 for p = m = 1..5, symbolic kappa:", "OK" if ok else "FAIL")
    return ok


def part2():
    ok = True
    phi, m, nu, z = sp.symbols("phi m nu z", positive=True)
    C = sp.symbols("C")
    # Psi(phi) = g(2 cos phi)/sin^m phi; the derivatives are built by the chain rule (and checked on concrete g below)
    G0, G1, G2 = sp.symbols("G0 G1 G2")     # g, g', g'' at C = 2 cos phi
    s, c = sp.sin(phi), sp.cos(phi)
    # d/dphi g(2c) = -2 s G1 ;  d^2/dphi^2 g(2c) = 4 s^2 G2 - 2 c G1
    P0 = G0 / s ** m
    P1 = (-2 * s * G1) / s ** m - m * c * G0 / s ** (m + 1)
    P2 = (4 * s ** 2 * G2 - 2 * c * G1) / s ** m - 2 * m * c * (-2 * s * G1) / s ** (m + 1) + G0 * (m / s ** m + m * (m + 1) * c ** 2 / s ** (m + 2))
    # check P1, P2 against sympy differentiation on a concrete g
    for gtest in (lambda t: t ** 3 + 2 * t, lambda t: sp.exp(t / 3)):
        t = sp.symbols("t")
        ge = gtest(t)
        sub = {G0: ge.subs(t, 2 * c), G1: sp.diff(ge, t).subs(t, 2 * c), G2: sp.diff(ge, t, 2).subs(t, 2 * c)}
        if sp.simplify(sp.diff(gtest(2 * c) / s ** m, phi, 2) - P2.subs(sub)) != 0:
            ok = False
            print("  chain rule check failed")
    ode_G2 = (-(1 - 2 * m) * (2 * c) * G1 - (m ** 2 - nu) * G0) / ((2 * c) ** 2 - 4)
    res = sp.simplify((P2 - (m * (m + 1) / s ** 2 - nu) * P0).subs(G2, ode_G2) * s ** m)
    res = sp.simplify(sp.expand_trig(res).subs(c ** 2, 1 - s ** 2))
    if sp.simplify(res) != 0:
        ok = False
        print("  Liouville form: residual", res)
    # Theta(z) = g(2 sqrt z):  Theta' = G1/sqrt z,  Theta'' = G2/z - G1/(2 z^(3/2));   C = 2 sqrt z
    r = sp.sqrt(z)
    T1 = G1 / r
    T2 = G2 / z - G1 / (2 * z * r)
    odeG2 = (-(1 - 2 * m) * (2 * r) * G1 - (m ** 2 - nu) * G0) / (4 * z - 4)
    res2 = sp.simplify((z * (1 - z) * T2 + (sp.Rational(1, 2) + (m - 1) * z) * T1 - (m ** 2 - nu) / 4 * G0).subs(G2, odeG2))
    if res2 != 0:
        ok = False
        print("  z-form: residual", res2)
    print("2. Liouville form Psi'' = (m(m+1)/sin^2 - nu) Psi and the z-form of the equation, symbolic m, nu:", "OK" if ok else "FAIL")
    return ok


def part3():
    ok = True
    worst = mp.mpf(0)
    nneg = 0
    ntot = 0
    for m in (5, 29, 30):
        for Cs in ("0.01", "0.2", "0.745", "1.3", "1.8"):
            mp.mp.dps = 30 + int(m / 2 * math.log10(1.0 / (1.0 - float(Cs) ** 2 / 4))) + 14
            C = mp.mpf(Cs)
            for nu in (-50, 0, 1, m * m / 3.0, (m - 1) ** 2, m * m, m * m + m / 2.0, m * (m + 1) - 1):
                b, b1, b2 = L.be_jets(m, C, nu)
                ntot += 1
                if not b1 < 0:
                    nneg += 1
            # identity: d_nu b_e = -cot(phi0) * (1/Psi(phi0)^2) * int_{phi0}^{pi/2} Psi^2 dphi,  C = 2 cos(phi0)
            nu = mp.mpf(m * m) / 3
            phi0 = mp.acos(C / 2)
            Psi = lambda ph: L.ge_jets(m, 2 * mp.cos(ph), nu, 0)[0][0] / mp.sin(ph) ** m
            integral = mp.quad(lambda ph: Psi(ph) ** 2, mp.linspace(phi0, mp.pi / 2, 5))
            pred = -mp.cot(phi0) * integral / Psi(phi0) ** 2
            b, b1, b2 = L.be_jets(m, C, nu)
            worst = max(worst, abs(pred - b1) / abs(b1))
    print("3. d_nu b_e < 0 at %d points (nu from -50 to m(m+1)-1): %d violations; identity d_nu b_e = -cot(phi) int Psi^2/Psi^2: max relative deviation %s"
          % (ntot, nneg, mp.nstr(worst, 3)))
    return nneg == 0 and worst < mp.mpf(10) ** -15


def part4():
    ok = True
    for m in (29, 30, 100, 1000, 10000):
        mp.mp.dps = 40
        best = None
        us = [0.5, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 15, 20, 30, 45, 60] + [math.sqrt(m)]
        for u in us:
            C = mp.mpf(u) / m
            if C >= mp.mpf("1.5"):
                continue
            s = L.sigma_e(m, C, 0)
            lim = mp.mpf(1) / 2 + (mp.mpf(u) / 2) / mp.sinh(u)
            if best is None or s < best[0]:
                best = (s, u, lim)
            if not (mp.mpf(1) / 2 < s <= 1):
                ok = False
                print("  sigma(C;0) outside (1/2, 1]: m=%d u=%s sigma=%s" % (m, u, mp.nstr(s, 12)))
        print("   m=%5d: min over the grid of sigma(u/m; 0) - 1/2 = %s at u = %.3f  (fixed-u limit (u/2)/sinh u = %s)" % (m, mp.nstr(best[0] - mp.mpf(1) / 2, 6), best[1], mp.nstr(best[2] - mp.mpf(1) / 2, 6)))
    print("4. sigma(C;0) in (1/2, 1] on the grid:", "OK" if ok else "FAIL")
    return ok


if __name__ == "__main__":
    r = [part1(), part2(), part3(), part4()]
    print("ALL OK" if all(r) else "SOME FAILED")
