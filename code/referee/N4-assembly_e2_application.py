"""N4-assembly (e), part 2: the hypotheses of step 5 in the application, for the actual functions b_e.

omega(x) = (1 - a x) prod_j A_j(x),  A_j = b_e(zeta_j; m^2 x^2) (zeta_j < 2) or 1 - x^2,  lambda = 2 sum_j sigma_j(0),
G = -omega' - lambda x omega.

Checks (usage: python3 N4-assembly_e2_application.py m, default 29):
 H1  b_e(C;nu) is analytic in nu across nu = m^2 (x = 1): g_e(C;nu) >= (1-C^2/4)^(m/2) for nu up to m(m+1) (no pole of b_e),
     b_e(C;m^2) = 0 exactly, one-sided difference quotients of A_j at x = 1 from both sides agree with A_j'(1).
 H2  omega(1) = omega'(1) = 0 for J >= 2 (from the jets at x = 1); for J = 1 omega'(1) < 0 = -G(1) (not needed).
 H3  sigma_j(0) = sigma(C;0) lies in [1/2, 1] on a grid of C (so lambda >= J > 0); omega > 0 on [0,1).
 H4  G' <= 0 at the grid points: the bracket Psi = -G' t/(2 x A) >= 0; min of Psi/sigma over the tuples and x.
     G' is computed from second-order jets in nu; cross-check against difference quotients of G.
 H5  conclusion of the integrating-factor lemma: omegahat(xi) >= omegahat(0) exp(-xi^2/(2 lambda)) and int G sin(xi x) dx >= 0
     for xi in [0, 80]; and omegahat(0) > 0.
 H6  sensitivity: with lambda replaced by 3*lambda (not the lambda of the claim) the monotonicity of G fails -- the test can fail.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_v, "1")          # one core only (shared machine)
import sys
import math
import importlib
import itertools
import numpy as np
import mpmath as mp

L = importlib.import_module("N4-assembly_lib")


def dps_for(m, C, base=30):
    z = float(C) ** 2 / 4
    return base + int(m / 2 * math.log10(1.0 / (1.0 - z))) + 14


def gl_nodes(n):
    x, w = np.polynomial.legendre.leggauss(n)
    return 0.5 * (x + 1), 0.5 * w


def main():
    m = int(sys.argv[1]) if len(sys.argv) > 1 else 29
    a = m / (m + 1.0)
    ok = True
    pool = sorted(set([0.01, 0.05, 3.5 / m, 0.25, 0.5, 0.745, 1.0, 1.5, 1.9, 1.99]))

    # ---------------- H1: analyticity across x = 1
    worst_pole = None
    worst_fd = 0.0
    for C in pool:
        mp.mp.dps = dps_for(m, C, 40)
        Cm = mp.mpf(C)
        lowb = (1 - Cm * Cm / 4) ** (mp.mpf(m) / 2)
        for nu in [m * m, m * m + m / 2.0, m * (m + 1) - 0.01, -5.0, 0.0]:
            D, N = L.ge_jets(m, Cm, nu, 0)
            r = D[0] / lowb
            worst_pole = r if worst_pole is None else min(worst_pole, r)
        b, b1, b2 = L.be_jets(m, Cm, m * m)
        if b != 0:
            ok = False
            print("  b_e(C;m^2) != 0 at C =", C)
        A1 = 2 * m * m * b1                      # A_j'(1)
        h = mp.mpf(10) ** -8
        left = (0 - L.be(m, Cm, (m * (1 - h)) ** 2)) / h
        right = (L.be(m, Cm, (m * (1 + h)) ** 2) - 0) / h
        worst_fd = max(worst_fd, float(abs(left - A1) / abs(A1)), float(abs(right - A1) / abs(A1)))
        if not (A1 < 0):
            ok = False
            print("  A_j'(1) is not negative at C =", C)
    print("H1 m=%d: min g_e(C;nu)/(1-C^2/4)^(m/2) over nu in {-5, 0, m^2, m^2+m/2, m(m+1)-0.01} = %s (>= 1 expected); " % (m, mp.nstr(worst_pole, 6)))
    print("   A_j(1) = 0 exactly; one-sided difference quotients at x = 1 -+ 1e-8 agree with A_j'(1) < 0 up to %.2e" % worst_fd)
    ok = ok and worst_pole >= 1 and worst_fd < 1e-5

    # ---------------- tables of jets on the x-grid (Gauss-Legendre nodes and a few extra points)
    xg, wg = gl_nodes(96)
    xs = np.concatenate([xg, np.array([1e-3, 0.999, 0.99999])])
    tab = {}        # C -> arrays (A, A', A'') on xs
    sig0 = {}
    for C in pool:
        mp.mp.dps = dps_for(m, C)
        Cm = mp.mpf(C)
        A0 = np.empty(len(xs)); A1 = np.empty(len(xs)); A2 = np.empty(len(xs))
        for i, x in enumerate(xs):
            f, f1, f2 = L.A_factor(m, Cm, mp.mpf(float(x)))
            A0[i], A1[i], A2[i] = float(f), float(f1), float(f2)
        tab[C] = (A0, A1, A2)
        sig0[C] = float(L.sigma_e(m, Cm, 0))
    tab[None] = (1 - xs ** 2, -2 * xs, -2 * np.ones(len(xs)))      # the factor 1 - x^2 (zeta_j >= 2)
    sig0[None] = 1.0

    # ---------------- H3
    s0 = [sig0[C] for C in pool]
    print("H3 m=%d: sigma(C;0) on the pool C = %s:" % (m, [round(c, 4) for c in pool]))
    print("   ", [round(v, 6) for v in s0])
    fine = []
    for C in [10 ** e for e in np.linspace(-3, math.log10(1.9), 25)] + [1.95, 1.99, 1.999]:
        mp.mp.dps = dps_for(m, C)
        fine.append(float(L.sigma_e(m, mp.mpf(C), 0)))
    print("    on a finer grid of 28 values of C in [0.001, 1.999]: min %.6f, max %.6f (claim: in [1/2, 1])" % (min(fine), max(fine)))
    ok = ok and 0.5 <= min(fine) and max(fine) <= 1.0 and 0.5 <= min(s0) and max(s0) <= 1

    # ---------------- H2, H4, H5 over tuples
    keys = pool + [None]
    tuples = []
    tuples += [(c1, c2) for c1, c2 in itertools.combinations_with_replacement(keys, 2) if not (c1 is None and c2 is None)]
    rnd = np.random.RandomState(7)
    for J in (3, 4, 6):
        for _ in range(60):
            t = tuple(keys[i] for i in rnd.randint(0, len(keys), size=J))
            if all(c is None for c in t):
                continue
            tuples.append(t)
    xi = np.arange(0.0, 80.0001, 0.125)
    cosm = np.cos(np.outer(xi, xg))
    sinm = np.sin(np.outer(xi, xg))
    ng = len(xg)
    minPsi = (1e9, None, None)
    minPsi_byJ = {}
    worst_hat = (1e9, None)
    worst_sin = (1e9, None)
    min_omega = 1e9
    maxGp = -1e9
    for tup in tuples:
        J = len(tup)
        A = np.ones(len(xs)); A1 = np.zeros(len(xs)); A2 = np.zeros(len(xs))
        sig = np.zeros(len(xs))
        t = 1 - xs ** 2
        for c in tup:
            f, f1, f2 = tab[c]
            A, A1, A2 = A * f, A1 * f + A * f1, A2 * f + 2 * A1 * f1 + A * f2
            sig += -t * f1 / (2 * xs * f)
        om = (1 - a * xs) * A
        om1 = -a * A + (1 - a * xs) * A1
        om2 = -2 * a * A1 + (1 - a * xs) * A2
        lam = 2 * sum(sig0[c] for c in tup)
        G = -om1 - lam * xs * om
        Gp = -om2 - lam * (om + xs * om1)
        Psi = -Gp * t / (2 * xs * A)
        r = Psi / sig
        i = int(np.argmin(r))
        if r[i] < minPsi[0]:
            minPsi = (float(r[i]), tup, float(xs[i]))
        minPsi_byJ[J] = min(minPsi_byJ.get(J, 1e9), float(r[i]))
        maxGp = max(maxGp, float(np.max(Gp / (A / t * sig + 1e-300))))
        min_omega = min(min_omega, float(np.min(om[:ng] / A[:ng])))
        # H5
        hat = cosm @ (wg * om[:ng])
        bound = hat[0] * np.exp(-xi ** 2 / (2 * lam))
        rel = (hat - bound) / hat[0]
        j = int(np.argmin(rel[1:])) + 1
        if rel[j] < worst_hat[0]:
            worst_hat = (float(rel[j]), tup, float(xi[j]))
        ssin = sinm @ (wg * G[:ng])
        j = int(np.argmin(ssin[1:] / G[:ng].max())) + 1
        if ssin[j] / G[:ng].max() < worst_sin[0]:
            worst_sin = (float(ssin[j] / G[:ng].max()), tup, float(xi[j]))
        if hat[0] <= 0:
            ok = False
    print("H4 m=%d: %d tuples (all pairs from the pool incl. the factor 1-x^2, and random tuples with J = 3, 4, 6), %d grid points each" % (m, len(tuples), len(xs)))
    print("    min of Psi/sigma = -G' t/(2 x A sigma): %.6f at tuple %s, x = %.4f   (must be >= 0)" % (minPsi[0], str(tuple(None if c is None else round(c, 4) for c in minPsi[1])), minPsi[2]))
    print("    by J:", {J: round(v, 4) for J, v in sorted(minPsi_byJ.items())})
    ok = ok and minPsi[0] >= 0
    print("H5 m=%d: min over xi in (0,80] of [omegahat(xi) - omegahat(0) exp(-xi^2/(2 lambda))]/omegahat(0) = %.3e at tuple %s, xi = %.3f (must be >= 0)"
          % (m, worst_hat[0], str(tuple(None if c is None else round(c, 4) for c in worst_hat[1])), worst_hat[2]))
    print("    min over xi in (0,80] of int_0^1 G sin(xi x) dx / max G = %.3e at tuple %s, xi = %.3f (must be >= 0)"
          % (worst_sin[0], str(tuple(None if c is None else round(c, 4) for c in worst_sin[1])), worst_sin[2]))
    ok = ok and worst_hat[0] >= -1e-13 and worst_sin[0] >= -1e-13

    # ---------------- H2: values at x = 1 from exact jets (b_e(C;m^2) = 0)
    worst1 = 0.0
    for tup in [(0.5, 1.0), (3.5 / m, None), (0.05, 0.05, 1.9)]:
        mp.mp.dps = 60
        zs = [None if c is None else mp.mpf(c) for c in tup]
        w, w1, w2 = L.omega_jets(m, [mp.mpf(3) if z is None else z for z in zs], 1)
        worst1 = max(worst1, abs(float(w)), abs(float(w1)))
    w, w1, w2 = L.omega_jets(m, [mp.mpf("0.5")], 1)
    print("H2 m=%d: |omega(1)|, |omega'(1)| for J >= 2: max %.1e;  J = 1 (C = 0.5): omega(1) = %.1e, omega'(1) = %.4e (< 0)" % (m, worst1, float(w), float(w1)))
    ok = ok and worst1 == 0.0 and w == 0 and w1 < 0

    # ---------------- cross-check of the jets: G' against difference quotients of G (30 digits)
    mp.mp.dps = dps_for(m, 1.5, 40)
    worst_fd = 0.0
    for tup in [(mp.mpf("0.5"), mp.mpf("1.5")), (mp.mpf(3.5) / m, mp.mpf(3.5) / m), (mp.mpf("0.745"), mp.mpf(3))]:
        lam = 2 * sum(L.sigma0(m, z) for z in tup)
        for x in ["0.07", "0.37", "0.8", "0.97"]:
            x = mp.mpf(x)
            def Gf(xx):
                w, w1, w2 = L.omega_jets(m, tup, xx)
                return -w1 - lam * xx * w
            w, w1, w2 = L.omega_jets(m, tup, x)
            Gp = -w2 - lam * (w + x * w1)
            h = mp.mpf(10) ** -12
            fd = (Gf(x + h) - Gf(x - h)) / (2 * h)
            worst_fd = max(worst_fd, float(abs(fd - Gp) / abs(Gp)))
    print("jets: G' from second-order nu-jets against central differences of G: max relative deviation %.2e" % worst_fd)
    ok = ok and worst_fd < 1e-12

    # ---------------- H6: sensitivity (wrong lambda)
    tup = (3.5 / m, 3.5 / m)
    f, f1, f2 = tab[tup[0]]
    A = f * f; A1 = 2 * f * f1; A2 = 2 * f1 * f1 + 2 * f * f2
    om = (1 - a * xs) * A; om1 = -a * A + (1 - a * xs) * A1; om2 = -2 * a * A1 + (1 - a * xs) * A2
    t = 1 - xs ** 2
    for fac in (1.0, 3.0):
        lam = fac * 4 * sig0[tup[0]]
        Gp = -om2 - lam * (om + xs * om1)
        print("H6 m=%d, tuple (3.5/m, 3.5/m), lambda = %.1f * 2 sigma(0): max of G' t/(2xA) over the grid = %+.4f" % (m, fac, float(np.max(Gp * t / (2 * xs * A)))))
    print("ALL OK" if ok else "SOME FAILED")


if __name__ == "__main__":
    main()
