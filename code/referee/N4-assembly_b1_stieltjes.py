"""N4-assembly (b): the pointwise Stieltjes formula of Remark rem:second for p = m.

Claim:  b(y;nu) = (m^2 - nu) int_0^inf rho_y(s)/(s+nu) ds   for every y > 0 and every nu >= 0,
        rho_y(s) = 4^m sqrt(s) / (pi (s+m^2) |psi(y; i sqrt s)|^2) > 0.

Test: both sides at 40 working digits (quadrature in the variable s = m^2 tan^2(phi), integrand analytic on [0, pi/2]).
Also the intermediate formula  chi(y;nu) = chi(y;0) + (nu/pi) int sigma_y(s)/(s (s+nu)) ds  with sigma_y = 4^m sqrt s |psi|^-2,
the constant Wronskian of psi(.; i w) and its conjugate, and the sign of Im chi in the upper half-plane.
Usage: python3 N4-assembly_b1_stieltjes.py [part]   part 1: m = 1, 2, 3, 7 and the Wronskian/sign tests; part 2: m = 29; part 3: m = 30.
"""
import sys
import importlib
import mpmath as mp

L = importlib.import_module("N4-assembly_lib")
BASE = 45
mp.mp.dps = BASE


def set_dps(m, y):
    """The finite sum for u(y;kappa) cancels down to about (1-e^{-2y})^m; add guard digits accordingly."""
    y = float(y)
    import math
    extra = m * math.log10(1.0 / (1.0 - math.exp(-2.0 * y))) + m * math.log10(2.0) + 12
    mp.mp.dps = BASE + int(extra)


_CACHE = {}


def integral_I(m, y, nu, weight="rho"):
    """int_0^inf rho_y(s)/(s+nu) ds  (weight='rho')  or  (1/pi) int_0^inf sigma_y(s)/(s(s+nu)) ds  (weight='sigma')."""
    four_m = mp.mpf(4) ** m

    def f(phi):
        t = mp.tan(phi)
        w = m * t                      # s = w^2
        key = (m, y, phi, mp.mp.dps)   # the quadrature nodes are the same for all nu: reuse |psi|^2
        p2 = _CACHE.get(key)
        if p2 is None:
            p2 = L.psi_abs2_on_cut(m, w, y)
            _CACHE[key] = p2
        if weight == "rho":
            # rho ds/(s+nu) = 4^m w/(pi (w^2+m^2) |psi|^2) * 2 w dw/(w^2+nu),  dw = m sec^2 dphi, w^2+m^2 = m^2 sec^2
            ratio = mp.mpf(1) if nu == 0 else w * w / (w * w + nu)
            return 2 * four_m * ratio / (mp.pi * m * p2)
        else:
            # sigma ds/(pi s (s+nu)) = 4^m w * 2 w dw /(pi w^2 (w^2+nu) |psi|^2) = 2 4^m m sec^2 dphi/(pi (w^2+nu)|psi|^2)
            return 2 * four_m * m * (1 + t * t) / (mp.pi * (w * w + nu) * p2)

    pts = [0, mp.pi / 8, mp.pi / 4, 3 * mp.pi / 8, mp.pi / 2]
    val, err = mp.quad(f, pts, error=True, maxdegree=10)
    return val, err


def run(ms, ys):
    worst = mp.mpf(0)
    worst_abs = mp.mpf(0)
    n = 0
    for m in ms:
        nus = [0, mp.mpf("0.37"), 1, 4, (m - 1) ** 2, mp.mpf(m * m) - mp.mpf("0.001"), m * m, (m + 1) ** 2, 5 * m * m, mp.mpf(m * m) / 3]
        for y in ys:
            _CACHE.clear()
            set_dps(m, y)
            y = mp.mpf(y)
            for nu in nus:
                lhs = L.b_y(m, nu, y)
                I, err = integral_I(m, y, nu)
                rhs = (m * m - nu) * I
                scale = max(abs(lhs), abs(m * m - nu) * abs(I), mp.mpf(10) ** -40)
                d_abs = abs(lhs - rhs)
                d = d_abs / (abs(I) * max(abs(m * m - nu), 1))
                worst = max(worst, d)
                worst_abs = max(worst_abs, d_abs)
                n += 1
                if d > mp.mpf(10) ** -30:
                    print("  LARGE DEVIATION m=%d y=%s nu=%s: b=%s rhs=%s quad-err=%s" % (m, mp.nstr(y, 5), mp.nstr(mp.mpf(nu), 8), mp.nstr(lhs, 20), mp.nstr(rhs, 20), mp.nstr(err, 3)))
            # the chi form:  chi(nu) - chi(0) = nu/pi int sigma/(s(s+nu)), for nu = 2.5 and nu = m^2
            for nu in [mp.mpf("2.5"), m * m]:
                chi_nu = m * mp.coth(y) - L.b_y(m, nu, y)
                chi_0 = m * mp.coth(y) - L.b_y(m, 0, y)
                I, err = integral_I(m, y, nu, weight="sigma")
                d = abs(chi_nu - chi_0 - nu * I) / abs(chi_nu)
                worst = max(worst, d)
                n += 1
                if d > mp.mpf(10) ** -30:
                    print("  LARGE DEVIATION (chi form) m=%d y=%s nu=%s: %s" % (m, mp.nstr(y, 5), mp.nstr(mp.mpf(nu), 8), mp.nstr(d, 3)))
        print("m = %d done; running max relative deviation %s" % (m, mp.nstr(worst, 3)))
    print("TOTAL %d comparisons, max relative deviation %s, max absolute deviation %s" % (n, mp.nstr(worst, 3), mp.nstr(worst_abs, 3)))
    return worst


def wronskian_and_sign(ms, ys):
    """psi(y; i w) conj(psi)' - psi' conj(psi) = 2 i w 4^m (constant in y), and Im chi > 0 for Im nu > 0."""
    worst = mp.mpf(0)
    for m in ms:
        for w in [mp.mpf("0.01"), mp.mpf("0.7"), 3, 40]:
            for y in ys:
                # Im(psi' conj psi) is smaller than |psi|^2 by a factor of order 4^m w y^(2m)/binom(2m,m)^2: use many digits here
                mp.mp.dps = 320
                y = mp.mpf(y)
                kap = mp.mpc(0, w)
                u, du = L.u_and_dy(m, kap, y)
                sh = mp.sinh(y) ** m
                psi = u / sh
                dpsi = du / sh - m * mp.coth(y) * psi
                W = psi * mp.conj(dpsi) - dpsi * mp.conj(psi)
                target = 2j * w * mp.mpf(4) ** m
                worst = max(worst, abs(W - target) / abs(target))
                # boundary value: Im chi(y; -w^2 + i0) = 4^m w/|psi|^2
                chi = -dpsi / psi
                worst = max(worst, abs(chi.imag - mp.mpf(4) ** m * w / abs(psi) ** 2) / abs(chi.imag))
    print("Wronskian = 2 i sqrt(s) 4^m and Im chi(-s+i0) = 4^m sqrt(s)/|psi|^2: max relative deviation", mp.nstr(worst, 3))
    # sign of Im chi in the upper half plane, and nonvanishing of psi for Re kappa > 0 (random points)
    import random
    rnd = random.Random(12345)
    bad = 0
    tot = 0
    minratio = None
    for m in ms:
        for _ in range(300):
            re = mp.mpf(10) ** rnd.uniform(-3, 3.5) * rnd.choice([-1, 1])
            im = mp.mpf(10) ** rnd.uniform(-6, 3.5)
            nu = mp.mpc(re, im)
            kap = mp.sqrt(nu)
            yf = 10 ** rnd.uniform(-2, 0.7)
            set_dps(m, yf)
            y = mp.mpf(yf)
            nu = mp.mpc(re, im)
            kap = mp.sqrt(nu)
            u, du = L.u_and_dy(m, kap, y)
            chi = m * mp.coth(y) - du / u
            tot += 1
            if not chi.imag > 0:
                bad += 1
            r = chi.imag / im
            minratio = r if minratio is None else min(minratio, r)
    print("Im chi(y;nu) > 0 for Im nu > 0: %d violations in %d random points; min Im chi/Im nu = %s" % (bad, tot, mp.nstr(minratio, 5)))
    # growth: 0 < chi(y;nu) <= sqrt(nu + m(m+1)/sinh^2 y) for nu > 0
    bad = 0
    tot = 0
    mx = mp.mpf(0)
    for m in ms:
        for _ in range(300):
            yf = 10 ** rnd.uniform(-2, 0.7)
            set_dps(m, yf)
            nu = mp.mpf(10) ** rnd.uniform(-4, 8)
            y = mp.mpf(yf)
            chi = m * mp.coth(y) - L.b_y(m, nu, y)
            bound = mp.sqrt(nu + m * (m + 1) / mp.sinh(y) ** 2)
            tot += 1
            mx = max(mx, chi / bound)
            if not (0 < chi <= bound):
                bad += 1
    print("0 < chi <= sqrt(nu + m(m+1)/sinh^2 y) for nu > 0: %d violations in %d; max chi/bound = %s" % (bad, tot, mp.nstr(mx, 12)))


if __name__ == "__main__":
    part = sys.argv[1] if len(sys.argv) > 1 else "1"
    ys = ["0.02", "0.3", "1", "2.5"]
    if part == "1":
        ms = [1, 2, 3, 7]
        wronskian_and_sign(ms + [29, 30], ys)
        w = run(ms, ys)
    elif part == "2":
        w = run([29], ys)
    else:
        w = run([30], ys)
    print("PASS" if w < mp.mpf(10) ** -30 else "FAIL", "(threshold 1e-30)")
