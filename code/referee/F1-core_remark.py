#!/usr/bin/env python3
"""Referee F1-core, script 7: Remark 7.2 (the second proof of Theorem 7.1). NUMERICAL, 20 digits.

  psi(y;kappa) = u(y;kappa)/sinh(y)^p,  u(y;kappa) = e^{(p-kappa)y} 2F1(-p,kappa-p;kappa+1;e^{-2y}),
  chi(y;nu) = -psi'/psi with kappa = sqrt(nu), Re kappa > 0.

  R0  psi'' = (kappa^2 + p(p+1)/sinh^2 y) psi for complex kappa (finite differences), and chi(y;p^2) = p coth y.
  R1  -psi'(y) conj(psi(y)) = int_y^oo (|psi'|^2 + p(p+1)/sinh^2 |psi|^2) dv + nu int_y^oo |psi|^2 dv   (nu complex).
  R2  Im chi(y;-s+i0) = 4^p sqrt(s) / |psi(y; i sqrt(s))|^2  (Wronskian constant 2 i sqrt(s) 4^p).
  R3  chi(y;nu)^2 <= nu + p(p+1)/sinh^2 y for nu > 0.
  R4  chi(y;nu) = chi(y;0) + (nu/pi) int_0^oo 4^p sqrt(s) |psi(y;i sqrt s)|^{-2} / (s (s+nu)) ds   (nu > 0 and nu complex).
  R5  b(y;nu) = (p^2-nu) (1/pi) int_0^oo 4^p sqrt(s) |psi(y;i sqrt s)|^{-2} / ((s+p^2)(s+nu)) ds, and b > 0 for nu < p^2.
  R6  1/(s+k^2) are the Fourier coefficients of pi cosh(sqrt(s)(pi-theta)) / (sqrt(s) sinh(pi sqrt(s))) on [0,2pi].
Run time: about 30 seconds.
"""
import sys
import mpmath as mp

mp.mp.dps = 20
OK = True


def report(name, ok, extra=""):
    global OK
    OK = OK and bool(ok)
    print(("PASS  " if ok else "FAIL  ") + name + ("   " + extra if extra else ""))


def u_and_b(p, kappa, y):
    """u(y;kappa) and b = u'/u (derivative in y)."""
    z = mp.exp(-2 * y)
    a, b, c = -p, kappa - p, kappa + 1
    F = mp.hyp2f1(a, b, c, z)
    F1 = a * b / c * mp.hyp2f1(a + 1, b + 1, c + 1, z)
    u = mp.exp((p - kappa) * y) * F
    bb = (p - kappa) - 2 * z * F1 / F
    return u, bb


def psi(p, kappa, y):
    u, _ = u_and_b(p, kappa, y)
    return u / mp.sinh(y) ** p


def chi(p, kappa, y):
    _, bb = u_and_b(p, kappa, y)
    return p * mp.coth(y) - bb


def dpsi(p, kappa, y):
    return -chi(p, kappa, y) * psi(p, kappa, y)


def main():
    tol = mp.mpf('1e-9')
    cases = [(mp.mpf('2.5'), mp.mpf('0.7')), (mp.mpf(3), mp.mpf('0.4')), (mp.mpf('1.2'), mp.mpf('1.3'))]

    # R0
    worst = mp.mpf(0)
    for (p, y) in cases:
        for kappa in [mp.mpf('0.6'), mp.mpc('0.8', '1.1'), mp.mpc(0, '1.7'), mp.mpf(0)]:
            f = lambda t: psi(p, kappa, t)
            d2 = mp.diff(f, y, 2)
            rhs = (kappa ** 2 + p * (p + 1) / mp.sinh(y) ** 2) * f(y)
            worst = max(worst, abs(d2 - rhs) / abs(rhs))
            d1 = mp.diff(f, y)
            worst = max(worst, abs(d1 - dpsi(p, kappa, y)) / abs(d1))
        worst = max(worst, abs(chi(p, p, y) - p * mp.coth(y)))
    report("R0 ODE for psi with complex kappa; formula for psi'; chi(y;p^2) = p coth y", worst < mp.mpf('1e-7'),
           "max rel. err %s" % mp.nstr(worst, 3))

    # R1
    worst = mp.mpf(0)
    for (p, y) in cases:
        for nu in [mp.mpc('1.5', '2'), mp.mpc('-0.5', '0.8'), mp.mpf('0.9')]:
            kappa = mp.sqrt(nu)
            lhs = -dpsi(p, kappa, y) * mp.conj(psi(p, kappa, y))
            top = y + 60 / mp.re(kappa)
            brk = [y, y + 1, y + 3, y + 8, y + 20, top]
            I1 = mp.quad(lambda v: abs(dpsi(p, kappa, v)) ** 2 + p * (p + 1) / mp.sinh(v) ** 2 * abs(psi(p, kappa, v)) ** 2, brk)
            I2 = mp.quad(lambda v: abs(psi(p, kappa, v)) ** 2, brk)
            rhs = I1 + nu * I2
            worst = max(worst, abs(lhs - rhs) / abs(lhs))
    report("R1 energy identity -psi' conj(psi) = int(...) + nu int |psi|^2 (complex nu)", worst < tol,
           "max rel. err %s" % mp.nstr(worst, 3))

    # R2
    worst = mp.mpf(0)
    for (p, y) in cases:
        for s in [mp.mpf('0.3'), mp.mpf(2), mp.mpf(11)]:
            sig = mp.sqrt(s)
            formula = 4 ** p * sig / abs(psi(p, mp.mpc(0, sig), y)) ** 2
            # boundary value from above: nu = -s + i eps
            eps = mp.mpf('1e-12')
            val = mp.im(chi(p, mp.sqrt(mp.mpc(-s, eps)), y))
            worst = max(worst, abs(val - formula) / formula)
            # Wronskian of psi(.; i sig) and its conjugate
            ps = psi(p, mp.mpc(0, sig), y)
            dps_ = dpsi(p, mp.mpc(0, sig), y)
            W = ps * mp.conj(dps_) - dps_ * mp.conj(ps)
            worst = max(worst, abs(W - 2j * sig * 4 ** p) / abs(W))
    report("R2 Im chi(y;-s+i0) = 4^p sqrt(s)/|psi(y;i sqrt s)|^2; Wronskian = 2 i sqrt(s) 4^p", worst < mp.mpf('1e-8'),
           "max rel. err %s" % mp.nstr(worst, 3))

    # R3
    ok = True
    for (p, y) in cases:
        for nu in [mp.mpf('0.01'), mp.mpf(1), mp.mpf(7), mp.mpf(100), mp.mpf(4000)]:
            c = chi(p, mp.sqrt(nu), y)
            ok = ok and (c > 0) and (c ** 2 <= nu + p * (p + 1) / mp.sinh(y) ** 2)
    report("R3 0 < chi(y;nu) <= sqrt(nu + p(p+1)/sinh^2 y) for nu > 0", ok)

    # R4, R5
    worst4 = mp.mpf(0)
    worst5 = mp.mpf(0)
    okb = True
    for (p, y) in cases[:2]:
        dens = lambda sig: 4 ** p / abs(psi(p, mp.mpc(0, sig), y)) ** 2     # = Im chi(-sig^2 + i0)/sig
        brk = [0, mp.mpf('0.5'), 2, 6, 20, 80, 400, mp.inf]
        chi0 = chi(p, mp.mpf(0), y)
        for nu in [mp.mpf('0.5'), mp.mpf('2.3'), p * p, mp.mpc(1, 3)]:
            # s = sig^2: (nu/pi) int sqrt(s) D(s)/(s(s+nu)) ds = (2 nu/pi) int dens(sig)/(sig^2+nu) dsig
            integral = 2 * nu / mp.pi * mp.quad(lambda sig: dens(sig) / (sig ** 2 + nu), brk)
            lhs = chi(p, mp.sqrt(nu), y)
            worst4 = max(worst4, abs(lhs - chi0 - integral) / abs(lhs))
        for nu in [mp.mpf(0), mp.mpf('0.5'), mp.mpf('2.3'), mp.mpf(4)]:
            if nu >= p * p:
                continue
            _, bb = u_and_b(p, mp.sqrt(nu), y)
            integral = (p * p - nu) * 2 / mp.pi * mp.quad(lambda sig: dens(sig) * sig ** 2 / ((sig ** 2 + p * p) * (sig ** 2 + nu)), brk)
            worst5 = max(worst5, abs(bb - integral) / abs(bb))
            okb = okb and (bb > 0)
        lim = dens(mp.mpf(3000))
        print("INFO  4^p/|psi(y;i sigma)|^2 at sigma = 3000: %s (tends to 1; so the density is ~ sqrt(s), no linear term)" % mp.nstr(lim, 8))
    report("R4 Herglotz representation of chi(y;.) without linear term (nu = 0.5, 2.3, p^2, 1+3i)", worst4 < mp.mpf('1e-7'),
           "max rel. err %s" % mp.nstr(worst4, 3))
    report("R5 b(y;nu) = (p^2-nu) * positive Stieltjes integral, b > 0 for nu < p^2", worst5 < mp.mpf('1e-7') and okb,
           "max rel. err %s" % mp.nstr(worst5, 3))

    # R6
    worst = mp.mpf(0)
    for s in [mp.mpf('0.2'), mp.mpf(3), mp.mpf(40)]:
        rs = mp.sqrt(s)
        g = lambda th: mp.pi * mp.cosh(rs * (mp.pi - th)) / (rs * mp.sinh(mp.pi * rs))
        for k in range(0, 6):
            ck = mp.quad(lambda th: g(th) * mp.cos(k * th), mp.linspace(0, 2 * mp.pi, 2 * k + 3)) / (2 * mp.pi)
            worst = max(worst, abs(ck - 1 / (s + k * k)) * (s + k * k))
            sk = mp.quad(lambda th: g(th) * mp.sin(k * th), mp.linspace(0, 2 * mp.pi, 2 * k + 3)) / (2 * mp.pi)
            worst = max(worst, abs(sk))
    report("R6 Fourier coefficients of pi cosh(sqrt(s)(pi-theta))/(sqrt(s) sinh(pi sqrt(s))) are 1/(s+k^2)", worst < mp.mpf('1e-15'),
           "max rel. err %s" % mp.nstr(worst, 3))

    print("ALL PASS" if OK else "SOME FAILED")
    return 0 if OK else 1


if __name__ == "__main__":
    sys.exit(main())
