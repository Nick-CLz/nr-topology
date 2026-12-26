#!/usr/bin/env python3
"""Referee F1-core, script 2: Lemma 2.3 (the zero mode f_0).

  f_0(r) = (1/2pi) int_0^{2pi} (H+1+r^2-2r cos psi)^p dpsi,   p >= 1 real, H > -1, r admissible.

Checks (NUMERICAL, 20 digits working precision):
  A. the formula f_0'(r) = (p/pi) int omega(psi)(r - cos psi) dpsi against a numerical derivative of the
     integral, in the interior of the admissible set, including H = 0, r = 1 (where the base vanishes at psi=0)
     and p = 1 (omega = 1);
  B. Chebyshev's inequality  int omega(psi)(-cos psi) dpsi >= 0;
  C. strict monotonicity of f_0 and of r^{-2p} f_0 on grids of admissible radii, including the boundary radii
     1-h, 1+h for H = -h^2 (step across the gap) and pairs r, r* = (1+H)/r;
  D. the consequence used in Theorem 7.3:  |L_0| < p log(r/s) for r > s admissible;
  E. the one-sided derivative at the boundary radii (not used in the paper, reported for information).
Run time: about 20 seconds.
"""
import sys
import mpmath as mp

mp.mp.dps = 20
OK = True


def report(name, ok, extra=""):
    global OK
    OK = OK and bool(ok)
    print(("PASS  " if ok else "FAIL  ") + name + ("   " + extra if extra else ""))


def delta(r, H):
    """(H + (1-r)^2)/(4r) >= 0, computed without cancellation at the boundary radii."""
    if H < 0:
        h = mp.sqrt(-H)
        d = (abs(1 - r) - h) * (abs(1 - r) + h)
    else:
        d = H + (1 - r) ** 2
    if d < 0:
        assert d > -mp.mpf(10) ** (-15), d      # rounding at r = 1-h, 1+h
        d = mp.mpf(0)
    return d / (4 * r)


def f0(p, r, H):
    # H+1+r^2-2r cos t = 4r (delta + sin^2(t/2)); both terms are nonnegative
    d = delta(r, H)
    return (4 * r) ** p * mp.quad(lambda t: (d + mp.sin(t / 2) ** 2) ** p, mp.linspace(0, mp.pi, 5)) / mp.pi


def f0prime_formula(p, r, H):
    d = delta(r, H)
    if p == 1:
        w = lambda t: mp.mpf(1)
    else:
        w = lambda t: (4 * r * (d + mp.sin(t / 2) ** 2)) ** (p - 1)
    return 2 * p / mp.pi * mp.quad(lambda t: w(t) * (r - mp.cos(t)), mp.linspace(0, mp.pi, 5))


def cheb(p, r, H):
    if p == 1:
        return mp.mpf(0)
    d = delta(r, H)
    return 2 * mp.quad(lambda t: (d + mp.sin(t / 2) ** 2) ** (p - 1) * (-mp.cos(t)), mp.linspace(0, mp.pi, 5))


def admissible_grid(H):
    h = mp.sqrt(-H) if H < 0 else mp.mpf(0)
    pts = set()
    lo = [mp.mpf(x) for x in ['0.01', '0.05', '0.1', '0.2', '0.3', '0.45', '0.6', '0.75', '0.9', '0.97', '1']]
    for x in lo:
        r = x * (1 - h) if H < 0 else x
        pts.add(r)
        pts.add((1 + H) / r)
    if H >= 0:
        pts.add(mp.mpf(1))
        pts.add(mp.mpf('1.03'))
        pts.add(mp.sqrt(1 + H))
    return sorted(pts)


def main():
    Hs = [mp.mpf(0), mp.mpf('0.5'), mp.mpf(3), mp.mpf('-0.04'), mp.mpf('-0.25'), mp.mpf('-0.64'), mp.mpf('-0.9801')]
    ps = [mp.mpf(1), mp.mpf('1.01'), mp.mpf('1.5'), mp.mpf(2), mp.mpf('2.5'), mp.mpf('4.3'), mp.mpf('9.7')]

    # ---- A: derivative formula
    worst = mp.mpf(0)
    cases = [(mp.mpf(0), mp.mpf(1)), (mp.mpf(0), mp.mpf('0.6')), (mp.mpf(0), mp.mpf('1.7')),
             (mp.mpf('0.5'), mp.mpf(1)), (mp.mpf('-0.25'), mp.mpf('0.3')), (mp.mpf('-0.25'), mp.mpf('1.8'))]
    for (H, r) in cases:
        for p in [mp.mpf(1), mp.mpf('1.2'), mp.mpf('1.5'), mp.mpf(3), mp.mpf('4.3')]:
            eps = mp.mpf('1e-5')
            # central difference of fourth order, entirely inside the interior of the admissible set
            num = (-f0(p, r + 2 * eps, H) + 8 * f0(p, r + eps, H) - 8 * f0(p, r - eps, H) + f0(p, r - 2 * eps, H)) / (12 * eps)
            frm = f0prime_formula(p, r, H)
            worst = max(worst, abs(num - frm) / abs(frm))
    report("A  f_0'(r) formula vs numerical derivative (incl. H=0, r=1, p in {1,1.2,1.5,3,4.3})",
           worst < mp.mpf('1e-8'), "max rel. diff %s" % mp.nstr(worst, 3))

    # ---- B, C, D
    okB = True
    okC1 = True
    okC2 = True
    okD = True
    minB = None
    margin = None
    for H in Hs:
        grid = admissible_grid(H)
        h = mp.sqrt(-H) if H < 0 else mp.mpf(0)
        if H < 0:
            # the grid contains both boundary radii
            assert any(abs(r - (1 - h)) < mp.mpf('1e-15') for r in grid)
            assert any(abs(r - (1 + h)) < mp.mpf('1e-15') for r in grid)
        for p in ps:
            vals = [f0(p, r, H) for r in grid]
            for r in grid:
                c = cheb(p, r, H)
                okB = okB and (c >= -mp.mpf('1e-15'))
                minB = c if minB is None else min(minB, c)
            for i in range(len(grid) - 1):
                s, r = grid[i], grid[i + 1]
                okC1 = okC1 and (vals[i + 1] > vals[i])
                okC2 = okC2 and (r ** (-2 * p) * vals[i + 1] < s ** (-2 * p) * vals[i])
            for i in range(len(grid)):
                for j in range(i + 1, len(grid)):
                    s, r = grid[i], grid[j]
                    L0 = mp.log((r ** (-p) * vals[j]) / (s ** (-p) * vals[i]))
                    gap = p * mp.log(r / s) - abs(L0)
                    okD = okD and (gap > 0)
                    rel = gap / (p * mp.log(r / s))
                    margin = rel if margin is None else min(margin, rel)
    report("B  Chebyshev: int omega(-cos) dpsi >= 0 on all grids", okB, "min value %s" % mp.nstr(minB, 3))
    report("C1 f_0 strictly increasing on the admissible grids (7 values of H, 7 of p; gap crossed for H<0)", okC1)
    report("C2 r^{-2p} f_0(r) strictly decreasing on the same grids", okC2)
    report("D  |L_0| < p log(r/s) for all pairs r>s of the grids", okD,
           "min of 1 - |L_0|/(p log(r/s)) = %s" % mp.nstr(margin, 3))

    # ---- explicit step across the gap
    okG = True
    for hh in ['0.01', '0.2', '0.5', '0.9', '0.999']:
        h = mp.mpf(hh)
        H = -h * h
        for p in ps:
            a = f0(p, 1 - h, H)
            b = f0(p, 1 + h, H)
            h0 = mp.gamma(2 * p + 1) / mp.gamma(p + 1) ** 2
            okG = okG and abs(a - (1 - h) ** p * h0) < mp.mpf('1e-12') * a and abs(b - (1 + h) ** p * h0) < mp.mpf('1e-12') * b
            okG = okG and (b > a) and ((1 + h) ** (-2 * p) * b < (1 - h) ** (-2 * p) * a)
    report("C3 f_0(1-h) = (1-h)^p h_0(0), f_0(1+h) = (1+h)^p h_0(0), and both inequalities across the gap", okG)

    # ---- E: one-sided derivative at the boundary radii (information only)
    worst = mp.mpf(0)
    for (H, r, sgn) in [(mp.mpf('-0.25'), mp.mpf('0.5'), -1), (mp.mpf('-0.25'), mp.mpf('1.5'), 1)]:
        for p in [mp.mpf(1), mp.mpf('1.5'), mp.mpf(3)]:
            eps = mp.mpf('1e-6')
            # one-sided second-order difference into the admissible side
            num = sgn * (-3 * f0(p, r, H) + 4 * f0(p, r + sgn * eps, H) - f0(p, r + 2 * sgn * eps, H)) / (2 * eps)
            frm = f0prime_formula(p, r, H)
            worst = max(worst, abs(num - frm) / abs(frm))
    print("INFO  E  one-sided derivative at r = 1-h, 1+h agrees with the formula: max rel. diff %s" % mp.nstr(worst, 3))

    print("ALL PASS" if OK else "SOME FAILED")
    return 0 if OK else 1


if __name__ == "__main__":
    sys.exit(main())
