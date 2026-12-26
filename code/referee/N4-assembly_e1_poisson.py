"""N4-assembly (e), part 1: the Poisson summation statement of step 5 with its constants, and the integrating-factor identity.

Statement: omega in C^2[0,1] real, omega(1) = 0, omegahat(xi) = int_0^1 omega(x) cos(xi x) dx. Then
    sum_{|k|<=m} omega(|k|/m) e^{ik theta} = 2m sum_{l in Z} omegahat(m (theta + 2 pi l)).

Test functions (polynomials; omegahat in closed form by repeated integration by parts, the l-sum by Richardson extrapolation):
    T1 = (1-ax)(1-x^2)^2        corner of the even extension at 0, omega'(1) = 0 (the situation of the application)
    T2 = (1-x)(1+3x-x^3)        corners at 0 and at 1 (omega'(1) != 0): only omega(1) = 0 is needed
    T3 = 1 - x^2 + (x - x^2)/3  generic
Negative control: T4 = 1 - x/2 (omega(1) != 0): the formula with the terms k = +-m included FAILS by omega(1) cos(m theta);
    it holds (with symmetric summation over l) if the end terms are counted with weight 1/2. This shows the role of omega(1) = 0.
Also: the identity xi omegahat + lambda omegahat' = int_0^1 G(x) sin(xi x) dx, G = -omega' - lambda x omega, for the test functions,
and the sign of int_0^1 G sin(xi x) dx for nonincreasing G >= 0 / a counterexample when G(1) < 0.
"""
import mpmath as mp
import sympy as sp

mp.mp.dps = 40
X = sp.symbols("x")


def make(omega_expr):
    """Returns (omega as mp function, list of derivatives at 0 and 1 as mp numbers)."""
    P = sp.Poly(sp.expand(omega_expr), X)
    d0, d1 = [], []
    Q = P
    while not Q.is_zero:
        d0.append(mp.mpf(sp.Rational(Q.eval(0)).p) / mp.mpf(sp.Rational(Q.eval(0)).q))
        d1.append(mp.mpf(sp.Rational(Q.eval(1)).p) / mp.mpf(sp.Rational(Q.eval(1)).q))
        Q = Q.diff(X)
    coeffs = [mp.mpf(sp.Rational(c).p) / mp.mpf(sp.Rational(c).q) for c in P.all_coeffs()]
    f = lambda x: mp.polyval(coeffs, x)
    return f, d0, d1


def hat(d0, d1, xi):
    """int_0^1 omega cos(xi x) dx = Re sum_j (-1)^j [omega^(j)(1) e^{i xi} - omega^(j)(0)]/(i xi)^(j+1)  (xi != 0), exact for polynomials."""
    xi = mp.mpf(xi)
    e = mp.expj(xi)
    s = mp.mpc(0)
    ixi = mp.mpc(0, xi)
    p = ixi
    for j in range(len(d0)):
        s += (-1) ** j * (d1[j] * e - d0[j]) / p
        p *= ixi
    return s.real


def hat_quad(f, xi):
    xi = mp.mpf(xi)
    npan = max(4, int(abs(xi) / 3) + 1)
    pts = [mp.mpf(i) / npan for i in range(npan + 1)]
    return mp.quad(lambda x: f(x) * mp.cos(xi * x), pts)


def poisson_rhs(m, f, d0, d1, theta):
    theta = mp.mpf(theta)

    def term(l):
        xi = m * (theta + 2 * mp.pi * l)
        if abs(xi) < 12:          # the closed form cancels for small xi: use quadrature there
            return hat_quad(f, xi)
        return hat(d0, d1, xi)

    L0 = 6
    head = sum(term(l) for l in range(-L0, L0 + 1))
    # tail: cos(m(theta+2 pi l)) = cos(m theta), so the terms are rational functions of l: Richardson extrapolation works.
    # The terms l and -l are paired (needed only in the negative control, where the single terms decay like 1/l).
    tail = mp.nsum(lambda l: hat(d0, d1, m * (theta + 2 * mp.pi * l)) + hat(d0, d1, m * (theta - 2 * mp.pi * l)), [L0 + 1, mp.inf])
    return 2 * m * (head + tail)


def poisson_lhs(m, f, theta, end_weight=1):
    theta = mp.mpf(theta)
    s = f(mp.mpf(0))
    for k in range(1, m + 1):
        w = end_weight if k == m else 1
        s += 2 * w * f(mp.mpf(k) / m) * mp.cos(k * theta)
    return s


def main():
    ok = True
    thetas = [0, mp.mpf("0.013"), mp.mpf("0.2"), 1, mp.mpf("2.5"), mp.pi]
    for m in (1, 2, 5, 29, 30):
        a = sp.Rational(m, m + 1)
        tests = {
            "T1 (1-ax)(1-x^2)^2": (1 - a * X) * (1 - X ** 2) ** 2,
            "T2 (1-x)(1+3x-x^3)": (1 - X) * (1 + 3 * X - X ** 3),
            "T3 1-x^2+(x-x^2)/3": 1 - X ** 2 + (X - X ** 2) / 3,
        }
        for name, expr in tests.items():
            f, d0, d1 = make(expr)
            # cross-check of the closed form of omegahat against quadrature
            chk = max(abs(hat(d0, d1, xi) - hat_quad(f, xi)) for xi in (13, mp.mpf("37.3"), 150))
            worst = mp.mpf(0)
            for th in thetas:
                lhs = poisson_lhs(m, f, th)
                rhs = poisson_rhs(m, f, d0, d1, th)
                worst = max(worst, abs(lhs - rhs) / max(abs(lhs), mp.mpf(1)))
            flag = worst < mp.mpf(10) ** -25 and chk < mp.mpf(10) ** -30
            ok = ok and flag
            print("m=%2d %-22s omega'(0)=%s omega'(1)=%s: max |LHS-RHS| = %s  (closed form vs quadrature %s) %s"
                  % (m, name, mp.nstr(d0[1], 4), mp.nstr(d1[1], 4), mp.nstr(worst, 3), mp.nstr(chk, 3), "OK" if flag else "FAIL"))
    # negative control: omega(1) != 0
    m = 5
    f, d0, d1 = make(1 - X / 2)
    th = mp.mpf("0.7")
    rhs = poisson_rhs(m, f, d0, d1, th)
    lhs_full = poisson_lhs(m, f, th, 1)
    lhs_half = poisson_lhs(m, f, th, mp.mpf(1) / 2)
    print("negative control omega = 1 - x/2 (omega(1) = 1/2), m = 5, theta = 0.7: RHS - LHS(end terms full) = %s ; RHS - LHS(end terms half) = %s"
          % (mp.nstr(rhs - lhs_full, 8), mp.nstr(rhs - lhs_half, 3)))
    print("   expected difference for full end terms: -omega(1) cos(m theta) = %s" % mp.nstr(-mp.mpf(1) / 2 * mp.cos(m * th), 8))
    ok = ok and abs(rhs - lhs_half) < mp.mpf(10) ** -20 and abs(rhs - lhs_full + mp.mpf(1) / 2 * mp.cos(m * th)) < mp.mpf(10) ** -20

    # integrating-factor identity  xi*hat + lam*hat' = int G sin(xi x),  G = -omega' - lam x omega
    worst = mp.mpf(0)
    for expr, lam in (((1 - sp.Rational(29, 30) * X) * (1 - X ** 2) ** 2, 4), ((1 - X) * (1 + 3 * X - X ** 3), mp.mpf("2.7"))):
        f, d0, d1 = make(expr)
        fp, _, _ = make(sp.diff(expr, X))
        for xi in (mp.mpf("0.3"), 2, mp.mpf("7.7"), 31):
            h = hat_quad(f, xi)
            dh = -mp.quad(lambda x: x * f(x) * mp.sin(xi * x), [mp.mpf(i) / 12 for i in range(13)])
            Gint = mp.quad(lambda x: (-fp(x) - lam * x * f(x)) * mp.sin(xi * x), [mp.mpf(i) / 12 for i in range(13)])
            worst = max(worst, abs(xi * h + lam * dh - Gint))
            # derivative of hat by difference quotient as an independent check of the sign of hat'
            e = mp.mpf(10) ** -15
            dh2 = (hat_quad(f, xi + e) - hat_quad(f, xi - e)) / (2 * e)
            worst = max(worst, abs(dh - dh2))
    print("identity xi*omegahat + lambda*omegahat' = int_0^1 G sin(xi x) dx: max deviation", mp.nstr(worst, 3))
    ok = ok and worst < mp.mpf(10) ** -20

    # sine transform of a nonincreasing G >= 0 is >= 0; if G(1) < 0 it can be negative (the hypothesis G(1) >= 0 is needed)
    G1 = lambda x: (1 - x) ** 2 + mp.mpf("0.05")           # nonincreasing on [0,1], G(1) = 0.05 > 0
    G2 = lambda x: mp.mpf("0.3") - x                         # nonincreasing, G(1) = -0.7 < 0
    xs = [mp.mpf(i) / 4 for i in range(1, 161)]
    def st(G, xi):
        npan = max(4, int(xi / 3) + 1)
        return mp.quad(lambda x: G(x) * mp.sin(xi * x), [mp.mpf(i) / npan for i in range(npan + 1)])
    mp.mp.dps = 20
    mn1 = min(st(G1, xi) for xi in xs)
    mn2 = min(st(G2, xi) for xi in xs)
    print("min over xi in (0,40] of int_0^1 G sin(xi x) dx: G nonincreasing with G(1) > 0: %s (>= 0 expected);  G nonincreasing with G(1) < 0: %s (negative: hypothesis needed)"
          % (mp.nstr(mn1, 5), mp.nstr(mn2, 5)))
    ok = ok and mn1 > 0 and mn2 < 0

    # the hypothesis omega(1) = 0 of the integrating-factor lemma cannot be dropped:
    # omega = 1 - x/2, lambda = 1:  G = 1/2 - x(1 - x/2) = (1-x)^2/2 is nonincreasing on [0,1] with G(1) = 0, but omegahat(3 pi/2) < 0.
    mp.mp.dps = 30
    om = lambda x: 1 - x / 2
    G3 = lambda x: mp.mpf(1) / 2 - x * om(x)
    mono = all(G3(mp.mpf(i + 1) / 1000) <= G3(mp.mpf(i) / 1000) for i in range(1000))
    xi = 3 * mp.pi / 2
    val = mp.quad(lambda x: om(x) * mp.cos(xi * x), [0, mp.mpf(1) / 3, mp.mpf(2) / 3, 1])
    closed = mp.sin(xi) / (2 * xi) + (1 - mp.cos(xi)) / (2 * xi ** 2)
    bound = mp.mpf(3) / 4 * mp.exp(-xi ** 2 / 2)
    print("lemma without omega(1) = 0 is false: omega = 1 - x/2, lambda = 1: G nonincreasing: %s, G(1) = %s, omegahat(3pi/2) = %s (closed form %s) < 0 < omegahat(0) exp(-xi^2/2) = %s"
          % (mono, mp.nstr(G3(mp.mpf(1)), 3), mp.nstr(val, 8), mp.nstr(closed, 8), mp.nstr(bound, 3)))
    ok = ok and mono and G3(mp.mpf(1)) == 0 and val < 0 and abs(val - closed) < mp.mpf(10) ** -20
    print("ALL OK" if ok else "SOME FAILED")


if __name__ == "__main__":
    main()
