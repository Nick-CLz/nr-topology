"""N4-assembly (d)/(e): the polynomial profile omega = (1 - a x)(1 - x^2)^J (all zeta_j >= 2) treated by step 5 itself.

With lambda = 2J (all sigma_j = 1) one has, symbolically,
     G' = d/dx(-omega' - 2 J x omega) = -(2 x A/t) * J * [ a - 3x + 4 a x^2 + 2 (J-1) x^3 D ],   A = (1-x^2)^J, t = 1-x^2, D = (1-ax)/t,
and a - 3x + 4 a x^2 >= 0 for all x iff a >= 3/4, i.e. m >= 3. So for m >= 3 the case "all zeta_j >= 2" of step 4 follows from
Poisson summation and the integrating-factor lemma alone, independently of Theorem thm:cosine (which covers every m >= 1).
Checks: the identity (sympy, J = 1..6, symbolic a); the conclusion omegahat(xi) >= omegahat(0) exp(-xi^2/(4J)) for
m in {4, 29, 30}, J in {1, 2, 3, 6} (closed form of omegahat), and the positivity of the trigonometric polynomial
S_J = sum c_|k| (m^2-k^2)^J e^{ik theta} against the lower bound 2 m^(2J+1) omegahat(0) sum_l exp(-m^2 (theta + 2 pi l)^2/(4J)).
For m = 2 (a = 2/3), J = 1 the monotonicity of G fails near x = 3/(8a), and so do the two lower bounds (reported; S_1 >= 0
still holds, with a zero at theta = pi): the hypothesis "G nonincreasing" cannot be dropped, and the tests can fail.
"""
import mpmath as mp
import sympy as sp

mp.mp.dps = 30
x, a = sp.symbols("x a")


def main():
    ok = True
    for J in range(1, 7):
        A = (1 - x ** 2) ** J
        om = (1 - a * x) * A
        G = -sp.diff(om, x) - 2 * J * x * om
        t = 1 - x ** 2
        D = (1 - a * x) / t
        rhs = -(2 * x * A / t) * J * (a - 3 * x + 4 * a * x ** 2 + 2 * (J - 1) * x ** 3 * D)
        if sp.simplify(sp.diff(G, x) - rhs) != 0:
            ok = False
            print("  identity fails for J =", J)
    print("identity G' = -(2xA/t) J [a - 3x + 4a x^2 + 2(J-1) x^3 D], J = 1..6, symbolic a:", "OK" if ok else "FAIL")

    for m in (2, 3, 4, 29, 30):
        av = mp.mpf(m) / (m + 1)
        for J in (1, 2, 3, 6):
            om = lambda xx: (1 - av * xx) * (1 - xx * xx) ** J
            dom = lambda xx: -av * (1 - xx * xx) ** J - (1 - av * xx) * 2 * J * xx * (1 - xx * xx) ** (J - 1)
            Gf = lambda xx: -dom(xx) - 2 * J * xx * om(xx)
            # monotonicity of G on a grid
            grid = [mp.mpf(i) / 2000 for i in range(2001)]
            gv = [Gf(g) for g in grid]
            max_inc = max(gv[i + 1] - gv[i] for i in range(2000))
            hat = lambda xi: mp.quad(lambda xx: om(xx) * mp.cos(xi * xx), mp.linspace(0, 1, max(3, int(xi / 4) + 2)))
            h0 = hat(0)
            worst = min((hat(xi) - h0 * mp.exp(-mp.mpf(xi) ** 2 / (4 * J))) / h0 for xi in [mp.mpf(j) / 2 for j in range(1, 61)])
            # the trigonometric polynomial against the lower bound
            n = m + 1
            wb = None
            for i in range(0, 201):
                th = mp.pi * i / 200
                S = sum((1 - mp.mpf(abs(k)) / n) * mp.mpf(m * m - k * k) ** J * mp.cos(k * th) for k in range(-m, m + 1))
                lb = 2 * mp.mpf(m) ** (2 * J + 1) * h0 * sum(mp.exp(-(m * (th + 2 * mp.pi * l)) ** 2 / (4 * J)) for l in (-1, 0, 1))
                r = (S - lb) / (2 * mp.mpf(m) ** (2 * J + 1) * h0)
                wb = r if wb is None else min(wb, r)
            mono = max_inc <= mp.mpf(10) ** -25
            print("m=%2d J=%d: G nonincreasing on the grid: %-5s (max increment %s); min [omegahat - bound]/omegahat(0) = %s; min [S_J - lower bound]/(2 m^(2J+1) omegahat(0)) = %s"
                  % (m, J, mono, mp.nstr(max_inc, 3), mp.nstr(worst, 3), mp.nstr(wb, 3)))
            if m >= 3:
                ok = ok and mono and worst >= -mp.mpf(10) ** -20 and wb >= -mp.mpf(10) ** -20
    print("ALL OK (m >= 3)" if ok else "SOME FAILED")


if __name__ == "__main__":
    main()
