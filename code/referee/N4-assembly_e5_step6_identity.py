"""N4-assembly: the link between step 5 and step 8 (the formula of step 6), checked symbolically for arbitrary functions A_j.

For omega = (1 - a x) A_1 ... A_J, t = 1 - x^2, sigma_j = -t A_j'/(2 x A_j), sigma = sum sigma_j, D = (1 - a x)/t,
U = 2 a x - 1 + 2 x^2 D sigma and every constant s0, with mu = s0 + (sigma - s0)/x^2:
     d/dx( -omega' - 2 s0 x omega ) = -(2 x A/t) [ a sigma + x mu U - 2 x D (sigma + t sigma'/(2x)) ].
(Step 5 uses lambda = 2 s0 with s0 = sigma(0).)  Also: (x omega)' = -A U and omega' = -A (a + 2 x D sigma).
This is not part of steps 4, 5; it is checked here only because the hypothesis "G nonincreasing" of step 5 is passed on through it.
"""
import sympy as sp

x, a, s0 = sp.symbols("x a s0")


def check(J):
    fs = [sp.Function("A%d" % j)(x) for j in range(1, J + 1)]
    A = sp.Mul(*fs)
    t = 1 - x ** 2
    sig = sum(-t * sp.diff(f, x) / (2 * x * f) for f in fs)
    D = (1 - a * x) / t
    U = 2 * a * x - 1 + 2 * x ** 2 * D * sig
    mu = s0 + (sig - s0) / x ** 2
    om = (1 - a * x) * A
    lhs = sp.diff(-sp.diff(om, x) - 2 * s0 * x * om, x)
    rhs = -(2 * x * A / t) * (a * sig + x * mu * U - 2 * x * D * (sig + t * sp.diff(sig, x) / (2 * x)))
    r1 = sp.simplify(sp.expand((lhs - rhs) / A))
    r2 = sp.simplify(sp.expand((sp.diff(x * om, x) + A * U) / A))
    r3 = sp.simplify(sp.expand((sp.diff(om, x) + A * (a + 2 * x * D * sig)) / A))
    return r1 == 0 and r2 == 0 and r3 == 0


if __name__ == "__main__":
    res = []
    for J in (1, 2, 3):
        ok = check(J)
        res.append(ok)
        print("J = %d: the three identities hold for arbitrary functions A_j, symbolic a and s0: %s" % (J, "OK" if ok else "FAIL"))
    print("ALL OK" if all(res) else "SOME FAILED")
