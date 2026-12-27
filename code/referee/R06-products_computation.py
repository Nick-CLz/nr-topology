#!/usr/bin/env python3
"""Referee R06-products, part 1: symbolic check of the identity (eq:computation)
of Lemma lem:computation, for J = 1, 2, 3 and generic functions A_j.

Claim (paper, Lemma lem:computation).  A_1..A_J positive C^2 functions,
A = prod A_j, omega = (1 - a x) A, t = 1 - x^2,
    sigma_j = - t A_j' / (2 x A_j),  sigma = sum sigma_j,
    D = (1 - a x)/t,  U = 2 a x - 1 + 2 x^2 D sigma.
Then for every real constant s0, with mu = s0 + (sigma - s0)/x^2,

  d/dx( -omega' - 2 s0 x omega )
     = -(2 x A / t) [ a sigma + x mu U - 2 x D ( sigma + t sigma'/(2x) ) ].

The check is EXACT (computer algebra): the difference of the two sides is
simplified to 0 as a rational expression in x, a, s0 and the jets
A_j, A_j', A_j''.  Also checked: the intermediate formulas of the proof
(omega' = -A(a + 2 x D sigma), (x omega)' = -A U, D' = (2xD - a)/t and the
displayed expression for t/(2x) * omega''/A), and the form (eq:Gprime) with
mu = sum mu_j, d_j = t sigma_j'/(2x).
"""
import sympy as sp

x, a, s0 = sp.symbols('x a s0')
ok_all = True

for J in (1, 2, 3):
    Af = [sp.Function('A%d' % j)(x) for j in range(1, J + 1)]
    A = sp.Mul(*Af)
    t = 1 - x**2
    omega = (1 - a * x) * A
    sig = [-t * sp.diff(Aj, x) / (2 * x * Aj) for Aj in Af]
    sigma = sum(sig)
    D = (1 - a * x) / t
    U = 2 * a * x - 1 + 2 * x**2 * D * sigma
    mu = s0 + (sigma - s0) / x**2
    lhs = sp.diff(-sp.diff(omega, x) - 2 * s0 * x * omega, x)
    rhs = -(2 * x * A / t) * (a * sigma + x * mu * U
                              - 2 * x * D * (sigma + t * sp.diff(sigma, x) / (2 * x)))

    # replace the jets by independent symbols so that the test is a rational identity
    subs = {}
    syms = []
    for j, Aj in enumerate(Af, 1):
        A0, A1, A2 = sp.symbols('A%d_0 A%d_1 A%d_2' % (j, j, j))
        subs[sp.diff(Aj, x, 2)] = A2
        subs[sp.diff(Aj, x)] = A1
        subs[Aj] = A0
        syms += [A0, A1, A2]

    def jets(e):
        e = e.doit()
        # substitute highest derivatives first
        for j, Aj in enumerate(Af, 1):
            e = e.subs(sp.Derivative(Aj, (x, 2)), subs[sp.diff(Aj, x, 2)])
        for j, Aj in enumerate(Af, 1):
            e = e.subs(sp.Derivative(Aj, x), subs[sp.diff(Aj, x)])
        for j, Aj in enumerate(Af, 1):
            e = e.subs(Aj, subs[Aj])
        return e

    diff_main = sp.cancel(sp.together(jets(lhs - rhs)))
    ok = (diff_main == 0)
    ok_all &= ok
    print('J = %d: eq:computation, lhs - rhs = %s  -> %s' % (J, diff_main, 'OK' if ok else 'FAIL'))

    # intermediate formulas of the proof
    c1 = sp.cancel(sp.together(jets(sp.diff(omega, x) + A * (a + 2 * x * D * sigma))))
    c2 = sp.cancel(sp.together(jets(sp.diff(x * omega, x) + A * U)))
    c3 = sp.cancel(sp.together(sp.diff(D, x) - (2 * x * D - a) / t))
    disp = (2 * a * sigma + 2 * x * D * sigma**2 - t * D * sigma / x
            - 2 * x * D * sigma - t * D * sp.diff(sigma, x))
    c4 = sp.cancel(sp.together(jets(t / (2 * x) * sp.diff(omega, x, 2) / A - disp)))
    ok2 = (c1 == 0 and c2 == 0 and c3 == 0 and c4 == 0)
    ok_all &= ok2
    print('       intermediate formulas (omega\', (x omega)\', D\', omega\'\'): %s %s %s %s -> %s'
          % (c1, c2, c3, c4, 'OK' if ok2 else 'FAIL'))

    # negative control: with mu replaced by sigma the identity must fail
    rhs_bad = -(2 * x * A / t) * (a * sigma + x * sigma * U
                                  - 2 * x * D * (sigma + t * sp.diff(sigma, x) / (2 * x)))
    ctrl = sp.cancel(sp.together(jets(lhs - rhs_bad)))
    ok_ctrl = (ctrl != 0)
    ok_all &= ok_ctrl
    print('       negative control (mu -> sigma) is nonzero: %s' % ('OK' if ok_ctrl else 'FAIL'))

    # the form (eq:Gprime): s0 = sum of constants s_j, mu = sum mu_j, sum d_j
    sj = sp.symbols('s1:%d' % (J + 1))
    mu_j = [sj[j] + (sig[j] - sj[j]) / x**2 for j in range(J)]
    d_j = [t * sp.diff(sig[j], x) / (2 * x) for j in range(J)]
    S0 = sum(sj)
    G = -sp.diff(omega, x) - 2 * S0 * x * omega
    rhsG = -(2 * x * A / t) * (a * sigma + x * sum(mu_j) * U - 2 * x * D * (sigma + sum(d_j)))
    c5 = sp.cancel(sp.together(jets(sp.diff(G, x) - rhsG)))
    ok3 = (c5 == 0)
    ok_all &= ok3
    print('       eq:Gprime with lambda = 2*sum s_j, mu = sum mu_j, sum d_j: %s -> %s'
          % (c5, 'OK' if ok3 else 'FAIL'))

# A concrete instance: A_j = 1 - x^2 gives sigma_j = 1 identically.
Aj = 1 - x**2
print('sigma_j for A_j = 1 - x^2:', sp.simplify(-(1 - x**2) * sp.diff(Aj, x) / (2 * x * Aj)))

print('ALL OK' if ok_all else 'SOME CHECK FAILED')
