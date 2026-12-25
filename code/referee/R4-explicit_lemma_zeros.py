"""R4-explicit: exact / symbolic checks of Lemma lem:zeros (paper, Section 8).

Everything in this script is EXACT (sympy rational / integer arithmetic), no floating point.

For m = 1..MSYM (default 8) and every 0 <= k <= m, with N = m - k and
    p_k(t) = sum_{b=0}^{N} C(m,b) C(m,b+k) t^b :

 (a) Szego (4.3.2) as quoted in the paper,
        S(x) := sum_{nu=0}^{N} C(m,N-nu) C(m,nu) ((x-1)/2)^nu ((x+1)/2)^(N-nu),
     agrees with THREE independent definitions of the Jacobi polynomial P_N^{(k,k)}:
       - sympy's jacobi(N,k,k,x),
       - Rodrigues' formula  (-1)^N/(2^N N!) (1-x)^(-k) (1+x)^(-k) d^N/dx^N [ (1-x)^(k+N) (1+x)^(k+N) ],
       - the hypergeometric sum  C(N+k,N) sum_j C(N,j) (N+2k+1)_j/(k+1)_j ((x-1)/2)^j.
 (b) S(x) = ((x+1)/2)^N p_k((x-1)/(x+1))   (identity of polynomials in x).
 (c) p_k has exactly N real roots in (-oo,0), counted by Sturm sequences, it is squarefree
     (gcd(p_k,p_k') = 1), and p_k(0) != 0: so N distinct negative real zeros, no others.
 (d) sum of the a_{k,i} = [t^(N-1)] p_k / [t^N] p_k = m (m-k)/(k+1); leading coefficient C(m,k).
 (e) h_k(y) = e^{-(m-k) y} p_k(e^{2y}) agrees with the coefficient of w^k in
     (2 cosh y + w + 1/w)^m  (formula (eq:hk)), with T = e^y a symbol.
 (f) palindromy C(m,b)C(m,b+k) = C(m,N-b)C(m,N-b+k), i.e. h_k(y) = sum_b coeff * cosh((N-2b) y),
     and the derivative formula h_k'(y) = sum_b coeff*(N-2b)*sinh((N-2b) y) has only terms >= 0 for y >= 0.
 (g) (m-k) - h_k'/h_k = 2N - 2 t p_k'(t)/p_k(t)  at t = e^{2y}  (rational identity; this is
     sum_i 2 a_i/(a_i + t) once p_k = C(m,k) prod (t + a_i)).
 (h) the two-sided bound (eq:beta): for a grid of rational t = e^{2y} > 0 (including t < 1, i.e. y < 0)
        2 s1/t - 2 s1^2/t^2 <= beta_k <= 2 s1/t,     beta_k := 2N - 2 t p_k'(t)/p_k(t),
     in exact rational arithmetic; also sum a_i^2 = s1^2 - 2 e2 <= s1^2 with e2 >= 0.

Then (c),(d),(f),(h) are repeated (exactly) for all m up to MBIG (default 40).

Run:  python3 R4-explicit_lemma_zeros.py
"""
import sys
import time
from fractions import Fraction
from math import comb

import sympy as sp

MSYM = 8
MBIG = 40

x, t, T, w = sp.symbols('x t T w')


def p_poly(m, k):
    N = m - k
    return sp.Poly(sum(comb(m, b) * comb(m, b + k) * t**b for b in range(N + 1)), t, domain='ZZ')


def szego_432(m, k):
    N = m - k
    return sp.expand(sum(sp.binomial(m, N - nu) * sp.binomial(m, nu)
                         * ((x - 1) / 2)**nu * ((x + 1) / 2)**(N - nu) for nu in range(N + 1)))


def rodrigues(N, k):
    f = (1 - x)**(k + N) * (1 + x)**(k + N)
    d = sp.diff(f, x, N) if N > 0 else f
    return sp.expand(sp.cancel(sp.Rational((-1)**N, 2**N * sp.factorial(N)) * d / ((1 - x)**k * (1 + x)**k)))


def hypergeom_def(N, k):
    # P_N^{(a,b)}(x) = C(N+a,N) 2F1(-N, N+a+b+1; a+1; (1-x)/2), a = b = k
    s = 0
    for j in range(N + 1):
        s += (sp.rf(-N, j) * sp.rf(N + 2 * k + 1, j) / (sp.rf(k + 1, j) * sp.factorial(j))) * ((1 - x) / 2)**j
    return sp.expand(sp.binomial(N + k, N) * s)


def check_symbolic(m):
    bad = 0
    for k in range(m + 1):
        N = m - k
        S = szego_432(m, k)
        # (a)
        J = sp.expand(sp.jacobi(N, k, k, x))
        R = rodrigues(N, k)
        Hg = hypergeom_def(N, k)
        if sp.expand(S - J) != 0:
            bad += 1; print('  FAIL (a) sympy jacobi', m, k)
        if sp.expand(S - R) != 0:
            bad += 1; print('  FAIL (a) Rodrigues', m, k)
        if sp.expand(S - Hg) != 0:
            bad += 1; print('  FAIL (a) hypergeometric', m, k)
        # (b)
        pk = p_poly(m, k)
        rhs = sp.cancel(((x + 1) / 2)**N * pk.as_expr().subs(t, (x - 1) / (x + 1)))
        if sp.expand(S - rhs) != 0:
            bad += 1; print('  FAIL (b)', m, k)
        # (e)  coefficient of w^k in (T + 1/T + w + 1/w)^m  vs  T^{-(m-k)} p_k(T^2)
        full = sp.expand((T + 1 / T + w + 1 / w)**m * w**m)       # polynomial in w
        coeff = sp.Poly(full, w).coeff_monomial(w**(m + k))
        hk = sp.expand(T**(-(m - k)) * pk.as_expr().subs(t, T**2))
        if sp.simplify(coeff - hk) != 0:
            bad += 1; print('  FAIL (e)', m, k)
        # (g)  d/dy log h_k with T = e^y:  T d/dT
        if N >= 1:
            lhs = (m - k) - sp.cancel(T * sp.diff(hk, T) / hk)
            pe = pk.as_expr()
            rhs_g = (2 * N - 2 * t * sp.diff(pe, t) / pe).subs(t, T**2)
            if sp.cancel(lhs - rhs_g) != 0:
                bad += 1; print('  FAIL (g)', m, k)
    return bad


def check_exact(m, tgrid):
    """(c), (d), (f), (h) in exact arithmetic."""
    bad = 0
    for k in range(m + 1):
        N = m - k
        coeffs = [comb(m, b) * comb(m, b + k) for b in range(N + 1)]        # ascending, positive integers
        pk = sp.Poly(sum(c * t**b for b, c in enumerate(coeffs)), t, domain='ZZ')
        # (d)
        if coeffs[-1] != comb(m, k):
            bad += 1; print('  FAIL (d) leading coefficient', m, k)
        s1 = Fraction(m * (m - k), k + 1)
        if N >= 1:
            if Fraction(coeffs[N - 1], coeffs[N]) != s1:
                bad += 1; print('  FAIL (d) sum of roots', m, k)
            # the paper's expression  C(m,k+1) C(m,m-1)/C(m,k)
            if Fraction(comb(m, k + 1) * comb(m, m - 1), comb(m, k)) != s1:
                bad += 1; print('  FAIL (d) paper expression', m, k)
        else:
            if s1 != 0:
                bad += 1; print('  FAIL (d) s1(m) != 0', m)
        # (c)  Sturm count on (-oo, 0), squarefree, p(0) != 0
        if N >= 1:
            nneg = pk.count_roots(-sp.oo, 0)
            nall = pk.count_roots(-sp.oo, sp.oo)
            sqf = sp.gcd(pk, pk.diff(t)).degree() == 0
            if not (nneg == N and nall == N and sqf and coeffs[0] != 0):
                bad += 1; print('  FAIL (c)', m, k, nneg, nall, sqf)
        # (f)
        if any(coeffs[b] != coeffs[N - b] for b in range(N + 1)):
            bad += 1; print('  FAIL (f) palindromy', m, k)
        # (h)
        if N >= 1:
            e2 = Fraction(coeffs[N - 2], coeffs[N]) if N >= 2 else Fraction(0)
            sum_a2 = s1 * s1 - 2 * e2
            if not (e2 >= 0 and 0 < sum_a2 <= s1 * s1):
                bad += 1; print('  FAIL (h) sum a^2', m, k)
            for tv in tgrid:
                pv = sum(c * tv**b for b, c in enumerate(coeffs))
                dv = sum(b * c * tv**(b - 1) for b, c in enumerate(coeffs) if b >= 1)
                beta = 2 * N - 2 * tv * dv / pv
                up = 2 * s1 / tv
                lo = up - 2 * s1 * s1 / tv**2
                # sharper intermediate lower bound with sum a_i^2 in place of s1^2
                lo2 = up - 2 * sum_a2 / tv**2
                if not (lo <= lo2 <= beta <= up and beta > 0):
                    bad += 1; print('  FAIL (h) two-sided bound', m, k, tv)
        else:
            pass
    return bad


if __name__ == '__main__':
    t0 = time.time()
    total_bad = 0
    print(f'[1] symbolic identities (a),(b),(e),(g) for m = 1..{MSYM}, all 0 <= k <= m')
    for m in range(1, MSYM + 1):
        b = check_symbolic(m)
        total_bad += b
        print(f'  m={m}: failures={b}')
    tgrid = [Fraction(a, b) for a, b in
             [(1, 1000), (1, 50), (1, 7), (1, 2), (9, 10), (1, 1), (11, 10), (2, 1), (5, 1), (17, 1),
              (100, 1), (1234, 1), (10**5, 1), (10**9, 1)]]
    print(f'[2] exact checks (c),(d),(f),(h) for m = 1..{MBIG}, all 0 <= k <= m; '
          f'{len(tgrid)} rational values of t = e^(2y) in [1e-3, 1e9]')
    for m in range(1, MBIG + 1):
        b = check_exact(m, tgrid)
        total_bad += b
        if m <= 8 or m % 8 == 0 or b:
            print(f'  m={m}: failures={b}')
    print(f'TOTAL failures = {total_bad}   (elapsed {time.time() - t0:.1f} s)')
    sys.exit(1 if total_bad else 0)
