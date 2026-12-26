#!/usr/bin/env python3
"""Referee F1-core, script 4: Section 4 (reduction of Theorem 1.2 to the polynomials Q_j).

  A. EXACT  prod_{i<j} ((m-i)^2 - k^2) = j!^2 C(m-k,j) C(m+k,j), 0 <= j,k <= m <= 40.
  B. EXACT  the decomposition (eq:decomp) as an identity that is linear in the values phi(k^2):
            sum_{|k|<=m} c_|k| phi(k^2) z^k = (1/n) sum_j j!^2 a_j Q_j(z), a_j = (-1)^j phi[nu_0..nu_j],
            verified for each unit vector of values (hence for all phi), 2 <= n <= 14, in rational arithmetic.
  C. EXACT  Q_0 = n F_n, Q_m = n, and Q_j = (j+1) T_{m-j}^{j+1} (eq:QT) coefficientwise, 2 <= n <= 30.
  D. EXACT  Q_j >= 0 (taken as a black box in this report; independent spot check):
            (i) Sturm/square-free test of the polynomial in x = cos(theta) for 2 <= n <= 10;
            (ii) exact rational evaluation at 101 rational points x in [-1,1], 2 <= n <= 26.
  E. NUMERICAL (320 digits for the divided differences, 40 digits for the sums) Theorem 1.2 for test
            functions phi satisfying (eq:cm): signs of a_j, mean value theorem at the end point 0,
            nonnegativity and strictness of the cosine sum on a grid; functions that are not differentiable
            at nu = 0 are included.
  F. INFO   for n = 3, 4 monotonicity of order m-1 only is not enough (two explicit examples); not claimed in the paper.
  G. EXACT  the extreme rays (c-nu)_+^{m-1}, 0 < c <= m^2, of the cone of admissible functions (limits of admissible
            functions): a_j >= 0 and the cosine sum is >= 0; this is the sharpest test of Theorem 1.2.
Run time: about 25 seconds.
"""
import sys
from fractions import Fraction as Fr
from math import comb, factorial
import mpmath as mp
import sympy as sp

OK = True


def report(name, ok, extra=""):
    global OK
    OK = OK and bool(ok)
    print(("PASS  " if ok else "FAIL  ") + name + ("   " + extra if extra else ""))


def Qcoef(n, j):
    """coefficients A_k (0<=k<=m) of Q_j = sum_{|k|<=m-j} A_|k| e^{ik theta} (zero for k > m-j)."""
    m = n - 1
    return [(n - k) * comb(m - k, j) * comb(m + k, j) if k <= m - j else 0 for k in range(0, m + 1)]


def divided_differences(nodes, vals):
    """returns [f[x0], f[x0,x1], ..., f[x0..xm]] (works for Fractions and mpf)."""
    k = len(nodes)
    table = list(vals)
    out = [table[0]]
    for order in range(1, k):
        table = [(table[i + 1] - table[i]) / (nodes[i + order] - nodes[i]) for i in range(k - order)]
        out.append(table[0])
    return out


def part_A():
    ok = True
    for m in range(1, 41):
        for j in range(0, m + 1):
            for k in range(0, m + 1):
                lhs = 1
                for i in range(j):
                    lhs *= (m - i) ** 2 - k ** 2
                rhs = factorial(j) ** 2 * comb(m - k, j) * comb(m + k, j)
                if lhs != rhs:
                    ok = False
                if k > m - j and lhs != 0:
                    ok = False
    report("A  EXACT  product identity and vanishing for k > m-j, m <= 40", ok)


def part_B():
    ok = True
    for n in range(2, 15):
        m = n - 1
        nodes = [Fr((m - i) ** 2) for i in range(0, m + 1)]      # nu_i = (m-i)^2, value index k = m-i
        Q = [Qcoef(n, j) for j in range(0, m + 1)]
        for k0 in range(0, m + 1):
            # phi(k^2) = 1 if k = k0 else 0
            vals = [Fr(1) if (m - i) == k0 else Fr(0) for i in range(0, m + 1)]
            dd = divided_differences(nodes, vals)
            a = [(-1) ** j * dd[j] for j in range(0, m + 1)]
            for k in range(0, m + 1):
                lhs = Fr(n - k, n) * (1 if k == k0 else 0)
                rhs = sum(Fr(factorial(j) ** 2) * a[j] * Q[j][k] for j in range(0, m + 1)) / n
                if lhs != rhs:
                    ok = False
    report("B  EXACT  decomposition (eq:decomp) for arbitrary values phi(k^2), 2 <= n <= 14", ok)


def part_C():
    ok = True
    for n in range(2, 31):
        m = n - 1
        if Qcoef(n, 0) != [n - k for k in range(0, m + 1)]:
            ok = False
        if Qcoef(n, m) != [n] + [0] * m:
            ok = False
        for j in range(0, m + 1):
            N = m - j
            lam = j + 1
            A = Qcoef(n, j)
            for k in range(0, m + 1):
                if k <= N:
                    # (lam+1)_{N-k}/(N-k)! * (lam)_{N+k}/(N+k)!
                    t1 = Fr(sp.rf(lam + 1, N - k), factorial(N - k))
                    t2 = Fr(sp.rf(lam, N + k), factorial(N + k))
                    T = t1 * t2
                else:
                    T = Fr(0)
                if (j + 1) * T != A[k]:
                    ok = False
    report("C  EXACT  Q_0 = n F_n, Q_m = n, Q_j = (j+1) T_{m-j}^{j+1}, 2 <= n <= 30", ok)


def cheb_poly_x(A):
    """A_0 + 2 sum_k A_k T_k(x) as a sympy Poly in x."""
    x = sp.symbols('x')
    expr = A[0] + 2 * sum(A[k] * sp.chebyshevt(k, x) for k in range(1, len(A)))
    return sp.Poly(sp.expand(expr), x)


def part_D():
    x = sp.symbols('x')
    ok = True
    for n in range(2, 11):
        m = n - 1
        for j in range(0, m + 1):
            P = cheb_poly_x(Qcoef(n, j))
            if P.eval(1) <= 0:
                ok = False
            if P.degree() == 0:
                continue
            # no root of odd multiplicity in the open interval (-1,1)
            _, facs = sp.sqf_list(P.as_expr(), x)
            for (fac, mult) in facs:
                if mult % 2 == 1:
                    fp = sp.Poly(fac, x)
                    if fp.degree() == 0:
                        continue
                    cnt = fp.count_roots(-1, 1)
                    # count_roots counts roots in the closed interval; remove end points
                    if fp.eval(-1) == 0:
                        cnt -= 1
                    if fp.eval(1) == 0:
                        cnt -= 1
                    if cnt != 0:
                        ok = False
    report("D1 EXACT  Q_j >= 0 on [-pi,pi] by a square-free/Sturm test, 2 <= n <= 10, 0 <= j <= m", ok)
    ok = True
    xs = [Fr(i, 50) for i in range(-50, 51)]
    for n in range(2, 27):
        m = n - 1
        for j in range(0, m + 1):
            A = Qcoef(n, j)
            for xv in xs:
                # Clenshaw-free direct recurrence T_{k+1} = 2x T_k - T_{k-1}
                T0, T1 = Fr(1), xv
                val = Fr(A[0])
                if m >= 1:
                    val += 2 * A[1] * T1
                for k in range(2, m + 1):
                    T0, T1 = T1, 2 * xv * T1 - T0
                    if A[k]:
                        val += 2 * A[k] * T1
                if val < 0:
                    ok = False
    report("D2 EXACT  Q_j(theta) >= 0 at cos(theta) = i/50, |i| <= 50, 2 <= n <= 26", ok)


def cosine_sum_min(n, phivals, ngrid=721):
    """min over a grid of theta in [0,pi] of sum_{|k|<=m} c_|k| phi(k^2) e^{ik theta} (40 digits)."""
    m = n - 1
    c = [mp.mpf(n - k) / n for k in range(0, m + 1)]
    best = None
    arg = None
    for g in range(ngrid):
        th = mp.pi * g / (ngrid - 1)
        val = c[0] * phivals[0] + 2 * sum(c[k] * phivals[k] * mp.cos(k * th) for k in range(1, m + 1))
        if best is None or val < best:
            best, arg = val, th
    return best, arg


def part_E():
    okA = True     # a_j >= 0
    okS = True     # cosine sum >= 0
    okM = True     # mean value point inside (nu_j, nu_0)
    okStrict = True
    okDecomp = True
    count = 0
    worst_ratio = None
    for n in range(2, 11):
        m = n - 1
        M2 = m * m
        tests = []
        # (name, function of nu (mpf) , strict?)
        tests.append(("exp(-0.37 nu)", lambda v: mp.exp(-mp.mpf('0.37') * v), True))
        tests.append(("exp(-3 nu)", lambda v: mp.exp(-3 * v), True))
        tests.append(("(m^2-nu)^m", lambda v, M2=M2, m=m: (M2 - v) ** m, True))
        tests.append(("(m^2-nu)^(m-1)", lambda v, M2=M2, m=m: (M2 - v) ** (m - 1) if m > 1 else mp.mpf(1), False))
        tests.append(("(m^2-nu)^(m-1/2)", lambda v, M2=M2, m=m: (M2 - v) ** (m - mp.mpf(1) / 2), True))
        tests.append(("(m^2+1-nu)^(m+1/3)", lambda v, M2=M2, m=m: (M2 + 1 - v) ** (m + mp.mpf(1) / 3), True))
        tests.append(("1/(1+nu)^2", lambda v: 1 / (1 + v) ** 2, True))
        tests.append(("(m-sqrt nu)^m", lambda v, m=m: (m - mp.sqrt(v)) ** m, True))                     # not differentiable at 0
        tests.append(("cosh(0.8(m-sqrt nu))-1", lambda v, m=m: mp.cosh(mp.mpf('0.8') * (m - mp.sqrt(v))) - 1, True))
        tests.append(("exp(-sqrt nu)", lambda v: mp.exp(-mp.sqrt(v)), True))                               # not differentiable at 0
        for (name, fn, strict) in tests:
            count += 1
            mp.mp.dps = 320
            nodes = [mp.mpf((m - i) ** 2) for i in range(0, m + 1)]
            vals = [fn(v) for v in nodes]
            dd = divided_differences(nodes, vals)
            a = [(-1) ** j * dd[j] for j in range(0, m + 1)]
            scale = max(abs(v) for v in vals)
            for j in range(0, m + 1):
                if a[j] < -scale * mp.mpf(10) ** (-250):
                    okA = False
            if strict and not (a[m] > 0):
                okStrict = False
            # decomposition, numerically at a few theta
            for th in [mp.mpf(0), mp.mpf('0.7'), mp.pi / 2, mp.mpf(3), mp.pi]:
                lhs = sum(mp.mpf(n - abs(k)) / n * fn(mp.mpf(k * k)) * mp.cos(k * th) for k in range(-m, m + 1))
                rhs = mp.mpf(0)
                for j in range(0, m + 1):
                    A = Qcoef(n, j)
                    Qj = A[0] + 2 * sum(A[k] * mp.cos(k * th) for k in range(1, m + 1))
                    rhs += mp.factorial(j) ** 2 * a[j] * Qj
                rhs /= n
                if abs(lhs - rhs) > scale * mp.mpf(10) ** (-200):
                    okDecomp = False
            # mean value theorem for exp(-t nu): a_j = t^j e^{-t xi}/j!
            if name.startswith("exp(-0.37"):
                t = mp.mpf('0.37')
                for j in range(1, m + 1):
                    xi = -mp.log(a[j] * mp.factorial(j) / t ** j) / t
                    if not (nodes[j] < xi < nodes[0]):
                        okM = False
            mp.mp.dps = 40
            phivals = [fn(mp.mpf(k * k)) for k in range(0, m + 1)]
            best, arg = cosine_sum_min(n, phivals)
            if best < -mp.mpf(10) ** (-30) * max(abs(v) for v in phivals):
                okS = False
            if strict:
                # strict positivity: at least the term j = m, i.e. m!^2 a_m
                lower = mp.factorial(m) ** 2 * a[m]
                if not (best >= lower * (1 - mp.mpf(10) ** (-20))):
                    okStrict = False
                ratio = best / lower
                worst_ratio = ratio if worst_ratio is None else min(worst_ratio, ratio)
    mp.mp.dps = 40
    report("E1 NUMERICAL a_j >= 0 for %d test functions (2 <= n <= 10), 320 digits" % count, okA)
    report("E2 NUMERICAL decomposition (eq:decomp) at 5 angles for the same functions", okDecomp)
    report("E3 NUMERICAL mean value point xi_j in (nu_j, nu_0), also for j = m (end point 0), phi = exp(-0.37 nu)", okM)
    report("E4 NUMERICAL cosine sum >= 0 on 721 angles in [0,pi]", okS)
    report("E5 NUMERICAL strict case: a_m > 0 and min_theta(sum) >= m!^2 a_m", okStrict,
           "min of min_theta(sum)/(m!^2 a_m) = %s" % mp.nstr(worst_ratio, 6))


def part_F():
    # Monotonicity of order m-1 only is not enough for n = 3, 4 (limits of admissible functions of order m-1):
    #   n = 3 (m = 2): phi = 1 on [0,c), 0 on [c,4], 1 < c <= 4:  phi(0) = phi(1) = 1, phi(4) = 0,
    #                  sum = 1 + (4/3) cos(theta), equal to -1/3 at theta = pi;
    #   n = 4 (m = 3): phi = (4 - nu)_+ :  phi(0) = 4, phi(1) = 3, phi(4) = phi(9) = 0,
    #                  sum = 4 + (9/2) cos(theta), equal to -1/2 at theta = pi.
    v3 = Fr(1) + 2 * Fr(2, 3) * 1 * (-1) + 2 * Fr(1, 3) * 0 * 1
    v4 = Fr(4) + 2 * Fr(3, 4) * 3 * (-1) + 2 * Fr(2, 4) * 0 * 1 + 2 * Fr(1, 4) * 0 * (-1)
    print("INFO  F  order m-1 is not enough for n = 3, 4 (not claimed in the paper): "
          "step function, n=3: sum(pi) = %s;  (4-nu)_+, n=4: sum(pi) = %s" % (v3, v4))


def part_G():
    """Extreme rays.  For 0 < c <= m^2 the function (c - nu)_+^{m-1} is a uniform limit of functions
    phi_eps(nu) = int (t - nu)_+^{m-1} rho_eps(t) dt with continuous densities rho_eps >= 0, and these satisfy
    (eq:cm): (-1)^j phi_eps^{(j)} >= 0 for j <= m, with (-1)^m phi_eps^{(m)} = (m-1)! rho_eps.  So Theorem 1.2
    predicts  sum_k c_|k| (c - k^2)_+^{m-1} e^{ik theta} >= 0  and  a_j >= 0.  This is the sharpest test of the
    theorem (every admissible phi is a mixture of these functions and constants).  EXACT rational arithmetic."""
    ok_a = True
    ok_s = True
    ncase = 0
    min_ratio = None
    xs = [Fr(i, 40) for i in range(-40, 41)]
    for n in range(2, 13):
        m = n - 1
        nodes = [Fr((m - i) ** 2) for i in range(0, m + 1)]
        cs = sorted(set([Fr(i, 8) for i in range(1, 8 * m * m + 1)] + [Fr(k * k) for k in range(1, m + 1)]
                        + [Fr(k * k) + Fr(1, 1000) for k in range(0, m)] + [Fr(k * k) - Fr(1, 1000) for k in range(1, m + 1)]))
        if n > 8:
            cs = cs[::5] + [Fr(m * m)]
        for c in cs:
            ncase += 1
            if m == 1:
                phi = [Fr(1) if c > k * k else Fr(0) for k in range(0, m + 1)]
            else:
                phi = [max(c - k * k, Fr(0)) ** (m - 1) for k in range(0, m + 1)]
            dd = divided_differences(nodes, [phi[m - i] for i in range(0, m + 1)])
            a = [(-1) ** j * dd[j] for j in range(0, m + 1)]
            if any(v < 0 for v in a):
                ok_a = False
            for xv in xs:
                T0, T1 = Fr(1), xv
                val = phi[0] + 2 * Fr(n - 1, n) * phi[1] * T1
                for k in range(2, m + 1):
                    T0, T1 = T1, 2 * xv * T1 - T0
                    if phi[k]:
                        val += 2 * Fr(n - k, n) * phi[k] * T1
                if val < 0:
                    ok_s = False
                ratio = val / phi[0]
                if min_ratio is None or ratio < min_ratio[0]:
                    min_ratio = (ratio, n, c, xv)
    report("G1 EXACT  extreme rays (c-nu)_+^{m-1}: a_j >= 0, 2 <= n <= 12 (%d values of c)" % ncase, ok_a)
    report("G2 EXACT  extreme rays: cosine sum >= 0 at cos(theta) = i/40, |i| <= 40", ok_s,
           "smallest sum/phi(0) = %s at n=%d, c=%s, cos(theta)=%s" % (min_ratio[0], min_ratio[1], min_ratio[2], min_ratio[3]))


if __name__ == "__main__":
    part_A()
    part_B()
    part_C()
    part_D()
    part_E()
    part_F()
    part_G()
    print("ALL PASS" if OK else "SOME FAILED")
    sys.exit(0 if OK else 1)
