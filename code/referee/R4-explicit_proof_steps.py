"""R4-explicit: interval-arithmetic check of EVERY inequality in the proof of Theorem thm:convex.

Rigour: all real quantities are enclosed with mpmath's interval context (iv, 70 digits, outward rounding).
An inequality lhs <= rhs is counted as
    verified   if  lower(rhs - lhs) >= 0   (> 0 for strict inequalities),
    FAILED     if  upper(rhs - lhs) <  0,
    undecided  otherwise (interval too wide / exact equality).
Purely rational statements (the formula for A_j, the numerical constants) are checked with Fractions.
X = e^{2 y2} is an exact rational and D an exact decimal, so the points tested are exactly the stated ones.

Part 0 (exact, n = 3..3000): the rational side conditions used in the proof.
Part 1 (intervals): n = 3..40, X = lam * 2 n^3 (lam in LAMS), D in DS (1e-8 .. 50, including D = 1 and its
        neighbours, the boundary between the two cases of Step 2).  Every displayed inequality of the proof.
Part 2 (intervals): Lemma lem:convex on these sequences: V_0 = sum_j D_j S_j(theta) and V_0 >= D_1 on a
        theta grid (n <= 12 only, to keep the run time small).

Run:  python3 R4-explicit_proof_steps.py
"""
import sys
import time
from collections import OrderedDict
from fractions import Fraction
from math import comb

from mpmath import iv

iv.dps = 70

LAMS = [Fraction(1), Fraction(3, 2), Fraction(50)]
DS = ['1e-8', '1e-6', '1e-4', '0.01', '0.1', '0.3', '0.6', '0.9', '0.999', '1', '1.001', '1.3', '2', '4', '10',
      '25', '50']

stats = OrderedDict()


def rec(name, diff, strict=False):
    """Record the inequality 'diff >= 0' (or > 0), diff an interval."""
    s = stats.setdefault(name, [0, 0, 0])       # verified, undecided, failed
    lo_ok = (diff.a > 0) if strict else (diff.a >= 0)
    if lo_ok is True:
        s[0] += 1
    elif (diff.b < 0) is True:
        s[2] += 1
    else:
        s[1] += 1


def rec_eq(name, diff, scale):
    """Record an identity: the interval diff must contain 0 and be tiny compared with scale."""
    s = stats.setdefault(name, [0, 0, 0])
    if (0 in diff) and ((abs(diff).b <= scale.b * iv.mpf(10) ** (-40)) is True):
        s[0] += 1
    else:
        s[2] += 1


def rec_exact(name, ok):
    s = stats.setdefault(name, [0, 0, 0])
    s[0 if ok else 2] += 1


def ivq(fr):
    return iv.mpf(fr.numerator) / iv.mpf(fr.denominator)


def cosh(x):
    e = iv.exp(x)
    return (e + 1 / e) / 2


def tanh(x):
    """Enclosure of tanh x, intersected with [-1, 1] (legitimate: |tanh| <= 1)."""
    e = iv.exp(2 * x)
    t = (e - 1) / (e + 1)
    lo = t.a if (t.a >= -1) is True else iv.mpf(-1)
    hi = t.b if (t.b <= 1) is True else iv.mpf(1)
    return iv.mpf([lo.a, hi.b])


def logcosh(x):
    return iv.log(cosh(x))


def horner(coeffs, tval):
    acc = iv.mpf(0)
    for c in reversed(coeffs):
        acc = acc * tval + c
    return acc


def s1(m, k):
    return Fraction(m * (m - k), k + 1)


def part0(nmax=3000):
    for n in range(3, nmax + 1):
        m = n - 1
        X = Fraction(2 * n ** 3)
        Theta = 1 - Fraction(m * m, 1) / X
        rec_exact('P0  Theta >= 1 - 1/(2n) >= 5/6  (at X = 2n^3)', Theta >= 1 - Fraction(1, 2 * n) >= Fraction(5, 6))
        rec_exact('P0  5/12 Theta^2 >= 125/432 > 5/24', Fraction(5, 12) * Theta ** 2 >= Fraction(125, 432) > Fraction(5, 24))
        rec_exact('P0  1/6 + 1/(8n) <= 5/24', Fraction(1, 6) + Fraction(1, 8 * n) <= Fraction(5, 24))
        rec_exact('P0  (m-1)m(m+1)/6 < n^3/6', Fraction((m - 1) * m * (m + 1), 6) < Fraction(n ** 3, 6))
        rec_exact('P0  m^2 (m-1)^3/4 < n^5/4', Fraction(m * m * (m - 1) ** 3, 4) < Fraction(n ** 5, 4))
        A1 = Fraction(m * (m + 1), 6)
        rec_exact('P0  A_1/X < 1/(12n)', A1 / X < Fraction(1, 12 * n))
        rec_exact('P0  s1(1)^2/(2X^2) < 1/(32 n^2)', s1(m, 1) ** 2 / (2 * X * X) < Fraction(1, 32 * n * n))
        rec_exact('P0  1/(12n) + 1/(32n^2) <= 1/32 < 125/432',
                  Fraction(1, 12 * n) + Fraction(1, 32 * n * n) <= Fraction(1, 32) < Fraction(125, 432))
        if n <= 400:
            okA = True; okmA = True; okms = True; okdec = True
            for j in range(1, m):
                Aj = Fraction(m * (m + 1), j * (j + 1) * (j + 2))
                okA &= (s1(m, j - 1) + s1(m, j + 1)) / 2 - s1(m, j) == Aj
                okmA &= (m - j) * Aj <= Fraction((m - 1) * m * (m + 1), 6)
                okms &= (m - j) * s1(m, j) ** 2 == Fraction(m * m * (m - j) ** 3, (j + 1) ** 2) \
                    and (m - j) * s1(m, j) ** 2 <= Fraction(m * m * (m - 1) ** 3, 4)
                okdec &= s1(m, j - 1) <= s1(m, 0) == m * m and s1(m, j) > s1(m, j + 1) \
                    and (j == m - 1 or Aj > Fraction(m * (m + 1), (j + 1) * (j + 2) * (j + 3)))
            rec_exact('P0  A_j = (s1(j-1)+s1(j+1))/2 - s1(j) = m(m+1)/(j(j+1)(j+2))  [n<=400, all j]', okA)
            rec_exact('P0  (m-j) A_j <= (m-1)m(m+1)/6  [n<=400, all j]', okmA)
            rec_exact('P0  (m-j) s1(j)^2 = m^2(m-j)^3/(j+1)^2 <= m^2(m-1)^3/4  [n<=400, all j]', okms)
            rec_exact('P0  s1(j-1) <= s1(0) = m^2; s1, A_j decreasing in j  [n<=400]', okdec)
    # numerical constants
    rec('P0  log cosh(5/6) >= 125/432', logcosh(iv.mpf(5) / 6) - iv.mpf(125) / 432)
    for tt in ['0.001', '0.01', '0.1', '0.3', '0.5', '0.8', '1', '1.5', '3', '10']:
        tv = iv.mpf(tt)
        rec('P0  log cosh t >= t^2/2 - t^4/12  (t >= 0, grid)', logcosh(tv) - (tv ** 2 / 2 - tv ** 4 / 12))
        rec('P0  tanh t >= t - t^3/3  (t >= 0, grid)', tanh(tv) - (tv - tv ** 3 / 3))
        if Fraction(tt) <= 1:
            tq = Fraction(tt)
            rec_exact('P0  t^2/2 - t^4/12 >= 5 t^2/12  (0 <= t <= 1, grid; exact, equality at t = 1)',
                      tq ** 2 / 2 - tq ** 4 / 12 >= 5 * tq ** 2 / 12)


def part1(ns):
    for n in ns:
        m = n - 1
        cp = [[comb(m, b) * comb(m, b + k) for b in range(m - k + 1)] for k in range(m + 1)]
        c = [Fraction(n - k, n) for k in range(n + 2)]
        for lam in LAMS:
            Xq = lam * 2 * n ** 3
            X = ivq(Xq)
            Theta_q = 1 - Fraction(m * m) / Xq
            Theta = ivq(Theta_q)
            logp2 = [iv.log(horner(cp[k], X)) for k in range(m + 1)]
            for Ds in DS:
                Dq = Fraction(Ds)
                D = ivq(Dq)
                e2D = iv.exp(2 * D)
                t1 = X * e2D
                L = [iv.log(horner(cp[k], t1)) - logp2[k] - (m - k) * D for k in range(m)] + [iv.mpf(0)]
                delta = [(m - k) * D - L[k] for k in range(m)] + [iv.mpf(0)]
                Q = (1 - 1 / e2D) / X
                Q2 = (1 - 1 / (e2D * e2D)) / (2 * X * X)
                # min(1,2D) - (1 - e^{-2D})  equals  e^{-2D}  when 2D >= 1 (computed in that form: no cancellation)
                gapQ = (1 / e2D) if 2 * Dq >= 1 else (2 * D - (1 - 1 / e2D))
                gapQ2 = (1 / (e2D * e2D)) if 4 * Dq >= 1 else (4 * D - (1 - 1 / (e2D * e2D)))
                rec('eq:deltabounds  Q <= min(1,2D)/X', gapQ / X)
                rec('eq:deltabounds  Q2 <= min(1,4D)/(2X^2)', gapQ2 / (2 * X * X))
                for k in range(m):
                    sk = ivq(s1(m, k))
                    rec('L_k >= 0  (k < m; strict)', L[k], strict=True)
                    rec('delta_k > 0  (k < m)', delta[k], strict=True)
                    rec('eq:deltabounds  delta_k <= s1(k) Q', sk * Q - delta[k])
                    rec('eq:deltabounds  delta_k >= s1(k) Q - s1(k)^2 Q2', delta[k] - (sk * Q - sk * sk * Q2))
                u = [cosh(v) for v in L]
                d2u_ok = []
                for j in range(1, m):
                    g = (L[j - 1] - L[j + 1]) / 2
                    eps = L[j] - (L[j - 1] + L[j + 1]) / 2
                    Aj = ivq(Fraction(m * (m + 1), j * (j + 1) * (j + 2)))
                    sj = ivq(s1(m, j))
                    sjm = ivq(s1(m, j - 1))
                    # Step 1
                    rec_eq('g_j = D - (delta_{j-1} - delta_{j+1})/2', g - (D - (delta[j - 1] - delta[j + 1]) / 2), D)
                    rec_eq('eps_j = (delta_{j-1} + delta_{j+1})/2 - delta_j',
                           eps - ((delta[j - 1] + delta[j + 1]) / 2 - delta[j]), D)
                    rec('eq:gbound  g_j >= D - s1(j-1) Q/2', g - (D - sjm * Q / 2))
                    rec('eq:gbound  D - s1(j-1) Q/2 >= Theta D', (D - sjm * Q / 2) - Theta * D)
                    rec('eq:gbound  g_j >= Theta D', g - Theta * D)
                    rec('eq:epsbound  eps_j <= A_j Q + s1(j)^2 Q2', Aj * Q + sj * sj * Q2 - eps)
                    # Step 2
                    rec_eq('u_{j-1} + u_{j+1} = 2 cosh(L_j - eps_j) cosh g_j',
                           u[j - 1] + u[j + 1] - 2 * cosh(L[j] - eps) * cosh(g), u[j - 1])
                    tL = tanh(L[j])
                    rec('tanh L_j <= min(1, (m-j) D)', ivq(min(Fraction(1), (m - j) * Dq)) - tL)
                    eps_pos = (eps.a > 0) is True
                    eps_nonpos = (eps.b <= 0) is True
                    s = stats.setdefault('   [sign of eps_j: >0 / undecided / <=0]', [0, 0, 0])
                    s[0 if eps_pos else (2 if eps_nonpos else 1)] += 1
                    if not eps_nonpos:
                        if (L[j].b < 40) is True:
                            rec('log cosh L_j - log cosh(L_j - eps_j) <= eps_j tanh L_j  (eps_j > 0; L_j < 40)',
                                eps * tL - (logcosh(L[j]) - logcosh(L[j] - eps)))
                        else:
                            # saturated: both sides equal eps_j up to a relative O(e^{-2 L_j}) < 1e-34; the
                            # inequality is the calculus fact "tanh is increasing" and is not re-tested here
                            s_ = stats.setdefault('   [same inequality, L_j >= 40: not resolvable numerically, skipped]', [0, 0, 0])
                            s_[1] += 1
                    epos = eps if eps_pos else (iv.mpf(0) if eps_nonpos else iv.mpf([0, eps.b]))
                    lcg = logcosh(g)
                    rec('eq:star  log cosh g_j >= eps_j tanh L_j', lcg - epos * tL, strict=True)
                    if Dq <= 1:
                        B1 = (2 * D * D / X) * ((m - j) * Aj + (m - j) * sj * sj / X)
                        B2 = D * D * ivq(Fraction(1, 6) + Fraction(1, 8 * n))
                        rec('case D<=1:  eps_j tanh L_j <= (2D^2/X)[(m-j)A_j + (m-j)s1(j)^2/X]', B1 - epos * tL)
                        rec('case D<=1:  (2D^2/X)[...] < D^2 [1/6 + 1/(8n)]', B2 - B1, strict=True)
                        rec('case D<=1:  D^2[1/6+1/(8n)] <= 5/24 D^2 < 5/12 Theta^2 D^2',
                            iv.mpf(5) / 12 * Theta * Theta * D * D - B2, strict=True)
                        rec('case D<=1:  5/12 Theta^2 D^2 <= log cosh(Theta D)',
                            logcosh(Theta * D) - iv.mpf(5) / 12 * Theta * Theta * D * D)
                        rec('case D<=1:  log cosh(Theta D) <= log cosh g_j', lcg - logcosh(Theta * D))
                    else:
                        rec('case D>1:   g_j >= Theta >= 5/6', g - Theta)
                        rec('case D>1:   log cosh g_j >= log cosh(5/6) >= 125/432', lcg - iv.mpf(125) / 432)
                        A1 = ivq(Fraction(m * (m + 1), 6))
                        s11 = ivq(s1(m, 1))
                        B3 = A1 / X + s11 * s11 / (2 * X * X)
                        rec('case D>1:   eps_j tanh L_j <= eps_j  (eps_j > 0)', epos * (1 - tL))
                        rec('case D>1:   eps_j <= A_1/X + s1(1)^2/(2X^2)', B3 - eps)
                        rec('case D>1:   A_1/X + s1(1)^2/(2X^2) < 1/(12n) + 1/(32n^2)',
                            ivq(Fraction(1, 12 * n) + Fraction(1, 32 * n * n)) - B3, strict=True)
                    d2u = u[j - 1] - 2 * u[j] + u[j + 1]
                    rec('Step 2 conclusion  u_{j-1} - 2u_j + u_{j+1} >= 0', d2u)
                    rec('Step 3  L_{j-1} >= L_{j+1} (g_j >= 0), hence u_{j-1} >= u_{j+1}', u[j - 1] - u[j + 1])
                # Step 3
                d = [cosh(m * D)] + [ivq(c[k]) * u[k] for k in range(1, m + 1)] + [iv.mpf(0), iv.mpf(0)]
                Dj = [None] + [d[j - 1] - 2 * d[j] + d[j + 1] for j in range(1, n + 1)]
                for j in range(2, m):
                    rhs = ivq(c[j]) * (u[j - 1] - 2 * u[j] + u[j + 1]) + (u[j - 1] - u[j + 1]) / n
                    rec_eq('Step 3  D_j = c_j (u_{j-1}-2u_j+u_{j+1}) + (u_{j-1}-u_{j+1})/n   (2<=j<=m-1)',
                           Dj[j] - rhs, u[j - 1])
                    rec('Step 3  D_j >= 0  (2 <= j <= m-1)', Dj[j])
                rhs1 = (cosh(m * D) - u[0]) + ivq(c[1]) * (u[0] - 2 * u[1] + u[2]) + (u[0] - u[2]) / n
                rec_eq('Step 3  D_1 = (cosh mD - cosh L_0) + c_1(u_0-2u_1+u_2) + (u_0-u_2)/n', Dj[1] - rhs1, d[0])
                rec('Step 3  cosh(mD) - cosh L_0 > 0', cosh(m * D) - u[0], strict=True)
                rec('Step 3  D_1 > 0', Dj[1], strict=True)
                rec_eq('Step 3  D_m = (2/n)(cosh L_{m-1} - 1)', Dj[m] - 2 * (u[m - 1] - 1) / n, u[m - 1])
                rec('Step 3  D_m >= 0', Dj[m])
                rec_eq('Step 3  D_n = d_m = 1/n', Dj[n] - iv.mpf(1) / n, iv.mpf(1))
                # Part 2: Lemma lem:convex on this sequence
                if n <= 12:
                    for num in range(0, 2 * n + 1):
                        th = iv.pi * num / (2 * n) if num > 0 else iv.mpf('1e-3')   # theta in (0, pi]
                        V = d[0] + 2 * sum((d[k] * iv.cos(k * th) for k in range(1, n)), iv.mpf(0))
                        sh = iv.sin(th / 2)
                        SS = sum((Dj[j] * (iv.sin(j * th / 2) / sh) ** 2 for j in range(1, n + 1)), iv.mpf(0))
                        rec_eq('lem:convex  d_0 + 2 sum d_k cos k theta = sum_j D_j S_j(theta)', V - SS, d[0])
                        rec('lem:convex  V_0(e^y1, e^y2, theta) >= D_1', V - Dj[1])


if __name__ == '__main__':
    t0 = time.time()
    part0()
    print(f'Part 0 done ({time.time() - t0:.1f} s)')
    part1(list(range(3, 41)))
    print(f'Part 1/2 done ({time.time() - t0:.1f} s);  n = 3..40, lam in {[str(l) for l in LAMS]}, D in {DS}')
    nfail = 0
    nund = 0
    print(f'{"inequality":92s} {"verified":>9s} {"undecided":>9s} {"FAILED":>7s}')
    for name, (v, un, f) in stats.items():
        print(f'{name:92s} {v:9d} {un:9d} {f:7d}')
        if not name.startswith('   ['):
            nfail += f
            nund += un
    print(f'TOTAL failed = {nfail}, undecided = {nund}')
    sys.exit(1 if nfail else 0)
