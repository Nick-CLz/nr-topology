#!/usr/bin/env python3
"""P5-second-opinion, script 1: small computations for the second opinion on the two credit findings of checker P4-notes.

    python3 P5-second-opinion_1_credit.py                                            parts A to D
    python3 P5-second-opinion_1_credit.py README.md STATUS.md main.tex               in addition part E: notes against paper
    python3 P5-second-opinion_1_credit.py README.md STATUS.md main.tex NEW1 NEW2     in addition: the same phrases in newer notes NEW1, NEW2

A  (finding 2a)  The pair condition of the note "spherical-comonotone-rigidity" of 12 December (key Sniper),
                     (q_i G_i - q_j G_j)(q_i/G_i - q_j/G_j) >= 0,   G_i = g_0(u_i),  q_i = c_i r_i^d,  2 cosh u_i = A_i/r_i,  A_i = 1+r_i^2+h_i,
                 for equal weights c_i = 1 and one common shift H = e-1.  Here q_i G_i = f_0(r_i) and q_i/G_i = r_i^(2d)/f_0(r_i),
                 f_0(r) = constant term of (A + r(w+1/w))^d.  Exact proof for each d: signs of the coefficients in e and r^2.
B  (finding 2b)  The squares in the AFTD post of 15 December (sequence v_j given by its ratio) are the squares of the Gegenbauer
                 polynomials of the paper; signs of the coefficients kappa_i; what is special at lambda = 1.
C  (finding 1)   The two examples for n = 3 in the note "real-power-cancellation" (key Sniper): constant sums with irregular points;
                 the pair condition fails for them.  So the notes treat cases (weights, different shifts) that [KN] does not contain.
                 Nonintegral exponents p > 0: the sign of the Fourier coefficients of orders k > p, which excludes them.
D  (finding 1)   The cosine sums of the powers (m^2-k^2)^i: exact sign test for small n.
E                Which wording occurs in the notes and in the paper.

Exact arithmetic (Fractions, sympy) except where NUMERICAL is written.  Fixed seed, one core, some seconds."""
import random, re, sys
from fractions import Fraction as F
from math import comb, cos, pi

import sympy as sp

rnd = random.Random(5)
bad = 0


def say(ok, text):
    global bad
    bad += not ok
    print(('ok   ' if ok else 'FAIL ') + text)


# ------------------------------------------------------------------------------------------------------------------ part A
def f0_poly(d):
    """constant term of (e + r^2 + r(w+1/w))^d as {(i, j): c} for sum c e^i r^j, by d multiplications of Laurent polynomials in w"""
    P = {(0, 0, 0): 1}                                             # (power of e, power of r, power of w)
    for _ in range(d):
        Q = {}
        for (i, j, l), c in P.items():
            for key in ((i + 1, j, l), (i, j + 2, l), (i, j + 1, l + 1), (i, j + 1, l - 1)):
                Q[key] = Q.get(key, 0) + c
        P = Q
    return {(i, j): c for (i, j, l), c in P.items() if l == 0}


print('A. pair condition, equal weights, common shift H = e-1')
D = 14
inc = dec = strict = True
for d in range(1, D + 1):
    p = f0_poly(d)
    assert p == {k: c for k, c in p.items() if k[1] % 2 == 0}      # only powers of r^2
    inc &= all(c > 0 for c in p.values()) and p.get((0, 2 * d)) == 1
    # r^(-2d) f_0 = sum c e^i r^(j-2d): nonincreasing in r for e >= 0 if j <= 2d for all monomials
    dec &= all(j <= 2 * d for _, j in p)
    # strictly decreasing for e = 0 if some monomial without e has j < 2d (true for d >= 2), for e > 0 because of e^d r^(-2d)
    low = [k for k in p if k[0] == 0 and k[1] < 2 * d]
    strict &= bool(low) == (d >= 2) and (d, 0) in p
say(inc, f'f_0 is a polynomial in e = 1+H and r^2 with positive coefficients, d <= {D}: increasing in r for every H >= -1')
say(dec, f'r^(-2d) f_0 has only nonpositive powers of r: nonincreasing for every H >= -1, d <= {D}')
say(strict, 'strictly decreasing except for H = -1, d = 1; so the pair condition holds for ALL H >= -1 (it allows equality)')

r, H = sp.symbols('r H', positive=True)
say(sp.expand((1 + r**2 + H) - 2 * r - (H + (1 - r)**2)) == 0, 'A - 2r = H + (1-r)^2: "A_i >= 2 r_i" means that the summand is >= 0 on the circle')
# the sufficient condition written in the note: A nondecreasing in r, A/r^2 nonincreasing
say(sp.simplify((1 + r**2 + H) / r**2 - 1 - (1 + H) / r**2) == 0, "the note's own sufficient condition (A/r^2 nonincreasing) reads (1+H)/r^2 nonincreasing, that is H >= -1")


def f0(d, e, x):                                                   # value at r = x
    return sum(c * e**i * x**j for (i, j), c in f0_poly(d).items())


viol = 0
for d in range(1, 6):
    for _ in range(300):
        h = F(rnd.randint(-300, -101), 100)
        x, y = F(rnd.randint(1, 500), 100), F(rnd.randint(1, 500), 100)
        if x != y and h + (1 - x)**2 >= 0 and h + (1 - y)**2 >= 0:
            a, b = f0(d, 1 + h, x), f0(d, 1 + h, y)
            viol += a > 0 and b > 0 and (a - b) * (x**(2 * d) / a - y**(2 * d) / b) < 0
say(viol > 0, f'control: for -3 <= H < -1 the condition fails for {viol} of 1500 random pairs')

# which orders are needed: a regular n-gon has all coefficients of orders 1..n-1 equal to 0 for every d; order n is not 0 for d >= n
print('     (orders: the note uses cos k theta for 1 <= k <= m-1, m = number of points not at the centre; order m only to exclude d >= m)')

# ------------------------------------------------------------------------------------------------------------------ part B
print('B. squares of Gegenbauer polynomials')


def poch(a, s):
    q = F(1)
    for i in range(s):
        q *= a + i
    return q


def geg(mu, L):
    """C_l^(mu)(cos phi), 0 <= l <= L, as {power of e^(i phi): coefficient}, by the recurrence l C_l = 2(l+mu-1) x C_(l-1) - (l+2mu-2) C_(l-2)"""
    C = [{0: F(1)}, {1: mu, -1: mu}]
    for l in range(2, L + 1):
        Q = {}
        for k, c in C[l - 1].items():
            for s in (k + 1, k - 1):
                Q[s] = Q.get(s, F(0)) + (l + mu - 1) * c / l
        for k, c in C[l - 2].items():
            Q[k] = Q.get(k, F(0)) - (l + 2 * mu - 2) * c / l
        C.append(Q)
    return C[:L + 1]


def aftd(k, l):
    """the sequence of the AFTD post: v_0 = 1, v_(j+1)/v_j = (k+2+2j)(l-j)/((j+1)(k+2l-2j))"""
    v = [F(1)]
    for j in range(l):
        v.append(v[-1] * (k + 2 + 2 * j) * (l - j) / ((j + 1) * (k + 2 * l - 2 * j)))
    return v


L = 12
par = [F(1), F(2), F(3), F(7), F(1, 2), F(5, 2), F(13, 3)]
same = True
for k in par:
    C = geg(k / 2 + 1, L)
    for l in range(L + 1):
        a = [C[l].get(l - 2 * s, F(0)) for s in range(l + 1)]
        same &= [x / a[0] for x in a] == aftd(k, l)
say(same, f'AFTD sequence = coefficients of C_l^(k/2+1)(cos(theta/2)) up to a factor, l <= {L}, k in {[str(x) for x in par]}; so g_l is the same square')


def T(lam, N):                                                     # definition of T_N^lambda in the paper
    return [poch(lam + 1, N - k) / poch(F(1), N - k) * poch(lam, N + k) / poch(F(1), N + k) for k in range(N + 1)]


R_ = lambda a, s: poch(a, s) / poch(F(1), s)
arr = all([(N + k + 1 - q) * R_(k + 1, N - q) * R_(k + 1, N + q) for q in range(N + 1)] == [(k + 1) * t for t in T(k + 1, N)] for k in [F(0)] + par for N in range(11))
say(arr, 'array T_N of the AFTD post (parameter k) = lambda T_N^lambda of the paper with lambda = k+1, N <= 10')
qj = all([(m + 1 - k) * comb(m - k, j) * comb(m + k, j) for k in range(m - j + 1)] == [(j + 1) * t for t in T(F(j + 1), m - j)] for m in range(1, 13) for j in range(m + 1))
say(qj, 'Q_j = (j+1) T_(m-j)^(j+1), 0 <= j <= m <= 12: the conjecture needs only integers lambda >= 1, which the AFTD lemma (k = 0, k = 1, k >= 2) covers')


def kappas(lam, N):
    """T_N^lambda = sum kappa_i (C_i/C_i(1))^2, mu = (lam+1)/2, by elimination from the highest frequency downwards"""
    C = geg((lam + 1) / 2, N)
    rest, out = T(lam, N), [F(0)] * (N + 1)
    for i in range(N, -1, -1):
        a = [C[i].get(i - 2 * s, F(0)) for s in range(i + 1)]
        g = [sum(a[s] * a[s + q] for s in range(i + 1 - q)) for q in range(i + 1)]
        b = rest[i] / g[i]
        for q in range(i + 1):
            rest[q] -= b * g[q]
        out[i] = b * sum(a)**2
    assert not any(rest)
    return out


def kappa_formula(lam, N, i):
    """kappa_i = K_i (q_i - q_(N-1)) Phi_1, formula eq:kappa2 of the paper"""
    M = N - i
    q = lambda s: poch(lam + 1, s) / poch(F(1), s)
    phi = sum(poch(F(-M), s) * poch(N + lam + i, s) * poch(lam + 1 + i, s) * poch(lam / 2 + 1 + i, s)
              / (poch(lam + F(1, 2) + i, s) * poch((lam + 1) / 2 + i, s) * poch(lam + 2 * i + 2, s) * poch(F(1), s)) for s in range(M + 1))
    K = (poch(lam, N) * (lam + N) / (lam * poch(F(1), N)) * (-1)**i * poch(F(-N), i) * poch(N + lam, i) * poch(lam / 2 + 1, i)
         / (poch(lam + 1 + i, i) * poch((lam + 1) / 2, i)) * poch(lam + F(1, 2) + i, M) / poch(F(1, 2), N))
    return K * (q(i) - q(N - 1)) * phi


lams = [F(11, 10), F(3, 2), F(2), F(5, 2), F(3), F(7, 2), F(5), F(12)]
sign = form = True
for lam in lams:
    for N in range(1, 11):
        k = kappas(lam, N)
        sign &= k[N] > 0 and k[N - 1] == 0 and all(x > 0 for x in k[:N - 1])
        form &= all(k[i] == kappa_formula(lam, N, i) for i in range(N + 1))
say(sign, f'kappa_N > 0, kappa_(N-1) = 0, kappa_i > 0 for i <= N-2: lambda in {[str(x) for x in lams]}, N <= 10')
say(form, 'the explicit formula of the paper gives the same numbers')
one = all(kappas(F(1), N) == [F(0)] * N + [F((N + 1)**2)] for N in range(1, 11))
say(one, 'lambda = 1: only kappa_N = (N+1)^2 is not 0 (Fejer kernel): "all real lambda >= 1" is right for the squares')
neg = sum(any(x < 0 for x in kappas(F(1, 2), N)) for N in range(1, 11))
say(neg > 0, f'control: for lambda = 1/2 some kappa_i < 0 for {neg} of the 10 values of N')


def val(t, th):
    return float(t[0]) + 2 * sum(float(t[k]) * cos(k * th) for k in range(1, len(t)))


zero = max(abs(val(T(F(1), N), 2 * pi / (N + 1))) for N in range(2, 11))
say(zero < 1e-9, f'NUMERICAL lambda = 1: T vanishes at 2 pi/(N+1) < pi (max {zero:.1e}), so no bound T(0) cos(theta/2)^c can hold: the lower bound needs lambda > 1')
low = 1.0
for lam in lams:
    for N in range(1, 11):
        t = T(lam, N)
        for s in range(0, 200):
            th = pi * s / 200
            ex = 2 * N * (N + float(lam)) / (float(lam) - 1)
            low = min(low, val(t, th) / val(t, 0) - cos(th / 2)**ex)
say(low > -1e-12, f'NUMERICAL lambda > 1: T/T(0) - cos(theta/2)^(2N(N+lambda)/(lambda-1)) >= {low:.1e} on a grid')

# ------------------------------------------------------------------------------------------------------------------ part C
print('C. examples for n = 3 in the note "real-power-cancellation"')
z = sp.symbols('z')
i_ = sp.I
for name, pts, sh, w, const in (('shifts 0, 23, 23', (4, -1 + 3 * i_, -1 - 3 * i_), (0, 23, 23), (1, 1, 1), 2673),
                                ('weights 6, 1, 1', (1, -1 + 2 * i_, -1 - 2 * i_), (0, 0, 0), (6, 1, 1), 128)):
    s = sum(c * (h + (z - x) * (1 / z - sp.conjugate(x)))**2 for x, h, c in zip(pts, sh, w))      # |z| = 1
    radii = {sp.expand(x * sp.conjugate(x)) for x in pts}
    say(sp.expand(s - const) == 0 and len(radii) > 1, f'{name}: sum of c (h+|z-x|^2)^2 = {const} on |z| = 1, points {pts} not on one circle around 0')
    A = [sp.expand(1 + x * sp.conjugate(x)) + h for x, h in zip(pts, sh)]
    R2 = [sp.expand(x * sp.conjugate(x)) for x in pts]
    qG = [c * (a**2 + 2 * q) for c, a, q in zip(w, A, R2)]                                         # c f_0(r), d = 2
    qoG = [c * q**2 / (a**2 + 2 * q) for c, a, q in zip(w, A, R2)]
    say((qG[0] - qG[1]) * (qoG[0] - qoG[1]) < 0, '     the pair condition fails for the first two points, as it must')

# Nonintegral p > 0: with A = c(1+rho^2), r = c rho, 0 < rho <= 1, the coefficient of order k of (A-2r cos)^p is
#   c^p C(p,k) (-rho)^k 2F1(-p, k-p; k+1; rho^2) = c^p C(p,k) (-rho)^k (1-rho^2)^(2p+1) 2F1(k+1+p, p+1; k+1; rho^2)   (rho < 1),
# so for all k > p its sign is (-1)^([p]+1), the same for all r and all shifts >= 0.  Choose k > p with all e^(i k theta_j) near 1
# (Dirichlet): then sum c_j f_k(r_j) e^(i k theta_j) is not 0.  So a nonintegral exponent cannot give a constant sum, also with repeated points.
import mpmath as mp
mp.mp.dps = 25
okc = True
tests = 0
for p in (mp.mpf('0.5'), mp.mpf('1.3'), mp.mpf('2.7'), mp.mpf('4.25')):
    for rr in (mp.mpf('0.3'), mp.mpf(1), mp.mpf('2.5')):
        for h in (mp.mpf(0), mp.mpf('0.4'), mp.mpf(3)):
            a = 1 + rr**2 + h
            rho = (a - mp.sqrt(a * a - 4 * rr**2)) / (2 * rr)
            c = rr / rho
            for k in range(int(mp.floor(p)) + 1, int(mp.floor(p)) + 5):
                v = c**p * mp.binomial(p, k) * (-rho)**k * mp.hyp2f1(-p, k - p, k + 1, rho**2)
                okc &= mp.sign(v) == (-1)**(int(mp.floor(p)) + 1)
                if rho < 0.9 and k < int(mp.floor(p)) + 3:
                    w = mp.quad(lambda f: (a - 2 * rr * mp.cos(f))**p * mp.cos(k * f), mp.linspace(0, mp.pi, 5)) / mp.pi
                    okc &= abs(v - w) < mp.mpf(10)**-15 * (1 + abs(w))
                tests += 1
say(okc, f'NUMERICAL nonintegral p: the coefficients of all orders k > p have one and the same sign ({tests} values, formula against quadrature)')

# ------------------------------------------------------------------------------------------------------------------ part D
print('D. cosine sums of the powers (m^2-k^2)^i, m = n-1')
x = sp.symbols('x')


def nonneg(p):
    """p >= 0 on [-1, 1]: no root of odd multiplicity inside (-1, 1) and p > 0 at some point"""
    p = sp.Poly(p, x)
    odd = sp.Poly(1, x)
    for q, e in p.sqf_list()[1]:
        if e % 2:
            odd *= q
    inside = odd.count_roots(-1, 1) - (odd.eval(1) == 0) - (odd.eval(-1) == 0) if odd.degree() > 0 else 0
    return inside == 0 and any(p.eval(sp.Rational(s, 7)) > 0 for s in range(-6, 7))


cnt = 0
allok = True
for n in range(2, 9):
    m = n - 1
    for i in range(0, 8):
        p = sum((1 if k == 0 else 2) * sp.Rational(n - k, n) * sp.Integer(m * m - k * k)**i * sp.chebyshevt(k, x) for k in range(n))
        allok &= nonneg(sp.expand(p))
        cnt += 1
say(allok, f'nonnegative for 2 <= n <= 8, 0 <= i <= 7 ({cnt} exact tests)')
say(not nonneg(sp.expand(1 - 2 * x)), 'control: the test recognizes a polynomial with a change of sign')

# ------------------------------------------------------------------------------------------------------------------ part E
if len(sys.argv) >= 4:
    print('E. wording')
    flat = lambda f: re.sub(r'\s+', ' ', re.sub(r'(?m)^> ?', '', open(f, encoding='utf-8').read()))
    R, S, P = map(flat, sys.argv[1:4])
    new = [flat(f) for f in sys.argv[4:6]]
    # (label, note, phrase of the reviewed notes, phrase of the paper that says more or something else)
    PAIRS = [
        ('1 README, opening', 0, '`FlareZ123/sniper` (12 December, distinct points, all shifts H ≥ 0)', 'One of them allows repeated points, and also weights and different shifts'),
        ('1 README, opening', 0, 'in the most general form (all shifts H ≥ 0, all real exponents)', 'another one shows that nonintegral exponents cannot occur'),
        ('1 README, theorem', 0, 'for distinct points also sniper; for H = 0 also Hornung, AFTD, proof-ledger', r'for distinct points in~\cite{Ledger}'),
        ('1 STATUS, row 1', 1, 'n ≥ 3 distinct points, H ≥ 0: FlareZ123/sniper (12 Dec); H = 0: Hornung (9 Dec), AFTD, proof-ledger', r'see also~\cite{Sniper}'),
        ('1 STATUS, sniper row', 1, 'n ≥ 3 distinct points, all H ≥ 0, integer exponents', 'By their own account these two notes have not been reviewed independently'),
        ('1 STATUS, row 2', 1, 'For φ = ((n−1)²−ν)^i: Lemma 3 of Khandhawit–Nikolov; by', r'For exponents $j\ge2$ it is also proved in~\cite{Sniper} and~\cite{Ledger}'),
        ('2a STATUS, row 10', 1, 'real exponents and negative H: not found', r'every common shift $H\ge-1$ for which all summands are nonnegative on the circle'),
        ('2b README', 0, 'explicit formula for the coefficients (all real parameters λ ≥ 1), and they satisfy an explicit lower bound', 'that proof also rests on squares of the same Gegenbauer polynomials'),
        ('2c README', 0, 'What the paper offers is a different proof and some further results', r'they are close to those of~\cite{AFTD}'),
    ]
    for lab, f, a, b in PAIRS:
        c, d = (R, S)[f].count(a), P.count(b)
        line = f'{lab}: old wording {c} time(s) in the notes, the fuller statement {d} time(s) in the paper'
        if new:
            line += f'; old wording {new[f].count(a)} time(s) in the newer notes'
        say(c == 1 and d == 1, line)
    say('most general' not in P, 'the paper does not use the words "most general"')
print('RESULT:', 'all checks passed' if not bad else f'{bad} PROBLEMS')
sys.exit(1 if bad else 0)
