#!/usr/bin/env python3
"""R12-cold-reader: exact checks of the formulas of Sections 2, 4 and 5 of paper/main.tex (sympy / Fractions; a few 30-digit numerics)."""
import sympy as sp, mpmath as mp
from fractions import Fraction as Fr
from math import comb, factorial
def poch(a, s):
    r = Fr(1)
    for i in range(s): r *= a + i
    return r
def ok(name, c): print(('ok   ' if c else 'FAIL ') + name); assert c, name
# --- Section 2: (6) and the value h_k(0), also for k>p
mp.mp.dps = 25
def h(p, k, y): return (-1)**k/mp.pi*mp.quad(lambda t: (2*mp.cosh(y)-2*mp.cos(t))**p*mp.cos(k*t), mp.linspace(0, mp.pi, 7))
e = 0
for p in (mp.mpf('0.6'), mp.mpf('2.3'), mp.mpf(3)):
    for k in range(0, 6):
        y = mp.mpf('0.7')
        rhs = (-1)**k*mp.rf(-p, k)/mp.factorial(k)*mp.exp((p-k)*y)*mp.hyp2f1(-p, k-p, k+1, mp.exp(-2*y))
        e = max(e, abs(h(p, k, y)-rhs))
ok(f'(6) numerically, max error {mp.nstr(e, 3)}', e < 1e-15)
e = 0
for p in (mp.mpf('1.3'), mp.mpf('2.7'), mp.mpf(3)):
    for k in range(0, 6):
        e = max(e, abs(h(p, k, 0)-mp.gamma(2*p+1)*mp.rgamma(p+k+1)*mp.rgamma(p-k+1)))
ok(f'h_k(0) = Gamma(2p+1)/(Gamma(p+k+1)Gamma(p-k+1)), max error {mp.nstr(e, 3)}', e < 1e-9)
# --- Section 4: identity (12) as an identity in the values phi(k^2); (11)=(14)
for m in range(1, 9):
    n = m+1
    for kk in range(0, m+1):            # phi = indicator of kk^2 at the nodes
        nu = [Fr((m-i)**2) for i in range(m+1)]; tab = [Fr(int(m-i == kk)) for i in range(m+1)]
        dd = [tab[0]]; col = tab[:]
        for j in range(1, m+1):
            col = [(col[i+1]-col[i])/(nu[i+j]-nu[i]) for i in range(len(col)-1)]; dd.append(col[0])
        for k in range(0, m+1):
            rhs = sum(Fr(factorial(j)**2)*(-1)**j*dd[j]*(n-k)*comb(m-k, j)*comb(m+k, j) for j in range(m+1))/n
            assert rhs == (Fr(n-k, n) if k == kk else 0)
    for j in range(0, m+1):
        N, lam = m-j, j+1
        for k in range(0, N+1):
            assert (n-k)*comb(m-k, j)*comb(m+k, j) == (j+1)*poch(Fr(lam+1), N-k)/factorial(N-k)*poch(Fr(lam), N+k)/factorial(N+k)
ok('(12) and (14), m<=8, exact', True)
# --- Section 5: (16),(17),(19) and Theorem 5.1 with (22),(25),(26)
t = sp.symbols('t')
def cosk(k): return sp.expand(sp.chebyshevt(k, 1-2*t))
def F(num, den, tm):   # terminating series, exact
    s = Fr(0); term = Fr(1); r = 0
    while term != 0:
        s += term; 
        top = Fr(1)
        for a in num: top *= a+r
        bot = Fr(r+1)
        for b in den: bot *= b+r
        if top == 0: break
        term = term*top/bot; r += 1
    return s
def Fpoly(num, den, N):
    return sum(sp.Rational(*(lambda q: (q.numerator, q.denominator))(Fr(1)*__import__('functools').reduce(lambda x, a: x*poch(a, s), num, Fr(1))/__import__('functools').reduce(lambda x, b: x*poch(b, s), den, Fr(1))/factorial(s)))*t**s for s in range(N+1))
S = lambda q: sp.Rational(q.numerator, q.denominator)
cnt = 0
for lam in (Fr(6, 5), Fr(2), Fr(5, 2), Fr(3), Fr(4), Fr(17, 3)):
    for N in range(1, 7):
        g = lambda k: poch(lam, N-k)*poch(lam, N+k)/(factorial(N-k)*factorial(N+k))
        G = sum((2 if k else 1)*S(g(k))*cosk(k) for k in range(N+1)); R = sum(2*k*S(g(k))*cosk(k) for k in range(1, N+1))
        G2 = S(poch(lam, N)*poch(lam+Fr(1, 2), N)/(factorial(N)*poch(Fr(1, 2), N)))*Fpoly([Fr(-N), N+lam], [lam+Fr(1, 2)], N)
        R2 = S(poch(lam, N)*poch(lam, N+1)/(lam*factorial(N)*factorial(N-1)))*Fpoly([Fr(-N), N+lam, Fr(1)], [Fr(1, 2), lam+1], N)
        assert sp.expand(G-G2) == 0 and sp.expand(R-R2) == 0
        A = lambda k: poch(lam+1, N-k)/factorial(N-k)*poch(lam, N+k)/factorial(N+k)
        T = sum((2 if k else 1)*S(A(k))*cosk(k) for k in range(N+1))
        assert sp.expand(S(lam)*T-(S(lam)+N)*G+R) == 0
        mu = (lam+1)/2; q = lambda i: poch(lam+1, i)/factorial(i); tot = 0
        for i in range(N+1):
            M = N-i
            C2 = Fpoly([Fr(-i), i+2*mu, mu], [2*mu, mu+Fr(1, 2)], i)
            Phi1 = F([Fr(-M), N+lam+i, lam+1+i, lam/2+1+i], [lam+Fr(1, 2)+i, (lam+1)/2+i, lam+2*i+2], M)
            Phi2 = F([Fr(-M), N+lam+i, Fr(1+i), lam/2+1+i], [Fr(1, 2)+i, (lam+1)/2+i, lam+2*i+2], M)
            assert Phi1 == poch(Fr(1, 2)+i, M)/poch(lam+Fr(1, 2)+i, M)*Phi2           # (24)
            K = poch(lam, N)*(lam+N)/(lam*factorial(N))*(-1)**i*poch(Fr(-N), i)*poch(N+lam, i)*poch(lam/2+1, i)/(poch(lam+1+i, i)*poch((lam+1)/2, i))*poch(lam+Fr(1, 2)+i, M)/poch(Fr(1, 2), N)
            assert K > 0
            kap = K*(q(i)-q(N-1))*Phi1                                                 # (25)
            if M >= 2:                                                                 # (26)
                Psi = sum(poch(Fr(-M), s)*poch(Fr(2-M), s)*poch(Fr(1+i), s)*poch(lam/2+1+i, s)/(poch(lam+2*i+2, s)*poch(Fr(3, 2)-M, s)*poch((3-lam)/2-M, s)*factorial(s)) for s in range(M-1))
                assert Psi > 0 and Phi1 == poch((lam-1)/2, M)*poch(Fr(-1, 2), M)/(poch(lam+Fr(1, 2)+i, M)*poch((lam+1)/2+i, M))*Psi and Phi1 < 0 and kap > 0
            if M == 1: assert kap == 0
            if M == 0: assert kap > 0
            tot += S(kap)*C2; cnt += 1
        assert sp.expand(T-tot) == 0
ok(f'(16),(17),(15),(24),(25),(26) and Theorem 5.1, 6 values of lambda, N<=6 ({cnt} coefficients), exact', True)
# --- Lemma 5.3 with symbolic gamma
gam = sp.symbols('gamma', positive=True); al = sp.symbols('alpha0:7')
rf = lambda a, s: sp.expand(sp.prod([a+i for i in range(s)])) if s else sp.Integer(1)
for s in range(0, 7):
    rhs = 0
    for i in range(s+1):
        pi = sum(rf(sp.Integer(-i), r)*rf(i+gam, r)/sp.factorial(r)*al[r]*t**r for r in range(i+1))
        rhs += (-1)**i*sp.binomial(s, i)/(rf(gam+i, i)*rf(gam+2*i+1, s-i))*pi
    assert sp.simplify(sp.together(rhs-al[s]*t**s)) == 0
ok('Lemma 5.3, s<=6, symbolic gamma', True)
# --- Proposition 5.4: g_k and g_k-g_{k+1}, symbolic in N,k,lambda
N, k, la = sp.symbols('N k lambda', positive=True); l = N-k
rho = (la-1)/(N*(N+la)); ratio = lambda k: (N-k)*(N+k+la)/((N-k+la)*(N+k+1))
a1 = ratio(k); a2 = sp.together(a1*ratio(k+1))
gk = 1-a1-rho*(k+(k+1)*a1); gk1 = a1-a2-rho*((k+1)*a1+(k+2)*a2)
f1 = (N+k+1+rho*k*(2*k**2+2*k-N))/((N-k+la)*(N+k+1))
r = l**3+k*l**2-(2*k+1)*l+k*(k+1)*(2*k+1); q = N**2-(3*k+1)*N+k*(2*k+1)*(k+2)
f2 = 2*(k+1)*rho*(r+(la-1)*q)/((N-k+la)*(N+k+1)*(N-k-1+la)*(N+k+2))
ok('g_k formula', sp.simplify(sp.together(gk-f1)) == 0); ok('g_k-g_{k+1} formula', sp.simplify(sp.together(gk-gk1-f2)) == 0)
ok('discriminant of q in N', sp.expand((3*k+1)**2-4*k*(2*k+1)*(k+2)-(1-2*k-11*k**2-8*k**3)) == 0)
# --- Remark 5.5
z1, z2 = sp.symbols('z1 z2')
for m in range(1, 6):
    u2 = sp.expand(sum(z1**a*z2**(m-a) for a in range(m+1))**2); d = u2
    for j in range(0, m+1):
        Q = sum((m+1-abs(kk))*sp.binomial(m-abs(kk), j)*sp.binomial(m+abs(kk), j)*z1**(m+kk-j)*z2**(m-kk-j) for kk in range(-(m-j), m-j+1))
        assert sp.expand(d-sp.factorial(j)**2*Q) == 0
        d = sp.expand(sp.diff(d, z1, z2))
ok('Remark 5.5, m<=5', True)
print('ALL OK')
