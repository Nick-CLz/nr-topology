# U1 / s15: (a) bracket of (43) for n <= 5 as used in Remark 9.8; (b) denominators in the display of Lemma 9.3(ii); (c) kappa for m = k = 0; (d) constants of (37)/(Riccati) at k = m; (e) the ends of the ranges in the case distinction of 9.4
from fractions import Fraction as F
import sympy as sp, mpmath as mp, random
# (a) minimum over theta of 1 - 2 sum_{k<m} c_k ((m-k)/m)^2 (cos k theta)_-   (exact lower bounds of the text, and the true minimum numerically)
for n in (3, 4, 5, 6):
    m = n - 1; co = {k: 2*(1 - F(k, n))*F((m - k)**2, m*m) for k in range(1, m)}
    f = lambda th: 1 - sum(float(a)*max(-mp.cos(k*th), 0) for k, a in co.items()); v = min(f(mp.pi*j/20000) for j in range(20001))
    print('n =', n, 'coefficients', {k: str(a) for k, a in co.items()}, 'minimum of the bracket', mp.nstr(v, 8))
    if n <= 5: assert v > 0
assert F(13, 20)**2*2 > F(9, 10)**2                                  # 13/20 > 9/(10 sqrt 2)
# (b)
for m in range(1, 5000):
    mu = {1: F(2), 2: F(3, 2)}.get(m) or 1 + F(1, 2*m - 3); assert 1 < mu <= 2 and mu*F(m, 2) <= m and 2*m + 1 - mu*F(m, 2) >= m + 1 and (m == 1 or mu <= 1 + F(1, 2*m - 3))
print('(b) 2m+1-mu_m xi >= m+1 for 0 <= xi <= m/2, 1 <= m < 5000; mu_m <= 1+1/(2m-3) for m >= 2: ok')
# (c)
C, m, k = sp.symbols('C m k', positive=True); W = sp.sqrt(k**2 + 4/C**2*(m**2 - k**2)); print('(c) W(m=k=0) =', sp.simplify(W.subs(k, m)).subs(m, 0), '-> kappa_{0,0} = 0/0; for m = k >= 1: W =', sp.simplify(W.subs(k, m)), ', kappa = 0')
# (e) C_1 = 4 in both cases, C_1 = 2, C_2 -> 2: 50-digit test of the complete chain of Section 9.4 with an independent evaluation of L_k (direct logarithms) and K_k (closed form)
mp.mp.dps = 60; from math import factorial; random.seed(99)
def g(m, k, C): return mp.fsum(mp.mpf(factorial(m)//(factorial(l)*factorial(l + k)*factorial(m - 2*l - k)))*C**(m - 2*l - k) for l in range((m - k)//2 + 1))
def prim(m, k, C): Wm = mp.sqrt(k*k + 4/C**2*(m*m - k*k)); return -m*mp.log(Wm + m) + (mp.mpf(m - k)/2*mp.log(Wm - k) if k < m else 0) + mp.mpf(m + k)/2*mp.log(Wm + k)
cnt = 0
for m in (8, 11, 16):
    for C2, C1 in [(mp.mpf(2) - mp.mpf(10)**-30, mp.mpf(4)), (mp.mpf('1e-30'), mp.mpf(4)), (mp.mpf('1e-30'), mp.mpf(2)), (mp.mpf(1), mp.mpf(2)), (mp.mpf('1.9999'), mp.mpf(2)), (mp.mpf('1.9999'), mp.mpf('2.0001')), (mp.mpf('0.3'), mp.mpf('0.3000001'))] + [(mp.mpf(random.uniform(0.01, 1.99)), mp.mpf(random.uniform(2, 4))) for _ in range(12)]:
        tau = mp.log(C1/C2); E = tau - mp.log((C1 + 2)/(C2 + 2)); L = [mp.log(g(m, k, C1)/g(m, k, C2)) for k in range(m + 1)]; K = [abs(prim(m, k, C1) - prim(m, k, C2)) if k < m else mp.mpf(0) for k in range(m + 1)]
        assert abs(K[0] + m*E - m*tau) < mp.mpf(10)**-20 and all(-mp.mpf(10)**-20 <= K[k] <= K[0] + mp.mpf(10)**-20 and abs(L[k] - K[k]) <= E + mp.mpf(10)**-20 for k in range(m + 1))
        c = [1 - mp.mpf(k)/(m + 1) for k in range(m + 1)]; rhs = mp.cosh(K[0]) + 2*mp.fsum(c[k]*abs(mp.cosh(L[k]) - mp.cosh(K[k])) for k in range(1, m)); assert mp.cosh(m*tau) > rhs
        if C1 == 4:
            q = [mp.exp(L[k] - m*tau) for k in range(m + 1)]; rho = mp.mpf(3)/2; rho = rho**(mp.mpf(14)/13)/2; assert all(q[k] <= mp.mpf(2)**(-k) for k in range(1, m + 1)) and q[1] <= rho**m and q[2] <= rho**m and 2*mp.fsum(c[k]*mp.cosh(L[k]) for k in range(1, m + 1)) < mp.exp(m*tau)/2
        cnt += 1
print('(e) complete chain of 9.4 at C_1 = 2, C_1 = 4, C_2 -> 2, C_2 = 1e-30 and random points:', cnt, 'cases ok')
