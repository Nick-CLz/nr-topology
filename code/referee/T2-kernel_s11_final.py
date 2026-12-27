import sympy as sp
from mpmath import mp, mpf, sqrt, tanh
mp.dps = 40
y, h = sp.symbols('y h')           # h = H+1
g = lambda m, k, l: sp.factorial(m)/(sp.factorial(l)*sp.factorial(l+k)*sp.factorial(m-2*l-k))
bad = []
for m in range(2, 10):
    for k in range(1, m+1):
        G = sp.Poly(sp.expand(sum(g(m, k, l)*y**l*(h+y)**(m-2*l-k) for l in range((m-k)//2+1))), y, h)
        assert all(c >= 0 for c in G.coeffs())
        G1 = sp.Poly(G.as_expr().subs(h, 0), y)          # H=-1
        if k < m and G1.eval(0) != 0: bad.append((m, k))
        if G1.degree() > m-k or G1.is_zero: bad.append((m, k, 'deg'))
print("H=-1: G_k(0)=0 for all k<m, 0 != G_k of degree <= m-k, for m<=9:", not bad)
# limit of f for b=4/3 kappa, and c* (kappa=1) in the even case; kappa(2)=Delta/(2m)
def gk(m, k, C, d=0):
    s = mpf(0)
    for l in range((m-k)//2+1):
        e = m-2*l-k; c = mpf(int(g(m, k, l)))
        s += c*C**e if d == 0 else (c*e*C**(e-1) if e else 0)
    return s
kap = lambda m, k, C: (m*m-k*k)/(m+sqrt(k*k+4/C**2*(m*m-k*k)))
for (m, k) in [(4, 0), (4, 2), (9, 7), (12, 0), (40, 38)]:
    D = m*m-k*k; C = mpf(10)**-12
    f = gk(m, k, C, 1)-mpf(4)/3*kap(m, k, C)*gk(m, k, C)/C
    # kappa=1 <=> rho=Delta-2m <=> C*=2/sqrt(Delta-2m+1)
    cs = 2/sqrt(mpf(D-2*m+1))
    print("m=%d k=%d: f(1e-12)/(-(2/3)sqrt(Delta)g(0)) = %s, C*=2/sqrt(Delta-2m+1)=%s, kappa(C*)=%s, kappa(2)=%s" % (m, k, mp.nstr(f/(-mpf(2)/3*sqrt(mpf(D))*gk(m, k, mpf(0)+mpf(10)**-30)), 12), mp.nstr(cs, 8), mp.nstr(kap(m, k, cs), 12), mp.nstr(kap(m, k, mpf(2)), 6)))
