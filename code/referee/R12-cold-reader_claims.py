#!/usr/bin/env python3
"""R12-cold-reader: numerical tests of side remarks of paper/main.tex (Remark 9.14, Remark 10.3, outline of the introduction, Section 9.1)."""
import numpy as np, mpmath as mp, random
from math import factorial
rng = np.random.default_rng(12); random.seed(5)
# --- Remark 9.14: the inequality of Lemma 9.13 for 4<=m<=13 (false) and 14<=m<=28 (held in experiments)
def lhs(m, x, sig):                    # sig: array (..., J)
    a = m/(m+1); t = 1-x*x; s = sig.sum(-1); D = (1-a*x)/t; U = 2*a*x-1+2*x*x*D*s
    X = np.asarray(x)[..., None]; mu = (sig*(2-X*X-sig)/(1-X*X*sig)).sum(-1); q = (sig*(2-sig)).sum(-1)
    return a*s+x*np.minimum(s*U, mu*U)-2*x*D*q
def low(m, x): th = (8*m+4)/(3*m*m); return np.maximum(0.5, th/(th+1-x*x))
x = np.concatenate([np.linspace(1e-4, 0.9999, 4001), 1-np.logspace(-9, -4, 200)])
for m in list(range(4, 31)):
    best = np.inf
    for J in (2, 3, 4, 6, 10):
        lo = low(m, x)
        cand = [np.repeat(lo[:, None], J, 1), np.ones((len(x), J))]
        for r in range(J+1): c = np.repeat(lo[:, None], J, 1); c[:, :r] = 1; cand.append(c)          # vertices of the cube
        for _ in range(60): u = rng.random((len(x), J))**rng.choice([0.3, 1, 3]); cand.append(lo[:, None]+(1-lo[:, None])*u)
        best = min(best, min(float(lhs(m, x, c).min()) for c in cand))
    if m in (4, 5, 13, 14, 15, 20, 28, 29, 30): print(f'm={m}: smallest value found {best:.5f}')
    assert (best <= 1e-12) == (m <= 13), (m, best)
print('Lemma 9.13 inequality: violated for 4<=m<=13, no violation found for 14<=m<=30')
# --- b_e on [0,m] for C<2, double precision through mpmath
mp.mp.dps = 40
def be(C, m, nu):
    z = mp.mpf(C)**2/4; t = g = mp.mpf(1); d = mp.mpf(0); s = 0
    while True:
        t *= z*((m-2*s)**2-nu)/((2*s+1)*(2*s+2)); s += 1; g += t; d += 2*s*t
        if abs(t) < mp.mpf(10)**(-36)*abs(g) and 2*s > m+5: return d/g
def gam(m, k, l): return factorial(m)//(factorial(l)*factorial(l+k)*factorial(m-2*l-k))
def beta(m, k, C):
    T = [(m-2*l-k, gam(m, k, l)*mp.mpf(C)**(m-2*l-k)) for l in range((m-k)//2+1)]; return sum(e*t for e, t in T)/sum(t for _, t in T)
def tb(C, m): return np.array([float(be(C, m, k*k)) if C < 2 else float(beta(m, k, C)) for k in range(m+1)])
th = np.linspace(0, np.pi, 6001); 
def cosum(m, v): n = m+1; k = np.arange(1, m+1); return v[0]+2*np.cos(np.outer(th, k))@((1-k/n)*v[1:])
Cs = [0.05, 0.3, 0.6, 0.9, 1.2, 1.5, 1.8, 1.95, 1.99, 2.0, 2.5, 5.0]
for m in (2, 3, 4, 6, 9, 14, 29, 40):
    B = {C: tb(C, m) for C in Cs}
    one = min((float(cosum(m, B[C]).min()/B[C][0]), C) for C in Cs)
    two = min((float(cosum(m, B[C]*B[E]).min()/(B[C][0]*B[E][0])), C, E) for C in Cs for E in Cs)
    print(f'n={m+1}: min of cosine sum / constant term: one factor {one[0]:.2e} at zeta={one[1]}; two factors {two[0]:.2e} at zeta={two[1:]}')
# --- Section 9.1: for C<2 some divided difference of beta_k at the nodes k^2 has the wrong sign
def wrong(m, C):
    nu = [mp.mpf(k*k) for k in range(m, -1, -1)]; col = [beta(m, k, C) for k in range(m, -1, -1)]
    for j in range(1, m+1):
        col = [(col[i+1]-col[i])/(nu[i+j]-nu[i]) for i in range(len(col)-1)]
        if any((-1)**j*c < 0 for c in col): return True
    return False
print('Section 9.1: beta_k(C), C<2, not alternating:', all(wrong(m, C) for m in range(2, 16) for C in (0.01, 0.3, 0.8, 1.3, 1.7, 1.9, 1.99, 1.9999)))
# --- Remark 10.3
def f(m, k, r, H): return sum(gam(m, k, l)*r**(2*l+k)*(H+1+r*r)**(m-2*l-k) for l in range((m-k)//2+1))
err = 0
for n in (2, 3, 5, 8):
    m = n-1
    for H in (0.0, 0.7):
        r = rng.random(n)*2; t = rng.random(n)*2*np.pi
        if n > 3: r[0] = 0.0
        J = [j for j in range(n) if r[j] > 0]; c = lambda k: 1-k/n
        F = {(k, j): f(m, k, r[j], H) if r[j] > 0 else 0.0 for k in range(1, m+1) for j in range(n)}
        E = {k: sum(F[k, j]*np.exp(1j*k*t[j]) for j in range(n)) for k in range(1, m+1)}
        V = lambda i, j: np.cosh(m*np.log(r[i]/r[j]))+2*sum(c(k)*np.cosh(np.log(F[k, i]/r[i]**m/(F[k, j]/r[j]**m)))*np.cos(k*(t[i]-t[j])) for k in range(1, m+1))
        L = (n-len(J))*sum(r[i]**(2*m) for i in J)+sum(2*r[i]**m*r[j]**m*V(i, j) for a, i in enumerate(J) for j in J[a+1:])
        R = 2*sum(c(k)*E[k]*sum(r[i]**(2*m)*np.exp(-1j*k*t[i])/F[k, i] for i in J) for k in range(1, m+1)).real if m else 0
        err = max(err, abs(L-R)/abs(L))
print('Remark 10.3 identity: largest relative error', err)

# E5 (l. 916-917): the numbers beta_k(C), 0<C<2, are not values at nu=k^2 of a convex function of nu (exact, every m>=2)
import sympy as sp
Cs, ms, ws = sp.symbols('C m w', positive=True)
bet = lambda g: sp.simplify(Cs*sp.diff(g, Cs)/g)
b0, b1, b2 = bet(sp.Integer(1)), bet(ms*Cs), bet(ms+ms*(ms-1)/2*Cs**2)
dd = ((b0-b1)/(ms**2-(ms-1)**2)-(b1-b2)/((ms-1)**2-(ms-2)**2))/(ms**2-(ms-2)**2)
assert sp.simplify(dd-(Cs**2-4)/(2*(2*ms-1)*(2*ms-3)*((ms-1)*Cs**2+2))) == 0
for M in range(2, 9):
    P = sp.expand((Cs*ws+ws**2+1)**M); g = [P.coeff(ws, M+k) for k in range(M+1)]
    assert g[M] == 1 and sp.expand(g[M-1]-M*Cs) == 0 and sp.expand(g[M-2]-M-sp.binomial(M, 2)*Cs**2) == 0
print('E5: second divided difference of beta_k at (m-2)^2,(m-1)^2,m^2 = (C^2-4)/(2(2m-1)(2m-3)((m-1)C^2+2)): ok (symbolic m; g_k checked for m<=8)')
