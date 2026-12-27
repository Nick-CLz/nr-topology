# Corollary 9.4, the consequences (55) of Lemma 9.3/Cor. 9.4, and Remark 8.9 (n=3).
import numpy as np
from mpmath import mp, mpf, quad, log, sqrt, sinh, cosh
mp.dps = 25
def kap(m, k, C): return (m*m-k*k)/(m+sqrt(k*k+4/C**2*(m*m-k*k)))
w = dict(a=mpf(9), b=mpf(9), c=mpf(9), d=mpf(9), e=mpf(9), f=mpf(9))
for m in list(range(1, 41, 3))+[2, 3, 100]:
    for k in range(0, m, max(1, m//7)):
        d = mpf(m*m-k*k)/m
        for C in [mpf(10)**-6, mpf('.1'), mpf(1), mpf('1.9'), mpf(2)]: w['a'] = min(w['a'], (d/2-kap(m, k, C))/d)
        for C in [mpf(2), mpf('2.5'), mpf(4), mpf(10), mpf(1000)]: w['b'] = min(w['b'], (C/(C+2)*d-kap(m, k, C))/d)
        for c in [mpf('2.01'), mpf(3), mpf(4), mpf(9)]:
            I = quad(lambda C: kap(m, k, C)/C, [2, c])
            w['c'] = min(w['c'], (d*log((c+2)/4)-I)/d)
            if c <= 4: w['d'] = min(w['d'], (mpf(3)/5*log(c/2)-log((c+2)/4)))
print("Cor 9.4: min slack (relative to d_k): kappa<=d/2:", mp.nstr(w['a'], 3), " kappa<=C/(C+2)d:", mp.nstr(w['b'], 3), " integral:", mp.nstr(w['c'], 3), " 3/5-bound:", mp.nstr(w['d'], 3))
print("   at c slightly above 4 the 3/5 bound: c=4: %s, c=5: %s  (first failure c = %s)" % (mp.nstr(mpf(3)/5*log(2)-log(mpf(3)/2), 5), mp.nstr(mpf(3)/5*log(mpf(5)/2)-log(mpf(7)/4), 5), mp.nstr(mp.findroot(lambda c: mpf(3)/5*log(c/2)-log((c+2)/4), 4.6), 8)))
# (55): |L_k-K_k| <= eps_k tau1 + (3q/5) d_k tau2 , and K_k <= d_k(tau1/2+3 tau2/5)
from mpmath import factorial
def g(m, k, C): return sum(factorial(m)/(factorial(l)*factorial(l+k)*factorial(m-2*l-k))*C**(m-2*l-k) for l in range((m-k)//2+1))
import random; random.seed(3); worst = mpf(9); w2 = mpf(9)
for _ in range(250):
    m = random.randint(4, 24); k = random.randint(0, m-1); C2 = mpf(np.exp(random.uniform(-6, np.log(2)))); C1 = mpf(random.uniform(float(C2)*1.001, 4))
    t1 = min(log(C1), log(2))-log(C2); t2 = max(log(C1)-log(2), 0); q = mpf(1)/(2*m-3); d = mpf(m*m-k*k)/m
    K = quad(lambda s: kap(m, k, mp.exp(s)), [log(C2), log(2), log(C1)] if C1 > 2 else [log(C2), log(C1)]); L = log(g(m, k, C1)/g(m, k, C2))
    e = (1 if (m-k) % 2 else mpf(1)/3)*t1+3*q/5*d*t2
    worst = min(worst, (e-abs(L-K))/e); w2 = min(w2, (d*(t1/2+3*t2/5)-K)/(d*(t1+t2)))
print("(55): min rel. slack of |L_k-K_k|<=e_k:", mp.nstr(worst, 4), "  of K_k<=bar K_k:", mp.nstr(w2, 4))
# Remark 8.9: n=3, s<0 : irregular solution iff rho^2/(-s) in [(16-4 sqrt2)/7,(16+4 sqrt2)/7]
s = -1.0; lo, hi = (16-4*2**.5)/7, (16+4*2**.5)/7
def exists(rho2):   # n=(a,a,b), 2a^2+b^2=1, a!=b, ab=-1-2s/rho2
    v = -1-2*s/rho2
    # a^2=x : x(1-2x)=v^2
    disc = 1-8*v*v
    if disc < 0: return False
    for x in ((1+disc**.5)/4, (1-disc**.5)/4):
        if x > 0:
            a = x**.5; b = v/a
            if abs(a-b) > 1e-9 and abs(2*a*a+b*b-1) < 1e-9: 
                # verify E1=E2=0 directly
                n = np.array([a, a, b]); u = np.cross(n, [0.3, -.5, .8]); u /= np.linalg.norm(u); vv = np.cross(n, u)
                xx = (rho2/2)**.5*(u+1j*vv); E1 = (xx*(s+abs(xx)**2)).sum(); E2 = (xx**2).sum()
                assert abs(E1) < 1e-9 and abs(E2) < 1e-9; return True
            if v == 0: return True
    return False
g_ = np.linspace(1.2, 3.4, 4401); ex = [r for r in g_ if exists(r)]
print("Remark 8.9: irregular for rho^2/(-s) in [%.4f, %.4f]; formula [%.4f, %.4f]; contiguous: %s" % (min(ex), max(ex), lo, hi, len(ex) == round((max(ex)-min(ex))/(g_[1]-g_[0]))+1))
