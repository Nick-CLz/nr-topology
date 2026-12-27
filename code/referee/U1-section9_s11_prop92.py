# U1 / s11: Proposition 9.2 (i), (ii) and the introduction of Section 9
import mpmath as mp, random, time
from math import factorial
mp.mp.dps = 50; random.seed(9); t0 = time.time(); eps = mp.mpf(10)**(-38)
def gam(m, k, l): return factorial(m)//(factorial(l)*factorial(l + k)*factorial(m - 2*l - k))
def S(xs, H, p, z): return mp.fsum((H + abs(z - x)**2)**p for x in xs)
def spread(xs, H, p):
    zs = [mp.expjpi(mp.mpf(random.uniform(0, 2))) for _ in range(9)]; v = [S(xs, H, p, z) for z in zs]; return max(abs(a - v[0]) for a in v)
def regular(xs):
    n = len(xs); 
    if abs(xs[0]) < eps: return False
    q = sorted([(mp.arg(x/xs[0])/(2*mp.pi)*n) % n for x in xs]); return all(abs(abs(x) - abs(xs[0])) < 1e-20 for x in xs) and all(min(abs(a - i), abs(a - i - n), abs(a - i + n)) < 1e-15 for i, a in enumerate(sorted([x % n if abs(x % n - n) > 1e-15 else mp.mpf(0) for x in q])))
# sanity of the test 'regular'
assert regular([mp.expjpi(mp.mpf(2*j)/7 + mp.mpf('.3')) for j in range(7)]) and not regular([mp.mpf(1)]*3) and not regular([mp.mpf(1), mp.mpf(-1), mp.mpf(1), mp.mpf(-1)])
# n = 2, every real H
for H in (-5, -1, 0, 3):
    a, b = mp.mpc(.3, .7), mp.mpc(-1.2, .4); z = mp.expjpi(mp.mpf('.77')); assert abs(S([a, b], H, 1, z) - (2*H + 2 + abs(a)**2 + abs(b)**2 - 2*mp.re(mp.conj(z)*(a + b)))) < eps
# (i)
for n in range(3, 14):
    for H in (mp.mpf('-1.0001'), mp.mpf(-2), mp.mpf('-7.3'), mp.mpf(-100)):
        R = mp.sqrt(-1 - H); ph = mp.expjpi(mp.mpf(random.uniform(0, 2)))
        z = mp.expjpi(mp.mpf('.123')); y = R*mp.expjpi(mp.mpf('.9')); assert abs(H + abs(z - y)**2 + 2*mp.re(z*mp.conj(y))) < eps*(1 + R*R)
        if n % 2 == 0:
            xs = [R*ph]*(n//2) + [-R*ph]*(n//2); sc = (1 + R)**(2*n - 2)
            xs2 = []; [xs2.extend([R*e, -R*e]) for e in (mp.expjpi(mp.mpf(random.uniform(0, 2))) for _ in range(n//2))]
            for w in (xs, xs2): assert spread(w, H, n - 1) < eps*sc and abs(S(w, H, n - 1, z)) < eps*sc and not regular(w)
        else:
            old = [R*ph*mp.expjpi(mp.mpf(2*j)/n) for j in range(n)]; new = [-old[0]] + old[1:]; sc = n*(1 + R)**(2*n - 2)
            assert regular(old) and spread(old, H, n - 1) < eps*sc and spread(new, H, n - 1) < eps*sc and not regular(new) and min(abs(-old[0] - w) for w in old) > 1e-9*R
print('(i): n = 3..13, four values of H < -1: ok')
# regular n-gons are solutions for every real H; a generic configuration is not
for n in range(3, 11):
    for H in (-30, -1, 0, 5): xs = [mp.mpf('1.7')*mp.expjpi(mp.mpf(2*j)/n + 1) for j in range(n)]; assert spread(xs, H, n - 1) < eps*mp.mpf(50)**(n - 1)
# (ii): coefficients, f_k/w = g_k(C(r)), tau <= ell, the identity for V, tau = 0
def fk(m, k, r, H): return mp.fsum(gam(m, k, l)*r**(2*l + k)*(H + 1 + r*r)**(m - 2*l - k) for l in range((m - k)//2 + 1))
def gk(m, k, C): return mp.fsum(gam(m, k, l)*C**(m - 2*l - k) for l in range((m - k)//2 + 1))
worst = mp.mpf(0); cnt = 0
for _ in range(60):
    n = random.randint(3, 11); m = n - 1; H = mp.mpf(random.choice([-1, -1, -.99, -.3, 0, 2.5])); xs = [mp.mpf(random.choice([0, .2, 1, random.uniform(0, 2.5)]))*mp.expjpi(mp.mpf(random.uniform(0, 2))) for _ in range(n)]
    N = 2*m + 3; vals = [S(xs, H, m, mp.expjpi(mp.mpf(2*j)/N)) for j in range(N)]
    for k in range(1, m + 1):
        co = mp.fsum(v*mp.expjpi(mp.mpf(2*j*k)/N) for j, v in enumerate(vals))/N              # coefficient of e^{-ik vartheta}
        e = (-1)**k*mp.fsum(fk(m, k, abs(x), H)*mp.expj(k*mp.arg(x)) for x in xs if x != 0); worst = max(worst, abs(co - e)/(1 + abs(e))); cnt += 1
    for k in range(m + 1, m + 2): assert abs(mp.fsum(v*mp.expjpi(mp.mpf(2*j*k)/N) for j, v in enumerate(vals))/N) < eps*mp.mpf(30)**m
print('(ii): coefficient of e^{-ik vartheta} is (-1)^k sum f_k(r_j)e^{ik theta_j}:', cnt, 'cases, error', mp.nstr(worst, 3)); assert worst < mp.mpf(10)**(-35)
Fn = lambda n, th: 1 + 2*mp.fsum((1 - mp.mpf(k)/n)*mp.cos(k*th) for k in range(1, n))
def V(n, r, s, H, th):
    m = n - 1; w = (r/s)**m; return (w + 1/w)/2 + 2*mp.fsum((1 - mp.mpf(k)/n)*mp.cosh(mp.log(fk(m, k, r, H)/r**m/(fk(m, k, s, H)/s**m)))*mp.cos(k*th) for k in range(1, n))
def cV(n, C1, C2, th):
    m = n - 1; return mp.cosh(m*mp.log(C1/C2)) + 2*mp.fsum((1 - mp.mpf(k)/n)*mp.cosh(mp.log(gk(m, k, C1)/gk(m, k, C2)))*mp.cos(k*th) for k in range(1, n))
w1 = w2 = mp.mpf(0); c1 = c2 = 0
for _ in range(300):
    n = random.randint(3, 14); m = n - 1; H = mp.mpf(random.choice([-1, -1, -.999, -.5, -.01, 0, 3])); r, s = (mp.mpf(random.choice([1e-3, .5, 1, random.uniform(.01, 4)])) for _ in range(2)); th = mp.mpf(random.uniform(0, 3.2))
    if r == s: continue
    C = lambda q: (H + 1 + q*q)/q; ell = abs(mp.log(r/s)); tau = abs(mp.log(C(r)/C(s))); assert tau <= ell*(1 + eps) and (H != -1 or abs(tau - ell) < eps)
    a, b = max(C(r), C(s)), min(C(r), C(s))
    if a > b: v = V(n, r, s, H, th); w1 = max(w1, abs(v - (mp.cosh(m*ell) - mp.cosh(m*tau) + cV(n, a, b, th)))/mp.cosh(m*ell)); c1 += 1; assert v > 0
    if H > -1:                                                                                  # tau = 0: s = (1+H)/r
        s2 = (1 + H)/r
        if abs(s2 - r) > 1e-6: ell = abs(mp.log(r/s2)); v = V(n, r, s2, H, th); w2 = max(w2, abs(v - (mp.cosh(m*ell) - 1 + Fn(n, th)))/mp.cosh(m*ell)); assert v > 0; c2 += 1
print('(ii): V = [cosh m ell - cosh m tau] + calV:', c1, 'cases, error', mp.nstr(w1, 3), '; case tau = 0:', c2, 'cases, error', mp.nstr(w2, 3), f'{time.time() - t0:.0f} s'); assert max(w1, w2) < mp.mpf(10)**(-35)
# C = 2 cosh y: g_k(C) = h_k(y) with (5)
for m in (2, 5, 8):
    for k in range(m + 1):
        y = mp.mpf(random.choice([0, .3, 2])); h = (-1)**k/(2*mp.pi)*mp.quad(lambda p: (2*mp.cosh(y) - 2*mp.cos(p))**m*mp.cos(k*p), mp.linspace(0, 2*mp.pi, 5)); assert abs(h/gk(m, k, 2*mp.cosh(y)) - 1) < mp.mpf(10)**(-25)
print('h_k(y) = g_k(2 cosh y): ok')
