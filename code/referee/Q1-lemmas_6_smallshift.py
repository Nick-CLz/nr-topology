#!/usr/bin/env python3
"""Q1-lemmas, script 6: Remark 8.8 (rem:smallshift).

A. (exact) The factor of x_j^k in E_k(x;H), H >= -1, in Phi_k(a;alpha,beta), (alpha,beta) in [0,1]^2, and in Psi_k(a;beta,s),
   (beta,s) in [0,1]^2, is a polynomial in |x_j|^2 with nonnegative coefficients, of degree <= n-1-k, not identically zero;
   n = 2..12, all k, all corners and edges of the squares, H = -1 included.
B. (exact) E_k(x;H) is (-1)^k times the coefficient of e^{-ik th} of sum_j (H+|e^{i th}-x_j|^2)^m, and the relations (EPhi), (EPsi).
C. Search for irregular zeros of these systems, n = 4..8 (Gauss-Newton with random starting points).
Run: python3 Q1-lemmas_6_smallshift.py       (about 15 s)
"""
import math
import random
import time
from fractions import Fraction as Fr
import numpy as np
from scipy.optimize import least_squares

random.seed(11)
rng = np.random.default_rng(11)
fact = math.factorial


def gam(m, k, l):
    return Fr(fact(m), fact(l)*fact(l+k)*fact(m-2*l-k))


def pmul(a, b):
    r = [Fr(0)]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            r[i+j] += x*y
    return r


def ppow(a, e):
    r = [Fr(1)]
    for _ in range(e):
        r = pmul(r, a)
    return r


def padd(a, b):
    r = [Fr(0)]*max(len(a), len(b))
    for i, x in enumerate(a):
        r[i] += x
    for i, x in enumerate(b):
        r[i] += x
    return r


def GE(m, k, H):                      # factor in E_k(x;H) as polynomial in tau = |x_j|^2
    r = [Fr(0)]
    for l in range((m-k)//2+1):
        r = padd(r, [gam(m, k, l)*c for c in [Fr(0)]*l+ppow([H+1, Fr(1)], m-2*l-k)])
    return r


def GPhi(m, k, al, be):
    r = [Fr(0)]
    for l in range((m-k)//2+1):
        r = padd(r, [gam(m, k, l)*(al*be*(1-be))**l*c for c in [Fr(0)]*l+ppow([be, 1-be], m-2*l-k)])
    return r


def GPsi(m, k, be, s):
    lk = (m-k)//2
    r = [Fr(0)]
    for l in range(lk+1):
        r = padd(r, [gam(m, k, l)*s**l*(1-s)**(lk-l)*c for c in [Fr(0)]*l+ppow([be, 1-be], m-2*l-k)])
    return r


def deg(p):
    return max([i for i, c in enumerate(p) if c != 0], default=-1)


print('A. form of the systems')
Hs = [Fr(-1), Fr(-999, 1000), Fr(-1, 2), Fr(0), Fr(3), Fr(1000)]
U = [Fr(0), Fr(1, 7), Fr(1, 2), Fr(9, 10), Fr(1)]
cnt, zero_at_0, maxdef = 0, 0, 0
for n in range(2, 13):
    m = n-1
    for k in range(1, m+1):
        L = [('E', H, GE(m, k, H)) for H in Hs]
        L += [('Phi', (a, b), GPhi(m, k, a, b)) for a in U+[Fr(5)] for b in U]
        L += [('Psi', (b, s), GPsi(m, k, b, s)) for b in U for s in U]
        for name, par, p in L:
            assert all(c >= 0 for c in p) and 0 <= deg(p) <= m-k, (name, par, n, k)
            cnt += 1
            zero_at_0 += p[0] == 0
            if name == 'E' and par > -1:
                assert p[0] > 0 and deg(p) == m-k
            if name == 'E' and par == -1:
                assert deg(p) == m-k and (p[0] == 0) == (k < m)        # g_k(0) = 0 really occurs for H = -1
print('   %d factors: all coefficients >= 0, 0 <= degree <= n-1-k, never identically zero; %d of them vanish at 0' % (cnt, zero_at_0))

print('B. identities')


def cm(a, b):
    return (a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0])


def cpw(a, k):
    r = (Fr(1), Fr(0))
    for _ in range(k):
        r = cm(r, a)
    return r


ev = lambda p, x: sum(c*x**i for i, c in enumerate(p))
cnt = 0
for _ in range(60):
    n = random.randint(2, 6)
    m = n-1
    H = random.choice([Fr(-1), Fr(-1, 2), Fr(random.randint(-6, 20), 7)])
    if H < -1:
        H = Fr(-1)
    x = [(Fr(random.randint(-5, 5), 3), Fr(random.randint(-5, 5), 4)) for _ in range(n)]
    N = sum(a*a+b*b for a, b in x)
    if N == 0:
        continue
    lau = {}
    for a, b in x:                    # (H+1+|x|^2 - x w^{-1} - conj(x) w)^m as Laurent polynomial in w = e^{i th}
        base = {0: (H+1+a*a+b*b, Fr(0)), -1: (-a, -b), 1: (-a, b)}
        cur = {0: (Fr(1), Fr(0))}
        for _ in range(m):
            new = {}
            for e1, c1 in cur.items():
                for e2, c2 in base.items():
                    z = cm(c1, c2)
                    o = new.get(e1+e2, (Fr(0), Fr(0)))
                    new[e1+e2] = (o[0]+z[0], o[1]+z[1])
            cur = new
        for e, z in cur.items():
            o = lau.get(e, (Fr(0), Fr(0)))
            lau[e] = (o[0]+z[0], o[1]+z[1])
    D = 1+H+N
    be = (1+H)/D
    c_ = N/D**2
    s = c_/(1+c_)
    for k in range(1, m+1):
        def tot(poly, scale):         # sum_j x_j^k poly(|x_j|^2/scale)
            re = sum(cpw(z, k)[0]*ev(poly, (z[0]**2+z[1]**2)/scale) for z in x)
            im = sum(cpw(z, k)[1]*ev(poly, (z[0]**2+z[1]**2)/scale) for z in x)
            return re, im
        E = tot(GE(m, k, H), 1)
        assert tuple((-1)**k*z for z in lau[-k]) == E
        # E_k = |x|^k D^{m-k} Phi_k(x/|x|) = |x|^k D^{m-k} (1+c)^{l_k} Psi_k(x/|x|), and |x|^k Psi_k(x/|x|) = sum x_j^k (...)(|x_j|^2/|x|^2)
        Ps = tot(GPsi(m, k, be, s), N)
        assert E == tuple(D**(m-k)*(1+c_)**((m-k)//2)*z for z in Ps)
        if H > -1:
            Ph = tot(GPhi(m, k, 1/(1+H), be), N)
            assert E == tuple(D**(m-k)*z for z in Ph)
        cnt += 1
print('   Fourier coefficients, (EPhi) and (EPsi) exact in %d cases (H = -1 included)' % cnt)

print('C. search for irregular zeros')


def system(kind, m, par):
    if kind == 'E':
        P = [GE(m, k, Fr(par)) for k in range(1, m+1)]
    elif kind == 'Phi':
        P = [GPhi(m, k, Fr(par[0]), Fr(par[1])) for k in range(1, m+1)]
    else:
        P = [GPsi(m, k, Fr(par[0]), Fr(par[1])) for k in range(1, m+1)]
    return [np.array([float(c) for c in p])/float(sum(p)) for p in P]


def irregularity(z):
    n = len(z)
    r = np.abs(z)
    if r.min() < 1e-9*r.max():
        return 1.0
    w = (z/r)**n
    a = np.sort(np.angle(z) % (2*np.pi))
    gap = np.diff(np.concatenate([a, [a[0]+2*np.pi]]))
    return max((r.max()-r.min())/r.max(), np.abs(w-w.mean()).max(), np.abs(gap-2*np.pi/n).max())


t0 = time.time()
cfg = [('E', -1), ('E', '-9/10'), ('Phi', (1, 0)), ('Phi', (0, '1/2')), ('Phi', (1, 1)), ('Psi', (0, 1)), ('Psi', ('1/2', 1)), ('Psi', (1, '1/2')), ('Psi', (1, 1))]
conv, bad, runs = 0, 0, 0
for n in range(4, 9):
    m = n-1
    for kind, par in cfg:
        P = system(kind, m, par)

        def F(v):
            z = v[:n]+1j*v[n:]
            t = np.abs(z)**2
            out = [np.sum(z**(k+1)*np.polyval(P[k][::-1], t)) for k in range(m)]
            return np.array([o.real for o in out]+[o.imag for o in out]+[np.sum(t)-1.0*(n if kind == 'E' else 1), 0.0])   # (rotation is free)
        for _ in range({4: 24, 5: 24, 6: 18, 7: 12, 8: 8}[n]):
            v0 = rng.normal(size=2*n)
            v0 *= math.sqrt((n if kind == 'E' else 1)/np.sum(v0**2))
            r = least_squares(F, v0, method='lm', xtol=1e-14, ftol=1e-14, gtol=1e-14, max_nfev=250*n)
            runs += 1
            if np.abs(r.fun).max() < 1e-10:
                conv += 1
                bad += irregularity(r.x[:n]+1j*r.x[n:]) > 1e-3
print('   %d runs, %d converged to a zero, irregular zeros: %d   (%.0f s)' % (runs, conv, bad, time.time()-t0))
assert bad == 0 and conv > 100

print('ALL OK')
