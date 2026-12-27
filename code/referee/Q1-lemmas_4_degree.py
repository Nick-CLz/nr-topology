#!/usr/bin/env python3
"""Q1-lemmas, script 4: the proof of Proposition 8.5(i), every number in exact rational arithmetic.

A. alpha_k: convexity, Abel summation P_1 = sum N (alpha_{N-1}-2 alpha_N+alpha_{N+1}) F_N, the value 6-10/n (n = 2..60).
B. q_k(n) nondecreasing in n; the numbers 2401 q_k; the bounds 1351, 1717, 1179/1296, 2681.5, 30103.5; the discriminant;
   the three cases for the signs of cos th, cos 2th, compared with the true minima of P_2 over th.
C. An independent exact proof of W(tau,th) > 0 for all tau > 0 and all th, for every n = 2, ..., 10 (with the v_k of the paper).
   Method (not that of the paper): T_k(x) on [x0-h,x0+h] is bounded by the Taylor formula with |T_k''| <= k^2 (k^2-1)/3;
   the polynomial in t = tau^2 is shown to be positive on [0,b] by Bernstein coefficients with bisection and on [b,oo)
   by the signs of the coefficients of p(t+b) (no Sturm sequences).
D. V* >= W > 0 for random polynomials g_k (n = 2..10), V* computed from its definition with u_k by quadrature; the example
   n = 6 with V < 0.
Run: python3 Q1-lemmas_4_degree.py       (about 30 s)
"""
import math
import random
from fractions import Fraction as Fr
import numpy as np

F0, F1 = Fr(0), Fr(1)
fact = [math.factorial(i) for i in range(60)]

print('A. Abel summation and the lower bound of P_1')
for n in range(2, 61):
    m = n-1
    al = [(1-Fr(k, n))*(m-k)**2 if k <= m else F0 for k in range(n+3)]
    dd = [None]+[al[N-1]-2*al[N]+al[N+1] for N in range(1, n+2)]
    assert all(x >= 0 for x in dd[1:]) and all(al[k] >= al[k+1] for k in range(n+2))
    for k in range(0, m+1):                                     # coefficient of e^{ik th} on both sides
        assert al[k] == sum((N-k)*dd[N] for N in range(k+1, n+2))
    assert dd[1] == 6-Fr(10, n) > 0
print('   convex, nonincreasing, identity exact and alpha_0-2 alpha_1+alpha_2 = 6-10/n for n = 2..60')
print('   n = 2: alpha =', [str((1-Fr(k, 2))*(1-k)**2 if k <= 1 else 0) for k in range(3)], ' n = 3:',
      [str((1-Fr(k, 3))*(2-k)**2 if k <= 2 else 0) for k in range(4)])


def qk(n, k):
    m = n-1
    return 2*(1-Fr(k, n))*(1-Fr(k, m))**4 if k <= m else F0


print('B. the numbers for n <= 8')
for k in range(1, 8):
    v_ = [qk(n, k) for n in range(2, 9)]
    assert all(v_[i] <= v_[i+1] for i in range(len(v_)-1))
    assert all(v_[i] < v_[i+1] for i in range(len(v_)-1) if i+2 >= k+1)   # strict from n = k+1 on
q8 = [None]+[qk(8, k) for k in range(1, 8)]
q7 = [None]+[qk(7, k) for k in range(1, 7)]+[F0]
print('   2401 q_k (n = 8):', [float(2401*x) for x in q8[1:]])
assert [2401*x for x in q8[1:]] == [2268, Fr(1875, 2), 320, 81, 12, Fr(1, 2), 0]
c1 = sum(q8[2:7])
assert c1 == Fr(1351, 2401) < 1
c2 = q8[1]**2/(8*q8[2])+q8[2]+q8[4]+q8[5]+q8[6]
print('   case cos th < 0, cos 2th < 0: 2401 * bound =', float(2401*c2), '< 1717; maximiser y = q1/(4 q2) = %.4f < 1/sqrt 2' % float(q8[1]/(4*q8[2])))
assert c2 < Fr(1717, 2401) < 1
c3 = q7[1]+q7[3]+q7[4]+q7[5]+q7[6]
print('   case cos th < 0, cos 2th >= 0, n = 7: 1296 * bound =', float(1296*c3), '< 1179')
assert c3 < Fr(1179, 1296) < 1
s8 = 2401*(q8[1]+q8[3]+q8[4]+q8[5]+q8[6])
P3 = 7**6-2*sum((1-Fr(k, 8))*(7-k)**6 for k in range(1, 8) if k != 2)
print('   n = 8: P_1 >= %s, P_2 >= 2401 - %s = %s, P_3 >= %s' % (float(6-Fr(10, 8)), float(s8), float(2401-s8), float(P3)))
assert s8 == Fr(5363, 2) and P3 == Fr(60207, 2) and 6-Fr(10, 8) == Fr(19, 4)
disc = (Fr(561, 2)/24)**2-4*Fr(19, 8)*(P3/720)
print('   discriminant = %.3f < 0;  minimum of the quadratic = %.4f' % (float(disc), float(Fr(19, 8)-(Fr(561, 2)/24)**2/(4*P3/720))))
assert disc < 0
th = np.linspace(0, math.pi, 200001)
for n in range(2, 9):
    m = n-1
    ck = [1-k/n for k in range(n)]
    P2 = 1-sum(2*ck[k]*(1-k/m)**4*np.maximum(-np.cos(k*th), 0) for k in range(1, n))
    P1 = m*m+2*sum(ck[k]*(m-k)**2*np.cos(k*th) for k in range(1, n))
    assert P1.min() > 6-10/n-1e-9
    ge0 = np.cos(th) >= 0
    ne = (np.cos(th) < 0) & (np.cos(2*th) < 0)
    po = (np.cos(th) < 0) & (np.cos(2*th) >= 0)
    assert np.all(np.cos(3*th[ne]) > 0)
    print('   n = %d: min P_1 = %.4f (bound %.4f); min P_2/m^4 in the three cases: %.4f %.4f %.4f' % (n, P1.min(), 6-10/n, P2[ge0].min(), P2[ne].min(), P2[po].min()))

print('C. independent exact proof of W > 0 for n = 2..10')


def setup(n, own=None):
    m = n-1
    v2 = {k: Fr((m-k)**2) for k in range(1, m+1)}
    if own:
        v2.update({k: Fr(x) for k, x in own.items()})
    d2 = {}
    for k in range(1, m+1):
        d = m-k
        assert v2[k] >= d*d
        d2[k] = d*d*(2-Fr(d*d)/v2[k]) if d > 0 else F0
        assert d2[k] <= m*m
    return m, v2, d2


def cheb(x, m):
    """T_k(x), T_k'(x) for k = 0..m"""
    T, U = [F1, x], [F1, 2*x]
    for k in range(2, m+1):
        T.append(2*x*T[-1]-T[-2])
        U.append(2*x*U[-1]-U[-2])
    return T[:m+1], [F0]+[k*U[k-1] for k in range(1, m+1)]


NI = 8                                        # P_0 = F_n, P_1, ..., P_NI are used; P_i >= 0 for i > NI follows from P_NI >= 0


def lower(n, m, v2, d2, x0, h):
    T, dT = cheb(x0, m)
    M2 = [Fr(k*k*(k*k-1), 3) for k in range(m+1)]
    c = [1-Fr(k, n) for k in range(n)]

    def poly(w):                              # sum w_k T_k on the interval, lower bound by Taylor
        val = sum(w[k]*T[k] for k in range(m+1))
        der = abs(sum(w[k]*dT[k] for k in range(m+1)))
        return val-der*h-sum(abs(w[k])*M2[k] for k in range(m+1))*h*h/2
    A = [max(F0, poly([F1]+[2*c[k] for k in range(1, m+1)]))]
    A.append(max(6-Fr(10, n) if all(v2[k] == (m-k)**2 for k in v2) else Fr(-10**9),
                 poly([Fr(m*m)]+[2*c[k]*v2[k] for k in range(1, m+1)])))
    neg = [F0]+[max(F0, min(F1, -(T[k]-abs(dT[k])*h-M2[k]*h*h/2))) for k in range(1, m+1)]
    for i in range(2, NI+1):
        A.append(Fr(m)**(2*i)-2*sum(c[k]*v2[k]*d2[k]**(i-1)*neg[k] for k in range(1, m+1)))
    return A


def positive(p):
    """p[0]+p[1] t+... > 0 for all t > 0 ? (exact; True only if proved)"""
    p = list(p)
    if all(x >= 0 for x in p):
        return any(x > 0 for x in p)
    if p[0] < 0 or p[-1] <= 0:
        return False
    N = len(p)-1
    sh = lambda b: [sum(p[j]*math.comb(j, i)*b**(j-i) for j in range(i, N+1)) for i in range(N+1)]
    b = Fr(1, 64)
    while not all(x > 0 for x in sh(b)):
        b *= 2
        if b > 2**20:
            return False
    low = 0
    while low <= N and p[low] == 0:           # p = t^low (...)
        low += 1
    if p[low] < 0:
        return False
    r = p[low:]
    L = len(r)-1
    stack = [(F0, b, 0)]
    while stack:
        a0, b0, dep = stack.pop()
        w = b0-a0
        co = [sum(r[j]*math.comb(j, i)*a0**(j-i) for j in range(i, L+1))*w**i for i in range(L+1)]
        be = [sum(Fr(math.comb(i, j), math.comb(L, j))*co[j] for j in range(i+1)) for i in range(L+1)]
        if all(x > 0 for x in be):
            continue
        if dep > 12 or be[0] <= 0 or be[-1] <= 0:
            return False
        mid = (a0+b0)/2
        stack += [(a0, mid, dep+1), (mid, b0, dep+1)]
    return True


def prove(n, own=None, maxdep=14):
    m, v2, d2 = setup(n, own)
    stack, cnt, smallest = [(F0, F1, 0)], 0, 1.0
    while stack:
        x0, h, dep = stack.pop()
        A = lower(n, m, v2, d2, x0, h)
        ok = A[1] > 0 and A[NI] >= 0 and positive([A[i]/fact[2*i] for i in range(NI+1)])
        if ok:
            cnt += 1
            smallest = min(smallest, float(h))
            continue
        if dep >= maxdep:
            return None, float(x0)
        stack += [(x0-h/2, h/2, dep+1), (x0+h/2, h/2, dep+1)]
    return cnt, smallest


for n in range(2, 11):
    own = {2: 62, 4: 33, 6: 23} if n == 10 else None
    r = prove(n, own)
    m, v2, d2 = setup(n, own)
    print('   n = %2d: proved on %s intervals (smallest half-length %.5f), largest delta_k = %.3f <= m = %d' % (n, r[0], r[1], math.sqrt(max(d2.values())), m))
    assert r[0] is not None
r = prove(10, None, maxdep=9)
print('   control n = 10 with v_k = m-k:', 'NOT provable, first failure near cos th = %.4f' % r[1] if r[0] is None else 'proved ???')
assert r[0] is None

print('D. V* from its definition for random polynomials')
GX, GW = np.polynomial.legendre.leggauss(24)
rng = np.random.default_rng(5)


def mid(a, k, m, v, s, t):
    """phi(t)/phi(s)+phi(s)/phi(t)+phi(t)phi(s)(u(t)-u(s))^2 for phi = e^{(k-m)t} sum a_p e^{2pt}"""
    p = np.nonzero(a)[0]
    lam, A = (k-m+2*p).astype(float), a[p]
    ph = lambda y: np.exp(np.outer(y, lam))@A
    if v == 0:
        return 2.0
    np_ = max(1, int(math.ceil((t-s)*max(m-k, 1))))
    ed = np.linspace(s, t, np_+1)
    h = (ed[1]-ed[0])/2
    y = ((ed[:-1]+h)[:, None]+h*GX[None, :]).ravel()
    E = np.exp(np.outer(y, lam))
    q = np.sqrt((E@(A*(v-lam)))*(E@(A*(v+lam))))
    du = float((np.tile(GW, np_)*h*q/(E@A)**2).sum())
    a1, a2 = ph(np.array([t]))[0], ph(np.array([s]))[0]
    return a1/a2+a2/a1+a1*a2*du*du


def Wnum(n, v2, d2, tau, theta):
    m = n-1
    tot = math.cosh(m*tau)
    for k in range(1, m+1):
        c, ck = math.cos(k*theta), 1-k/n
        tot += ck*(2+v2[k]*tau**2)*c
        dl = math.sqrt(d2[k])
        if dl > 0:
            tot -= ck*2*v2[k]/d2[k]*(math.cosh(dl*tau)-1-d2[k]*tau**2/2)*max(-c, 0)
    return tot


worst, ratio, cnt, vneg = 1e9, 1e9, 0, 0
for _ in range(9000):
    n = int(rng.integers(2, 11))
    m, v2, d2 = setup(n, {2: 62, 4: 33, 6: 23} if n == 10 else None)
    v2 = {k: float(x) for k, x in v2.items()}
    d2 = {k: float(x) for k, x in d2.items()}
    s, tau = rng.uniform(-1.5, 1.5), 10**rng.uniform(-1.3, .4)
    theta = math.pi*(1-10**rng.uniform(-3, 0)) if rng.random() < .5 else rng.uniform(0, math.pi)
    if rng.random() < .3:
        s = -tau/2
    V = Vs = math.cosh(m*tau)
    for k in range(1, m+1):
        a = 10**rng.uniform(-4, 4, m-k+1)*(rng.random(m-k+1) < .5)
        mode = rng.random()
        if mode < .3:                                   # extreme: only the end terms, symmetric about 0
            a = np.zeros(m-k+1)
            a[0] = a[-1] = 1
        elif mode < .5:
            a = np.zeros(m-k+1)
            a[rng.choice([0, m-k])] = 1
        if not a.any():
            a[0] = 1
        p = np.arange(m-k+1)
        ph = lambda y: float((a*np.exp((k-m+2*p)*y)).sum())
        rho = ph(s+tau)/ph(s)
        V += (1-k/n)*(rho+1/rho)*math.cos(k*theta)
        Vs += (1-k/n)*mid(a, k, m, math.sqrt(v2[k]), s, s+tau)*math.cos(k*theta)
    W = Wnum(n, v2, d2, tau, theta)
    sc = math.cosh(m*tau)
    worst = min(worst, (Vs-W)/sc)
    ratio = min(ratio, W/(sc-1))
    vneg += V < 0
    cnt += 1
print('   %d cases: min (V*-W)/cosh(m tau) = %.2e (>= 0), min W/(cosh(m tau)-1) = %.4f (> 0); cases with V < 0: %d' % (cnt, worst, ratio, vneg))
assert worst > -1e-10 and ratio > 0
print('ALL OK')
