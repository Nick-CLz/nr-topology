#!/usr/bin/env python3
"""Q1-lemmas, script 5: the paragraph after the proof of Proposition 8.5(i).

A. n = 10, v_k = m-k: W < 0 for th = pi, tau^2 = 17/50 (exact, with a bound for the tail); the whole interval of such tau^2.
B. n = 6: V = -1043/5184 (exact); V* > 0 for the same data.
C. "the proof works only for n <= 5": exact examples with V < 0 (degrees as in the proposition) for every n = 6, ..., 200;
   the minimum of V over all |L_k| <= (m-k) tau for n = 2, ..., 7; the numbers in the lines after (smallV).
D. The more general systems: g_k nondecreasing and y^{k-m} g_k(y) nonincreasing <=> -(m-k) tau <= L_k <= (m-k) tau.
E. n = 11: the paper says that no suitable numbers v_k were found.  Here it is PROVED that there are none: W is concave in
   each x_k = v_k^2 >= (m-k)^2, and four points (tau_j, th_j) with weights mu_j > 0 are given with
   sum_j mu_j W(tau_j, th_j) < 0 for ALL admissible v_1, ..., v_10 (exact rational arithmetic).
F. The optimal value of the concave problem for n = 8, ..., 20 (floating point), which shows where the method stops.
Run: python3 Q1-lemmas_5_after.py       (about 40 s)
"""
import math
import random
from fractions import Fraction as Fr
import numpy as np
from scipy.optimize import linprog

random.seed(3)
fact = [math.factorial(i) for i in range(140)]
F0 = Fr(0)

print('A. n = 10, v_k = m-k, th = pi')
n, m = 10, 9
c = [1-Fr(k, n) for k in range(n)]
Fn = 1+2*sum(c[k]*(-1)**k for k in range(1, n))
P1 = m*m+2*sum(c[k]*(m-k)**2*(-1)**k for k in range(1, n))
P = [Fn, P1]+[Fr(m**(2*i))-2*sum(c[k]*(m-k)**(2*i) for k in range(1, n, 2)) for i in range(2, 40)]


def Wup(t):
    s = sum(P[i]*t**i/fact[2*i] for i in range(40))
    x = m*m*t                                      # tail: P_i <= m^{2i}
    return s+x**40/fact[80]/(1-x/(81*82))


W0 = Wup(Fr(17, 50))
print('   F_n(pi) = %s, P_1 = %s, P_2 = %s, P_3 = %s' % (Fn, P[1], P[2], P[3]))
print('   W(sqrt(17/50), pi) <= %.9f < 0 (exact upper bound); relative to cosh(9 tau): %.2e' % (float(W0), float(W0)/math.cosh(9*math.sqrt(.34))))
assert W0 < 0
neg = [i for i in range(1, 1000) if Wup(Fr(i, 1000)) < 0]
print('   W(tau, pi) < 0 for tau^2 = %.3f, ..., %.3f (grid 0.001)' % (neg[0]/1000, neg[-1]/1000))
assert neg == list(range(neg[0], neg[-1]+1))

print('B. n = 6, g_1 = g_3 = g_5 = 1, g_2 = 1+y^3, g_4 = 1+y, r^2 = 3/2, s^2 = 2/3, th = pi')


def Vexact(n, rho, evenpoly=True):
    """g_k = 1 for odd k, 1+y^{m-k} for even k; r^2 = rho, s^2 = 1/rho; th = pi"""
    m = n-1
    tot = (rho**m+rho**-m)/2
    for k in range(1, n):
        ck = 1-Fr(k, n)
        g = (lambda y: Fr(1)) if k % 2 else (lambda y, e=m-k: 1+y**e if e else Fr(1))
        # f_k(r)/w(r) : f_k(s)/w(s) = rho^{k-m} g(rho)/g(1/rho)
        q = rho**(k-m)*g(rho)/g(1/rho)
        tot += ck*(q+1/q)*(-1)**k
    return tot


v6 = Vexact(6, Fr(3, 2))
print('   V =', v6, ' degrees of g_2, g_4: 3 <= 3, 1 <= 1')
assert v6 == Fr(-1043, 5184)
GX, GW = np.polynomial.legendre.leggauss(40)


def mid(a, k, m, v, s, t):
    p = np.nonzero(a)[0]
    lam, A = (k-m+2*p).astype(float), np.array(a, float)[p]
    if v == 0:
        return 2.0
    y = (s+t)/2+(t-s)/2*GX
    E = np.exp(np.outer(y, lam))
    q = np.sqrt((E@(A*(v-lam)))*(E@(A*(v+lam))))
    du = float((GW*(t-s)/2*q/(E@A)**2).sum())
    a1, a2 = [float((A*np.exp(lam*y_)).sum()) for y_ in (t, s)]
    return a1/a2+a2/a1+a1*a2*du*du


s, t = -math.log(1.5)/2, math.log(1.5)/2
g6 = {1: [1, 0, 0, 0, 0], 2: [1, 0, 0, 1], 3: [1, 0, 0], 4: [1, 1], 5: [1]}
Vs = math.cosh(5*(t-s))+sum((1-k/6)*mid(g6[k], k, 5, 5-k, s, t)*(-1)**k for k in range(1, 6))
print('   V* for the same data (v_k = m-k) = %.6f > 0' % Vs)
assert Vs > 0

print('C. without the u_k')
ok = []
for n in range(6, 201):
    best = min((Vexact(n, 1+Fr(a, 4*n)), a) for a in range(1, 13))
    ok.append(best[0] < 0)
print('   exact examples with V < 0 for all n = 6..200:', all(ok))
assert all(ok)
tau = np.concatenate([10**np.linspace(-4, 0, 200), np.linspace(1, 8, 100)])
th = np.linspace(0, math.pi, 4001)
for n in range(2, 8):
    m = n-1
    ck = np.array([1-k/n for k in range(1, n)])
    Cm = np.maximum(-np.cos(np.outer(np.arange(1, n), th)), 0)
    Fn_ = 1+2*(ck[:, None]*np.cos(np.outer(np.arange(1, n), th))).sum(0)
    ch = np.expm1(m*tau)+np.expm1(-m*tau)
    G = np.array([(np.expm1((m-k)*tau)+np.expm1(-(m-k)*tau)) for k in range(1, n)])
    val = (ch[:, None]/2+Fn_[None, :]-np.einsum('k,kt,kh->th', ck, G, Cm))/(ch[:, None]/2)
    print('   n = %d: min over tau, th, |L_k| <= (m-k) tau of V/(cosh(m tau)-1) = %.4f' % (n, val.min()))
    assert (val.min() > 0) == (n <= 5)
br = {n: [2*(1-Fr(k, n))*Fr((n-1-k)**2, (n-1)**2) for k in range(1, n-1)] for n in (3, 4, 5)}
print('   coefficients in the last bracket of (smallV):', {n: [str(x) for x in v] for n, v in br.items()})
assert 1-sum(br[3]) == Fr(2, 3) and 1-sum(br[4]) == Fr(2, 9) and 1-br[5][0]-br[5][2] == Fr(1, 20)
assert 1-br[5][1]-br[5][2] == Fr(13, 20) and Fr(13, 20)**2 > Fr(81, 200)          # 13/20 > 9/(10 sqrt 2)

print('D. more general systems')
viol = 0
for _ in range(20000):
    n = random.randint(2, 5)
    m = n-1
    k = random.randint(1, m)
    # log g(e^x) piecewise linear with slopes in [0, m-k]: exactly the class g nondecreasing, y^{k-m} g nonincreasing
    x = sorted(random.uniform(-3, 3) for _ in range(6))
    sl = [random.choice([0, m-k, random.uniform(0, m-k)]) for _ in range(5)]
    i, j = sorted(random.sample(range(6), 2))
    dlogg = sum(sl[a]*(x[a+1]-x[a]) for a in range(i, j))                          # y = e^x = r^2
    ta = (x[j]-x[i])/2                                                            # log(r/s)
    L = (k-m)*ta+dlogg
    viol += abs(L) > (m-k)*ta+1e-12
print('   |L_k| <= (m-k) log(r/s): violations in 20000 random cases:', viol)
assert viol == 0

print('E. n = 11: no constants v_k work (exact)')
n, m = 11, 10
c = [1-Fr(k, n) for k in range(n)]
pts = [(Fr(1, 10), Fr(-3, 25)), (Fr(1, 8), Fr(-27, 50)), (Fr(1, 8), Fr(-9, 10)), (Fr(3, 10), Fr(-1))]   # (tau^2, cos th)
mu = [Fr(70), Fr(89), Fr(138), Fr(47)]
I = 14


def cheb(x):
    r = [Fr(1), x]
    for k in range(2, m+1):
        r.append(2*x*r[-1]-r[-2])
    return r


C = [cheb(x) for _, x in pts]
const = F0
for (tj, xj), Cj, w in zip(pts, C, mu):
    y = m*m*tj                                        # cosh(m tau) <= partial sum + remainder
    ch = sum(y**i/fact[2*i] for i in range(I+1))+y**(I+1)/fact[2*I+2]/(1-y/((2*I+3)*(2*I+4)))
    const += w*(ch+2*sum(c[k]*Cj[k] for k in range(1, m+1)))


def h(k, x):
    """upper bound of the part of sum mu_j W(tau_j, th_j) that depends on x = v_k^2 (terms i > I are <= 0 and dropped)"""
    d2 = (m-k)**2
    val = F0
    for (tj, _), Cj, w in zip(pts, C, mu):
        val += w*c[k]*tj*x*Cj[k]
        if d2 > 0 and Cj[k] < 0:
            val += w*2*c[k]*Cj[k]*sum(tj**i/fact[2*i]*x*(d2*(2-Fr(d2)/x))**(i-1) for i in range(2, I+1))
    return val


def dh(k, x):
    d2 = (m-k)**2
    val = F0
    for (tj, _), Cj, w in zip(pts, C, mu):
        val += w*c[k]*tj*Cj[k]
        if d2 > 0 and Cj[k] < 0:
            val += w*2*c[k]*Cj[k]*sum(tj**i/fact[2*i]*Fr(d2)**(i-1)*(2*x-d2)**(i-2)/x**(i-1)*(2*x+(i-2)*d2) for i in range(2, I+1))
    return val


tot = const
opt = []
for k in range(1, m+1):
    lo = Fr((m-k)**2)
    if k == m:
        assert dh(k, Fr(1)) <= 0                      # linear and nonincreasing in v_m^2 >= 0
        sup, x0 = F0, F0
    elif dh(k, lo) <= 0:                              # concave: maximum at the left end point
        sup, x0 = h(k, lo), lo
    else:
        a, b = lo, 2*lo
        while dh(k, b) > 0:
            a, b = b, 2*b
            assert b < 10**6
        for _ in range(12):
            mm = (a+b)/2
            a, b = (mm, b) if dh(k, mm) > 0 else (a, mm)
        sup, x0 = h(k, a)+dh(k, a)*(b-a), a           # concavity: h <= h(a)+h'(a)(x-a) on [a,b], h decreases after b
    # check of the derivative formula by an exact difference quotient (concave: h(x+e)-h(x) <= e h'(x))
    e = Fr(1, 10**6)
    if k < m:
        q = (h(k, lo+1+e)-h(k, lo+1))/e
        assert q <= dh(k, lo+1) and abs(q-dh(k, lo+1)) < Fr(1, 100)
    tot += sup
    opt.append(float(x0))
print('   sup over all v of sum_j mu_j W(tau_j,th_j) <= %.4f < 0;  normalised by sum mu_j (cosh(10 tau_j)-1): %.4f'
      % (float(tot), float(tot)/sum(float(w)*(math.cosh(m*math.sqrt(tj))-1) for (tj, _), w in zip(pts, mu))))
print('   maximising v_k^2 (all k):', [round(x, 2) for x in opt])
assert tot < 0

print('F. optimal value of min W/(cosh(m tau)-1) over all v (concave maximisation, floating point)')


def solve(n, iters=200):
    m = n-1
    c = np.array([1-k/n for k in range(1, m+1)])
    d = np.array([m-k for k in range(1, m+1)], float)
    tau = np.sqrt(np.concatenate([np.arange(1, 120)/200.0, np.linspace(.61, 4, 60)]))
    th = np.arccos(np.linspace(-1, 1, 801))
    C = np.cos(np.outer(th, np.arange(1, m+1)))
    Fn = 1+2*C@c
    Cm = np.maximum(-C, 0)
    den = np.cosh(m*tau)-1

    def G1(k, x, t):
        dl2 = d[k]**2*(2-d[k]**2/x)
        return 2*x/dl2*(np.cosh(np.sqrt(dl2)*t)-1-dl2*t*t/2)
    lo = np.where(d > 0, d*d, 0.0)
    hi = np.where(d > 0, 1e3*d*d, 1e4)
    x = np.where(d > 0, 1.05*d*d, 0.5)
    A, b, best, ub = [], [], (-9, None), 9
    for it in range(iters):
        G = np.zeros((len(tau), m))
        dG = np.zeros((len(tau), m))
        for k in range(m-1):
            G[:, k] = G1(k, x[k], tau)
            hh = 1e-6*x[k]
            a_ = max(x[k]-hh, lo[k])
            dG[:, k] = (G1(k, x[k]+hh, tau)-G1(k, a_, tau))/(x[k]+hh-a_)
        W = ((den+Fn[:, None]).T+tau[:, None]**2*(C@(c*x))[None, :]-(G*c)@Cm.T)/den[:, None]
        if W.min() > best[0]:
            best = (W.min(), x.copy())
        idx = {(i, int(W[i].argmin())) for i in np.argsort(W.min(axis=1))[:15]} | {(int(W[:, j].argmin()), int(j)) for j in np.argsort(W.min(axis=0))[:15]}
        for (i, j) in idx:
            g = c*(tau[i]**2*C[j]-Cm[j]*dG[i])/den[i]
            A.append(np.concatenate([-g, [1.0]]))
            b.append(W[i, j]-g@x)
        r = linprog(np.concatenate([np.zeros(m), [-1]]), A_ub=np.array(A), b_ub=np.array(b), bounds=[(lo[k], hi[k]) for k in range(m)]+[(-10, 10)], method='highs')
        ub = -r.fun
        if ub-best[0] < 1e-6:
            break
        x = 0.7*r.x[:m]+0.3*best[1] if it % 3 else r.x[:m]
    return best, ub


for n in list(range(8, 14))+[16, 20]:
    best, ub = solve(n)
    print('   n = %2d: optimum between %+.4f and %+.4f' % (n, best[0], ub)+('   v_k^2 = '+str([round(float(z), 1) for z in best[1]]) if n in (9, 10) else ''))
    assert (best[0] > 0) if n <= 10 else (ub < 0)
print('ALL OK')
