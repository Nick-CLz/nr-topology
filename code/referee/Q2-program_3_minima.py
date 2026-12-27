#!/usr/bin/env python3
"""Checker Q2-program, parts (a) and (c).
 1. Test of the enclosures used in Q2-program_2_subdivision.py against 40-digit values at random points.
 2. Local minima of W/tau^2 for n = 3..10 with 30 digits (closed form of W with cosh).
 3. Part (c): for n = 10 and v_k = m-k the value W(tau^2=17/50, theta=pi) is negative (exact partial sum, rational bound for the tail);
    the range of tau^2 in which W < 0 at theta = pi.
 4. The value of V in the example for n = 6 after the proof of the proposition, exactly.
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
import sys, random, importlib.util
from fractions import Fraction as Fr
from math import factorial
import mpmath as mp

here = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("sub", os.path.join(here, "Q2-program_2_subdivision.py"))
sub = importlib.util.module_from_spec(spec); sys.dont_write_bytecode = True; spec.loader.exec_module(sub)
mp.mp.dps = 40

def f2m(q): return mp.mpf(q.numerator)/q.denominator

def P(n, prob, i, th):
    m, c, v2, de2 = prob
    if i == 0: return 1+2*sum(f2m(c[k])*mp.cos(k*th) for k in range(1, m+1))
    if i == 1: return m*m+2*sum(f2m(c[k]*v2[k])*mp.cos(k*th) for k in range(1, m+1))
    return mp.mpf(m)**(2*i)-2*sum(f2m(c[k]*v2[k]*de2[k]**(i-1))*max(-mp.cos(k*th), 0) for k in range(1, m+1))

def W(n, prob, T, th):
    """closed form"""
    m, c, v2, de2 = prob; t = mp.sqrt(T)
    s = mp.cosh(m*t)
    for k in range(1, m+1):
        ck = mp.cos(k*th); s += f2m(c[k])*(2+f2m(v2[k])*T)*ck
        if ck < 0 and de2[k]:
            d2 = f2m(de2[k]); d = mp.sqrt(d2)
            s += f2m(c[k])*ck*2*f2m(v2[k])/d2*(mp.cosh(d*t)-1-d2*T/2)
    return s

# 1 ---------------------------------------------------------------------------------------------------------------
random.seed(20261227); worst = None; cnt = 0
for n in range(3, 11):
    prob = sub.problem(n)
    for _ in range(60):
        half = random.randint(0, 1); w = Fr(1, 2**random.randint(3, 10)); j = random.randrange(w.denominator)
        ta, tb = j*w, (j+1)*w
        ps = sub.bounds(n, prob, half, ta, tb, 6)
        for _ in range(4):
            t = f2m(ta)+mp.mpf(random.random())*f2m(w); th = 2*mp.atan(t); th = mp.pi-th if half else th
            for i in range(7):
                gap = (P(n, prob, i, th)-f2m(ps[i]))/mp.mpf(n-1)**(2*i); cnt += 1
                assert gap > -mp.mpf(10)**-15, (n, i)
                worst = gap if worst is None else min(worst, gap)
    # series against closed form
    for _ in range(5):
        T = mp.mpf(random.random())*2; th = mp.mpf(random.random())*mp.pi
        ser = P(n, prob, 0, th)+sum(T**i/mp.factorial(2*i)*P(n, prob, i, th) for i in range(1, 60))
        assert abs(ser-W(n, prob, T, th)) < mp.mpf(10)**-25
print("enclosures of method 2: %d comparisons, smallest (true value - bound)/m^(2i) = %s; series = closed form of W" % (cnt, mp.nstr(worst, 3)))

# 2 ---------------------------------------------------------------------------------------------------------------
def newton_min(f, z):
    z = [mp.mpf(a) for a in z]
    for _ in range(25):
        h = mp.mpf(10)**-12
        gx = (f(z[0]+h, z[1])-f(z[0]-h, z[1]))/(2*h); gy = (f(z[0], z[1]+h)-f(z[0], z[1]-h))/(2*h)
        f0 = f(*z)
        a = (f(z[0]+h, z[1])-2*f0+f(z[0]-h, z[1]))/h**2; b = (f(z[0], z[1]+h)-2*f0+f(z[0], z[1]-h))/h**2
        c = (f(z[0]+h, z[1]+h)-f(z[0]+h, z[1]-h)-f(z[0]-h, z[1]+h)+f(z[0]-h, z[1]-h))/(4*h*h)
        D = a*b-c*c; dx = (gx*b-gy*c)/D; dy = (a*gy-c*gx)/D
        z = [z[0]-dx, z[1]-dy]
        if abs(dx)+abs(dy) < mp.mpf(10)**-13: break
    return z, f(*z)
print("infimum of W/tau^2 (v_k as in the paper):")
for n in range(3, 11):
    prob = sub.problem(n); vals = sorted((P(n, prob, 1, 2*mp.pi*j/n)/2, j) for j in range(1, n//2+1))
    line = "  n=%2d: limit tau->0 at theta=2pi*%d/%d: %s" % (n, vals[0][1], n, mp.nstr(vals[0][0], 10))
    if n >= 8:
        g = lambda T: W(n, prob, T, mp.pi)/T
        T = mp.findroot(lambda T: mp.diff(g, T), {8: 0.08, 9: 0.217, 10: 0.299}[n])
        line += ";  at theta=pi, tau^2=%s: %s" % (mp.nstr(T, 10), mp.nstr(g(T), 12))
        # one-sided slope in theta at pi vanishes; second derivative positive -> local minimum
        e = mp.mpf(10)**-8; line += " (d^2/dtheta^2 = %s)" % mp.nstr(2*(W(n, prob, T, mp.pi-e)/T-g(T))/e**2, 5)
    if n == 10:
        z, val = newton_min(lambda T, th: W(n, prob, T, th)/T, [0.0608, 0.79835*mp.pi])
        line += ";  second local minimum %s at tau^2=%s, theta=%s*pi" % (mp.nstr(val, 12), mp.nstr(z[0], 10), mp.nstr(z[1]/mp.pi, 10))
    print(line)

# 3 ---------------------------------------------------------------------------------------------------------------
def W_exact_upper(n, prob, T, x, I=60):
    m, c, v2, de2 = prob
    t = [Fr(1), x]
    for k in range(2, m+1): t.append(2*x*t[-1]-t[-2])
    s = 1+2*sum(c[k]*t[k] for k in range(1, m+1))+T/2*(m*m+2*sum(c[k]*v2[k]*t[k] for k in range(1, m+1)))
    for i in range(2, I+1):
        s += T**i/factorial(2*i)*(Fr(m)**(2*i)-2*sum(c[k]*v2[k]*de2[k]**(i-1)*max(-t[k], Fr(0)) for k in range(1, m+1)))
    first = (m*m*T)**(I+1)/Fr(factorial(2*I+2)); q = m*m*T/((2*I+3)*(2*I+4)); assert q < 1
    return s, s+first/(1-q)                                    # partial sum <= ... since P_i <= m^(2i) for all i
pl = sub.problem(10, False)
lo, hi = W_exact_upper(10, pl, Fr(17, 50), Fr(-1))
print("(c) n=10, v_k=m-k, theta=pi, tau^2=17/50: W <= %.12f (exact rational upper bound, negative: %s); tail bound %.1e" % (float(hi), hi < 0, float(hi-lo)))
g = lambda T: W(10, pl, T, mp.pi)
a = mp.findroot(g, (mp.mpf("0.05"), mp.mpf("0.3")), solver="anderson"); b = mp.findroot(g, (mp.mpf("0.34"), mp.mpf("0.8")), solver="anderson")
print("    W(tau,pi) < 0 for %s < tau^2 < %s (numerically)" % (mp.nstr(a, 8), mp.nstr(b, 8)))
T = mp.findroot(lambda T: mp.diff(lambda S: g(S)/S, T), 0.3); print("    min of W/tau^2 for v_k=m-k: %s at tau^2=%s, theta=pi" % (mp.nstr(g(T)/T, 10), mp.nstr(T, 8)))

# 4 ---------------------------------------------------------------------------------------------------------------
n, m = 6, 5; y1, y2 = Fr(3, 2), Fr(2, 3); rho = Fr(3, 2)       # r/s = 3/2, r^2 = 3/2, s^2 = 2/3
gk = {1: lambda y: Fr(1), 2: lambda y: 1+y**3, 3: lambda y: Fr(1), 4: lambda y: 1+y, 5: lambda y: Fr(1)}
V = (rho**m+rho**-m)/2
for k in range(1, 6):
    q = rho**(k-m)*gk[k](y1)/gk[k](y2); V += (1-Fr(k, n))*(q+1/q)*(-1)**k
print("n=6 example: r/s=3/2, V(r,s,pi) = %s; equals -1043/5184: %s" % (V, V == Fr(-1043, 5184)))
