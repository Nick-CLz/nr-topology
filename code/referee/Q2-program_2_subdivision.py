#!/usr/bin/env python3
"""Checker Q2-program, part (a), second method: two-dimensional subdivision with outward rounding.

Same claim and notation as in Q2-program_1_elimination.py:  W(tau,theta) >= eps*tau^2 > 0.   No polynomial algebra is used.

 * theta = theta' (first half) or theta = pi-theta' (second half) with theta' in [0,pi/2], t = tan(theta'/2) in [0,1].
   At a rational t the numbers cos k theta', sin k theta' are the exact rational numbers Re, Im of ((1+it)^2/(1+t^2))^k.
   An interval [t_a,t_b] corresponds to an interval of theta' of length <= h = 2(t_b-t_a)/(1+t_a^2).
 * For theta' = theta_a+u, 0 <= u <= h, Taylor's formula with second-order remainder at theta_a gives
        sum a_k cos k theta' >= min( G, G+hG'-h^2/2 sum|a_k|k^2 )      (the minorant is concave in u)
   for F_n and for P_1, and similarly an upper bound for each (cos k theta)_- , cut off at 0 and 1.  All lower (upper) bounds are
   rounded down (up) to multiples of 2^-64.
 * This gives rational lower bounds f >= 0, p_1, ..., p_I for F_n, P_1, ..., P_I on the theta-interval; p_I >= 0 and delta_k <= m
   give P_i >= 0 for i > I.  Then f/T + (p_1/2-eps) + sum_{2<=i<=I} p_i T^(i-1)/(2i)! > 0 is proved for 0 < T <= T_max by bisection of
   the T-interval (each term is monotone in T, so its smallest value on [T_a,T_b] is at one end; for T_a = 0 the first term is
   bounded below by f/T_b >= 0), and for T >= T_max by the substitution T = T_max+y, after which all coefficients are >= 0.
 * If this fails, the theta-interval is halved.

usage: python3 Q2-program_2_subdivision.py [n ...]
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
import sys, time
from fractions import Fraction as Fr
from math import factorial, comb

SC = 1 << 64
def down(q): return Fr((q.numerator*SC)//q.denominator, SC)
def up(q): return -down(-q)

def problem(n, special=True):
    m = n-1
    v2 = [None]+[Fr((m-k)**2) for k in range(1, m+1)]
    if n == 10 and special: v2[2], v2[4], v2[6] = Fr(62), Fr(33), Fr(23)
    c = [None]+[Fr(n-k, n) for k in range(1, m+1)]
    de2 = [None]
    for k in range(1, m+1):
        d2 = Fr((m-k)**2)
        if v2[k] < d2: raise ValueError("v_k < m-k")
        de2.append(d2*(2-d2/v2[k]) if d2 else Fr(0))
        if de2[k] > m*m: raise ValueError("delta_k > m")
    return m, c, v2, de2

def bounds(n, prob, half, ta, tb, I):
    """rational lower bounds f, p_1..p_I on the theta-interval"""
    m, c, v2, de2 = prob
    h = up(2*(tb-ta)/(1+ta*ta))
    # exact powers of z = (1+i ta)^2/(1+ta^2)
    p, q = ta.numerator, ta.denominator
    zr, zi, zd = q*q-p*p, 2*p*q, q*q+p*p
    a, b, d = 1, 0, 1
    F0 = Fr(1); F1 = Fr(0); F2 = Fr(0)
    G0 = Fr(m*m); G1 = Fr(0); G2 = Fr(0)
    neg = [Fr(0)]*(m+1)
    for k in range(1, m+1):
        a, b, d = a*zr-b*zi, a*zi+b*zr, d*zd
        sgn = -1 if (half == 1 and k % 2) else 1               # cos k(pi-theta') = (-1)^k cos k theta'
        Ck = Fr(sgn*a, d); Sk = Fr(sgn*b, d)                   # value; derivative with respect to theta' is -k*Sk
        F0 += 2*c[k]*Ck; F1 -= 2*c[k]*k*Sk; F2 += 2*c[k]*k*k
        w = 2*c[k]*v2[k]
        G0 += w*Ck; G1 -= w*k*Sk; G2 += w*k*k
        e0 = -Ck; e1 = -Ck+h*k*Sk+h*h*k*k/2                    # -cos <= -Ck+u k Sk+u^2k^2/2, convex in u
        neg[k] = min(Fr(1), max(Fr(0), up(max(e0, e1))))
    f = max(Fr(0), down(min(F0, F0+h*F1-h*h*F2/2)))
    ps = [f, down(min(G0, G0+h*G1-h*h*G2/2))]
    for i in range(2, I+1):
        s = Fr(m)**(2*i)
        for k in range(1, m+1):
            if neg[k] and de2[k]: s -= 2*c[k]*v2[k]*de2[k]**(i-1)*neg[k]
        ps.append(down(s))
    return ps

def positive_in_T(ps, eps, Tmax=Fr(4), maxdepth=14):
    """f/T+(p_1/2-eps)+sum p_i T^(i-1)/(2i)! > 0 for all T > 0 ?  returns (bool, number of boxes)"""
    I = len(ps)-1
    if ps[I] < 0: return False, 0
    q = [Fr(0)]+[ps[i]/factorial(2*i) for i in range(1, I+1)]
    q[1] -= eps
    f = ps[0]
    # T >= Tmax:  f+sum q_i T^i with T = Tmax+y
    co = [sum(q[i]*comb(i, j)*Tmax**(i-j) for i in range(max(j, 1), I+1)) for j in range(I+1)]
    if co[0]+f <= 0 or min(co) < 0: return False, 0
    st = [(Fr(0), Tmax, 0)]; cnt = 0
    while st:
        lo, hi, dep = st.pop(); cnt += 1
        s = f/hi+q[1]; pl = Fr(1); ph = Fr(1)
        for i in range(2, I+1):
            pl *= lo; ph *= hi
            s += q[i]*(pl if q[i] >= 0 else ph)
        if s > 0: continue
        if dep >= maxdepth: return False, cnt
        mid = (lo+hi)/2
        # quick refusal: the value at the midpoint itself is not positive
        if f/mid+sum(q[i]*mid**(i-1) for i in range(1, I+1)) <= 0: return False, cnt
        st += [(lo, mid, dep+1), (mid, hi, dep+1)]
    return True, cnt

EPS = {3: "1.5", 4: "1.8", 5: "2.8", 6: "3.3", 7: "4.2", 8: "4.3", 9: "0.4", 10: "0.9"}

def run(n, special=True, eps=None, I=6, limit=60000, verbose=True):
    t0 = time.time(); prob = problem(n, special)
    eps = Fr(EPS[n]) if eps is None else Fr(eps)
    nth = 0; boxes = 0; small = Fr(1)
    for half in (0, 1):
        # stack of t-intervals; together they cover [0,1]
        st = [(Fr(j, 8), Fr(j+1, 8)) for j in range(8)]
        while st:
            ta, tb = st.pop()
            ok, cnt = positive_in_T(bounds(n, prob, half, ta, tb, I), eps); boxes += cnt
            if ok: nth += 1; small = min(small, tb-ta); continue
            if nth > limit or tb-ta < Fr(1, 2**22):
                if verbose: print("n=%d: NOT certified (eps=%s), half %d, t near %.8f" % (n, eps, half, float(ta)))
                return False
            mid = (ta+tb)/2; st += [(mid, tb), (ta, mid)]
    if verbose: print("n=%2d: W >= %s*tau^2 certified with %d theta-intervals (smallest t-width 2^-%d) and %d T-intervals, %.1fs"
                      % (n, EPS[n] if n in EPS else eps, nth, small.denominator.bit_length()-1, boxes, time.time()-t0))
    return True

if __name__ == "__main__":
    ns = [int(a) for a in sys.argv[1:]] or list(range(3, 11))
    ok = all([run(n) for n in ns])
    bad = [run(10, False, "0.000001", verbose=False), run(9, True, "0.512", verbose=False)] if not sys.argv[1:] else []
    if bad: print("controls (n=10 with v_k=m-k; n=9 with eps=0.512):", "certified, WRONG" if any(bad) else "not certified, as it must be")
    print("ALL CERTIFIED" if ok and not any(bad) else "FAILURE")
