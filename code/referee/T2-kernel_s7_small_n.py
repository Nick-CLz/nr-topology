# n<=8: the ingredients used through Remark 8.8 (proof of Prop. 8.5(i), v_k=m-k), exact numbers, and W>0 on a grid.
from fractions import Fraction as F
import numpy as np
from math import factorial, cosh
c = lambda n, k: 1-F(k, n)
for n in range(3, 9):
    m = n-1; al = [c(n, k)*(m-k)**2 if k <= m else F(0) for k in range(n+3)]
    conv = all(al[i-1]-2*al[i]+al[i+1] >= 0 for i in range(1, n+2))
    q = {k: 2*c(n, k)*(1-F(k, m))**4 for k in range(1, m+1)}
    print("n=%d convex:%s  a0-2a1+a2=%s (6-10/n=%s)  q_k*m^4=%s" % (n, conv, al[0]-2*al[1]+al[2], 6-F(10, n), [str(q[k]*m**4) for k in q]))
q8 = {k: 2*c(8, k)*(1-F(k, 7))**4 for k in range(1, 8)}; q7 = {k: 2*c(7, k)*(1-F(k, 6))**4 for k in range(1, 7)}
mono = all(2*c(n, k)*(1-F(k, n-1))**4 <= 2*c(n+1, k)*(1-F(k, n))**4 for n in range(3, 8) for k in range(1, n))
print("q_k increasing in n:", mono)
print("cos>=0: sum q2..q6 =", sum(q8[k] for k in range(2, 7)), "(1351/2401)")
print("cos<0,cos2<0: ", float(q8[1]**2/(8*q8[2])+q8[2]+q8[4]+q8[5]+q8[6])*2401, "< 1717")
print("cos<0,cos2>=0, n=7:", float((q7[1]+q7[3]+q7[4]+q7[5]+q7[6])*1296), "< 1179")
print("n=8: P2 >=", 7**4*(1-(q8[1]+q8[3]+q8[4]+q8[5]+q8[6])), " P3 >=", 7**6-2*sum(c(8, k)*(7-k)**6 for k in range(1, 8) if k != 2))
A, B, Cc = F(475, 200), F(2805, 240), F(301035, 7200); print("discriminant:", float(B*B-4*A*Cc), "<0")
# W on a grid (v_k=delta_k=m-k): W = F_n + (cosh(m t)-1) - ... written with exact cosh
for n in range(3, 11):
    m = n-1; th = np.linspace(0, np.pi, 1501); k = np.arange(1, m+1); ck = 1-k/n; cs = np.cos(np.outer(k, th))
    Fn = 1+2*(ck[:, None]*cs).sum(0); best = 9
    for t in np.concatenate([np.linspace(.01, 3, 500)]):
        lo = 1+(m-k)**2*t*t/2; up = np.cosh((m-k)*t)
        W = np.cosh(m*t)+2*(ck[:, None]*np.where(cs >= 0, lo[:, None], up[:, None])*cs).sum(0)
        best = min(best, (W/t**2).min())
    print("n=%2d  min W/tau^2 on grid = %.4f" % (n, best))
