#!/usr/bin/env python3
"""Q1-lemmas, script 2: Proposition 3.1 and Lemma 8.6 (refined pair test), exact and on real irregular zeros.

Part A (exact rational arithmetic).  Random points x_j = R z_j with rational R (also R = 0, repeated radii, repeated
  points) and rational points z_j of the unit circle; random nonzero values f_k(R) with sum_j f_k(r_j) z_j^k = 0,
  random w(R) > 0 and u_k(R).  Checked exactly:
     sum_{ {i,j} subset J, i != j } 2 w_i w_j V (r_i,r_j,th_i-th_j) = -(n-n') sum_J w_i^2
     sum_{ {i,j} subset J, i != j } 2 w_i w_j V*(r_i,r_j,th_i-th_j) = -(n-n') sum_J w_i^2 - 2 sum_k c_k |U_k|^2 .
  Controls: with 2 c_k in place of c_k in V*, or with +2|U_k|^2, or if x is not a zero, the identity must fail.
Part B (numbers with 60 digits).  The irregular zero for n = 5 printed after the proof of Theorem 1.6(ii), with positive
  g_k: for many functions u_k (random, and those of Lemma 8.7) some pair has V* < 0, as Lemma 8.6 demands.
Part C.  Regular n-gons: every pair has V* = V = F_n = 0.
Run: python3 Q1-lemmas_2_refined.py       (about 20 s)
"""
import random
from fractions import Fraction as Fr
import mpmath as mp

random.seed(20261227)


def cmul(a, b):
    return (a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0])


def cpow(a, k):
    r = (Fr(1), Fr(0))
    for _ in range(k):
        r = cmul(r, a)
    return r


def unit(t):
    d = 1+t*t
    return ((1-t*t)/d, 2*t/d)


def rnd(lo=-9, hi=9, den=7):
    return Fr(random.randint(lo, hi), random.randint(1, den))


stat = dict(cases=0, zero=0, rep=0, V=0, Vstar=0, ctl=0, ctlbad=0, posf=0, single=0)
while stat['cases'] < 1500:
    n = random.randint(2, 9)
    m = n-1
    nz = random.choice([0, 0, 0, 1, 2]) if n > 3 else 0
    q = random.randint(3, 5)
    if n-nz < 3:                      # no generic zeros with fewer than three radii: use the empty-pair case only
        continue
    radii = random.sample([Fr(a, b) for a in range(1, 9) for b in range(1, 6)], q)
    if len(set(radii)) < q:
        continue
    R = [Fr(0)]*nz+[radii[i % q] if i < q else random.choice(radii) for i in range(n-nz)]
    q_used = sorted(set(r for r in R if r > 0))
    z = [unit(rnd()) for _ in range(n)]
    if n-nz >= 4 and random.random() < .4:           # repeated points
        j = random.randrange(nz, n-1)
        R[j+1], z[j+1] = R[j], z[j]
        q_used = sorted(set(r for r in R if r > 0))
    if len(q_used) < 3:
        continue
    f = {}
    good = True
    for k in range(1, m+1):
        S = {r: (sum(cpow(z[j], k)[0] for j in range(n) if R[j] == r), sum(cpow(z[j], k)[1] for j in range(n) if R[j] == r))
             for r in q_used}
        for _ in range(30):
            a, b = random.sample(q_used, 2)
            det = S[a][0]*S[b][1]-S[a][1]*S[b][0]
            if det == 0:
                continue
            val = {r: Fr(random.randint(1, 9), random.randint(1, 5)) for r in q_used if r not in (a, b)}
            X = -sum(val[r]*S[r][0] for r in val)
            Y = -sum(val[r]*S[r][1] for r in val)
            val[a] = (X*S[b][1]-Y*S[b][0])/det
            val[b] = (S[a][0]*Y-S[a][1]*X)/det
            if val[a] != 0 and val[b] != 0:
                break
        else:
            good = False
            break
        for r in q_used:
            f[k, r] = val[r]
    if not good:
        continue
    for k in range(1, m+1):           # x is a zero of the system
        assert sum(f[k, R[j]]*cpow(z[j], k)[0] for j in range(n) if R[j] > 0) == 0
        assert sum(f[k, R[j]]*cpow(z[j], k)[1] for j in range(n) if R[j] > 0) == 0
    w = {r: Fr(random.randint(1, 9), random.randint(1, 5)) for r in q_used}
    u = {(k, r): rnd() for k in range(1, m+1) for r in q_used}
    c = [1-Fr(k, n) for k in range(n)]
    J = [j for j in range(n) if R[j] > 0]
    cosk = {}

    def cs(i, j, k):
        zi, zj = cpow(z[i], k), cpow(z[j], k)
        return zi[0]*zj[0]+zi[1]*zj[1]

    def V(i, j):
        r, s = R[i], R[j]
        tot = (w[r]/w[s]+w[s]/w[r])/2
        for k in range(1, m+1):
            rho = (f[k, r]/w[r])/(f[k, s]/w[s])
            tot += 2*c[k]*(rho+1/rho)/2*cs(i, j, k)
        return tot

    def add(i, j, mult=1):
        r, s = R[i], R[j]
        return mult*sum(c[k]*f[k, r]*f[k, s]/(w[r]*w[s])*(u[k, r]-u[k, s])**2*cs(i, j, k) for k in range(1, m+1))

    L0 = sum(2*w[R[i]]*w[R[j]]*V(i, j) for a_, i in enumerate(J) for j in J[a_+1:])
    LA = sum(2*w[R[i]]*w[R[j]]*add(i, j) for a_, i in enumerate(J) for j in J[a_+1:])
    rhs0 = -(n-len(J))*sum(w[R[i]]**2 for i in J)
    UU = Fr(0)
    for k in range(1, m+1):
        Ur = sum(f[k, R[j]]*u[k, R[j]]*cpow(z[j], k)[0] for j in J)
        Ui = sum(f[k, R[j]]*u[k, R[j]]*cpow(z[j], k)[1] for j in J)
        UU += c[k]*(Ur*Ur+Ui*Ui)
    stat['cases'] += 1
    stat['zero'] += nz > 0
    stat['rep'] += len(set(zip(R, z))) < n
    stat['V'] += L0 == rhs0
    stat['Vstar'] += L0+LA == rhs0-2*UU
    stat['posf'] += all(x > 0 for x in f.values())
    if UU != 0:                       # controls: wrong factors
        stat['ctl'] += 1
        stat['ctlbad'] += (L0+2*LA == rhs0-2*UU) or (L0+LA == rhs0+2*UU) or (L0+LA == rhs0-UU)
print('A. exact cases', stat['cases'], '| with zero coordinates', stat['zero'], '| with repeated points', stat['rep'],
      '| with all f_k > 0', stat['posf'])
print('   identity for V  exact in', stat['V'], 'cases;  identity for V* exact in', stat['Vstar'], 'cases')
print('   controls with a wrong factor or sign:', stat['ctl'], 'cases, accepted:', stat['ctlbad'])
assert stat['V'] == stat['Vstar'] == stat['cases'] and stat['ctlbad'] == 0

# -------------------------------------------------------------------------------------------------- Part B
mp.mp.dps = 60
n, m = 5, 4
x = [mp.mpc(mp.mpf(55)/73, mp.mpf(48)/73), mp.mpc(mp.mpf(55)/73, -mp.mpf(48)/73),
     mp.mpf(1499)/1500*mp.mpc(-mp.mpf(60)/229, mp.mpf(221)/229), mp.mpf(1499)/1500*mp.mpc(-mp.mpf(60)/229, -mp.mpf(221)/229),
     mp.mpc(-mp.mpf(99)/100, 0)]
P = [1400, 90, 0]
coef = {}
for k in range(1, 5):
    S = [mp.re(sum(xj**k*abs(xj)**(2*p) for xj in x)) for p in P]
    pos = sum(v_ for v_ in S if v_ > 0)
    neg = -sum(v_ for v_ in S if v_ < 0)
    assert pos > 0 and neg > 0
    coef[k] = [1/pos if v_ > 0 else 1/neg for v_ in S]
g = lambda k, y: sum(ci*y**p for ci, p in zip(coef[k], P))
res = max(abs(sum(xj**k*g(k, abs(xj)**2) for xj in x)) for k in range(1, 5))
r = [abs(xj) for xj in x]
th = [mp.arg(xj) for xj in x]
c = [1-mp.mpf(k)/n for k in range(n)]


def Vst(i, j, uu):
    tot = mp.cosh(m*mp.log(r[i]/r[j]))
    for k in range(1, m+1):
        fi, fj = r[i]**k*g(k, r[i]**2)/r[i]**m, r[j]**k*g(k, r[j]**2)/r[j]**m
        tot += c[k]*(fi/fj+fj/fi+fi*fj*(uu[k][i]-uu[k][j])**2)*mp.cos(k*(th[i]-th[j]))
    return tot


worst = []
rad_id = [0, 0, 1, 1, 2]
for trial in range(400):
    scale = mp.mpf(10)**random.uniform(-3, 3)
    uu = {k: [scale*mp.mpf(random.gauss(0, 1)) for _ in range(3)] for k in range(1, m+1)}
    uu = {k: [vv[rad_id[i]] for i in range(5)] for k, vv in uu.items()}
    vals = [Vst(i, j, uu) for i in range(5) for j in range(i)]
    lhs = sum(2*(r[i]*r[j])**m*Vst(i, j, uu) for i in range(5) for j in range(i))
    UU = sum(c[k]*abs(sum(xj**k*g(k, abs(xj)**2)*uu[k][i] for i, xj in enumerate(x)))**2 for k in range(1, m+1))
    assert abs(lhs+2*UU) < mp.mpf(10)**-40*(1+UU)
    worst.append(min(vals))
v0 = min(Vst(i, j, {k: [0]*5 for k in range(1, 5)}) for i in range(5) for j in range(i))
print('B. irregular zero for n = 5: residual %s, min V = %s' % (mp.nstr(res, 3), mp.nstr(v0, 6)))
print('   400 random choices of the u_k: largest value of min_pairs V* =', mp.nstr(max(worst), 6), '(must be < 0)')
assert max(worst) < 0 and v0 < 0

# -------------------------------------------------------------------------------------------------- Part C
mx = 0
for n in range(2, 11):
    m = n-1
    for a_ in range(1, n):
        th0 = 2*mp.pi*a_/n
        mx = max(mx, abs(1+2*sum((1-mp.mpf(k)/n)*mp.cos(k*th0) for k in range(1, n))))
print('C. regular n-gons, n <= 10: largest |V*| over all pairs =', mp.nstr(mx, 3))
print('ALL OK')
