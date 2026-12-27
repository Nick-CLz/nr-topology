#!/usr/bin/env python3
"""Checker Q2-program, part (b): test of the function refined() of check_proof.py and of its helper functions.

 1. _chebs: T_k at rational points of the circle against exact powers; T_k(cos t) = cos kt with floating point.
 2. _bernstein: exact reconstruction of random polynomials from the coefficients; the convex-hull property at random points.
 3. _no_positive_root (Sturm): polynomials with known zeros (simple, multiple, at large and small places, negative, complex, missing
    middle coefficients) and random polynomials, against an independent count (Descartes' rule with bisection, Q2-program_1).
 4. The rounding function floor(x 2^20)/2^20 used by refined(): direction for negative numbers.
 5. The loop of refined() is repeated with its own helper functions for n = 3..10, and the resulting certificate (intervals and numbers
    A_0..A_6) is checked with independent tools: the intervals cover [-1,1] without gaps; F_n-A_0, P_1-A_1 and T_k+neg_k are >= 0 on
    each interval (Descartes' rule, Q2-program_1); A_i <= m^(2i) - 2 sum c_k v_k^2 delta_k^(2i-2) neg_k with neg_k >= 0; A_1 > 0,
    A_6 >= 0; and sum A_i T^i/(2i)! > 0 for T > 0 by subdivision of the T-axis (Q2-program_2) instead of Sturm's theorem.
 6. The same loop must fail for n = 10 with v_k = m-k.

usage: python3 Q2-program_4_certificate.py PATH/TO/check_proof.py [-v]
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
import sys, random, importlib.util, math
from fractions import Fraction as Fr
from math import factorial, comb
sys.dont_write_bytecode = True

def load(name, path):
    s = importlib.util.spec_from_file_location(name, path); mod = importlib.util.module_from_spec(s); s.loader.exec_module(mod); return mod
here = os.path.dirname(os.path.abspath(__file__))
E = load("elim", os.path.join(here, "Q2-program_1_elimination.py")); S = load("sub", os.path.join(here, "Q2-program_2_subdivision.py"))
if len(sys.argv) < 2: sys.exit(__doc__)
CP = load("cp", sys.argv[1]); verbose = "-v" in sys.argv
rng = random.Random(4711)
rat = lambda a, b, d=60: Fr(rng.randint(a*d, b*d), d)

# 1
T = CP._chebs(9); assert len(T) == 10
for _ in range(200):
    t = rat(-5, 5); x, y = (1-t*t)/(1+t*t), 2*t/(1+t*t); a, b = Fr(1), Fr(0)
    for k in range(10):
        assert E.ev(T[k], x) == a; a, b = a*x-b*y, a*y+b*x
assert [E.trim(p) for p in T] == [E.trim(p) for p in E.cheb(9)] and [len(p) for p in T] == list(range(1, 11))
print("1. _chebs: exact values at 200 rational points of the circle, k <= 9")

# 2
cnt = 0
for _ in range(400):
    D = rng.randint(0, 9); p = [rat(-5, 5) for _ in range(D+1)]
    if rng.random() < .2 and D: p[-1] = Fr(0)                  # leading coefficient 0: the format allows it
    a = rat(-1, 1); b = a+Fr(rng.randint(1, 60), 60)
    be = CP._bernstein(p, a, b); assert len(be) == D+1
    for _ in range(4):
        s = Fr(rng.randint(0, 60), 60); v = sum(be[i]*comb(D, i)*s**i*(1-s)**(D-i) for i in range(D+1))
        assert v == E.ev(p, a+(b-a)*s) and min(be) <= v <= max(be); cnt += 1
print("2. _bernstein: %d exact reconstructions" % cnt)

# 3
def known(roots_pos, roots_other, cplx, lead):
    p = [Fr(lead)]
    for r in roots_pos+roots_other: p = E.mul(p, [-r, Fr(1)])
    for (u, w) in cplx: p = E.mul(p, [u*u+w*w, -2*u, Fr(1)])
    return p
cnt = pos = 0
for _ in range(3000):
    rp = []
    for _ in range(rng.choice([0, 0, 1, 1, 2])):
        r = rng.choice([Fr(rng.randint(1, 300), 60), Fr(1, rng.randint(1, 10**6)), Fr(rng.randint(1, 10**6))]); rp += [r]*rng.choice([1, 2, 2, 3])
    rn = []
    for _ in range(rng.choice([0, 1, 2])): rn += [-Fr(rng.randint(1, 300), 60)]*rng.choice([1, 2])
    cx = [(rat(-3, 3), Fr(rng.randint(1, 200), 60*10**rng.randint(0, 4))) for _ in range(rng.choice([0, 1, 2]))]
    if cx and rng.random() < .3: cx.append(cx[0])
    p = known(rp, rn, cx, 1)
    if len(p) == 1 or p[0] == 0: continue
    if p[0] < 0: rp = rp+[Fr(1)]; p = E.mul(p, [Fr(-1), Fr(1)])  # the function requires q[0] > 0
    f = Fr(rng.randint(1, 50), 7); p = [f*c for c in p]
    q = p+[Fr(0)]*rng.choice([0, 0, 1])                         # trailing zeros are trimmed by the function
    assert CP._no_positive_root(q) == (len(rp) == 0), (rp, rn, cx); cnt += 1; pos += bool(rp)
rcnt = rpos = 0
while rcnt < 3000:
    d = rng.randint(2, 6); p = [rat(-4, 4, 7) if rng.random() < .85 else Fr(0) for _ in range(d+1)]; p[0] = abs(p[0]); p[-1] = abs(p[-1])
    if not p[0] or not p[-1]: continue
    g = p[:]                                                   # independent: zeros in (0,B) by Descartes, B = Cauchy bound
    B = 1+max(abs(c) for c in g[:-1])/g[-1]
    if not E.squarefree_mod(g): continue
    n = len(E.isolate(g, Fr(0), B)[0]); assert CP._no_positive_root(p) == (n == 0); rcnt += 1; rpos += n > 0
print("3. _no_positive_root: %d polynomials with prescribed zeros (%d with positive zeros, also multiple ones), %d random ones (%d with positive zeros)" % (cnt, pos, rcnt, rpos))

# 4
down = lambda x: Fr((x*2**20).__floor__(), 2**20)              # copied from refined()
for _ in range(2000):
    x = Fr(rng.randint(-10**12, 10**12), rng.randint(1, 10**7)); d = down(x); assert d <= x < d+Fr(1, 2**20)
print("4. the rounding function rounds down, also for negative numbers")

# 5
def loop(n, v2list, maxdep=25):
    """the loop of refined(), statement by statement, but it returns the certificate; None if the depth 25 is reached"""
    F = Fr; m = n-1; Ts = CP._chebs(m); cc = [F(n-k, n) for k in range(n)]; v2 = [None]+v2list; d2 = [F((m-k)**2) for k in range(n)]
    dl = [None]+[d2[k]*(2-d2[k]/v2[k]) if d2[k] else F(0) for k in range(1, n)]; assert all(v2[k] >= d2[k] and dl[k] <= m*m for k in range(1, n))
    Fn, Pq = [F(1)], [F(m*m)]
    for k in range(1, n): Fn = CP.padd(Fn, Ts[k], 2*cc[k]); Pq = CP.padd(Pq, Ts[k], 2*cc[k]*v2[k])
    todo = [(F(-1), F(0), 0), (F(0), F(1), 0)]; out = []
    while todo:
        a, b, dep = todo.pop()
        if dep >= maxdep: return None
        neg = [F(0)]+[max(F(0), -min(CP._bernstein(Ts[k], a, b))) for k in range(1, n)]
        A = [max(F(0), down(min(CP._bernstein(Fn, a, b)))), down(min(CP._bernstein(Pq, a, b)))]
        A += [down(m**(2*i)-2*sum(cc[k]*v2[k]*dl[k]**(i-1)*neg[k] for k in range(1, n))) for i in range(2, 7)]
        ok = A[1] > 0 and A[6] >= 0; how = "coefficients"
        if ok and min(A) < 0:
            poly = [x/factorial(2*i) for i, x in enumerate(A)]; poly = poly if poly[0] > 0 else poly[1:]
            ok = CP.trim(poly)[-1] > 0 and CP._no_positive_root(poly); how = "Sturm"
        if ok: out.append((a, b, dep, neg, A, how))
        else: h = (a+b)/2; todo += [(a, h, dep+1), (h, b, dep+1)]
    return sorted(out)

def nonneg_on(p, a, b):
    """p >= 0 on [a,b]: p+eta > 0 for a tiny eta is not enough; we use p > 0 inside and allow zeros at the ends or p+0"""
    if E.positive_on(p, a, b): return True
    # remove zeros at the end points and even zeros inside via the exact factorisation of the case at hand
    q = E.trim(p)
    while q and E.ev(q, a) == 0:                               # p = (x-a) q
        r = [Fr(0)]*(len(q)-1); c = Fr(0)
        for i in range(len(q)-1, 0, -1): c = q[i]+c*a; r[i-1] = c
        q = r
    s = 1
    while q and E.ev(q, b) == 0:                               # p = (b-x) q'
        r = [Fr(0)]*(len(q)-1); c = Fr(0)
        for i in range(len(q)-1, 0, -1): c = q[i]+c*b; r[i-1] = c
        q = r; s = -s
    q = E.scal(Fr(s), q)
    return E.positive_on(q, a, b)

speeds = {n: [Fr((n-1-k)**2) for k in range(1, n)] for n in range(3, 10)}; speeds[10] = [Fr(x) for x in (64, 62, 36, 33, 16, 23, 4, 1, 0)]
for n in range(3, 11):
    prob = S.problem(n); m, c, v2, de2 = prob; Tn = E.cheb(n)
    assert speeds[n] == v2[1:]                                 # the numbers v_k of the paper
    cert = loop(n, speeds[n])
    assert cert[0][0] == -1 and cert[-1][1] == 1 and all(u[1] == w[0] for u, w in zip(cert, cert[1:]))
    dy = max(max(z.denominator for z in r[:2]) for r in cert); assert dy & (dy-1) == 0
    F, P1 = [Fr(1)], [Fr(m*m)]
    for k in range(1, m+1): F = E.add(F, E.scal(2*c[k], Tn[k])); P1 = E.add(P1, E.scal(2*c[k]*v2[k], Tn[k]))
    E.check_F(n, F, Tn)                                        # F_n >= 0
    small = None
    for a, b, dep, neg, A, how in cert:
        assert A[0] >= 0 and A[1] > 0 and A[6] >= 0
        if A[0] > 0: assert nonneg_on(E.add(F, [-A[0]]), a, b)
        assert nonneg_on(E.add(P1, [-A[1]]), a, b)
        for k in range(1, m+1):
            assert neg[k] >= 0 and nonneg_on(E.add(Tn[k], [neg[k]]), a, b), (n, k, a, b)
        for i in range(2, 7):
            assert A[i] <= Fr(m)**(2*i)-2*sum(c[k]*v2[k]*de2[k]**(i-1)*neg[k] for k in range(1, m+1))
        ok, boxes = S.positive_in_T(A, Fr(0), Tmax=Fr(4), maxdepth=30); assert ok
        lam = Fr(0)                                            # how much room: largest eps of the form j/64 with A(T) >= eps*T
        for j in range(1, 400):
            if S.positive_in_T(A, Fr(j, 64), maxdepth=22)[0]: lam = Fr(j, 64)
            else: break
        small = lam if small is None else min(small, lam)
        if verbose and n >= 9: print("   n=%d [%s,%s] %s A=%s" % (n, a, b, how, ["%.4g" % float(x) for x in A]))
    st = sum(r[5] == "Sturm" for r in cert); a0 = sum(r[4][0] == 0 for r in cert)
    print("5. n=%2d: %2d intervals (shortest 2^-%d), %d by Sturm's theorem, %d with nonnegative coefficients, %d with A_0 = 0; all bounds and all polynomials confirmed; sum A_i T^i/(2i)! >= %.3f T"
          % (n, len(cert), max(r[2] for r in cert), st, len(cert)-st, a0, float(small)))
    if n >= 9: assert len(cert) == {9: 7, 10: 29}[n]
# 6
assert loop(10, [Fr((9-k)**2) for k in range(1, 10)]) is None
print("6. with v_k = m-k and n = 10 the loop does not end with a certificate (depth 25 reached), as it must be")
print("ALL CHECKS PASSED")
