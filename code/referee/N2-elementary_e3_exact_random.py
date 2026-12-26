#!/usr/bin/env python3
"""N2-elementary, part (e), script 3: EXACT (rational arithmetic) random test of step 8 and of every intermediate
inequality of its hand proof.  No rounding anywhere; m is a random rational >= 29 (integers and non-integers).

At each random admissible point (m, J, x, s_1..s_J) the following are tested exactly:
   (T0) LHS > 0;
   (T1) if U < 0:  mu* <= (3/2) sigma, q <= (3/2) sigma, |U| <= 1 - 2ax - 2x^2 D, LHS >= sigma (a - (9/2)x + 6ax^2) > 0;
   (T2) if U >= 0: LHS >= sigma G(x), G = a(1+2x^2) - x - 2xD[2 - s_min(1+2x^2)];
   (T3) G(x) > 0, through the chain of the note:
        t >= theta: t G(x;1/2) = (1-x)c - delta u, and the bound of the interval that contains x
                    ([0,3/5]: >= 128/1715 - 1/15; [3/5,5/6]: >= 1/250; [5/6,1): > (53/324) delta);
        t <  theta: t < 1/10, a(1+2x^2) - x >= 1.706, bracket <= 0.6, and if bracket > 0: t/theta > 5/11, 2xD < 2.65;
                    G > 0.116.
Points are sampled uniformly, near x = 0, near x = 1, in the layer (t = r theta, 0 < r < 2), on the boundary of the
range of the s_j, and at the two "seams" x = 3/5, 5/6 and t = theta exactly.
"""
import random
from fractions import Fraction as Fr

random.seed(77)
viol = []
stat = dict(points=0, Uneg=0, layer=0, layer_brpos=0, seam=0)
minL = (None, None)

def rnd(lo, hi, den=10**6):
    return Fr(random.randint(int(lo*den), int(hi*den)), den)

def test(m, x, s):
    global minL
    a = m/(m + 1); dl = 1 - a; t = 1 - x*x; D = (1 - a*x)/t
    th = (8*m + 4)/(3*m*m)
    smin = max(Fr(1, 2), th/(th + t))
    assert all(smin <= v <= 1 for v in s)
    J = len(s)
    sigma = sum(s); q = sum(v*(2 - v) for v in s)
    mustar = sum(v*(1 + t - v)/(1 - x*x*v) for v in s)
    U = 2*a*x - 1 + 2*x*x*D*sigma
    LHS = a*sigma + x*min(sigma*U, mustar*U) - 2*x*D*q
    stat['points'] += 1
    if not LHS > 0: viol.append(('T0', m, x, s))
    r = LHS/sigma
    if minL[0] is None or r < minL[0]:
        minL = (r, (m, J, x, s))
    if U < 0:
        stat['Uneg'] += 1
        ok = (mustar <= Fr(3, 2)*sigma and q <= Fr(3, 2)*sigma and -U <= 1 - 2*a*x - 2*x*x*D
              and LHS >= sigma*(a - Fr(9, 2)*x + 6*a*x*x) and a - Fr(9, 2)*x + 6*a*x*x > 0)
        if not ok: viol.append(('T1', m, x, s))
    else:
        G = a*(1 + 2*x*x) - x - 2*x*D*(2 - smin*(1 + 2*x*x))
        if not LHS >= sigma*G: viol.append(('T2', m, x, s))
    # (T3): the chain for G > 0 (independent of the s_j)
    G = a*(1 + 2*x*x) - x - 2*x*D*(2 - smin*(1 + 2*x*x))
    c = 1 - 3*x + x*x + 4*x**3; u = 2 - (2*x*x - 1)**2
    if t >= th:
        tG = (1 - x)*c - dl*u
        ok = (t*(a*(1 + 2*x*x) - x - 2*x*D*(2 - Fr(1, 2)*(1 + 2*x*x))) == tG) and smin == Fr(1, 2)
        if x <= Fr(3, 5):
            ok = ok and tG >= Fr(128, 1715) - Fr(1, 15) > 0 and c >= Fr(64, 343) and u <= 2
        if Fr(3, 5) <= x <= Fr(5, 6):
            ok = ok and tG >= Fr(1, 250) and c >= Fr(53, 125)
        if x >= Fr(5, 6):
            ok = ok and tG > Fr(53, 324)*dl and u <= Fr(599, 324) and c >= Fr(163, 108) and 1 - x > Fr(4, 3)*dl
        ok = ok and G > 0
        if not ok: viol.append(('T3-I', m, x, s))
    else:
        stat['layer'] += 1
        br = 2 - smin*(1 + 2*x*x)
        ok = (t < Fr(1, 10) and a*(1 + 2*x*x) - x >= Fr(1706, 1000) and br <= Fr(6, 10) and G > Fr(116, 1000))
        if br > 0:
            stat['layer_brpos'] += 1
            ok = ok and t/th > Fr(5, 11) and 2*x*D < Fr(265, 100) and 2*x*D <= 1 + 2*dl/t
        if not ok: viol.append(('T3-II', m, x, s))

def sample_s(J, smin):
    mode = random.randint(0, 5)
    out = []
    for j in range(J):
        if mode == 0: y = Fr(0)
        elif mode == 1: y = Fr(1)
        elif mode == 2: y = rnd(0, 1)
        elif mode == 3: y = Fr(random.randint(0, 1))
        elif mode == 4: y = rnd(0, 1)**4
        else: y = Fr(0) if random.random() < 0.7 else rnd(0, 1)
        out.append(smin + (1 - smin)*y)
    return out

for trial in range(30000):
    m = random.choice([Fr(29), Fr(30), Fr(31), Fr(29) + rnd(0, 1), Fr(29) + rnd(0, 100), Fr(random.randint(29, 10**6)),
                       Fr(29) + Fr(1, random.randint(1, 10**9))])
    th = (8*m + 4)/(3*m*m)
    J = random.choice([2, 2, 2, 3, 4, 6, 13, 50])
    mode = random.randint(0, 6)
    if mode == 0: x = rnd(0.000001, 0.999999)
    elif mode == 1: x = Fr(1, random.randint(2, 10**9))
    elif mode == 2: x = 1 - Fr(1, random.randint(2, 10**12))
    elif mode == 3:                                     # layer: t = r*theta, 0 < r < 2 ; x = rational approx of sqrt(1-t)
        r = rnd(0.000001, 2)
        tt = r*th
        x = Fr(int((1 - float(tt))**0.5*10**12), 10**12) if tt < 1 else rnd(0.9, 0.999)
    elif mode == 4: x = rnd(0.3, 0.6)
    elif mode == 5: x = random.choice([Fr(3, 5), Fr(5, 6), Fr(3, 7)])
    else:                                               # seam t ~ theta_m (as close as a 15-digit rational allows)
        x = Fr(int((1 - float(th))**0.5*10**15) + random.choice([0, 1]), 10**15)
    if not (0 < x < 1):
        continue
    if mode in (5, 6): stat['seam'] += 1
    t = 1 - x*x
    smin = max(Fr(1, 2), th/(th + t))
    test(m, x, sample_s(J, smin))

print('points:', stat)
print('violations:', len(viol))
for v in viol[:5]:
    print('   ', v[0], float(v[1]), float(v[2]), [float(w) for w in v[3]][:5])
r, (m, J, x, s) = minL
print(f'smallest LHS/sigma (exact value {float(r):.12f}) at m = {m}, J = {J}, x = {float(x):.9f}, s = {[float(w) for w in s][:4]}')
print('RESULT:', 'all exact tests passed' if not viol else 'VIOLATION')
