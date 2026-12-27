#!/usr/bin/env python3
"""L3, script 4: a second proof of the statement "directions = square" for n = 4 which does not use the cases (a)-(e).

Statement.  Let |z_j| = 1 and for k = 1,2,3 let 0 < w1(k) <= w2(k) <= w3(k) <= w4(k) with sum_j w_j(k) z_j^k = 0.  Then the z_j are the
vertices of a square.

Rotate so that z4 = 1 and let theta_j = arg z_j (j = 1,2,3).  There are eight special points of the torus:
six labelled squares, (theta1,theta2,theta3) = a permutation of (90,180,270), and two degenerate points (90,90,180), (270,270,180).

LOCAL LEMMA (by hand).  In the open cubes |theta_j - theta_j*| < 30 deg around the eight points the only solutions are the six squares.
 Squares.  Let z_a = -e^{i ea}, z_c = i e^{i ec}, z_b = -i e^{i eb} with {a,b,c} = {1,2,3}, b < c, so w_b <= w_c (otherwise conjugate).
   Real and imaginary parts of the equations with k = 1 and k = 3:
     (R1)  w_c sin ec  - w_b sin eb   = w4 - w_a cos ea  >= 0        (I1)  w_a sin ea  = w_c cos ec  - w_b cos eb
     (R3)  w_b sin 3eb - w_c sin 3ec  = w4 - w_a cos 3ea >= 0        (I3)  w_a sin 3ea = w_b cos 3eb - w_c cos 3ec
   |eb| >= |ec|:  if ec > 0, use (R3), sin 3eb >= (w_c/w_b) sin 3ec >= sin 3ec; if ec < 0, use (R1), sin eb <= (w_c/w_b) sin ec <= sin ec.
   Then (I1) gives sin ea >= 0 and (I3) gives sin 3ea <= 0, so ea = 0 and equality holds everywhere: w_b = w_c, |eb| = |ec|; now (R1) and
   (R3) give eb = ec =: e, and the imaginary part of the equation with k = 2 is -(w_b+w_c) sin 2e = 0, so e = 0.
 Degenerate points.  z3 = -e^{i e3}, z1 = i e^{i e1}, z2 = i e^{i e2} (or conjugate).  Imaginary parts:
     k=1:  w3 sin e3 = w1 cos e1 + w2 cos e2 > 0,     k=3:  w3 sin 3e3 = -(w1 cos 3e1 + w2 cos 3e2) < 0,     impossible for |e3| < 60 deg.

GLOBAL PART (computer, exact integers).  The torus is covered by boxes with centre theta and half width h.  Up to a positive factor
sum_j w_j z_j^k is a convex combination of p1 = z4^k, p2 = (z4^k+z3^k)/2, p3 = (z4^k+z3^k+z2^k)/3, p4 = (z4^k+...+z1^k)/4, and in the box p_j
moves by at most M_j k h with M = (0, 1/2, 2/3, 3/4).  If for some k and some vector v one has v.p_j(centre) > |v| M_j k h for j = 1,...,4,
the box contains no solution.  We check that every box of half width 5 deg, after one subdivision of the remaining ones,
is excluded in this way or lies in one of the eight open cubes.  The vectors v are found in floating point, the inequalities are checked with integers.
"""
import itertools
import math
import random
import sys
import numpy as np
import sympy as sp
import mpmath as mp

# ------------------------------------------------------------------------------------------------ the local lemma
ea, eb, ec, e = sp.symbols('ea eb ec e', real=True)
wa, wb, wc, w4 = sp.symbols('wa wb wc w4', positive=True)
za, zb, zc = -sp.exp(sp.I*ea), -sp.I*sp.exp(sp.I*eb), sp.I*sp.exp(sp.I*ec)
fine = True


def zero(name, x):
    global fine
    good = sp.simplify(sp.expand_trig(sp.expand(x))) == 0
    fine &= good
    print(('ok    ' if good else 'FAIL  ') + name)


for k in (1, 3):
    S = sp.expand(w4 + wa*za**k + wb*zb**k + wc*zc**k, complex=True)
    re, im = S.as_real_imag()
    sg = 1 if k == 1 else -1
    zero(f'(R{k})', re - (w4 - wa*sp.cos(k*ea) - sg*(wc*sp.sin(k*ec) - wb*sp.sin(k*eb))))
    zero(f'(I{k})', im - (-wa*sp.sin(k*ea) + sg*(wc*sp.cos(k*ec) - wb*sp.cos(k*eb))))
S = sp.expand((w4 + wa*za**2 + wb*zb**2 + wc*zc**2).subs({ea: 0, eb: e, ec: e}), complex=True)
zero('k=2, ea = 0, eb = ec = e: Im = -(wb+wc) sin 2e', S.as_real_imag()[1] + (wb+wc)*sp.sin(2*e))
for k in (1, 3):                                                   # degenerate point, z1 = i e^{i eb}, z2 = i e^{i ec}
    S = sp.expand(w4 + wa*za**k + wb*(-zb)**k + wc*zc**k, complex=True)
    zero(f'degenerate point, k={k}: imaginary part',
         S.as_real_imag()[1] - (-wa*sp.sin(k*ea) + (1 if k == 1 else -1)*(wb*sp.cos(k*eb) + wc*sp.cos(k*ec))))

# ------------------------------------------------------------------------------------------------ the global part
SC = 10**30                                                       # cos and sin of multiples of 2.5 deg, scaled, error <= 1
mp.mp.dps = 50
COS = [int(mp.nint(SC*mp.cos(mp.pi*i/72))) for i in range(144)]
SIN = [int(mp.nint(SC*mp.sin(mp.pi*i/72))) for i in range(144)]
SPECIAL = [tuple(36*x for x in p) for p in itertools.permutations((1, 2, 3))] + [(36, 36, 72), (108, 108, 72)]   # units of 2.5 deg


def direction(pts):
    """the point of conv(pts) closest to 0 (floating point); any vector is admissible for the check"""
    best, v = 9.0, (1.0, 0.0)
    for (ax, ay), (bx, by) in itertools.combinations(pts, 2):
        dx, dy = bx-ax, by-ay
        n = dx*dx+dy*dy
        t = 0.0 if n < 1e-30 else min(1.0, max(0.0, -(ax*dx+ay*dy)/n))
        qx, qy = ax+t*dx, ay+t*dy
        d = math.hypot(qx, qy)
        if d < best:
            best, v = d, (qx, qy)
    return v if best > 1e-9 else (1.0, 0.0)


def excluded(c, hu):
    """c = centre in units of 2.5 deg, hu = half width in the same units; exact check"""
    for k in (1, 2, 3):
        acc, P = [SC, 0], [(SC, 0)]
        for t in (c[2], c[1], c[0]):
            acc = [acc[0]+COS[k*t % 144], acc[1]+SIN[k*t % 144]]
            P.append(tuple(acc))                                  # j p_j, scaled by SC, error <= j in each coordinate
        v = direction([(x/(j*SC), y/(j*SC)) for j, (x, y) in enumerate(P, 1)])
        V = 2**30
        vx, vy = round(v[0]*V), round(v[1]*V)
        nv = math.isqrt(vx*vx+vy*vy) + 1                          # >= |v|
        # need  v.(j p_j) > |v| (j-1) k h   with  h = hu*pi/72 < hu*3.1416/72, for j = 1..4   [j M_j = j-1]
        if all((vx*x + vy*y - (abs(vx)+abs(vy))*4)*72*10**4 > nv*(j-1)*k*hu*31416*SC for j, (x, y) in enumerate(P, 1)):
            return True
    return False


def in_cube(c, hu):
    """is the closed box contained in one of the open cubes of half width 30 deg = 12 units"""
    return any(all(abs((x-s+72) % 144 - 72) + hu < 12 for x, s in zip(c, sp_)) for sp_ in SPECIAL)


boxes = [(2+4*i, 2+4*j, 2+4*l) for i in range(36) for j in range(36) for l in range(36)]     # half width 2 units = 5 deg
hu = 2
total = 0
while boxes:
    left = [c for c in boxes if not excluded(c, hu)]
    total += len(boxes)
    todo = [c for c in left if not in_cube(c, hu)]
    print(f'half width {2.5*hu:4.2f} deg: {len(boxes):6d} boxes, {len(boxes)-len(left):6d} excluded, '
          f'{len(left)-len(todo):4d} contained in the eight cubes, {len(todo):4d} to be divided')
    if hu == 1 and todo:
        print('NOT FINISHED')
        fine = False
        break
    boxes = [tuple(x+hu//2*s for x, s in zip(c, sg)) for c in todo for sg in itertools.product((-1, 1), repeat=3)]
    hu //= 2
print(f'{total} boxes in all')

# ------------------------------------------------------------------------------------------------ control of the exclusion test
# (1) boxes with a known solution of the k-th equations for all k (squares) must never be excluded; (2) random weights: the box around the
#     directions of a constructed solution of one equation must not be excluded by this equation
rnd = random.Random(4)
wrong = 0
for s in SPECIAL:
    for _ in range(300):
        c = [x + rnd.uniform(-1.9, 1.9) for x in s]
        ci = tuple(4*math.floor(x/4)+2 for x in c)                # the box of half width 2 which contains the point
        if all(abs(x-y) <= 2 for x, y in zip(ci, s)):
            wrong += excluded(tuple(x % 144 for x in ci), 2)
print('control: boxes containing a special point that were excluded:', wrong)
fine &= wrong == 0


def one_equation_excluded(c, hu, k):
    P, acc = [(1.0, 0.0)], np.array([1.0, 0.0])
    for t in (c[2], c[1], c[0]):
        a = k*t*math.pi/72
        acc = acc + np.array([math.cos(a), math.sin(a)])
        P.append(tuple(acc/(len(P)+1)))
    v = np.array(direction(P))
    v = v/np.linalg.norm(v)
    return min(v @ np.array(p) - m*k*hu*math.pi/72 for p, m in zip(P, (0, 1/2, 2/3, 3/4))) > 0


wrong = n = 0
while n < 20000:
    k = rnd.choice([1, 2, 3])
    t = [0.0] + [rnd.uniform(0, 2*math.pi) for _ in range(2)]
    w = sorted(rnd.uniform(.05, 1) for _ in range(3))[::-1]       # w4 >= w3 >= w2
    v = sum(x*complex(math.cos(k*y), math.sin(k*y)) for x, y in zip(w, t))
    if not 1e-6 < abs(v) <= w[2]:
        continue
    n += 1
    t1 = (math.atan2(-v.imag, -v.real) + 2*math.pi*rnd.randrange(3))/k
    th = [x*72/math.pi for x in (t1, t[2], t[1])]                 # theta1, theta2, theta3 in units of 2.5 deg
    hu_ = rnd.choice([2, 1, .5, .01])
    c = [x + rnd.uniform(-1, 1)*hu_ for x in th]
    wrong += one_equation_excluded(c, hu_, k)
print(f'control: {n} boxes around constructed solutions of one equation, wrongly excluded: {wrong}')
fine &= wrong == 0
print('\nRESULT:', 'every solution is one of the six labelled squares' if fine else 'PROBLEM')
sys.exit(0 if fine else 1)
