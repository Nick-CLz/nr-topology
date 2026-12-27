#!/usr/bin/env python3
"""L3, script 2: every intermediate claim of case (e) (n = 4) on random admissible data, many of them close to the end points.

Admissible data: a = alpha' in (0,45), eta in (-45,45), and for each k = 1, 2, 3 separately weights 0 < w1 <= w2 <= w3 <= w4.
All angles are in degrees.  The computation uses 110 digits; the offsets from the end points go down to 1e-18, and an OPEN end point
must be missed by more than TOL = 1e-80, a CLOSED one may be exceeded by at most TOL.  So a wrong bracket type is detected.
For every open end point the smallest distance found is recorded (it must tend to 0: the interval cannot be shortened), and for
every closed end point it is recorded whether it is attained.
"""
import random
import sys
from collections import defaultdict
import mpmath as mp

mp.mp.dps = 110
TOL = mp.mpf(10)**(-80)
DEG = 180/mp.pi
rnd = random.Random(20261227)
N = int(sys.argv[1]) if len(sys.argv) > 1 else 15000

fails = defaultdict(int)
tests = defaultdict(int)
mind = {}


def arg(c):
    return mp.atan2(mp.im(c), mp.re(c))*DEG


def cis(t):
    r = t/DEG
    return mp.mpc(mp.cos(r), mp.sin(r))


def small():
    return mp.mpf(10)**(-mp.mpf(rnd.uniform(0, 18)))


def inside(name, x, lo, lo_closed, hi, hi_closed):
    """test  lo < x < hi  (or <= at closed ends)"""
    tests[name] += 1
    good = ((x - lo > -TOL) if lo_closed else (x - lo > TOL)) and ((hi - x > -TOL) if hi_closed else (hi - x > TOL))
    if not good:
        fails[name] += 1
        if fails[name] <= 3:
            print('FAIL', name, mp.nstr(x, 20), 'not in', mp.nstr(lo, 20), mp.nstr(hi, 20))
    for side, d in (('lo', x - lo), ('hi', hi - x)):
        key = (name, side, 'closed' if (lo_closed if side == 'lo' else hi_closed) else 'open')
        d = abs(d)
        if key not in mind or d < mind[key]:
            mind[key] = d


def claim(name, cond):
    tests[name] += 1
    if not cond:
        fails[name] += 1
        if fails[name] <= 3:
            print('FAIL', name)


def angle45():
    """a point of (0,45), often near 0, 15, 22.5, 30, 45"""
    c = rnd.random()
    if c < .35:
        return mp.mpf(rnd.uniform(0, 45)) or mp.mpf(1)
    if c < .50:
        return small()
    if c < .70:
        return 45 - small()
    if c < .85:
        x = 30 + rnd.choice([-1, 1])*small()
    elif c < .92:
        x = mp.mpf(30)
    else:
        x = mp.mpf(rnd.choice([15, 22.5, 36, 40]))
    return x


def weights():
    c = rnd.random()
    if c < .30:
        w = sorted(mp.mpf(rnd.uniform(0.01, 1)) for _ in range(4))
    elif c < .45:                                        # coinciding weights
        w = [mp.mpf(1)]
        for _ in range(3):
            w.append(w[-1]*(1 if rnd.random() < .5 else 1 + mp.mpf(rnd.random())))
    elif c < .70:                                        # nearly coinciding weights
        w = [mp.mpf(1)]
        for _ in range(3):
            w.append(w[-1]*(1 + rnd.choice([0, 1])*small()))
    else:                                                # huge ratios
        w = [mp.mpf(1)]
        for _ in range(3):
            w.append(w[-1]*(1 + rnd.choice([0, 1])/small()))
    return w


combos = defaultdict(lambda: [mp.inf, -mp.inf, 0])
nearlow = nearhigh = None

for it in range(N):
    a = angle45()
    sgn = rnd.choice([-1, 0, 1, 1])
    eta = sgn*angle45()
    ae = abs(eta)

    # ---------------------------------------------------------------- k = 2
    w1, w2, w3, w4 = weights()
    L2 = w4*cis(2*a) + w3*cis(-2*a)
    B2 = w2*cis(-2*eta) + w1*cis(2*eta)
    rho = arg(L2)/2
    tau = -arg(B2)/2
    inside('k=2: rho in [0, a)', rho, 0, True, a, False)
    if eta > 0:
        inside('k=2, eta>0: tau in [0, eta)', tau, 0, True, eta, False)
        inside('k=2, eta>0: rho+tau in [0, a+eta)', rho+tau, 0, True, a+eta, False)
    elif eta < 0:
        inside('k=2, eta<0: tau in (eta, 0]', tau, eta, False, 0, True)
        inside('k=2, eta<0: rho+tau in (-|eta|, a)', rho+tau, -ae, False, a, False)
    else:
        claim('k=2, eta=0: tau = 0', abs(tau) < TOL)
    # the equation L2 = e^{2 i phi} B2 up to a positive factor holds exactly for phi = rho + tau mod 180
    ph = rho + tau + 180*rnd.randint(-2, 2)
    r = L2/(cis(2*ph)*B2)
    claim('k=2: L2/(u^2 B2) > 0 for phi = rho+tau mod 180', abs(mp.im(r)) < TOL*abs(r)*10**10 and mp.re(r) > 0)

    # ---------------------------------------------------------------- k = 1
    w1, w2, w3, w4 = weights()
    ra, re_ = a/DEG, eta/DEG
    L1 = mp.mpc((w4+w3)*mp.sin(ra), -(w4-w3)*mp.cos(ra))
    B1 = mp.mpc((w2-w1)*mp.cos(re_), -(w2+w1)*mp.sin(re_))
    l1 = arg(L1)
    inside('k=1: arg(lhs) in (-90+a, 0]', l1, -90+a, False, 0, True)
    if eta < 0:
        b1 = arg(B1)
        inside('k=1, eta<0: arg(bracket) in (|eta|, 90]', b1, ae, False, 90, True)
        inside('k=1, eta<0: phi in (-180+a, -|eta|)', l1-b1, -180+a, False, -ae, False)
        # difference of the two representatives (mod 180 against mod 360): strictly between 0 and 180
        inside('eta<0: phi_2 - phi_1 in (0, 180)', (rho+tau)-(l1-b1), 0, False, 180, False)
    elif eta > 0:
        b1 = arg(B1)
        inside('k=1, eta>0: arg(bracket) in [-90, -eta)', b1, -90, True, -eta, False)
        inside('k=1, eta>0: phi in (-90+a+eta, 90]', l1-b1, -90+a+eta, False, 90, True)
        inside('eta>0: phi_1 - phi_2 in (-90, 90]', (l1-b1)-(rho+tau), -90, False, 90, True)
    else:
        claim('k=1, eta=0: bracket = w2 - w1', abs(B1 - (w2-w1)) < TOL)
        claim('k=1, eta=0: lhs != 0, so w2 > w1 is forced', abs(L1) > 0 and mp.re(L1) > 0)
        if w2 > w1:
            inside('k=1, eta=0: phi in (-90+a, 0]', l1, -90+a, False, 0, True)
            inside('eta=0: phi_2 - phi_1 in [0, 90)', rho-l1, 0, True, 90, False)

    # ---------------------------------------------------------------- k = 3
    w1, w2, w3, w4 = weights()
    claim('0 < sin 3a', mp.sin(3*ra) > 0)
    if eta == 0:
        s3 = w1 - w2 + w3*cis(90-a)**3 + w4*cis(-90+a)**3
        claim('k=3, eta=phi=0: Re sum w_j z_j^3 < 0', mp.re(s3) < -TOL)
        claim('k=3, eta=phi=0: Re = -(w3+w4) sin 3a - (w2-w1)',
              abs(mp.re(s3) + (w3+w4)*mp.sin(3*ra) + (w2-w1)) < TOL*w4*10**10)
    if eta > 0:
        claim('0 < sin 3eta', mp.sin(3*re_) > 0)
        L3 = mp.mpc((w4+w3)*mp.sin(3*ra), -(w4-w3)*mp.cos(3*ra))
        B3 = mp.mpc((w2+w1)*mp.sin(3*re_), (w2-w1)*mp.cos(3*re_))
        lam, lamp = -arg(L3), arg(B3)
        for nm, x, e in (('lambda', lam, 90-3*a), ("lambda'", lamp, 90-3*eta)):
            if e > 0:
                inside(f'k=3: {nm} in [0, 90-3.)   (3. < 90)', x, 0, True, e, False)
            elif e < 0:
                inside(f'k=3: {nm} in (90-3., 0]   (3. > 90)', x, e, False, 0, True)
            else:
                claim(f'k=3: {nm} = 0   (3. = 90)', abs(x) < TOL)
            claim(f'k=3: {nm} > -45', x > -45 + TOL)
        m1, m2 = max(3*a, mp.mpf(90)), max(3*eta, mp.mpf(90))
        claim('k=3: 3a + lambda <= max(3a, 90)', 3*a + lam <= m1 + TOL)
        claim("k=3: 3eta + lambda' <= max(3eta, 90)", 3*eta + lamp <= m2 + TOL)
        claim('90 + max(3a,90) + max(3eta,90) < 360', 90 + m1 + m2 < 360 - TOL)
        # phi anywhere in [0, a+eta), in particular at and near both ends
        for t in (mp.mpf(0), small(), 1 - small(), mp.mpf(rnd.random())):
            t = min(t, 1 - mp.mpf(10)**(-18))
            phi = t*(a+eta)
            tot = 90 + 3*phi + lam + lamp
            inside("final: 0 < 90+3phi+lambda+lambda' < 360", tot, 0, False, 360, False)
            claim("final: 90+3phi+lambda+lambda' < 90+max(3a,90)+max(3eta,90)", tot < 90 + m1 + m2 - TOL)
            key = ('3a>90' if 3*a > 90 else '3a=90' if 3*a == 90 else '3a<90') + ', ' + \
                  ('3eta>90' if 3*eta > 90 else '3eta=90' if 3*eta == 90 else '3eta<90')
            co = combos[key]
            co[0] = min(co[0], tot)
            co[1] = max(co[1], tot)
            co[2] += 1
            # the k = 3 equation up to positive factors would be: 90 + tot = 90 (mod 360)
            r = cis(90 + 3*phi)*B3/L3
            d = (arg(r) - tot)/360
            claim("k=3: arg( i u^3 bracket / lhs ) = 90+3phi+lambda+lambda' (mod 360)", abs(d - mp.nint(d)) < TOL*10**5)

print(f'{N} samples of (a, eta) and of the weights; precision {mp.mp.dps} digits\n')
print(f'{"claim":78s} {"tests":>7s} {"fails":>6s}')
for name in tests:
    print(f'{name:78s} {tests[name]:7d} {fails[name]:6d}')
print('\nsmallest distance to the end points (open ends must be positive; "closed" 0 means attained)')
for (name, side, typ), d in mind.items():
    print(f'{name:58s} {side} {typ:6s} {mp.nstr(d, 3)}')
print('\nrange of 90+3phi+lambda+lambda\' in the sub-cases')
for key in sorted(combos):
    lo, hi, cnt = combos[key]
    print(f'{key:18s} n={cnt:6d}  min {mp.nstr(lo, 12):>16s}  max {mp.nstr(hi, 16):>20s}')
tf = sum(fails.values())
print(f'\nRESULT: {sum(tests.values())} tests, {tf} failures')
sys.exit(1 if tf else 0)
