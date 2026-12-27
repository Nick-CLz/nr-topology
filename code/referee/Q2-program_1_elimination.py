#!/usr/bin/env python3
"""Checker Q2-program, part (a), first method: exact elimination of T = tau^2.

Claim to be verified: W(tau,theta) > 0 for all tau > 0 and all theta, where with m = n-1, c_k = 1-k/n, d_k = m-k,
delta_k^2 = d_k^2 (2 - d_k^2/v_k^2) (0 if d_k = 0), T = tau^2, y_- = max(-y,0)

    W   = F_n + T/2 P_1 + sum_{i>=2} T^i/(2i)! P_i ,
    P_1 = m^2 + 2 sum c_k v_k^2 cos k theta,    P_i = m^{2i} - 2 sum c_k v_k^2 delta_k^{2i-2} (cos k theta)_-   (i >= 2).

Method (no floating point enters the decisions, no rounding at all, everything in Q):
 * The zeros of cos k theta (1 <= k <= m) cut [0,pi] into cells.  In the closed cell every (cos k theta)_- is 0 or -T_k(x),
   x = cos theta, so that all P_i are polynomials in x there.
 * If P_I > 0 on the cell and all delta_k <= m, then P_i > 0 for i >= I, and W >= Q := sum_{i<=I} T^i P_i/(2i)!  (P_0 = F_n).
 * Let eps > 0 be rational and Q_eps = Q - eps T.  R(x) = Res_T(Q_eps, dQ_eps/dT) is computed exactly (evaluation at integers
   by the Euclidean algorithm, Newton interpolation).  Its zeros in the cell are isolated with Descartes' rule of signs.
   Between two of them all roots T of Q_eps(.,x) are simple, and none goes to infinity since P_I > 0.  A real root can pass
   through T = 0 only where F_n(x) = 0; there dQ_eps/dT(0) = P_1/2 - eps > 0 (checked), and because of F_n >= 0 the root that
   passes is <= 0 on both sides.  So the number of positive roots is constant between two zeros of R, and it is found at one
   rational sample point by Sturm's theorem.  If it is 0 at all sample points, then Q_eps > 0 for T > 0 outside finitely many x,
   and by continuity Q_eps >= 0 everywhere.  Hence W >= eps*tau^2 > 0 on the whole cell, exceptional points included.
 * An explicit rational point (or, for n <= 7, the limit tau -> 0 at a zero of F_n) gives an upper bound for inf W/tau^2.

usage: python3 Q2-program_1_elimination.py [n ...]      (default 3 4 ... 10)
       python3 Q2-program_1_elimination.py controls     (cases in which the certificate must fail)
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
import sys, time, math
from fractions import Fraction as Fr
from math import factorial, gcd

# ---------------------------------------------------------------- polynomials over Q, lowest degree first
def trim(p):
    p = list(p)
    while p and p[-1] == 0:
        p.pop()
    return p
def add(p, q):
    r = [Fr(0)]*max(len(p), len(q))
    for i, a in enumerate(p): r[i] += a
    for i, a in enumerate(q): r[i] += a
    return trim(r)
def scal(c, p): return trim([c*a for a in p])
def mul(p, q):
    if not p or not q: return []
    r = [Fr(0)]*(len(p)+len(q)-1)
    for i, a in enumerate(p):
        if a:
            for j, b in enumerate(q): r[i+j] += a*b
    return trim(r)
def ev(p, x):
    r = Fr(0)
    for a in reversed(p): r = r*x+a
    return r
def der(p): return trim([i*a for i, a in enumerate(p)][1:])
def rem(p, q):
    p = trim(p); q = trim(q)
    while len(p) >= len(q):
        f = p[-1]/q[-1]; s = len(p)-len(q)
        for i, b in enumerate(q): p[i+s] -= f*b
        p.pop()
        p = trim(p)
    return p
def integral(p):
    """positive multiple of p with integer coefficients"""
    L = 1
    for a in p: L = L*a.denominator//gcd(L, a.denominator)
    z = [int(a*L) for a in p]
    g = 0
    for a in z: g = gcd(g, a)
    return [a//g for a in z] if g > 1 else z

def cheb(N):
    T = [[Fr(1)], [Fr(0), Fr(1)]]
    for k in range(2, N+1): T.append(add(mul([Fr(0), Fr(2)], T[-1]), scal(Fr(-1), T[-2])))
    return T

# ---------------------------------------------------------------- resultant over Q by Euclid
def resultant(f, g):
    f = trim(f); g = trim(g)
    if not f or not g: return Fr(0)
    res = Fr(1)
    while len(g) > 1:
        r = rem(f, g)
        if not r: return Fr(0)
        df, dg, dr = len(f)-1, len(g)-1, len(r)-1
        if (df*dg) % 2: res = -res
        res *= g[-1]**(df-dr)
        f, g = g, r
    return res*g[0]**(len(f)-1)

def interpolate(xs, ys):
    c = list(ys); N = len(xs)
    for j in range(1, N):
        for i in range(N-1, j-1, -1): c[i] = (c[i]-c[i-1])/(xs[i]-xs[i-j])
    p = []
    for i in range(N-1, -1, -1): p = add(mul(p, [-Fr(xs[i]), Fr(1)]), [c[i]])
    return trim(p)

# ---------------------------------------------------------------- Descartes: roots of a squarefree polynomial in an interval
def shift1(p):
    p = list(p); d = len(p)-1
    for i in range(d):
        for j in range(d-1, i-1, -1): p[j] += p[j+1]
    return p
def var(p):
    v = 0; s = 0
    for a in p:
        if a:
            t = 1 if a > 0 else -1
            if s and t != s: v += 1
            s = t
    return v
def to_unit(p, a, b):
    """integer polynomial r(t) ~ p(a+(b-a)t), positive factor"""
    q = []; lin = [Fr(a), Fr(b)-Fr(a)]
    for c in reversed(p): q = add(mul(q, lin), [Fr(c)])
    q = q+[Fr(0)]*(len(p)-len(q))
    return integral(q)
def descartes(r): return var(shift1(list(reversed(r))))       # variations of (1+y)^d r(1/(1+y))
def isolate(p, a, b, maxdepth=200):
    """isolating data for the zeros of the squarefree p in the open interval (a,b): list of (lo,hi), lo == hi for an exact zero"""
    a = Fr(a); b = Fr(b); out = []; steps = 0
    st = [(to_unit(p, a, b), a, b, 0)]
    while st:
        r, lo, hi, dep = st.pop(); steps += 1
        while r and r[-1] == 0: r.pop()
        v = descartes(r)
        if v == 0: continue
        if v == 1: out.append((lo, hi)); continue
        assert dep < maxdepth
        d = len(r)-1; mid = (lo+hi)/2
        left = [c << (d-i) for i, c in enumerate(r)]          # 2^d r(t/2)
        right = shift1(left)                                  # 2^d r((t+1)/2)
        if right[0] == 0:
            out.append((mid, mid)); right = right[1:]
        st.append((left, lo, mid, dep+1)); st.append((right, mid, hi, dep+1))
    return sorted(out), steps
def refine(p, iv):
    lo, hi = iv
    if lo == hi: return iv
    mid = (lo+hi)/2; pm = ev(p, mid)
    if pm == 0: return (mid, mid)
    # number of zeros in (lo,mid) is 0 or 1
    return (lo, mid) if descartes(to_unit(p, lo, mid)) % 2 == 1 else (mid, hi)
def samples(p, a, b):
    """one point in every component of [a,b] minus the zeros of p (p squarefree); also returns the number of zeros in (a,b)"""
    ivs, steps = isolate(p, a, b)
    ivs = list(ivs)
    if ev(p, a) == 0: ivs = [(Fr(a), Fr(a))]+ivs
    if ev(p, b) == 0: ivs = ivs+[(Fr(b), Fr(b))]
    while True:                                                # make the gaps positive
        ok = True
        for i in range(len(ivs)-1):
            if ivs[i][1] >= ivs[i+1][0]:
                ok = False; ivs[i] = refine(p, ivs[i]); ivs[i+1] = refine(p, ivs[i+1])
        for i in range(len(ivs)):
            if ivs[i][0] == a and ivs[i][1] != a or ivs[i][1] == b and ivs[i][0] != b:
                ok = False; ivs[i] = refine(p, ivs[i])
        if ok: break
    pts = []; left = Fr(a)
    for lo, hi in ivs:
        if lo > left: pts.append((left+lo)/2)
        left = hi
    if left < b: pts.append((left+Fr(b))/2)
    return pts, len(ivs), steps
def squarefree_mod(p, primes=(2305843009213693951, 2147483647, 1000000007)):
    """True proves that p is squarefree over Q (gcd(p,p') = 1 modulo a prime that does not divide the leading coefficient)"""
    z = integral(p)
    for q in primes:
        if z[-1] % q == 0 or (len(z)-1) % q == 0: continue
        f = [a % q for a in z]; g = [i*a % q for i, a in enumerate(f)][1:]
        while g and g[-1] == 0: g.pop()
        while g:
            inv = pow(g[-1], -1, q)
            while len(f) >= len(g):
                c = f[-1]*inv % q; s = len(f)-len(g)
                for i, b in enumerate(g): f[i+s] = (f[i+s]-c*b) % q
                while f and f[-1] == 0: f.pop()
            f, g = g, f
        if len(f) == 1: return True
    return False
def positive_on(p, a, b):
    """p > 0 on [a,b], proved with Descartes' rule and bisection"""
    if ev(p, a) <= 0 or ev(p, b) <= 0: return False
    st = [(Fr(a), Fr(b), 0)]
    while st:
        lo, hi, dep = st.pop()
        if descartes(to_unit(p, lo, hi)) == 0: continue
        mid = (lo+hi)/2
        if ev(p, mid) <= 0 or dep > 60: return False
        st += [(lo, mid, dep+1), (mid, hi, dep+1)]
    return True

# ---------------------------------------------------------------- Sturm: number of distinct zeros in (0,infinity)
def positive_roots(q):
    q = trim(q)
    while q and q[0] == 0: q = q[1:]
    if len(q) <= 1: return 0
    S = [q, der(q)]
    while True:
        r = rem(S[-2], S[-1])
        if not r: break
        S.append(scal(Fr(-1), r))
    return var([s[0] for s in S])-var([s[-1] for s in S])

# ---------------------------------------------------------------- the problem
def data(n, special=True):
    m = n-1
    v2 = {k: Fr((m-k)**2) for k in range(1, m+1)}
    if n == 10 and special: v2.update({2: Fr(62), 4: Fr(33), 6: Fr(23)})
    c = {k: Fr(n-k, n) for k in range(1, m+1)}
    d2 = {k: Fr((m-k)**2) for k in range(1, m+1)}
    assert all(v2[k] >= d2[k] for k in v2)
    de2 = {k: (d2[k]*(2-d2[k]/v2[k]) if d2[k] else Fr(0)) for k in v2}
    assert all(0 <= de2[k] <= m*m for k in v2)                 # delta_k <= m
    return m, c, v2, de2

def cells(m, T):
    """cells in phi = theta/pi with rational enclosures of the end points x = cos(pi phi)"""
    H = Fr(1, 2**40); enc = {}
    for k in range(1, m+1):
        last = None
        for j in range(1, k+1):
            phi = Fr(2*j-1, 2*k)
            q = Fr(round(math.cos(math.pi*phi)*2**44), 2**44)
            lo, hi = q-H, q+H
            assert ev(T[k], lo)*ev(T[k], hi) < 0               # a zero of T_k inside
            assert last is None or hi < last                   # the k intervals are disjoint: j-th zero from the right
            last = lo
            if phi in enc: enc[phi] = (max(lo, enc[phi][0]), min(hi, enc[phi][1]))
            else: enc[phi] = (lo, hi)
    ph = sorted(enc)
    enc[Fr(0)] = (Fr(1), Fr(1)); enc[Fr(1)] = (Fr(-1), Fr(-1))
    ph = [Fr(0)]+ph+[Fr(1)]
    out = []
    for p, q in zip(ph, ph[1:]):
        mid = (p+q)/2
        neg = []
        for k in range(1, m+1):
            f = (k*mid) % 2                                    # cos(pi f) < 0  iff  1/2 < f < 3/2
            assert f not in (Fr(1, 2), Fr(3, 2))
            if Fr(1, 2) < f < Fr(3, 2): neg.append(k)
        xm = Fr(round(math.cos(math.pi*mid)*2**44), 2**44)     # cross-check of the signs at an interior rational point
        assert enc[q][1] < xm < enc[p][0]
        assert all((ev(T[k], xm) < 0) == (k in neg) for k in range(1, m+1))
        out.append((p, q, enc[q][0], enc[p][1], neg))          # x runs over [cos(pi q), cos(pi p)], contained in [a,b]
    return out

def coeff_polys(n, neg, T, I, dat):
    m, c, v2, de2 = dat
    F = [Fr(1)]; P1 = [Fr(m*m)]
    for k in range(1, m+1):
        F = add(F, scal(2*c[k], T[k])); P1 = add(P1, scal(2*c[k]*v2[k], T[k]))
    P = [F, P1]
    for i in range(2, I+1):
        p = [Fr(m)**(2*i)]
        for k in neg: p = add(p, scal(2*c[k]*v2[k]*de2[k]**(i-1), T[k]))
        P.append(p)
    return P

def certify_cell(n, cell, T, dat, eps, I):
    m = dat[0]; p, q, a, b, neg = cell
    P = coeff_polys(n, neg, T, I, dat)
    if not positive_on(P[I], a, b): return None
    Q = [scal(Fr(1, factorial(2*i)), P[i]) for i in range(I+1)]
    Q[1] = add(Q[1], [-eps])
    deg = max(len(z)-1 for z in Q)*(2*I-1)
    xs = list(range(-(deg//2+1), deg//2+2)); ys = []; used = []
    for x in xs:
        f = [ev(z, Fr(x)) for z in Q]
        if f[-1] == 0: continue                                # the formula for the resultant needs the full degree
        used.append(Fr(x)); ys.append(resultant(f, der(f)))
    extra = xs[-1]+1
    while len(used) < deg+1:
        f = [ev(z, Fr(extra)) for z in Q]
        if f[-1] != 0: used.append(Fr(extra)); ys.append(resultant(f, der(f)))
        extra += 1
    R = interpolate(used, ys)
    assert R and squarefree_mod(R)
    # independent test of R at a rational point which was not used
    x0 = Fr(3, 7); f = [ev(z, x0) for z in Q]
    assert ev(R, x0) == resultant(f, der(f))
    pts, nroots, steps = samples(R, a, b)
    for x in pts:
        if positive_roots([ev(z, x) for z in Q]) != 0: return None
    return dict(I=I, deg=len(R)-1, roots=nroots, samples=len(pts), steps=steps)

def zeros_of_F(n, T):
    """rational enclosures of the zeros x = cos(2 pi j/n), 1 <= j <= n/2, of F_n (zeros of 1-T_n other than x = 1)"""
    out = []
    for j in range(1, n//2+1):
        if 2*j == n: out.append((Fr(-1), Fr(-1))); continue
        q = Fr(round(math.cos(2*math.pi*j/n)*2**50), 2**50); H = Fr(1, 2**45)
        out.append((q-H, q+H))
    # G = (1-T_n)/(1-x) (and divided by 1+x for even n) is a square; its square root changes the sign at each zero
    return out

def check_F(n, F, T):
    """n(1-x)F_n = 1-T_n, hence F_n >= 0 on [-1,1]; the enclosures contain exactly the zeros of F_n"""
    lhs = scal(Fr(n), mul([Fr(1), Fr(-1)], F)); rhs = add([Fr(1)], scal(Fr(-1), T[n]))
    assert lhs == rhs
    Z = zeros_of_F(n, T)
    # square root of F_n up to a factor: with U_{r} Chebyshev polynomials of the second kind.  n odd = 2r+1:
    # sin(n t/2)/sin(t/2) = U_r(x)+U_{r-1}(x);  n even = 2r: (sin(n t/2)/sin(t/2))^2 = 2(1+x) U_{r-1}(x)^2.
    U = [[Fr(1)], [Fr(0), Fr(2)]]
    for k in range(2, n+1): U.append(add(mul([Fr(0), Fr(2)], U[-1]), scal(Fr(-1), U[-2])))
    r = n//2
    if n % 2:
        g = add(U[r], U[r-1]); assert scal(Fr(n), F) == mul(g, g)
    else:
        g = U[r-1]; assert scal(Fr(n), F) == scal(Fr(2), mul([Fr(1), Fr(1)], mul(g, g)))
        assert Z[-1] == (Fr(-1), Fr(-1))
    inner = [z for z in Z if z[0] != z[1]]
    assert len(inner) == len(g)-1                              # as many disjoint sign changes as the degree: all zeros
    for lo, hi in inner: assert ev(g, lo)*ev(g, hi) < 0
    for u, w in zip(inner, inner[1:]): assert w[1] < u[0]
    return Z

def upper_value(n, T, dat, tau2, x, I=40):
    """rational upper bound for W/tau^2 at a rational point (tau2, x)"""
    m, c, v2, de2 = dat
    tk = {k: ev(T[k], x) for k in range(1, m+1)}
    s = 1+2*sum(c[k]*tk[k] for k in tk)
    s += tau2/2*(m*m+2*sum(c[k]*v2[k]*tk[k] for k in tk))
    for i in range(2, I+1):
        s += tau2**i/factorial(2*i)*(Fr(m)**(2*i)-2*sum(c[k]*v2[k]*de2[k]**(i-1)*max(-tk[k], Fr(0)) for k in tk))
    t = (m*m*tau2)**(I+1)/Fr(factorial(2*I+2)); ratio = m*m*tau2/((2*I+3)*(2*I+4))
    assert ratio < 1
    return (s+t/(1-ratio))/tau2

# lower bounds eps to be certified, and points for the upper bounds (tau^2, x), found numerically
EPS = {3: "1.6666", 4: "1.9999", 5: "3.0403", 6: "3.4999", 7: "4.4713", 8: "4.647", 9: "0.5119", 10: "1.1098"}
PNT = {8: ("0.08024736", "-1"), 9: ("0.21662566", "-1"), 10: ("0.29923535", "-1")}

def run(n, special=True, eps=None, verbose=True, orders=(4, 5, 6, 8, 10, 12)):
    t0 = time.time()
    dat = data(n, special); m = dat[0]; T = cheb(n)
    eps = Fr(EPS[n]) if eps is None else Fr(eps)
    cl = cells(m, T)
    assert cl[0][0] == 0 and cl[-1][1] == 1 and all(u[1] == w[0] for u, w in zip(cl, cl[1:]))
    F, P1 = coeff_polys(n, [], T, 1, dat)
    Z = check_F(n, F, T)
    half = add(scal(Fr(1, 2), P1), [-eps])
    for lo, hi in Z:                                           # P_1/2 - eps > 0 at the zeros of F_n
        assert (ev(half, lo) > 0) if lo == hi else positive_on(half, lo, hi), "P_1/2-eps at a zero of F_n"
    res = []; bad = None
    for cell in cl:
        for I in orders:
            r = certify_cell(n, cell, T, dat, eps, I)
            if r: break
        if not r: bad = cell; break
        res.append(r)
    if bad is not None:
        if verbose: print("n=%d: NOT certified with eps=%s on the cell theta/pi in [%s,%s]" % (n, eps, bad[0], bad[1]))
        return False
    if n in PNT and special:
        up = upper_value(n, T, dat, Fr(PNT[n][0]), Fr(PNT[n][1]))
        wh = "at tau^2=%s, x=%s" % PNT[n]
    else:
        lo, hi = min(Z, key=lambda z: ev(P1, z[0])); L = sum(abs(a)*i for i, a in enumerate(P1))
        up = max(ev(P1, lo), ev(P1, hi))/2+L*(hi-lo)/2; wh = "limit tau->0 at theta=%.6f*pi" % (math.acos(float(lo))/math.pi)
    if verbose:
        print("n=%2d: W >= %.6f*tau^2 certified on %d cells; truncation I=%s; degree of R up to %d; zeros of R in the cells: %d; samples: %d; "
              "inf W/tau^2 <= %.7f (%s); %.1fs" % (n, float(eps), len(res), sorted(set(r["I"] for r in res)), max(r["deg"] for r in res),
              sum(r["roots"] for r in res), sum(r["samples"] for r in res), float(up), wh, time.time()-t0))
    assert eps < up
    return True

def controls():
    """the certificate must fail where the inequality is false: v_k = m-k for n = 10, and eps a little above the infimum"""
    ok = True
    for n, special, eps in ((10, False, "0.000001"), (8, True, "4.64762"), (9, True, "0.511962"), (10, True, "1.109856")):
        r = run(n, special, eps, verbose=False, orders=(4, 10))
        print("control n=%d, v_k %s, eps=%s: %s" % (n, "of the paper" if special else "= m-k", eps, "certified (WRONG)" if r else "not certified, as it must be"))
        ok &= not r
    for n in range(3, 8):
        try: r = run(n, True, Fr(EPS[n])+Fr(1, 1000), verbose=False, orders=(4, 8))
        except AssertionError: r = False
        print("control n=%d, eps=%.4f: %s" % (n, float(Fr(EPS[n])+Fr(1, 1000)), "certified (WRONG)" if r else "not certified, as it must be"))
        ok &= not r
    print("CONTROLS OK" if ok else "CONTROLS FAILED")

if __name__ == "__main__":
    if sys.argv[1:] == ["controls"]:
        controls(); sys.exit()
    ns = [int(a) for a in sys.argv[1:]] or list(range(3, 11))
    allok = True
    for n in ns:
        allok &= run(n); sys.stdout.flush()
    print("ALL CERTIFIED" if allok else "FAILURE")
