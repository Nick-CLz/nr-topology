# Referee A8-rigour (b): does the argument prove too much?  Each block takes a FALSE statement of the same shape, exhibits its falsity
# and locates the step of notes/PROOF-all-n.md that refuses it.
#   B1  number of points n against power m (integers), weights c_k = 1-k/n, k <= min(m,n-1):
#       Q_j^{(n,m)} = sum_{|k|<=m-j} (n-|k|)_+ C(m-|k|,j) C(m+|k|,j) e^{ik th};  exact value Q_{m-1}(pi) = m(m+1-n).
#   B2  n points, power m = n-2: explicit non-polygon solution (regular (n-1)-gon plus the centre), exact check of the modes.
#   B3  other weights w_1 > 1-1/n: the cosine theorem is false (test function phi = Newton basis function j = m-1), exact.
#   B4  the homogeneous system f_k(r) = r^{2p-k}, n = 3, 2/3 < p < 1 (positive family!): explicit non-polygon solutions;
#       both ways of running the note's argument on it fail, one at "L >= 0", the other at the zero mode.
#   B5  directed kernel 1+2 sum c_k f_k(s)/f_k(r) cos k th (recorded as failing for n >= 19): e^{-L} is not completely monotone.
#   B6  unequal positive masses at the points: false for n = 2, 3; the count "n - F_n(0) = 0" breaks.
# Usage: python3 A8-rigour_b_mutations.py [B1 ... B6]
import sys, time
from fractions import Fraction as F
from math import comb
import numpy as np
import mpmath as mp


def Qpoly(n, m, j):
    """list of Fourier coefficients q_0..q_{m-j} (integers)"""
    return [max(n - k, 0) * comb(m - k, j) * comb(m + k, j) for k in range(m - j + 1)]


def min_trig(q, L=4096):
    """min over a grid of q_0 + 2 sum q_k cos(k th), relative to the value at 0 (float)"""
    q = np.array([float(F(x, q[0])) if q[0] else float(x) for x in q])
    th = np.linspace(0, np.pi, L + 1)
    v = q[0] * np.ones(L + 1)
    for k in range(1, len(q)):
        v += 2 * q[k] * np.cos(k * th)
    i = int(np.argmin(v))
    return v[i], th[i]


def B1():
    ok = True
    for m in range(1, 41):
        for n in range(2, m + 5):
            q = Qpoly(n, m, m - 1)
            val = q[0] + 2 * sum((-1) ** k * q[k] for k in range(1, len(q)))
            ok &= (val == m * (m + 1 - n)) or n < 2
    print("B1 EXACT: Q_{m-1}(pi) = m(m+1-n) for 1<=m<=40, 2<=n<=m+4:", ok)
    worst = {}
    for m in range(1, 31):
        for n in (m - 1, m, m + 1, m + 2, m + 3):
            if n < 2:
                continue
            mn = min((min_trig(Qpoly(n, m, j))[0], j) for j in range(0, m + 1))
            key = n - m
            if key not in worst or mn[0] < worst[key][0]:
                worst[key] = (mn[0], m, mn[1])
    for key in sorted(worst):
        v, m, j = worst[key]
        print(f"   NUMERICAL: n = m{key:+d}: smallest value of Q_j/q_0 over m<=30, all j, 4097 angles: {v:.3e} (m={m}, j={j})")


def f_coeff(m, H, r, k):
    """[w^k] (H+1+r^2 + r(w+1/w))^m, exact for rational r"""
    c = H + 1 + r * r
    return sum(F(comb(m, b) * comb(m - b, b + k)) * r ** (2 * b + k) * c ** (m - 2 * b - k) for b in range((m - k) // 2 + 1))


def B2():
    for n in range(3, 9):
        m = n - 2                                   # one power less than critical
        r = F(3, 2)
        # regular (n-1)-gon of radius r plus the origin: mode k (1<=k<=m) = f_k(r) * sum_j e^{ik 2pi j/(n-1)} = 0 since 1<=k<=n-2
        modes_vanish = all(k % (n - 1) != 0 for k in range(1, m + 1))
        # the only nonnegative candidate kernel of degree m is F_{n-1}; with the n-point weights the diagonal kernel is
        th = 2 * np.pi * np.arange(1, 4 * n) / (4 * n)
        diag = 1 + 2 * sum((1 - k / n) * np.cos(k * th) for k in range(1, m + 1))
        print(f"B2 n={n}, power m=n-2={m}: (n-1)-gon plus centre solves all modes: {modes_vanish}; "
              f"min of diagonal kernel sum_(|k|<=m)(1-|k|/n)e^(ik th) = {diag.min():.4f} (<0: the Fejer step fails)")


def B3():
    # phi(nu) = prod_{i<m-1} ((m-i)^2 - nu) at nu = k^2: values at k=0,1 only
    for n in (3, 5, 10, 50):
        m = n - 1
        ratio = F(m + 1, 2 * m)
        p0 = p1 = 1
        for i in range(m - 1):
            p0 *= (m - i) ** 2
            p1 *= (m - i) ** 2 - 1
        assert F(p1, p0) == ratio
        for w1 in (F(n - 1, n), F(n - 1, n) + F(1, 1000)):
            print(f"B3 EXACT n={n}: weight w_1 = {w1}: value at pi of 1 + 2 w_1 phi(1)/phi(0) cos(th) = {1 - 2 * w1 * ratio}")


def B4():
    mp.mp.dps = 40
    for p in (mp.mpf(7) / 10, mp.mpf(4) / 5, mp.mpf(9) / 10):
        q = 2 * p - 1
        G = lambda b: 2 * mp.cos(2 * b) ** q * mp.sin(b) ** (1 - q) - 1
        # root in (0, pi/6) (pi/6 is the polygon)
        lo, hi = mp.mpf(10) ** -12, mp.pi / 6 - mp.mpf(1) / 1000
        b = mp.findroot(G, (lo, hi), solver='anderson', tol=1e-60)
        be = [b, b, mp.pi / 2 - 2 * b]
        al = [x + mp.pi / 2 for x in be]            # alpha_j opposite angles, sum 2 pi
        r = [1 / mp.sin(x) for x in be]
        # directions: theta_2-theta_1 = alpha_3, theta_3-theta_2 = alpha_1, theta_1-theta_3 = alpha_2
        th = [mp.mpf(0), al[2], al[2] + al[0]]
        E = [sum(r[j] ** (2 * p - k) * mp.expj(k * th[j]) for j in range(3)) for k in (1, 2)]
        print(f"B4 n=3, f_k=r^(2p-k), p={mp.nstr(p,3)}: radii {[mp.nstr(x,6) for x in r]}, |E_1|,|E_2| = {mp.nstr(abs(E[0]),3)}, {mp.nstr(abs(E[1]),3)}"
              f"  -> NOT a triangle")
        # argument, version 1: weight w = r^p: L_k = (p-k)D, L(m^2) = (p-2)D < 0.  version 2: w = f_m: L_k=(m-k)D, zero mode cosh((2p-m)D)
        D = mp.log(r[0] / r[2])
        th13 = th[2] - th[0]
        def V(Lw, Ls, t):
            return mp.cosh(Lw) + 2 * sum((1 - mp.mpf(k) / 3) * mp.cosh(Ls[k]) * mp.cos(k * t) for k in (1, 2))
        V1 = min(V(p * D, {k: (p - k) * D for k in (1, 2)}, mp.pi * i / 180) for i in range(181))
        V2 = min(V((2 * p - 2) * D, {k: (2 - k) * D for k in (1, 2)}, mp.pi * i / 180) for i in range(181))
        print(f"     w=r^p: L(m^2)/D = p-2 = {mp.nstr(p-2,3)} < 0 (step 'L>=0' fails), min V = {mp.nstr(V1,4)};"
              f"  w=f_m: L CM and >=0, but zero mode |2p-2| = {mp.nstr(abs(2*p-2),3)} < 2 = L_0/D (zero-mode step fails), min V = {mp.nstr(V2,4)}")


def logh(m, y):
    lb = [mp.log(comb(m, b)) for b in range(m + 1)]
    out = []
    for k in range(m + 1):
        out.append(mp.log(mp.fsum(mp.exp(lb[b] + lb[b + k] + (2 * b + k - m) * y) for b in range(m - k + 1))))
    return out


def B5():
    # directed kernel K(s,r) = 1 + 2 sum c_k f_k(s)/f_k(r) cos k th, s < r.  Limit at infinity (f_k(r) ~ r^{2m-k}), s = r e^{-D}, D -> 0,
    # at the Fejer zero th_l = 2 pi l/n:  K = D [ 2m - 1/sin^2(pi l/n) ] + O(D^2)   (hand computation: sum_{|k|<n} c_k |k| e^{ik th_l} = -1/sin^2).
    # So it is negative for some l as soon as 2(n-1) sin^2(pi/n) < 1.
    first = [n for n in range(3, 400) if 2 * (n - 1) * np.sin(np.pi / n) ** 2 < 1]
    print("B5 2(n-1) sin^2(pi/n) at n=18, 19:", [round(2 * (n - 1) * np.sin(np.pi / n) ** 2, 5) for n in (18, 19)],
          " first n with value < 1:", first[0], " and all n from there to 399:", first == list(range(first[0], 400)))
    mp.mp.dps = 60
    for n in (17, 18, 19, 20, 40):
        m = n - 1
        out = []
        for y in ('0', '1', '3', '6', '20'):
            y2 = mp.mpf(y); D = mp.mpf(10) ** -4 / m
            a, b = logh(m, y2 + D), logh(m, y2)
            best = min(1 + 2 * mp.fsum((1 - mp.mpf(k) / n) * mp.exp(-(m * D + a[k] - b[k])) * mp.cos(2 * mp.pi * l * k / n) for k in range(1, m + 1))
                       for l in range(1, n // 2 + 1))
            out.append(mp.nstr(best / D, 5))
        print(f"   n={n}: min over Fejer zeros of K/D (outer radius e^y+, D=1e-4/m) at y=0,1,3,6,20: {out};  limit 2m-1/sin^2(pi/n) = {2*m-1/np.sin(np.pi/n)**2:.4f}")
    # signs of the Newton coefficients of e^{-L} and of cosh L - 1 at the minimiser for n = 19
    mp.mp.dps = 120
    m = 18
    y1, y2 = mp.mpf('0.75'), mp.mpf('0.5')
    a, b = logh(m, y1), logh(m, y2)
    L = [x - y for x, y in zip(a, b)]
    nodes = [mp.mpf((m - i) ** 2) for i in range(m + 1)]
    for name, fun in (("e^{-L}", lambda z: mp.exp(-z)), ("e^{L}", mp.exp), ("cosh L - 1", lambda z: mp.cosh(z) - 1)):
        d = [fun(L[m - i]) for i in range(m + 1)]
        sg = "+" if d[0] > 0 else "0"
        for j in range(1, m + 1):
            d = [(d[i + 1] - d[i]) / (nodes[i + j] - nodes[i]) for i in range(len(d) - 1)]
            sg += "+" if (-1) ** j * d[0] > 0 else "-"
        print(f"   n=19, y=(0.75,0.5): signs of a_0..a_m for {name:11s}: {sg}")


def B6():
    # masses w_j > 0: sum_j w_j |z-x_j|^2 with n=2, m=1: only w1 x1 + w2 x2 = 0 is needed.
    print("B6 n=2, m=1: masses (1,2), points (2,-1): mode 1 = 1*2+2*(-1) =", 1 * 2 + 2 * (-1), " -> constant on the circle, not a 2-gon.")
    # n=3, m=2, H=0, collinear symmetric: masses (a,1,1): points (x, y e^{it}, y e^{-it}); modes f_1=2r(1+r^2), f_2=r^2
    # a f1(x)+2 f1(y) cos t = 0, a x^2 + 2 y^2 cos 2t = 0
    from scipy.optimize import fsolve
    f1 = lambda r: 2 * r * (1 + r * r)
    for a in (1.0, 1.2, 1.5):
        g = lambda v: (a * f1(v[0]) + 2 * f1(1.0) * np.cos(v[1]), a * v[0] ** 2 + 2 * np.cos(2 * v[1]))
        s, info, ier, _ = fsolve(g, (1.0, 2.0), full_output=True)
        print(f"B6 n=3, m=2, masses ({a},1,1): solution x={s[0]:.6f}, y=1, angle={s[1]:.6f} rad (2pi/3={2*np.pi/3:.6f}), residual {max(map(abs, g(s))):.1e};"
              f" right side of the pair identity sum_i w_i r_i^(2m)(sum w - n w_i) = {a*s[0]**4*(a+2-3*a)+2*(a+2-3):+.4f}")


if __name__ == "__main__":
    for w in (sys.argv[1:] or ["B1", "B2", "B3", "B4", "B5", "B6"]):
        t0 = time.time()
        globals()[w]()
        print(f"   [{w}: {time.time()-t0:.1f}s]")
