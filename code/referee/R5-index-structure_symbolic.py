"""R5-index-structure_symbolic.py  --  referee check for Section 9 (sec:degree): EXACT / symbolic checks (sympy, Fractions).

 (1) Exact polynomial identities behind the set-up (for n = 2..7, one summand a = a_j, abar treated as an independent symbol):
       F_k(lam a; lam^2 kappa, lam^2 delta) = lam^(2m-k) F_k(a; kappa, delta)
       G_k(a; eps, eta) = eta^(m-k) F_k(a; eps/eta, 1/eta),   F_k(a; eps*delta, delta) = delta^(m-k) G_k(a; eps, 1/delta)
       F_k(a;0,0) = C(m,k) a^k (a abar)^(m-k),  F_k(a;0,delta) = C(m,k) a^k (delta + a abar)^(m-k),  G_k(a;eps,0) = C(m,k) a^k
       equivariance: F_k(u a, abar/u) = u^k F_k(a, abar)   (u = e^{i theta}, 1/u = conj(u)).
 (2) Real determinants of the Fourier blocks of the differential at a polygon (notation of Lemma lem:nondeg):
       (u,v) -> (a v + b conj(u), a' u + b' conj(v))   has real determinant (a a' - b b')^2   (pair k, n-k, k != n-k)
       u -> a u + b conj(u)                             has real determinant a^2 - b^2          (k = n/2)
     and the general formula det_R(z -> A z + B conj z) = det [[A, B], [conj B, conj A]] on a random 3 x 3 example.
 (3) The margins q_k = a_k a_{n-k} - b_k b_{n-k} = k(n-k) g_k g_{n-k} + k t g_k g_{n-k}' + (n-k) t g_{n-k} g_k'
     are polynomials in (kappa, delta, t) [and in (eps, eta, t) for the rescaled profiles] with NONNEGATIVE integer
     coefficients, and contain the monomial of the b = 0 terms; hence q_k > 0 on the whole closed rectangle (t = 1/n > 0).
     Exact rational evaluation on a grid of (eps, delta) confirms positivity (Fractions; exact).
 (4) Full exact determinant of the intrinsic derivative for n = 3 and n = 4 (exact roots of unity, symbolic kappa, delta),
     compared with the closed form prod (n R^k)^2 * prod q_k^2 * [a_{n/2}^2 - b_{n/2}^2].
 (5) Euler number: coefficient of h^m in prod_{k=1}^m (1 + k h) equals m! (= c_m(O(1)+...+O(m)) evaluated on CP^m), m <= 12.
 (6) Newton's identities k e_k = sum_{i=1}^k (-1)^(i-1) e_{k-i} p_i as polynomial identities for n <= 6: power sums
     p_1..p_{n-1} = 0 force e_1 = ... = e_{n-1} = 0, i.e. prod (z - a_j) = z^n - w.
 (7) Bezout cross-check: the hypersurfaces p_k = 0 (degrees 1..n-1) in CP^{n-1} have Bezout number (n-1)!, which equals
     the number of polygon classes, so every polygon class is a simple (multiplicity one) intersection point.

Run:  python3 R5-index-structure_symbolic.py     (about 1 minute)
"""
import itertools
import math
import os
import sys
import time
from fractions import Fraction

import sympy as sp

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))  # code/ (nrcore lives there)

T0 = time.time()
a, ab, kap, dlt, eps, eta, lam, u, t = sp.symbols('a abar kappa delta epsilon eta lambda u t')


def gam(m, k, b):
    return sp.Integer(math.factorial(m)) / (math.factorial(b) * math.factorial(b + k) * math.factorial(m - 2 * b - k))


def Fk(m, k, A, AB, K, D):
    return A ** k * sum(gam(m, k, b) * K ** b * (A * AB) ** b * (D + A * AB) ** (m - 2 * b - k) for b in range((m - k) // 2 + 1))


def Gk(m, k, A, AB, E, ETA):
    return A ** k * sum(gam(m, k, b) * (E * ETA) ** b * (A * AB) ** b * (1 + ETA * A * AB) ** (m - 2 * b - k) for b in range((m - k) // 2 + 1))


def gF(m, k, K, D, T):      # radial profile of F
    return sum(gam(m, k, b) * K ** b * T ** b * (D + T) ** (m - 2 * b - k) for b in range((m - k) // 2 + 1))


def gG(m, k, E, ETA, T):    # radial profile of G
    return sum(gam(m, k, b) * (E * ETA) ** b * T ** b * (1 + ETA * T) ** (m - 2 * b - k) for b in range((m - k) // 2 + 1))


print("== (1) scaling / rescaling / side identities (exact, n = 2..7) ==")
ok = True
for n in range(2, 8):
    m = n - 1
    for k in range(1, m + 1):
        F = Fk(m, k, a, ab, kap, dlt)
        ok &= sp.expand(Fk(m, k, lam * a, lam * ab, lam ** 2 * kap, lam ** 2 * dlt) - lam ** (2 * m - k) * F) == 0
        ok &= sp.simplify(Gk(m, k, a, ab, eps, eta) - eta ** (m - k) * Fk(m, k, a, ab, eps / eta, 1 / eta)) == 0
        ok &= sp.simplify(Fk(m, k, a, ab, eps * dlt, dlt) - dlt ** (m - k) * Gk(m, k, a, ab, eps, 1 / dlt)) == 0
        ok &= sp.expand(Fk(m, k, a, ab, 0, 0) - sp.binomial(m, k) * a ** k * (a * ab) ** (m - k)) == 0
        ok &= sp.expand(Fk(m, k, a, ab, 0, dlt) - sp.binomial(m, k) * a ** k * (dlt + a * ab) ** (m - k)) == 0
        ok &= sp.expand(Gk(m, k, a, ab, eps, 0) - sp.binomial(m, k) * a ** k) == 0
        ok &= sp.simplify(Fk(m, k, u * a, ab / u, kap, dlt) - u ** k * F) == 0
print("   all identities hold:", ok, f"  [t={time.time()-T0:.0f}s]")

print("== (2) real determinants of the Fourier blocks ==")
A_, B_, A2, B2 = sp.symbols('a_k b_k a_nk b_nk', real=True)
x1, y1, x2, y2 = sp.symbols('x1 y1 x2 y2', real=True)
U, V = x1 + sp.I * y1, x2 + sp.I * y2
W1 = sp.expand(A_ * V + B_ * sp.conjugate(U))
W2 = sp.expand(A2 * U + B2 * sp.conjugate(V))
vec = [sp.re(W1), sp.im(W1), sp.re(W2), sp.im(W2)]
J = sp.Matrix(4, 4, lambda i, j: sp.diff(vec[i], [x1, y1, x2, y2][j]))
d4 = sp.factor(J.det())
print("   pair block (k, n-k):  det =", d4, "   equals (a_k a_nk - b_k b_nk)^2:", sp.expand(d4 - (A_ * A2 - B_ * B2) ** 2) == 0)
W = sp.expand(A_ * U + B_ * sp.conjugate(U))
J2 = sp.Matrix(2, 2, lambda i, j: sp.diff([sp.re(W), sp.im(W)][i], [x1, y1][j]))
print("   self-paired block (k = n/2): det =", sp.factor(J2.det()), "   equals a^2 - b^2:", sp.expand(J2.det() - (A_ ** 2 - B_ ** 2)) == 0)
# general formula on a random complex example
import random
rnd = random.Random(3)
N = 3
Am = sp.Matrix(N, N, lambda i, j: sp.Rational(rnd.randint(-5, 5)) + sp.I * rnd.randint(-5, 5))
Bm = sp.Matrix(N, N, lambda i, j: sp.Rational(rnd.randint(-5, 5)) + sp.I * rnd.randint(-5, 5))
xs = sp.symbols('p0:%d' % N, real=True)
ys = sp.symbols('q0:%d' % N, real=True)
z = sp.Matrix([xs[i] + sp.I * ys[i] for i in range(N)])
w = (Am * z + Bm * z.conjugate()).applyfunc(sp.expand)
comp = []
var = []
for i in range(N):
    comp += [sp.re(w[i]), sp.im(w[i])]
    var += [xs[i], ys[i]]
JR = sp.Matrix(2 * N, 2 * N, lambda i, j: sp.diff(comp[i], var[j]))
big = sp.Matrix(sp.BlockMatrix([[Am, Bm], [Bm.conjugate(), Am.conjugate()]]))
print("   det_R(z -> A z + B conj z) = det[[A,B],[conj B, conj A]] on a random 3x3 example:",
      sp.simplify(JR.det() - big.det()) == 0, " (value", JR.det(), ")")

print("== (3) the margins q_k have nonnegative coefficients (exact, n = 2..9) ==")
okq = True
for n in range(2, 10):
    m = n - 1
    for prof, (P1, P2) in ((gF, (kap, dlt)), (gG, (eps, eta))):
        g = {k: sp.expand(prof(m, k, P1, P2, t)) for k in range(1, n)}
        dg = {k: sp.diff(g[k], t) for k in range(1, n)}
        for k in range(1, n):
            if 2 * k > n:
                continue
            ak, bk = k * g[k] + t * dg[k], t * dg[k]
            an, bn = (n - k) * g[n - k] + t * dg[n - k], t * dg[n - k]
            q = sp.expand(ak * an - bk * bn) if 2 * k < n else sp.expand(ak ** 2 - bk ** 2)
            alt = sp.expand(k * (n - k) * g[k] * g[n - k] + k * t * g[k] * dg[n - k] + (n - k) * t * g[n - k] * dg[k])
            okq &= sp.expand(q - alt) == 0
            poly = sp.Poly(q, P1, P2, t)
            okq &= all(c > 0 for c in poly.coeffs())
            # the b = 0 monomials: at kappa = 0 (resp. eps = 0) q reduces to a positive multiple of a power of (delta + t) resp. (1 + eta t)
            q0 = sp.factor(q.subs(P1, 0))
            base = (dlt + t) if prof is gF else (1 + eta * t)
            lead = sp.binomial(m, k) * sp.binomial(m, n - k)
            # at kappa = 0: g_k = C(m,k) base^(m-k); q = C C base^(m-2) [ k(n-k) base + (k(k-1) + (n-k)(n-k-1)) t * d(base)/dt ]
            dbase = sp.diff(base, t)
            expect = lead * base ** (m - 2) * (k * (n - k) * base + (k * (k - 1) + (n - k) * (n - k - 1)) * t * dbase) if n > 2 else None
            if expect is not None:
                okq &= sp.expand(q.subs(P1, 0) - expect) == 0
print("   q_k = k(n-k) g_k g_(n-k) + k t g_k g_(n-k)' + (n-k) t g_(n-k) g_k' with all coefficients > 0, and the kappa = 0 (eps = 0) reduction:", okq,
      f"  [t={time.time()-T0:.0f}s]")

print("== (3b) exact rational evaluation of the closed-form determinant on a grid of the closed rectangle ==")


def frac_profile(kind, m, k, p1, p2, T):
    g = Fraction(0)
    dgv = Fraction(0)
    for b in range((m - k) // 2 + 1):
        e = m - 2 * b - k
        c = Fraction(math.factorial(m), math.factorial(b) * math.factorial(b + k) * math.factorial(m - 2 * b - k))
        if kind == 'F':
            base, cb, db = p2 + T, c * p1 ** b, Fraction(1)
        else:
            base, cb, db = 1 + p2 * T, c * (p1 * p2) ** b, p2
        g += cb * T ** b * base ** e
        d = Fraction(0)
        if b > 0:
            d += b * T ** (b - 1) * base ** e
        if e > 0:
            d += T ** b * e * base ** (e - 1) * db
        dgv += cb * d
    return g, dgv


EPSG = [Fraction(0), Fraction(1, 10 ** 9), Fraction(1, 1000), Fraction(1, 10), Fraction(1, 2), Fraction(1)]
DELG = [Fraction(0)] + [Fraction(10) ** e for e in (-30, -12, -6, -3, -1, 0, 1, 3, 6, 12, 30)]
minq = {}
allpos = True
for n in range(2, 13):
    T = Fraction(1, n)
    m = n - 1
    mq = None
    for e in EPSG:
        for d in DELG:
            for kind, p1, p2 in (('F', e * d, d), ('G', e, d)):          # for 'G', d plays the role of eta = 1/delta
                prof = {k: frac_profile(kind, m, k, p1, p2, T) for k in range(1, n)}
                for k in range(1, n):
                    if 2 * k > n:
                        continue
                    ak, bk = k * prof[k][0] + T * prof[k][1], T * prof[k][1]
                    an, bn = (n - k) * prof[n - k][0] + T * prof[n - k][1], T * prof[n - k][1]
                    q = ak * an - bk * bn if 2 * k < n else ak * ak - bk * bk
                    allpos &= (q > 0) and (ak > bk >= 0)
                    mq = q if mq is None else min(mq, q)
    minq[n] = mq
print("   all margins > 0 and a_k > b_k >= 0 (exact rationals), n = 2..12, 6 x 12 x 2 parameter points:", allpos)
print("   smallest margin per n:", {n: float(v) for n, v in minq.items()})

print("== (4) exact determinant of the intrinsic derivative, n = 3 and n = 4 (symbolic kappa, delta) ==")
kap4, dlt4 = sp.symbols('kappa delta', real=True)        # real symbols, so that re/im split correctly
for n in (3, 4):
    m = n - 1
    R = sp.sqrt(sp.Rational(1, n))
    om = sp.exp(2 * sp.pi * sp.I / n)
    xs_ = [sp.nsimplify(sp.expand_complex(R * om ** j)) for j in range(n)]
    T = sp.Rational(1, n)
    g = {k: gF(m, k, kap4, dlt4, t) for k in range(1, n)}
    dg = {k: sp.diff(g[k], t) for k in range(1, n)}
    Aw = sp.Matrix(m, n, lambda i, j: sp.expand_complex(((i + 1) * xs_[j] ** i * g[i + 1] + xs_[j] ** (i + 1) * sp.conjugate(xs_[j]) * dg[i + 1]).subs(t, T)))
    Bw = sp.Matrix(m, n, lambda i, j: sp.expand_complex((xs_[j] ** (i + 2) * dg[i + 1]).subs(t, T)))
    # unitary basis w_l = (x*_j om^{jl})_j, l = 1..m, of (C x*)^perp
    Wb = sp.Matrix(n, m, lambda j, l: sp.expand_complex(xs_[j] * om ** (j * (l + 1))))
    AU = (Aw * Wb).applyfunc(sp.expand_complex)
    BU = (Bw * Wb.conjugate()).applyfunc(sp.expand_complex)
    P = (AU + BU).applyfunc(sp.expand_complex)
    Qm = (sp.I * (AU - BU)).applyfunc(sp.expand_complex)
    M = sp.zeros(2 * m, 2 * m)
    for i in range(m):
        for l in range(m):
            M[2 * i, 2 * l] = sp.re(P[i, l])
            M[2 * i + 1, 2 * l] = sp.im(P[i, l])
            M[2 * i, 2 * l + 1] = sp.re(Qm[i, l])
            M[2 * i + 1, 2 * l + 1] = sp.im(Qm[i, l])
    M = M.applyfunc(lambda e_: sp.nsimplify(sp.simplify(e_)))
    det = sp.expand(sp.simplify(M.det()))
    cf = sp.Integer(1)
    for k in range(1, n):
        cf *= (n * R ** k) ** 2
    gg = {k: (g[k].subs(t, T), dg[k].subs(t, T)) for k in range(1, n)}
    for k in range(1, n):
        ak, bk = k * gg[k][0] + T * gg[k][1], T * gg[k][1]
        an, bn = (n - k) * gg[n - k][0] + T * gg[n - k][1], T * gg[n - k][1]
        if 2 * k < n:
            cf *= (ak * an - bk * bn) ** 2
        elif 2 * k == n:
            cf *= ak ** 2 - bk ** 2
    cf = sp.expand(sp.simplify(cf))
    poly = sp.Poly(det, kap4, dlt4)
    print(f"   n={n}: exact det equals closed form: {sp.simplify(det - cf) == 0};  det as a polynomial in (kappa, delta) has"
          f" {len(poly.coeffs())} terms, all coefficients > 0: {all(c > 0 for c in poly.coeffs())};  det at kappa=delta=0: {det.subs({kap4: 0, dlt4: 0})}"
          f"  [t={time.time()-T0:.0f}s]")
    if n == 3:
        print("        det(n=3) =", sp.factor(det))

print("== (5) Euler number via Chern classes: [h^m] prod_{k=1}^m (1 + k h) = m! ==")
h = sp.symbols('h')
okc = True
for m in range(1, 13):
    c = sp.Poly(sp.prod([1 + k * h for k in range(1, m + 1)]), h).coeff_monomial(h ** m)
    okc &= (c == math.factorial(m))
print("   top Chern number of O(1)+...+O(m) on CP^m equals m! for m = 1..12:", okc)

print("== (6) Newton's identities (polynomial identities), n <= 6 ==")
okn = True
for n in range(2, 7):
    xsym = sp.symbols('x1:%d' % (n + 1))
    e = [sp.Integer(1)] + [sum(sp.prod(c) for c in itertools.combinations(xsym, k)) for k in range(1, n + 1)]
    p = [None] + [sum(x ** k for x in xsym) for k in range(1, n + 1)]
    for k in range(1, n + 1):
        okn &= sp.expand(k * e[k] - sum((-1) ** (i - 1) * e[k - i] * p[i] for i in range(1, k + 1))) == 0
print("   k e_k = sum_{i=1}^k (-1)^(i-1) e_{k-i} p_i for 1 <= k <= n, n = 2..6:", okn,
      "  (so p_1 = ... = p_{n-1} = 0 implies e_1 = ... = e_{n-1} = 0 in characteristic 0)")

print("== (7) Bezout number of p_1 = ... = p_{n-1} = 0 in CP^{n-1} versus number of polygon classes ==")
for n in range(2, 9):
    bez = math.prod(range(1, n))
    print(f"   n={n}: Bezout number 1*2*...*(n-1) = {bez};  polygon classes (n-1)! = {math.factorial(n-1)}")
print(f"total time {time.time()-T0:.0f}s")
