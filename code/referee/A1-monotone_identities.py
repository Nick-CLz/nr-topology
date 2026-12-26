# Referee A1-monotone: EXACT / SYMBOLIC checks of the algebraic identities in Steps 1 and 2 of notes/PROOF-all-n.md.
# Independent code (nothing imported from the project).  Usage: python3 A1-monotone_identities.py
#   I1  h_k(y) from the DEFINITION (Laurent expansion of (x+1/x+z+1/z)^m) equals binom(m,k) u(y;k), all k
#   I2  ODE for u(y;kappa), kappa symbolic: generic coefficient identity + full check for m <= 9
#   I3  Schroedinger form of psi = u / sinh^m, m and nu symbolic
#   I4  W' = psi^2 for W = psi d_nu psi' - psi' d_nu psi, and d_nu Q = - W / psi^2   (sign!)
#   I5  u(0;kappa) = (m+1)_m / (kappa+1)_m  (Chu-Vandermonde), kappa symbolic, m <= 9
#   I6  prod_{i<j}((m-i)^2-k^2) = j!^2 C(m-k,j) C(m+k,j) for ALL 0<=j,k<=m (also k>m-j), m <= 60
#   I7  Newton formula + decomposition of V_0, coefficient by coefficient, for ARBITRARY random rational values phi(k^2)
#   I8  (n-k) C(m-k,j) C(m+k,j) = (j+1) (lam+1)_{N-k} (lam)_{N+k} / ((N-k)!(N+k)!), lam=j+1, N=m-j  (interface to Step 3)
import random, time
from fractions import Fraction as Fr
from math import comb, factorial
import sympy as sp

t0 = time.time()


def rf(a, s):
    r = 1
    for i in range(s):
        r = r * (a + i)
    return r


# ---------------------------------------------------------------- I1
def laurent_power(m):
    base = {(1, 0): 1, (-1, 0): 1, (0, 1): 1, (0, -1): 1}  # exponents of (x, z)
    cur = {(0, 0): 1}
    for _ in range(m):
        nxt = {}
        for (a, b), c in cur.items():
            for (p, q), d in base.items():
                nxt[(a + p, b + q)] = nxt.get((a + p, b + q), 0) + c * d
        cur = nxt
    return cur


cnt = 0
for m in range(1, 15):
    pw = laurent_power(m)
    for k in range(0, m + 1):
        lhs = {a: c for (a, b), c in pw.items() if b == k and c}
        rhs = {}
        for b in range(m + 1):  # the full range b = 0..m of the text, NOT 0..m-k
            c = Fr(rf(-m, b) * rf(k - m, b), rf(k + 1, b) * factorial(b)) * comb(m, k)
            if c:
                rhs[m - k - 2 * b] = c
        assert lhs == rhs, (m, k)
        assert all(c > 0 for c in lhs.values())
        cnt += 1
print("I1 ok: h_k = binom(m,k) u(.;k) from the definition,", cnt, "pairs (m,k), m <= 14; all coefficients > 0")

# ---------------------------------------------------------------- I2
m, kap, b, nu, y = sp.symbols('m kappa b nu y')
r_b = m - kap - 2 * b
r_b1 = m - kap - 2 * (b - 1)
# (1-e^{-2y})(u''+(m^2-kappa^2)u) - 2m(1+e^{-2y})u' = 0, coefficient of e^{(m-kappa-2b)y}:
c0 = sp.expand(r_b**2 + m**2 - kap**2 - 2 * m * r_b)          # times a_b
c1 = sp.expand(-(r_b1**2 + m**2 - kap**2) - 2 * m * r_b1)     # times a_{b-1}
assert sp.expand(c0 - 4 * b * (b + kap)) == 0
assert sp.expand(c1 + 4 * (m - b + 1) * (m - kap - b + 1)) == 0
# ratio a_b/a_{b-1} from the hypergeometric coefficients
ratio = (-m + b - 1) * (kap - m + b - 1) / ((kap + b) * b)
assert sp.simplify(ratio * 4 * b * (b + kap) - 4 * (m - b + 1) * (m - kap - b + 1)) == 0
q = sp.symbols('q', positive=True)  # q = e^{-y}
for M in range(1, 10):
    aa = [sp.Integer(1) * rf(-M, s) * rf(kap - M, s) / (rf(kap + 1, s) * factorial(s)) for s in range(M + 1)]
    # u = e^{(M-kappa)y} sum aa q^{2s}: derivative d/dy acts on e^{(M-kappa-2s)y} by multiplication
    for s in range(M + 2):  # include s = M+1, where the series must terminate by itself
        A = aa[s] if s <= M else 0
        B = aa[s - 1] if s >= 1 else 0
        rs, rs1 = M - kap - 2 * s, M - kap - 2 * (s - 1)
        val = A * (rs**2 + M**2 - kap**2 - 2 * M * rs) - B * (rs1**2 + M**2 - kap**2 + 2 * M * rs1)
        assert sp.cancel(sp.together(val)) == 0, (M, s)
print("I2 ok: ODE for u(y;kappa) with kappa symbolic, m <= 9 (termination at b = m+1 included), and the generic recursion")

# ---------------------------------------------------------------- I3
psi = sp.Function('psi')
u = sp.sinh(y)**m * psi(y)
ode = sp.diff(u, y, 2) - 2 * m * sp.coth(y) * sp.diff(u, y) + (m**2 - nu) * u
target = sp.sinh(y)**m * (sp.diff(psi(y), y, 2) - (nu + m * (m + 1) / sp.sinh(y)**2) * psi(y))
dif = sp.simplify(((ode - target) / sp.sinh(y)**m).rewrite(sp.exp))
assert sp.simplify(sp.expand(dif)) == 0
print("I3 ok: u = sinh^m psi turns the ODE into psi'' = (nu + m(m+1)/sinh^2 y) psi, m and nu symbolic")

# ---------------------------------------------------------------- I4
V = sp.Function('V')
P = sp.Function('P')(y, nu)
rhsP = (nu + V(y)) * P
Pn, Py = sp.diff(P, nu), sp.diff(P, y)
W = P * sp.diff(P, y, nu) - Py * Pn
dW = sp.diff(W, y)
dW = dW.subs(sp.diff(P, y, 2, nu), sp.diff(rhsP, nu)).subs(sp.diff(P, (y, 2)), rhsP)
assert sp.simplify(dW - P**2) == 0
Q = -Py / P
assert sp.simplify(sp.diff(Q, nu) + W / P**2) == 0
print("I4 ok: W' = psi^2 and d_nu Q = -W/psi^2; with W(oo)=0, W(y) = -int_y^oo psi^2, so d_nu Q = + int_y^oo (psi(v)/psi(y))^2 dv")

# ---------------------------------------------------------------- I5
for M in range(1, 10):
    s = sum(sp.Integer(1) * rf(-M, i) * rf(kap - M, i) / (rf(kap + 1, i) * factorial(i)) for i in range(M + 1))
    assert sp.cancel(sp.together(s - sp.Integer(rf(M + 1, M)) / rf(kap + 1, M))) == 0
print("I5 ok: u(0;kappa) = (m+1)_m/(kappa+1)_m > 0 for kappa >= 0, m <= 9 (so y_2 = 0 is regular)")

# ---------------------------------------------------------------- I6
cnt = zero = 0
for M in range(1, 61):
    for k in range(M + 1):
        p = 1
        for j in range(M + 1):
            assert p == factorial(j)**2 * comb(M - k, j) * comb(M + k, j), (M, j, k)
            if k > M - j:
                assert p == 0
                zero += 1
            p *= (M - j)**2 - k * k
            cnt += 1
print("I6 ok: product formula,", cnt, "triples (m,j,k), m <= 60, of which", zero, "with k > m-j (both sides 0)")

# ---------------------------------------------------------------- I7
rng = random.Random(20261226)


def newton(vals, nodes):
    """divided differences f[x_0..x_j], exact"""
    tab = list(vals)
    out = [tab[0]]
    for j in range(1, len(vals)):
        tab = [(tab[i + 1] - tab[i]) / (nodes[i + j] - nodes[i]) for i in range(len(tab) - 1)]
        out.append(tab[0])
    return out


cnt = 0
for M in list(range(1, 21)) + [30]:
    n = M + 1
    for rep in range(3):
        # arbitrary values, only phi(m^2) = 0 is imposed; chd stands for cosh(mD), also arbitrary
        ph = {k: Fr(rng.randint(-10**6, 10**6), rng.randint(1, 10**5)) for k in range(M)}
        ph[M] = Fr(0)
        chd = Fr(rng.randint(-10**6, 10**6), rng.randint(1, 10**5))
        nodes = [Fr((M - i)**2) for i in range(M + 1)]
        dd = newton([ph[M - i] for i in range(M + 1)], nodes)
        a = [(-1)**j * dd[j] for j in range(M + 1)]
        assert a[0] == 0
        for k in range(M + 1):
            # Fourier coefficient of e^{ik theta}: left side V_0 (cosh L_k = 1 + phi(k^2))
            lhs = chd if k == 0 else Fr(n - k, n) * (1 + ph[k])
            rhs = (chd - (1 + ph[0]) if k == 0 else 0) + Fr(n - k, n)
            for j in range(1, M + 1):
                if k <= M - j:
                    rhs += Fr(1, n) * a[j] * factorial(j)**2 * (n - k) * comb(M - k, j) * comb(M + k, j)
            assert lhs == rhs, (M, k)
            cnt += 1
print("I7 ok: V_0 = [cosh mD - cosh L_0] + F_n + (1/n) sum_j a_j j!^2 Q_j, coefficientwise for random rational phi,", cnt, "coefficients")

# ---------------------------------------------------------------- I8
cnt = 0
for M in range(1, 31):
    n = M + 1
    for j in range(1, M + 1):
        N, lam = M - j, j + 1
        for k in range(N + 1):
            lhs = Fr((n - k) * comb(M - k, j) * comb(M + k, j))
            rhs = Fr((j + 1) * rf(lam + 1, N - k) * rf(lam, N + k), factorial(N - k) * factorial(N + k))
            assert lhs == rhs
            cnt += 1
print("I8 ok: Q_j = (j+1) T_N,", cnt, "coefficients, m <= 30")
print("time %.1f s" % (time.time() - t0))
