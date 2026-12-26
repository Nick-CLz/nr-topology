#!/usr/bin/env python3
"""
F6-sceptic, part a.  EXACT checks (rational arithmetic / computer algebra) of every
algebraic link in the chain of Theorem 1.1 of paper/main.tex:

  A1  (QT)       Q_j = (j+1) T_{m-j}^{j+1}
  A2  (decomp)   Newton decomposition of the cosine sum, for arbitrary node values
  A3  Lemma GR   G and R as hypergeometric polynomials in t = sin^2(theta/2), and (Tt)
  A4  (clausen)  normalized Gegenbauer squares as 3F2 polynomials in t
  A5  Lemma inversion
  A6  Thm squares: kappa_i by plain linear algebra (independent of the paper's route)
                   against (kappa1), (first), (kappa2), (second); signs
  A7  Prop elementary: the two closed formulas, q>=0, r>=0, chain g_0>=...>=g_N>0
  A8  Lemma ode (i),(ii): coefficient recurrence and the substitution u = psi sinh^p
  A9  Prop criterion: the pairing identity
  A10 Fourier system: gamma_{k,l} and (EPhi)

Nothing here is floating point.  Run:  python3 F6-sceptic_a_chain_exact.py
"""
import sys
import random
from fractions import Fraction as Fr
from math import comb, factorial

import sympy as sp

random.seed(20261226)
FAIL = []


def check(name, ok, info=""):
    print(("PASS  " if ok else "FAIL  ") + name + ("   " + info if info else ""))
    if not ok:
        FAIL.append(name)


def poch(a, s):
    r = Fr(1)
    for i in range(s):
        r *= (a + i)
    return r


# ---------------------------------------------------------------- helpers
def cos_poly(k, deg):
    """coefficients in t of cos(k theta), t = sin^2(theta/2): 2F1(-k,k;1/2;t)."""
    out = []
    for s in range(deg + 1):
        if s <= k:
            out.append(poch(Fr(-k), s) * poch(Fr(k), s) / (poch(Fr(1, 2), s) * factorial(s)))
        else:
            out.append(Fr(0))
    return out


def trig_to_t(coef):
    """coef[k] = coefficient of e^{ik theta} (=coefficient of e^{-ik theta}), k=0..N.
    returns list of coefficients of the polynomial in t."""
    N = len(coef) - 1
    out = [Fr(0)] * (N + 1)
    for k in range(N + 1):
        cp = cos_poly(k, N)
        mult = 1 if k == 0 else 2
        for s in range(N + 1):
            out[s] += mult * coef[k] * cp[s]
    return out


def poly_mul(a, b):
    out = [Fr(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x == 0:
            continue
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def gegenbauer(i, mu):
    """C_i^{(mu)}(x) as list of coefficients in x (exact)."""
    c0 = [Fr(1)]
    if i == 0:
        return c0
    c1 = [Fr(0), 2 * mu]
    for n in range(2, i + 1):
        a = poly_mul([Fr(0), Fr(2) * (n + mu - 1)], c1)
        b = [(n + 2 * mu - 2) * x for x in c0] + [Fr(0), Fr(0)]
        c2 = [(a[d] - b[d]) / n for d in range(len(a))]
        c0, c1 = c1, c2
    return c1


def chat_sq_t(i, mu):
    """( C_i^{(mu)}(cos(theta/2)) / C_i^{(mu)}(1) )^2 as polynomial in t (x^2 = 1-t)."""
    c = gegenbauer(i, mu)
    norm = sum(c)
    sq = poly_mul(c, c)
    assert all(sq[d] == 0 for d in range(1, len(sq), 2))
    out = [Fr(0)] * (i + 1)
    for j in range(i + 1):
        cj = sq[2 * j] / norm ** 2
        for s in range(j + 1):          # (1-t)^j
            out[s] += cj * comb(j, s) * (-1) ** s
    return out


def T_coef(N, lam):
    return [poch(lam + 1, N - k) / factorial(N - k) * poch(lam, N + k) / factorial(N + k) for k in range(N + 1)]


LAMS = [Fr(101, 100), Fr(3, 2), Fr(2), Fr(5, 2), Fr(3), Fr(7, 2), Fr(4), Fr(5), Fr(7), Fr(10), Fr(41, 3)]

# ---------------------------------------------------------------- A0: the cosine polynomials themselves
t = sp.symbols('t')
ok = True
for k in range(0, 9):
    lhs = sp.expand(sp.chebyshevt(k, 1 - 2 * t))
    rhs = sum(sp.Rational(c.numerator, c.denominator) * t ** s for s, c in enumerate(cos_poly(k, k)))
    ok &= sp.expand(lhs - rhs) == 0
check("A0  cos(k theta) = 2F1(-k,k;1/2;t) = T_k(1-2t), k<=8", ok)

# ---------------------------------------------------------------- A1: (QT)
ok = True
for n in range(2, 15):
    m = n - 1
    for j in range(0, m + 1):
        N = m - j
        Tc = T_coef(N, Fr(j + 1))
        for k in range(0, N + 1):
            q = (n - k) * comb(m - k, j) * comb(m + k, j)
            ok &= (q == (j + 1) * Tc[k])
        # coefficients of Q_j vanish for k > m-j
        for k in range(N + 1, m + 1):
            ok &= (comb(m - k, j) == 0)
check("A1  (QT)  Q_j = (j+1) T_{m-j}^{j+1}, 2<=n<=14, all j", ok)

# ---------------------------------------------------------------- A2: (decomp) for arbitrary node values
ok = True
for n in range(2, 12):
    m = n - 1
    for trial in range(3):
        phi = {k: Fr(random.randint(-50, 50), random.randint(1, 9)) for k in range(m + 1)}   # phi(k^2)
        nodes = [(m - i) ** 2 for i in range(m + 1)]
        vals = [phi[m - i] for i in range(m + 1)]
        # divided differences phi[nu_0..nu_j]
        dd = vals[:]
        a = [dd[0]]
        for j in range(1, m + 1):
            dd = [(dd[i + 1] - dd[i]) / (nodes[i + j] - nodes[i]) for i in range(m + 1 - j)]
            a.append((-1) ** j * dd[0])
        for k in range(m + 1):
            lhs = Fr(n - k, n) * phi[k]
            rhs = sum(Fr(factorial(j)) ** 2 * a[j] * (n - k) * comb(m - k, j) * comb(m + k, j)
                      for j in range(m + 1)) / n
            ok &= (lhs == rhs)
check("A2  (decomp) holds coefficientwise for arbitrary rational node values, 2<=n<=11", ok)

# ---------------------------------------------------------------- A3: Lemma GR and (Tt)
ok_G = ok_R = ok_T = True
for lam in LAMS + [Fr(1)]:
    for N in range(1, 9):
        g = [poch(lam, N - k) * poch(lam, N + k) / (factorial(N - k) * factorial(N + k)) for k in range(N + 1)]
        Gt = trig_to_t(g)
        Rt = trig_to_t([k * g[k] for k in range(N + 1)])
        cG = poch(lam, N) * poch(lam + Fr(1, 2), N) / (factorial(N) * poch(Fr(1, 2), N))
        cR = poch(lam, N) * poch(lam, N + 1) / (lam * factorial(N) * factorial(N - 1))
        for s in range(N + 1):
            hG = poch(Fr(-N), s) * poch(N + lam, s) / (poch(lam + Fr(1, 2), s) * factorial(s))
            hR = poch(Fr(-N), s) * poch(N + lam, s) / (poch(Fr(1, 2), s) * poch(lam + 1, s))
            ok_G &= (Gt[s] == cG * hG)
            ok_R &= (Rt[s] == cR * hR)
            # (Tt)
            Tt = trig_to_t(T_coef(N, lam))
            qN1 = poch(lam + 1, N - 1) / factorial(N - 1)
            rhs = poch(lam, N) * (lam + N) / (lam * factorial(N)) * (
                poch(lam + Fr(1, 2), N) / poch(Fr(1, 2), N) * hG - qN1 * hR)
            ok_T &= (Tt[s] == rhs)
check("A3a Lemma GR (G), N<=8, 12 rational lambda>=1", ok_G)
check("A3b Lemma GR (R), N<=8, 12 rational lambda>=1", ok_R)
check("A3c (Tt), N<=8, 12 rational lambda>=1", ok_T)

# ---------------------------------------------------------------- A4: (clausen)
ok = True
for lam in LAMS + [Fr(1)]:
    mu = (lam + 1) / 2
    for i in range(0, 10):
        lhs = chat_sq_t(i, mu)
        for s in range(i + 1):
            rhs = poch(Fr(-i), s) * poch(i + 2 * mu, s) * poch(mu, s) / (
                poch(2 * mu, s) * poch(mu + Fr(1, 2), s) * factorial(s))
            ok &= (lhs[s] == rhs)
check("A4  (clausen) Chat_i^2 = 3F2(-i,i+2mu,mu;2mu,mu+1/2;t), i<=9 (odd and even), 12 lambda", ok)

# ---------------------------------------------------------------- A5: Lemma inversion
ok = True
for trial in range(6):
    gam = Fr(random.randint(1, 40), random.randint(1, 7))
    S = 8
    alpha = [Fr(random.choice([-1, 1]) * random.randint(1, 30), random.randint(1, 9)) for _ in range(S + 1)]
    p = []
    for i in range(S + 1):
        p.append([poch(Fr(-i), s) * poch(i + gam, s) / factorial(s) * alpha[s] for s in range(S + 1)])
    for s in range(S + 1):
        acc = [Fr(0)] * (S + 1)
        for i in range(s + 1):
            cf = Fr((-1) ** i * comb(s, i)) / (poch(gam + i, i) * poch(gam + 2 * i + 1, s - i))
            for d in range(S + 1):
                acc[d] += cf * p[i][d]
        target = [alpha[s] if d == s else Fr(0) for d in range(S + 1)]
        ok &= (acc == target)
check("A5  Lemma inversion, s<=8, random gamma>0 and random nonzero alpha_s", ok)

# ---------------------------------------------------------------- A6: Theorem squares
ok_lin = ok_k1 = ok_first = ok_k2 = ok_second = ok_sign = ok_lam1 = True
minrat = None
for lam in LAMS:
    mu = (lam + 1) / 2
    for N in range(1, 10):
        Tt = trig_to_t(T_coef(N, lam))
        basis = [chat_sq_t(i, mu) for i in range(N + 1)]
        # independent: solve T = sum kappa_i Chat_i^2 by back substitution (degree of Chat_i^2 in t is i)
        rem = Tt[:]
        kap_lin = [Fr(0)] * (N + 1)
        for i in range(N, -1, -1):
            kap_lin[i] = rem[i] / basis[i][i]
            for s in range(i + 1):
                rem[s] -= kap_lin[i] * basis[i][s]
        ok_lin &= all(x == 0 for x in rem)
        q = [poch(lam + 1, i) / factorial(i) for i in range(N + 1)]
        for i in range(N + 1):
            M = N - i
            d, e, f = lam + 2 * i + 2, lam + Fr(1, 2) + i, (lam + 1) / 2 + i
            Phi1 = sum(poch(Fr(-M), r) * poch(N + lam + i, r) * poch(lam + 1 + i, r) * poch(lam / 2 + 1 + i, r)
                       / (poch(e, r) * poch(f, r) * poch(d, r) * factorial(r)) for r in range(M + 1))
            Phi2 = sum(poch(Fr(-M), r) * poch(N + lam + i, r) * poch(Fr(1 + i), r) * poch(lam / 2 + 1 + i, r)
                       / (poch(Fr(1, 2) + i, r) * poch(f, r) * poch(d, r) * factorial(r)) for r in range(M + 1))
            b1 = poch(Fr(-N), i) * poch(N + lam, i) * poch(lam + 1, i) * poch(lam / 2 + 1, i) / (
                poch(lam + Fr(1, 2), i) * poch((lam + 1) / 2, i))
            b2 = poch(Fr(-N), i) * poch(N + lam, i) * factorial(i) * poch(lam / 2 + 1, i) / (
                poch(Fr(1, 2), i) * poch((lam + 1) / 2, i))
            pref = poch(lam, N) * (lam + N) / (lam * factorial(N))
            k1 = pref * Fr((-1) ** i) / (factorial(i) * poch(lam + 1 + i, i)) * (
                poch(lam + Fr(1, 2), N) / poch(Fr(1, 2), N) * b1 * Phi1 - q[N - 1] * b2 * Phi2)
            ok_k1 &= (k1 == kap_lin[i])
            ok_first &= (Phi1 == poch(Fr(1, 2) + i, M) / poch(lam + Fr(1, 2) + i, M) * Phi2)
            K = pref * (-1) ** i * poch(Fr(-N), i) * poch(N + lam, i) * poch(lam / 2 + 1, i) / (
                poch(lam + 1 + i, i) * poch((lam + 1) / 2, i)) * poch(lam + Fr(1, 2) + i, M) / poch(Fr(1, 2), N)
            ok_k2 &= (K > 0) and (K * (q[i] - q[N - 1]) * Phi1 == kap_lin[i])
            if M >= 2:
                terms = [poch(Fr(-M), s) * poch(Fr(2 - M), s) * poch(Fr(1 + i), s) * poch(lam / 2 + 1 + i, s)
                         / (poch(d, s) * poch(Fr(3, 2) - M, s) * poch((3 - lam) / 2 - M, s) * factorial(s))
                         for s in range(M - 1)]
                Psi = sum(terms)
                ok_second &= all(x > 0 for x in terms)
                ok_second &= (Phi1 == poch((lam - 1) / 2, M) * poch(Fr(-1, 2), M) / (poch(e, M) * poch(f, M)) * Psi)
                ok_sign &= (Phi1 < 0) and (kap_lin[i] > 0)
            elif M == 1:
                ok_sign &= (kap_lin[i] == 0)
            else:
                ok_sign &= (Phi1 == 1) and (kap_lin[i] > 0)
# lambda = 1
for N in range(1, 10):
    Tt = trig_to_t(T_coef(N, Fr(1)))
    b = chat_sq_t(N, Fr(1))
    ok_lam1 &= all(Tt[s] == (N + 1) ** 2 * b[s] for s in range(N + 1))
check("A6a T = sum kappa_i Chat_i^2 solvable (triangular), N<=9, 11 lambda>1", ok_lin)
check("A6b (kappa1) equals the kappa_i found by linear algebra", ok_k1)
check("A6c (first)  Phi_1 = (1/2+i)_M/(lambda+1/2+i)_M Phi_2", ok_first)
check("A6d (kappa2) K_i>0 and kappa_i = K_i (q_i-q_{N-1}) Phi_1", ok_k2)
check("A6e (second) Phi_1 = prefactor*Psi with all terms of Psi > 0 (M>=2)", ok_second)
check("A6f signs: kappa_N>0, kappa_{N-1}=0, kappa_i>0 (i<=N-2)", ok_sign)
check("A6g lambda=1: T_N^1 = (N+1)^2 Chat_N^2 (mu=1)", ok_lam1)

# ---------------------------------------------------------------- A7: Proposition elementary
N, k, lam = sp.symbols('N k lambda', positive=True)
rho = (lam - 1) / (N * (N + lam))
ratio = (N - k) * (N + k + lam) / ((N - k + lam) * (N + k + 1))            # A_{k+1}/A_k
g_over_A = 1 - ratio - rho * (k + (k + 1) * ratio)                          # g_k/A_k by definition
claimed_g = (N + k + 1 + rho * k * (2 * k ** 2 + 2 * k - N)) / ((N - k + lam) * (N + k + 1))
check("A7a formula for g_k (symbolic in N,k,lambda)", sp.simplify(g_over_A - claimed_g) == 0)
jj = N - k
r_ = jj ** 3 + k * jj ** 2 - (2 * k + 1) * jj + k * (k + 1) * (2 * k + 1)
q_ = N ** 2 - (3 * k + 1) * N + k * (2 * k + 1) * (k + 2)
claimed_diff = 2 * (k + 1) * rho * (r_ + (lam - 1) * q_) / (
    (N - k + lam) * (N + k + 1) * (N - k - 1 + lam) * (N + k + 2))
gk1_over_Ak = ratio * claimed_g.subs(k, k + 1, simultaneous=True)
check("A7b formula for g_k - g_{k+1} (symbolic in N,k,lambda)",
      sp.simplify(claimed_g - gk1_over_Ak - claimed_diff) == 0)
kk = sp.symbols('kk')
disc = sp.expand((3 * kk + 1) ** 2 - 4 * kk * (2 * kk + 1) * (kk + 2))
check("A7c discriminant of q is 1-2k-11k^2-8k^3", sp.expand(disc - (1 - 2 * kk - 11 * kk ** 2 - 8 * kk ** 3)) == 0)
ok = True
for Nn in range(1, 61):
    for kn in range(0, Nn):
        j_ = Nn - kn
        rr = j_ ** 3 + kn * j_ ** 2 - (2 * kn + 1) * j_ + kn * (kn + 1) * (2 * kn + 1)
        qq = Nn ** 2 - (3 * kn + 1) * Nn + kn * (2 * kn + 1) * (kn + 2)
        ok &= (rr >= 0 and qq >= 0)
check("A7d r>=0 and q>=0 for 0<=k<N<=60", ok)
ok = True
ok_if = True
for lam_ in LAMS:
    for Nn in range(1, 15):
        A = T_coef(Nn, lam_) + [Fr(0)]
        rho_ = (lam_ - 1) / (Nn * (Nn + lam_))
        g = [A[k_] - A[k_ + 1] - rho_ * (k_ * A[k_] + (k_ + 1) * A[k_ + 1]) for k_ in range(Nn + 1)]
        ok &= all(g[i] >= g[i + 1] for i in range(Nn)) and g[Nn] > 0
        ok &= (g[Nn] == A[Nn] * (Nn + 1) / (Nn + lam_))
check("A7e chain g_0>=...>=g_N>0 and g_N=A_N(N+1)/(N+lambda), N<=14, 11 lambda>1", ok)

# ---------------------------------------------------------------- A8: Lemma ode
y, p, kap, l = sp.symbols('y p kappa l')
rl = p - kap - 2 * l
rl1 = p - kap - 2 * (l - 1)
c1 = sp.expand((rl - p) ** 2 - kap ** 2 - 4 * l * (l + kap))
c2 = sp.expand((rl1 + p) ** 2 - kap ** 2 - 4 * (p - l + 1) * (p - kap - l + 1))
check("A8a brackets in the proof of Lemma ode(i)", c1 == 0 and c2 == 0)
# recurrence of the 2F1 coefficients: alpha_l/alpha_{l-1} = (-p+l-1)(kappa-p+l-1)/((kappa+l) l)
c3 = sp.simplify(l * (l + kap) * ((-p + l - 1) * (kap - p + l - 1) / ((kap + l) * l)) - (p - l + 1) * (p - kap - l + 1))
check("A8b l(l+kappa) alpha_l = (p-l+1)(p-kappa-l+1) alpha_{l-1}", c3 == 0)
psi = sp.Function('psi')(y)
u = psi * sp.sinh(y) ** p
lhs = sp.diff(u, y, 2) - 2 * p * sp.coth(y) * sp.diff(u, y) + (p ** 2 - kap ** 2) * u
rhs = sp.sinh(y) ** p * (sp.diff(psi, y, 2) - (kap ** 2 + p * (p + 1) / sp.sinh(y) ** 2) * psi)
d = sp.simplify((lhs - rhs).rewrite(sp.exp))
check("A8c u = psi sinh^p turns (i) into psi'' = (kappa^2 + p(p+1)/sinh^2) psi", d == 0)
# u(y;p) = 1: at kappa = p every coefficient of index l >= 1 of 2F1(-p, kappa-p; kappa+1; q) vanishes
# (as polynomials in p) and the prefactor e^{(p-kappa)y} is 1.
q_ = sp.symbols('q')
ser = sum(sp.rf(-p, l_) * sp.rf(kap - p, l_) / (sp.rf(kap + 1, l_) * sp.factorial(l_)) * q_ ** l_ for l_ in range(0, 9))
at_p = sp.simplify(ser.subs(kap, p))
pref = sp.simplify(sp.exp((p - kap) * y).subs(kap, p))
check("A8d u(y;p)=1: the terms l=1..8 of the series vanish at kappa=p and the prefactor is 1", at_p == 1 and pref == 1)

# ---------------------------------------------------------------- A9: pairing identity of Prop criterion
wr, ws, fr, fs, c, co = sp.symbols('w_r w_s f_r f_s c cos', positive=True)
K_sr = 1 + 2 * c * fs / fr * co       # K(s,r,theta), one frequency
K_rs = 1 + 2 * c * fr / fs * co
coshL = sp.Rational(1, 2) * ((fr / wr) / (fs / ws) + (fs / ws) / (fr / wr))
V = sp.Rational(1, 2) * (wr / ws + ws / wr) + 2 * c * coshL * co
check("A9  w(r)^2 K(s,r)+w(s)^2 K(r,s) = 2 w(r) w(s) V",
      sp.simplify(wr ** 2 * K_sr + ws ** 2 * K_rs - 2 * wr * ws * V) == 0)

# ---------------------------------------------------------------- A10: Fourier system
X, Xb, A_, z = sp.symbols('X Xb A z')
ok = True
for m in range(1, 7):
    P = sp.expand((A_ - Xb * z - X / z) ** m)        # H+|z-x|^2 on |z|=1, A=H+1+|x|^2
    for k_ in range(1, m + 1):
        coeff = sp.expand(P.coeff(z, -k_))           # coefficient of e^{-ik vartheta}
        Ek = X ** k_ * sum(sp.Rational(factorial(m), factorial(l_) * factorial(l_ + k_) * factorial(m - 2 * l_ - k_))
                           * (X * Xb) ** l_ * A_ ** (m - 2 * l_ - k_) for l_ in range(0, (m - k_) // 2 + 1))
        ok &= sp.expand(coeff - (-1) ** k_ * Ek) == 0
check("A10a coefficient of e^{-ik theta} is (-1)^k x^k sum_l gamma_{k,l}|x|^{2l}(H+1+|x|^2)^{m-2l-k}, m<=6", ok)

ok = True
for m in range(1, 7):
    for k_ in range(0, m + 1):
        # h_k for integer p=m:  sum_l C(m,l)C(m,l+k) e^{(m-k-2l)y};   with E=e^y:  (E+1/E - z - 1/z)^m
        E = sp.symbols('E', positive=True)
        P = sp.expand((E + 1 / E - z - 1 / z) ** m)
        coeff = sp.expand(P.coeff(z, k_)) if k_ > 0 else sp.expand(P.coeff(z, 0))
        hk = sum(comb(m, l_) * comb(m, l_ + k_) * E ** (m - k_ - 2 * l_) for l_ in range(0, m - k_ + 1))
        ok &= sp.expand((-1) ** k_ * coeff - hk) == 0
check("A10b integer p=m: h_k(y) = sum_l C(m,l)C(m,l+k)e^{(m-k-2l)y}, m<=6", ok)

ok = True
for n in (2, 3, 4, 5):
    m = n - 1
    for trial in range(3):
        a = [sp.Rational(random.randint(-9, 9), random.randint(1, 5)) + sp.I * sp.Rational(random.randint(-9, 9), random.randint(1, 5))
             for _ in range(n)]
        rho_ = sp.Rational(random.randint(1, 12), random.randint(1, 5))
        H = sp.Rational(random.randint(-9, 30), 10)
        if H <= -1:
            H = sp.Rational(-1, 2)
        nrm2 = rho_ ** 2          # plays the role of ||x||^2 (the identity is algebraic in this scale)
        al = 1 / (1 + H)
        be = (1 + H) / (1 + H + nrm2)
        for k_ in range(1, m + 1):
            Ek = 0
            Ph = 0
            for aj in a:
                xj = rho_ * aj
                ax2 = sp.expand(xj * sp.conjugate(xj))
                aa2 = sp.expand(aj * sp.conjugate(aj))
                for l_ in range(0, (m - k_) // 2 + 1):
                    gam_ = sp.Rational(factorial(m), factorial(l_) * factorial(l_ + k_) * factorial(m - 2 * l_ - k_))
                    Ek += xj ** k_ * gam_ * ax2 ** l_ * (H + 1 + ax2) ** (m - 2 * l_ - k_)
                    Ph += aj ** k_ * gam_ * al ** l_ * (be * (1 - be)) ** l_ * aa2 ** l_ * (be + (1 - be) * aa2) ** (m - 2 * l_ - k_)
            ok &= sp.expand(Ek - rho_ ** k_ * (1 + H + nrm2) ** (m - k_) * Ph) == 0
check("A10c (EPhi) E_k = ||x||^k (1+H+||x||^2)^{m-k} Phi_k(a;alpha,beta), n<=5, random rational data", ok)

print()
if FAIL:
    print("FAILED:", FAIL)
    sys.exit(1)
print("all exact checks of part a passed")
