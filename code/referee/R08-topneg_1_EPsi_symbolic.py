#!/usr/bin/env python3
"""
Referee R08-topneg, script 1 (EXACT, computer algebra).

Checks, for n = 3, 4, 5 (m = n-1), as identities of rational functions:

 (A) the formula E_k(x;H) = sum_j x_j^k sum_l gamma_{k,l} |x_j|^{2l} (H+1+|x_j|^2)^{m-2l-k}
     against the DEFINITION: (-1)^k E_k is the coefficient of e^{-ik theta} in
     sum_j (H + |e^{i theta} - x_j|^2)^m      (x_j and conj(x_j) are independent symbols);
 (B) the chart of Section 9.6:  D = 1+H+N, beta = (1+H)/D, c = N/D^2, s = c/(1+c)  (N = ||x||^2)
     and the formulas for the inverse  D = (1-beta)/c, N = (1-beta)^2/c, 1+H = beta(1-beta)/c;
 (C) identity (eq:EPsi):  E_k(x;H) = ||x||^k D^{m-k} (1+c)^{l_k} Psi_k(a;beta,s),  a = x/||x||,
     for EVERY k = 1..m (both parities of m-k), in the literal form with N = sum_j x_j conj(x_j);
 (D) c = alpha*beta*(1-beta) with alpha = 1/(1+H) (chart (eq:chart)), identity (eq:EPhi), and
     Psi(a;beta,0) = Phi(a;0,beta);
 (E) the two specialisations used in the proof of Lemma lem:square2:
       beta = 1:  Psi_k = (1-s)^{l_k} sum_j a_j^k sum_l gamma_{k,l} c^l |a_j|^{2l},   c = s/(1-s),
                  and r^k sum_l gamma_{k,l} c^l r^{2l} / r^m = c^{(m-k)/2} g_k(1/(sqrt(c) r));
       s = 1:     Psi_k = gamma_{k,l_k} sum_j a_j^k |a_j|^{2 l_k} (beta+(1-beta)|a_j|^2)^{m-2l_k-k}.

No file is read or written.  Run time: a few seconds.
"""
import sympy as sp
from sympy import Rational as Q

def gamma(m, k, l):
    return sp.factorial(m) / (sp.factorial(l) * sp.factorial(l + k) * sp.factorial(m - 2 * l - k))

def lk(m, k):
    return (m - k) // 2

ok_all = True
def report(name, ok):
    global ok_all
    ok_all = ok_all and bool(ok)
    print(("  PASS  " if ok else "  FAIL  ") + name)

H, z = sp.symbols('H z')

for n in (3, 4, 5):
    m = n - 1
    print(f"n = {n}, m = {m}")
    xs = sp.symbols(f'x1:{n+1}')          # x_j
    ys = sp.symbols(f'y1:{n+1}')          # conj(x_j), independent symbols
    # ---------- (A) definition of E_k as Fourier coefficient ----------
    # |z - x|^2 for |z| = 1 :  (z - x)(1/z - y) = 1 + x y - y z - x / z
    P = sum((H + 1 + xs[j] * ys[j] - ys[j] * z - xs[j] / z) ** m for j in range(n))
    P = sp.expand(P * z ** m)             # polynomial in z, exponent shifted by m
    Pz = sp.Poly(P, z)
    def E_formula(k):
        return sum(xs[j] ** k * sum(gamma(m, k, l) * (xs[j] * ys[j]) ** l * (H + 1 + xs[j] * ys[j]) ** (m - 2 * l - k)
                                    for l in range(lk(m, k) + 1)) for j in range(n))
    okA = True
    for k in range(1, m + 1):
        coeff = Pz.coeff_monomial(z ** (m - k))        # coefficient of z^{-k} in the original sum
        okA = okA and sp.expand(coeff - (-1) ** k * E_formula(k)) == 0
    report("(A) (-1)^k E_k = coefficient of e^{-ik theta}, formula with gamma_{k,l}, all k", okA)
    # degree at most m: no coefficients beyond |k| <= m by construction; constant iff E_1..E_m = 0
    # (coefficients of z^{+k} are the same expressions with x and y interchanged)
    okA2 = True
    for k in range(1, m + 1):
        coeff_plus = Pz.coeff_monomial(z ** (m + k))
        swapped = E_formula(k).xreplace({**{xs[j]: ys[j] for j in range(n)}, **{ys[j]: xs[j] for j in range(n)}})
        okA2 = okA2 and sp.expand(coeff_plus - (-1) ** k * swapped) == 0
    report("(A') coefficient of e^{+ik theta} is the conjugate expression", okA2)

    # ---------- (B) chart and inverse ----------
    N = sp.Symbol('N', positive=True)     # ||x||^2
    D = 1 + H + N
    beta = (1 + H) / D
    c = N / D ** 2
    s = c / (1 + c)
    okB = (sp.simplify(D - (1 - beta) / c) == 0 and sp.simplify(N - (1 - beta) ** 2 / c) == 0
           and sp.simplify((1 + H) - beta * (1 - beta) / c) == 0 and sp.simplify(c - s / (1 - s)) == 0)
    report("(B) inverse formulas D=(1-beta)/c, ||x||^2=(1-beta)^2/c, 1+H=beta(1-beta)/c, c=s/(1-s)", okB)
    # the other direction: start from (beta, c) and recompute beta, c
    b_, c_ = sp.symbols('b_ c_', positive=True)
    D2 = (1 - b_) / c_; N2 = (1 - b_) ** 2 / c_; H2 = b_ * (1 - b_) / c_ - 1
    okB2 = (sp.simplify(1 + H2 + N2 - D2) == 0 and sp.simplify((1 + H2) / D2 - b_) == 0
            and sp.simplify(N2 / D2 ** 2 - c_) == 0)
    report("(B') (beta,c) -> (||x||^2,H) -> (beta,c) is the identity", okB2)

    # ---------- (C) eq:EPsi, literal: N = sum x_j y_j ----------
    Nlit = sum(xs[j] * ys[j] for j in range(n))
    Dl = 1 + H + Nlit
    betal = (1 + H) / Dl
    cl = Nlit / Dl ** 2
    sl = cl / (1 + cl)
    okC = True
    for k in range(1, m + 1):
        L = lk(m, k)
        # ||x||^k Psi_k(a) with a_j = x_j/||x||:  a_j^k ||x||^k = x_j^k,  |a_j|^2 = x_j y_j / N
        normk_Psi = sum(xs[j] ** k * sum(gamma(m, k, l) * sl ** l * (1 - sl) ** (L - l) * (xs[j] * ys[j] / Nlit) ** l
                                         * (betal + (1 - betal) * xs[j] * ys[j] / Nlit) ** (m - 2 * l - k)
                                         for l in range(L + 1)) for j in range(n))
        rhs = Dl ** (m - k) * (1 + cl) ** L * normk_Psi
        diff = sp.cancel(sp.together(E_formula(k) - rhs))
        okC = okC and diff == 0
    report("(C) eq:EPsi  E_k = ||x||^k D^{m-k} (1+c)^{l_k} Psi_k(a;beta,s), every k, N = sum x_j conj(x_j)", okC)
    # negative control: the same test must FAIL if the exponent of (1+c) is changed to l_k + 1
    ctrl = True
    for k in range(1, m + 1):
        L = lk(m, k)
        normk_Psi = sum(xs[j] ** k * sum(gamma(m, k, l) * sl ** l * (1 - sl) ** (L - l) * (xs[j] * ys[j] / Nlit) ** l
                                         * (betal + (1 - betal) * xs[j] * ys[j] / Nlit) ** (m - 2 * l - k)
                                         for l in range(L + 1)) for j in range(n))
        wrong = Dl ** (m - k) * (1 + cl) ** (L + 1) * normk_Psi
        ctrl = ctrl and sp.cancel(sp.together(E_formula(k) - wrong)) != 0
    report("(C-control) the test detects a wrong exponent l_k + 1 (so it is not vacuous)", ctrl)

    # ---------- (D) relation to the chart (alpha, beta) of Section 8 ----------
    alpha = 1 / (1 + H)
    okD1 = sp.simplify(alpha * betal * (1 - betal) - cl) == 0
    report("(D) c = alpha beta (1-beta)", okD1)
    okD2 = True
    for k in range(1, m + 1):
        L = lk(m, k)
        normk_Phi = sum(xs[j] ** k * sum(gamma(m, k, l) * alpha ** l * (betal * (1 - betal)) ** l * (xs[j] * ys[j] / Nlit) ** l
                                         * (betal + (1 - betal) * xs[j] * ys[j] / Nlit) ** (m - 2 * l - k)
                                         for l in range(L + 1)) for j in range(n))
        okD2 = okD2 and sp.cancel(sp.together(E_formula(k) - Dl ** (m - k) * normk_Phi)) == 0
    report("(D') eq:EPhi  E_k = ||x||^k (1+H+||x||^2)^{m-k} Phi_k(a;alpha,beta), every k", okD2)

    # Psi and Phi as polynomials in a_j, conj(a_j)=b_j, parameters
    a_ = sp.symbols(f'a1:{n+1}'); b2 = sp.symbols(f'b1:{n+1}')
    be, ss, al, cc, r = sp.symbols('beta s alpha c r', positive=True)
    def Psi(k, be, ss):
        L = lk(m, k)
        return sum(a_[j] ** k * sum(gamma(m, k, l) * ss ** l * (1 - ss) ** (L - l) * (a_[j] * b2[j]) ** l
                                    * (be + (1 - be) * a_[j] * b2[j]) ** (m - 2 * l - k) for l in range(L + 1))
                   for j in range(n))
    def Phi(k, al, be):
        L = lk(m, k)
        return sum(a_[j] ** k * sum(gamma(m, k, l) * al ** l * (be * (1 - be)) ** l * (a_[j] * b2[j]) ** l
                                    * (be + (1 - be) * a_[j] * b2[j]) ** (m - 2 * l - k) for l in range(L + 1))
                   for j in range(n))
    okD3 = all(sp.expand(Psi(k, be, sp.Integer(0)) - Phi(k, sp.Integer(0), be)) == 0 for k in range(1, m + 1))
    report("(D'') Psi(a;beta,0) = Phi(a;0,beta)", okD3)
    okD4 = all(sp.cancel(sp.together(Phi(k, al, be) - (1 + al * be * (1 - be)) ** lk(m, k)
                                     * Psi(k, be, al * be * (1 - be) / (1 + al * be * (1 - be))))) == 0
               for k in range(1, m + 1))
    report("(D''') Phi_k(a;alpha,beta) = (1+c)^{l_k} Psi_k(a;beta,c/(1+c)), c = alpha beta (1-beta)", okD4)

    # ---------- (E) the two new boundary pieces ----------
    okE1 = True
    for k in range(1, m + 1):
        L = lk(m, k)
        lhs = Psi(k, sp.Integer(1), cc / (1 + cc))
        rhs = (1 - cc / (1 + cc)) ** L * sum(a_[j] ** k * sum(gamma(m, k, l) * cc ** l * (a_[j] * b2[j]) ** l
                                                               for l in range(L + 1)) for j in range(n))
        okE1 = okE1 and sp.cancel(sp.together(lhs - rhs)) == 0
    report("(E) beta=1: Psi_k = (1-s)^{l_k} sum_j a_j^k sum_l gamma c^l |a_j|^{2l}", okE1)
    # g_k(C) = coefficient of w^k in (C + w + 1/w)^m
    Cs, w = sp.symbols('C w', positive=True)
    G = sp.Poly(sp.expand((Cs + w + 1 / w) ** m * w ** m), w)
    okE2 = True
    for k in range(0, m + 1):
        gk = G.coeff_monomial(w ** (m + k))
        gk_formula = sum(gamma(m, k, l) * Cs ** (m - 2 * l - k) for l in range(lk(m, k) + 1))
        okE2 = okE2 and sp.expand(gk - gk_formula) == 0
        if k >= 1:
            fk = r ** k * sum(gamma(m, k, l) * cc ** l * r ** (2 * l) for l in range(lk(m, k) + 1))
            q = sp.simplify(fk / r ** m - cc ** Q(m - k, 2) * gk.subs(Cs, 1 / (sp.sqrt(cc) * r)))
            okE2 = okE2 and q == 0
    report("(E') g_k = coeff of w^k in (C+w+1/w)^m;  f_k(r)/r^m = c^{(m-k)/2} g_k(1/(sqrt(c) r))", okE2)
    okE3 = True
    for k in range(1, m + 1):
        L = lk(m, k)
        rhs = gamma(m, k, L) * sum(a_[j] ** k * (a_[j] * b2[j]) ** L * (be + (1 - be) * a_[j] * b2[j]) ** (m - 2 * L - k)
                                   for j in range(n))
        okE3 = okE3 and sp.expand(Psi(k, be, sp.Integer(1)) - rhs) == 0
        okE3 = okE3 and (m - 2 * L - k == (m - k) % 2)
    report("(E'') s=1: Psi_k = gamma_{k,l_k} sum_j a_j^k |a_j|^{2l_k} (beta+(1-beta)|a_j|^2)^{(m-k) mod 2}", okE3)
    # H = -1 (beta = 0): E_k(x;-1) = ||x||^k D^{m-k} (1+c)^{l_k} Psi_k(a;0,s) with D = N, c = 1/N
    okE4 = True
    for k in range(1, m + 1):
        L = lk(m, k)
        Em1 = E_formula(k).subs(H, -1)
        c1 = 1 / Nlit; s1 = c1 / (1 + c1)
        nk = sum(xs[j] ** k * sum(gamma(m, k, l) * s1 ** l * (1 - s1) ** (L - l) * (xs[j] * ys[j] / Nlit) ** l
                                   * (xs[j] * ys[j] / Nlit) ** (m - 2 * l - k) for l in range(L + 1)) for j in range(n))
        okE4 = okE4 and sp.cancel(sp.together(Em1 - Nlit ** (m - k) * (1 + c1) ** L * nk)) == 0
    report("(E''') eq:EPsi at H = -1 (beta = 0, D = ||x||^2, c = 1/||x||^2)", okE4)

print("ALL PASS" if ok_all else "SOME CHECK FAILED")
