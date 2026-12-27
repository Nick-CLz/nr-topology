# L6-sceptic, script 1: does E_k(.;H), H >= -1, belong to the class of Theorem thm:limits, with the
# degree and sign properties claimed in Part A of the draft?   (exact arithmetic, sympy)
#
# E_k is defined by: (-1)^k E_k(x;H) = coefficient of e^{-ik t} in sum_j (H + |e^{it}-x_j|^2)^(n-1).
# For one point x = r e^{i th}:  H+|e^{it}-x|^2 = h + r^2 - r(w + 1/w),  w = e^{i(t-th)},  h = H+1.
# So the coefficient of w^{-k} is computed from the Laurent polynomial, without using the paper's formula.
import sympy as sp

h, tau, r, w = sp.symbols('h tau r w', nonnegative=True)
allok = True
for n in range(2, 11):
    m = n - 1
    lau = sp.expand((h + r**2 - r*(w + 1/w))**m)
    for k in range(1, m + 1):
        ck = sp.expand((-1)**k * lau.coeff(w, -k))            # = r^k * G_k(r^2)
        Gk = sp.expand(sp.powsimp(sp.expand(ck / r**k)))
        P = sp.Poly(Gk, r)
        # only even powers of r
        assert all(mon[0] % 2 == 0 for mon in P.monoms()), (n, k)
        G = sum(c * tau**(mon[0]//2) for mon, c in zip(P.monoms(), P.coeffs()))
        PG = sp.Poly(sp.expand(G), tau)
        deg = PG.degree()
        # every coefficient of tau^i is a polynomial in h = H+1 with nonnegative coefficients
        nonneg = all(c2 >= 0 for c in PG.all_coeffs() for c2 in sp.Poly(c, h).all_coeffs())
        lead = PG.LC()
        G0 = sp.expand(G).subs(tau, 0)
        G0ok = sp.simplify(G0 - sp.binomial(m, k) * h**(m - k)) == 0
        # H = -1 (h = 0)
        Gh0 = sp.Poly(sp.expand(G).subs(h, 0), tau)
        pos_h0 = all(c >= 0 for c in Gh0.all_coeffs()) and any(c > 0 for c in Gh0.all_coeffs())
        g0h0 = Gh0.eval(0)
        # palindromic property: tau^(m-k) G_k(h^2/tau) = h^(m-k) G_k(tau)
        pal = sp.expand(sp.expand(tau**(m-k) * G.subs(tau, h**2/tau)) - sp.expand(h**(m-k)*G)) == 0 if m > k else True
        ok = (deg == m - k) and nonneg and (lead == sp.binomial(m, k)) and G0ok and pos_h0 and \
             (g0h0 == (1 if k == m else 0)) and pal
        allok &= bool(ok)
        if n <= 5:
            print(f"n={n} k={k}: G_k(tau) = {sp.factor(G) if k<m else G},  deg={deg}, G_k(0)={G0}, at H=-1: {Gh0.as_expr()}")
print("n=2..10: degree exactly n-1-k, coefficients in tau are polynomials in H+1 with nonnegative coefficients,")
print("leading coefficient binom(n-1,k), G_k(0)=binom(n-1,k)(H+1)^(n-1-k), palindromic; all true:", allok)

# H < -1: membership fails already for k = n-2 (G = (n-1)(H+1+tau) is negative for small tau)
for n in range(3, 7):
    m = n - 1; k = m - 1
    lau = sp.expand((h + r**2 - r*(w + 1/w))**m)
    ck = sp.expand((-1)**k * lau.coeff(w, -k) / r**k)
    print(f"n={n}, k=n-2: G_k = {sp.factor(ck.subs(r, sp.sqrt(tau)))}  -> negative near tau=0 if H<-1")
