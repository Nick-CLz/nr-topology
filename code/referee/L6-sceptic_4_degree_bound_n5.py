# L6-sceptic, script 4: with the degree bound deg g_k <= n-1-k (which holds for E_k(.;H)) part (ii) of
# Theorem thm:limits is FALSE for n = 5: every zero is a regular 5-gon.
# Reason (criterion of the paper, Proposition prop:criterion, weight w(r)=r^m, m=n-1):
#   f_k(r)/r^m = sum_l c_{k,l} r^{k+2l-m}, exponents in [-(m-k), m-k], so |L_k| <= (m-k) l,  l=|log(r/s)|,
#   V = cosh(m l) + 2 sum c_k cosh(L_k) cos(k th)
#     >= F_n(th) + (cosh(ml)-1) - 2 sum_{k<m} c_k (cosh((m-k) l)-1) a_k,   a_k = max(0,-cos k th).
# Exact check for n = 5 with t = cosh l - 1 > 0.
import sympy as sp, itertools
t, x = sp.symbols('t x', real=True)
Y = 1 + t
Ch = lambda j: sp.expand(sp.chebyshevt(j, Y) - 1)            # cosh(j l) - 1
n = 5; m = 4
c = {k: sp.Rational(n-k, n) for k in range(1, n)}
lead = sp.expand(Ch(m)/t)
q = {k: sp.expand(2*c[k]*Ch(m-k)/t) for k in range(1, m)}
print("(cosh 4l -1)/t =", lead); print("2c_k (cosh((4-k)l)-1)/t =", q)
# G(t) = lead - a1 q1 - a2 q2 - a3 q3, coefficientwise:
#   t^3: 8;  t^2: 32-32/5 a1;  t^1: 40-96/5 a1-12/5 a2;  t^0: 16-72/5 a1-24/5 a2-4/5 a3
# if cos 2th >= 0 then a2=0 and the constant term is >= 16-72/5-4/5 = 4/5;
# if cos 2th < 0 then |cos th| < 1/sqrt2, a1 < 1/sqrt2, and it is >= 16-72/(5 sqrt2)-24/5-4/5 > 0.
c0a = sp.Rational(16) - sp.Rational(72, 5) - sp.Rational(4, 5)
c0b = 16 - sp.Rational(72, 5)/sp.sqrt(2) - sp.Rational(24, 5) - sp.Rational(4, 5)
print("constant term lower bounds:", c0a, " and ", c0b, "=", sp.N(c0b), "> 0:", bool(c0a > 0) and bool(c0b > 0))
print("t^1 lower bound:", 40 - sp.Rational(96, 5) - sp.Rational(12, 5), "  t^2 lower bound:", 32 - sp.Rational(32, 5))
# independent check: V is affine in lam_k = cosh L_k in [1, cosh((m-k)l)]; at each of the 8 vertices V is a polynomial in x=cos th, t.
T = lambda k: sp.chebyshevt(k, x)
ok = True
for ver in itertools.product((0, 1), repeat=3):
    lam = {k: (1 + Ch(m-k)*ver[k-1]) for k in (1, 2, 3)}; lam[4] = 1
    V = sp.expand(1 + Ch(4) + 2*sum(c[k]*lam[k]*T(k) for k in range(1, 5)))
    F5 = sp.expand(1 + 2*sum(c[k]*T(k) for k in range(1, 5)))
    D = sp.Poly(sp.expand((V-F5)/t), t)                       # must be > 0 for t>0, |x|<=1; F5 >= 0 (Fejer)
    # coefficients of t^i as polynomials in x: minimum over [-1,1] computed exactly from critical points
    mins = []
    for co in D.all_coeffs():
        co = sp.Poly(co, x)
        cand = [sp.Integer(-1), sp.Integer(1)] + [r for r in sp.real_roots(co.diff(x)) if -1 <= r <= 1] if co.degree() > 0 else [sp.Integer(0)]
        mins.append(min(sp.N(co.eval(r), 30) for r in cand))
    ok &= all(v > 0 for v in mins); print("vertex", ver, "minima of the coefficients of t^3,t^2,t,1 over |x|<=1:", [round(float(v), 4) for v in mins])
print("n=5: V - F_5 = t*(polynomial in t with positive coefficients) at all vertices:", ok)
print("==> for n=5 and all polynomials g_k != 0 with nonnegative coefficients and deg g_k <= 4-k the zeros are exactly the regular 5-gons")
# for which n does this simple argument work?  value at th=pi for l->0:  m^2 - 2 sum_{k odd} c_k (m-k)^2 (+F_n(pi) for n odd, which is O(1) and does not scale)
for n in range(3, 10):
    m = n-1; print(n, "m^2-2 sum_{k odd} c_k(m-k)^2 =", m**2 - 2*sum(sp.Rational(n-k, n)*(m-k)**2 for k in range(1, n, 2)))
