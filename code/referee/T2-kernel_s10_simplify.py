# Verification of the proposed simplifications of the proof of Lemma 9.3.
import sympy as sp, importlib.util
from fractions import Fraction as F
m, R, X, W, xi = sp.symbols('m R kappa W xi', positive=True)
z = lambda e: sp.simplify(sp.together(e))
T = m*(X+R*X)/(m+R*X); k2 = m**2-(R*X**2+2*m*X)               # k^2 by (46)
print("T = m-kappa-k^2/W             :", z(T-(m-X-k2/(m+R*X))))
# T <= mW/(m+W): kappa + k^2/W >= (Delta+k^2)/(m+W) = m^2/(m+W)
k = sp.symbols('k', nonnegative=True)
D = m**2-k**2
print("mW/(m+W)-T = k^2 m/(W(m+W))   :", z(m*W/(m+W)-(m-D/(m+W)-k**2/W)-k**2*m/(W*(m+W))))
print("(m+W)/4-mW/(m+W) = (m-W)^2/(4(m+W)):", z((m+W)/4-m*W/(m+W)-(m-W)**2/(4*(m+W))))
print("lower bound for R(kappa+1/3)  :", z(-(m+W)/4+sp.Rational(4,9)*(W-m)+(2*m-1)/3-((7*W-m)/36-sp.Rational(1,3))))
print("lower bound for R(4kappa/3)   :", z(sp.Rational(7,9)*(4*m-4)-sp.Rational(8,9)*m*X-sp.Rational(4,3)*(m-X)-(sp.Rational(4,9)*(4*m-7)-sp.Rational(4,9)*(2*m-3)*X)),
      " at kappa=1:", sp.factor(sp.Rational(4,9)*(4*m-7)-sp.Rational(4,9)*(2*m-3)))
print("lower bound for R(kappa+1)    :", z(-(m-X)+2*R*X+2*m-1-(m-1+X+2*R*X)))
# induction (ii) from m=1 with r_1=2, r_2=3/2, r_m=(2m-2)/(2m-3) for m>=3
def step(mm, r, rnext):      # rnext*(2m+1-r xi)-(2m+2-(m+1)/m xi) as function of xi on [0,m/2]
    e = sp.expand(rnext*(2*mm+1-r*xi)-(2*mm+2-sp.Rational(mm+1, mm)*xi)); return e, e.subs(xi, 0), e.subs(xi, sp.Rational(mm, 2))
print("step 1->2:", step(1, 2, sp.Rational(3,2)))
print("step 2->3:", step(2, sp.Rational(3,2), sp.Rational(4,3)))
print("steps m->m+1, 3<=m<=400, end point values >=0:", all(min(step(mm, sp.Rational(2*mm-2, 2*mm-3), sp.Rational(2*mm, 2*mm-1))[1:]) >= 0 for mm in range(3, 401)))
sp_ = importlib.util.spec_from_file_location("s2", "code/referee/T2-kernel_s2_exact_lemma.py")
s2 = importlib.util.module_from_spec(sp_); sp_.loader.exec_module(s2)
for (mm, r) in [(1, F(2)), (2, F(3, 2)), (3, F(4, 3))]:
    for kk in range(mm):
        G = s2.Gpoly(mm, kk); A, _ = s2.q_poly(mm, kk, G, 0); U, _ = s2.q_poly(mm, kk, G, 0, r)
        print("  m=%d k=%d: kappa<=beta on [2,4]: %s ; beta<=%s kappa: %s" % (mm, kk, s2.nonneg(A, 4, 16), r, s2.nonneg(s2.neg(U), 4, 16)))
