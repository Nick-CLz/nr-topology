"""A5-chain, part 2: SYMBOLIC (sympy, exact) checks of the hand proofs in referee/A5-chain.md.

 (1) Two-sided estimate for the mapped radii, as an identity.  With t = log(r/s), Y = Y(r), Y' = Y(s) >= 0,
     2cosh Y(r) = (H+1+r^2)/r:
            (cosh t - cosh(Y-Y')) (cosh(Y+Y') - cosh t) = H sinh^2 t .
     Hence |Y-Y'| <= |t| <= Y+Y' for H >= 0 (in particular the Lipschitz inequality), for all r, s > 0.
 (2) The form with the addition theorem: cosh(Y(v)+u-v) - a cosh u = (sinh Y(v) - a sinh v) sinh(u-v), a = sqrt(H+1),
     and sinh^2 Y(v) - a^2 sinh^2 v = H.
 (3) 2(rs)^m [cosh(m t) - cosh(Lambda_0 - m t)] = (f_0(r)-f_0(s)) (r^{2m}/f_0(r) - s^{2m}/f_0(s)).
 (4) n = 2: sum over the single pair = |x_1+x_2|^2, no kernel theorem needed.
 (5) n = 3, core inequality by hand: with C_i = cosh y_i,
        (cosh L_0 - 1)/(cosh L_1 - 1) = 4 C1 C2 (C1+C2)^2 / ((2C1^2+1)(2C2^2+1)) >= 16/9 > 4/3.
 (6) n = 3, independent proof without any kernel (only linear algebra in R^3), valid for all H > -1.
 (7) monotonicity of f_0 and f_0/r^{2m}: derivative numerators have nonnegative coefficients in (r, H), m <= 9.
"""
import time
import sympy as sp

T0 = time.time()
r, s, H = sp.symbols('r s H', positive=True)

# (1) work with sinh Y sinh Y' eliminated:  product = (cosh Y cosh Y' - sinh Y sinh Y' ...) expanded is
#     sinh^2 Y sinh^2 Y' - (cosh Y cosh Y' - cosh t)^2
A = (H + 1 + r**2) / (2 * r)
B = (H + 1 + s**2) / (2 * s)
ct = (r / s + s / r) / 2
expr = (A**2 - 1) * (B**2 - 1) - (A * B - ct)**2 - H * (ct**2 - 1)
assert sp.simplify(sp.together(expr)) == 0
y1, y2, t = sp.symbols('y1 y2 t', real=True)
lhs = (sp.cosh(t) - sp.cosh(y1 - y2)) * (sp.cosh(y1 + y2) - sp.cosh(t))
rhs = sp.sinh(y1)**2 * sp.sinh(y2)**2 - (sp.cosh(y1) * sp.cosh(y2) - sp.cosh(t))**2
assert sp.simplify((lhs - rhs).rewrite(sp.exp).expand()) == 0
print('(1) (cosh t - cosh(Y-Y\'))(cosh(Y+Y\') - cosh t) = H sinh^2 t : identity verified')

# (2)
a, u, v, Yv = sp.symbols('a u v Yv', real=True)
e = sp.cosh(Yv) * sp.cosh(u - v) + sp.sinh(Yv) * sp.sinh(u - v) - a * sp.cosh(u) - (sp.sinh(Yv) - a * sp.sinh(v)) * sp.sinh(u - v)
e = e.subs(sp.cosh(Yv), a * sp.cosh(v))
assert sp.simplify(e.rewrite(sp.exp).expand()) == 0
e2 = (a**2 * sp.cosh(v)**2 - 1) - a**2 * sp.sinh(v)**2 - (a**2 - 1)
assert sp.simplify(e2.rewrite(sp.exp).expand()) == 0
print('(2) addition-theorem form of the Lipschitz inequality: identities verified')

# (3)
R2, S2, f0, g0 = sp.symbols('R2 S2 f0 g0', positive=True)      # R2 = r^{2m}, S2 = s^{2m}, f0 = f_0(r), g0 = f_0(s)
bracket = (R2 + S2) - (R2 * g0 / f0 + S2 * f0 / g0)
assert sp.simplify(bracket - (f0 - g0) * (R2 / f0 - S2 / g0)) == 0
print('(3) bracket identity verified')

# (4)
x1, x2, xx1, xx2 = sp.symbols('x1 x2 xx1 xx2', real=True)
X1, X2 = x1 + sp.I * xx1, x2 + sp.I * xx2
pair = (x1**2 + xx1**2) + (x2**2 + xx2**2) + 2 * (x1 * x2 + xx1 * xx2)     # r^2+s^2+2rs cos(th) = 2rs V for m = 1
assert sp.expand(pair - sp.expand((X1 + X2) * (X1 - 2 * sp.I * xx1 + X2 - 2 * sp.I * xx2))) == 0
print('(4) n=2: the pair term is |x_1+x_2|^2')

# (5)
C1, C2 = sp.symbols('C1 C2', positive=True)
h0 = lambda C: 4 * C**2 + 2
h1 = lambda C: 4 * C
ch = lambda q: (q + 1 / q) / 2
ratio = sp.simplify((ch(h0(C1) / h0(C2)) - 1) / (ch(h1(C1) / h1(C2)) - 1))
assert sp.simplify(ratio - 4 * C1 * C2 * (C1 + C2)**2 / ((2 * C1**2 + 1) * (2 * C2**2 + 1))) == 0
# 2C^2+1 <= 3C^2 for C >= 1 and (C1+C2)^2 >= 4 C1 C2 give ratio >= 16/9.  Exact certificate for ratio - 16/9 >= 0:
p, q = sp.symbols('p q', nonnegative=True)
num = sp.Poly(sp.expand(9 * 4 * C1 * C2 * (C1 + C2)**2 - 16 * (2 * C1**2 + 1) * (2 * C2**2 + 1)).subs({C1: 1 + p + q, C2: 1 + p}), p, q)
assert all(c >= 0 for c in num.coeffs())
print('(5) n=3: (cosh L0-1)/(cosh L1-1) =', ratio, '>= 16/9 on C1>=C2>=1 (nonnegative coefficients), so the core inequality holds')

# (6) a, b in R^3 orthogonal of equal length rho, w orthogonal to both, w_j = H+1+a_j^2+b_j^2.
#     {a/rho, b/rho, (a x b)/rho^2} is an orthonormal basis, so a_j^2+b_j^2 = rho^2 (1 - w_j^2/|w|^2).
#     Check on an exact rational family of orthogonal frames (Euler-Rodrigues), then uniqueness of the positive root.
al, be, ga, de, rho = sp.symbols('al be ga de rho', real=True)
nn = al**2 + be**2 + ga**2 + de**2
Rm = sp.Matrix([[al**2 + be**2 - ga**2 - de**2, 2 * (be * ga - al * de), 2 * (be * de + al * ga)],
                [2 * (be * ga + al * de), al**2 - be**2 + ga**2 - de**2, 2 * (ga * de - al * be)],
                [2 * (be * de - al * ga), 2 * (ga * de + al * be), al**2 - be**2 - ga**2 + de**2]]) / nn
av, bv, wv = rho * Rm[:, 0], rho * Rm[:, 1], Rm[:, 2]
for j in range(3):
    assert sp.simplify(av[j]**2 + bv[j]**2 - rho**2 * (1 - wv[j]**2)) == 0
W, kap, g = sp.symbols('W kappa g', positive=True)       # kappa = rho^2/|w|^2, g = H+1+rho^2 > 0
roots = sp.solve(kap * W**2 + W - g, W)
print('(6) n=3 direct proof: r_j^2 = rho^2(1-w_j^2/|w|^2) verified; positive roots of kappa W^2 + W - g:', roots)
assert len(roots) == 1

# (7)
h = sp.symbols('h', nonnegative=True)   # h = H
for m in range(1, 10):
    f0r = sum(sp.Rational(sp.factorial(m), sp.factorial(b)**2 * sp.factorial(m - 2 * b)) * r**(2 * b) * (h + 1 + r**2)**(m - 2 * b)
              for b in range(m // 2 + 1))
    d1 = sp.Poly(sp.expand(sp.diff(f0r, r)), r, h)
    d2 = sp.Poly(sp.expand(2 * m * f0r - r * sp.diff(f0r, r)), r, h)        # = - r^{2m+1} (f_0/r^{2m})'
    assert all(c > 0 for c in d1.coeffs()) and all(c > 0 for c in d2.coeffs())
print('(7) f_0 strictly increasing and f_0/r^{2m} strictly decreasing: positive coefficients, m = 1..9 (the general proof is termwise)')
print('ALL PASSED  %.1f s' % (time.time() - T0))
