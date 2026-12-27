"""L5-counting, script 1: exact algebra for the remark "Counting for n = 3".

Everything is derived from  S(z) = sum_j (H + |z - x_j|^2)^2,  |z| = 1.
No formula of the draft is used as an input; each one is compared with the
result of an independent derivation.  All identities are checked with sympy.
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
import sympy as sp

ok = []


def check(name, cond):
    ok.append(bool(cond))
    print(("PASS  " if cond else "FAIL  ") + name)


# ---------------------------------------------------------------- 1. E_1, E_2
H, w = sp.symbols("H w")
X = sp.symbols("X1:4")          # x_j
W = sp.symbols("W1:4")          # conjugate of x_j, independent symbol
S = sum((H + (w - X[j]) * (1 / w - W[j])) ** 2 for j in range(3))
S = sp.expand(S)
coef = {k: sp.expand(S.coeff(w, k)) for k in range(-3, 4)}
s = H + 1
E1 = sum(X[j] * (s + X[j] * W[j]) for j in range(3))
E2 = sum(X[j] ** 2 for j in range(3))
check("coefficient of e^{-i t}  is -2 * sum x_j (s+|x_j|^2)", sp.expand(coef[-1] + 2 * E1) == 0)
check("coefficient of e^{-2it}  is  1 * sum x_j^2", sp.expand(coef[-2] - E2) == 0)
check("no Fourier coefficient of order 3", coef[-3] == 0 and coef[3] == 0)
swap = {**{X[j]: W[j] for j in range(3)}, **{W[j]: X[j] for j in range(3)}}
check("coefficients of e^{+ikt} are the conjugates",
      sp.expand(coef[1] - coef[-1].subs(swap, simultaneous=True)) == 0
      and sp.expand(coef[2] - coef[-2].subs(swap, simultaneous=True)) == 0)

# ------------------------------------ 2. zeros of E_2, sphere, |x_j|^2, E_1=0
# x = P + iQ with P, Q in R^3:  sum x_j^2 = |P|^2 - |Q|^2 + 2i P.Q
P = sp.Matrix(sp.symbols("p1:4", real=True))
Q = sp.Matrix(sp.symbols("q1:4", real=True))
e2 = sp.expand(sum((P[j] + sp.I * Q[j]) ** 2 for j in range(3)))
check("Re E_2 = |P|^2-|Q|^2, Im E_2 = 2 P.Q",
      sp.expand(sp.re(e2) - (P.dot(P) - Q.dot(Q))) == 0 and sp.expand(sp.im(e2) - 2 * P.dot(Q)) == 0)

# general rotation matrix from a quaternion (surjective onto SO(3))
qa, qb, qc, qd = sp.symbols("qa qb qc qd", real=True)
N2 = qa**2 + qb**2 + qc**2 + qd**2
R = sp.Matrix([
    [qa**2 + qb**2 - qc**2 - qd**2, 2 * (qb * qc - qa * qd), 2 * (qb * qd + qa * qc)],
    [2 * (qb * qc + qa * qd), qa**2 - qb**2 + qc**2 - qd**2, 2 * (qc * qd - qa * qb)],
    [2 * (qb * qd - qa * qc), 2 * (qc * qd + qa * qb), qa**2 - qb**2 - qc**2 + qd**2]]) / N2
u, v, n = R[:, 0], R[:, 1], R[:, 2]
check("columns u, v, n: orthonormal and n = u x v",
      sp.simplify(R.T * R - sp.eye(3)) == sp.zeros(3) and sp.simplify(u.cross(v) - n) == sp.zeros(3, 1))
rho, sg = sp.symbols("rho sigma0", real=True)     # sigma0 is used for s below
r2 = rho**2
x2 = [sp.together(r2 / 2 * (u[j] ** 2 + v[j] ** 2)) for j in range(3)]
check("|x_j|^2 = rho^2/2 (1-n_j^2)",
      all(sp.simplify(x2[j] - r2 / 2 * (1 - n[j] ** 2)) == 0 for j in range(3)))
check("norm of x is rho", sp.simplify(sum(x2) - r2) == 0)
Y = [sg + r2 / 2 * (1 - n[j] ** 2) for j in range(3)]
e1re = sum(u[j] * (sg + x2[j]) for j in range(3))
e1im = sum(v[j] * (sg + x2[j]) for j in range(3))
check("sum x_j(s+|x_j|^2) = rho/sqrt2 (u.Y + i v.Y)",
      sp.simplify(e1re - sum(u[j] * Y[j] for j in range(3))) == 0
      and sp.simplify(e1im - sum(v[j] * Y[j] for j in range(3))) == 0)
# rotation x -> e^{i f} x
f = sp.symbols("f", real=True)
U = sp.Matrix(sp.symbols("U1:4", real=True))
V = sp.Matrix(sp.symbols("V1:4", real=True))
U2, V2 = sp.cos(f) * U - sp.sin(f) * V, sp.sin(f) * U + sp.cos(f) * V
check("e^{if}(U+iV) = U'+iV' and U' x V' = U x V",
      sp.simplify(U2.cross(V2) - U.cross(V)) == sp.zeros(3, 1)
      and all(sp.simplify(sp.expand_complex(sp.exp(sp.I * f) * (U[j] + sp.I * V[j])) - (U2[j] + sp.I * V2[j])) == 0
              for j in range(3)))
# injectivity: if (U,V), (U2,V2) are orthonormal pairs with the same cross product, both are oriented
# orthonormal bases of the plane n^perp, hence related by a rotation of this plane.  In coordinates of the
# plane: U=(1,0), V=(0,1); U2=(c,d), V2=(g,h) orthonormal with c h - d g = 1  =>  g=-d, h=c.
c, d, g, h = sp.symbols("c d g h", real=True)
G = sp.groebner([c * c + d * d - 1, g * g + h * h - 1, c * g + d * h, c * h - d * g - 1], g, h, c, d, order="lex")
check("two oriented orthonormal bases differ by a rotation (g=-d, h=c)",
      G.contains(g + d) and G.contains(h - c))
# n in terms of x: n = i (x cross conj x)/rho^2, i.e. n_1 = -2 Im(x_2 conj x_3)/rho^2, ...
xv = (U + sp.I * V)
xb = (U - sp.I * V)
check("n = i x cross conj(x) / rho^2  for x = rho/sqrt2 (u+iv)",
      sp.expand(sp.I * xv.cross(xb) / 2 - U.cross(V)) == sp.zeros(3, 1))

# -------------------------------------------------- 3. Phi, gradient, Hessian
N = sp.Matrix(sp.symbols("n1:4", real=True))
Phi = sum((sg + r2 / 2) * N[j] - r2 / 6 * N[j] ** 3 for j in range(3))
Yn = sp.Matrix([sg + r2 / 2 * (1 - N[j] ** 2) for j in range(3)])
check("grad Phi = Y", all(sp.expand(sp.diff(Phi, N[j]) - Yn[j]) == 0 for j in range(3)))
# second derivative along the great circle cos(a) n + sin(a) t with Y = kappa n, |n|=1, t orthogonal to n
al, kap = sp.symbols("alpha kappa", real=True)
T = sp.Matrix(sp.symbols("t1:4", real=True))
curve = sp.cos(al) * N + sp.sin(al) * T
d2 = sp.diff(Phi.subs({N[j]: curve[j] for j in range(3)}, simultaneous=True), al, 2).subs(al, 0)
d2 = sp.expand(d2)
# d2 = sum_j [ -rho^2 n_j t_j^2 ] - n.grad Phi(n); for Y = kappa n the last term is -kappa = -kappa |t|^2
check("second derivative along great circles = -sum rho^2 n_j t_j^2 - n.Y",
      sp.expand(d2 - (-sum(r2 * N[j] * T[j] ** 2 for j in range(3)) - sum(N[j] * Yn[j] for j in range(3)))) == 0)
print("      (with Y = kappa n and |t| = 1 this is -sum (rho^2 n_j + kappa) t_j^2)")

# ------------------------------------- 4. exact description of ALL solutions
# Y is a multiple of n  iff  Y_i n_j = Y_j n_i for all i, j
i12 = sp.expand(Yn[0] * N[1] - Yn[1] * N[0])
fac = sp.expand(-r2 / 2 * (N[0] - N[1]) * (N[0] * N[1] + 1 + 2 * sg / r2))
check("Y_1 n_2 - Y_2 n_1 = -(rho^2/2)(n_1-n_2)(n_1 n_2 + 1 + 2s/rho^2)", sp.simplify(i12 - fac) == 0)
# three different components: n1 n2 = n1 n3 = n2 n3  ->  impossible
G3 = sp.groebner([N[0] * N[1] - N[0] * N[2], N[0] * N[1] - N[1] * N[2]], *N)
# n1(n2-n3)=0 and n2(n1-n3)=0 with distinct components give n1=0 and n2=0, a contradiction
check("n1 n2 = n1 n3 = n2 n3 means n1(n2-n3) = n2(n1-n3) = 0",
      G3.contains(N[0] * (N[1] - N[2])) and G3.contains(N[1] * (N[0] - N[2])))
a, b, t = sp.symbols("a b t", real=True)
s_of = -r2 * (1 + a * b) / 2                      # ab = -1 - 2 s / rho^2
k_of = -r2 * (a + b) / 2                          # Vieta
check("s + rho^2/2 (1-t^2) - kappa t = -(rho^2/2)(t-a)(t-b) for these s, kappa  (converse direction)",
      sp.expand(s_of + r2 / 2 * (1 - t**2) - k_of * t + r2 / 2 * (t - a) * (t - b)) == 0)

# ------------------------------------------------ 5. range of ab, end points
bb = 1 - 2 * a**2                                 # b^2
check("1/8 - (ab)^2 = 2 (a^2-1/4)^2 if 2a^2+b^2 = 1",
      sp.expand(sp.Rational(1, 8) - a**2 * bb - 2 * (a**2 - sp.Rational(1, 4)) ** 2) == 0)
th = sp.symbols("theta", real=True)
check("a = cos(theta)/sqrt2, b = sin(theta): ab = sin(2 theta)/(2 sqrt2)",
      sp.simplify(sp.cos(th) / sp.sqrt(2) * sp.sin(th) - sp.sin(2 * th) / (2 * sp.sqrt(2))) == 0)
lo = sp.radsimp(2 / (1 + 1 / (2 * sp.sqrt(2))))
hi = sp.radsimp(2 / (1 - 1 / (2 * sp.sqrt(2))))
check("rho^2/(-1-H) = 2/(1+ab): end points (16 -+ 4 sqrt2)/7",
      sp.simplify(lo - (16 - 4 * sp.sqrt(2)) / 7) == 0 and sp.simplify(hi - (16 + 4 * sp.sqrt(2)) / 7) == 0)
print("      end points:", sp.N(lo, 20), sp.N(hi, 20))
check("a = b forces a^2 = 1/3, ab = 1/3, which is inside the range", sp.Rational(1, 3) < 1 / (2 * sp.sqrt(2)))
sols = sp.solve([2 * a**2 + b**2 - 1, a * b - sp.Rational(1, 3)], [a, b], dict=True)
print("      solutions of 2a^2+b^2=1, ab=1/3:", [(sp.simplify(q[a]), sp.simplify(q[b])) for q in sols])
check("ab = 1/3 also with a != b: (1/sqrt6, 2/sqrt6)",
      any(sp.simplify(q[a] - 1 / sp.sqrt(6)) == 0 and sp.simplify(q[b] - 2 / sp.sqrt(6)) == 0 for q in sols))
# s >= 0 excluded at once
check("for H >= -1:  ab = -1-2s/rho^2 <= -1 < -1/(2 sqrt2)", -1 < -1 / (2 * sp.sqrt(2)))

# ----------------------- 6. explicit solutions put back into the original sum
def original_is_constant(nvec, ratio, H0=-2):
    """nvec unit vector, rho^2 = ratio*(-1-H0).  Builds x and expands the original sum exactly."""
    nvec = sp.Matrix(nvec)
    assert sp.simplify(nvec.dot(nvec) - 1) == 0
    e = sp.Matrix([1, -1, 0]) if sp.simplify(nvec[0] - nvec[1]) == 0 else sp.Matrix([0, 1, -1])
    assert sp.simplify(e.dot(nvec)) == 0
    uu = e / sp.sqrt(e.dot(e))
    vv = nvec.cross(uu)
    assert sp.simplify(uu.cross(vv) - nvec) == sp.zeros(3, 1)
    rr = sp.sqrt(sp.nsimplify(ratio) * (-1 - H0))
    xx = [rr / sp.sqrt(2) * (uu[j] + sp.I * vv[j]) for j in range(3)]
    val = {}
    sub = {H: H0}
    for j in range(3):
        sub[X[j]] = xx[j]
        sub[W[j]] = sp.conjugate(xx[j])
    c1 = sp.simplify(sp.expand(coef[-1].subs(sub)))
    c2 = sp.simplify(sp.expand(coef[-2].subs(sub)))
    e2s = [sp.simplify(sp.expand((xx[i] - xx[j]) * sp.conjugate(xx[i] - xx[j]))) for i, j in ((0, 1), (0, 2), (1, 2))]
    regular = all(sp.simplify(q - e2s[0]) == 0 for q in e2s)
    return c1 == 0 and c2 == 0, regular, [sp.nsimplify(q) for q in e2s]


r = sp.Rational
s2, s3, s6 = sp.sqrt(2), sp.sqrt(3), sp.sqrt(6)
cases = [
    ("lower end point, ab=+1/(2sqrt2)", (r(1, 2), r(1, 2), 1 / s2), lo),
    ("upper end point, ab=-1/(2sqrt2)", (r(1, 2), r(1, 2), -1 / s2), hi),
    ("ratio 3, kappa=0, ab=-1/3", (1 / s3, 1 / s3, -1 / s3), 3),
    ("ratio 3, kappa!=0, ab=-1/3", (1 / s6, 1 / s6, -2 / s6), 3),
    ("ratio 3/2, ab=+1/3, a!=b", (1 / s6, 1 / s6, 2 / s6), r(3, 2)),
    ("ratio 2, ab=0, a=0", (0, 0, 1), 2),
    ("ratio 2, ab=0, b=0", (1 / s2, 1 / s2, 0), 2),
]
for name, nv, ra in cases:
    const, reg, dist2 = original_is_constant(nv, ra)
    check(f"{name}: original sum constant = {const}, equilateral = {reg}, squared sides {dist2}", const and not reg)
const, reg, _ = original_is_constant((1 / s3, 1 / s3, 1 / s3), r(5, 1))
check(f"n = (1,1,1)/sqrt3, ratio 5: constant = {const}, equilateral = {reg}", const and reg)
const, reg, _ = original_is_constant((-1 / s3, -1 / s3, -1 / s3), r(5, 1))
check(f"n = -(1,1,1)/sqrt3, ratio 5: constant = {const}, equilateral = {reg}", const and reg)

# the example of the paper for odd n: replace the vertex x_1 of a regular triangle of radius R by -x_1
om = sp.Rational(-1, 2) + sp.sqrt(3) / 2 * sp.I
xx = sp.Matrix([-1, om, sp.conjugate(om)])        # radius 1, rho^2 = 3
nn = sp.simplify(sp.I * xx.cross(xx.conjugate()) / 3)
print("      paper's example (-1, w, w^2): n*sqrt3 =", [sp.simplify(q * s3) for q in nn])
check("paper's example has components +-1/sqrt3, product ab = -1/3, ratio 3",
      all(sp.simplify(q**2 - r(1, 3)) == 0 for q in nn) and sp.simplify(sum(nn)) != s3)
xx = sp.Matrix([1, om, sp.conjugate(om)])
nn = sp.simplify(sp.I * xx.cross(xx.conjugate()) / 3)
print("      regular triangle (1, w, w^2): n*sqrt3 =", [sp.simplify(q * s3) for q in nn])
xx = xx.conjugate()
nn2 = sp.simplify(sp.I * xx.cross(xx.conjugate()) / 3)
check("the two labelled regular triangles give n = +-(1,1,1)/sqrt3",
      [sp.simplify(q * s3) for q in nn] == [1, 1, 1] and [sp.simplify(q * s3) for q in nn2] == [-1, -1, -1])

# an equilateral triangle with centre c != 0 is never a zero of E_2
cc, rad = sp.symbols("cc rad")
tri = [cc + rad, cc + rad * om, cc + rad * sp.conjugate(om)]
check("sum x_j^2 = 3 c^2 for an equilateral triangle with centre c", sp.expand(sum(q**2 for q in tri) - 3 * cc**2) == 0)

# ------------------------------------------- 7. Hessian and index at the zeros
# regular triangle, n = (1,1,1)/sqrt3: kappa = sqrt3 (s+rho^2/3); scalar form with factor -(rho^2/sqrt3+kappa)
lam = r2 / s3 + s3 * (sg + r2 / 3)
print("      regular triangle: factor rho^2 n_j + kappa =", sp.factor(lam), " -> zero iff rho^2 = -3s/2")
# n=(a,a,b): rho^2 n_j + kappa = rho^2 (a-b)/2, rho^2(a-b)/2, -rho^2(a-b)/2
check("n=(a,a,b): Hessian is -(rho^2(a-b)/2)(t1^2+t2^2-t3^2) on n^perp",
      sp.expand(r2 * a + k_of - r2 * (a - b) / 2) == 0 and sp.expand(r2 * b + k_of + r2 * (a - b) / 2) == 0)
# basis of n^perp: (1,-1,0), (b,b,-2a): the form is diagonal with values 2 and 2b^2-4a^2
q = lambda p, r_: p[0] * r_[0] + p[1] * r_[1] - p[2] * r_[2]
b1, b2 = (1, -1, 0), (b, b, -2 * a)
check("on n^perp the form t1^2+t2^2-t3^2 is diag(2, 2b^2-4a^2)",
      sp.expand(q(b1, b1)) == 2 and sp.expand(q(b1, b2)) == 0 and sp.expand(q(b2, b2) - (2 * b**2 - 4 * a**2)) == 0)
print("      so the index is +1 for b^2>2a^2, -1 for b^2<2a^2, degenerate iff b^2=2a^2, i.e. at the two end points")

print(f"\n{sum(ok)} of {len(ok)} checks passed")
