"""L5-counting, script 3: exact description and exact count of the solutions for n = 3,
without the vectors u, v and without the function Phi of the draft.

(a) A polynomial certificate in the variables X_j = x_j, W_j = conj(x_j):  with M = X x W and
    R = rho^2, every solution satisfies (M_i-M_j)(M_i M_j - R^2 - 2 s R) = 0 for all i, j, and
    conversely these equations imply E_1 = 0.  Since n = i M / R, this is
    (n_i-n_j)(n_i n_j + 1 + 2s/rho^2) = 0.
(b) An exact count.  The conic sum x_j^2 = 0 is parametrised by t in C u {infinity},
    x = (1-t^2, i(1+t^2), 2t).  On it E_1 = 0 becomes two real polynomial equations of degree 6
    with rational coefficients in (Re t, Im t).  The number of real solutions is counted with a
    resultant after a generic shear, and Sturm sequences.
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
import time
import sympy as sp

t0 = time.time()
ok = []


def check(name, cond):
    ok.append(bool(cond))
    print(("PASS  " if cond else "FAIL  ") + name)


# ------------------------------------------------------------------ (a)
X = sp.Matrix(sp.symbols("X1:4"))
W = sp.Matrix(sp.symbols("W1:4"))
s, R = sp.symbols("s R")
M = X.cross(W)
D = sp.Matrix([s + X[j] * W[j] for j in range(3)])
E1, E1c = D.dot(X), D.dot(W)
A2, B2, C = X.dot(X), W.dot(W), X.dot(W) - R      # the equations E_2 = 0, conj, norm
# D x M = X (D.W) - W (D.X)
check("D x (X x W) = X conj(E_1) - W E_1", sp.expand(D.cross(M) - (X * E1c - W * E1)) == sp.zeros(3, 1))
# M_j^2 = (A2 - X_j^2)(B2 - W_j^2) - (C + R - X_j W_j)^2, which is 2 R X_j W_j - R^2 if A2 = B2 = C = 0
check("M_j^2 = 2 R |x_j|^2 - R^2 on E_2 = 0, |x|^2 = R",
      all(sp.expand(M[j] ** 2 - ((A2 - X[j] ** 2) * (B2 - W[j] ** 2) - (C + R - X[j] * W[j]) ** 2)) == 0 for j in range(3)))
m = sp.symbols("m1:4")
Dm = [s + (m[j] ** 2 + R**2) / (2 * R) for j in range(3)]     # D_j expressed by M_j
check("2R (D_1 M_2 - D_2 M_1) = (M_1-M_2)(M_1 M_2 - R^2 - 2 s R)",
      sp.expand(2 * R * (Dm[0] * m[1] - Dm[1] * m[0]) - (m[0] - m[1]) * (m[0] * m[1] - R**2 - 2 * s * R)) == 0)
check("M.X = M.W = 0 and M.M = A2 B2 - (X.W)^2 (so M != 0 and D parallel to M implies E_1 = 0)",
      sp.expand(M.dot(X)) == 0 and sp.expand(M.dot(W)) == 0 and sp.expand(M.dot(M) - (A2 * B2 - X.dot(W) ** 2)) == 0)
print("      Consequence for s >= 0: |n_i n_j| <= 1/2 < 1 <= 1+2s/rho^2, hence n_1 = n_2 = n_3: only regular triangles.")

# ------------------------------------------------------------------ (b)
u, v, lam, U = sp.symbols("u v lam U", real=True)


def equations(s0, R0):
    t = u + sp.I * v
    tb = u - sp.I * v
    x = [1 - t**2, sp.I * (1 + t**2), 2 * t]
    xb = [1 - tb**2, -sp.I * (1 + tb**2), 2 * tb]
    nn = 2 * (1 + u**2 + v**2) ** 2                  # |x|^2
    assert sp.expand(sum(x[j] * xb[j] for j in range(3)) - nn) == 0
    assert sp.expand(sum(q**2 for q in x)) == 0
    e = sp.expand(sum(x[j] * (s0 * nn + R0 * x[j] * xb[j]) for j in range(3)))
    F, G = e.as_real_imag()
    return sp.Poly(sp.expand(F), u, v, domain="QQ"), sp.Poly(sp.expand(G), u, v, domain="QQ")


def count(s0, R0, shear=sp.Rational(3, 7)):
    """(number of distinct real solutions t in C, number of distinct complex solutions)"""
    F, G = equations(s0, R0)
    F1 = sp.Poly(sp.expand(F.as_expr().subs(u, U - shear * v)), v, U, domain="QQ")
    G1 = sp.Poly(sp.expand(G.as_expr().subs(u, U - shear * v)), v, U, domain="QQ")
    # the leading coefficient in v of one of them must be a nonzero constant: no extraneous roots
    lead = [sp.Poly(q.as_expr(), v).LC() for q in (F1, G1)]
    assert any(sp.simplify(c).is_number and c != 0 for c in lead), lead
    r = sp.Poly(sp.resultant(F1.as_expr(), G1.as_expr(), v), U, domain="QQ")
    assert not r.is_zero
    sq = r.quo(r.gcd(r.diff(U)))
    return sq.count_roots(), sq.degree()


print("--- exact number of solutions modulo rotation (finite t; t = infinity is a solution only for ratio 2)")
rat = sp.Rational
tests = [  # s = H+1, rho^2, predicted number of solutions modulo rotation
    (rat(0), rat(1), 2),            # H = -1
    (rat(1, 100), rat(1), 2),
    (rat(1), rat(1), 2),            # H = 0, inside
    (rat(1), rat(7), 2),            # H = 0
    (rat(5), rat(1, 3), 2),
    (rat(-1), rat(1), 2),           # ratio 1
    (rat(-1), rat(147, 100), 2),    # just below 1.47759...
    (rat(-1), rat(148, 100), 14),   # just above
    (rat(-1), rat(3, 2), 8),        # ab = 1/3
    (rat(-1), rat(16, 10), 14),
    (rat(-1), rat(2), 14),          # ab = 0; one solution at t = infinity
    (rat(-1), rat(3), 14),          # Theorem thm:topneg(ii)
    (rat(-1), rat(309, 100), 14),   # just below 3.09383...
    (rat(-1), rat(310, 100), 2),    # just above
    (rat(-1), rat(10), 2),
]
for s0, R0, pred in tests:
    best = None
    for sh in (rat(3, 7), rat(-5, 11)):       # two shears: the number of distinct roots must agree
        c = count(s0, R0, sh)
        best = c if best is None else best
        assert c == best, (c, best)
    # t = infinity: x proportional to (-1, i, 0); there E_1 = 0 iff s + rho^2/2 = 0
    inf = 1 if s0 + R0 / 2 == 0 else 0
    ratio = "" if s0 >= 0 else f"ratio {sp.N(-R0/s0, 6)}"
    check(f"s={s0}, rho^2={R0} {ratio}: {best[0]+inf} solutions (predicted {pred}); distinct complex roots {best[1]}",
          best[0] + inf == pred)
    if time.time() - t0 > 50:
        print("time limit, remaining cases skipped")
        break
print(f"\n{sum(ok)} of {len(ok)} checks passed, time {time.time()-t0:.1f}s")
