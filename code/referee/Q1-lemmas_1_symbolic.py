#!/usr/bin/env python3
"""Q1-lemmas, script 1: Lemma 8.7 (lem:chord) and the geometric remark, symbolically.

Everything is checked for an ARBITRARY function phi (no use of the form of phi), by computer algebra:
  (a) q' = kappa phi', phi'' = v^2 phi - kappa q;
  (b) all products of X, T, N; the derivatives X' = v T, T' = v X - kappa N, N' = kappa T;
  (c) 2a = phi(t)/phi(s) + phi(s)/phi(t) + phi(t) phi(s) (u(t)-u(s))^2; a^2-b^2-c^2 = 1; values at t = s;
  (d) the inequality v^2 - l_i l_j >= mu_i mu_j (difference of squares), v^2 (1-k0^2) = delta^2;
  (e) the comparison functions Z and 2+2Z^2;
  (f) half-plane: distance formula, speed v, geodesic curvature kappa/v (computed from the Christoffel symbols),
      chords of a horocycle and of a curve of constant curvature 1-d^2/v^2 = lower and upper bound of the lemma.
Run: python3 Q1-lemmas_1_symbolic.py       (about 1 s)
"""
import sympy as sp

t, s, v, d = sp.symbols('t s v d', real=True)
ok = True


def check(name, expr):
    global ok
    e = sp.simplify(sp.expand(sp.together(expr)))
    good = (e == 0)
    ok = ok and good
    print(('  ok    ' if good else '  FAIL  ') + name + ('' if good else '   -> ' + str(e)))


# ---------------------------------------------------------------- jets: phi, phi', phi'' and u are independent symbols
f, f1, f2, u, q = sp.symbols('phi phi1 phi2 u q')          # phi, phi', phi'', u, q
V2 = v**2
kap = (V2*f - f2)/q                                        # varkappa
# derivation D on functions of (f, f1, u, q):  D f = f1, D f1 = f2, D u = q/f^2, D q = (v^2 f f1 - f1 f2)/q


def D(e):
    return (sp.diff(e, f)*f1 + sp.diff(e, f1)*f2 + sp.diff(e, u)*q/f**2 + sp.diff(e, q)*(V2*f*f1 - f1*f2)/q)


def red(e):
    """reduce modulo q^2 = v^2 phi^2 - phi'^2 (q occurs polynomially after clearing denominators)"""
    num, den = sp.fraction(sp.together(sp.expand(e)))
    num = sp.rem(sp.Poly(sp.expand(num), q), sp.Poly(q**2 - V2*f**2 + f1**2, q)).as_expr()
    return sp.simplify(num/den)


def form(X, Y):
    return X[0]*Y[2] + X[2]*Y[0] - 2*X[1]*Y[1]


X = (f, f*u, f*u**2 + 1/f)
T = tuple(D(c)/v for c in X)
N = (q/v, (q*u - f1/f)/v, (q*u**2 - 2*u*f1/f - q/f**2)/v)

print('(a) definitions')
check("q' = kappa phi'", red((V2*f*f1 - f1*f2)/q - kap*f1))
check("phi'' = v^2 phi - kappa q", red(f2 - V2*f + kap*q))
print('(b) products and derivatives, phi arbitrary')
check('<X,X> = 2', red(form(X, X) - 2))
check('<T,T> = -2', red(form(T, T) + 2))
check('<N,N> = -2', red(form(N, N) + 2))
check('<X,T> = 0', red(form(X, T)))
check('<X,N> = 0', red(form(X, N)))
check('<T,N> = 0', red(form(T, N)))
for i in range(3):
    check("X' = v T, component %d" % (i+1), red(D(X[i]) - v*T[i]))
    check("T' = v X - kappa N, component %d" % (i+1), red(D(T[i]) - v*X[i] + kap*N[i]))
    check("N' = kappa T, component %d" % (i+1), red(D(N[i]) - kap*T[i]))

print('(c) the functions a, b, c')
F, U = sp.symbols('Phi U')                                 # phi(s), u(s)
Xs = (F, F*U, F*U**2 + 1/F)
a, b, c = form(X, Xs)/2, form(T, Xs)/2, form(N, Xs)/2
check('2a = phi/Phi + Phi/phi + phi Phi (u-U)^2', red(2*a - (f/F + F/f + f*F*(u-U)**2)))
check('a^2-b^2-c^2 = 1', red(a**2 - b**2 - c**2 - 1))
check("a' = v b", red(D(a) - v*b))
check("b' = v a - kappa c", red(D(b) - v*a + kap*c))
check("c' = kappa b", red(D(c) - kap*b))
for i in range(3):
    check('X(s) = a X - b T - c N, component %d' % (i+1), red(a*X[i] - b*T[i] - c*N[i] - Xs[i]))
at_s = {F: f, U: u}
check('a(s) = 1', red(a.subs(at_s) - 1))
check('b(s) = 0', red(b.subs(at_s)))
check('c(s) = 0', red(c.subs(at_s)))
# signature of the form: Gram matrix of <,> in the standard basis
G = sp.Matrix([[0, 0, 1], [0, -2, 0], [1, 0, 0]])
print('       eigenvalues of the form:', G.eigenvals(), '(one positive, two negative)')

print('(d) inequalities')
li, lj = sp.symbols('l_i l_j', real=True)
check('(v^2-li lj)^2 - (v^2-li^2)(v^2-lj^2) = v^2 (li-lj)^2',
      (V2 - li*lj)**2 - (V2 - li**2)*(V2 - lj**2) - V2*(li - lj)**2)
k0 = 1 - d**2/v**2
delta2 = d**2*(2 - d**2/v**2)
check('v^2 (1-k0^2) = delta^2', V2*(1 - k0**2) - delta2)
A = sp.symbols('A')
check('(A^2-1) - (A-1)^2 = 2(A-1)', A**2 - 1 - (A-1)**2 - 2*(A-1))
check('(A^2-1) - k0^2 (A-1)^2 = (A-1)(2+delta^2/v^2 (A-1))', A**2 - 1 - k0**2*(A-1)**2 - (A-1)*(2 + delta2/V2*(A-1)))

print('(e) comparison functions')
dl, tau, vp = sp.symbols('delta tau v', positive=True)
Z = sp.sqrt(2)*vp/dl*sp.sinh(dl*tau/2)
check("Z'^2 = (2 v^2 + delta^2 Z^2)/4", (sp.diff(Z, tau)**2 - (2*vp**2 + dl**2*Z**2)/4).rewrite(sp.exp))
check('2 + 2 Z^2 = 2 + (2 v^2/delta^2)(cosh(delta tau) - 1)',
      (2 + 2*Z**2 - 2 - 2*vp**2/dl**2*(sp.cosh(dl*tau) - 1)).rewrite(sp.exp))
ser = sp.series(2*vp**2/dl**2*(sp.cosh(dl*tau) - 1), tau, 0, 14).removeO()
rhs = vp**2*tau**2 + 2*vp**2*sum(dl**(2*i-2)*tau**(2*i)/sp.factorial(2*i) for i in range(2, 7))
check('series = v^2 tau^2 + 2 v^2 sum_{i>=2} delta^(2i-2) tau^(2i)/(2i)!  (to order 12)', ser - rhs)
lim0 = sp.limit(Z, dl, 0)
check('delta -> 0: Z = v tau/sqrt 2', lim0 - vp*tau/sp.sqrt(2))

print('(f) geometry of the upper half-plane, metric (dx^2+dy^2)/y^2')
x1, y1, x2, y2 = f, f, f, f
P = (u, 1/f)
Ps = (U, 1/F)
coshdist = 1 + ((P[0]-Ps[0])**2 + (P[1]-Ps[1])**2)/(2*P[1]*Ps[1])
check('middle expression = 2 cosh dist', red(2*a - 2*coshdist))
xd, yd = D(P[0]), D(P[1])
speed2 = (xd**2 + yd**2)/P[1]**2
check('speed^2 = v^2', red(speed2 - V2))
# covariant acceleration: x'' - 2 x'y'/y,  y'' + (x'^2 - y'^2)/y   (Christoffel symbols of the half-plane)
ax = D(xd) - 2*xd*yd/P[1]
ay = D(yd) + (xd**2 - yd**2)/P[1]
acc2 = (ax**2 + ay**2)/P[1]**2
check('covariant acceleration is orthogonal to the velocity', red((ax*xd + ay*yd)/P[1]**2))
check('|covariant acceleration| = v kappa, so curvature = kappa/v', red(acc2 - V2*kap**2))
# horocycle y = 1, speed v: x = v tau
check('horocycle: 2 cosh chord = 2 + v^2 tau^2', 2*(1 + (vp*tau)**2/2) - (2 + vp**2*tau**2))
# curve of constant curvature k0 < 1: the ray at angle to the geodesic x = 0: (sinh(r) e^w, e^w)/cosh(r)... in polar form
r, w = sp.symbols('r w', positive=True)
Q = lambda w_: (sp.exp(w_)*sp.tanh(r), sp.exp(w_)/sp.cosh(r))     # points at distance r from the geodesic x = 0
q0, q1 = Q(sp.Integer(0)), Q(w)
ch = 1 + ((q1[0]-q0[0])**2 + (q1[1]-q0[1])**2)/(2*q0[1]*q1[1])
check('equidistant curve: cosh chord = 1 + 2 cosh(r)^2 sinh(w/2)^2', (ch - 1 - 2*sp.cosh(r)**2*sp.sinh(w/2)**2).rewrite(sp.exp))
qx, qy = Q(w)
sp2 = (sp.diff(qx, w)**2 + sp.diff(qy, w)**2)/qy**2
check('equidistant curve: speed^2 = cosh(r)^2 (parameter w)', (sp2 - sp.cosh(r)**2).rewrite(sp.exp))
ax = sp.diff(qx, w, 2) - 2*sp.diff(qx, w)*sp.diff(qy, w)/qy
ay = sp.diff(qy, w, 2) + (sp.diff(qx, w)**2 - sp.diff(qy, w)**2)/qy
cur2 = (ax**2 + ay**2)/qy**2/sp2**2
check('equidistant curve: curvature = tanh(r)', (cur2 - sp.tanh(r)**2).rewrite(sp.exp))
# with speed v: w = v tau/cosh r, tanh r = k0  =>  v/cosh r = v sqrt(1-k0^2) = delta; chord = 2 + 4 (v/delta)^2 sinh^2(delta tau/2)
check('chord of constant curvature k0 and speed v = upper bound',
      (2 + 4*(vp/dl)**2*sp.sinh(dl*tau/2)**2 - 2 - 2*vp**2/dl**2*(sp.cosh(dl*tau) - 1)).rewrite(sp.exp))
print('controls (wrong statements must be rejected)')
wrong = [red(form(X, X) - 1), red(D(T[0]) - v*X[0] - kap*N[0]), red(D(N[1]) + kap*T[1]), red(a**2 - b**2 + c**2 - 1),
         red(acc2 - V2*kap**2/4), sp.simplify((sp.diff(Z, tau)**2 - (vp**2 + dl**2*Z**2)/4).rewrite(sp.exp))]
print('       ', ['rejected' if sp.simplify(e) != 0 else 'ACCEPTED' for e in wrong])
ok = ok and all(sp.simplify(e) != 0 for e in wrong)
print('ALL OK' if ok else 'SOMETHING FAILED')
