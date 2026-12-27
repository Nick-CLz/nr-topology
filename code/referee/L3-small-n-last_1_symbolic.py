#!/usr/bin/env python3
"""L3, script 1: symbolic re-derivation of the formulas used in case (e), n = 4, proof of Theorem thm:limits(i).

Everything is derived from the two definitions only:
   (N)  z4 = e^{-i al},  z3 = e^{i al},  z2 = -e^{i(De-de)},  z1 = -e^{i(De+de)}      (normal form)
   (S)  S_k := w1 z1^k + w2 z2^k + w3 z3^k + w4 z4^k = 0,  k = 1, 2, 3                 (the equations)
Angles are in radians.  An identity is accepted if sympy reduces the difference to 0 after expansion in sines and cosines
(or in the exponentials X = e^{i a}, Y = e^{i eta}, U = e^{i phi}, which turns it into an identity of Laurent polynomials).
"""
import sympy as sp

I = sp.I
w1, w2, w3, w4 = sp.symbols('w1:5', positive=True)
al, De, de, a, eta, phi = sp.symbols('alpha Delta delta a eta phi', real=True)
X, Y, U = sp.symbols('X Y U', nonzero=True)      # e^{ia}, e^{i eta}, e^{i phi}
D, E, A = sp.symbols('D E A', nonzero=True)      # e^{i Delta}, e^{i delta}, e^{i alpha}
ok = True


def check(name, expr):
    """expr must vanish identically"""
    global ok
    r = sp.simplify(sp.expand(expr))
    if r != 0:
        r = sp.simplify(sp.expand(sp.expand_trig(sp.expand(expr, complex=True))))
    good = (r == 0)
    ok &= good
    print(('ok    ' if good else 'FAIL  ') + name + ('' if good else '   remainder: ' + str(r)))


print('--- normal form and the equations P_k = (-1)^(k-1) e^{ik Delta} R_k')
Z = {4: 1/A, 3: A, 2: -D/E, 1: -D*E}
W = {1: w1, 2: w2, 3: w3, 4: w4}
for k in (1, 2, 3):
    S = sum(W[j]*Z[j]**k for j in Z)
    P = w4*A**(-k) + w3*A**k
    R = w2*E**(-k) + w1*E**k
    check(f'k={k}: S_k = P_k - (-1)^(k-1) e^(ik Delta) R_k', S - (P - (-1)**(k-1)*D**k*R))

print('--- lengths:  |P_k|^2 and the splitting of R_k (psi = k alpha, k delta)')
psi = sp.symbols('psi', real=True)
v, vp = sp.symbols('v vp', positive=True)
Q = v*sp.exp(-I*psi) + vp*sp.exp(I*psi)
check('|v e^(-i psi) + v\' e^(i psi)|^2 = (v-v\')^2 + 4 v v\' cos^2 psi',
      sp.re(sp.expand(Q, complex=True))**2 + sp.im(sp.expand(Q, complex=True))**2 - ((v-vp)**2 + 4*v*vp*sp.cos(psi)**2))
check('v e^(-i psi) + v\' e^(i psi) = 2 v\' cos psi + (v-v\') e^(-i psi)',
      sp.expand(Q - (2*vp*sp.cos(psi) + (v-vp)*sp.exp(-I*psi)), complex=True))

print('--- change of variables in (e):  delta = eta + s 90 deg, u = -s i e^{i Delta}, s = sign(delta)')
for s in (1, -1):
    Es = Y*(s*I)                    # e^{i delta} with delta = eta + s*90 deg
    Us = -s*I*D                     # u
    check(f's={s:+d}: z1 = u e^(i eta)', Z[1].subs(E, Es) - Us*Y)
    check(f's={s:+d}: z2 = -u e^(-i eta)', Z[2].subs(E, Es) + Us/Y)
check('z3 = i e^(-i a) with alpha = 90 - a', Z[3].subs(A, I/X) - I/X)
check('z4 = -i e^(i a) with alpha = 90 - a', Z[4].subs(A, I/X) + I*X)

print('--- the three equations in the new variables (a = alpha\')')
z = {1: U*Y, 2: -U/Y, 3: I/X, 4: -I*X}
S = {k: sum(W[j]*z[j]**k for j in z) for k in (1, 2, 3)}


def c(T, m=1):
    return (T**m + T**(-m))/2


def s(T, m=1):
    return (T**m - T**(-m))/(2*I)


L1 = (w4+w3)*s(X) - I*(w4-w3)*c(X)
B1 = (w2-w1)*c(Y) - I*(w2+w1)*s(Y)
check('k=1:  S_1 = L_1 - u B_1', S[1] - (L1 - U*B1))
L2 = w4*X**2 + w3*X**(-2)
B2 = w2*Y**(-2) + w1*Y**2
check('k=2:  S_2 = -(L_2 - u^2 B_2)', S[2] + (L2 - U**2*B2))
L3 = (w4+w3)*s(X, 3) - I*(w4-w3)*c(X, 3)
B3 = (w2+w1)*s(Y, 3) + I*(w2-w1)*c(Y, 3)
check('k=3:  S_3 = -(L_3 - i u^3 B_3)', S[3] + (L3 - I*U**3*B3))
check('k=1, L_1 = w4 z4 + w3 z3', L1 - (w4*z[4] + w3*z[3]))
check('k=1, u B_1 = -(w2 z2 + w1 z1)', U*B1 + (w2*z[2] + w1*z[1]))
check('k=3, eta = phi = 0:  S_3 = -(w3+w4) sin 3a - (w2-w1) + i (w4-w3) cos 3a',
      S[3].subs({U: 1, Y: 1}) - (-(w3+w4)*s(X, 3) - (w2-w1) + I*(w4-w3)*c(X, 3)))

print('--- arguments:  all of them have the form  tan(arg) = q * tan(end point)  with q in [0,1), or cot(arg) = q cot(end point)')
q, qp = sp.symbols('q qp', nonnegative=True)          # q = (w4-w3)/(w4+w3), qp = (w2-w1)/(w2+w1); both in [0,1)
a_, e_ = sp.symbols('a_ e_', real=True)
# L_1 = (w4+w3) [ sin a - i q cos a ]: tan(-arg) = q cot a = q tan(90-a)
check('L_1:  Im/Re = -q tan(90 - a)', sp.simplify(-q*sp.cos(a_)/sp.sin(a_) + q*sp.tan(sp.pi/2 - a_).rewrite(sp.cos).simplify()))
# B_1 = (w2+w1) [ q' cos eta - i sin eta ]: cot(-arg) = q' cot eta
check('B_1:  Re/(-Im) = q\' cot(eta)', sp.simplify(qp*sp.cos(e_)/sp.sin(e_) - qp*sp.cot(e_).rewrite(sp.cos)).rewrite(sp.sin).simplify())
# L_2 = (w4+w3) [ cos 2a + i q sin 2a ]
check('L_2 = (w4+w3) cos 2a + i (w4-w3) sin 2a', L2 - ((w4+w3)*c(X, 2) + I*(w4-w3)*s(X, 2)))
check('B_2 = (w2+w1) cos 2eta - i (w2-w1) sin 2eta', B2 - ((w2+w1)*c(Y, 2) - I*(w2-w1)*s(Y, 2)))
print('\nRESULT:', 'all identities hold' if ok else 'SOME IDENTITY FAILED')
