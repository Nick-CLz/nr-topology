#!/usr/bin/env python3
"""R12-cold-reader: computer-algebra checks of the identities in Section 6 (Lemma 6.1) and Section 9 of paper/main.tex."""
import sympy as sp
def ok(name, c): print(('ok   ' if c else 'FAIL ') + name); assert c, name
Z = lambda e: sp.simplify(sp.together(sp.expand(e))) == 0
# --- (40)-(42): Riccati equation and expansions
C, m, nu, v, z = sp.symbols('C m nu v z', positive=True)
g = sp.Function('g')(C); b = C*sp.diff(g, C)/g
ode = (C**2-4)*sp.diff(g, C, 2)+(1-2*m)*C*sp.diff(g, C)+(m**2-nu)*g
gpp = sp.solve(ode, sp.diff(g, C, 2))[0]
rho = 4/C**2-1
ok('(41) Riccati equation', Z((rho*C*sp.diff(b, C)-((m**2-nu)-rho*b**2-(2*m-1-rho)*b)).subs(sp.diff(g, C, 2), gpp).doit()))
S = 5
ge = sum(z**s/sp.factorial(2*s)*sp.prod([(m-2*i)**2-m**2+v for i in range(s)]) for s in range(S))
go = sum(z**s/sp.factorial(2*s+1)*sp.prod([(m-1-2*i)**2-m**2+v for i in range(s)]) for s in range(S))   # g_o/C
def ser(e, k): return [sp.factor(c) for c in sp.Poly(sp.series(sp.expand(e), z, 0, k).removeO(), z).all_coeffs()[::-1]]
def logder(G, k):
    G = sp.expand(G); a = [G.coeff(z, i) for i in range(k)]            # 2 z G'/G as power series
    d = [2*i*a[i] for i in range(k)]; q = []
    for i in range(k): q.append(sp.expand(d[i]-sum(a[j]*q[i-j] for j in range(1, i+1))))
    return q
be = logder(ge, 4); bo = logder(go, 3); bo[0] += 1
ok('(42) b_e = v z - v(v+2m-2)/3 z^2', Z(be[0]) and Z(be[1]-v) and Z(be[2]+v*(v+2*m-2)/3))
ok('(42) b_o = 1 + ((m-1)^2-nu)/3 z', Z(bo[0]-1) and Z(bo[1]-((m-1)**2-m**2+v)/3))
# recurrence of Lemma 9.4 on the first series: residual of (40) is O(z^{S-1})
for G, par in ((ge.subs(z, C**2/4), 0), (C*go.subs(z, C**2/4), 1)):
    res = sp.Poly(sp.expand((C**2-4)*sp.diff(G, C, 2)+(1-2*m)*C*sp.diff(G, C)+v*G), C)
    ok(f'Lemma 9.4(i), parity {par}: residual starts at C^{min(mo[0] for mo in res.monoms())}', min(mo[0] for mo in res.monoms()) >= 2*(S-1)+par)
# --- Lemma 9.5: derivations with symbols; dot rules
r, B, E, eps, w = sp.symbols('rho b eta varepsilon varpi', positive=True)
rd = -2*(r+1)
bd = (v-r*B**2-(2*m-1-r)*B)/r
etad = (1-(2*r*B+2*m-1-r)*E)/r
ok('(43)', Z(sp.diff(v-r*B**2-(2*m-1-r)*B, v)+sp.diff(v-r*B**2-(2*m-1-r)*B, B)*E-(1-(2*r*B+2*m-1-r)*E)))
def dot(e): return sp.diff(e, r)*rd+sp.diff(e, B)*bd+sp.diff(e, E)*etad
W = B*sp.sqrt(r/v)
ok('(44)', Z(r*dot(W)-(sp.sqrt(r*v)*(1-W**2)-2*m*W)) and Z(r*dot(W)-sp.sqrt(r/v)*(v-r*B**2-2*m*B)))
c0 = (2*m+1)/3; f1 = v/(r+c0)-B
ok('Step 4: derivative of f_1 at a zero', Z((r*dot(f1)).subs(B, v/(r+c0))-v*(r*v+c0*(4*m-4)/3)/(r+c0)**2))
zs = sp.series((v*z/(1-(1-c0)*z)), z, 0, 3).removeO()
ok('Step 4: f_1 = v^2/3 z^2+...', Z(sp.expand(zs).coeff(z, 2)-be[2]-v**2/3))
ep = B/(v*E)-1
ok('(46)', Z(r*dot(ep)-(1+ep)*(r*B-v*ep/B)))
f2 = v-r*B**2-m*B
ok('Step 7', Z((r*dot(f2)).subs(v, r*B**2+m*B)-m*B*(2*r*B+m-1-r)) and Z(2*(r+c0-m)+m-1-r-(r+(m-1)/3)))
ok('Step 8', Z((r*dot(W)-(1+W)*(r*B-v*W/B))-2*sp.sqrt(r/v)*f2))
# Step 9: treat eps as function of v with derivative ev, b with derivative eta=b/(v(1+eps))
ev = sp.symbols('ev', real=True); et = B/(v*(1+eps)); rhs = (1+eps)*(r*B-v*eps/B)
drhs = sp.diff(rhs, v)+sp.diff(rhs, B)*et+sp.diff(rhs, eps)*ev; N = v/B*(1+2*eps)-r*B; w2 = r*B**2/v
ok('(47)', Z(drhs+N*ev-(w2-eps**2)/B))
ok('(48)', Z(rhs/v-drhs+N*(eps/v-ev)-2*eps**2/B))
eser = [0, 0, 0]                                       # eps = b/(v eta)-1 up to z^2
num = [sp.cancel(be[i+1]/v) for i in range(3)]; den = [sp.diff(be[i+1], v) for i in range(3)]
q = []
for i in range(3): q.append(sp.expand(num[i]-sum(den[j]*q[i-j] for j in range(1, i+1))))
ok('eps = v/3 z + ..., f_3 = 2v/45 z^2 + ...', Z(q[0]-1) and Z(q[1]-v/3) and Z(q[2]/v-sp.diff(q[2], v)-2*v/45))
# --- Lemma 9.6
be_, d = sp.symbols('be d', positive=True); R = lambda b: v-r*b**2-(2*m-1-r)*b
ok('Lemma 9.6: difference equation', Z(R(be_+d)-R(be_)+d*(r*(2*be_+d)+2*m-1-r)))
ok('Lemma 9.6: expansion of d and value at d=1', Z(bo[1]-be[1]+(2*v+2*m-1)/3) and Z((R(be_+1)-R(be_))+(2*r*be_+2*m-1)))
# --- Lemma 9.8: closed forms
n = m+1; b0 = m**2/(2*m-1); t1, t2 = sp.symbols('tau1 tau2', positive=True); hh = (m-b0)*t1; BB = b0*t1+m*t2
ok('Lemma 9.8: h, h(B+h/2)', Z(hh-m*(m-1)/(2*m-1)*t1) and Z(hh*(BB+hh/2)-t1*(t1*(m**2-b0**2)/2+t2*m*(m-b0))))
s2 = m**2*(2*m+3)/(12*n); t = sp.symbols('t')
ok('Lemma 9.8: integral', Z(sp.integrate(t*(t+1), (t, 0, m))/(2*n)-s2))
ok('Lemma 9.8: two brackets', Z(m*(m-b0)-2*s2-m**2*(2*m**2-4*m-3)/(6*n*(2*m-1))) and Z((m**2-b0**2)/2-2*s2-m**3*(m**2-7*m+1)/(6*n*(2*m-1)**2)))
# --- Lemma 9.12
x, a, s0 = sp.symbols('x a sigma0'); A = sp.Function('A')(x); T = 1-x**2
sg = -T*sp.diff(A, x)/(2*x*A); D = (1-a*x)/T; U = 2*a*x-1+2*x**2*D*sg; om = (1-a*x)*A; mu = s0+(sg-s0)/x**2
lhs = sp.diff(-sp.diff(om, x)-2*s0*x*om, x); rh = -2*x*A/T*(a*sg+x*mu*U-2*x*D*(sg+T*sp.diff(sg, x)/(2*x)))
ok('(55)', Z(lhs-rh))
# --- Lemma 9.13: algebra
dl = 1/(m+1)
P = 1-3*x+x**2+4*x**3; Rr = 1+4*x**2-4*x**4
E = lambda a, s: a*(1+2*x**2)-x-2*x*(1-a*x)/T*(2-s*(1+2*x**2))
ok('Lemma 9.13(a): tE', Z(T*E(1-dl, sp.Rational(1, 2))-(1-x)*P+dl*Rr))
q37 = sp.Rational(3, 7)
ok('Lemma 9.13(a): numbers', P.subs(x, sp.Rational(3, 5)) == sp.Rational(53, 125) and P.subs(x, sp.Rational(5, 6)) == sp.Rational(163, 108) and Rr.subs(x, sp.Rational(5, 6)) == sp.Rational(599, 324) and sp.diff(P, x).subs(x, q37) == sp.Rational(3, 49)
   and sp.expand(1-3*x+(sp.Rational(6, 7)*x-sp.Rational(9, 49))+4*(sp.Rational(27, 49)*x-sp.Rational(54, 343))-sp.Rational(64, 343)-sp.Rational(3, 49)*x) == 0)
ok('Lemma 9.13(a): final constants', sp.Rational(4, 3)*sp.Rational(163, 108)-sp.Rational(599, 324) == sp.Rational(53, 324) and sp.Rational(128, 1715) > sp.Rational(1, 15) and sp.Rational(53, 750)-sp.Rational(1, 15) == sp.Rational(1, 250))
ok('Lemma 9.13(b): constants', sp.Rational(8*29+4, 3*29**2) == sp.Rational(236, 2523) and sp.Rational(14, 5)*sp.Rational(29, 30)-1 == sp.Rational(128, 75) and sp.Rational(128, 75)-sp.Rational(53, 20)*sp.Rational(3, 5) == sp.Rational(7, 60))
# Remark 9.14: value at sigma_1=sigma_2=1/2, x=1/2
aa = m/(m+1); X = sp.Rational(1, 2); DD = (1-aa*X)/sp.Rational(3, 4); UU = 2*aa*X-1+2*X**2*DD
ok('Remark 9.14: (m-13)/(6(m+1))', Z(aa+X*UU-2*X*DD*sp.Rational(3, 2)-(m-13)/(6*(m+1))) and Z(UU-(m-1)/(3*(m+1))))
# (57): mu_j and the upper bound
sj, s00 = sp.symbols('s s0'); T_ = 1-x**2
ok('(57): mu_j', Z(s00+(sj-s00)/x**2-(sj-T_*s00)/x**2) and Z((sj-T_*(T_*sj/(1-x**2*sj)))/x**2-sj*(1+T_-sj)/(1-x**2*sj)))
# --- Section 9.6: (58),(59)
D_, be2, c, aj, nx = sp.symbols('D beta c a_j N', positive=True)
for mm in range(2, 8):
    for k in range(1, mm+1):
        lk = (mm-k)//2; s = c/(1+c)
        gam = lambda l: sp.factorial(mm)/(sp.factorial(l)*sp.factorial(l+k)*sp.factorial(mm-2*l-k))
        # x_j = N a_j, N^2 = c D^2, H+1 = beta D, 1-beta = N^2/D
        H1 = be2*D_; N2 = c*D_**2
        lhs = sum(gam(l)*N2**l*aj**(2*l)*(H1+N2*aj**2)**(mm-2*l-k) for l in range(lk+1))
        rhs = D_**(mm-k)*(1+c)**lk*sum(gam(l)*s**l*(1-s)**(lk-l)*aj**(2*l)*(be2+(1-be2)*aj**2)**(mm-2*l-k) for l in range(lk+1))
        assert Z((lhs-rhs).subs(c, (1-be2)/D_))
ok('(59), n<=8', True)
print('ALL OK')
