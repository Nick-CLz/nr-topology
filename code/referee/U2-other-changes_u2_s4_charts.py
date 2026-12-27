# Sections 8.2, 8.3, 9.5: identities (eq:EPhi), (eq:EPsi), charts and inverses, exact with Gaussian rationals
from fractions import Fraction as F
from math import factorial, comb
import random
rnd=random.Random(7)
class G:   # Gaussian rationals
    __slots__=('a','b')
    def __init__(s,a,b=0): s.a=F(a); s.b=F(b)
    def __add__(s,o): o=o if isinstance(o,G) else G(o); return G(s.a+o.a,s.b+o.b)
    __radd__=__add__
    def __mul__(s,o): o=o if isinstance(o,G) else G(o); return G(s.a*o.a-s.b*o.b,s.a*o.b+s.b*o.a)
    __rmul__=__mul__
    def conj(s): return G(s.a,-s.b)
    def n2(s): return s.a*s.a+s.b*s.b
    def __pow__(s,k):
        r=G(1)
        for _ in range(k): r=r*s
        return r
    def __eq__(s,o): o=o if isinstance(o,G) else G(o); return s.a==o.a and s.b==o.b
def gam(m,k,l): return F(factorial(m),factorial(l)*factorial(l+k)*factorial(m-2*l-k))
def E_def(x,H,m):
    """coefficients of e^{-ik theta} of sum_j (H+|e^{i theta}-x_j|^2)^m, straight from the definition; returns (-1)^k*coef"""
    tot={}
    for z in x:
        base={0:G(H+1+z.n2()),1:G(-1)*z.conj(),-1:G(-1)*z}
        v={0:G(1)}
        for _ in range(m):
            nv={}
            for e,c in v.items():
                for d,cc in base.items():
                    nv[e+d]=nv.get(e+d,G(0))+c*cc
            v=nv
        for e,c in v.items(): tot[e]=tot.get(e,G(0))+c
    return [G((-1)**k)*tot.get(-k,G(0)) for k in range(1,m+1)],tot
def Phi(a,al,be,m):
    out=[]
    for k in range(1,m+1):
        s=G(0)
        for z in a:
            t=z.n2()
            s=s+(z**k)*sum(gam(m,k,l)*al**l*(be*(1-be))**l*t**l*(be+(1-be)*t)**(m-2*l-k) for l in range((m-k)//2+1))
        out.append(s)
    return out
def Psi(a,be,s_,m):
    out=[]
    for k in range(1,m+1):
        lk=(m-k)//2; s=G(0)
        for z in a:
            t=z.n2()
            s=s+(z**k)*sum(gam(m,k,l)*s_**l*(1-s_)**(lk-l)*t**l*(be+(1-be)*t)**(m-2*l-k) for l in range(lk+1))
        out.append(s)
    return out
def rq(d=6): return F(rnd.randint(-9,9),rnd.randint(1,d))
# points with rational norm: scale a = x/||x|| needs sqrt; use x = nu * a where a has norm^2 = 1 exactly (a from rational points of a sphere)
def sphere_point(n):
    # stereographic projection: rational point on S^{2n-1}
    v=[rq() for _ in range(2*n-1)]; q=sum(t*t for t in v)
    p=[2*t/(q+1) for t in v]+[(q-1)/(q+1)]
    return [G(p[2*i],p[2*i+1]) for i in range(n)]
cnt=0
for trial in range(120):
    n=rnd.randint(2,7); m=n-1
    a=sphere_point(n); assert sum(z.n2() for z in a)==1
    nu=F(rnd.randint(1,20),rnd.randint(1,9)); x=[z*nu for z in a]; N2=nu*nu
    H=F(rnd.randint(-99,300),100)
    if trial%6==0: H=F(-1)
    E,tot=E_def(x,H,m)
    # the sum is constant iff E=0 ; degree at most m, real
    assert max(abs(e) for e in tot)<=m
    D=1+H+N2; be=(1+H)/D; c=N2/D**2; s=c/(1+c)
    if H>-1:
        al=1/(1+H)
        P=Phi(a,al,be,m)
        for k in range(1,m+1): assert E[k-1]==P[k-1]*(nu**k*D**(m-k))
        assert N2==(1+H)*(1-be)/be and c==al*be*(1-be)
    P=Psi(a,be,s,m)
    for k in range(1,m+1):
        lk=(m-k)//2
        assert E[k-1]==P[k-1]*(nu**k*D**(m-k)*(1+c)**lk)
    # inverse of the chart
    cc=s/(1-s); assert cc==c and D==(1-be)/c and N2==(1-be)**2/c and 1+H==be*(1-be)/c
    # equality with s=0: Psi(a;be,0)=Phi(a;0,be)
    b2=F(rnd.randint(0,10),10)
    assert all(p==q for p,q in zip(Psi(a,b2,F(0),m),Phi(a,F(0),b2,m)))
    # beta=1: Psi_k=(1-s)^{l_k} sum a^k sum gamma c^l |a|^{2l}
    for k in range(1,m+1):
        lk=(m-k)//2; S=G(0)
        for z in a: S=S+(z**k)*sum(gam(m,k,l)*c**l*z.n2()**l for l in range(lk+1))
        assert Psi(a,F(1),s,m)[k-1]==S*(1-s)**lk
        S=G(0)
        for z in a: S=S+(z**k)*(gam(m,k,lk)*z.n2()**lk*(b2+(1-b2)*z.n2())**(m-2*lk-k))
        assert Psi(a,b2,F(1),m)[k-1]==S
    # Phi at beta=1: binom(m,k) * power sums
    for k in range(1,m+1):
        S=G(0)
        for z in a: S=S+z**k
        assert Phi(a,F(rnd.randint(0,9),9),F(1),m)[k-1]==S*comb(m,k)
    cnt+=1
print('identities (eq:EPhi), (eq:EPsi), charts, inverse chart, limit systems: exact in',cnt,'random cases, n=2..7')
# degree and positivity of G_k ; G_k(0)>0 iff H>-1 (k<m)
import sympy as sp
t,h=sp.symbols('t h',nonnegative=True)
for m in range(1,9):
    for k in range(1,m+1):
        Gk=sp.Poly(sp.expand(sum(sp.Integer(factorial(m))/(factorial(l)*factorial(l+k)*factorial(m-2*l-k))*t**l*(h+t)**(m-2*l-k) for l in range((m-k)//2+1))),t)
        assert Gk.degree()==m-k
        assert all(cf>=0 for cf in sp.Poly(Gk.as_expr(),t,h).coeffs())
        g0=Gk.as_expr().subs(t,0); assert sp.expand(g0-comb(m,k)*h**(m-k))==0
print('G_k: degree n-1-k, nonnegative coefficients, G_k(0)=binom(m,k)(1+H)^{m-k}: ok for m<=8')
