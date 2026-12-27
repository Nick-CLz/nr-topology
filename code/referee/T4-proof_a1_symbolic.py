# exact check of the algebra in the case C_1<=4 (eq. slack2, A,B,C, Sigma sums, constants)
from fractions import Fraction as F
import sympy as sp

# (1) the quadratic form: per-k identity
t1,t2,d,e,q,m=sp.symbols('t1 t2 d e q m',positive=True)
Kbar=d*(t1/2+sp.Rational(3,5)*t2)
ek=e*t1+sp.Rational(3,5)*q*d*t2
expr=sp.expand(ek*(2*Kbar+ek))
P=sp.Poly(expr,t1,t2)
print('t1^2 :',sp.factor(P.coeff_monomial(t1**2)),' expected e*(d+e)', sp.simplify(P.coeff_monomial(t1**2)-e*(d+e))==0)
print('t1t2 :',sp.factor(P.coeff_monomial(t1*t2)),' check', sp.simplify(P.coeff_monomial(t1*t2)-sp.Rational(3,5)*((2+2*q)*d*e+q*d**2))==0)
print('t2^2 :',sp.factor(P.coeff_monomial(t2**2)),' check', sp.simplify(P.coeff_monomial(t2**2)-sp.Rational(9,25)*q*(2+q)*d**2)==0)
lead=sp.Poly(sp.expand((t1+t2)**2-(t1/2+sp.Rational(3,5)*t2)**2),t1,t2)
print('leading',[lead.coeff_monomial(x) for x in (t1**2,t1*t2,t2**2)])

# (2) sums, exact rational for m=8..400
def data(m):
    n=m+1
    c=lambda k:F(n-k,n)
    dk=lambda k:F(m*m-k*k,m)
    eps=lambda k:F(1) if (m-k)%2==1 else F(1,3)
    ks=range(1,m)
    S0=sum(c(k)*eps(k)**2 for k in ks)
    S1=sum(c(k)*dk(k)*eps(k) for k in ks)
    S2=sum(c(k)*dk(k)**2 for k in ks)
    Sc=sum(c(k) for k in ks); Scd=sum(c(k)*dk(k) for k in ks)
    return S0,S1,S2,Sc,Scd
bad=[]
minA=minB=minC=None
rows=[]
for M in range(8,401):
    S0,S1,S2,Sc,Scd=data(M)
    Q=F(1,2*M-3)
    A=F(3,4)-F(2,M*M)*(S1+S0)
    B=F(7,5)-F(6,5*M*M)*((2+2*Q)*S1+Q*S2)
    C=F(16,25)-F(18,25*M*M)*Q*(2+Q)*S2
    chk=[Sc<=F(M,2), Scd==F((M-1)*(5*M+2),12), S0<=F(5*M+8,18), S1<=F((M-1)*(5*M+8),18), S2<=F(M*(M-1)*(5*M+2),12),
         A>=F(7,36)-F(8,9*M), F(7,36)-F(8,9*M)>=F(1,12), F((M-1)*(5*M+8),18*M*M)<=F(3,10), Q*S2/(M*M)<=F((M-1)*(5*M+2),12*M*(2*M-3)),
         F((M-1)*(5*M+2),12*M*(2*M-3))<=F(1,4), B>F(3,10), C>F(1,4), F(2,5)*M*M-3*M+8>0, M*M-6*M+2>0,
         Sc==F(M,2)-F(1,M+1)]
    if not all(chk): bad.append((M,chk))
    if M in (8,9,10,11,12,15,30,100,400): rows.append((M,float(A),float(B),float(C),float(S0),float(S1),float(S2)))
print('bad:',bad)
for r in rows: print('m=%d A=%.5f B=%.5f C=%.5f  S0=%.4f S1=%.4f S2=%.4f'%r)
print('B const', float(F(7,5)-F(6,5)*(F(28,13)*F(3,10)+F(1,4))), 'C const', float(F(16,25)-F(18,25)*F(27,13)*F(1,4)))
# monotonicity of c_k and c_k d_k in j, and last values
for M in range(8,200):
    n=M+1
    v=[F(j*(j+1)*(2*M-j),M*(M+1)) for j in range(1,M)]
    w=[F(j+1,M+1) for j in range(1,M)]
    assert all(v[i]<v[i+1] for i in range(len(v)-1)) and v[-1]==M-1 and w[-1]==F(M,M+1)
    for j in range(1,M):
        k=M-j
        assert F(n-k,n)==w[j-1] and F(n-k,n)*F(M*M-k*k,M)==v[j-1]
print('monotone ok')
