import sympy as sp
m,j,k,C=sp.symbols('m j k C')
D=(m-j)*(m+2)
r1=(m-j-k)*(m+k+1)/((m+1-k)*(m-j+k+1)); r2=(m-j-k-1)*(m+k+2)/((m-k)*(m-j+k+2))
b=(D-j*k)-2*D*r1+(D+j*(k+2))*r1*r2
target=2*j*k*((j+1)*(k+1)*(k+2)*(2*k+1)+(m-j)*(m-k)*(m-j-k))/((m-k)*(m+1-k)*(m-j+k+1)*(m-j+k+2))
print("b_k formula in m,j,k (symbolic):",sp.expand(sp.numer(sp.together(b-target)))==0)
# m=2: Newton coefficient a_2 of beta_{2,.}(C)
g=[C**2+2,2*C,sp.Integer(1)]
be=[sp.simplify(C*sp.diff(x,C)/x) for x in g]
a0=be[2]; a1=(be[1]-a0)/(4-1); a2=sp.factor(sp.simplify((be[0]-a0-4*a1)/(4*1)))
print("m=2: beta=",be," a0,a1,a2=",a0,a1,a2)
# strictness supplement: numeric example phi(nu)=(m^2-nu)^m : (-1)^m phi^(m)=m!>0, a_m=1? and sum>=m!^2 a_m
import mpmath as mp
for M in range(1,9):
    nodes=[(M-i)**2 for i in range(M+1)]
    f=lambda nu:sp.Integer(M*M-nu)**M
    t=[f(x) for x in nodes]; dd=t[:]
    for o in range(1,M+1): dd=[sp.Rational(dd[i+1]-dd[i],nodes[i+o]-nodes[i]) for i in range(len(dd)-1)]
    am=(-1)**M*dd[0]
    s=min(float(f(0))+2*sum(float((1-mp.mpf(kk)/(M+1))*int(f(kk*kk)))*float(mp.cos(kk*th)) for kk in range(1,M+1)) for th in [mp.pi*i/200 for i in range(201)])
    assert am==1 and s>=float(sp.factorial(M)**2*am)*(1-1e-9), (M,am,s)
print("strict supplement: sum >= m!^2 a_m checked for phi=(m^2-nu)^m, m<=8")
