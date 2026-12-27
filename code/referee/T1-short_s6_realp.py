# Remark 7.7: the difference formula for b(y;k^2)-b(y;lambda^2), its derivation, positivity and membership k->b(y;k^2) in K_m, for real p>=m
import mpmath as mp
mp.mp.dps=40
def u(y,ka,p): return mp.exp((p-ka)*y)*mp.hyp2f1(-p,ka-p,ka+1,mp.exp(-2*y))
def b(y,ka,p):
    # exact log-derivative from the series: F'=(-p)(ka-p)/(ka+1) 2F1(1-p,ka-p+1;ka+2;w), w=e^{-2y}, dw/dy=-2w
    w=mp.exp(-2*y)
    Fv=mp.hyp2f1(-p,ka-p,ka+1,w)
    dF=(-p)*(ka-p)/(ka+1)*mp.hyp2f1(1-p,ka-p+1,ka+2,w)
    return (p-ka)-2*w*dF/Fv
def psi(y,ka,p): return u(y,ka,p)/mp.sinh(y)**p
def P(m,j,k):
    r=mp.mpf(1)
    for i in range(j): r*=((m-i)**2-k*k)
    return r
def coeffs(m,phi):
    a=[]
    for j in range(m+1):
        k=m-j
        a.append((phi[k]-sum(a[i]*P(m,i,k) for i in range(j)))/P(m,j,k))
    return a
# 1. ODE for psi, the asymptotics, and the Wronskian derivative (numerical differentiation)
p=mp.mpf('3.7')
for ka in (mp.mpf(0),mp.mpf(1),mp.mpf('2.5'),p):
    for y in (mp.mpf('0.2'),mp.mpf(1)):
        d2=mp.diff(lambda t:psi(t,ka,p),y,2)
        assert abs(d2-(ka**2+p*(p+1)/mp.sinh(y)**2)*psi(y,ka,p))<mp.mpf(10)**(-10)*(1+abs(d2))
        assert abs(mp.diff(lambda t:mp.log(u(t,ka,p)),y)-b(y,ka,p))<mp.mpf(10)**(-15)
    r=psi(mp.mpf(30),ka,p)/(2**p*mp.exp(-ka*30))-1
    assert abs(r)<mp.mpf(10)**(-20)
print("ODE, asymptotics, log-derivative ok")
# 2. the formula of the remark
mp.mp.dps=25
def inner(y,v,k,p): return mp.log(u(v,k,p)/u(y,k,p))   # int_y^v b(eta;k^2) d eta
def rhs(y,k,la,p):
    g=lambda v:(mp.sinh(y)/mp.sinh(v))**p*psi(v,la,p)/psi(y,la,p)*mp.exp(inner(y,v,k,p))
    T=y+60/(k+la)
    pts=[y,y+mp.mpf('0.1'),y+mp.mpf('0.5'),y+1,y+2,y+4,y+8,y+16]
    pts=[t for t in pts if t<T]+[T]
    return (la**2-k**2)*mp.quad(g,pts)
mx=0
for p,k,la in [(mp.mpf('3.7'),0,1),(mp.mpf('3.7'),0,mp.mpf('0.4')),(mp.mpf('3.7'),1,mp.mpf('2.6')),(mp.mpf('3.7'),3,mp.mpf('3.7')),(mp.mpf('3.7'),0,mp.mpf('3.7')),(mp.mpf(3),2,3),(mp.mpf(1),0,1),(mp.mpf('7.25'),4,5)]:
    for y in (mp.mpf('0.15'),mp.mpf('1.3')):
        L=b(y,k,p)-b(y,la,p); R=rhs(y,k,la,p); mx=max(mx,abs(L-R)/abs(L))
print("difference formula: max relative error",mp.nstr(mx,3))
# 3. membership in K_m for real p>=m
mp.mp.dps=120
worst=None
for m in range(1,13):
    for p in [mp.mpf(m),mp.mpf(m)+mp.mpf(10)**(-6),mp.mpf(m)+mp.mpf('0.5'),mp.mpf(m)+mp.mpf('0.999'),mp.mpf(m)+7+mp.mpf('0.3'),mp.mpf(10*m)]:
        for y in (mp.mpf('0.001'),mp.mpf('0.1'),mp.mpf(1),mp.mpf(5)):
            vals=[b(y,mp.mpf(k),p) for k in range(m+1)]
            assert all(v>-mp.mpf(10)**(-100) for v in vals)
            a=coeffs(m,vals)
            # scale-free: a_j * P_{m,j}(0) relative to vals[0]
            rel=min(a[j]*P(m,j,0)/vals[0] for j in range(m+1))
            if p>m: assert min(a)>0,(m,p,y,a)
            else: assert min(a)>-mp.mpf(10)**(-60),(m,p,y,min(a))
            worst=rel if worst is None else min(worst,rel)
print("k->b(y;k^2) in K_m for all tested real p>=m; smallest relative coefficient",mp.nstr(worst,3))
# 4. the hypothesis p>=m : what happens for m-1<p<m (outside the claim)
mp.mp.dps=60
m=3;p=mp.mpf('2.5');print("p=2.5,m=3 (outside): a_0=b(1;9)=",mp.nstr(coeffs(3,[b(mp.mpf(1),mp.mpf(k),p) for k in range(4)])[0],5))
