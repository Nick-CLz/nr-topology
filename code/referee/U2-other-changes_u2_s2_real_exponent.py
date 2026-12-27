# Remark realp and the shorter proof: numerical check with mpmath, own implementation
from mpmath import mp, mpf, hyp2f1, cosh, sinh, coth, exp, log, quad, inf, cos, pi, diff, mpc
import random
mp.dps=30
def u(y,kap,p): return exp((p-kap)*y)*hyp2f1(-p,kap-p,kap+1,exp(-2*y))
def up(y,kap,p):
    # derivative in y, from the series:  d/dy
    w=exp(-2*y)
    F=hyp2f1(-p,kap-p,kap+1,w); dF=(-p)*(kap-p)/(kap+1)*hyp2f1(1-p,kap-p+1,kap+2,w)
    return exp((p-kap)*y)*((p-kap)*F-2*w*dF)
def b(y,kap,p): return up(y,kap,p)/u(y,kap,p)
def h(k,y,p):
    return (-1)**k/(2*pi)*quad(lambda s:(2*cosh(y)-2*cos(s))**p*cos(k*s),[0,pi/4,pi/2,3*pi/4,pi])*2
def g(m,k,C):
    from math import factorial
    return sum(mpf(factorial(m))/(factorial(l)*factorial(l+k)*factorial(m-2*l-k))*C**(m-2*l-k) for l in range((m-k)//2+1))
# h_k=g_{m,k}(2cosh y) for p=m
mx=0
for m in range(1,7):
    for k in range(0,m+1):
        for y in (mpf('0.1'),mpf('0.7'),mpf(2)):
            a=h(k,y,mpf(m)); c=g(m,k,2*cosh(y)); mx=max(mx,abs(a/c-1))
print('h_k(y)=g_{m,k}(2cosh y): max rel. error',mp.nstr(mx,3))
def coeffs(phi):
    M=len(phi)-1
    nodes=[mpf((M-i)**2) for i in range(M+1)]
    t=[mpf(phi[M-i]) for i in range(M+1)]
    out=[t[0]]
    for r in range(1,M+1):
        t=[(t[i+1]-t[i])/(nodes[i+r]-nodes[i]) for i in range(len(t)-1)]
        out.append((-1)**r*t[0])
    return out
rnd=random.Random(3)
# the displayed formula of the remark
mx=0
for trial in range(12):
    p=mpf(rnd.uniform(1,6)); k=rnd.randint(0,int(p)); lam=mpf(rnd.uniform(k,float(p)))
    if trial%4==0: lam=p
    if lam<=k: continue
    y=mpf(rnd.uniform(0.1,1.5))
    # exp(int_y^v b(eta;k^2)) = u(v;k)/u(y;k)
    I=quad(lambda v:(sinh(y)/sinh(v))**p*(u(v,lam,p)/sinh(v)**p)/(u(y,lam,p)/sinh(y)**p)*u(v,mpf(k),p)/u(y,mpf(k),p),[y,y+1,y+3,y+8,y+20,y+60])
    lhs=b(y,mpf(k),p)-b(y,lam,p)
    if lam-k<0.05: continue
    # tail beyond y+60: exponent k+lam may be small if k=0 and lam small
    if k+lam<0.8: continue
    mx=max(mx,abs(lhs-(lam**2-k**2)*I)/max(abs(lhs),mpf('1e-10')))
print('formula of Remark realp: max rel. error',mp.nstr(mx,3))
# membership of k -> b(y;k^2) in K_m for real p>=m
mn=1
for trial in range(60):
    m=rnd.randint(1,8); p=mpf(m)+ (0 if trial%5==0 else mpf(rnd.uniform(0,3)))
    y=mpf(10)**rnd.uniform(-2,0.8)
    a=coeffs([b(y,mpf(k),p) for k in range(m+1)])
    s=max(abs(x) for x in a)
    mn=min(mn,min(x/s for x in a))
print('b(y;.) in K_m, real p>=m: smallest normalized Newton coefficient',mp.nstr(mn,3))
# if p<m the statement is false?  (consistency control)
cnt=0
for trial in range(20):
    m=rnd.randint(2,6); p=mpf(m)-mpf(rnd.uniform(0.2,0.8)); y=mpf(rnd.uniform(0.2,1.5))
    a=coeffs([b(y,mpf(k),p) for k in range(m+1)])
    if min(a)<0: cnt+=1
print('control p<m: negative coefficient in',cnt,'of 20 trials')
# kernel inequality (eq:core), minimal value of sum c(coshL-1)cos
mn=mpf(10); worst=None
for trial in range(60):
    m=rnd.randint(1,8); n=m+1; p=mpf(m)+(0 if trial%3==0 else mpf(rnd.uniform(0,2.5)))
    y1=mpf(10)**rnd.uniform(-1.5,0.7); y2=mpf(10)**rnd.uniform(-1.5,0.7)
    if y1<y2: y1,y2=y2,y1
    L=[log(u(y1,mpf(k),p)/u(y2,mpf(k),p)) for k in range(m+1)]
    co=coeffs([cosh(x)-1 for x in L]); s=max(abs(x) for x in co)
    assert min(co)>-s*mpf(10)**(-18)
    vals=[ (cosh(L[0])-1)+2*sum((1-mpf(k)/n)*(cosh(L[k])-1)*cos(k*t) for k in range(1,m+1)) for t in [pi*i/200 for i in range(201)]]
    r=min(vals)/(cosh(L[0])-1)
    if r<mn: mn=r; worst=(m,p,y1,y2)
print('min over theta of sum / constant term:',mp.nstr(mn,5),[mp.nstr(x,5) for x in worst])
