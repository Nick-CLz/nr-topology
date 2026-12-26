# EXACT check (rationals) of the closed formula for beta_i and of the identity
#   T_N^{lam}(theta) = sum_{i=0}^N beta_i [C_i^{((lam+1)/2)}(cos(theta/2))]^2 ,  beta_i >= 0 for lam>=1
exec(open('sos.py').read().split("cands=")[0])
H=F(1,2)
def hyp(num,den,smax):
    tot=F(0);term=F(1)
    for s in range(smax+1):
        tot+=term
        nu=F(1);de=F(s+1)
        for a in num: nu*=a+s
        for d in den: de*=d+s
        if nu==0: break
        term=term*nu/de
    return tot
def beta_formula(N,lam,i):
    lam=F(lam); M=N-i
    if N==0: return F(1)
    pre=rf(lam,N)*(lam+N)/(lam*fact(N))*(-1)**i*rf(F(-N),i)*rf(N+lam,i)/(fact(i)*rf(lam+1+i,i))
    pre*=rf(lam/2+1,i)/rf((lam+1)/2,i)*rf(lam+H+i,M)/rf(H,N)
    br=rf(lam+1,i)-fact(i)*rf(lam+1,N-1)/fact(N-1)
    if M==0: Phi=F(1)
    elif M==1: Phi=None
    else:
        Psi=hyp([F(-M),F(2-M),F(i+1),i+1+lam/2],[lam+2*i+2,F(3,2)-M,(3-lam)/2-M],M-2)
        assert Psi>0
        Phi=rf((lam-1)/2,M)*rf(-H,M)/(rf(lam+H+i,M)*rf((lam+1)/2+i,M))*Psi
    if M==1: 
        assert br==0; return F(0)
    c1=rf(lam+1,i)/fact(i)
    return pre*br*Phi/c1**2
import time
t0=time.time(); cnt=0
for lam in [F(1),F(2),F(3),F(4),F(5),F(7),F(10),F(3,2),F(11,7),F(23,5)]:
    for N in range(1,15):
        b=solveA(T(N,lam),N,(lam+1)/2)
        for i in range(N+1):
            v=beta_formula(N,lam,i); cnt+=1
            assert v==b[i],(N,lam,i,v,b[i])
            assert v>=0
print('exact agreement of formula and solved coefficients:',cnt,'cases, all >=0; time %.1f'%(time.time()-t0))
