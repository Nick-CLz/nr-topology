# numerical check of the two barrier inequalities (independent of the symbolic one): finite differences for bdot
import mpmath as mp
mp.mp.dps=30
def kappa(m,k,C):
    W=mp.sqrt(k*k+4/(C*C)*(m*m-k*k)); return (m*m-k*k)/(m+W)
def R(m,k,C,b):
    rho=4/C**2-1; h=mp.mpf(10)**-10
    bd=(b(C*mp.e**h)-b(C*mp.e**-h))/(2*h); B=b(C)
    return rho*bd-(m*m-k*k)+rho*B*B+(2*m-1-rho)*B
mu=mp.mpf(10);ml=-mp.mpf(10);cmin=9
for m in [2,3,4,5,8,9,10,15,30,60]:
    for k in range(m):
        cstar=None
        for i in range(1,60):
            C=mp.mpf(2)*mp.mpf(10)**(-mp.mpf(i)/16)*mp.mpf('0.999')
            e=2/(C+2)
            up=R(m,k,C,lambda c:kappa(m,k,c)+2/(c+2))/((m-1)*e); mu=min(mu,up)
            if kappa(m,k,C)>e:
                lo=R(m,k,C,lambda c:kappa(m,k,c)-2/(c+2))/e; ml=max(ml,lo)
print('min R(kappa+e)/((m-1)e) =',mp.nstr(mu,8),' (claimed >=1);  max R(kappa-e)/e where kappa>e =',mp.nstr(ml,8),' (claimed <0, in fact <= -1 - T/e)')
