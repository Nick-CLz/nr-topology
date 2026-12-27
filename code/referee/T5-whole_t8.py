import sympy as sp
# Prop 5.4 formulas
N,k,la=sp.symbols('N k lambda',positive=True)
rho=(la-1)/(N*(N+la))
R=lambda k:(N-k)*(N+k+la)/((N-k+la)*(N+k+1))   # A_{k+1}/A_k
g=lambda k,A:A*(1-R(k)-rho*(k+(k+1)*R(k)))
gk=(N+k+1+rho*k*(2*k**2+2*k-N))/((N-k+la)*(N+k+1))
print('g_k',sp.simplify(sp.together(g(k,1)-gk)))
l=N-k
r=l**3+k*l**2-(2*k+1)*l+k*(k+1)*(2*k+1); q=N**2-(3*k+1)*N+k*(2*k+1)*(k+2)
diff=gk-R(k)*gk.subs(k,k+1)
rhs=2*(k+1)*rho*(r+(la-1)*q)/((N-k+la)*(N+k+1)*(N-k-1+la)*(N+k+2))
print('g_k-g_k+1',sp.simplify(sp.together(diff-rhs)))
print('disc',sp.expand((3*k+1)**2-4*k*(2*k+1)*(k+2)))
# Lemma 7.5 (iv)
j,k,l=sp.symbols('j k l',nonnegative=True)
D=(k+l)*(j+k+l+2)
q1=l*(l+j+2*k+1)/((l+j+1)*(l+2*k+1)); q2=(l-1)*(l+j+2*k+2)/((l+j)*(l+2*k+2))*q1
b=(D-j*k)-2*D*q1+(D+j*(k+2))*q2
RR=j*(2*k**3+7*k**2+k*l+7*k+l**2+2)+2*k**3+7*k**2+k*l**2+7*k+l**3+2
print('b_k',sp.simplify(sp.together(b-2*j*k*RR/((l+j)*(l+j+1)*(l+2*k+1)*(l+2*k+2)))))
m=j+k+l
print('D',sp.expand(D-(m-j)*(m+2)))
# ratios from q_k=(m+1-k) prod_{i<j}((m-i)^2-k^2): check on integers
from math import prod
def qk(m,j,k): return (m+1-k)*prod((m-i)**2-k*k for i in range(j)) if k<=m else 0
bad=0
for mm in range(1,14):
    for jj in range(0,mm):
        for kk in range(0,mm-jj+1):
            ll=mm-jj-kk
            if ll+jj<1: continue
            a=sp.Rational(ll*(ll+jj+2*kk+1),(ll+jj+1)*(ll+2*kk+1))*qk(mm,jj,kk)
            if a!=qk(mm,jj,kk+1): bad+=1
            c=sp.Rational((ll-1)*(ll+jj+2*kk+2),(ll+jj)*(ll+2*kk+2))*qk(mm,jj,kk+1)
            if c!=qk(mm,jj,kk+2): bad+=1
print('bad ratios',bad)
# (36) identity check numerically
import mpmath as mp
mp.mp.dps=30
err=0
for mm in range(1,9):
    for jj in range(0,mm):
        DD=(mm-jj)*(mm+2)
        Q=[qk(mm,jj,kk) for kk in range(mm+1)]+[0,0]
        for th in [mp.mpf('0.4'),mp.mpf('2.1')]:
            qq=Q[0]+2*sum(Q[k]*mp.cos(k*th) for k in range(1,mm+1)); dq=-2*sum(k*Q[k]*mp.sin(k*th) for k in range(1,mm+1))
            lhs=DD*(1-mp.cos(th))*qq+jj*mp.sin(th)*dq
            rhs=sum(((DD-jj*k)*Q[k]-2*DD*Q[k+1]+(DD+jj*(k+2))*Q[k+2])*(1-mp.cos((k+1)*th)) for k in range(mm+1))
            err=max(err,abs(lhs-rhs)/(1+abs(lhs)))
print('(36) err',mp.nstr(err,5))
