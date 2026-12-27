# Rule: k maximizes rho_k |T_k|, T_k = sum r_j^m z_j^k.  Try to break it: find x and weights lam >= 0 with sum_p lam_p S_{k,p} = 0 (S_{k,p} = sum r_j^{k+2p} z_j^k) and s := max_{l != k} rho_l|T_l| / (rho_k |T_k|) minimal.
# rule holds for this n iff min s > 1.   usage: rule_one_equation.py n rule seconds seed
import numpy as np, sys, time
from scipy.optimize import minimize
n,rule,Tm,seed=int(sys.argv[1]),sys.argv[2],float(sys.argv[3]),int(sys.argv[4]); m=n-1; kk=np.arange(1,n); rng=np.random.default_rng(seed); t0=time.time()
rho={'inv':1/(n-kk),'k':kk*1.0,'one':np.ones(m),'both':kk/(n-kk),'sqrt':np.sqrt(kk/(n-kk))}[rule]
def solve(k,v0):
    q=np.arange(k,2*m-k+1,2.0); P=len(q)
    # v = tau(n), th(n), a(P) with lam = a^2, s
    def sums(tau,th,ex,fr):
        E=np.exp(ex*tau+1j*fr*th); return E
    def split(v): return v[:n],v[n:2*n],v[2*n:2*n+P],v[-1]
    def ineq(v):
        tau,th,a,s=split(v); T=np.exp(m*tau+1j*kk[:,None]*th).sum(1); return np.delete(s*s-(rho*abs(T))**2,k-1)
    def dineq(v):
        tau,th,a,s=split(v); E=np.exp(m*tau+1j*kk[:,None]*th); T=E.sum(1); dt=2*(rho**2)[:,None]*(T.conj()[:,None]*E*m).real; dh=2*(rho**2)[:,None]*(T.conj()[:,None]*E*1j*kk[:,None]).real
        J=np.zeros((m,len(v))); J[:,:n]=-dt; J[:,n:2*n]=-dh; J[:,-1]=2*s; return np.delete(J,k-1,0)
    def eq(v):
        tau,th,a,s=split(v); T=np.exp(m*tau+1j*k*th).sum()*rho[k-1]; S=np.exp(q[:,None]*tau+1j*k*th).sum(1); e=(a*a*S).sum(); return np.array([T.real-1,T.imag,e.real,e.imag,(a*a).sum()-1])
    def deq(v):
        tau,th,a,s=split(v); E=np.exp(m*tau+1j*k*th)*rho[k-1]; Sm=np.exp(q[:,None]*tau+1j*k*th); S=Sm.sum(1); J=np.zeros((5,len(v)))
        J[0,:n]=m*E.real; J[1,:n]=m*E.imag; J[0,n:2*n]=(1j*k*E).real; J[1,n:2*n]=(1j*k*E).imag
        d=(a*a*q)@Sm; J[2,:n]=d.real; J[3,:n]=d.imag; d=(a*a)@Sm*1j*k; J[2,n:2*n]=d.real; J[3,n:2*n]=d.imag; d=2*a*S; J[2,2*n:2*n+P]=d.real; J[3,2*n:2*n+P]=d.imag; J[4,2*n:2*n+P]=2*a; return J
    g=np.zeros(len(v0)); g[-1]=1
    r=minimize(lambda v:v[-1],v0,jac=lambda v:g,method='SLSQP',constraints=[dict(type='ineq',fun=ineq,jac=dineq),dict(type='eq',fun=eq,jac=deq)],bounds=[(-3,3)]*n+[(None,None)]*(n+P)+[(0,None)],options=dict(maxiter=200,ftol=1e-9))
    ok=r.success and abs(eq(r.x)).max()<1e-7 and ineq(r.x).min()>-1e-7
    return ok,r.x
best={}; runs=0
while time.time()-t0<Tm:
    k=int(rng.integers(1,n)); runs+=1
    if k==m: continue            # S_{m,0} = T_m: never zero
    P=m-k+1; th=2*np.pi*np.arange(n)/n+rng.normal(size=n)*rng.choice([.1,.5,2.]); tau=rng.normal(size=n)*rng.choice([.03,.1,.3])
    T=np.exp(m*tau+1j*kk[:,None]*th).sum(1)*rho; c=T[k-1]; th=th-np.angle(c)/k; tau=tau-np.log(abs(c)+1e-9)/m
    a=np.abs(rng.normal(size=P)); a/=np.linalg.norm(a); v0=np.r_[np.clip(tau,-3,3),th,a,2.0]
    with np.errstate(all='ignore'):
        try: ok,v=solve(k,v0)
        except Exception: continue
    if ok and v[-1]<best.get(k,(9e9,))[0]: best[k]=(v[-1],v)
print(f'n={n} rule {rule}: {runs} runs; min s per k:',{k:round(float(b[0]),4) for k,b in sorted(best.items())},flush=True)
k=min(best,key=lambda q:best[q][0]); v=best[k][1]; tau=v[:n]; o=np.argsort(-tau); print('   worst k',k,' log r - max:',np.round(tau[o]-tau.max(),4),' angles',np.round(np.degrees((v[n:2*n][o]-v[n+o[0]])%(2*np.pi)),2),' lam',np.round(v[2*n:-1]**2,3))
