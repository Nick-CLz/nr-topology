import numpy as np, sys, time
from math import factorial
rng=np.random.default_rng(11)
def gam(m,k,l): return factorial(m)//(factorial(l)*factorial(l+k)*factorial(m-2*l-k))
class Sy:
    # system sum a^k g_k(|a|^2); g_k polynomial given by coefficient arrays computed for (beta,s)
    def __init__(S,n,b,s,H=None):
        S.n=n;m=n-1;S.m=m;S.P=[]
        for k in range(1,m+1):
            lk=(m-k)//2; p=np.zeros(m-k+1)
            for l in range(lk+1):
                q=np.array([1.0])
                for _ in range(m-2*l-k): q=np.convolve(q,np.array([b,1-b]) if H is None else np.array([H+1,1.0]))
                cf=gam(m,k,l)*(float(s)**l*float(1-s)**(lk-l) if H is None else 1.0)
                p[l:l+len(q)]+=cf*q
            S.P.append(p)
    def F(S,a):
        t=np.abs(a)**2
        return np.array([(a**k*np.polyval(S.P[k-1][::-1],t)).sum() for k in range(1,S.m+1)])
    def J(S,a):
        # d/da_j and d/d conj a_j
        t=np.abs(a)**2; A=np.zeros((S.m,S.n),complex);B=A.copy()
        for k in range(1,S.m+1):
            p=S.P[k-1]; g=np.polyval(p[::-1],t); dg=np.polyval((p[1:]*np.arange(1,len(p)))[::-1],t) if len(p)>1 else 0*t
            A[k-1]=k*a**(k-1)*g+a**k*dg*np.conj(a); B[k-1]=a**k*dg*a
        return A,B
def realJ(A,B):
    # w=A u + B conj u , u=x+iy -> real matrix for (x,y)->(Re w, Im w)
    X=A+B; Y=1j*(A-B)
    return np.block([[X.real,Y.real],[X.imag,Y.imag]])
def solve(S,a,it=80):
    n=S.n
    lam=1e-2
    def res(a): 
        f=S.F(a); return np.concatenate([f.real,f.imag,[(np.abs(a)**2).sum()-1]])
    r=res(a); 
    for i in range(it):
        A,B=S.J(a); J=np.vstack([realJ(A,B),2*np.concatenate([a.real,a.imag])])
        M=J.T@J; g=J.T@r
        for _ in range(12):
            d=np.linalg.solve(M+lam*np.diag(np.diag(M)+1e-12),-g)
            an=a+d[:n]+1j*d[n:]; rn=res(an)
            if rn@rn<r@r: a,r=an,rn; lam=max(lam/5,1e-15); break
            lam*=4
        else: return a,np.sqrt(r@r)
        if r@r<1e-28: break
    return a,np.sqrt(r@r)
def isreg(a,tol=1e-5):
    n=len(a); z=a/a[0]; z=z[np.argsort(np.angle(z)%(2*np.pi-1e-7))]
    w=np.exp(2j*np.pi*np.arange(n)/n)
    return min(np.abs(np.roll(z,s)-w).max() for s in range(n))<tol
t0=time.time()
for n in (3,4,5,6,7,9,10):
    tot=conv=reg=0; ex=None
    cases=[(rng.random(),rng.random()) for _ in range(3)]+[(1,rng.random()),(1,1),(0,1),(rng.random(),1),(0,rng.random()),(rng.random(),0)]
    for b,s in cases:
        S=Sy(n,b,s)
        for t in range(40 if n<9 else 25):
            a=rng.normal(size=n)+1j*rng.normal(size=n)
            if t%4==0: a=a*np.exp(rng.normal(size=n))
            a/=np.linalg.norm(a)
            a,r=solve(S,a); tot+=1
            if r<1e-12:
                conv+=1
                if isreg(a,1e-4): reg+=1
                else: ex=(b,s,a,r)
    print(n,'tot',tot,'converged',conv,'regular',reg,'other',ex,round(time.time()-t0,1),flush=True)
