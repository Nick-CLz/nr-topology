# Lemma lem:nondeg: kernel and SIGN of the determinant, independent numerical test
import numpy as np
rng=np.random.default_rng(12345)
def rand_g(kind):
    """positive C^1 function on (0,inf) with g'>=0; returns (g,g')"""
    if kind==0:   # polynomial with nonneg coefficients
        c=rng.exponential(size=4)*(rng.random(4)<0.7); c[rng.integers(4)]+=0.3
        return (lambda t:np.polyval(c,t)),(lambda t:np.polyval(np.polyder(c),t))
    if kind==1:   # constant
        c=rng.exponential()+0.1
        return (lambda t:c+0*t),(lambda t:0*t)
    if kind==2:   # steep power (derivative dominates)
        e=rng.uniform(1,60); return (lambda t:t**e),(lambda t:e*t**(e-1))
    if kind==3:   # saturating
        a=rng.exponential()+.1; return (lambda t:a*t/(1+t)+0.01),(lambda t:a/(1+t)**2)
    if kind==4:   # exponential
        a=rng.uniform(0,5); return (lambda t:np.exp(a*t)),(lambda t:a*np.exp(a*t))
def E(x,gs):
    return np.array([np.sum(x**(k+1)*gs[k][0](np.abs(x)**2)) for k in range(len(gs))])
def dE(x,gs,v):   # exact real differential in direction v (product rule, not the formula of the paper)
    out=[]
    for i,(g,dg) in enumerate(gs):
        k=i+1; t=np.abs(x)**2
        out.append(np.sum(k*x**(k-1)*v*g(t)+x**k*dg(t)*2*np.real(np.conj(x)*v)))
    return np.array(out)
def realmat(f,basis,m):
    """matrix of the real linear map C^m->C^m, coordinates (Re z1,Im z1,Re z2,...) w.r.t. the complex basis"""
    A=np.zeros((2*m,2*m))
    for j,bv in enumerate(basis):
        for s,fac in enumerate((1,1j)):
            w=f(fac*bv)
            A[0::2,2*j+s]=w.real; A[1::2,2*j+s]=w.imag
    return A
tot=0; mind=np.inf; maxfd=0; formula_err=0; minsv=np.inf
for n in range(2,8):
    m=n-1; pos=0; N=400
    for trial in range(N):
        gs=[rand_g(rng.integers(5)) for _ in range(m)]
        R=np.exp(rng.uniform(-0.7,0.5))
        perm=rng.permutation(n)
        x=R*np.exp(1j*rng.uniform(0,2*np.pi))*np.exp(2j*np.pi*perm/n)
        assert np.linalg.norm(E(x,gs))<1e-9*(1+sum(abs(g[0](R*R))*R**(k+1)*n for k,g in enumerate(gs)))
        # finite difference check of dE
        v=rng.normal(size=n)+1j*rng.normal(size=n); h=1e-6
        fd=(E(x+h*v,gs)-E(x-h*v,gs))/(2*h); ex=dE(x,gs,v)
        maxfd=max(maxfd,np.linalg.norm(fd-ex)/np.linalg.norm(ex))
        # kernel contains C x
        for z in (1,1j): assert np.linalg.norm(dE(x,gs,z*x))<1e-9*sum(R**(k+1)*n*(g[0](R*R)*(k+1)+R*R*g[1](R*R)) for k,g in enumerate(gs))
        # random complex basis of the orthogonal complement (C x)^perp, Hermitian product
        M=rng.normal(size=(n,m))+1j*rng.normal(size=(n,m))
        M-=np.outer(x,np.conj(x)@M)/np.vdot(x,x)
        assert np.linalg.norm(np.conj(x)@M)<1e-9
        # scale the rows (positive factors) so that the determinant is of order one
        sc=np.array([1/(R**(k+1)*n*(g[0](R*R)*(k+1)+2*R*R*g[1](R*R))) for k,g in enumerate(gs)])
        A=realmat(lambda w:sc*dE(x,gs,w),[M[:,j] for j in range(m)],m)
        A/=np.abs(A).max()
        d=np.linalg.slogdet(A)
        assert d[0]>0, (n,trial,d)
        pos+=1
        minsv=min(minsv,np.linalg.svd(A,compute_uv=False)[-1])
        # closed formula for the determinant in the coordinates hat xi: product over pairs (a a'-b b')^2 , middle a^2-b^2
        a=[ (k+1)*g[0](R*R)+R*R*g[1](R*R) for k,g in enumerate(gs)]; bb=[R*R*g[1](R*R) for g in gs]
        # basis x_j*omega^{jl}, l=1..m (hat xi_l coordinate) for the standard labelling
        w=np.exp(2j*np.pi/n); xs=R*w**np.arange(n)
        B=[xs*w**(np.arange(n)*l) for l in range(1,m+1)]
        A2=realmat(lambda v:dE(xs,gs,v)/(n*R**np.arange(1,m+1)),B,m)
        det=np.linalg.slogdet(A2)
        form=0.0
        for k in range(1,m+1):
            if k<n-k: form+=2*np.log(a[k-1]*a[n-k-1]-bb[k-1]*bb[n-k-1])
            elif k==n-k: form+=np.log(a[k-1]**2-bb[k-1]**2)
        assert det[0]>0
        formula_err=max(formula_err,abs(det[1]-form))
    print('n=%d: determinant positive in %d of %d trials'%(n,pos,N))
print('finite differences vs exact differential, max rel. err. %.1e'%maxfd)
print('log det vs log prod (a_k a_{n-k}-b_k b_{n-k})^2 * (a^2-b^2 if n even): max abs. err. %.1e'%formula_err)
print('smallest singular value of the scaled matrices %.1e'%minsv)
# control: without g'>=0 the sign can be negative (n even, k=n/2: a^2-b^2 with b<-k g/2)
n=4; gs=[(lambda t:1+0*t,lambda t:0*t),(lambda t:t**-1.5,lambda t:-1.5*t**-2.5),(lambda t:1+0*t,lambda t:0*t)]
x=np.exp(2j*np.pi*np.arange(4)/4); m=3
M=rng.normal(size=(n,m))+1j*rng.normal(size=(n,m)); M-=np.outer(x,np.conj(x)@M)/n
print('control with a decreasing g_2=t^(-3/2), n=4: sign of determinant',np.linalg.slogdet(realmat(lambda w:dE(x,gs,w),[M[:,j] for j in range(m)],m))[0])
