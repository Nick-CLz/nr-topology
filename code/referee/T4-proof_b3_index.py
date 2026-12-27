import numpy as np, sys
exec(open('code/referee/T4-proof_b2_zeros.py').read().split("t0=time.time()")[0])
def det_perp(S,a):
    n=S.n;A,B=S.J(a)
    Q,_=np.linalg.qr(np.column_stack([a/np.linalg.norm(a),rng.normal(size=(n,n-1))+1j*rng.normal(size=(n,n-1))]))
    U=Q[:,1:]   # orthonormal complex basis of (C a)^perp
    Ar=A@U; Br=B@np.conj(U)
    M=realJ(Ar,Br)
    s,l=np.linalg.slogdet(M); sv=np.linalg.svd(M,compute_uv=False)
    # kernel contains C a: check
    kerr=max(np.abs(A@a+B@np.conj(a)).max(),np.abs(A@(1j*a)+B@np.conj(1j*a)).max())
    return s,l,sv[-1]/sv[0],kerr
def formula(S,n):
    # product formula: with tau=1/n (a in S): a_k=k g+tau g', b_k=tau g'
    m=n-1;tau=1.0/n;R=np.sqrt(tau);ak=[];bk=[]
    for k in range(1,m+1):
        p=S.P[k-1]; g=np.polyval(p[::-1],tau); dg=np.polyval((p[1:]*np.arange(1,len(p)))[::-1],tau) if len(p)>1 else 0
        ak.append(k*g+tau*dg); bk.append(tau*dg)
    ak=np.array(ak);bk=np.array(bk)
    lg=0
    for k in range(1,m+1):
        if 2*k<n: lg+=2*np.log(ak[k-1]*ak[n-k-1]-bk[k-1]*bk[n-k-1])
        elif 2*k==n: lg+=np.log(ak[k-1]**2-bk[k-1]**2)
    # norms: xdot_j=x_j xi_j ; map xdot -> hat xi : xi= xdot/x* ; |x*|=R ; hat xi=(1/n) sum ; d E_k=n R^k(...)
    # hat xi_l = (1/(R sqrt n)) * (unitary coordinate)  => dE_k = n R^k/(R sqrt n) * (...) each complex dim contributes the square
    lg+=2*sum(np.log(n*R**k/(R*np.sqrt(n))) for k in range(1,m+1))
    return lg
worst=9
for n in range(3,14):
    a=np.exp(2j*np.pi*np.arange(n)/n)[rng.permutation(n)]*np.exp(1j*rng.random())/np.sqrt(n)
    sg=[];er=0;mn=9;ke=0
    for b,s in [(rng.random(),rng.random()) for _ in range(20)]+[(1,1),(0,1),(1,0),(0,0),(1,.5),(0,.5),(.5,1),(.5,0)]:
        S=Sy(n,b,s); r=det_perp(S,a); sg.append(r[0]); er=max(er,abs(r[1]-formula(S,n))); mn=min(mn,r[2]); ke=max(ke,r[3])
    # H in [-1,0], rho random
    for H in [-1,-.999,-.7,-.3,0,1,5]:
        for rho in (0.1,1,3):
            S=Sy(n,0,0,H=H); r=det_perp(S,a*rho); sg.append(r[0])
    print(n,'signs',set(sg),'min sv ratio %.3g'%mn,'ker err %.2g'%ke,'det formula log error %.2g'%er)
