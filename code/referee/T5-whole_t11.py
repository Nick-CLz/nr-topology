# Independent check of the vectors for Prop. 8.5(ii): 50-digit arithmetic, p selected with floats
import json, numpy as np, mpmath as mp
mp.mp.dps=60
D=json.load(open('code/degree_examples.json'))
U=D['unit']; ex=D['examples']
have=set(); worst=(9,)
for e in ex:
    N,m=e['N'],e['order']; c,A=e['positive']; a=mp.mpf(A)/U
    neg=e.get('negative'); r0=mp.mpf(neg)/U if neg else None
    cnt=c+(1 if neg else 0)+2*len(e['pairs'])
    assert cnt==N and m in (N-1,N), (N,m,cnt)
    R=[mp.mpf(p[0])/U for p in e['pairs']]; T=[mp.mpf(p[1])/U for p in e['pairs']]
    dirs=[-(1+1j*t)**2/(1+t*t) for t in T]
    # powers of directions
    pw=[]
    for d in dirs:
        l=[mp.mpc(1)]
        for k in range(m): l.append(l[-1]*d)
        pw.append([z.real for z in l])
    f=e['free']
    rest=c*a**m+((-r0)**m if neg else 0)+sum(2*pw[j][m]*R[j]**m for j in range(len(R)) if j!=f)
    val=-rest/(2*pw[f][m]); assert val>0,(N,m,'free radius')
    old=R[f]; R[f]=val**(mp.mpf(1)/m); assert abs(R[f]-old)<1e-8,(N,m,old,R[f])
    mods=[a]+([r0] if neg else [])+R
    assert max(mods)>min(mods) and min(mods)>0
    Rf=np.array([float(x) for x in R]); Pf=np.array([[float(x) for x in l] for l in pw])
    mg=9
    for k in range(1,m):
        ps=np.arange(0,m-k+1)
        S=c*float(a)**(k+2*ps)+(((-1)**k)*float(r0)**(k+2*ps) if neg else 0)+2*(Pf[:,k][:,None]*Rf[:,None]**(k+2*ps[None,:])).sum(0)
        for p in (int(S.argmax()),int(S.argmin())):
            v=c*a**(k+2*p)+((-r0)**k*r0**(2*p) if neg else 0)+2*sum(pw[j][k]*R[j]**(k+2*p) for j in range(len(R)))
            assert (v>0)==(p==int(S.argmax())),(N,m,k,p,v)
            mg=min(mg,abs(v))
    have.add((N,m)); worst=min(worst,(float(mg),N,m))
print(len(ex),'vectors; smallest |S|',worst)
A=[(N,N-1) for N in range(45,60)]+[(N,N) for N in range(59,118)]
print('missing',[q for q in A if q not in have],'extra',[q for q in have if q not in A])
# cover
cov=set(range(45,60))
d=1
while 59*d<200000:
    for N in range(59,118): cov.update(range(d*N+1,d*N+d+1))
    d*=2
print('n>=45 covered up to 100000:',all(n in cov for n in range(45,100000)))
