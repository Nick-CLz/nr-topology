# criterion in the proof of Theorem 1.6(ii): sign check of partial sums for all n>=5 with small eps, incl. n=6 and the alternative sets
import mpmath as mp
mp.mp.dps=60
def signs(sets,n):
    bad=[]
    for k in range(1,n):
        T=mp.mpf(0);v=[]
        for ang in sets:
            T+=sum(mp.cos(k*x) for x in ang); v.append(T)
        if not(max(v)>mp.mpf(10)**-40 and min(v)<-mp.mpf(10)**-40): bad.append(k)
    return bad
def sets(n,eps):
    if n%2:
        M=(n-1)//2
        th=[None]+[(2*l-1)*mp.pi/n for l in range(1,M+1)]
        t1,t2=th[1],th[2]
        th[1]=t1+eps*mp.sin(t2); th[2]=t2-eps*mp.sin(t1)
        return [[th[l],-th[l]] for l in range(1,M+1)]+[[mp.pi]]
    M=n//2
    th=[None]+[2*mp.pi*l/n for l in range(1,M)]
    t1,t2=th[1],th[2]
    th[1]=t1+eps*mp.sin(t2); th[2]=t2-eps*mp.sin(t1)
    return [[mp.mpf(0)]]+[[th[l],-th[l]] for l in range(1,M)]+[[mp.pi]]
for n in [5]+list(range(7,41)):
    S=sets(n,mp.mpf(10)**-8)
    assert sum(len(s) for s in S)==n
    b=signs(S,n)
    if b: print('bad',n,b)
eps=mp.mpf(10)**-3
S6=[[mp.pi/2+eps,-mp.pi/2-eps],[mp.pi/4,-mp.pi/4],[mp.mpf(0)],[mp.mpf(0)]]
print('n=6 proof sets',signs(S6,6))
x=2*mp.pi/3+eps+eps**2; y=mp.pi/3+eps
print('n=6 near regular',signs([[x,-x],[mp.mpf(0)],[y,-y],[mp.pi]],6))
x=2*mp.pi/3+eps
print('n=6 without eps^2',signs([[x,-x],[mp.mpf(0)],[y,-y],[mp.pi]],6))
# even n=6 with the general recipe
print('n=6 general recipe',signs(sets(6,mp.mpf(10)**-8),6))
