# Theorem 7.1 for real p (Remark 7.7): final inequality incl. y2=0, p=m, large y1; cone membership of L_k and cosh L_k-1; control p<m
import mpmath as mp
mp.mp.dps=80
def h(y,k,p):
    if y==0: return mp.gamma(2*p+1)*mp.rgamma(p+k+1)*mp.rgamma(p-k+1)
    c=mp.mpf(1)
    for i in range(k): c*=(p-i)/mp.mpf(i+1)       # (-1)^k(-p)_k/k!
    return c*mp.exp((p-k)*y)*mp.hyp2f1(-p,k-p,k+1,mp.exp(-2*y))
def P(m,j,k):
    r=mp.mpf(1)
    for i in range(j): r*=((m-i)**2-k*k)
    return r
def coeffs(m,phi):
    a=[]
    for j in range(m+1):
        k=m-j
        a.append((phi[k]-sum(a[i]*P(m,i,k) for i in range(j)))/P(m,j,k))
    return a
def test(m,p,y1,y2):
    L=[mp.log(h(y1,k,p)/h(y2,k,p)) for k in range(m+1)]
    ch=[mp.cosh(x)-1 for x in L]
    aL=[c*P(m,j,0) for j,c in enumerate(coeffs(m,L))]; ac=[c*P(m,j,0) for j,c in enumerate(coeffs(m,ch))]
    w=[ch[k]*(1-mp.mpf(k)/(m+1)) for k in range(m+1)]
    s=min(w[0]+2*mp.fsum(w[k]*mp.cos(k*t) for k in range(1,m+1)) for t in [mp.pi*i/(8*m+8) for i in range(8*m+9)])
    return min(aL),min(ac),s/w[0]
eps=mp.mpf(10)**(-40)
w1=w2=w3=mp.inf
for m in range(1,10):
    for p in (mp.mpf(m),m+mp.mpf('0.01'),m+mp.mpf('0.5'),m+mp.mpf('2.3'),mp.mpf(6*m)):
        for y1,y2 in ((mp.mpf('0.01'),mp.mpf(0)),(mp.mpf(1),mp.mpf(0)),(mp.mpf(12),mp.mpf(0)),(mp.mpf('0.7'),mp.mpf('0.6')),(mp.mpf(4),mp.mpf('0.05'))):
            a,b,s=test(m,p,y1,y2)
            assert a>-eps and b>-eps and s>-eps,(m,p,y1,y2,a,b,s)
            w1=min(w1,a);w2=min(w2,b);w3=min(w3,s)
print("real p>=m: min coords L",mp.nstr(w1,3)," cosh L-1",mp.nstr(w2,3)," min relative sum",mp.nstr(w3,4))
# control p<m (outside the theorem; h_m may even be negative or the coefficient a_0<0)
for m,p in ((3,mp.mpf('2.5')),(4,mp.mpf('3.2')),(6,mp.mpf('5.1'))):
    a,b,s=test(m,p,mp.mpf(1),mp.mpf('0.2')); print("control m,p=",m,p,"min coord L",mp.nstr(a,4),"cosh L-1",mp.nstr(b,4),"sum",mp.nstr(s,4))
