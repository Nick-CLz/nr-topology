import numpy as np
from math import factorial, lgamma
def gammas(m):
    G=[]
    for k in range(m+1):
        G.append([factorial(m)//(factorial(l)*factorial(l+k)*factorial(m-2*l-k)) for l in range((m-k)//2+1)])
    return G
class Sys:
    def __init__(s,m):
        s.m=m; s.n=m+1
        s.G=[np.array([float(x) for x in g]) for g in gammas(m)]
        s.k=np.arange(m+1)
        s.c=1-s.k/(m+1.0)
        s.d=(m*m-s.k**2)/m
        s.eps=np.where((m-s.k)%2==1,1.0,1/3)
        s.q=1.0/(2*m-3)
    def logg(s,C):
        # log g_k(C), stable: all coefficients positive; factor C^(m-k) or  C^(parity)
        out=np.zeros(s.m+1)
        for k in range(s.m+1):
            g=s.G[k]; N=s.m-k
            e=N-2*np.arange(len(g))
            t=np.log(g)+e*np.log(C)
            M=t.max(); out[k]=M+np.log(np.exp(t-M).sum())
        return out
    def beta(s,C):
        out=np.zeros(s.m+1)
        for k in range(s.m+1):
            g=s.G[k]; N=s.m-k
            e=N-2*np.arange(len(g))
            t=np.log(g)+e*np.log(C); t=np.exp(t-t.max())
            out[k]=(e*t).sum()/t.sum()
        return out
    def W(s,C): return np.sqrt(s.k**2+4/C**2*(s.m**2-s.k**2))
    def kappa(s,C): return (s.m**2-s.k**2)/(s.m+s.W(C))
    def Kprim(s,C):
        m=s.m;x=s.k[:-1].astype(float)
        W=s.W(C)[:-1]
        out=np.zeros(m+1)
        out[:-1]=m*np.log(W+m)-(m-x)/2*np.log(W-x)-(m+x)/2*np.log(W+x)
        return out
    def K(s,C1,C2): return s.Kprim(C1)-s.Kprim(C2)
    def L(s,C1,C2): return s.logg(C1)-s.logg(C2)
