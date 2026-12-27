import numpy as np
def mn(m,z,th):
    k=np.arange(m+1); n=m+1
    W=np.sqrt(k*k+4/z**2*(m*m-k*k)) if z>0 else None
    p=(m*m-k*k)/(m+W) if z>0 else np.sqrt(m*m-k*k)
    c=(1-k/n)*p; c=c/c[0]; c[1:]*=2
    v=np.cos(np.outer(th,k))@c
    return v.min(),th[v.argmin()]
th=np.linspace(0,np.pi,20001)
for m in range(2,60):
    b=min((mn(m,z,th)+(z,)) for z in [0,1e-3,1e-2,0.03,0.1,0.3,0.6,1,1.5,2,3,4])
    if m<30 or b[0]<0.002: print(m,b)
for m in [100,200,400,1000]:
    print(m,min((mn(m,z,th)+(z,)) for z in [0,1e-3,1e-2,0.1,1,4]))
