import numpy as np
exec(open('code/referee/T4-proof_b1_topo.py').read().split("mx=0;mx2=0")[0])
for n in range(3,13):
    m=n-1; wr=0
    for t in range(5):
        H=-1-rng.exponential(); R=np.sqrt(-1-H)
        if n%2==0:
            ph=rng.random(n//2)*2*np.pi; x=R*np.concatenate([np.exp(1j*ph),-np.exp(1j*ph)])
        else:
            x=R*np.exp(2j*np.pi*np.arange(n)/n); x[0]=-x[0]
        sc=np.array([sum(abs(gam(m,k,l)*R**(2*l+k)*(H+1+R*R)**(m-2*l-k)) for l in range((m-k)//2+1)) for k in range(1,m+1)])
        scale=n*max(R**m,1)*max(gam(m,k,l) for k in range(1,m+1) for l in range((m-k)//2+1))
        wr=max(wr,np.abs(E(x,H)).max()/scale, abs(np.linalg.norm(x)**2-n*(-1-H)))
    print(n,'max |E|/scale',wr)
