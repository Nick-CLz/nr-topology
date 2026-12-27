# the vector for N=59, m=58 printed in the proof of Prop 8.5(ii); my own check with interval-free high precision
import mpmath as mp
mp.mp.dps=60
r=[0.95837,0.97577,0.98239,0.98544,0.98788,0.98986,0.99190,0.99400,0.99513,0.99553,0.99589,0.99634,0.99697,0.99782,0.99912,1.00000,0.99994,0.99992]
rs="0.95837 0.97577 0.98239 0.98544 0.98788 0.98986 0.99190 0.99400 0.99513 0.99553 0.99589 0.99634 0.99697 0.99782 0.99912 1.00000 0.99994 0.99992".split()
ts="1.18042 1.08551 0.99311 0.90321 0.81821 0.73873 0.66379 0.59386 0.52800 0.46496 0.40428 0.34585 0.28929 0.23428 0.18065 0.12866 0.07711 0.02562".split()
r=[mp.mpf(x) for x in rs]; t=[mp.mpf(x) for x in ts]
a=mp.mpf('0.83095'); c=23; m=58; N=59
print('coords',c+2*len(r))
e=[mp.mpc((1-x*x)/(1+x*x),2*x/(1+x*x)) for x in t]
psi=[2*mp.atan(x)*180/mp.pi for x in t]
print('angles',[mp.nstr(x,5) for x in psi]); print('steps',mp.nstr(min(psi[i]-psi[i+1] for i in range(17)),5),mp.nstr(max(psi[i]-psi[i+1] for i in range(17)),5))
# coordinates a (c times), -r_j e^{+-i psi_j}
def S(k,p,r):
    return c*a**(k+2*p)+sum(2*(-1)**k*(r[j]**(k+2*p))*mp.re(e[j]**k) for j in range(18))
# solve S_{58,0}=0 for r_18
rest=c*a**m+sum(2*(-1)**m*r[j]**m*mp.re(e[j]**m) for j in range(17))
coef=2*(-1)**m*mp.re(e[17]**m)
val=-rest/coef
print('r18^58=',mp.nstr(val,10)); r[17]=val**(mp.mpf(1)/m); print('r18=',mp.nstr(r[17],15))
bad=[];mg=1
for k in range(1,m):
    v=[S(k,p,r) for p in range(0,m-k+1)]
    if not(max(v)>0 and min(v)<0): bad.append(k)
    mg=min(mg,max(v),-min(v))
print('bad k',bad,'smallest margin',mp.nstr(mg,5),'S58',mp.nstr(S(58,0,r),5))
