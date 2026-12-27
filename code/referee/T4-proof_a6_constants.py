from fractions import Fraction as F
# varrho <= (1/2)(3/2)^(14/13) < 0.774  <=> (3/2)^14 < (1.548)^13
print('0.774 ok:', F(3,2)**14 < F(1548,1000)**13, float(0.5*1.5**(14/13)))
b=F(8,256)+F(31,36)*8*F(774,1000)**8
print('bracket m=8:',float(b), b<F(92,100))
# decrease: ratio of m*x^m
print('ratio 2^-m:',float(F(9,8)*F(1,2)),' ratio .774:',float(F(9,8)*F(774,1000)))
print('factor: (3/2)^(-m/4)<=4/9 at m=8:', F(3,2)**-2==F(4,9))
# sum of c_k, 1<=k<m/2
for m in range(8,400):
    n=m+1
    ks=[k for k in range(1,m) if 2*k<m]; h=len(ks)
    s=sum(F(n-k,n) for k in ks)
    assert s==h-F(h*(h+1),2*(m+1)) and 2*h<=m-1 and s<=F(3*(m-1),8)<=F(3*m,8)
    assert sum(F(n-k,n) for k in range(1,m+1))==F(m,2)
    # increasing in h
    f=lambda h:h-F(h*(h+1),2*(m+1))
    assert all(f(i)<f(i+1) for i in range(0,h))
print('4/9*1/2+5/9*3/8 =',F(4,9)*F(1,2)+F(5,9)*F(3,8),' (=31/72)')
# d_k<=3m/4 for k>=m/2
assert all(F(m*m-k*k,m)<=F(3*m,4) for m in range(8,200) for k in range(m+1) if 2*k>=m)
# alternative with (4/3)(3/4)^m
print('alternative bracket', float(F(1,32)+F(31,36)*8*F(4,3)*F(3,4)**8))
# L<=7/10 M ; constants
print(F(1,2)+F(1,8)<F(7,10), F(3,5)*F(14,13)<F(7,10), F(7,10)**2<F(1,2))
