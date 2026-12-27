import numpy as np
from math import factorial
def ratio(m, k, C):
    l = np.arange((m - k)//2 + 1); e = m - 2*l - k; c = np.array([factorial(m)/(factorial(int(a))*factorial(int(a + k))*factorial(int(m - 2*a - k))) for a in l])
    T = c[:, None]*C[None, :]**e[:, None]; b = (T*e[:, None]).sum(0)/T.sum(0); return b/((m*m - k*k)/(m + np.sqrt(k*k + 4/C**2*(m*m - k*k))))
C = np.linspace(2, 4, 200001)
for m, k in ((4, 0), (5, 2), (7, 1), (5, 0), (8, 0), (8, 1), (12, 0)):
    r = ratio(m, k, C); print((m, k), 'max beta/kappa on [2,4] =', r.max(), 'at C =', C[r.argmax()], ' 1+1/(2m-1) =', 1 + 1/(2*m - 1), ' 1+1/(2m-3) =', 1 + 1/(2*m - 3))
