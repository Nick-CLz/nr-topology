src = open('code/referee/U1-section9_s14_sturm.py').read().split('M = int(sys.argv[1])')[0]; exec(src)
rho = 4/C**2 - 1
def Pf(m, k): return lambda q: rho*q**2 + 2*m*q - (m*m - k*k)
# false statements: kappa <= beta on (0,2] for m-k even ; beta <= kappa on (0,2] for m-k odd ; Step 1 with 0.99 ; (i) with 1.9/(C+2) ; (ii) with 1+1/(2m-1) ; (ii) lower with 1.05 kappa <= beta
for (m, k) in ((5, 1), (6, 2), (8, 0)):
    b = beta(m, k); P = Pf(m, k); print((m, k), 'kappa <= beta on (0,2], m-k even :', nonneg_on(sp.cancel(P(b)), Q(0), Q(2)))
for (m, k) in ((5, 2), (6, 1), (8, 3)):
    b = beta(m, k); P = Pf(m, k); print((m, k), 'beta <= kappa on (0,2], m-k odd  :', nonneg_on(-sp.cancel(P(b)), Q(0), Q(2)), '| beta - kappa <= 1.9/(C+2):', either(sp.cancel(b - Q(19, 10)/(C + 2)), sp.cancel(P(b - Q(19, 10)/(C + 2))), Q(0), Q(2)))
for (m, k) in ((4, 0), (5, 2), (7, 1)):
    b = beta(m, k); P = Pf(m, k); mu = 1 + Q(1, 2*m - 1); print((m, k), 'beta <= (1+1/(2m-1)) kappa on [2,4]:', nonneg_on(-sp.cancel(P(b/mu)), Q(2), Q(4)), '| 1.2 kappa <= beta:', nonneg_on(sp.cancel(P(b/Q(6, 5))), Q(2), Q(4)))
b, b2 = beta(4, 3), beta(5, 3); print('(4,3) |beta_5-beta_4| <= 0.99:', nonneg_on(Q(99, 100) - (b2 - b), Q(0), None) and nonneg_on(Q(99, 100) + (b2 - b), Q(0), None))
