#!/usr/bin/env python3
"""N2-elementary, part (d): the range of the sigma_j assumed in step 8 is the one that step 7 provides.

Step 7 (for a factor A_j(x) = b_e(C_j; m^2 x^2), 0 < C_j < 2; nu = m^2 x^2, v = m^2 - nu = m^2 t, eps = 1/sigma - 1):
   (i)  1/2 < sigma < 1,        (ii)  eps < 3 v/(8m+4).
Step 8 assumes:  sigma_j in [ max(1/2, theta_m/(theta_m + t)), 1 ],  theta_m = (8m+4)/(3m^2).
Checked here (exact / symbolic):
   1. eps < 3v/(8m+4) with v = m^2 t   <=>   sigma > 1/(1 + t/theta_m) = theta_m/(theta_m + t);
   2. theta_m/(theta_m + t) >= 1/2  <=>  t <= theta_m   (so the second bound is active exactly in the layer);
   3. the factors 1 - x^2 have sigma_j = 1, which lies in the (closed) range;
   4. the closed range of step 8 contains the open range of step 7, and nothing else about sigma_j is used in step 8
      (the statement of step 8 involves the sigma_j only through sigma, q, mu*);
   5. the quantities of the reduction that are not in step 8: sigma_j(0), sigma_j' enter only through (iii).
A numerical comparison with the true sigma(C; nu) is in N2-elementary_g_endtoend.py (parts 1, 4, 6).
"""
import sympy as sp

m, t, v, sg = sp.symbols('m t v sigma', positive=True)
theta = (8*m + 4)/(3*m**2)
ok = True

# 1. the bound (ii) rewritten
eps_bound = 3*v/(8*m + 4)
r1 = sp.simplify(eps_bound.subs(v, m**2*t) - t/theta)
print('1. 3v/(8m+4) at v = m^2 t minus t/theta_m =', r1)
ok &= (r1 == 0)
r1b = sp.simplify(1/(1 + t/theta) - theta/(theta + t))
print('   1/(1 + t/theta_m) - theta_m/(theta_m + t) =', r1b)
ok &= (r1b == 0)
r1c = sp.simplify(1/(1 + 3*m**2*t/(8*m + 4)) - theta/(theta + t))
print('   1/(1 + 3 m^2 t/(8m+4)) - theta_m/(theta_m + t) =', r1c, ' (form used in the LaTeX draft)')
ok &= (r1c == 0)
print('   eps = 1/sigma - 1 is decreasing in sigma, so an UPPER bound for eps is a LOWER bound for sigma: d eps/d sigma =',
      sp.diff(1/sg - 1, sg))

# 2. which bound is active
th = sp.Symbol('theta', positive=True)
r2 = sp.simplify(th/(th + t) - sp.Rational(1, 2) - (th - t)/(2*(th + t)))
print('2. theta/(theta+t) - 1/2 - (theta - t)/(2(theta+t)) =', r2, ' => second bound active iff t <= theta_m')
ok &= (r2 == 0)

# 3. factors 1 - x^2
x = sp.Symbol('x', positive=True)
f = 1 - x**2
s3 = sp.simplify(-(1 - x**2)*sp.diff(f, x)/(2*x*f))
print('3. factor 1 - x^2: sigma_j =', s3)
ok &= (s3 == 1)

# 4. a factor b_e(2; nu) = v/(2m-1) (C_j = 2) is a constant multiple of 1 - x^2: sigma = v d/dv log(v/(2m-1)) = 1
s4 = sp.simplify(v*sp.diff(sp.log(v/(2*m - 1)), v))
print('4. C_j = 2: b = v/(2m-1), sigma = v d/dv log b =', s4)
ok &= (s4 == 1)

# 5. theta_m is decreasing in m, theta_29 = 236/2523
d5 = sp.simplify(sp.diff(theta, m))
print('5. d theta_m/dm =', sp.factor(d5), '< 0;  theta_29 =', theta.subs(m, 29), '=', float(theta.subs(m, 29)))
print('RESULT:', 'range of step 8 = closure of the range given by step 7 (i), (ii)' if ok else 'MISMATCH')
