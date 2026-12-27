# Exact check of every constant in Steps 3 and 4 of the proof of Proposition 9.7
from fractions import Fraction as Fr
import sympy as sp

x, r, t, nu = sp.symbols('x r t nu', real=True)
R = sp.Rational
print("x(9/8-x) max =", sp.Rational(9, 16)**2, "=81/256:", R(9, 16)**2 == R(81, 256))
# r>=1
print("B2 bound: 1+r-(r^2-1)/r^2 = r+1/r^2:", sp.simplify(1 + r - (r**2 - 1) / r**2 - (r + 1 / r**2)) == 0,
      " values at 1, 2:", (r + 1 / r**2).subs(r, 1), (r + 1 / r**2).subs(r, 2), " second derivative:", sp.diff(r + 1 / r**2, r, 2))
print("B1 at S=r:", sp.simplify((1 + r) * (1 - r / (1 + r))))
print("1-9/4*81/256 =", 1 - R(9, 4) * R(81, 256))
p = sp.expand(1 - (R(9, 8) - 2 * x) * x - R(9, 4) * x * (R(9, 8) - x))
print("poly r>=1:", p, " expected 1-117/32 x+17/4 x^2:", sp.expand(p - (1 - R(117, 32) * x + R(17, 4) * x**2)) == 0)
print("(117/32)^2 =", R(117, 32)**2, float(R(117, 32)**2), "< 17; min value of the poly:", 1 - R(117, 32)**2 / 17,
      "at x=", R(117, 32) / (2 * R(17, 4)), float(R(117, 32) / (2 * R(17, 4))))
# r<=1
print("(1+r)(1-r/2) =", sp.expand((1 + r) * (1 - r / 2)), " max over r:", sp.expand((1 + r) * (1 - r / 2)).subs(r, R(1, 2)))
print("max_r of 1+r+(1-r^2)/t - (1+1/t+t/4) = -(r-t/2)^2/t:",
      sp.simplify(1 + r + (1 - r**2) / t - (1 + 1 / t + t / 4) + (r - t / 2)**2 / t) == 0)
print("1+9/5+5/36 =", 1 + R(9, 5) + R(5, 36), float(1 + R(9, 5) + R(5, 36)))
print("d/dt(1/t+t/4) at t=1:", sp.diff(1 / t + t / 4, t).subs(t, 1), "(negative, hence decreasing on (0,1])")
print("1-3*81/256 =", 1 - 3 * R(81, 256))
print("1-(9/16)^2 =", 1 - R(9, 16)**2, "; 256/175-1/4 =", R(256, 175) - R(1, 4), float(R(256, 175) - R(1, 4)), "<= 5/4")
q = sp.expand(1 - R(9, 8) * x * (R(9, 8) - 2 * x) - x * (R(9, 8) - x) * (R(9, 4) + R(5, 4) * x**2))
q0 = 1 - R(243, 64) * x + R(9, 2) * x**2 - R(45, 32) * x**3 + R(5, 4) * x**4
print("poly r<=1:", q, " as printed:", sp.expand(q - q0) == 0)
print("9/2-45/32*9/16 =", R(9, 2) - R(45, 32) * R(9, 16), " 1899/512:", R(9, 2) - R(45, 32) * R(9, 16) == R(1899, 512))
print("(243/64)^2 =", R(243, 64)**2, " 4*1899/512 =", 4 * R(1899, 512), " 60768/4096:", R(60768, 4096) == 4 * R(1899, 512),
      " 59049/4096:", R(59049, 4096) == R(243, 64)**2, " less:", R(243, 64)**2 < 4 * R(1899, 512))
print("min of 1-243/64 x+1899/512 x^2:", 1 - R(243, 64)**2 / (4 * R(1899, 512)), "at x =", R(243, 64) / (2 * R(1899, 512)),
      float(R(243, 64) / (2 * R(1899, 512))))
print("true min of the quartic on [0,9/16]:")
crit = [c for c in sp.Poly(sp.diff(q0, x), x).nroots() if abs(sp.im(c)) < 1e-12 and 0 <= sp.re(c) <= 0.5625]
print("   ", [(c, q0.subs(x, c)) for c in crit], "end point:", float(q0.subs(x, R(9, 16))))
# Step 4
print("2/3*(9/8-2/3) =", R(2, 3) * (R(9, 8) - R(2, 3)), " 11/36:", R(2, 3) * (R(9, 8) - R(2, 3)) == R(11, 36))
print("1-13/4*11/36 =", 1 - R(13, 4) * R(11, 36))
print("1-(2/3)^2 =", 1 - R(4, 9), "; 5/4-9/5 =", R(5, 4) - R(9, 5))
print("largest nu for which 1-13/4*2/3*(nu-2/3)>=0:", R(2, 3) + R(6, 13), float(R(2, 3) + R(6, 13)), " i.e. m >=", float(1 / (R(2, 3) + R(6, 13) - 1)))
print("2x-nu at x=2/3:", R(4, 3) - R(9, 8))
