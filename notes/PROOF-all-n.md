# Proof of the pair criterion PC(n) for every n, hence of the Nikolov–Rafailov conjecture for all n and all H >= 0

Written 2026-12-26. Status: complete written argument by the coordinator, every step re-derived by hand and tested
(exactly where possible, see "Checks"). NOT YET independently refereed. Until that is done, say "proof found, under verification".

Notation: m = n-1, c_k = 1 - k/n, (a)_s rising factorial, y_1 > y_2 >= 0, D = y_1 - y_2,
h_k(y) = [e^{ik phi}] (2 cosh y + 2 cos phi)^m > 0, L_k = log h_k(y_1) - log h_k(y_2) (so L_m = 0),
F_n(theta) = sum_{|k|<=m} c_|k| e^{ik theta} >= 0 (Fejer), V_0 = cosh(mD) + 2 sum_{k=1}^m c_k cosh(L_k) cos(k theta).

**Theorem.** For all n >= 2, y_1 > y_2 >= 0 and all theta:  V_0 >= F_n(theta) + cosh(mD) - cosh(L_0) > 0.
So PC(n) holds for every n (in the strict form), and by prop:criterion and thm:transfer of the paper NR(n,H) holds for all n and all H >= 0.

## Step 1. log h_k is a completely monotone function of k^2

For kappa >= 0, y > 0 put u(y;kappa) = e^{(m-kappa) y} sum_{b=0}^m [(-m)_b (kappa-m)_b / ((kappa+1)_b b!)] e^{-2by}.
- u(.;k) = h_k / binom(m,k) for k = 0..m.
- u'' - 2m coth(y) u' + (m^2 - kappa^2) u = 0 (compare coefficients: a_b * 4b(b+kappa) = a_{b-1} * 4(m-b+1)(m-kappa-b+1)).
- psi = u / sinh^m(y) solves psi'' = (nu + m(m+1)/sinh^2 y) psi with nu = kappa^2, and psi ~ 2^m e^{-kappa y} at infinity.
  psi > 0 on (0,oo): after its largest zero psi would be positive, convex and increasing, hence unbounded.
- Q(y;nu) := -psi'/psi. With W = psi d_nu psi' - psi' d_nu psi we have W' = psi^2, W(oo) = 0 (nu > 0), so
  d_nu Q(y;nu) = int_y^oo (psi(v;nu)/psi(y;nu))^2 dv = int_y^oo exp(-2 int_y^v Q(w;nu) dw) dv > 0.
- Induction on j: (-1)^{j-1} d_nu^j Q >= 0 for all j >= 1, y > 0, nu > 0. (Differentiate the last formula j times; by Faa di Bruno
  every term of (-1)^j d_nu^j e^g, g = -2 int Q, is a product of the nonnegative quantities (-1)^i d_nu^i g, 1 <= i <= j, and e^g.)
- b(y;nu) := u'/u = m coth y - Q(y;nu). So (-1)^j d_nu^j b >= 0 for j >= 1; and b(y;m^2) = 0, so b >= 0 on [0,m^2].
Hence, for y_1 > y_2 > 0, L(nu) := int_{y_2}^{y_1} b(y;nu) dy = log u(y_1;sqrt nu) - log u(y_2;sqrt nu) satisfies L(k^2) = L_k, L(m^2) = 0 and
(-1)^j L^{(j)} >= 0 on (0,m^2] for all j >= 0. The function cosh(z) - 1 has only nonnegative derivatives on z >= 0; so
**phi(nu) := cosh(L(nu)) - 1 satisfies (-1)^j phi^{(j)} >= 0 on (0,m^2] for all j >= 0, is continuous on [0,m^2], and phi(m^2) = 0.**

## Step 2. Newton interpolation at the nodes nu_i = (m-i)^2, i = 0..m

phi(k^2) = sum_{j=0}^m a_j prod_{i<j} ((m-i)^2 - k^2) for k = 0..m, a_j = (-1)^j phi[nu_0,...,nu_j] = (-1)^j phi^{(j)}(xi)/j! >= 0, a_0 = 0,
and prod_{i<j}((m-i)^2 - k^2) = j!^2 binom(m-k,j) binom(m+k,j). Therefore

  V_0 = [cosh mD - cosh L_0] + F_n(theta) + (1/n) sum_{j=1}^m a_j j!^2 Q_j(theta),
  Q_j(theta) = sum_{|k|<=m-j} (n-|k|) binom(m-|k|,j) binom(m+|k|,j) e^{ik theta}.

L_0 < mD because h_0'/h_0 is an average of the numbers 2b-m <= m, not all equal to m. (y_2 = 0 follows by continuity.)
It remains to show Q_j >= 0.

## Step 3. Q_j is a sum of squares

With lambda = j+1, N = m-j:  Q_j = (j+1) T_N, T_N = sum_{|k|<=N} (lambda+1)_{N-|k|} (lambda)_{N+|k|} / ((N-|k|)! (N+|k|)!) e^{ik theta}.
(N = 0: T = 1. Let N >= 1.)

**Proposition.** For real lambda >= 1 and N >= 1, with mu = (lambda+1)/2 and q_i = (lambda+1)_i / i!:
  T_N(theta) = sum_{i=0}^N kappa_i [C_i^{(mu)}(cos(theta/2)) / C_i^{(mu)}(1)]^2,   kappa_N > 0, kappa_{N-1} = 0, kappa_i >= 0.

(a) With t = sin^2(theta/2), g(k) = (lambda)_{N-k} (lambda)_{N+k} / ((N-k)!(N+k)!):  lambda T_N = (lambda+N) sum g(k) e^{ik theta} - sum |k| g(k) e^{ik theta},
  sum g(k) e^{ik theta} = C_{2N}^{(lambda)}(cos(theta/2)) = (lambda)_N (lambda+1/2)_N / (N! (1/2)_N) * 2F1(-N, N+lambda; lambda+1/2; t),
  sum |k| g(k) e^{ik theta} = (lambda)_N (lambda)_{N+1} / (lambda N! (N-1)!) * 3F2(-N, N+lambda, 1; 1/2, lambda+1; t).
  Proof of the second: cos(k theta) = 2F1(-k,k;1/2;t). Put p_s(k) = (k+s-1)!/(k-s)!, tt(k) = (N+k)(N-k+lambda) g(k), P_s(k) = (k-s) p_s(k). Then
  tt(k+1) = (N-k)(N+k+lambda) g(k) and tt(k)P_s(k) - tt(k+1)P_s(k+1) = g(k) p_s(k) [2(lambda+s) k^2 - 2 s N(N+lambda)]; summing over k,
  and with p_{s+1} = (k^2-s^2) p_s, one gets for A_s = sum_k k^2 g p_s:  A_{s+1} = (s+1)(N-s)(N+lambda+s)/(lambda+s+1) A_s, A_0 = tt(1)/(2 lambda).
(b) Clausen: [C_i^{(mu)}(cos phi)/C_i^{(mu)}(1)]^2 = 3F2(-i, i+2mu, mu; 2mu, mu+1/2; sin^2 phi). Inversion (gamma = 2 mu, a_s = (mu)_s/((2mu)_s (mu+1/2)_s)):
  a_s t^s = sum_{i<=s} (-1)^i binom(s,i) / ((gamma+i)_i (gamma+2i+1)_{s-i}) * 3F2_i(t).
(c) Put M = N - i. The coefficient of the i-th square is, with
  Phi_1 = 4F3(-M, N+lambda+i, lambda+1+i, lambda/2+1+i; lambda+1/2+i, (lambda+1)/2+i, lambda+2i+2; 1),
  Phi_2 = 4F3(-M, N+lambda+i, 1+i, lambda/2+1+i; 1/2+i, (lambda+1)/2+i, lambda+2i+2; 1) (both balanced),
  a combination of Phi_1 and Phi_2. Whipple's transformation with a = N+lambda+i, d = lambda+2i+2 gives Phi_1 = (1/2+i)_M/(lambda+1/2+i)_M * Phi_2, so
  kappa_i = [(lambda)_N (lambda+N) / (lambda N!)] * [(-1)^i (-N)_i (N+lambda)_i (lambda/2+1)_i / (i! (lambda+1+i)_i ((lambda+1)/2)_i)]
            * [(lambda+1/2+i)_M / (1/2)_N] * i! (q_i - q_{N-1}) * Phi_1.
  Here (-1)^i(-N)_i > 0; q_i is increasing, so q_i - q_{N-1} is > 0, = 0, < 0 for i = N, i = N-1, i <= N-2. For i = N, Phi_1 = 1.
(d) For M >= 2, Whipple's transformation with a = lambda/2+1+i, d = lambda+2i+2 gives
  Phi_1 = ((lambda-1)/2)_M (-1/2)_M / ((lambda+1/2+i)_M ((lambda+1)/2+i)_M) * Psi,
  Psi = sum_{s=0}^{M-2} (-M)_s (2-M)_s (i+1)_s (lambda/2+1+i)_s / ( (lambda+2i+2)_s (3/2-M)_s ((3-lambda)/2-M)_s s! ).
  For s <= M-2 each of (-M)_s, (2-M)_s, (3/2-M)_s, ((3-lambda)/2-M)_s has sign (-1)^s: all terms of Psi are positive. Since (-1/2)_M < 0 and
  ((lambda-1)/2)_M >= 0, Phi_1 <= 0. Hence kappa_i >= 0 for i <= N-2. QED

## Checks run by the coordinator (scratch scripts, to be cleaned up into code/check_allN.py)
- kappa_i formula and the sum-of-squares identity: exact rational arithmetic, 1190 coefficients (10 values of lambda, N <= 14), all equal, all >= 0.
- Newton coefficients a_j: 1660 values for n up to 60 at 300-400 digits, all positive (at 50 digits rounding noise appears for n = 40).
- Taylor coefficients of L at nu = m^2: 48 triples (m,y_1,y_2), 24 coefficients each, 80 digits, all positive.
- Final inequality sum c_k (cosh L_k - 1) e^{ik theta} >= 0: 68607 points, n <= 40, 50 digits, no violation; minimum of the ratio to cosh L_0 - 1 is 0.0125.
