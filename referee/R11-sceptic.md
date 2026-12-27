# R11-sceptic: structural review of `paper/main.tex`

**Verdict: correct, with minor fixes.** I looked for a structural error (circular use, a statement used outside its range, a wrong
quantifier, a forbidden limit, a hidden parity or integrality assumption) and found none. All links of the chains of
Theorems thm:main, thm:negshift and thm:topneg fit together, and every hypothesis is provided by the link below it. The four
issues at the end concern only the wording of the abstract, the introduction and one theorem heading. No proof is affected.

Conventions. PROVED = derived again by hand, line by line. EXACT = rational arithmetic or computer algebra. NUMERICAL = floating
point, with the range stated. Line numbers refer to `paper/main.tex`. Scripts: `code/referee/R11-sceptic_*.py` (parts 1-11 and a
small library). Parts 1-4 and the library come from an interrupted earlier run of this task; I read them, reran them and answer
for them. One test there (G4d) failed because of its own crude truncation of the l-sum in eq:poisson, not because of the paper;
it is repaired. All scripts now pass. `code/check_proof.py` was looked at only after my opinion was formed.

---

## (1) Theorem thm:main

### Chain, backwards

| Statement (line) | Rests on | Do the hypotheses match? |
|---|---|---|
| thm:main, p = n-1 (760) | degree <= m; thm:fourier with H >= 0 | yes; the condition on x is void for H >= 0 |
| thm:main, p > n-1 (762-764) | thm:fourier; coefficient of order n; eq:hkseries; lem:ode(ii); formula for h_n(0) | yes. Order n may exceed p, but the text uses only the computation of lem:fourier, eq:hkseries (all k >= 0, y > 0), u(y;n) > 0 (all real kappa >= 0) and the formula for h_k(0), stated for every k >= 0. Y(r) = 0 forces H = 0, r = 1 because H >= 0 |
| thm:fourier (743), real p >= n-1, H > -1 | lem:fourier (k <= m <= p), lem:hk (f_k > 0), prop:criterion (w = r^p), thm:kernel, lem:f0 | yes; r = 0 is admissible because H > -1; lem:f0 needs p >= 1, true since p >= n-1 >= 1 |
| lem:f0 (267), p >= 1, H > -1 | Chebyshev; the involution r* = (1+H)/r | yes; for H < 0 the two parts of the admissible set are joined through Y(1-h) = Y(1+h) = 0 |
| prop:criterion (288) | F_n >= 0, F_n(0) = n, zeros of F_n | self-contained |
| thm:kernel (659), real p >= m, y >= 0 | lem:hk (continuity and positivity at y = 0), prop:monotone, "m <= p gives L >= 0 on [0,m^2]" (675), Faa di Bruno, thm:cosine | yes; for y > 0 positivity comes from lem:ode |
| prop:monotone (623), real p >= 1 | lem:ode, decay at infinity for nu > 0 | yes; eq:cm is needed only on the open interval |
| thm:cosine (93) | Newton interpolation, mean value theorem for divided differences, prop:Q | yes; continuity on the closed interval is used for a_0 and in Rolle's theorem |
| prop:Q (329) | eq:QT + thm:squares (lambda = j+1, N = m-j >= 1; lambda = 1 directly; Q_m = n), or prop:elementary (1 <= j < m) + Q_0 = nF_n | yes; both proofs cover all 0 <= j <= m |
| thm:squares (373), real lambda >= 1 | lem:GR, Clausen, lem:inversion, Whipple (twice) | yes; the parameter conditions of Whipple hold for all real lambda > 1, no integrality is used |

**No circularity.** lem:hk quotes lem:ode, which uses only eq:u. lem:stieltjes is not used for thm:main. Section 8 uses thm:main but not
conversely. thm:topology(iii) is quoted in Section 9 only as motivation.

Status: every link PROVED. In addition EXACT: eq:QT (m <= 12); thm:squares with eq:kappa2 and eq:second, including the signs of all terms
(54 cases, 9 rational lambda, among them 11/10); Whipple's formula (40 random parameter sets); prop:elementary with N, k, lambda free;
Q_j >= 0 for all 0 <= j <= m <= 16 (Sturm sequences); thm:cosine for the extremal functions (c-nu)_+^e, e in {m-1,m,m+1}, 406 cases,
n <= 8. NUMERICAL: V > F_n for 900 pairs of admissible radii, n in {2,3,4,6}, real p >= n-1, H in {-0.99,-0.5,-0.04,0,1}, including r = 1+-h.

### Does the argument prove too much?

| Change | Step that fails | Agreement with known facts |
|---|---|---|
| c_k replaced by 1 | F_n becomes the Dirichlet kernel: F_n >= 0 fails (-2.407 for n = 6) and F_n(0) = n fails, so prop:criterion stops at "V(r,r,.) = F_n >= 0"; thm:cosine is false already for phi = 1 | eq:toshow is then false as well: -1.14e-7 at n = 3, p = 2, theta = pi, against +2.50e-7 with c_k |
| real p slightly below n-1 | line 675, "Since m <= p": b(y;nu) < 0 for p^2 < nu <= m^2, so L(m^2) < 0 and phi' > 0 near m^2; eq:cm is violated (n = 4, p = 2.9; n = 3, p = 1.99, 1.9, 1.6) | n = 2, H = 0, p = 0.3: x = (0.5, -6.02427...) has vanishing first Fourier coefficient and is not a regular 2-gon. For p close to n-1 the kernel stayed positive on my grids; the paper says only "need not satisfy eq:cm" (l.1432), which is correct |
| integer p = n-2 | h_{n-1} = 0, so f_{n-1} > 0 fails | regular (n-1)-gon plus the origin gives a constant sum (n = 4..8) |
| h_k replaced by another positive family, g_k(C) with C < 2 | "L_k = L(k^2) with L from prop:monotone": beta_k is not monotone in k | the analogue of eq:toshow is false: -3.289 at n = 9, C_1 = 0.3, C_2 = 0.1, theta = pi. Hence Section 9 is really needed |
| H < -1 (n >= 3) | f_k > 0 fails: f_{m-1}(r) = m r^{m-1}(H+1+r^2) changes sign at r = sqrt(-1-H); the involution r* is lost | sqrt(-1-H) is exactly the radius of the counterexamples of prop:negative(i) |

---

## (2) Theorem thm:negshift

### Assembly
prop:negative(i) covers all H < -1; prop:negative(ii) covers all H >= -1 provided that calV > 0 for all C_1 > C_2 > 0; thm:kernelneg supplies this
for all n >= 3. Together this is exactly thm:negshift: same range of n, same H, x = 0 excluded. In (ii) the radii are not restricted by
admissibility, x_j = 0 is allowed (f_k(0) = 0 for k >= 1), H = -1 is included (f_k(r) = r^m g_k(r) > 0 for r > 0), and C(r) = C(s) with
r != s is treated separately (tau = 0).

### n >= 30, backwards from thm:kernelneg

| Link (line) | Range in which it is proved | Range in which it is used | ok |
|---|---|---|---|
| lem:decomp (1134) | n >= 3, all C_1 > C_2 > 0 | same | yes |
| lem:slack (1146) | n >= 8, all C_1 > C_2 > 0; tau_1 = 0 (C_2 >= 2) and tau_1 > 0 (including C_1 > 2 > C_2) separately | n >= 30 | yes |
| eq:tildebeta, eq:LamL (1114, 1124) | C < 2: lem:even(ii), lem:exponent(i) for nu = k^2 < m^2, b_e(.;m^2) = 0, lem:bobe for nu <= m^2; C >= 2: by definition | all 0 <= k <= m | yes |
| prop:products (1186) | n >= 30, J >= 2, every zeta_j > 0 | J = 2i, i >= 1, through eq:Mexp | yes; J = 1 is never needed |
| Step 1: lem:KC (920) | C > 2 (positive kernel) and C = 2 (formula), abs(k) <= m | zeta_j >= 2 | yes |
| lem:KC from lem:stieltjes (682) | real p >= 1, y > 0, nu >= 0 | p = m, nu = k^2 | yes |
| Step 1, no zeta_j < 2 | thm:cosine for (m^2-nu)^J | J >= 2 | yes |
| Step 2: lem:exponent (1024) | 0 < C < 2, real nu < m^2 | nu = m^2x^2, 0 <= x < 1; analytic across x = 1 because b_e is defined for nu < m(m+1) | yes; nu is a real variable here and nothing depends on the parity of m-k |
| lem:computation (1238) | J >= 1, A_j positive and C^2 on [0,1) | as stated | yes |
| lem:elementary (1261) | m >= 29, J >= 2, sigma_j in the box | box supplied by eq:ranges | yes |
| lem:if (1219) | G nonincreasing, G(1) >= 0, lambda > 0 | omega(1) = omega'(1) = 0 because J >= 2, so G(1) = 0; lambda >= J | yes |
| lem:poisson (1202) | omega in C^2[0,1], omega(1) = 0 | as stated | yes |
| lem:even (973), principle (P) | nu < m(m+1) for positivity; f > 0 near 0 | positivity near C = 0 is checked from eq:bexp in every application | yes |

### n <= 29
n = 3, 4: direct estimate (942-946), brackets 2/3 and 2/9 (EXACT). 5 <= n <= 29: T(C) positive definite for all C > 0 implies calV > 0, through
thm:cosine for (m^2-nu)^{2i}, Fejer-Riesz and Schur. C >= 2: lem:KC and beta_0 < m. 0 < C <= 2: computation; it uses only that each beta_k is
nondecreasing. {3,4}, {5,...,29}, {30,...} cover all n >= 3.

**The computation, repeated independently** (part 5, written from the text, nothing imported from the repository, EXACT): T(C) > 0 on (0,2] for
every n = 3..29 with 80-bit rounding (76 intervals for n = 28, 273 for n = 29), and again for n = 5..29 with another subdivision and 60 bits
(89 and 313 intervals). Self-tests: the elimination agrees with sympy on 400 random matrices; beta_k agrees with its definition; an LDL^T
decomposition without rounding confirms C = 1/2, 3/4, 3/2 for n = 29; the criterion refuses n = 30 at C = 0.745 and a too long interval for n = 29.
For n = 30, C = 0.745 the exact Rayleigh quotient of an integer vector is -6.84e-4, as line 963 says. The authors' program, run by me, also
succeeds for n = 3..29, with 373 intervals for n = 29, the number in the text.

Status of the other links: all PROVED (every displayed formula in Steps 1-9 of lem:exponent, lem:bobe, both brackets of lem:slack, all
constants in lem:elementary, eq:ranges). EXACT: the same identities with all parameters free (part 8, 61 checks); lem:elementary at 12000
rational points, m >= 29, minimum of lhs/sigma 0.081. NUMERICAL: lem:exponent (i)-(iv) at 452 points (m in [2,60], C in (0.01,1.995), nu from
-40m^2 to m^2); eq:poisson (relative error 1.6e-8); M_J >= 0 for 30 random zeta, n in {30,31,41}; calV > F_n for 16 values of n in [3,90]
with local minimisation; calV >= F_n + M + S with M >= 0, S > 0 for 56 pairs.

**Direct attack on the statement** (NUMERICAL, part 11): for n = 6, 7, 8, H in {-1,-0.999,-0.7,-0.2} and three norms, 1467 converged searches
from structured starts found only regular n-gons. The same search at H = -1.4 finds irregular solutions at once (38 of 41, 57 of 60, 40 of 40).

### Does the argument prove too much?
- **n = 14 (m = 13).** All links hold except lem:elementary. At the admissible point J = 2, sigma_1 = sigma_2 = 1/2 its left side is 0 at x = 1/2 and
  -821/601250 < 0 at x = 12/25 (EXACT). So the argument of Sections 9.3-9.5 does not give n = 14; Section 9.2 does. Over the whole box the
  minimum is negative for m = 13 and positive for 14 <= m <= 29 (NUMERICAL), in agreement with rem:threshold.
- **H < -1.** thm:kernelneg does not contain H and stays true. The failure is in prop:negative(ii), at "As H+1 >= 0, the functions f_k are
  positive": for m-k odd f_k vanishes at r = sqrt(-1-H). The bound abs(d log C/d log r) <= 1 fails too.
- **c_k = 1 (a = 0).** F_n >= 0 and thm:cosine fail, hence also Section 9.2 and Step 1: sum over abs(k) < m of (m^2-k^2)^2 e^{ik theta} is negative
  somewhere for m = 12 (EXACT). lem:elementary fails as well: -7/3 at x = 1/2, J = 2, sigma_j = 1 (EXACT).

---

## (3) Theorem thm:topneg

**Use of facts proved only for H >= 0.** Three such facts occur, all legitimately. (a) thm:main is used for H >= 0 only; for -1 <= H < 0 the text uses
thm:negshift. (b) The positive sign of the determinant is taken from thm:topology(i) for H >= 0 and carried to [-1,infinity) by continuity;
this needs that the determinant has no zero, i.e. lem:nondeg for G_k with H+1 >= 0, which holds. (c) prop:square is used only for
Psi(.;beta,0) = Phi(.;0,beta), where it is proved for all beta in [0,1]. The proof of lem:local uses only C^1 dependence and the kernel property.

**Compactness.** Put h = 1+H >= 0, rho = norm of x, beta = h/(h+rho^2), c = rho^2/(h+rho^2)^2, s = c/(1+c). All limits, including H -> -1 with
rho -> 0 or infinity, lie in the square (PROVED):

| Regime | Limit (beta,s) | Case of lem:square2 |
|---|---|---|
| h = 0 or h << rho^2, rho -> 0 | (0,1) | s = 1 |
| h ~ K rho^2, rho -> 0 | (K/(1+K), 1) | s = 1 |
| rho^2 << h << rho -> 0 | (1,1) | s = 1 |
| h ~ K rho, rho -> 0 | (1, 1/(1+K^2)) | beta = 1, 0 < s < 1; kernel calV |
| h >> rho, h >> rho^2 | (1,0) | s = 0 |
| rho -> infinity, h = O(rho^2) | (beta,0) with beta < 1 | s = 0 |

The four cases of lem:square2 cover [0,1]^2 without gaps. The passage from Psi to E_k uses (1+c)^{l_k} >= 1 in the right direction. In the case
s = 1 the number of odd m-k with 1 <= k <= m is at most m/2, and m >= 2 makes m^2-m positive, so n >= 3 is used where it is stated.

EXACT: eq:EPsi, eq:EPhi, both inverse charts, c = alpha beta (1-beta), m <= 7, including H = -1 and a point x_j = 0. NUMERICAL: 2229 zeros of
Psi(.;beta,s) found for n = 3, 4, 5 on all faces, at all corners and inside: all regular; inf abs(Psi)/dist >= 0.90 (n = 3), 0.27 (n = 4); the
constant needed in the estimate, in 12 regimes of (h,rho), is at most 1.11, 3.64, 15.8 for n = 3, 4, 5; determinants positive for H >= -1,
n = 3..7. For n = 3, H = -1.7, rho^2 = 3(-1-H) I found 14 zeros modulo rotation (2 regular, 12 others) with index sum 2, the Euler number,
as part (ii) and the remark after the theorem predict.

---

## (4) Abstract and introduction against the proofs

Everything stated there is proved in the text, apart from the wording points below. In particular "if and only if H >= -1", "uniform in H >= 0", "for
n = 2 the statement holds for every real H", "p >= n-1 real, only the coefficients of orders 1,...,n-1", and the statements about where a
computation is used are all exactly covered.

---

## Issues (all minor)

1. **Abstract, l.39-40.** "for every function phi that is completely monotone up to order n-1 on (0,(n-1)^2) the cosine sum ... is
   nonnegative". thm:cosine (l.94) also assumes continuity on the closed interval, and the sum uses phi(0) and phi((n-1)^2). Read literally the
   sentence is false: phi = 1 on (0,(n-1)^2], phi(0) = 0 gives F_n(theta) - 1, which is -1 at theta = 2 pi/n.
   Fix: "for every continuous function phi on [0,(n-1)^2] that is completely monotone up to order n-1 on (0,(n-1)^2)".
2. **Introduction, l.140.** "For n <= 29 we use positive definite Toeplitz matrices, and for 5 <= n <= 29 a computation in exact arithmetic". For
   n = 3, 4 the proof (l.942-946) is a direct estimate without Toeplitz matrices. Fix: "For n <= 4 a direct estimate suffices, and for
   5 <= n <= 29 we use positive definite Toeplitz matrices and a computation in exact arithmetic".
3. **Outline, l.178.** "prove that the cosine sums of all products of the interpolated logarithmic derivatives are nonnegative". prop:products proves this
   for products of at least two factors (J >= 2) only; for a single factor with zeta_1 < 2 nothing is proved, because lem:elementary assumes J >= 2.
   Only even J is used (eq:Mexp), so no proof is affected. Fix: "of all products of at least two of the interpolated logarithmic derivatives".
4. **Heading of thm:main, l.77.** "for H=0 also [Hornung, AFTD, Ledger]" stands above both assertions, but the second one concerns real p > n-1, and by the
   paper's own l.192 the text AFTD treats integer exponents only. Fix: "for H=0 the first assertion also in ...". (I did not check these texts.)

Observations, no action needed. (a) l.916-918: that for C < 2 the beta_k(C) are not values at k^2 of a function with alternating
derivatives is explained only for C -> 0. It is true for every C < 2 and n >= 3: beta_m = 0, beta_{m-1} = 1 and beta_0(C) < beta_0(2) = m^2/(2m-1),
so convexity fails (PROVED; also EXACT on a grid for n = 3..14). (b) lem:elementary probably extends to m >= 14; that would leave n <= 14 for Section 9.2.

---

## Not verified
- All statements about the content of the cited texts (KN, Hornung, AFTD, Ledger, Shmalo, Khandhawit, Hartman, Bosuwan, Bosuwan-Ruengrot, Nikolov-Rafailov),
  hence all priority and credit statements, and the note on how the paper was produced.
- In rem:computer: the claims about programs of other referees (Q_j >= 0 for m <= 60; eq:core for n <= 12 and all y). I checked Q_j >= 0 exactly
  for m <= 16. All parts of `code/check_proof.py` ran without failure on this machine (part `large` with n = 607, 1500, 9000), and the counts printed agree
  with the numbers in the remark where I compared them; I read only some parts of that program.
- Whipple's, Clausen's and the quadratic transformation, Fejer-Riesz, Schur, Bernstein and Newton's identities were taken as classical (Whipple was tested
  exactly at random parameters).
- The zero searches are numerical, for n <= 8 (limit systems: n <= 5); they support the theorems but prove nothing.
