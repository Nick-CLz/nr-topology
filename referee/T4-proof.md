# T4-proof

(Report returned by the referee; saved by the coordinator; only local paths were shortened. Line numbers refer to the version of the paper that the referee read.)

**Part:** Sections 9.4 and 9.5 (paper.tex lines 1573-1705): proof of Theorem 9.1 (cases C_1<=4 and C_1>=4), Remark 9.8, the chart (a,beta,s), eq:Psi, eq:EPsi, Lemma 9.9, proof of Theorem 1.5

**Verdict:** correct after minor corrections

## Findings

1. **unclear** — Remark 9.8 (line 1639): "the condition m>=8 was used in Proposition 9.7 and in the last case"

   *Problem.* The list is incomplete. m>=8 is also used throughout the case C_1<=4: q<=1/13, 1/2+1/8<7/10, (3/5)(14/13)<7/10, 7/36-8/(9m)>=1/12, and "For m>=8 we have ..." in the bounds for B and C.

   *Correction.* Write: "... the condition m>=8 was used in Proposition 9.7, in the numerical estimates of the case C_1<=4 (where m>=6 would be enough), and in the last case."

   *How verified.* By hand, repeating the displayed estimates for m>=6. For m=6: q=1/9, A>=7/36-8/54=5/108>0, (m-1)(5m+8)/(18m^2)=190/648<3/10, m^2-6m+2=2>0, B>=3/10, C>=16/25-(18/25)(19/9)/4=0.26, L_k<=(2/3)M<(7/10)M.

2. **suggestion** — Proof of Theorem 1.5(i) (line 1698): "By Lemma 9.9 it applies to Psi"

   *Problem.* The preceding sentence names two hypotheses: Phi vanishes on (C\{0})a*, and eq:kernel holds. Lemma 9.9 speaks only of zeros on the unit sphere S, so it does not literally give the vanishing at zeta a* with |zeta|≠1. The fact is true, so this is a citation matter, not a gap.

   *Correction.* Write "By Lemmas 8.1 and 9.9 it applies to Psi": the system Psi(.;beta,s) has the form of Lemma 8.1, so it vanishes at every regular n-gon, not only at those in S.

   *How verified.* By hand: at a multiple of a labelled regular n-gon Psi_k is a constant times sum_j omega^{jk}=0. The proof of Lemma 8.3 was re-read with Psi in place of Phi; it uses nothing else, since Psi is a polynomial in a, conj(a), beta, s.

3. **unclear** — Section 9.5, first sentence (line 1643) "the letters beta, S, s, rho and sigma no longer have the meaning ...", and line 1663 "The points of the square [0,1]^2 with 0<s<1 and beta<1"

   *Problem.* The list of re-used letters is incomplete. tau is used for the variable of the radial polynomials and then for |eta(r)-eta(r')|, while in 9.1-9.4 tau=log(C_1/C_2), which is also meant in the case beta=1 of Lemma 9.9. eta was cosh(sqrt v) in 9.4 and is log(beta/r+(1-beta)r) here. c=||x||^2/D^2 occurs next to the weights c_k. The square [0,1]^2 is mentioned before it is said that its points are the pairs (beta,s).

   *Correction.* Add tau and eta to the list, say that c without an index is ||x||^2/D^2 while c_k=1-k/n as before, and write "The points (beta,s) of the square [0,1]^2 ...".

   *How verified.* By reading; no mathematical consequence.

4. **suggestion** — Section 9.4, case C_1<=4, lines 1591-1624 (eq:KLbounds, reduction to squares, eq:slack2, A, B, C, Sigma_0, Sigma_1, Sigma_2)

   *Problem.* Correct as written, but these lines can be replaced by a few lines that use only the convexity of cosh, if Lemma 9.3(i) is stated with the error bound 2/(C+2)=1-kappa_0(C)/m, which is also easier to prove.

   *Correction.* See simplifications (A) and (B).

   *How verified.* Proof by hand. Symbolic, exact rational and numerical checks (c1, c2, c3, c5, c6, c7 *.py in my folder).

5. **suggestion** — Section 9.4, case C_1>=4, lines 1626-1635

   *Problem.* Correct as written. The separate treatment of k>=m/2, the sum of c_k over k<m/2 and the factors 4/9, 3/8, 31/36 can be avoided by using the trivial bound beta_k<=m-k for k>=3.

   *Correction.* See simplifications (C).

   *How verified.* By hand; exact rational value at m=8 (0.4803<1/2); random numerical test for m=8..40.

6. **suggestion** — Proof of Theorem 1.5(i), lines 1694-1695 (determinant without zeros on [-1,infinity), positive for H>=0); also the proof of Theorem 1.3(i) and the first paragraph of Section 8.4

   *Problem.* Correct as written, but the deformation arguments are not needed: the computation in the proof of Lemma 8.1 already gives the sign of the determinant.

   *Correction.* See simplifications (D): add the sign to Lemma 8.1 and quote it in the three places.

   *How verified.* By hand. Numerically for n=3..13 and 28 pairs (beta,s) including corners and edges, the product formula agrees with log|det| to about 1e-14; the sign is always +1, also for H in {-1,-.999,-.7,-.3,0,1,5} and rho in {0.1,1,3}.

## What was checked

Every line of 9.4 and 9.5 was re-derived by hand. Scripts are in code/referee/T4-proof_*. I did not look at the authors' check programs or at older referee reports.

CASE C_1<=4
- Expansion of N(theta): dC/C=ds, F_n comes from i=0, the products have J=2i>=2 factors with arguments in (0,4], and m>=8, so Proposition 9.7 applies. V>N follows from eq:slack because L_m=K_m=0.
- eq:KLbounds follows from Corollary 9.4 and Lemma 9.3 with tau_1>0 (as C_2<2). It holds on all grids for m=8..12,15,30. The statements of Lemma 9.3 and Corollary 9.4 were tested for m=4..10,15,30,60.
- Reduction to squares: K_k<=(3/5)M and L_k<=(7/10)M for k<m. The convexity of eta gives cosh K_0-1<=Q K_0^2, and Hermite-Hadamard for eta' gives eta'(M^2/2)<=Q. All correct.
- Quadratic form: coefficients of tau_1^2, tau_1tau_2, tau_2^2 confirmed with sympy.
- Exact rational arithmetic for m=8..400: sum c_k d_k=(m-1)(5m+2)/12, sum c_k=m/2-1/(m+1), the bounds for Sigma_0, Sigma_1, Sigma_2, A>=7/36-8/(9m)>=1/12, B>3/10, C>1/4, and the inequalities with 3/10 and 1/4. Monotonicity and last values of c_k and c_kd_k were checked for m=8..199. The alternating-sum bound was checked by hand for both parities.

CASE C_1>=4
- [2,4] lies in [C_2,C_1], and the bound for L_k is right.
- (3/2)^14<1.548^13 exactly, so varrho<0.774.
- The factor 4/9 needs m>=8. The sum of c_k over 1<=k<m/2 is at most 3(m-1)/8. (4/9)(1/2)+(5/9)(3/8)=31/72.
- m2^{-m} and m(0.774)^m decrease for m>=8. The final bracket at m=8 is 0.91857<0.92 (exact rationals).

NUMERICAL TESTS (m = 8, 9, 10, 15, 30)
- Largest right side / left side of eq:slack: 0.4337, 0.4333, 0.4330, 0.4326, 0.4327, at C_2->2-, C_1 about 2.0-2.1. With 1 subtracted from the two leading cosh terms, as in the reduction.
- Largest ratio for eq:slack2: 0.8756, 0.7870, 0.8615, 0.7959, 0.8241 (=1-A).
- Theorem 9.1, minimum over all C_1>C_2>0 and theta of V/(cosh(m tau)-1): 0.18527, 0.16049, 0.14800, 0.09778, 0.04957, approached for C->infinity, C_1/C_2->1, theta=2 pi j/n nearest to pi.
- Region C_2<2, C_1<=4: that minimum is at least 0.727, and N>=F_n on the grid.
- Region C_1>=4: 2 sum c_k cosh L_k/(e^{m tau}/2) is at most 0.535, against the paper's bound 0.916.

REMARK 9.8: the statement for n<=5 is correct (eq:smallV with ell=tau, |L_k|<=(m-k)tau). See the finding on m>=8.

SECTION 9.5
- Bijection and inverse, c=alpha beta(1-beta), eq:EPsi, Psi(a;beta,0)=Phi(a;0,beta) and the description of the limit points were derived by hand and tested for n=3..11, including H=-1 and points with a zero coordinate.
- Lemma 9.9: the four cases cover [0,1]^2, and the hypotheses of Lemma 8.1 and Proposition 3.1 hold in each (f_k(0)=0, positivity on (0,infinity), n>=9 for Theorem 9.1, Remark 8.8 for n<=8).
- Case beta=1: f_k/w=c^{(m-k)/2}g_k(1/(sqrt c r)) confirmed.
- Case s=1: there are floor(m/2) odd indices, and V>=(m^2-m)(cosh l-1) holds in 4000 random tests (minimum ratio 1.027).
- Search for irregular zeros of Psi on the closed square, including edges and corners, for n=3..10: every converged run gave a regular n-gon.
- Theorem 1.5(i): kernel, index and continuity in H on [-1,infinity) are correct. The estimate follows because (1+c)^{l_k}>=1. Sampled constants for n=3,4,5 are finite (about 1.26, 4.09, 15.7).
- Theorem 1.5(ii): the points are zeros of the right norm (n=3..12, several H<-1). For even n the quotient argument gives infinitely many classes. The final equivalence and the last remark (division by (1+c)^{2l_k}) are correct.
- No circular use of results was found.

## What was not checked

- The proof of Proposition 9.7 (Poisson summation, integrating factor). Only its consequence N>=F_n was tested numerically.
- The paper's own proof of Lemma 9.3(i), and the initial values m=3 in Lemma 9.3(ii). The statements were tested numerically, and the inductive step of the upper bound in (ii) was re-derived.
- The proofs of Theorems 1.1 and 7.1, Proposition 8.2, Proposition 8.5(i) and Remark 8.8. I checked only that their statements are applied correctly.
- The definition and value of the Euler number, taken from Section 8.
- The numerical minimisations are floating-point grids with local refinement, not rigorous enclosures. The zero searches use random starts, and some runs for n>=5 did not converge (for n=10 only 23 of 90 did).
- I did not check how adopting the simplifications would affect the Lean files or the check program. Remark 10.5 mentions A, B, C and eq:barrier and would have to be adapted.
- I changed nothing outside my folder. During my work code/check_proof.py and code/run_all_checks.sh began to appear as modified in git status; that was not done by me.

## Possible simplifications

All of these are optional. I proved each by hand; the numerical and exact checks are named.

(A) CASE C_1<=4: replaces lines 1591-1624.
Note kappa_0(C)=mC/(C+2), and kappa(C;x) is nonincreasing in x (its x-derivative is -x/W), so 0<=K_k<=K_0. Put
  E = tau - K_0/m = int_{C_2}^{C_1} 2/(C+2) dC/C > 0.
Then |L_k-K_k|<=E for k<m:
 - on C<=2 by (B) below;
 - on [2,C_1] by Lemma 9.3(ii): the integral of |beta_k-kappa_k| is at most q int kappa_0 dC/C = qm log((C_1+2)/4) <= (2/3)log((C_1+2)/4) <= log(C_1/2)-log((C_1+2)/4) = int_2^{C_1} 2/(C+2) dC/C. This uses the last inequality of Corollary 9.4 and qm=m/(2m-3)<=2/3 for m>=6.
Since cosh is even, convex, and increasing on [0,infinity),
  |cosh L_k-cosh K_k| <= cosh(K_k+E)-cosh K_k <= cosh(K_0+E)-cosh K_0 <= (1/m)[cosh(K_0+mE)-cosh K_0] = (1/m)[cosh(m tau)-cosh K_0].
As 2 sum_{k=1}^{m-1}c_k = m-2/(m+1) < m, eq:slack follows.
No epsilon_k, e_k, K-bar_k, Q, eta, A, B, C, Sigma_i or alternating sums are needed. Tested for m=6..10,15,30,60 on grids and m=8..40 at random points: |L_k-K_k|/E<1 and the final ratio is at most 0.52.

(B) LEMMA 9.3(i) can be replaced by: for 0<C<=2 and 0<=k<=m, |beta_k-kappa_k| <= 2/(C+2).
Lemma 9.3(i) is used only in eq:KLbounds, so nothing else is lost. The proof needs no comparison principle, no parity cases and no eq:kappadot, eq:barrier, eq:Rke.

Step 1: 0 <= dot beta_k <= 2 beta_k for all C>0.
 - Let g_k=sum_j q_jC^j, and let <.> be the mean over j with weights q_jC^j. Then beta_k=<j> and dot beta_k=<j^2>-<j>^2>=0.
 - By eq:odeC, (j+2)q_{j+2}=a_jq_j with a_j=((m-j)^2-k^2)/(4(j+1)), which is nonincreasing in j.
 - Hence <C^2a_j><=<j>, and <j(j-2)> <= <j C^2a_j> <= <j><C^2a_j> <= <j>^2, the second step by Chebyshev's sum inequality. That is dot beta_k<=2beta_k.

Step 2: the Riccati equation and eq:kappaeq give
  (*) (beta-kappa)(2m+rho(beta+kappa)) = (1+rho)beta - rho dot beta.
Let C<=2 (so rho>=0) and z=C/(C+2)<=1/2. Then 1-z=2/(C+2), z^2 rho=1-2z, 1+z rho=(1-z)/z.
 - If beta<kappa: (kappa-beta)(2m+rho(beta+kappa)) <= (rho-1)beta <= (1/2)(2m+rho(beta+kappa)), so kappa-beta<=1/2<=1-z.
 - If beta>=kappa: the right side of (*) is at most (1+rho)beta. This is at most (1-z)(2m+rho(beta+kappa)) exactly when beta<=z(2m+rho kappa). That holds: W<=2m/C gives kappa>=z Delta/m with Delta=m^2-k^2, so z(2m+rho kappa) >= 2z Delta/m+(1-2z)Delta/m = Delta/m >= m-k >= beta.

For C>=2, (*) with rho<=0 and dot beta>=0 also gives the lower bound kappa_k<=beta_k of part (ii) at once, so the induction there is needed only for the upper bound.
Verified: identities symbolically; Step 1, the recursion and the Riccati equation in exact rationals for m=1..15,20,30,45, all k and 12 values of C; the bound itself with 40 digits for m up to 45 (equality only for m=1, k=0).

(C) CASE C_1>=4: replaces the estimates after the bound for L_k.
 - beta_k<=m-k and tau>=log 2 give e^{L_k-m tau}<=2^{-k}. The paper's bound with d_k<=m gives e^{L_k-m tau}<=varrho^m.
 - Use the second bound for k=1,2 and the first for k>=3. With e^{-L_k}<=1 and sum_{k=1}^m c_k=m/2,
   2 sum_{k=1}^m c_k cosh L_k <= e^{m tau}[ ((2m-1)/(m+1)) varrho^m + 1/4 + m2^{-m-1} ].
 - The bracket decreases for m>=8, because the ratio of its first terms is at most 1.02*0.774. At m=8 it is less than 0.481<1/2.
This removes k>=m/2, the sum over k<m/2, 4/9 and 31/36. Only kappa_k<=kappa_0 is needed here, so of Corollary 9.4 only the inequality log((c+2)/4)<=(3/5)log(c/2) remains in use.

(D) INDEX +1 directly from Lemma 8.1. Add to the lemma: the restriction of d\mathcal E(x*) to (C x*)^perp has positive real determinant.
Proof: in the complex coordinates hat xi_1,...,hat xi_m of (C x*)^perp, the formula in the proof splits the map, up to positive factors and a permutation of the components, into
 - the maps (u,v) -> (a_{n-k}u+b_{n-k} conj v, a_kv+b_k conj u) for 1<=k<n/2, with determinant (a_ka_{n-k}-b_kb_{n-k})^2>0;
 - for even n the map u -> a u+b conj u with a=a_{n/2}, b=b_{n/2}, with determinant a^2-b^2>0.
This replaces the deformation arguments in the proofs of Theorems 1.3(i) and 1.5(i) and in the first paragraph of Section 8.4.

(E) One chart for Sections 8 and 9.5 (checked by hand only, a matter of taste). With (a,beta,c), c=||x||^2/(1+H+||x||^2)^2, the range H>=0 is 0<beta<1, 0<c<=beta(1-beta), and its closure adds only points with c=0. The family sum_j a_j^k sum_l gamma_{k,l}c^l|a_j|^{2l}(beta+(1-beta)|a_j|^2)^{m-2l-k} could then serve in Section 8 in place of eq:Phi. Section 9.5 would only have to compactify c in [0,infinity) by s=c/(1+c).
