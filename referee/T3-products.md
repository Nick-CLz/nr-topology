# T3-products

(Report returned by the referee; saved by the coordinator; only local paths were shortened. Line numbers refer to the version of the paper that the referee read.)

**Part:** Section 9.3 (paper.tex lines 1458-1572): Lemma 9.5 (Poisson summation), Lemma 9.6 (integrating factor), Proposition 9.7 with its proof (Steps 1-4, conclusion) and the paragraph after the proof.

**Verdict:** correct as written

## Findings

1. **suggestion** — Paragraph after the proof of Proposition 9.7: "We do not know whether the proposition is true for J=1."

   *Problem.* The sentence is honest, but it leaves out what is easy to find out. (a) For J=1 the corresponding statement is false for 2<=m<=7 when zeta_1 is small. For m=2 this can be seen by hand: at theta=pi the sum equals kappa(zeta_1;0)*(S-1)/(r+S) with r=zeta_1/2 and S=sqrt((3+r^2)/4), which is negative for every zeta_1<2. (b) For m>=8, the range of the proposition, it appears to be true. I found no negative value for 8<=m<=600. The smallest normalised value for J=1, m=8 is 0.000447 (coefficient k=0 set to 1), at zeta_1->0 and theta=pi. (c) If all zeta_j>=2, the assertion follows from Theorem 1.2 for every J>=1 and every m, because kappa(C;x) is then a power series in m^2-x^2 with nonnegative coefficients.

   *Correction.* Optional replacement: "For J=1 the sum has negative values if 2<=m<=7 and zeta_1 is small (for m=2 at theta=pi, for every zeta_1<2). For m>=8 numerical computations indicate that the proposition is true for J=1 as well, but we have no proof. If all zeta_j>=2, the assertion follows from Theorem 1.2 for every J>=1 and every m, because kappa(zeta;x) is then a power series in m^2-x^2 with nonnegative coefficients."

   *How verified.* (a) m=2 by hand and with sympy. m=2..7 with 60-digit arithmetic, using all critical points of the polynomial in cos(theta): minima for zeta->0 are -0.1547, -0.0808, -0.0394, -0.0200, -0.0102, -0.0030. Explicit negative cases with zeta_1>0 include m=7, zeta_1=0.04, value -0.00057. (b) FFT evaluation for 8<=m<=600 with 19 values of zeta, and for 8<=m<=40 with 1501 values of zeta. The transform of the limit m->infinity is also positive. (c) By hand: kappa=(m-sqrt(m^2-|rho|w))/|rho| with w=m^2-x^2 and |rho|<1. Scripts s5, s6, s11, s13 in code/referee/T3-products_*.

2. **unclear** — Step 1, "Let u_j=r_j/S_j, sigma_j=1+u_j ... we get A_j'/A_j=-x sigma_j/t", and the formulas (eq:split) and Step 2

   *Problem.* x was introduced with 0<=x<=1, but these formulas divide by t=1-x^2 and by F, which both vanish at x=1. The restriction 0<x<1 is stated only in Step 3 and in the conclusion. This has no mathematical consequence: G is C^infinity on [0,1], so G'<=0 on (0,1) suffices. It is also not said that the sum over i≠j in (eq:split) runs over ordered pairs, which the factor 1/2 and the conclusion presuppose.

   *Correction.* Begin Step 1 with "Let 0<=x<1, so that t>0 and F>0", and write "where the last sum extends over all ordered pairs (i,j) with i≠j" after (eq:split).

   *How verified.* By hand. End point values were computed with 40 digits: G(0)=F(0), G'(0)=0, G(1)=0. G'(1) is finite: -1/4 for J=2, m=8, equal to -(nu-1)*2*sigma_1*sigma_2*(A_1A_2/t^2) at x=1, and 0 for J=3.

3. **suggestion** — Paragraph after the proof: "if r_i is small, then Omega_i is negative near x=1"

   *Problem.* The sentence is correct, but "small" depends on m and can be made precise.

   *Correction.* Optional: "if r_i+r_i^{-2}>2m-1, then Omega_i is negative near x=1". The factor E of Step 3 has the value 3-nu-(nu-1)(r+r^{-2}) at x=1.

   *How verified.* By hand, and with 30 digits for m=8, 20, 100. The critical r are 0.2605, 0.1605, 0.0709, and the sign of Omega_i at x=1-10^{-12} changes there.

## What was checked

All scripts are mine and independent, in code/referee/T3-products_* (s1...s13). I did not open the authors' check programs, the Lean files or older referee reports.

LEMMA 9.5, by hand. Both integrations by parts are right, and the first boundary term vanishes because omega(1)=0. The transform of Omega is 2*hat(omega). It is integrable because it is continuous and O(xi^-2). Absolute and locally uniform convergence, periodicity, the unfolding of the Fourier coefficient, the inversion theorem at -k/m, the case |k|=m and the uniqueness argument are all correct. The C^2 hypothesis is sufficient. Numerically (series for |l|<=12 plus asymptotic tail) both sides agree to 6-9 digits for J=1, 2, 3 and for a generic omega with omega'(1)≠0.

LEMMA 9.6, by hand. The formulas for hat(omega)' and xi*hat(omega), the extension of G by 0, the finite sum of pairs of half periods, the derivative of e^{xi^2/2lambda}*hat(omega), xi=0 and evenness are correct. Monotonicity was confirmed numerically on [0,30] for five parameter sets, including r_j=10^-6.

PROPOSITION 9.7, reduction, by hand. kappa(2r;mx)=m*A(x), c_k=(nu-k/m)/nu, nu<=9/8, S_j>=min(1,r_j), smoothness on [0,1], omega(1)=omega'(1)=0 and G(1)=0 for J>=2, hat(omega)(0)>0. The proof gives strict positivity.

STEP 1. A_j'/A_j, sigma_j', (1-u^2)/t, omega', G and -tG'/F were derived by hand for general J and checked symbolically for J=1, 2, 3 (sympy, radicals reduced exactly). The splitting, with factor 1/2 over ordered pairs, was checked by hand for general J and symbolically for J=1, 2, 3. For J=2..6 it was compared with 50-digit differentiation of the true omega at 200 random points (difference < 10^-49).

STEP 2. Both forms of (eq:siglam) hold (by hand and symbolically). The sign was checked for r<=1 and 1<=r<=2, including r=1 and r=2.

STEP 3. Omega=x*sigma*E holds (by hand and symbolically). B_1, B_2>=0 and monotonicity in nu hold. All bounds were re-derived, and every constant was checked in exact arithmetic: 81/256, 117/32, 17/4, 529/180<3, 256/175-1/4<=5/4, the quartic, 1899/512, 59049<60768. The true minima of E for nu=9/8 are 0.288 for r>=1, and 0.153 for r<=1, x<=2/3.

STEP 4. The lower bound was checked as an identity plus two nonnegative terms (by hand and symbolically). lambda_i<=2, lambda_i<=sigma_i, lambda_j<=(3/2)sigma_j, bracket<=13/4, 11/36 and 1/144 are all correct. The true minimum of (Omega_i+X_ij/2)/(x*sigma_i) is about 0.516.

CONCLUSION. The choice j(i)≠i uses distinct ordered pairs, the omitted X_ij are >=0, and r_i>=1, r_i<=1 with x<=2/3 or x>=2/3 cover everything. The proof is complete.

NUMERICAL TEST OF THE STATEMENT. m=8, 9, 10, 11, 20, 33, 60, 150 and J=2, 3, 4, 6, 10, 40, with random, equal, tiny (10^-13) and maximal zeta_j. Global optimisation for m=8, 9, 10, 20, 60 and J=2, 3, 4, and J up to 400 with all zeta_j equal. No counterexample was found. With the coefficient of k=0 set to 1, the smallest value for m=8 is 1/24 (J=2, zeta->0, theta=pi), and 2m times the minimum was at least 0.66 in all cases. G'<=0 was confirmed on millions of points, including x near 0 and 1.

J=1: negative values for m=2,...,7 only; nonnegative for 8<=m<=600.

J>=2 AND m<8: no counterexample for J=2..6. The infimum is 0 for m=2, J=2 (zeta->0). So m>=8 is needed only by the estimates. For J=2 the inequality G'<=0 holds numerically for m>=4 and fails for m=1, 2, 3.

USE IN SECTION 9.4. The products have 2i>=2 factors with arguments e^{s_j} in (0,4] and m>=8, so the hypotheses are met.

## What was not checked

The credit \"This is the method by which Khandhawit and Nikolov prove Lemma 3 of [KN], where all factors are equal to 1-x^2\" was not checked: there is no copy of [KN] on this Mac and I had no network access. I did not compare the text with the Lean files or with the claims about this section in Remarks 10.5 and 10.6. I did not referee the rest of Section 9; I only checked that the use of Proposition 9.7 in Section 9.4 satisfies its hypotheses. The statements about J=1 for m>=8 and about J>=2 for m<8 are numerical evidence, not proofs. The numerical tests of the inequalities are floating-point sampling and optimisation, not interval arithmetic; the proof itself was verified by hand and with exact arithmetic. When I finished, git status also listed code/check_proof.py and code/run_all_checks.sh as modified; I did not touch them and wrote only into my own folder.

## Possible simplifications

All optional; each was verified by hand, with exact constants, and by sampling (scripts s9, s10, s13).

(1) Lemma 9.6: the series and the extension by 0 are not needed. As omega is C^2, G is C^1, and for xi>0
int_0^1 G(x) sin(xi x) dx = (1/xi) [ G(1)(1-cos xi) + int_0^1 (-G'(x)) (1-cos(xi x)) dx ] >= 0.

(2) Steps 3 and 4 can be done with the single threshold x=9/16 and one quadratic polynomial. The threshold 2/3, the quartic, the constants 117/32, 17/4 and 1899/512, and the case 9/16<=x<=2/3 all disappear.

New Step 3: "Omega_j>=0 if x<=9/16 or r_j>=1." Keep the formula Omega=x*sigma*E, B_1, B_2>=0 and nu=9/8.
- If 1<=r<=2, then 1<=S<=r, so B_1<=1 and B_2<=r+1/r^2<=9/4.
- If r<=1, then r<=S<=1 and S^2>=t, so B_1<=(1+r)(1-r/2)<=9/8 and B_2<=1+r+(1-r^2)/t<=1+1/t+t/4.
- If x<=9/16, then t>=175/256>2/3, and since 1/t+t/4 decreases on (0,1], B_1<=9/8 and B_2<=1+3/2+1/6=8/3 in both cases. Hence E>=1-(9/8)x(9/8-2x)-(8/3)x(9/8-x)=1-(273/64)x+(59/12)x^2>0, because (273/64)^2<19<59/3.
- If r>=1 and x>=9/16, then E>=1-(9/4)(81/256)>0.

New Step 4: "Omega_i+X_ij/2>=0 if r_i<=1, x>=9/16 and j≠i." Now nu-2x<=0, and the displayed lower bound stays the same. Since lambda_i<=2 and lambda_i<=sigma_i, the bracket is at most 2+(lambda_j+sigma_j)/2-(sigma_j-1)/t. Here t<=175/256<7/10.
- If r_j<=1, then lambda_j<=sigma_j, and this is at most 3-(sigma_j-1)(1/t-1)<=3.
- If r_j>=1, then lambda_j<=3 and sigma_j>=2, and this is at most 4-(sigma_j-1)(1/t-1/2)<=9/2-1/t<9/2-10/7<3.1.
As x(nu-x)<=81/256, Omega_i+X_ij/2>=x*sigma_i*(1-3.1*81/256)>0.

The conclusion stays the same with 9/16 in place of 2/3. If the Lean files follow the printed constants, this changes only the text.

(3) Proposition 9.7 can be stated with ">0", since the proof gives strict positivity. This is not needed later.
