# A8-rigour — referee report

> Saved by the coordinator from the structured result that this referee run returned (the run did not write the file itself).
> The text below is the referee's, unedited except for this header and the Markdown layout.

**Verdict:** correct_with_minor_fixes

## Summary

No error found; the proof stands. I re-derived every step by hand, with the pair criterion and transfer theorem it rests on: ODE, psi>0, Wronskian formula, induction (order j+1 uses only orders <=j, not circular), Newton nodes and signs, phi(m^2)=0, zero mode (0<=L_0<mD), telescoping, Clausen, inversion, both Whipple steps, signs of kappa_i. Monotonicity is proved on (0,m^2] for all real kappa>0; only order j on ((m-j)^2,m^2) is used. Exact: a_j>0 (2244 values, n<=33); squares for all integer lambda>=1, N>=0, j+N<=20. Numerical: all 606 a_j>0 for n=607 at six radius pairs. It does not prove too much: variants known to fail are refused at an identifiable step (one power less, larger c_1, directed kernel n>=19, weight r^(1.5m), unequal masses, unequal heights, power p<(n-1)/2, H<-1). Power m=n gives a true statement: no nonzero solution. The matrix criteria fail at n=607 and 32769 as recorded, while the scalar bound holds there. The STATUS and Section 10 figures I recomputed agree; one STATUS sentence ties 607 to the wrong matrix. What remains is missing justifications and wording. The file referee/A8-rigour.md was NOT written: my system instructions forbid report files, so this result is the full report.

## Issues

### 1. [minor] notes/PROOF-all-n.md, Step 1, lines 20-23: "W(oo) = 0 (nu > 0)" and "Differentiate the last formula j times"

Both claims are true but not justified. The formula d_nu Q = int_y^oo exp(-2 int_y^v Q) dv is an improper integral, and differentiating it j times in nu under the integral sign needs a domination or analyticity argument. W(oo) = 0 needs decay of psi and of d_nu psi, not only the asymptotics of psi.

*Suggested fix.* Add one sentence: psi(v;nu) = 2^m e^{-kappa v} (1-e^{-2v})^{-m} times a finite sum in e^{-2v} whose coefficients are rational in kappa without poles for kappa >= 0. Hence for nu_0 > 0 the integral of (psi(v)/psi(y))^2 converges uniformly for complex nu near nu_0, so it is analytic in nu and can be differentiated under the integral. The same bound gives W(oo) = 0. Alternatively use the spectral proof in useful_extras, item 1.

### 2. [minor] notes/PROOF-all-n.md, Step 2, line 31: "a_j = (-1)^j phi[nu_0,...,nu_j] = (-1)^j phi^{(j)}(xi)/j! >= 0"

For j = m the nodes fill [0,m^2], and phi is not differentiable at nu = 0: d_nu Q(y;nu) = int (psi(v)/psi(y))^2 dv tends to infinity as nu -> 0. For m = 1, b = (1-nu)/(sqrt(nu)+coth y), which has slope -infinity at 0. So the usual form of the mean value theorem for divided differences (phi in C^j on the closed interval) does not apply. The conclusion is still true, because the proof by Rolle's theorem uses only continuity on the closed interval and derivatives in its interior.

*Suggested fix.* State the version used: phi continuous on [nu_j,nu_0], j times differentiable in the open interval, xi in the open interval. The note already records continuity on [0,m^2].

### 3. [minor] notes/PROOF-all-n.md, Step 3(d), lines 63-67, together with the Proposition (line 45, "For real lambda >= 1")

At lambda = 1 the lower parameter (3-lambda)/2 - M equals 1-M, a nonpositive integer with (1-M)_M = 0, so the term s = M of the transformed series is 0/0 and Whipple's transformation does not apply as stated. The Proposition nevertheless claims lambda >= 1. The theorem is not affected: a_0 = 0, so only j >= 1, that is lambda >= 2, is used. For lambda = 3, 5, ... there is no problem.

*Suggested fix.* Either restrict the Proposition to lambda > 1 (or lambda >= 2), or add: for lambda = 1 let lambda -> 1+ (both sides are rational in lambda and the truncated sum Psi is regular there), or directly T_N = C_N^{(1)}(cos(theta/2))^2, the Fejer kernel.

### 4. [minor] notes/PROOF-all-n.md, Step 3(a), lines 51-53: "summing over k ... one gets for A_s"

The summation range and the boundary terms are missing, and the recursion does not follow from the text alone. With the sum over 1 <= k <= N the telescoping sum leaves tt(1) P_s(1). This is tt(1) for s = 0 (which gives A_0 = tt(1)/(2 lambda)) and 0 for s >= 1, because P_1(1) = 0 and p_s(1) = 0 for s >= 2 with the convention 1/(negative)! = 0. For s >= 1 one gets (lambda+s) A_s = s N(N+lambda) B_s with B_s = sum g p_s, and the recursion then follows from B_{s+1} = A_s - s^2 B_s.

*Suggested fix.* State the range k = 1..N, the convention p_s(k) = 0 for 1 <= k < s, the separate case s = 0, and the auxiliary sum B_s. I checked that this yields exactly the stated recursion.

### 5. [minor] notes/PROOF-all-n.md, line 13, heading of Step 1: "log h_k is a completely monotone function of k^2"

False as literally stated. Counterexample m = 2, y = 0: h = (6,4,1), and the second divided difference of k^2 -> log h_k at the nodes 4, 1, 0 is -0.01416, whereas complete monotonicity requires >= 0. Only the difference log h_k(y_1) - log h_k(y_2) with y_1 > y_2 is completely monotone. That is what the text proves and uses.

*Suggested fix.* Change the heading to: "For y_1 > y_2 the function k^2 -> log h_k(y_1) - log h_k(y_2) is completely monotone."

### 6. [typo] notes/PROOF-all-n.md, line 37: "L_0 < mD because h_0'/h_0 is an average of the numbers 2b-m <= m"

cosh L_0 < cosh mD needs |L_0| < mD, not only L_0 < mD. The missing half is immediate (L_0 = L(0) >= 0 by Step 1, or 2b-m >= -m). For y_2 = 0, "follows by continuity" covers the inequality V_0 >= ...; the strict sign of cosh mD - cosh L_0 needs the averaging argument again.

*Suggested fix.* Write 0 <= L_0 < mD, and note that the averaging argument holds for all y > 0, hence also after integration from y_2 = 0.

### 7. [typo] notes/PROOF-all-n.md, notation throughout

Q denotes both the Riccati function -psi'/psi (line 20) and the trigonometric polynomials Q_j (line 35). kappa denotes sqrt(nu) (line 15) and the coefficients kappa_i (line 46). a denotes the series coefficients a_b (line 17), the Newton coefficients a_j (line 31), a_s (line 54) and Whipple's parameter (lines 59 and 63). b is both an index and the function b(y;nu).

*Suggested fix.* Rename in the paper version, for example R for the Riccati function and omega_i for the coefficients of the squares.

### 8. [minor] notes/STATUS.md, section 6, lines 140-142: "Toep(cosh mD, cosh L_1, ...) is too strong (fails for n = 607 per the literature ...)"

Wrong attribution. According to notes/BRIEF.md and reference/nr-conjecture/reports/preprints.md, 607 is the first failure of the generator matrix Toep(m,b_1,...,b_m) and of the coefficient matrices A_l. The paired matrix Toep(cosh mD, cosh L_1, ...) is recorded as indefinite only at n = 32769. I reproduced both numerically: the smallest eigenvalue of the generator divided by m is +8.03e-4 at n = 606 and -3.59e-4 at n = 607 (e^{-2y} = 221/730). The near-diagonal limit of the paired matrix has Rayleigh quotient -0.272 m^2 at n = 32769, radius 2, on the block vector (-2,3,-3,2) with lengths (6717,9667,9667,6717). At n = 607 the paired matrix was positive definite on my grid. The note does not use this sentence.

*Suggested fix.* Replace by: the generator Toep(m,b_1,...,b_m) and the coefficient matrices fail first at n = 607; the paired matrix itself is indefinite at n = 32769 (r = 2).

### 9. [minor] notes/STATUS.md items 16 and 17; paper/main.tex lines 140-148, Conjecture conj:Omega (line 1041), open problems 1 and 2 (lines 1114-1116)

These still describe PC(n) and Omega > 0 as open. The note settles them: Omega = V_0 - F_n >= cosh mD - cosh L_0 > 0, and letting D -> 0 gives W(y,theta) >= m^2 - b_0(y)^2 > 0 for all theta and y > 0, which is open problem 2. The second half of item 17 (the infimum of Omega/(cosh mD - 1) equals T_n/(n-1)^2) is NOT proved by the note: its lower bound tends to 0 relative to cosh mD - 1 at large radius.

*Suggested fix.* Update these places once the note is accepted, and keep the value of the infimum as an open numerical observation.

### 10. [typo] paper/main.tex, line 1081: "$1.2\cdot10^{-3}$ for $n=607$"

On the same grid the relative difference is 2.47696e-3 / 2.47389e-3 - 1 = 1.24e-3, so "to within 1.2e-3" is slightly too small.

*Suggested fix.* Write 1.3e-3 (rounded up) or 1.24e-3.

## Checks run

- All scripts are in code/referee/ and are named A8-rigour_a_... to A8-rigour_m_...; no existing file was edited.
- PROVED by hand, Step 1: h_k = binom(m,k) u(.;k); coefficient recursion of the ODE; Schroedinger form; psi > 0 from the ODE for every real kappa >= 0 (signs of the coefficients of u are irrelevant); W' = psi^2; formula for d_nu Q; the induction; b(y;m^2) = 0 and b >= 0.
- PROVED by hand, Step 2: Newton nodes and signs, a_0 = 0, product formula, decomposition of V_0, zero mode 0 <= L_0 < mD. Only the sign of the j-th derivative on ((m-j)^2, m^2) is needed, so monotonicity on (0,m^2) is enough.
- PROVED by hand, Step 3: Q_j = (j+1) T_N; both formulas in (a) including telescoping; Clausen; the inversion formula; the combination (q_i - q_{N-1}); both uses of Whipple (parameters, balancing, prefactors); all signs; the cases N = 0, N = 1, M = 1 and lambda = 1.
- PROVED by hand, reduction: prop:criterion and thm:transfer, including points at the origin, equal radii, s = 1/r, repeated points and H > 0.
- EXACT (a, E1): 2244 Newton coefficients for n in {2..14,18,22,27,33} at 12 rational radius pairs, including y_2 = 0 and D about 1e-6: a_0 = 0, all a_j > 0, decomposition exact, 1 <= cosh L_0 < cosh mD.
- EXACT (a, E2): all integer lambda >= 1 and N >= 0 with j+N <= 20, 1771 coefficients found by elimination, independently of the note's formula: kappa_N > 0, kappa_{N-1} = 0, kappa_i > 0 for i <= N-2 when lambda >= 2 (all 0 when lambda = 1); the closed formula agrees.
- EXACT control (a, E3): for lambda = 1/2 and 9/10 some kappa_i are negative and T_N takes negative values, so the condition lambda >= 1 is really used.
- NUMERICAL (a, E4, 120 digits): n = 607, j = 1,2,4,50,300,600,604,605: signs of all kappa_i as claimed; T_N equals the sum of squares with relative defect <= 2e-115.
- NUMERICAL (k, 3400 and 3000 digits, agreeing to at least 843 digits): all 606 Newton coefficients for n = 607 are positive at (y_2,mD) = (0.5974,1), (4.5,0.1), (7,3), (0,20), (10,0.003), (6.4,0.01).
- EXACT (i, N1): 2640 Taylor coefficients of b(y;nu) at rational non-integer and integer kappa have the claimed signs, including 180 cases where the series u has terms of both signs. NUMERICAL (i, N2, 120 digits): 1680 Taylor coefficients of L and cosh L - 1, all with the claimed signs.
- Steps 2+3 tested as an abstract statement on the truncated powers (a-nu)_+^{m-1}: EXACT for 140 pairs (n,a), 3 <= n <= 9 (minimum 0, attained at n = 3, a = 4, theta = pi); NUMERICAL for n <= 60 (script j).
- Mutation, one power less or larger weights (b): EXACT Q_{m-1}(pi) = m(m+1-n), nonnegative iff n <= m+1; for m = n-2 the (n-1)-gon plus its centre is a solution and the kernel is negative; EXACT: any c_1 > 1-1/n gives a negative value at theta = pi.
- Mutation, directed kernel (b): near the diagonal at infinity kernel/D -> 2m - 1/sin^2(pi l/n); 2(n-1) sin^2(pi/n) = 1.0252 at n = 18 and 0.9753 at n = 19, matching the recorded first failure. e^{-L} is not completely monotone, so the argument does not apply.
- Mutation, real power p in place of m (b, c, d): non-polygons for which modes 1..n-1 vanish, n = 3..9, p = (n-1)/2 - 0.3, -0.1, -0.03, residual <= 1e-52. There L(m^2) < 0 and a_1 < 0, so the argument refuses them. No non-polygonal solution was found for p above (n-1)/2.
- Mutation, unequal heights H_j (l): explicit n = 3 non-triangles, sum constant on the circle to 1e-48; only the step cosh mD > cosh L_0 fails. Unequal masses (b): the right side of the pair identity becomes positive.
- Mutation, H < -1 (e): EXACT non-polygons for n = 3..8 at H = -3/2; f_k changes sign, so the criterion does not apply. For -1 <= H < 0, Y need not be real and the signs of a_j do fail (EXACT); the note claims nothing there.
- Power m = n (e): EXACT a_j > 0 for n <= 15, so vanishing of modes 1..n-1 forces a regular n-gon, whose mode n is nonzero. So there is no nonzero solution, a true statement. Random starts for n = 2..5 agree.
- Consistency, NUMERICAL (f, h): V_0 minima 8.2352e-2, 1.5101e-2, 2.4780e-3, 2.4740e-3, 2.4699e-3 (n = 19,100,606,607,608); Omega minima 0.444447, 0.0818719, 0.0151011, 0.00247696 (n = 4,19,100,607); convexity thresholds for n = 8,19,50,100,300; the re-weighting band at n = 607; the STATUS identity for W (marked UNVERIFIED there) is correct. EXACT: closed form of T_n for 3 <= n <= 800.
- Critical sizes (g, m): generator matrix eigenvalue changes sign between n = 606 and 607 as recorded; paired matrix indefinite at n = 32769, r = 2 as recorded. The scalar minimum of W/m^2 over 262152 angles there is 0.888887, just above the note's bound 0.888885.

## Not verified

- The report file referee/A8-rigour.md requested by the task does not exist: my system instructions forbid writing report .md files.
- The original papers and preprints (Nikolov-Rafailov, Bosuwan-Ruengrot, Shmalo, Khandhawit) were not consulted. The wording of the conjecture and the recorded thresholds were taken from the project files.
- paper/main.tex lines 491-1024 were not read. They are not needed for the note.
- paper/proof.tex contains further claims (real exponents p >= n-1, topology of the solution set, negative shifts). I read them but did not referee them.
- Clausen's formula and Whipple's transformation were used as standard theorems. I checked that they are applied correctly and confirmed the resulting coefficients exactly, but did not re-prove them.
- The runs for n = 607 and n = 32769 and all grid scans are numerical, without rigorous error enclosures. They support the hand proof and are not part of it.
- Exact signs of a_j were computed only for the listed n <= 33.
- Whether rigidity holds for real powers (n-1)/2 <= p < n-1: my search was a local continuation from the known solutions at p = 0, not exhaustive.
- Power m = n, n = 5, all modes 1..n: the random-start run did not converge and is inconclusive. The statement follows anyway from the argument given.
- Positivity of the pair kernel for -1 <= H < 0 was seen only on a grid at H = -1.
- Positive definiteness of the paired matrix at n = 607 is a double-precision grid result, not a proof.
- I did not read the other referees' reports of this round, so this result is independent of them.

## Further material returned by the referee

1. SECOND PROOF OF STEP 1 (no induction, no differentiation under an integral). Q(y;nu) = 1/G(nu), where G(nu) is the Neumann Green function at the endpoint y of -d^2/dv^2 + m(m+1)/sinh^2 v on (y,oo) at energy -nu. The potential is nonnegative, so G(nu) = int dρ(s)/(s+nu) with a positive measure on [0,oo). Thus G is a Stieltjes function and Q is a complete Bernstein function, which gives (-1)^{j-1} d_nu^j Q >= 0 for all j >= 1.

2. SECOND ROUTE FOR STEP 2 (no divided differences; Step 3 unchanged). Since Q is complete Bernstein and b(y;m^2) = 0, b(y;nu) = (m^2-nu) g_y(nu) with g_y a Stieltjes function. The numbers 1/(k^2+s) are Fourier coefficients of a positive function, so L_k = (m^2-k^2) G_k with (G_k) positive definite. Hence sum c_k (cosh L_k - 1) e^{ik theta} = sum_{i>=1} (1/(2i)!) [P_{2i} convolved with a positive measure], where P_p(theta) = sum_{|k|<=m} (1-|k|/n)(m^2-k^2)^p e^{ik theta}. P_p >= 0 for p >= 1 follows from Q_j >= 0 and (m^2-nu) N_j = N_{j+1} + j(2m-j) N_j, with N_j = prod_{i<j}((m-i)^2 - nu). Derived by hand; the recursion is checked exactly for m <= 12.

3. WHAT STEPS 2 AND 3 REALLY PROVE. If phi is continuous on [0,m^2] and (-1)^j phi^{(j)} >= 0 inside for 0 <= j <= m, then sum_{|k|<=m} (1-|k|/n) phi(k^2) e^{ik theta} >= 0. This is worth stating as a separate theorem. It is sharp in the first weight: c_1 = 1-1/n gives the value 0 at theta = pi for the basis function j = m-1, because Q_{m-1}(pi) = m(m+1-n).

4. WHERE EACH VARIANT IS REFUSED (does the argument prove too much?)
- Power m = n-2: Step 3 and the Fejer kernel fail; the (n-1)-gon plus its centre is a solution.
- Directed kernel: e^{-L} is not completely monotone; it fails exactly for n >= 19, i.e. when 2(n-1) sin^2(pi/n) < 1.
- Weight r^{1.5m}: L(m^2) < 0, so cosh L - 1 is no longer completely monotone; at n = 607 the kernel is really negative for y between 0.2 and 1.
- Unequal heights: only the zero-mode step fails. Example n = 3: points e^{0.95i}, e^{-0.95i}, -0.804101 with H = (0,0,1.247). This shows that equal heights are used only through |Y(r_i)-Y(r_j)| <= |log(r_i/r_j)|; the paper should say so.
- Unequal masses: the pair identity has a positive right side.
- Real power p slightly below (n-1)/2: L(m^2) < 0 and a_1 < 0. There is a non-polygon solution: a slightly distorted (n-1)-gon plus one inner point, with radius ratio about (n-1)^{-1/(n-1-2p)}. So an extension to real exponents cannot go below (n-1)/2.
- H < -1: f_k changes sign, so the criterion's hypothesis fails.
- Matrix versions: false at n = 607 and n = 32769, but the note proves only the scalar inequality.

5. CONSEQUENCE WORTH RECORDING. Letting D -> 0 gives W(y,theta) = m^2 + 2 sum c_k b_k(y)^2 cos(k theta) >= m^2 - b_0(y)^2 for all theta. This settles open problem 2 and is nearly sharp at moderate radius (0.888887 against 0.888885 in units of m^2 at n = 32769, r = 2). At large radius the bound degenerates, while the true minimum relative to m^2 is about 3/(2n).

6. WARNING FOR ANYONE REPEATING THE SCANS. In double precision, for n >= 600, y_2 = 0 and mD = 0.003, the sum over k of c_k (cosh L_k - 1) e^{ik theta} divided by cosh L_0 - 1 comes out negative (about -5e-4). This is cancellation in L_k, not a counterexample: with 60 digits the minimum is +8.24e-4, about 1/(2n) (script A8-rigour_h_suspects.py).
