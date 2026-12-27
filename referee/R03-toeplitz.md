# R03-toeplitz — Section 9 up to the end of Section 9.2 (sec:negative, sec:negkernel, sec:toeplitz)

Object: `paper/main.tex`, lines 869–962, and the part of Remark rem:computer (line 1445) that describes the computation.
Numbering used below: Theorem 9.1 = thm:kernelneg, Proposition 9.2 = prop:negative, Lemma 9.3 = lem:KC.

## Verdict

**Correct, with minor fixes.** No fatal error and no gap.

- Proposition 9.2 (both parts), Lemma 9.3 (given Lemma lem:stieltjes), the case n ≤ 4, the sufficient condition with the Toeplitz matrices T(C), and the treatment of C ≥ 2 were re-derived by hand and are correct.
- I re-implemented the certificate for 0 < C ≤ 2 without looking at `code/check_proof.py`. For every n from 3 to 29 the interval (0,2] is covered by intervals on each of which the exact matrix T(a0) − ρ0·I is positive definite; every decision is made in integer arithmetic. Theorem 9.1 holds for n ≤ 29.
- For n = 30 the matrix T(0.745) is not positive semidefinite (exact).
- The rounding in `check_proof.py shifts` is sound. But the program tests a different criterion from the one displayed in the paper: the centred matrix T(a0) + T(b0) − ρ0·I, not T(a0) − ρ0·I. The interval counts "between 8 and 373" belong to the centred criterion. The paper should state the criterion that is actually tested (issue 1).

## What I checked and how

PROVED = re-derived by hand; EXACT = exact rational or integer arithmetic, or computer algebra; NUMERICAL = digits and ranges stated.

### Section 9, opening paragraph (l. 872–873)
- n = 2: the displayed identity and the conclusion for every real H. PROVED.
- "nonnegative on |z| = 1 iff ||x_j| − 1| ≥ sqrt(−H)". PROVED.
- The references to Theorem thm:topology(iii) and Theorem thm:fourier are motivation only; they are not used in the proof of Theorem thm:negshift and I did not check them.

### Section 9.1, set-up (l. 876–884)
- g_k(C) is the coefficient of w^k in (C+w+1/w)^m. PROVED (multinomial theorem); EXACT for n = 3..14 (script 1, block A).
- 0 ≤ β_k ≤ m−k (weighted mean of the exponents), β_k nondecreasing (log-sum-exp is convex), g_m = 1, β_m = 0, β_0 < m (needs m ≥ 2). PROVED; EXACT on a grid of step 1/64 in (0,6] for n ≤ 30 (block E).
- L_k = ∫ β_k dC/C. PROVED.

### Proposition 9.2(i) (l. 901–902)
- H + |z−x|² = −2 Re(z x̄) for |x|² = −1−H, |z| = 1. PROVED; EXACT (block C).
- n even (n ≥ 4): n−1 is odd, so pairs ±x cancel and the sum is identically 0. With all pairs equal only two distinct points occur, so x is not a regular n-gon, and x ≠ 0 because R > 0. PROVED.
- n odd (including n = 3): n−1 is even, so replacing x_1 by −x_1 does not change the sum. The sum of the regular n-gon is constant (invariance under rotation by 2π/n, degree < n). The new configuration is not a regular n-gon: a regular n-gon centred at 0 is determined by one vertex, so it would have to be the old one, and −x_1 is not a vertex of it because n is odd. PROVED. The paper omits this last reason (issue 2).
- Check: for n = 3..10 and H ∈ {−3/2, −2, −11/10, −5} all non-constant Fourier coefficients vanish (60 digits); exact radicals for n = 3, 5; symbolic in R for n = 4, 6, 8 (block C).

### Proposition 9.2(ii) (l. 904–911)
- Fourier coefficient (−1)^k Σ_j f_k(r_j) e^{ikθ_j} with f_k(r) = Σ_l γ_{k,l} r^{2l+k}(H+1+r²)^{m−2l−k}, for all real H. PROVED (polynomial identity, no admissibility needed); EXACT with symbolic H and r for n = 3..9 (block B).
- f_k > 0 on (0,∞) for H ≥ −1 (the term l = 0 is positive), f_k(0) = 0 for k ≥ 1. PROVED.
- Application of Proposition prop:criterion with 𝒜 = (0,∞), w(r) = r^m. All hypotheses hold: f_k and w are positive on 𝒜, f_k(0) = 0, every radius r_j ≥ 0 lies in 𝒜 ∪ {0}, so points x_j = 0 are allowed. I also re-derived the proof of the criterion itself (the identity w(r)²K(s,r,θ) + w(s)²K(r,s,θ) = 2w(r)w(s)V, the count n' = n, the conclusion). PROVED.
- f_k(r)/r^m = g_k(C(r)), C(r) = (H+1+r²)/r > 0. PROVED; EXACT (block B).
- d log C / d log r = (r²−H−1)/(r²+H+1), of modulus ≤ 1 for H ≥ −1, hence τ ≤ ℓ. PROVED; EXACT (block D).
- τ = 0: all L_k = 0 and V = cosh mℓ − 1 + F_n > 0, because ℓ > 0. PROVED.
- τ > 0: V = [cosh mℓ − cosh mτ] + 𝒱(C(r), C(s), θ), after exchanging r and s if necessary. PROVED.
- The conclusion covers every x ≠ 0 and every H ≥ −1, including H = −1, where C(r) = r and V = 𝒱. PROVED.

### Remarks after the proof (l. 914–918)
- g_k(2 cosh y) = h_k(y) for p = m. PROVED; NUMERICAL, 40 digits (block H).
- For C_2 ≥ 2 Theorem 9.1 follows from Theorem thm:kernel and 0 ≤ L_0 < mτ. PROVED, given Theorem thm:kernel.
- Limits of β_k at C → 0: 0 for m−k even, 1 for m−k odd. PROVED; EXACT for n ≤ 40 (block E).
- "β_k(C) are not the values at ν = k² of a function whose derivatives alternate in sign" for C < 2: at C = 1/2, 1, 3/2, 1.9, 1.99, 1.999 and m = 4, 6, 10, 15 a divided difference of order 1 or 2 has the wrong sign; for C = 2, 2.1, 3 none has. EXACT at these points (block K).

### Lemma 9.3 (l. 920–937)
- β_k(C) = coth(y)·b(y;k²) for C = 2 cosh y. PROVED; NUMERICAL, 40 digits, n ∈ {3,4,7,12,30} (block H).
- 1/(s+k²) are the Fourier coefficients of π cosh(√s(π−θ))/(√s sinh(π√s)) on [0,2π]. PROVED; NUMERICAL, 30 digits (block G).
- Tonelli/Fubini: the integrand is positive and its mean over θ is ϱ_y(s)/s, which is integrable by Lemma lem:stieltjes. So 𝒦_C is integrable with the stated coefficients. PROVED, given Lemma lem:stieltjes.
- |k| = m: both sides vanish. PROVED.
- g_k(2) = binom(2m, m+k), g_k'(2) = m·binom(2m−2, m−1+k), β_k(2) = (m²−k²)/(2m−1). PROVED; EXACT for n ≤ 60 (block E).
- Lemma lem:stieltjes itself is not part of my task. Check of what is used: β_k(C)/(m²−k²) = coth(y) ∫ϱ_y(s) ds/(s+k²) holds to relative accuracy 3·10⁻⁸ (limited by my tail estimate) for n ∈ {3,5,8}, y ∈ {0.4, 1.2}, all k < m. NUMERICAL (block I).
- Consequence used in 9.2: the Toeplitz matrix [β_{|i−j|}(C)/(m²−(i−j)²)] of order m is positive definite for C > 2. EXACT at C = 5/2, 2+1/8, 2+1/64, 3, 4, 7, 32, 1000 for n = 3..40, and at C = 2+2⁻¹⁰ (n ≤ 30), 2+2⁻²⁰ (n ≤ 22), 2+2⁻⁴⁰ (n ≤ 16) (script 4). Near C = 2 the smallest eigenvalue is of order (C−2)^{m−1}, so this is a sharp test.
- Observation, not an error: 𝒦_C(θ) is finite for 0 < θ < 2π and +∞ at θ = 0, because ϱ_y(s) ~ 1/(π√s). "Positive integrable" is correct.

### Section 9.2, case n ≤ 4 (l. 942–946)
- 𝒱 = F_n + (cosh mτ − 1) + 2Σ_{k<m} c_k(cosh L_k − 1) cos kθ, using L_m = 0. PROVED.
- 0 ≤ L_k ≤ (m−k)τ; (cosh xτ − 1)/x² is nondecreasing; both inequalities of the display. PROVED.
- Brackets: 2/3 for n = 3, 2/9 for n = 4. EXACT. For n = 5 the bracket is −1/4, and it is negative for n = 5..40, so this argument stops at n = 4 (block D).

### Section 9.2, the sufficient condition (l. 948–954)
- ∫ T(e^t) dt over [log C_2, log C_1] is a positive definite Toeplitz matrix with P_0 = τ/m, P_k = L_k/(m²−k²). PROVED.
- Expansion 𝒱 = F_n + Σ_{i≥1} (1/(2i)!) Σ_{|k|<m} c_|k|(m²−k²)^{2i} P_|k|^{2i} e^{ikθ}. PROVED (the term k = 0 gives (mτ)^{2i}); NUMERICAL: both sides agree to 4·10⁻²⁸ at 96 points, n ∈ {3,4,5,8,13,21,28,29}, and every term of the series is positive (block F).
- Theorem thm:cosine applies to φ(ν) = (m²−ν)^{2i}: (−1)^jφ^{(j)} ≥ 0 for all j, and the terms k = ±m vanish. PROVED, given Theorem thm:cosine. NUMERICAL: S_i(ϑ) = 1 + 2Σ c_k(1−k²/m²)^{2i} cos kϑ ≥ 0.0167 on 4001 angles for n ≤ 30 and every i from 1 to 1699; for i ≥ 1700 it is positive for the trivial reason 2Σ c_k(1−k²/m²)^{2i} < 1 (EXACT) (block J).
- Fejér–Riesz with a polynomial of degree m−1, hence a quadratic form in the Hadamard power of the Toeplitz matrix of order m; Schur's theorem; (α_j) ≠ 0 because the constant coefficient is m^{4i} > 0; strict positivity of every term. PROVED.

### Section 9.2, C ≥ 2 (l. 956–957)
- C > 2: Toeplitz matrix of a positive function, plus (1/m − β_0/m²)·I with β_0 ≤ m. PROVED, given Lemma 9.3.
- C = 2: T(2) = J/(2m−1) + (m−1)/(m(2m−1))·I. PROVED; EXACT for n ≤ 60 (script 4).
- Independent of Lemma 9.3: I certified T(C) > 0 on [2, ∞] for n = 3..29 by the interval method (limits 1/(m+k) at infinity), with 1 to 20 intervals per n. EXACT (script 6). So for n ≤ 29 Theorem 9.1 rests only on Theorem thm:cosine for the polynomials (m²−ν)^{2i} (or [KN, Lemma 3]), Fejér–Riesz, Schur, and exact computation.

### Section 9.2, 0 < C ≤ 2 (l. 959–960): my own certificate
- The interval argument as displayed: 0 ≤ T(C) − T(a0) ≤ T(b0) − T(a0) entrywise, norm ≤ largest row sum ρ0, so T(C) > 0 if T(a0) − ρ0·I > 0; a0 = 0 with the limits of β_k. PROVED.
- Implementation (script 2, written before I opened `check_proof.py`): end points c/2³⁰; β_k exact as a quotient of integers; Lo = ⌊2⁶⁰t_k(a0)⌋, Hi = ⌈2⁶⁰t_k(b0)⌉; R' = largest row sum of Hi − Lo; integer matrix M with M_ii = 2⁶⁰ − m(R'+m−1), M_ij = m·Lo_{|i−j|}; Bareiss elimination, all leading principal minors > 0. Since T(a0) − T_lo(a0) ≥ −(m−1)2⁻⁶⁰·I and R'/2⁶⁰ ≥ ρ0, "M positive definite" proves "T(a0) − ρ0·I positive definite" for the exact matrices. Floating point only proposes the right end point.
- Result: certificate complete for every n = 3..29. EXACT. Each cover was verified a second time with enclosures of width 2⁻¹⁰⁰, and for n ≤ 11 (n ≤ 14 in a separate run) a third time with rational numbers and no rounding.

| n | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 14 | 15 | 16 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| intervals, displayed criterion (mine, greedy) | 1 | 4 | 4 | 5 | 6 | 7 | 9 | 10 | 12 | 13 | 15 | 16 | 19 | 20 |
| intervals, centred criterion, step rule of the program | 8 | 8 | 8 | 8 | 8 | 8 | 8 | 8 | 8 | 10 | 10 | 12 | 13 | 15 |
| intervals, centred criterion, greedy | 1 | 2 | 2 | 3 | 3 | 4 | 4 | 5 | 6 | 7 | 8 | 8 | 9 | 10 |

| n | 17 | 18 | 19 | 20 | 21 | 22 | 23 | 24 | 25 | 26 | 27 | 28 | 29 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| intervals, displayed criterion (mine, greedy) | 24 | 26 | 30 | 32 | 37 | 41 | 48 | 55 | 66 | 79 | 103 | 151 | 533 |
| intervals, centred criterion, step rule of the program | 15 | 18 | 20 | 21 | 26 | 29 | 32 | 38 | 45 | 54 | 69 | 103 | 373 |
| intervals, centred criterion, greedy | 12 | 13 | 15 | 16 | 19 | 21 | 24 | 28 | 33 | 40 | 52 | 76 | 266 |

- Margins (double precision): min over C of λ_min(T(C)) is 8.63·10⁻⁵ for n = 29 (at C ≈ 0.749), 9.1·10⁻⁴ for n = 28. NUMERICAL (script 3, block B).
- The counts of my first row can change by one on another machine, because the end points are proposed in floating point; the exact tests do not depend on that.

### n = 30 (l. 962)
- T(149/200) for n = 30: an integer vector v with v^T T v < 0 in rational arithmetic (Rayleigh quotient −6.8426·10⁻⁴). The exact leading principal minors of orders 1..28 are positive and the determinant is negative, so there is exactly one negative eigenvalue. EXACT (script 3, block A). The same holds at C = 3/4. For n = 29 all 28 minors at C = 149/200 are positive.
- NUMERICAL: for n = 30 the matrix fails to be semidefinite for about 0.5923 < C < 0.9180; the minimum over C is negative for n = 30..34 and positive for n ≤ 29.
- The failure concerns the sufficient condition only. NUMERICAL: 𝒱 > 0 at 3480 random points for n = 3..31 (30 digits); the infinitesimal kernel m² + 2Σ_{k<m} c_k β_k(C)² cos kθ, which must be nonnegative at the zeros of F_n if Theorem 9.1 is true, is ≥ 0.038·m² for n = 3..40 on a grid of 1500 values of C in [10⁻³, 10³], the two limits of C, and 1201 angles (script 3, blocks C and D).

### Comparison with `python3 code/check_proof.py shifts` (read only after the above)
- Output (7 s): numbers of intervals `[8, 8, 8, 8, 8, 8, 8, 8, 8, 10, 10, 12, 13, 15, 15, 18, 20, 21, 26, 29, 32, 38, 45, 54, 69, 103, 373]` for n = 3..29. This agrees with "between 8 and 373" in the paper.
- What the program does: grid 2⁻²⁴; lo = ⌊2⁶⁰t_k(a)⌋, hi = ⌈2⁶⁰t_k(b)⌉; Mid = lo + hi, rad = hi − lo; diagonal 2⌊2⁶⁰/m⌋ with radius 2; ρ = largest row sum of rad, diagonal included; test "Mid − ρ·I positive definite" by Bareiss elimination on the upper triangle; first step 1/8, step ×5/4 after a success, ÷2 after a failure.
- **Soundness: yes.** For a ≤ C ≤ b, 2⁶⁰t_k(C) lies in [lo_k, hi_k] by monotonicity (for a = 0, lo is a lower bound of the limit, and β_k(C) ≥ β_k(0+)). So 2⁶¹T(C) = Mid + E with E symmetric and |E_ij| ≤ rad_{|i−j|}; on the diagonal 0 ≤ 2⁶¹/m − 2⌊2⁶⁰/m⌋ < 2. Hence ‖E‖₂ ≤ ρ and T(C) ≥ (Mid − ρ·I)/2⁶¹ > 0. Floor and ceiling are exact integer operations; β_k = m·A·N1/N0 is the correct formula (g_k' = m·[w^k](C+w+1/w)^{m−1}); the elimination is the standard fraction-free one, and a nonpositive pivot only leads to a shorter step. The intervals are contiguous and end exactly at 2. PROVED by reading the code.
- Independent reproduction: my own implementation of the centred test with the same step rule gives exactly the 27 numbers above, with 492 exact tests for n = 29; every division in the elimination was checked to be exact. EXACT (script 5). Running the unchanged function `shifts()` under a tracer shows that its accepted intervals are identical to mine, end point by end point, for n = 5, 12, 20, 29 (script 8).
- The n = 30 check of the program (upper bound of v^T T v from enclosures, −6.843·10⁻⁴) is sound and agrees with my value.
- Negative control: `check_proof.py shifts 30` stops with "no certificate near C = 0.5922…", where λ_min(T(C)) changes sign.
- **The criterion tested is not the displayed one.** The program certifies (M): T(a0) + T(b0) − ρ0·I > 0. The paper displays (L): T(a0) − ρ0·I > 0. (L) implies (M), and (M) is also sufficient. On the cover of the program for n = 29, the matrix T(a0) − ρ0·I has a negative eigenvalue on 369 of the 373 intervals (double precision); on [0.1015625, 0.150390625] an integer vector gives the exact Rayleigh quotient −1.08·10⁻² (script 5). With (L) the smallest possible number of intervals for n = 29 is 533: the largest admissible right end b*(a0) is nondecreasing in a0 on a grid of 2001 points, so the greedy cover is optimal. NUMERICAL (script 7).

## Issues

### 1. minor — l. 959–960 and l. 1445: the criterion that the program verifies is not the one displayed
Quote (l. 959–960): "So the norm of $T(C)-T(a_0)$ is at most the largest row sum $\varrho_0$ of $T(b_0)-T(a_0)$, and $T(C)$ is positive definite if $T(a_0)-\varrho_0I$ is. […] we have covered $(0,2]$ by finitely many intervals (between $8$ and $373$) on which a criterion of this kind was verified in exact integer arithmetic".

Why it needs a fix: the proof for 5 ≤ n ≤ 29 rests on this computation, and the paper does not say which statement was computed. The program tests the centred matrix T(a0) + T(b0) − ρ0·I (rounded). The displayed matrix T(a0) − ρ0·I is not positive definite on most intervals of the program's cover (exact witness above), and with the displayed criterion 373 intervals cannot suffice for n = 29 (533 are needed). The conclusion is not affected: the centred criterion is sufficient (one line, see below), the program is sound, and I verified the displayed criterion independently on finer covers. The lower number 8 is an artefact of the step rule (first step 1/8, growth 5/4).

Suggested replacement for l. 959–960:

> \emph{The matrix $T(C)$ for $0<C\le2$.} If $a_0\le C\le b_0$, then the entries of $T(C)$ lie between those of $T(a_0)$ and of $T(b_0)$, because the $\beta_k$ are nondecreasing. So the entries of $2T(C)-T(a_0)-T(b_0)$ are bounded in absolute value by those of $T(b_0)-T(a_0)$, the norm of this symmetric matrix is at most the largest row sum $\varrho_0$ of $T(b_0)-T(a_0)$, and $T(C)$ is positive definite if $T(a_0)+T(b_0)-\varrho_0I$ is. For $a_0=0$ we take the limits of $\beta_k(C)$ as $C\to0$, which are $0$ if $m-k$ is even and $1$ if $m-k$ is odd. For every $n$ with $3\le n\le29$ we have covered $(0,2]$ by at most $373$ intervals on which this criterion was verified in exact integer arithmetic, with the entries of $T(a_0)$ rounded down and those of $T(b_0)$ rounded up to multiples of $2^{-60}$; see Remark~\ref{rem:computer}.

Suggested addition in l. 1445 after "fraction-free elimination": "; the matrices are $2^{60}\bigl(T(a_0)+T(b_0)-\varrho_0I\bigr)$, formed with the lower bounds at $a_0$, the upper bounds at $b_0$, and a bound for $\varrho_0$ that includes the rounding".

Alternative: keep the text and change the program to the displayed criterion; then the counts become larger (533 for n = 29 with greedy steps).

### 2. minor — l. 901–902: the reason why the configuration for odd n is not a regular n-gon is missing
Quote: "If $n$ is odd, then $n-1$ is even, and the sum does not change if we replace a vertex $x_1$ of a regular $n$-gon of radius $R$ by $-x_1$."

The statement to be proved says "which are not the vertices of a regular n-gon"; the proof does not say why. The reason is routine. Suggested addition: "The new configuration is not a regular $n$-gon: a regular $n$-gon is determined by one of its vertices, so it would be the old one, which does not contain $-x_1$ because $n$ is odd." For even n one may add "so that only two distinct points occur" after "we may take all pairs equal".

### 3. typo — l. 942: the letter a is already in use
Quote: "As $(\cosh a\tau-1)/a^2$ is a nondecreasing function of $a>0$". Line 876 fixed $a=m/n$ for the whole section. Suggested: "As $(\cosh x\tau-1)/x^2$ is a nondecreasing function of $x>0$".

### 4. typo (program, not the paper) — `code/check_proof.py`, l. 605
The docstring of `shifts()` begins "Proposition 9.3(ii)". There is no such statement; 9.3 is Lemma lem:KC. The function proves the hypothesis of the sufficient condition of Section 9.2, that is, Theorem 9.1 for n ≤ 29. Suggested: "Section 9.2 (Theorem 9.1 for n <= 29)."

## What I could not verify

- Theorem thm:cosine (Sections 4–5), used for the polynomials (m²−ν)^{2i}: taken as given; for n ≤ 30 sampled numerically on a grid of angles for i < 1700 (block J), which is not a proof.
- Lemma lem:stieltjes (Section 7), used in Lemma 9.3: taken as given; the representation was confirmed numerically to 3·10⁻⁸ in 6 cases. For n ≤ 29 its use in Section 9.2 is dispensable (script 6).
- Theorem thm:kernel, used in the remark at l. 916, and Theorems thm:topology(iii) and thm:fourier, quoted at l. 872–873: not checked; none is needed for Theorem thm:negshift with n ≤ 29.
- Theorem 9.1 for n ≥ 30 (Sections 9.3–9.5) and Theorem thm:topneg: outside this task.
- The theorems of Fejér–Riesz and Schur are classical and were used as stated; the paper gives no reference for them.
- I did not compile the LaTeX source and did not compare it with `paper/main.pdf` or `paper/main.html`.

## Scripts (all in `code/referee/`, no arguments needed; only script 8 reads a file of the repository, namely `code/check_proof.py`)

| script | content | time |
|---|---|---|
| `R03-toeplitz_1_identities.py` | identities of 9, 9.1, 9.2 (blocks A–K) | 17 s |
| `R03-toeplitz_2_certificate.py` | my certificate for 0 < C ≤ 2, n = 3..29, displayed criterion | 32 s |
| `R03-toeplitz_3_n30.py` | n = 30 at C = 0.745 (exact), minima of λ_min, random test of 𝒱, infinitesimal kernel | 19 s |
| `R03-toeplitz_4_lemKC.py` | consequence of Lemma 9.3 for C > 2 (exact), T(2) | 56 s |
| `R03-toeplitz_5_centered.py` | centred criterion: reproduces the counts of the program; exact witness that the displayed matrix fails on the program's cover | 22 s |
| `R03-toeplitz_6_C_ge_2_intervals.py` | T(C) > 0 on [2, ∞] for n = 3..29 by intervals (exact) | 3 s |
| `R03-toeplitz_7_greedy_optimal.py` | the displayed criterion needs 533 intervals for n = 29 (numerical) | 46 s |
| `R03-toeplitz_8_trace_program.py` | the accepted intervals of `check_proof.py shifts` are identical to those of script 5 | 24 s |
