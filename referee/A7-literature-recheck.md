# A7-literature-recheck — are the three serious issues of `A7-literature` real?

Reviewed: `paper/proof.tex` (764 lines, md5 `e457df79af8c913f325bb8f22a461e0e`) and `notes/PROOF-all-n.md`. Date: 26 December 2026. Line numbers refer
to `paper/proof.tex`. No existing file was changed.

Mathematics: **PROVED** (I derived it by hand), **EXACT** (rational or symbolic arithmetic), **NUMERICAL** (digits stated, never a proof).
Sources: **[D]** I read the document itself; **[W]** read through the web tool, which paraphrases; **[2]** second-hand.

---

## 0. Result

| Issue | Real? | In one sentence |
|---|---|---|
| 1. Novelty (l. 62–64, title, abstract) | **Yes** | The sentence on l. 62 is false, and Theorem `thm:main` is contained in Theorem 1 of Khandhawit–Nikolov (17 December 2026). |
| 2. Newton step, `Q_j`, equation, kernel | **Yes, and larger than reported** | The nodes, the polynomials `Q_j`, their positivity **and also the squares** are in AFTD (15 December 2026). |
| 3. Complete monotonicity in `k^2` | **Yes** | Up to strictness, `prop:monotone`(i) is a special case of a theorem of P. Hartman (1979). |

**None of the three is an error in the proof.** They concern what the paper says about the literature. All three can be repaired by text and
citations. The complete replacement text is in Section 5. I applied it to a copy: every citation and label resolves and all formulas parse.

**Corrections to the referee.**

1. The list of A7 of what is different here begins with "squares of Gegenbauer polynomials". That is wrong. AFTD uses exactly the same squares, without
   the name Gegenbauer (Section 2.2, PROVED and EXACT). If that suggested wording were used, the paper would contain a new false claim of novelty.
2. The same list contains "complete monotonicity in the square of the frequency". By A7's own issue 3 this is Hartman's.
3. The Newton step is not in the text of the AFTD post. It is in the Lean files of the same date, so the files must be cited.
4. Theorem `thm:fourier` for real `p > n-1` is not stated elsewhere, but the method of Khandhawit–Nikolov gives it with one extra line
   (Section 2.5, PROVED). It should be presented as a small extension.
5. Hornung's record carries the date 10 December but was created on 25 December. The step from the circle to the equations was added to
   their Lean files on 24 December. That step had been known since 2017, so this does not change the conclusion.
6. **Missed by the referee as an issue:** the system `E_1 = ... = E_{n-1} = 0` of `lem:fourier` is also not new. It is Theorem 1 of Bosuwan–Ruengrot
   (2017) for `H = 0` and Theorem 2.3 of Bosuwan (2020) for `H >= 0` (Section 2.4, PROVED and EXACT).

---

## 1. Issue 1: "The conjecture was known for small $n$ only."

### 1.1 The sentence is false

It is contradicted by the two preprints that the next sentence of the paper cites. I read both [D].
- Shmalo (3 December), Theorem 1.2(b): **every** `n` and `H >= 0`, if `|x_j| b <= R^2+H` for each point with `|x_j| < b = max |x_i|`.
- Khandhawit (9 December), Theorem 1.2: **every** `n`, `H = 0`, if all points lie in the closed disc bounded by the circle.

It is also contradicted by four complete proofs that were public before 26 December.

| Who | First public | Scope | Read |
|---|---|---|---|
| V. Hornung, doi:10.5281/zenodo.25603672 | in parts, 8–10 Dec (see correction 5) | `H = 0`, `n >= 3`, distinct points; Lean | [W] |
| AFTD, research blog, OP-3583 | 15 Dec | `H = 0`, integer exponents; Lean | [W] |
| repository vinnor/proof-ledger | 15 Dec | `H = 0` | [W] |
| T. Khandhawit, N. Nikolov, doi:10.5281/zenodo.25335617 | 17 Dec | all `H >= 0`, all real exponents, repeated points allowed | [D], all 6 pages |

None of these pages reports a peer review; Hornung's page says that no mathematician has reviewed the text.

### 1.2 Theorem `thm:main` is contained in Khandhawit–Nikolov, Theorem 1 (PROVED)

Their theorem: let `H >= 0`, `m >= 2`, let `A_1,...,A_m` be points different from the centre (repetitions allowed) and `lambda != 0` real. If
`sum_j (|P-A_j|^2+H)^(lambda/2)` is finite and constant on the circle, then `lambda = 2p` with an integer `1 <= p <= m-1`, and `p = m-1` only for a regular
`m`-gon about the centre. Conversely, for a regular `m`-gon the sum is constant for these `p`.

*Deduction.* Let `x != 0`, `p >= n-1` real, and let the sum in the paper be constant. A point at the origin contributes the constant `(H+1)^p`; drop these
points, and let `n' >= 1` points remain. If `n' = 1`, the sum is `(H+1+r^2-2r cos t)^p` with `r > 0`, `p > 0`, which is not constant. If `n' >= 2`, then `p` is an
integer with `p <= n'-1 <= n-1`. So `p > n-1` is impossible, and `p = n-1` gives `n' = n` and a regular `n`-gon. This is all of `thm:main`.

### 1.3 The proof of Khandhawit and Nikolov is correct (PROVED, re-derived line by line)

Take the unit circle, `A_j = r_j e^{i phi_j}`, `cosh y_j = (1+H+r_j^2)/(2r_j)`, `D_j(t) = cosh y_j - cos(t-phi_j)`; then `|e^{it}-A_j|^2+H = 2 r_j D_j(t)`.

- **(a) The exponent is an even integer.** Let `alpha = lambda/2`, `u = min y_j`, attained at `j = 1`, `phi_1 = 0`. For `u > 0` the identity extends to `|Im t| < u`,
  because `Re D_j >= cosh y_j - cosh(Im t) > 0`. At `t = iu` every `D_j` not identical to `D_1` still has positive real part. So `D_1^alpha` extends
  holomorphically across `iu`, where `D_1` has a simple zero. The residue of the logarithmic derivative is `alpha`, so `alpha` is an integer `>= 0`. For
  `u = 0` (`H = 0`, `r_1 = 1`) we have `D_1 = 2 sin^2(t/2)`; the extension is even and has order `2 alpha`, so again `alpha` is an integer.
- **(b) Pair identity.** With `W_ij = cosh(p log(r_i/r_j)) + 2 sum_{k=1}^p c_k cosh(log(h_k(y_i)/h_k(y_j))) cos k(phi_i-phi_j)`, `c_k = 1-k/(p+1)`, the Fourier equations
  give `sum_{i,j} (r_i r_j)^p W_ij = m sum_i r_i^{2p}`, and `W_ii = p+1`.
- **(c) Lemma 3.** `sum_{|k|<=p} c_|k| (p^2-k^2)^l e^{ik theta} >= 0`. For `p = 1, 2` this is direct. For `p >= 3` let `a = p/(p+1) >= 3/4`, `f(t) = (1-a|t|)(1-t^2)^l` and
  `C(s) = int_0^1 f(t) cos(st) dt`. With `g = -f'-2ltf = a(1-t^2)^l + 2lt^3(1-at)(1-t^2)^{l-1} >= 0` one gets `2lC'+sC = int_0^1 g sin(st) dt`. The function `g` is decreasing,
  because `3t <= (3/4)(1+4t^2) <= a(1+4t^2)`; the first inequality is `(1-2t)^2 >= 0`. Hence the integral is `>= 0`, `e^{s^2/(4l)} C(s)` is nondecreasing and `C > 0`.
  Poisson summation gives the claim.
- **(d) Lemma 4.** `b_k = h_k'/h_k` satisfies `0 <= b_k <= p-k`, `b_0 < p` and `b_k(y) = int_y^oo (sinh y/sinh t)^{2p} (p^2-k^2+b_k^2) dt`. The successive approximations
  from `0` are polynomials in `p^2-k^2` with nonnegative coefficients and stay below `b_k`. The kernel has integral `<= 1/(2p)`, so for `k >= 1` they converge
  with factor `(p-k)/p < 1`. For `k = 0` the upper bound is enough, because only the constant term is increased. With (c) this gives
  `sum c_|k| cosh(L_k) e^{ik theta} >= 0`.
- **(e) End.** `y` is 1-Lipschitz in `log r`, so `W_ij >= 0`, and `W_ij > 0` if `r_i != r_j`. The diagonal terms alone give `m >= p+1`. If `m = p+1`, all other `W_ij` vanish, so
  the radii agree and the Fejér kernel vanishes at all differences of angles: a regular `m`-gon.

Script 3 tests each step (symbolic, EXACT and NUMERICAL parts); no deviation.

### 1.4 How serious is it?

The referee's "fatal for the claim of novelty only" is fair. The present title is literally true ("A proof of ..."), but together with the abstract ("We prove that ...")
and l. 62 it presents a settled question as open. This must be changed before the paper is shown to anyone.

---

## 2. Issue 2: the Newton step, `Q_j >= 0`, the equation, the kernel

### 2.1 Same nodes, same polynomials (PROVED, EXACT)

For `0 <= k <= m`: `prod_{h<j} ((m-h)^2-k^2) = [(m-k)!/(m-k-j)!] [(m+k)!/(m+k-j)!] = j!^2 C(m-k,j) C(m+k,j)`. Hence AFTD's ladder `K_0 = F_n`,
`K_{j+1} = ((m-j)^2-k^2) K_j` (coefficientwise) is `K_j = (j!^2/n) Q_j` with the `Q_j` of `eq:Q`. Script 1 confirms this for all `p <= 45` (33510 coefficients, no failure).
The Lean lemmas `op3583_newton_nonneg` and `op3583_planar_ladder` are the reduction and the positivity.

### 2.2 Also the same squares (PROVED, EXACT) — the referee's list of differences is wrong here

Let `alpha > 0` be AFTD's real parameter, `lambda = alpha+1`, `mu = alpha/2+1 = (lambda+1)/2`. AFTD uses the autocorrelations `g_l(r) = sum_s v_s v_{s+r}` with `v_0 = 1`, `v_s = 0` for
`s > l`, and `v_{s+1}/v_s = (alpha+2+2s)(l-s)/((s+1)(alpha+2l-2s))`.

*Identification.* `C_l^(mu)(cos phi) = sum_s a_s e^{i(l-2s)phi}` with `a_s = (mu)_s (mu)_{l-s}/(s!(l-s)!)`, and
`a_{s+1}/a_s = (mu+s)(l-s)/((s+1)(mu+l-s-1))`. This is the same ratio. So `sum_{|r|<=l} g_l(|r|) e^{ir theta} = |sum_s v_s e^{is theta}|^2` is a positive multiple of
`C_l^(mu)(cos(theta/2))^2`. For `alpha = j` these are the squares `C_i^(j/2+1)(cos(theta/2))^2` of l. 144–145 of the paper.

*Their comparison lemma is `kappa_i >= 0`.* The lemma `op3583_planar_comparison` (15 December; `alpha = 1` or real `alpha >= 2`) says: a linear functional that is `>= 0` on all autocorrelations
satisfying a certain second-order difference equation of order `l`, for `l = 0..N`, is `>= 0` on the coefficient sequence of `T_N`. In row `i < l` of that equation the
coefficient of `g(i)` is `(alpha+2(i+1))(l-i)(alpha+2+i+l) > 0`. So the solutions supported on `0..l` form a line, spanned by `g_l`; an autocorrelation has `g(0) >= 0`, so it is
`c g_l` with `c >= 0`. Since `g_l` has exact degree `l`, `g_0,...,g_N` is a basis and `T_N = sum beta_l g_l` in one way. The coordinate functionals give `beta_l >= 0`; the converse is
trivial. Comparing values at `theta = 0` gives `beta_l (sum_s v_s)^2 = lambda kappa_l`. So the lemma is equivalent to `kappa_l >= 0` in `thm:squares` for `lambda = 2` and real `lambda >= 3`.
Script 2 confirms this exactly for 12 rational `alpha` and `n <= 13` (1248 coefficients, no failure).

*What is really different in the paper:* the identification as Gegenbauer squares; closed formulas for the `kappa_i` in which the sign is visible; the information
`kappa_N > 0`, `kappa_{N-1} = 0`, `kappa_i > 0` for `i <= N-2` (`lambda > 1`); and the parameters in `(1,2)` and `(2,3)`.

### 2.3 Theorem `thm:cosine` (PROVED)

It is not stated in the sources, but it is close to both.
- *From AFTD:* their Newton lemma needs only the signs of the divided differences at `m^2,(m-1)^2,...`. The paper adds the mean value theorem for divided differences.
- *From Khandhawit–Nikolov:* their Lemma 3 is `eq:cosine` for `phi(nu) = (m^2-nu)^l` (script 3, EXACT, 1785 coefficients). If `(-1)^j phi^(j) >= 0` for **all** `j`, then
  `x -> phi(m^2-x)` is absolutely monotone on `[0,m^2)`, so by Bernstein's theorem it is a power series in `x` with coefficients `>= 0`, also at `x = m^2` by monotone convergence.
  Lemma 3 then gives `eq:cosine`. So "Hartman + Lemma 3" is already a proof of `thm:kernel`.

What remains is the statement with only `m` derivatives on a finite interval.

### 2.4 Other ingredients with earlier sources

| Paper | Earlier source |
|---|---|
| `lem:fourier`, `eq:Ek` for `p = n-1` | Bosuwan–Ruengrot 2017, Theorem 1 (`H = 0`); Bosuwan 2020, Theorem 2.3 (`H >= 0`) [D] — **not credited there, and not listed as an issue by the referee** |
| `prop:criterion` | Shmalo, Proposition 3.2; Khandhawit, Propositions 3.3 and 3.4 [D] (both are named in the paper) |
| `lem:ode`(i) | Khandhawit, equation (33), in other coordinates [D]; proof-ledger [W]; Khandhawit–Nikolov [D] |
| `lem:lipschitz` | Khandhawit–Nikolov, same computation [D] |
| `thm:kernel` for `p = n-1` | asked in Khandhawit, Section 6 [D]; proved by AFTD and proof-ledger (15 Dec) and, with the shift, by Khandhawit–Nikolov (17 Dec) |

*The Fourier system (PROVED).* In Bosuwan's (2.2) the square root is `sqrt((r^2+1+H)^2-4r^2) = 2r sinh Y`, so the bracket `r^2+1+H+sqrt(...)` is `2r e^Y`, their coefficient is
`B_k = (2r)^{m-k} h_k(Y)`, and `B_k |x|^k = 2^{m-k} f_k(r)`. Script 7 confirms this and the case `H = 0` exactly (2106 cases, `n <= 13`, no failure), together with a direct
expansion of `(H+1+r^2-2r cos t)^m`.

### 2.5 Real `p`: a small extension of Khandhawit–Nikolov (PROVED)

`thm:fourier` for real `p > n-1` assumes only that the coefficients of orders `1..n-1` vanish. This is not in the sources. Their method gives it as follows. Let `p >= m = n-1` be real,
`0 <= k <= m`. By `eq:hkseries`, `h_k` is a constant times `e^{(p-k)y} F(e^{-2y})`, `F = 2F1(-p,k-p;k+1;.)`, and Euler's transformation gives
`F'(z) = (p(p-k)/(k+1)) (1-z)^{2p} 2F1(k+1+p,1+p;k+2;z) >= 0`. Hence `b_k = h_k'/h_k <= p-k`, and `b_0 < p`. The integral equation of 1.3(d) holds with
`p^2-k^2 = (p^2-m^2) + x_k`, `x_k = m^2-k^2`, and gives `b_k >= 0`. The successive approximations are polynomials in `x` with coefficients `>= 0`, they stay below `b_k`, and for `k >= 1` they converge with
factor `(p-k)/p < 1`. Now apply Lemma 3 **with the integer `m` in place of `p`** to `cosh P_j - 1`, where `P_j` is the integral of the `j`-th approximation. In the limit this is
`sum_{|k|<=m} c_|k| (cosh L_k - 1) e^{ik theta} >= 0`, which is `eq:toshow` for all real `p >= m`; `thm:kernel` and `thm:fourier` follow as in the paper. Script 4 tests this (NUMERICAL, 40 to 120 digits).

### 2.6 What I did not find elsewhere

I searched the full text of seven sources (Shmalo, Khandhawit, Khandhawit–Nikolov, both Nikolov–Rafailov papers, Bosuwan, Bosuwan–Ruengrot) for Gegenbauer, complete monotonicity, nondegeneracy,
Jacobian, isolated, topology, Euler number, bundle, homotopy, perturbation, negative shift and similar words. Nothing relevant was found on: `thm:cosine` in its form with finitely many derivatives; the values
of the `kappa_i` and their signs for all real `lambda >= 1`; `thm:fourier` for real `p`; the topology of the solution set; stability for every `n` uniformly in `H`; negative `H`. The only
earlier stability estimate is Shmalo, Theorem 1.3 (explicit constants, for `n <= 18` or under their condition on the norms). *Not found is not the same as new.*

---

## 3. Issue 3: complete monotonicity in `k^2` is Hartman's

### 3.1 The theorem applies (PROVED)

P. Hartman, Math. Ann. 241 (1979), Theorem 3.1, pp. 262–263 [D: scan], in my words: let `x'' + p(t) x' - q(t,lambda) x = 0` be disconjugate on `[b,omega)`, with `q` continuous and `dq/dlambda` completely
monotone in `lambda`. Then, for the principal solution `x` at `omega`, `-d/dlambda (x'/x)` exists and is completely monotone in `lambda`. Corollary 3.1, formula (3.15), p. 264, is the integrated form for
`log(x(tau)/x(t))`.

Take `psi'' = q psi`, `q = nu + p(p+1)/sinh^2 y`, on `[b,oo)`, `b > 0`, `nu >= 0`.
- `q > 0`, so no nontrivial solution has two zeros (between them it would be positive and convex). The equation is disconjugate.
- By `eq:psiinf`, `psi ~ 2^p e^{-sqrt(nu) y}`, so `int^oo psi^{-2} = oo` and `psi` is principal at infinity, also for `nu = 0`.
- `dq/dnu = 1` is completely monotone.

Since `psi'/psi = -Q`, the theorem says `(-1)^{j-1} d^j Q/dnu^j >= 0` for `j >= 1`. This is `eq:Qj` with `>=`, hence `prop:monotone`(i) with `>=`.

### 3.2 Strict inequality needs one more sentence (PROVED)

If one of these derivatives vanished at some `nu_0 > 0`, it would vanish on `[nu_0,oo)`, because its absolute value is nonincreasing, and then everywhere by analyticity. So `Q` would be a polynomial in `nu`. But
`sqrt(nu) <= Q <= sqrt(nu + p(p+1)/sinh^2 y)`, which follows from `Q' = Q^2-q`, `q` decreasing and `Q -> sqrt(nu)`; no polynomial does this. The direct proof in the paper is short, correct and also gives
strictness, so it can stay as a self-contained version.

### 3.3 The same equation is an example in Hartman's 1976 paper (PROVED, [D])

With `t = coth y` the equation is Legendre's, `[(t^2-1)x']' - [p(p+1)+kappa^2/(t^2-1)]x = 0`, and `psi(y;kappa) = 2^p Gamma(1+kappa) P_p^{-kappa}(coth y)`: both sides are principal at `t = 1`, and
`((t-1)/(t+1))^{kappa/2} = e^{-kappa y}` gives the constant. Hartman, Ann. Scuola Norm. Sup. Pisa (4) 3 (1976), p. 272, treats this equation and these functions with parameter `mu^2`. That paper states the
monotonicity of the solutions themselves; the version for logarithms, which is needed here, is the one of 1979.

### 3.4 What is not Hartman's

`b(y;p^2) = 0`, hence `L >= 0` on `[0,m^2]`, and `b(y;0) < p`. Both are elementary.

### 3.5 The remark on l. 547–550 is true (PROVED)

For `nu` outside `(-oo,0]` multiply `psi'' = (nu+q_0) psi`, `q_0 = p(p+1)/sinh^2`, by the conjugate of `psi` and integrate by parts:
`Q(y;nu)|psi(y)|^2 = nu int|psi|^2 + int|psi'|^2 + int q_0|psi|^2` over `(y,oo)`. So `psi(y) != 0`, `Q` is analytic there, positive for `nu > 0`, and `Im Q` has the sign of `Im nu`: a complete
Bernstein function. This formula makes the remark a second proof of (i) with `>=`, so I put it into the replacement text.

---

## 4. Further findings

1. **l. 57** cites Bosuwan–Ruengrot for the shift. That paper has no shift [D]. The source is Bosuwan 2020, Conjecture 2.2 [D].
2. **l. 36**, "in 2012": the conjecture is already in Remark 2.3 (p. 161) of Nikolov–Rafailov, Pacific J. Math. 253 (2011). I read the journal version [D]. It also reports `n = 3` and `n = 4` as
   verified, without proof.
3. **`README.md` and `notes/STATUS.md` are outdated** in the other direction: they still call the conjecture unproved and the pair kernel open. Text in Section 5.2.
4. **The unfinished new draft** in the session scratchpad (`v2/new.tex`, 13:34) has the same defects: it names neither Hornung, AFTD, proof-ledger nor Khandhawit–Nikolov; it says that the paper answers Khandhawit's
   question, which had been answered on 15 and 17 December; its remark on Hartman says only that the result "belongs to a circle of known results"; and it gives pages 257–282 for Hartman (correct: 257–281).
5. **When was the present proof found?** The note is dated 26 December, 12:26, and the paper 12:50. In the project folder the later proofs are first mentioned at 12:53, in a script of the literature referee. This agrees
   with independent discovery but does not prove it. Because the polynomials, nodes and squares coincide with AFTD's, a reader will ask. The author must confirm the sentences proposed in block 19 of Section 5.1.

---

## 5. Repair in full

### 5.1 `paper/proof.tex`

The blocks are generated from `code/referee/A7-literature-recheck_repair_text.py`, which applies them to a copy (`python3 A7-literature-recheck_repair_text.py OUT.tex`) and never changes the
original. Result: all blocks apply, 17 bibliography items, every citation and label resolves; the project's own renderer parses 1078 formulas without a problem. I looked at the typeset pages.

**Block 1 — title (suggestion, the choice is the author's): replace l. 25 (“\title[A proof of the Nikolov--Rafailov conjecture]{A proof of the Nikolov--Rafailov conjecture\\ on sums of powered distances}”).**

```latex
\title[The Nikolov--Rafailov conjecture]{The Nikolov--Rafailov conjecture on sums of powered distances:\\ another proof, stability, and the topology of the solution set}
```

**Block 2 — abstract: replace l. 34–44 (from “Let $x_1,\dots,x_n$ be points of the plane, not all at the o…” to “…ge0$, and rigidity for slightly negative $H$.”).**

```latex
Let $x_1,\dots,x_n$ be points of the plane, not all at the origin. If $\sum_j|z-x_j|^{2(n-1)}$ is constant on the unit circle, then
the $x_j$ are the vertices of a regular $n$-gon centred at the origin. This was conjectured by Nikolov and Rafailov in 2011, and
proofs for every $n$ were made public by several authors in December 2026; Khandhawit and Nikolov also treated the sums
$\sum_j(H+|z-x_j|^2)^p$ for all $H\ge0$ and all real $p$. We give another proof for $p=n-1$ and for real $p>n-1$, where no such
configuration exists. As in the proofs by Khandhawit and Nikolov and by AFTD, the main step is the positivity of a pair kernel built
from the Fej\'er kernel. It rests on two facts. By a theorem of Hartman, the logarithms of the radial functions of the problem are completely monotone in the
square of the frequency. And for every function $\varphi$ that is completely monotone up to order $n-1$ on $(0,(n-1)^2)$ the
cosine sum $\sum_{|k|<n}(1-|k|/n)\varphi(k^2)e^{ik\theta}$ is nonnegative. The second fact reduces to the
nonnegativity of certain explicit trigonometric polynomials. This was also proved by AFTD, by comparison with a family of squares; we
identify these as squares of Gegenbauer polynomials and compute the coefficients. Finally we describe the topology of the solution set: modulo rotation and scaling the solutions are the
$(n-1)!$ nondegenerate zeros of a section of a vector bundle with Euler number $(n-1)!$. This gives, for every $n$, a stability
estimate that is uniform in $H\ge0$, and rigidity for slightly negative $H$.
```

**Block 3 — history (replaces l. 54-64): replace l. 54–64 (from “If $x_1,\dots,x_n$ are the vertices of a regular $n$-gon, th…” to “… the Fej\'er kernel (Section~\ref{sec:pair}).”).**

```latex
If $x_1,\dots,x_n$ are the vertices of a regular $n$-gon, then $\sum_j|z-x_j|^{2(n-1)}$ is constant on every circle
concentric with the polygon. Nikolov and Rafailov \cite[Remark~2.3]{NR11}, \cite[Conjecture~1]{NR} conjectured the converse: if
$x_1,\dots,x_n$ are distinct points of the plane and $\sum_j|z-x_j|^{2(n-1)}$ is constant on a circle, then the $x_j$ are the
vertices of a regular $n$-gon with the same centre. Bosuwan \cite[Conjecture~2.2]{Bosuwan} extended the conjecture to the sums in
which $|z-x_j|^2$ is replaced by $H+|z-x_j|^2$ with $H\ge0$; the point $z$ then runs over a circle at height $\sqrt H$ above the
plane of the $x_j$. The exponent $n-1$ is critical: the conditions are $2n-2$ real equations for $2n$ real unknowns, which leaves
the two parameters of the regular polygons (radius and rotation).

\subsection{Earlier work}\label{sec:history}
The case $n=3$ was settled by Nikolov and Rafailov \cite[Proposition~2]{NR} for $H=0$ and by Bosuwan
\cite[Corollary~2.5]{Bosuwan} for $H\ge0$; in \cite[Remark~2.3]{NR11} the case $n=4$, $H=0$ is reported as verified, without proof.
Bosuwan and Ruengrot \cite{BR} wrote the condition for $H=0$ as a system of $n-1$ complex equations and treated special
configurations, among them points of equal norm; Bosuwan \cite[Theorem~2.3]{Bosuwan} gave the system for $H\ge0$. In December 2026 the
following preprints and formal proofs appeared. To our knowledge none of them had been peer reviewed when this was written.
\begin{enumerate}[label=\textup{(\roman*)}]
\item Shmalo \cite{Shmalo} (3 December) proved the shifted conjecture for $n\le18$, with computer assistance, and for every $n$ if
$|x_j|\,b\le1+H$ for all points with $|x_j|<b$, where $b=\max_i|x_i|$. In these cases they also gave a stability estimate.
\item Khandhawit \cite{Khandhawit} (9 December) proved the case $H=0$ for $n\le606$, with computer assistance, and for every $n$ if
all points lie in the closed unit disc.
\item Proofs for every $n$ and $H=0$ were given by Hornung \cite{Hornung} (posted in parts from 8 December on) and by AFTD
\cite{AFTD} (15 December), both with Lean formalisations, and in the repository \cite{Ledger} (15 December).
\item Khandhawit and Nikolov \cite{KN} (17 December) gave an analytic proof for all $n$, all $H\ge0$ and all real exponents.
\end{enumerate}
Theorem~\ref{thm:main} below is contained in \cite[Theorem~1]{KN}. Indeed, points at the centre contribute constants and can be
dropped. For one remaining point the sum is not constant, and for $n'\ge2$ remaining points it is shown in \cite{KN} that an exponent
$p>0$ for which the sum is constant is an integer with $p\le n'-1$, and that $p=n'-1$ occurs only for regular $n'$-gons.

The proofs in \cite{AFTD,KN,Ledger} and the present one have the same frame: the Fourier system, the paired Fej\'er test of
\cite{Khandhawit}, and a second-order equation for the radial functions, or its Riccati form, in which $k^2$ is a parameter. They differ
in the proof that the pair kernel is positive. In \cite{KN} the logarithmic derivatives of the radial functions are approximated by
polynomials in $p^2-k^2$ with nonnegative coefficients, and the corresponding cosine sums are estimated by a Fourier integral. In
\cite{AFTD} the signs of the divided differences of these logarithmic derivatives are derived from the Riccati equation, and the
polynomials \eqref{eq:Qintro} below are compared with certain squares by induction. Here we use a theorem of Hartman \cite{Hartman76,Hartman79} on complete monotonicity in a spectral
parameter, and Newton interpolation with the same nodes, the same polynomials and the same squares as in \cite{AFTD}; we identify the
squares as squares of Gegenbauer polynomials and determine the coefficients explicitly.

We have not found the following elsewhere: Theorem~\ref{thm:cosine} as a statement about functions that are completely monotone on a
finite interval; the coefficients in Theorem~\ref{thm:squares} and their signs for all real $\lambda\ge1$; Theorem~\ref{thm:fourier}
for real $p>n-1$, where only the Fourier coefficients of orders $1,\dots,n-1$ are assumed to vanish; and the results of
Sections~\ref{sec:topology} and~\ref{sec:remarks} on the topology of the solution set, on stability for every $n$ uniformly in
$H\ge0$, and on negative $H$.
```

**Block 4 — after thm:main: replace l. 80 (“The case $H=0$ is the conjecture of Nikolov and Rafailov. We obtain slightly more:”).**

```latex
The case $H=0$ is the conjecture of Nikolov and Rafailov, the case $H\ge0$ is Bosuwan's extension, and the whole theorem is
contained in \cite[Theorem~1]{KN}. We obtain slightly more:
```

**Block 5 — before thm:cosine: append to the text of l. 84.**

```latex
The proof is by Newton interpolation, with
the nodes and the polynomials used in \cite{AFTD}.
```

**Block 6 — example after thm:cosine: replace l. 101 (“$[0,m^2]$; for instance $\varphi(\nu)=(m^2-\nu)^j$ is allowed.”).**

```latex
$[0,m^2]$; for instance $\varphi(\nu)=(m^2-\nu)^\ell$ with an integer $\ell\ge0$ is allowed. For these functions \eqref{eq:cosine} is
\cite[Lemma~3]{KN}. That lemma implies \eqref{eq:cosine} whenever $(-1)^j\varphi^{(j)}\ge0$ for all $j\ge0$, since then $\varphi$ is
the sum of its Taylor series at $m^2$, by Bernstein's theorem on absolutely monotone functions.
```

**Block 7 — after thm:topology: append to the text of l. 123.**

```latex
A stability estimate with explicit constants, in terms
of the oscillation of the sum, was given earlier by Shmalo \cite[Theorem~1.3]{Shmalo} for $n\le18$ and under their condition on the norms.
```

**Block 8 — outline, radial functions: replace l. 135–136 (from “and $k^2$ enters the equation as spectral parameter. From th…” to “…$L\geq0$ whose derivatives alternate in sign.”).**

```latex
and $k^2$ enters the equation as spectral parameter; this equation is also used in
\cite{Khandhawit,KN,Ledger}. A theorem of Hartman \cite[Theorem~3.1]{Hartman79}, of which we give a short direct proof in
Section~\ref{sec:monotone}, shows that $L_k=L(k^2)$ with a function $L$ whose derivatives alternate in sign; moreover $L\ge0$ on
$[0,m^2]$, because $L$ is decreasing and vanishes at $p^2$.
```

**Block 9 — outline, squares: replace l. 144–145 (from “In Section~\ref{sec:squares} we show that the left-hand side…” to “…os\frac\theta2)^2$ of Gegenbauer polynomials.”).**

```latex
The interpolation at these nodes and the inequality \eqref{eq:Qintro} also occur in \cite{AFTD}, the former in the accompanying Lean files.
In Section~\ref{sec:squares} we show that the left-hand side is a combination with nonnegative coefficients of the squares
$C_i^{(j/2+1)}(\cos\frac\theta2)^2$ of Gegenbauer polynomials, and we compute the coefficients. The squares are the same as in
\cite{AFTD}, see Remark~\ref{rem:aftd}.
```

**Block 10 — before lem:fourier (credit for the system; found in this recheck): insert before l. 201.**

```latex
For $p=n-1$ the equations $E_1=\dots=E_{n-1}=0$ with the sums \eqref{eq:Ek} below are those of \cite[Theorem~1]{BR} for $H=0$ and
of \cite[Theorem~2.3]{Bosuwan} for $H\ge0$.
```

**Block 11 — before lem:lipschitz: insert before l. 213.**

```latex
The next lemma reduces the case $H>0$ to estimates in the variable $y=Y(r)$. The same step is used in \cite{KN}.
```

**Block 12 — after eq:Q: append to the text of l. 268.**

```latex
The polynomials $K_j=\frac{j!^2}n\,Q_j$ form the ``angular ladder'' of \cite{AFTD}: $K_0=F_n$, and the
coefficients of $K_{j+1}$ are those of $K_j$ multiplied by $(m-j)^2-k^2$. The following proposition is also proved there.
```

**Block 13 — remark on the squares of AFTD, before the last remark of the section: insert before l. 468.**

```latex
\begin{remark}\label{rem:aftd}
The squares in Theorem~\ref{thm:squares} are those of \cite{AFTD}. There one fixes $\alpha=\lambda-1$ and puts $g_l(r)=\sum_sv_sv_{s+r}$, where
$v_0=1$, $v_s=0$ for $s>l$, and
\[
  \frac{v_{s+1}}{v_s}=\frac{(\alpha+2+2s)(l-s)}{(s+1)(\alpha+2l-2s)}\qquad(0\le s<l).
\]
Since $C_l^{(\mu)}(\cos\phi)=\sum_{s=0}^l\frac{(\mu)_s(\mu)_{l-s}}{s!\,(l-s)!}\,e^{i(l-2s)\phi}$, the $v_s$ are proportional to the coefficients of
$C_l^{(\mu)}$ with $\mu=\frac\alpha2+1=\frac{\lambda+1}2$, and $\sum_{|r|\le l}g_l(|r|)e^{ir\theta}=\bigl|\sum_sv_se^{is\theta}\bigr|^2$ is a positive multiple of
$\widehat C_l(\theta)^2$. It is proved in \cite{AFTD}, by induction on $N$, that every linear functional which is nonnegative on $g_0,\dots,g_N$ is
nonnegative on the coefficient sequence of $T_N^\lambda$. As $g_0,\dots,g_N$ are linearly independent, this says exactly that the
coefficients $\kappa_l$ are nonnegative. The Lean version assumes $\lambda=2$ or $\lambda\ge3$. Theorem~\ref{thm:squares} gives the
values of the $\kappa_l$ and holds for all real $\lambda\ge1$; for Proposition~\ref{prop:Q} integers $\lambda$ suffice.
\end{remark}
```

**Block 14 — before lem:ode: insert before l. 484.**

```latex
For integers $p$ the equation in part (i) of the following lemma is also used in \cite{KN,Ledger}, and in other coordinates in
\cite[(33)]{Khandhawit}.
```

**Block 15 — before prop:monotone: insert before l. 514.**

```latex
Apart from the strictness of the inequalities, part (i) of the next proposition is a special case of a theorem of Hartman
\cite[Theorem~3.1 and formula (3.15)]{Hartman79}. Indeed, the equation in Lemma~\ref{lem:ode}(ii) is disconjugate, since its potential
$q=\nu+p(p+1)/\sinh^2y$ is positive; $\psi$ is its principal solution at infinity by \eqref{eq:psiinf}; and $\partial_\nu q=1$ is completely monotone
in $\nu$. In the variable $t=\coth y$ the equation becomes Legendre's equation
$[(t^2-1)x']'-\bigl[p(p+1)+\kappa^2/(t^2-1)\bigr]x=0$, and $\psi(y;\kappa)=2^p\,\Gamma(1+\kappa)\,P_p^{-\kappa}(\coth y)$; this equation is one of the examples
in \cite[p.~272]{Hartman76}. Hartman's proof uses a comparison theorem and finite differences. The direct proof below also gives strict
inequalities.
```

**Block 16 — remark on Weyl functions: replace l. 548–549 (from “Statement (i) is an instance of a general fact: $\nu\mapsto-…” to “…Q(y;\cdot)$ is a complete Bernstein function.”).**

```latex
Here is another way to see (i). Let $\nu\in\CC\setminus(-\infty,0]$, $\re\sqrt\nu>0$, and $q_0(v)=p(p+1)/\sinh^2v$. Then $\psi=\psi(\cdot\,;\sqrt\nu)$ decays
exponentially at infinity, and multiplying $\psi''=(\nu+q_0)\psi$ by $\bar\psi$ and integrating by parts we get
\[
  Q(y;\nu)\,|\psi(y)|^2=\nu\int_y^\infty|\psi|^2dv+\int_y^\infty|\psi'|^2dv+\int_y^\infty q_0|\psi|^2dv .
\]
Hence $\psi(y)\ne0$, $Q(y;\cdot)$ is analytic in $\CC\setminus(-\infty,0]$ and positive on $(0,\infty)$, and its imaginary part has the sign of the imaginary part of $\nu$. So
$Q(y;\cdot)$ is a complete Bernstein function \cite[Theorem~6.2]{SSV}, which implies \eqref{eq:Qj} with $\ge$ in place of $>$. In other words, $\nu\mapsto-Q(y;\nu)$ is, up to
the sign of the spectral parameter, the Weyl function of a Schr\"odinger operator with nonnegative potential on a half-line.
```

**Block 17 — before thm:kernel: insert before l. 556.**

```latex
For $p=n-1$ the positivity of the pair kernel had been posed as a question by Khandhawit \cite[Section~6]{Khandhawit}. It was proved in
\cite{AFTD,Ledger}, and in \cite{KN} together with the reduction for $H>0$.
```

**Block 18 — after the proof of thm:fourier: insert after l. 593.**

```latex
\begin{remark}
For $p=n-1$ Theorem~\ref{thm:fourier} is part of \cite[Theorem~1]{KN}. The method of \cite{KN} also applies to real $p>n-1$, which is not
stated there. By \eqref{eq:hkseries} and Euler's transformation of ${}_2F_1$ we have $h_k'/h_k\le p-k$ for real $p\ge k$. If one writes
$p^2-k^2=(p^2-m^2)+(m^2-k^2)$ in the integral equation for $h_k'/h_k$, the successive approximations are polynomials in $m^2-k^2$ with
nonnegative coefficients, and \cite[Lemma~3]{KN} can be applied with $m$ in place of $p$.
\end{remark}
```

**Block 19 — how the paper was produced (AUTHOR: confirm the facts): replace l. 750 (from “The proof was found, written and checked with Claude, an AI …” to “…g as referees, but not yet by a human expert.”).**

```latex
% AUTHOR: keep the second to fourth sentences only if they are accurate.
The proof was found, written and checked with Claude, an AI system by Anthropic, working on material supplied by the author. It was
found on 26 December 2026, when the proofs in items (iii) and (iv) of Section~\ref{sec:history} were already public. We knew and used
\cite{Shmalo} and \cite{Khandhawit}. The proofs in (iii) and (iv) and the papers of Hartman came to our attention only afterwards, in a
search of the literature. The proof has been examined by several independent runs of the system acting as referees, but not yet by a
human expert.
```

**Block 20 — bibliography: replace l. 754–761 (from “\bibitem{AAR} G.~E.~Andrews, R.~Askey and R.~Roy, \emph{Spec…” to “…840 (December 2026). % details to be verified”).**

```latex
\bibitem{AAR} G.~E.~Andrews, R.~Askey and R.~Roy, \emph{Special functions}, Encyclopedia of Mathematics and its Applications 71, Cambridge University Press, 1999.
\bibitem{AFTD} AFTD (Auto-Formalizing Theoretical Domains), Constant sums of powered distances on a circle force regular polygons at every order, research blog, OP-3583, 15 December 2026, \texttt{https://rainwangphy.github.io/aftd-platform/blog/2026-12-15-op-3583-7/}; Lean files \texttt{lean/AFTD/Kb/Tcs/Op3583*.lean} in \texttt{https://github.com/rainwangphy/aftd-platform}, in particular \texttt{Op3583NewtonNonneg}, \texttt{Op3583PlanarComparison} and \texttt{Op3583PlanarLadder}.
\bibitem{AskeyGasper} R.~Askey and G.~Gasper, Positive Jacobi polynomial sums, II, \emph{Amer. J. Math.} \textbf{98} (1976), 709--737.
\bibitem{Bosuwan} N.~Bosuwan, Constant generalized Riesz potential functions and polarization optimality problems, \emph{Thai J. Math.} \textbf{18} (2020), 1841--1855.
\bibitem{BR} N.~Bosuwan and P.~Ruengrot, Constant Riesz potentials on a circle in a plane with an application to polarization optimality problems, \emph{ScienceAsia} \textbf{43} (2017), 267--274.
\bibitem{FieldsWimp} J.~L.~Fields and J.~Wimp, Expansions of hypergeometric functions in hypergeometric functions, \emph{Math. Comp.} \textbf{15} (1961), 390--395.
\bibitem{Gasper} G.~Gasper, Positive sums of the classical orthogonal polynomials, \emph{SIAM J. Math. Anal.} \textbf{8} (1977), 423--447.
\bibitem{Hartman76} P.~Hartman, Completely monotone families of solutions of $n$-th order linear differential equations and infinitely divisible distributions, \emph{Ann. Scuola Norm. Sup. Pisa Cl. Sci. (4)} \textbf{3} (1976), 267--287.
\bibitem{Hartman79} P.~Hartman, Uniqueness of principal values, complete monotonicity of logarithmic derivatives of principal solutions, and oscillation theorems, \emph{Math. Ann.} \textbf{241} (1979), 257--281.
\bibitem{Hornung} V.~Hornung, Regular polygons from constant sums of powers of distances: a proof of the Nikolov--Rafailov conjecture for every number of points, Zenodo, December 2026, doi:10.5281/zenodo.25603672.
\bibitem{Khandhawit} T.~Khandhawit, Constant sums of powered distances on a circle and the Nikolov--Rafailov conjecture, preprint, arXiv:2612.15239 (December 2026).
\bibitem{KN} T.~Khandhawit and N.~Nikolov, Constant sums of powers of distances on a circle, preprint, Zenodo, 17 December 2026, doi:10.5281/zenodo.25335617.
\bibitem{Ledger} A proof of the Nikolov--Rafailov conjecture by triangularly tapered transforms, folder \texttt{conjectures/khandhawit-powered-distance} of the repository \texttt{https://github.com/vinnor/proof-ledger}, 15 December 2026.
\bibitem{NR11} N.~Nikolov and R.~Rafailov, On the sum of powered distances to certain sets of points on the circle, \emph{Pacific J. Math.} \textbf{253} (2011), 157--168.
\bibitem{NR} N.~Nikolov and R.~Rafailov, On extremums of sums of powered distances to a finite set of points, \emph{Geom. Dedicata} \textbf{167} (2013), 69--89.
\bibitem{SSV} R.~L.~Schilling, R.~Song and Z.~Vondra\v{c}ek, \emph{Bernstein functions}, 2nd ed., De Gruyter, Berlin, 2012. % number of the theorem to be checked in the book
\bibitem{Shmalo} Y.~Shmalo, Constant powered-distance sums on a circle: regular polygons with at most eighteen vertices, preprint, Zenodo, 3 December 2026, doi:10.5281/zenodo.24787840.
```

### 5.2 `README.md` and `notes/STATUS.md`

- `README.md`, l. 8, replace "**Status: the conjecture is not proved here.** What the draft proves, for every n" by:
  "**Status (26 December 2026).** The conjecture is proved, for every n and every H ≥ 0; the proofs are recent and not yet peer reviewed. They were made public in December 2026 by V. Hornung, AFTD and the repository vinnor/proof-ledger (H = 0) and by
  T. Khandhawit and N. Nikolov (17 December; all H ≥ 0 and all real exponents). `paper/proof.tex` contains another proof, found on 26 December 2026. What the older draft `paper/main.tex` proves, for every n".
- `README.md`, l. 22, replace the line "Open (the crux): ..." by: "Settled for all n: positivity of the pair kernel (AFTD and proof-ledger, 15 December 2026; Khandhawit–Nikolov, 17 December 2026; `paper/proof.tex`)."
- `notes/STATUS.md`, item 16 (l. 51): "PROVED for all n: AFTD, proof-ledger, Khandhawit–Nikolov; another proof in `paper/proof.tex`." Line 58: replace "The conjecture itself is NOT proved" by the first two sentences above.
- `notes/PROOF-all-n.md` makes no claim about the literature. Add one line at the top: "Not the first proof; see `referee/A7-literature.md`."

### 5.3 The unfinished draft `v2/new.tex`

13 of the 20 blocks apply word for word. The other seven (history, after `thm:main`, before `thm:kernel`, after `thm:fourier`, before `lem:lipschitz`, remark on Weyl functions, bibliography) need the same content at
slightly different places.

---

## 6. Checks run

All in `code/referee/`; each takes less than 8 seconds; all pass. Scripts 1, 2 and 7 contain a negative control that must fail, and does.

| Script | What | Kind | Result |
|---|---|---|---|
| 1 `A7-literature-recheck_ladder.py` | AFTD ladder = `eq:Q`; Newton nodes; `eq:decomp` | EXACT | 33510 + 945 coefficients, 0 failures |
| 2 `A7-literature-recheck_same_squares.py` | AFTD's squares = the paper's squares; `beta_l` and `kappa_l` | symbolic, EXACT | 1248 coefficients, 0 failures |
| 3 `A7-literature-recheck_KN.py` | every step of Khandhawit–Nikolov | symbolic, EXACT, NUMERICAL (30–60 digits) | no deviation; `W_ij` positive at 1500 points |
| 4 `A7-literature-recheck_realp.py` | Section 2.5, real `p` | NUMERICAL (20–120 digits) | 540 Taylor coefficients positive; kernel bound at 3900 points |
| 5 `A7-literature-recheck_hartman.py` | Section 3 | symbolic, NUMERICAL (50–120 digits) | 720 derivatives and 990 differences with the right sign |
| 6 `A7-literature-recheck_repair_text.py` | Section 5.1 on a copy | text check | passes |
| 7 `A7-literature-recheck_system.py` | the Fourier system in Bosuwan–Ruengrot and Bosuwan | EXACT | 2106 cases, 0 failures |

## 7. What I did not verify

- I compiled no Lean project. AFTD, proof-ledger and Hornung were read through the web tool only. My reading of AFTD's definitions is supported by scripts 1 and 2.
- The number "Theorem 6.2" in the book of Schilling, Song and Vondraček is second-hand [2]. The remark does not depend on it.
- Two new web searches on 26 December showed no further proof. They also did not show the Khandhawit–Nikolov preprint, so such searches miss things. MathSciNet and zbMATH were not searched.
- The mathematics of the topology section and of the remaining sections is not part of these three issues and was not re-examined here.
