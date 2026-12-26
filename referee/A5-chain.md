# A5-chain — the complete logical chain: from the pair theorem to the Nikolov–Rafailov conjecture

Read: `notes/PROOF-all-n.md` (73 lines; the inequality of its Theorem is *given* to me), `paper/main.tex` (1137 lines),
Sections 2, 3, 6 (lines 159–325, 451–486) and the introduction (71–157), and `reference/` for the wording of the conjecture.
While I was working a rewritten paper, `paper/proof.tex`, appeared. It was not part of the assignment; what I checked there is in Section 8.

Labels. PROVED: complete written argument below, derived by hand. EXACT: rational, integer or symbolic computation, no rounding.
NUMERICAL: floating point, evidence only.

## 0. Verdict

**The chain is correct; only wording needs small fixes (Section 6). I found no gap.** Given the pair inequality, the following is proved in Section 1:

> **Theorem.** Let n ≥ 2, H ≥ 0, and let x_1,…,x_n ∈ ℂ be not all zero. Then Σ_j (H+|z−x_j|²)^{n−1} is constant on |z| = 1
> **if and only if** x_1,…,x_n are the n vertices of a regular n-gon centred at 0, each vertex occurring exactly once
> (any radius > 0, any rotation, any order).

* It covers everything in the conjecture as recorded in this repository, and more (Section 4). The original source was not opened.
* The paper's route (criterion + transfer) is right, but the last part can be made shorter and stronger: the Lipschitz inequality,
  the quantity D, the inside/outside distinction and the strictness of the pair theorem are not needed (Section 1.4).
* Independent of the given inequality: n = 2 and n = 3 by hand (Section 1.7), 2 ≤ n ≤ 12 by an EXACT certificate (Section 5).
* Beyond the assignment I re-derived the given inequality line by line (Appendix) and found no error in it.
* The issues in Section 6 concern wording only, in the note and in `main.tex`. None of them occurs in `paper/proof.tex`.

## 1. Theorem and proof

### 1.0 Notation
m = n−1 ≥ 1; c_k = 1−k/n, so c_0 = 1 and c_k > 0 for k ≤ m; x_j = r_j e^{iθ_j}, r_j = |x_j| (θ_j is arbitrary if r_j = 0);
S(z) = Σ_j (H+|z−x_j|²)^m; and the Fejér kernel

    F_n(θ) = Σ_{|k|≤m} c_|k| e^{ikθ} = (1/n) |Σ_{a=0}^{m} e^{iaθ}|²      (the difference a−b = k occurs n−|k| times).

So F_n ≥ 0, F_n(0) = n, and F_n(θ) = 0 ⟺ (e^{inθ} = 1 and e^{iθ} ≠ 1).

### 1.1 Fourier form
For r ≥ 0 define f_k(r), 0 ≤ k ≤ m, by

    (H+1+r² + r(w+1/w))^m = Σ_{|k|≤m} f_|k|(r) w^k                                                             (1)

(the left side is invariant under w → 1/w). The multinomial theorem gives

    f_k(r) = Σ_{b≥0, 2b+k≤m} m!/(b!(b+k)!(m−2b−k)!) · r^{2b+k} (H+1+r²)^{m−2b−k}.                              (2)

Consequences, all termwise from (2):
* (F1) f_k(r) > 0 for r > 0 and 0 ≤ k ≤ m. (F2) f_k(0) = 0 for k ≥ 1. (F3) f_m(r) = r^m.
* (F4) f_0 is strictly increasing on [0,∞): no term decreases, and the term b = 0, (H+1+r²)^m, increases strictly.
* (F5) f_0(r)/r^{2m} = Σ_b m!/(b!²(m−2b)!) · r^{−2b} (1+(H+1)/r²)^{m−2b} is strictly decreasing on (0,∞), for the same reason.

For z = e^{iφ} we have H+|z−x_j|² = H+1+r_j²−2r_j cos(φ−θ_j), which is the base in (1) at w = −e^{i(φ−θ_j)}. Hence

    S(e^{iφ}) = Σ_{|k|≤m} (−1)^k e^{ikφ} Σ_j f_|k|(r_j) e^{−ikθ_j}.

For 1 ≤ k ≤ m the coefficient of e^{−ikφ} is (−1)^k E_k with **E_k := Σ_j f_k(r_j) e^{ikθ_j}**, and that of e^{ikφ} is its conjugate.
A trigonometric polynomial is constant iff these coefficients vanish:

    S is constant on |z| = 1  ⟺  E_1 = … = E_m = 0.                                                            (3)

### 1.2 The converse
If x_j = r e^{i(α+2ππ(j)/n)} with r > 0 and π a bijection onto {0,…,n−1}, then E_k = f_k(r) e^{ikα} Σ_{l=0}^{n−1} e^{2πikl/n} = 0 for
1 ≤ k ≤ n−1. So S is constant, for every radius r > 0 (and every real H). ∎

### 1.3 An identity valid for every configuration
Let x ≠ 0, N = {j : r_j > 0}, n' = |N| ≥ 1. For r, s > 0 put

    P(r,s,θ) := r^{2m} + s^{2m} + 2 Σ_{k=1}^m c_k [ r^{2m} f_k(s)/f_k(r) + s^{2m} f_k(r)/f_k(s) ] cos kθ.       (4)

**Lemma 1.** With D_i := Σ_{k=1}^m (2c_k/f_k(r_i)) Re(e^{−ikθ_i} E_k) for i ∈ N, every x ≠ 0 satisfies

    Σ_{i∈N} r_i^{2m} D_i = (n−n') Σ_{i∈N} r_i^{2m} + Σ_{{i,j}⊂N, i≠j} P(r_i, r_j, θ_i−θ_j).                    (5)

*Proof.* By (F2) points at 0 do not contribute to E_k, so D_i = Σ_{j∈N} 2Σ_k c_k (f_k(r_j)/f_k(r_i)) cos k(θ_i−θ_j); the division is
allowed by (F1). The term j = i equals 2Σ_{k=1}^m c_k = F_n(0)−1 = n−1. Multiply by r_i^{2m} and sum over i ∈ N. The diagonal gives
(n−1)Σ r_i^{2m}. The terms (i,j) and (j,i) together give P(r_i,r_j,θ_i−θ_j) − r_i^{2m} − r_j^{2m}, and
Σ_{pairs}(r_i^{2m}+r_j^{2m}) = (n'−1)Σ r_i^{2m}. Finally (n−1)−(n'−1) = n−n'. ∎

(P(r,s,θ) = 2(rs)^m V_H(r,s,θ) in the notation of the paper, and (5) with D_i = 0 is `eq:pairidentity`.)

### 1.4 The kernel bound
For real y define h_k(y) > 0 by (2cosh y + w + 1/w)^m = Σ_{|k|≤m} h_|k|(y) w^k. For r > 0

    (H+1+r²)/(2r) = 1 + (H+(1−r)²)/(2r) ≥ 1,

so there is exactly one Y(r) ≥ 0 with cosh Y(r) = (H+1+r²)/(2r). Dividing (1) by r^m gives

    f_k(r) = r^m h_k(Y(r)),   0 ≤ k ≤ m.                                                                       (6)

**Given (pair theorem).** For y_1 > y_2 ≥ 0, D = y_1−y_2, L_k = log(h_k(y_1)/h_k(y_2)) and all θ:
cosh(mD) + 2Σ_{k=1}^m c_k cosh(L_k) cos kθ ≥ F_n(θ) + cosh(mD) − cosh(L_0).

The term cosh(mD) cancels. What remains is symmetric in (y_1,y_2), and for y_1 = y_2 both sides equal F_n(θ). Hence

    cosh L_0 + 2 Σ_{k=1}^m c_k cosh(L_k) cos kθ ≥ F_n(θ)      for ALL y_1, y_2 ≥ 0 and all θ.                  (7)

This **core inequality** is all that the chain uses.

**Lemma 2.** For H ≥ 0, r, s > 0 and all θ

    P(r,s,θ) ≥ 2(rs)^m F_n(θ) + (f_0(r)−f_0(s)) · ( r^{2m}/f_0(r) − s^{2m}/f_0(s) ).                            (8)

Both summands on the right are ≥ 0, and the second is > 0 if r ≠ s. Consequently P ≥ 0, and P(r,s,θ) = 0 ⟺ (r = s and F_n(θ) = 0).

*Proof.* Take y_1 = Y(r), y_2 = Y(s) in (7). By (6), for 0 ≤ k ≤ m,
r^{2m}f_k(s)/f_k(r) + s^{2m}f_k(r)/f_k(s) = (rs)^m [h_k(y_2)/h_k(y_1) + h_k(y_1)/h_k(y_2)] = 2(rs)^m cosh L_k.
So (7) multiplied by 2(rs)^m reads r^{2m}f_0(s)/f_0(r) + s^{2m}f_0(r)/f_0(s) + (P − r^{2m} − s^{2m}) ≥ 2(rs)^m F_n(θ), that is
P ≥ 2(rs)^m F_n(θ) + r^{2m}(1−f_0(s)/f_0(r)) + s^{2m}(1−f_0(r)/f_0(s)), and the last two terms are the product in (8).
By (F4) and (F5) its two factors have the same strict sign when r ≠ s. If P = 0, then the second summand is 0, so r = s, and
then F_n(θ) = 0. Conversely P(r,r,θ) = 2r^{2m}F_n(θ). ∎

### 1.5 End of the proof
Let x ≠ 0 and S constant on |z| = 1. By (3) all E_k = 0, so all D_i = 0 and (5) reads

    0 = (n−n') Σ_{i∈N} r_i^{2m} + Σ_{{i,j}⊂N} P(r_i, r_j, θ_i−θ_j).

All terms are ≥ 0, so all vanish. Since Σ_N r_i^{2m} > 0, n' = n: no point is 0. For all i ≠ j, P(r_i,r_j,θ_i−θ_j) = 0, so by Lemma 2
r_i = r_j =: r > 0, e^{inθ_i} = e^{inθ_j} and e^{iθ_i} ≠ e^{iθ_j}. Thus x_1,…,x_n are n *different* solutions of X^n = a with one
a = r^n e^{inθ_1} ≠ 0. This equation has exactly n solutions, the vertices of a regular n-gon centred at 0. ∎

### 1.6 Corollary (stability for every n; PROVED given (7))
Let δ = max S − min S on |z| = 1. Then |E_k| ≤ δ/2 (E_k is up to sign a Fourier coefficient of S − (max S+min S)/2). With
B_k = Σ_{i∈N} r_i^{2m}e^{ikθ_i}/f_k(r_i) the left side of (5) is 2Σ_k c_k Re(E_k B̄_k). By (2), f_k(r) ≥ C(m,k) r^k (r²)^{m−k}, so
|B_k| ≤ Σ_N r_i^k/C(m,k). Hence **for every configuration x ≠ 0**

    (n−n')Σ_N r_i^{2m} + Σ_{pairs} { 2(r_i r_j)^m F_n(θ_i−θ_j) + (f_0(r_i)−f_0(r_j))(r_i^{2m}/f_0(r_i) − r_j^{2m}/f_0(r_j)) }
         ≤  2 Σ_k c_k Re(E_k B̄_k)  ≤  δ Σ_{k=1}^m (c_k/C(m,k)) Σ_N r_i^k.                                      (9)

The left side is ≥ 0 and vanishes exactly at the regular n-gons. So 2Σ_k c_k Re(E_k B̄_k), one explicit real combination of the
equations, is nonnegative on all configurations and vanishes only at regular n-gons.

### 1.7 n = 2 and n = 3 without the pair theorem (PROVED)
**n = 2.** S(z) = 2H+2+r_1²+r_2² − 2Re(z̄(x_1+x_2)) is constant iff x_2 = −x_1, and x_1 ≠ 0 because x ≠ 0. (Here P = |x_1+x_2|².)

**n = 3, kernel version.** L_2 = 0, so (7) says (cosh L_0−1) + (4/3)(cosh L_1−1)cos θ ≥ 0. With C_i = cosh y_i, h_0 = 4C²+2, h_1 = 4C:
(cosh L_0−1)/(cosh L_1−1) = 4C_1C_2(C_1+C_2)²/((2C_1²+1)(2C_2²+1)) ≥ 16C_1²C_2²/(9C_1²C_2²) = 16/9 > 4/3, as 2C²+1 ≤ 3C² for C ≥ 1.

**n = 3, independent proof with no kernel at all.** The equations are Σx_j² = 0 and Σx_j w_j = 0 with w_j = H+1+r_j² > 0. Write
x = a+ib with a, b ∈ ℝ³. The first equation says |a| = |b| =: ρ and a ⊥ b, and ρ > 0 as x ≠ 0. The second says that w is orthogonal
to a and b. So a/ρ, b/ρ, w/|w| is an orthonormal basis of ℝ³, hence r_j² = a_j²+b_j² = ρ²(1−w_j²/|w|²), i.e. each w_j is a positive root of
(ρ²/|w|²)X² + X − (H+1+ρ²) = 0. There is exactly one positive root, so w_1 = w_2 = w_3 and r_1 = r_2 = r_3 = r > 0. Then
Σx_j = Σx_j² = 0, so the x_j are the roots of X³ = x_1x_2x_3 ≠ 0. ∎ (Valid for all H > −1.)

## 2. Where such an argument can break: point by point

| point | why it does not break | check |
|---|---|---|
| points at the origin | f_k(0) = 0 for k ≥ 1, so they leave the equations, but they are *counted*: they produce (n−n')Σr_i^{2m} in (5), which must vanish. Without that term, n' < n of the vertices of a regular n-gon together with n−n' zeros would not be excluded. n' = 1 is covered: no pairs, and (5) reads 0 = (n−1)r^{2m} | EXACT: dropping the term is detected in 44/44 cases |
| repeated points | distinctness is never assumed. A repeated nonzero point gives P(r,r,0) = 2n r^{2m} > 0, a contradiction; so distinctness is a *conclusion* | EXACT on 52 configurations with repeated points |
| inside / on / outside, mixed pairs | (8) is uniform in r, s > 0; no case distinction | EXACT, every region, 141 588 evaluations (n ≤ 12 and n = 19, 25, 40) |
| Y(r) = Y(s) with r ≠ s (that is rs = H+1, e.g. s = 1/r for H = 0) | here (7) is only the equality F_n = F_n and may vanish; positivity comes from the second summand of (8) | EXACT, 16 470 evaluations with rs = H+1 (r = s = √(H+1) included) |
| H = 0, r = 1 | cosh Y = 1, Y = 0: Y is defined, but not smooth in r there. (8) uses only the value. **This is the only case that needs the pair theorem at y_2 = 0** (for H > 0, cosh Y ≥ √(H+1) > 1) | EXACT, r = 1 included throughout |
| \|Y(r)−Y(s)\| ≤ \|log(r/s)\| | true (Section 3), but not needed | EXACT identity |
| weight r^{2m}, factor r^m | f_m(r) = r^m, so the k = m term of P is 2(rs)^m·2c_m cos mθ, independent of r/s; the factor r^m in (6) does not depend on k | EXACT |
| zero mode | the weights enter as r^{2m}+s^{2m} = 2(rs)^m cosh(m log(r/s)); it is exactly what is left after the diagonal term is used up, see the count (n−1)−(n'−1) | EXACT; replacing it by 2(rs)^m is rejected in 319/319 cases |
| diagonal value | 2Σ_{k≥1}c_k = n−1, i.e. F_n(0) = n | EXACT; a wrong value is rejected in 420/420 cases |
| equality discussion | uses only: a sum of nonnegative terms is 0, and the equality case of (8). The last step is a count of roots of X^n = a | EXACT: at exact Fejér zeros (n = 2,3,4,6) P = 0 iff r = s |
| division by f_k(r_i) | (F1), for i ∈ N only | by hand |
| n = 2 | m = 1, c_1 = 1/2, L_1 = 0; (7) reduces to cosh L_0 ≥ 1 | by hand, EXACT |
| n = 3 | two independent proofs in Section 1.7 | by hand, EXACT |
| where H ≥ 0 is used | only for H+(1−r)² ≥ 0 (Y real) and H+1 > 0 (F1, F4, F5) | see Section 4 |

## 3. The paper's own route is also correct
I re-derived `lem:fourier`, `eq:hk`, `lem:reduction`, `eq:Vcosh`, `prop:criterion`, `eq:VH`, the paragraph after `def:PC`, `thm:transfer` and
`rem:nonstrict`; all are correct, and `prop:criterion` + `thm:transfer` + the Theorem of the note do give `conj:NR` for all n and all H ≥ 0.
The interface fits: `def:PC` is the case y_1 = log r > y_2 = log s ≥ 0 of the note, with the same c_k, h_k, L_k, D.

**The Lipschitz inequality as an identity (PROVED, EXACT).** For t = log(r/s), Y = Y(r), Y' = Y(s):

    (cosh t − cosh(Y−Y')) · (cosh(Y+Y') − cosh t) = H sinh² t.                                                 (10)

*Proof.* Let A = cosh Y, B = cosh Y'. The left side is sinh²Y sinh²Y' − (AB−cosh t)² = 1 − A² − B² + 2AB cosh t − cosh²t. Put r = √(H+1)e^u,
s = √(H+1)e^v; then A = √(H+1)cosh u, B = √(H+1)cosh v, t = u−v, and cosh²u + cosh²v − 2cosh u cosh v cosh(u−v) = −sinh²(u−v). So the
left side is −sinh²t + (H+1)sinh²t. ∎ As cosh(Y−Y') ≤ cosh(Y+Y'), (10) forces |Y−Y'| ≤ |t| ≤ Y+Y' for H ≥ 0, strictly if H > 0 and r ≠ s.
For H = 0 it says: |t| = |Y−Y'| (same side of the circle) or |t| = Y+Y' (opposite sides). This replaces the differentiation in `lem:reduction`
and the special treatment of u = 0.

**Why (8) is stronger than the transfer theorem.** For −1 < H < 0 identity (10) reverses the Lipschitz inequality, so `thm:transfer` is not
available, but (8) still holds whenever Y(r), Y(s) are real (EXACT: 49 200 cases; the Lipschitz inequality fails for 954 of the tested
combinations (n,H,r,s), that is for 159 different (H,r,s)).

## 4. Comparison with the recorded conjecture
Formulations found: (a) `reference/nr-conjecture/README.md`: "Let n >= 3, m = n-1, and x_1..x_n distinct points of C. Suppose f(z) = sum_j
|z - x_j|^(2m) is constant on the unit circle", conclusion "the vertices of a regular n-gon centred at 0", and the shifted version with H ≥ 0;
(b) `reports/lean.md`: x injective, conclusion: x injective and x_j^n = a for all j with one a ≠ 0; (c) `paper/main.tex` l. 76–87: distinct points, constancy
on *a* circle, "regular n-gon inscribed in a concentric circle"; strong form `conj:NR` with x ≠ 0 and repetitions allowed.

| aspect | covered? |
|---|---|
| distinct points | yes. The theorem assumes only "not all zero", which n ≥ 2 distinct points satisfy. The only other solution is x_1 = … = x_n = 0 |
| arbitrary circle \|z−c\| = R > 0 | yes. Put z = c+Rz', x_j = c+Rx'_j: the sum becomes R^{2m}Σ(H/R²+\|z'−x'_j\|²)^m. The shift becomes H/R² ≥ 0, the excluded case "all x_j = c" |
| centre and radius of the polygon | concentric with the given circle; the radius is not determined by the hypothesis, and every radius > 0 occurs (1.2). It need not be the radius of the given circle, and the conjecture does not claim that |
| range of H | all H ≥ 0, including H = 0 |
| orientation, labelling, rotation | S is symmetric in the x_j, so only the *set* can be determined; any order and any rotation occur. (b) is literally the last step of 1.5 |
| n | all n ≥ 2; the conjecture asks for n ≥ 3 |
| constancy on one circle, one exponent | that is all the theorem assumes |

**Nothing in the recorded wording is left uncovered.** Not claimed, and not part of the conjecture:
* H < 0. For H < −1 and every n ≥ 3 the statement is false (PROVED). On |x|² = −1−H the base is −2Re(z̄x). If n is even, m is odd and any n/2
  antipodal pairs on that circle give S ≡ 0. If n is odd, m is even and one may replace a vertex x_1 of a regular n-gon on that circle by −x_1
  (the odd case is `prop:negative`(i) of `paper/proof.tex`; I had only the even one). For −1 < H < 0 the proof above covers configurations with
  H+(1−r_j)² ≥ 0 for all j, and n = 3 without restriction (1.7); otherwise I claim nothing.
* Exponents other than n−1. For exponent n−2 a regular (n−1)-gon plus the origin is a solution; for exponent n the polygons fail.

## 5. Numerical and exact checks (scripts `code/referee/A5-chain_*.py`)

| script | what | kind | result |
|---|---|---|---|
| `identity.py` | (1)–(3), (5), (6), recurrence, converse; controls | EXACT | 420 configurations, n ≤ 7, all kinds; all wrong variants rejected |
| `symbolic.py` | (10), product in (8), n = 2, n = 3, (F4), (F5) | EXACT | passed |
| `kernel.py small`, `large`, `negH` | (8) in all regimes, equality cases | EXACT | 132 030 + 9 558 + 49 200 evaluations, no violation |
| `certificate.py` | (7) for **all** y_1 > y_2 ≥ 0 and all θ, 2 ≤ n ≤ 12 | EXACT | see below |
| `pairtheorem.py` | the identities of the Appendix | EXACT | m ≤ 8 (A.1), n ≤ 15 (A.3), N ≤ 10 and 8 rational values of λ (A.4) |
| `search.py` | root search, residual against distance | NUMERICAL | see below |
| `large_n.py` | (7) at n = 19 … 2000 incl. y_2 = 0 (80 digits + FFT); (5), (8) at n = 30, 60 (300 digits); converse n ≤ 30 (80 digits) | NUMERICAL | no violation; min over θ of [left−right of (7)]/(cosh L_0−1) ≈ 1/(2n), at y_2 = 0, θ ≈ π |
| `stability.py` | (9) on random configurations, 60 digits, 25 s loop (1 468 in the recorded run) | NUMERICAL | no violation |
| `real_p.py` | (8) for real exponents p ≥ n−1 (Section 8), control p < n−1; counterexamples for H < −1, n = 3 … 9 | NUMERICAL, 40 digits | 1 678 radius pairs, no violation; control fails as it should |

**Certificate.** With cosh y_2 = 1+a, cosh y_1 = 1+a+d every Newton coefficient a_j (Appendix, A.3), multiplied by an explicit positive
denominator, is a polynomial in (a,d); for 2 ≤ n ≤ 12 all its coefficients are positive integers. The trigonometric factors Q_j are ≥ 0 by
exact root counting. So for these n the Theorem of Section 0 holds for all H ≥ 0 without the analytic part of the note.

**Root search.** Levenberg–Marquardt on the scale-free residuals ρ_k = E_k/Σ_j f_k(r_j) with the norm of x prescribed, six families of starts
(log-uniform radii, two shells, clusters, perturbed polygons, (n−1)-gon plus a point, Gaussian), H ∈ {0, 0.2, 3, 50} (n = 3,4,5), {0, 3} (n = 6, 8), {0} (n = 7).

| n | 3 | 4 | 5 | 6 | 7 | 8 | total |
|---|---|---|---|---|---|---|---|
| starts | 32 000 | 32 000 | 24 000 | 12 000 | 5 000 | 10 000 | 115 000 |
| converged (all regular n-gons) | 32 000 | 32 000 | 23 995 | 11 983 | 4 997 | 9 978 | 114 953 |
| not regular | 0 | 0 | 0 | 0 | 0 | 0 | **0** |

The 47 other runs stalled at residual max|ρ_k| ≥ 0.26. All (n−1)! labelled polygons were reached for n ≤ 6.
(9) was also tested along the way on 846 117 iterates with n ≤ 7 (relative tolerance 1e-6): no violation.
Smallest residual over all iterates at normalised distance D, D² = min |x−P|²/|x|² over all labelled regular n-gons P (H = 0):

| D in | [1e-4,1e-3) | [1e-3,1e-2) | [0.01,0.05) | [0.05,0.1) | [0.1,0.2) | [0.2,0.3) | [0.3,0.5) | [0.5,0.7) | [0.7,1] |
|---|---|---|---|---|---|---|---|---|---|
| n = 4 | 1.62e-4 | 1.40e-3 | 0.0134 | 0.0537 | 0.133 | 0.178 | 0.261 | 0.331 | 0.357 |
| n = 6 | 1.73e-4 | 1.88e-3 | 0.0180 | 0.0636 | 0.106 | 0.176 | 0.211 | 0.229 | 0.362 |
| n = 7 | 1.92e-4 | 2.11e-3 | 0.0147 | 0.0629 | 0.0945 | 0.168 | 0.192 | 0.216 | 0.405 |

For n ≤ 7 and D ≥ 0.1 the residual was never below 0.093. With x_1 = x_2 or x_1 = 0 imposed there was no solution (smallest residuals 0.42/0.43,
0.32/0.33, 0.26/0.26 for n = 4, 5, 6). **Controls:** the same code finds non-polygonal solutions where they exist: H = −1.5, n = 4 (288 of 2 678), H = −1.2, n = 5
(199 of 2 280), exponent n−2 (all runs). This is evidence only; the proof is Section 1.

## 6. Issues
None affects a result.

1. **minor** — `notes/PROOF-all-n.md`, line 37: "L_0 < mD because h_0'/h_0 is an average of the numbers 2b-m <= m, not all equal to m. (y_2 = 0
   follows by continuity.)" The Theorem claims a *strict* inequality for y_2 = 0 too, and continuity only gives "≥". Strictness at y_2 = 0 follows
   because the averaging argument also holds on (0, y_1), so L_0 < mD there. This is precisely the case of a point on the unit circle at H = 0.
   *Fix:* "The decomposition extends to y_2 = 0 by continuity, and L_0 < mD holds there by the same averaging argument." With (8) the question disappears.
2. **typo** — `paper/main.tex`, line 164: "nothing depends on it, because all radial functions below vanish at $0$". Not all: f_0(0) = (H+1)^m.
   True reason: f_k(0) = 0 and φ_k(0) = 0 for k ≥ 1, and the mode k = 0 carries no angle. (Also noted in S5, Issue 2; still in the text.)
3. **minor** (consistency, not mathematics) — once the pair theorem is accepted, these statements are out of date: in `paper/main.tex` the abstract
   l. 62–65 ("The conjecture itself remains open"), l. 139–148 ("We do not prove the conjecture"), `cor:606` (conditional, n ≤ 606), `conj:Omega`
   (follows from the pair theorem) and Section 10; in `README.md` l. 8 ("the conjecture is not proved here"); in `notes/STATUS.md` rows 7 and 17.
   *Fix:* `paper/proof.tex` already states the theorem. Mark `main.tex` as superseded and update the other two files, so that the repository does not
   contain two papers that contradict each other.

## 7. Not verified
* The original paper (arXiv:1211.2975) was not opened; Section 4 compares with the wording recorded in this repository, which is second-hand
  (the bibliography of the paper itself marks that entry "to be verified"). Compare with the source before announcing a proof.
* The results of the two 2026 preprints are neither used nor checked.
* The classical formulas quoted in the Appendix (Clausen, Whipple) were not re-proved, only tested exactly in the instances used.
* The root search is sampling, not an enumeration of all solutions.

## 8. Addendum: the rewritten paper `paper/proof.tex`
**The chain there.** I checked by hand its Section 2 (`lem:hk`, `lem:fourier`, `lem:lipschitz`), Section 3 (`prop:criterion`), Section 6 (`lem:ode`,
`prop:monotone`) and Section 7 (`thm:kernel`, `thm:fourier`, `thm:main`), including the new parts: real exponents p ≥ n−1, and no solution for p > n−1.
They are correct. Its Sections 4 and 5 contain the argument of my Appendix. Issues 1 and 2 do not occur: `thm:kernel` treats y_2 = 0 by 0 < b(y;0) < p, and
`lem:fourier` says that a point at 0 contributes a constant. Sections 8 and 9 I only read; the computations I repeated on the way (`lem:nondeg`,
`eq:EPhi`, `prop:square`, `prop:negative`) are right, but this is not a referee report on them.

**A simplification that works there too (PROVED).** Let p ≥ n−1 be real and f_k(r) = r^p h_k(Y(r)). The derivation of (8) from (7) is unchanged and gives,
with P(r,s,θ) = 2(rs)^p V(r,s,θ),

    P(r,s,θ) ≥ 2(rs)^p F_n(θ) + (f_0(r)−f_0(s)) · ( r^{2p}/f_0(r) − s^{2p}/f_0(s) ).

The last product is > 0 for r ≠ s, because f_0 increases strictly and f_0/r^{2p} decreases strictly: for K ≥ 0 the Laplacian of (K+|w|²)^p is
4p(K+|w|²)^{p−2}(K+p|w|²) > 0 for w ≠ 0, so the mean of (K+|z−a|²)^p over |z| = R increases strictly with R. Now f_0(r) is this mean for R = r, a = 1, K = H,
and f_0(r)/r^{2p} is this mean for R = √(H+1)/r, a = 1/√(H+1), K = H/(H+1). ∎ So `lem:lipschitz`, `prop:monotone`(iii) and the separate case
Y(r) = Y(s) in the proof of `thm:fourier` can be dropped.

**Explicit stability.** (9) is an explicit inequality for every n, whereas the constant C_n of `thm:topology`(ii) comes from compactness. But (9) does not
replace that theorem: relative to |x|^{2m} its radial term degenerates when |x|²/(1+H) tends to 0 or ∞, so it is not uniform.

## Appendix. The given inequality, re-derived (outside the assignment)
Statement (7) for y_1 > y_2 > 0; y_2 = 0 follows by continuity, since (7) is not strict. Let ν = κ², κ ≥ 0.

**A.1 ODE.** u(y;κ) := Σ_{b=0}^m α_b e^{(m−κ−2b)y}, α_b = (−m)_b(κ−m)_b/((κ+1)_b b!). For κ = k ∈ {0,…,m}, α_b = C(m,b)C(m,b+k)/C(m,k), so
u(·;k) = h_k/C(m,k). Multiplying u''−2m coth(y)u'+(m²−κ²)u by e^y−e^{−y}, the coefficient of e^{(m−κ−2b+1)y} is
4b(b+κ)α_b − 4(m−b+1)(m−κ−b+1)α_{b−1} = 0, so the ODE holds. Hence ψ := u/sinh^m y satisfies ψ'' = (ν+m(m+1)/sinh²y)ψ and
ψ = 2^m e^{−κy}(1+O(e^{−2y})) at ∞. ψ > 0 on (0,∞): beyond a largest zero ψ would be positive, strictly convex and increasing, hence unbounded.

**A.2 Complete monotonicity.** Let q = −ψ'/ψ, ν > 0. W = ψ∂_νψ'−ψ'∂_νψ satisfies W' = ψ², W(∞) = 0, so
∂_νq(y;ν) = −W/ψ² = ∫_y^∞ (ψ(v)/ψ(y))² dv = ∫_y^∞ e^{g} dv, g = −2∫_y^v q(w;ν)dw. Induction: if (−1)^{i−1}∂_ν^i q ≥ 0 for i ≤ j, then
(−1)^i∂_ν^i g ≥ 0 for 1 ≤ i ≤ j, so (−1)^j∂_ν^j e^g ≥ 0 and (−1)^j∂_ν^{j+1}q ≥ 0 (the integrands are O((1+v)^j e^{−2κv}) locally uniformly in ν > 0).
Now b := ∂_y log u = m coth y − q, and b(y;m²) = 0 because u(·;m) = 1. So (−1)^j∂_ν^j b ≥ 0 for j ≥ 1, and b ≥ 0 for ν ≤ m². Therefore
L(ν) := ∫_{y_2}^{y_1} b dy has L(k²) = L_k and (−1)^jL^{(j)} ≥ 0 on (0,m²] for all j ≥ 0. This property is stable under products and
sums, so φ := cosh L − 1 = Σ_{p≥1} L^{2p}/(2p)! has it too; φ is continuous on [0,m²] and φ(m²) = 0.

**A.3 Newton interpolation** at ν_i = (m−i)², 0 ≤ i ≤ m: φ(k²) = Σ_{j=1}^m a_j Π_{i<j}((m−i)²−k²), a_j = (−1)^jφ[ν_0,…,ν_j] = (−1)^jφ^{(j)}(ξ_j)/j! ≥ 0
(a_0 = φ(m²) = 0). As Π_{i<j}((m−i)²−k²) = j!²C(m−k,j)C(m+k,j),
Σ_{|k|≤m} c_|k|φ(k²)e^{ikθ} = (1/n)Σ_{j=1}^m a_j j!² Q_j(θ), Q_j = Σ_{|k|≤m−j}(n−|k|)C(m−|k|,j)C(m+|k|,j)e^{ikθ}. The left side is the difference
of the two sides of (7). (Equivalently j!²Q_j = n Π_{i<j}((m−i)²+∂_θ²) F_n.) It remains to show Q_j ≥ 0.

**A.4 Q_j ≥ 0.** With λ = j+1 ≥ 2, N = m−j: Q_j = (j+1)T, T = Σ_{|k|≤N} (λ+1)_{N−|k|}(λ)_{N+|k|}/((N−|k|)!(N+|k|)!) e^{ikθ}; T = 1 if N = 0. Let N ≥ 1,
t = sin²(θ/2), g(k) = (λ)_{N−k}(λ)_{N+k}/((N−k)!(N+k)!).
* *Two sums.* λT = (λ+N)G_1 − G_2, G_1 = Σg(k)e^{ikθ}, G_2 = Σ|k|g(k)e^{ikθ}. G_1 = C_{2N}^{(λ)}(cos(θ/2)) = A_1Σ_s (−N)_s(N+λ)_s/((λ+½)_s s!) t^s,
  A_1 = (λ)_N(λ+½)_N/(N!(½)_N). And G_2 = A_2Σ_s (−N)_s(N+λ)_s/((½)_s(λ+1)_s) t^s, A_2 = (λ)_N(λ)_{N+1}/(λN!(N−1)!). *Proof of the latter:*
  cos kθ = Σ_s(−1)^s k p_s(k) t^s/((½)_s s!), p_s(k) = (k+s−1)!/(k−s)!, so G_2 = 2Σ_s(−1)^sA_s t^s/((½)_s s!) with A_s = Σ_k k²g p_s. Put
  τ(k) = (N+k)(N−k+λ)g(k); then τ(k+1) = (N−k)(N+k+λ)g(k) and
  τ(k)(k−s)p_s(k) − τ(k+1)(k+1−s)p_s(k+1) = g(k)p_s(k)[2(λ+s)k² − 2sN(N+λ)]. Summing over k and using p_{s+1} = (k²−s²)p_s:
  A_0 = τ(1)/(2λ), A_{s+1} = (s+1)(N−s)(N+λ+s)/(λ+s+1)·A_s. This is the claim.
* *Squares.* μ = (λ+1)/2, f_i(t) := [C_i^{(μ)}(cos(θ/2))/C_i^{(μ)}(1)]² = Σ_s (−i)_s(i+λ+1)_s/s!·a'_s t^s, a'_s = (μ)_s/((λ+1)_s(μ+½)_s) (Clausen). Inversion:
  a'_s t^s = Σ_{i≤s} (−1)^iC(s,i)/((λ+1+i)_i(λ+2i+2)_{s−i}) f_i(t). (It reduces to Σ_l(−1)^lC(p,l)(G+2l)/(G+l)_{p+1} = 0 for p ≥ 1, which telescopes:
  the l-th term is (−1)^l(U_l+U_{l−1}) with U_l = C(p−1,l)/(G+l+1)_p.)
* *Coefficients.* T = Σ_{i=0}^N κ_i f_i. With M = N−i, X_i = (−1)^i(−N)_i(N+λ)_i(λ/2+1)_i/(i!(λ+1+i)_i((λ+1)/2)_i) > 0, q_i = (λ+1)_i/i!, substitution gives
  λκ_i = X_i[(λ+N)A_1 (λ+1)_i/(λ+½)_i Φ_1 − A_2 i!/(½)_i Φ_2], where
  Φ_1 = ₄F₃(−M, N+λ+i, λ+1+i, λ/2+1+i; λ+½+i, (λ+1)/2+i, λ+2i+2; 1), Φ_2 = the same with λ+1+i, λ+½+i replaced by 1+i, ½+i. Both are balanced, and
  Whipple's transformation gives Φ_1 = (½+i)_M/(λ+½+i)_M·Φ_2. Hence
  λκ_i = X_i (λ+N)(λ)_N(λ+½+i)_M/(N!(½)_N) · i!(q_i−q_{N−1}) Φ_1.
* *Signs.* q_i is strictly increasing. i = N: Φ_1 = 1, κ_N > 0. i = N−1: κ_{N−1} = 0. i ≤ N−2 (M ≥ 2): Whipple's transformation with λ/2+1+i as the retained
  numerator parameter gives Φ_1 = ((λ−1)/2)_M(−½)_M/((λ+½+i)_M((λ+1)/2+i)_M)·Ψ with
  Ψ = Σ_{s=0}^{M−2} (−M)_s(2−M)_s(i+1)_s(λ/2+1+i)_s/((λ+2i+2)_s(3/2−M)_s((3−λ)/2−M)_s s!). For s ≤ M−2 and λ ≥ 2 each of (−M)_s, (2−M)_s, (3/2−M)_s,
  ((3−λ)/2−M)_s has sign (−1)^s, so Ψ > 0; (−½)_M < 0 < ((λ−1)/2)_M, so Φ_1 < 0; and q_i < q_{N−1}. So κ_i > 0. ∎

This agrees with Steps 1–3 of `notes/PROOF-all-n.md`. The identities of A.1, A.3 and A.4 were also tested in exact arithmetic (`pairtheorem.py`); the
analytic arguments of A.2 are by hand only.
