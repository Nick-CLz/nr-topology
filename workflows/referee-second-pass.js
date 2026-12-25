export const meta = {
  name: 'nr-referee-second-pass',
  description: 'Second adversarial referee pass on the parts of paper/main.tex rewritten after the first pass, plus a counterexample hunter, a consistency reader and a LaTeX checker; serious findings are re-checked by a verifier',
  phases: [
    { title: 'Referee', detail: 'eight referees: one per rewritten part or cross-cutting concern' },
    { title: 'Verify', detail: 'one adversarial verifier for each referee that reported a fatal error or a gap' },
  ],
}

const ROOT = (typeof args === 'object' && args && args.root) || '.'   // pass {root: '<absolute path of the clone>'} as args

const SCHEMA = {
  type: 'object',
  properties: {
    id: { type: 'string' },
    verdict: { type: 'string', enum: ['correct', 'correct_with_minor_fixes', 'gap', 'error'] },
    summary: { type: 'string', description: 'at most 120 words: what is established, what is not' },
    issues: {
      type: 'array',
      items: {
        type: 'object',
        properties: {
          location: { type: 'string', description: 'LaTeX label or line number in paper/main.tex' },
          severity: { type: 'string', enum: ['fatal', 'gap', 'minor', 'typo'] },
          description: { type: 'string' },
          suggested_fix: { type: 'string' },
        },
        required: ['location', 'severity', 'description', 'suggested_fix'],
      },
    },
    checks_run: { type: 'array', items: { type: 'string' } },
    not_verified: { type: 'array', items: { type: 'string' } },
  },
  required: ['id', 'verdict', 'summary', 'issues', 'checks_run', 'not_verified'],
}

const VERIFY_SCHEMA = {
  type: 'object',
  properties: {
    id: { type: 'string' },
    verdicts: {
      type: 'array',
      items: {
        type: 'object',
        properties: {
          location: { type: 'string' },
          status: { type: 'string', enum: ['confirmed', 'refuted', 'unclear'] },
          argument: { type: 'string', description: 'the decisive derivation or computation' },
          statement_false_or_proof_incomplete: { type: 'string', enum: ['statement_false', 'proof_incomplete', 'neither'] },
          repair: { type: 'string', description: 'a concrete corrected statement or proof step, or empty' },
        },
        required: ['location', 'status', 'argument', 'statement_false_or_proof_incomplete', 'repair'],
      },
    },
  },
  required: ['id', 'verdicts'],
}

const RULES = (id) => `Repository root: ${ROOT}  (all paths below are relative to it; use absolute paths in your tool calls).
The paper is paper/main.tex (LaTeX source, about 1140 lines). Unless a TeX engine is already installed, read the source.
First read notes/BRIEF.md sections 0, 1 and 2 and the two "Corrections"/"Changes" blocks at its end: section 0 contains binding rules (honesty labels PROVED / MACHINE-CHECKED / NUMERICAL EVIDENCE / CONJECTURED / FAILED, where you may write, compute limits, no installs, no downloads, no web, privacy, no git). Then read the whole of paper/main.tex once.
Tools: python3 with numpy, scipy, sympy, mpmath (if one of them is missing, say so in your report and work without it; do NOT install anything). Use mpmath with high precision, interval arithmetic or exact rationals when precision matters, and say when a check is float-only. Put scripts in code/referee/ with the filename prefix ${id}_ ; each run at most about 3 minutes and 1 GB. In scripts NEVER hard-code an absolute path or a user name: compute paths from __file__ (the trusted helper module is code/nrcore.py, one directory up from code/referee/).
Do not edit paper/main.tex or any existing file. Write only your report and your scripts.`

const COMMON = (id) => `You are an adversarial referee (ID ${id}) for a mathematics paper draft about the Nikolov-Rafailov conjecture.

${RULES(id)}

History you need: the draft was refereed once (reports referee/R*.md). After that round the author REWROTE several parts; those parts have not been read by anyone independent in their written form. Do NOT read referee/R*.md before you have formed your own view of your part; afterwards you may consult them only to avoid re-reporting a point that is visibly settled in the current text.

Your job is to FIND ERRORS. Assume the author made mistakes. For every statement in your assigned part:
- check every step of the proof, every inequality and identity, and the hypotheses of every quoted result;
- check the edge cases: n = 3 and n = 4, k = m, j = 1 and j = m - 1, equal radii, points at the origin, repeated points, r = 1, y_2 = 0, H = 0, the boundary of every stated range, strict versus non-strict inequalities;
- test numerically or symbolically.

Write your report to referee/${id}.md with the sections: Verdict / Issues (numbered; for each: location by LaTeX label or line number, severity fatal|gap|minor|typo, the offending formula quoted, why it is wrong, and a concrete corrected statement or proof step) / Checks run (script, what it tested, result, float or exact) / What I could not verify.
Rules of judgement: "fatal" = the statement is false or the proof cannot be repaired as written; "gap" = a step is missing or unjustified but the statement is probably true; "minor" = imprecision that a reader could repair; "typo". "I found no error after checking X, Y, Z" is a valid and valued outcome: do not invent problems, do not round a doubt up to an error or down to nothing. If you are unsure whether something is an error, say exactly what you would need to see.
Finally return the structured summary (id = "${id}").

YOUR ASSIGNED PART:
`

const TASKS = [
  { id: 'S1-convex-proof', part: `Section 8 (label sec:explicit) from Lemma lem:zeros through Corollary cor:annulus. The proof of Theorem thm:convex was REPLACED after the first referee pass (new threshold X_n of eq:Xn; comparison with the sequence d_k^0 = c_k cosh((m-k)D) of the limit at infinity). Check EVERY line: eq:deltabounds (integration of the upper bound in eq:beta; why L_k >= 0 — is h_k' >= 0 on [0,infinity) enough when y_2 = 0?), eq:defect (the integral formula and both inequalities; e_0 = e_m = e_n = 0), Step 1 (the three formulas for n d^0 with q = n - j and the identity eq:ideal — verify symbolically), Step 2 (each of the three hyperbolic identities and the final comparison, which needs q >= 2), Step 3 (the index bookkeeping c_{j-1}, s_1(j-1) = m q/j, c_{j+1}, s_1(j+1) = m(q-2)/(j+2); the case j = 1 where e_0 = 0 and the case j = m-1 where e_m = 0; the bound eq:Rj; monotonicity of R_j on 2 <= j <= m-1; R_1 < R_2; R_2 = (3n^2-13n+16)/4; X_n = m R_2 < 3n^3/4; the case n = 3 where the only index is j = 1; the case n = 4; Delta_m, Delta_n) and the final appeal to lem:convex and eq:VH. Then cor:pairsfar (including n = 3, where the hypothesis is void: is V_0(r,s,theta) > 0 really true for ALL r != s when n = 3?), thm:explicitH (the hypothesis (sqrt(H+1)+sqrt(H))^2 >= X_n, the sufficient conditions H >= X_n/4 and H >= 3n^3/16, the bound e^{Y_H(r)} >= sqrt(H+1)+sqrt(H), both cases of the proof, the use of eq:transfer and of prop:criterion) and cor:annulus. Tests: exact rational arithmetic at X = X_n exactly and slightly above, for n = 3..40 and many rational w = e^D from 1 + 1e-9 to 1e12: all Delta_j >= 0 and Delta_1 > 0; each displayed inequality of the proof separately with mpmath (50+ digits). For each n <= 30 find (numerically) the smallest X at which the CONCLUSION fails and report how far below X_n it is. Read code/check_convex.py critically: does it test what Section 10 of the paper says it tests?` },
  { id: 'S2-small-n', part: `Proposition prop:small, Remark rem:small and Remark rem:sharpconvex (end of Section 8). (a) prop:small is computer-assisted: the paper says that every coefficient of N_j(X_0 + a, 1 + b) is nonnegative. Do NOT trust code/certify_convexity.py: first write your OWN independent implementation (a different construction of the numerators, for example exact rational functions in sympy, or your own integer-polynomial arithmetic), reproduce the claim for n = 3..7 with X_0 = 1 and for as many of n = 8..20 with X_0 = ceil(n^3/16) as fit in the compute limits, and only then compare with code/certify_convexity.py and logs/certify_convexity_*.log. Check the LOGIC of the certificate: is Delta_j really N_j/M_j with M_j > 0; does nonnegativity of the coefficients in (a,b) give Delta_j >= 0 for all X >= X_0 and w >= 1; is Delta_1 > 0 strictly for w > 1; are Delta_m, Delta_n and Delta_j for j > n covered; is y_2 = 0 (X = 1) covered in case (a). Does the conclusion really give PC(n) exactly as defined in def:PC and, through thm:transfer, the statement "for every H >= 0 every solution x != 0 is a regular n-gon" (including solutions with points at the origin or repeated points)? (b) rem:small: verify every formula for n = 3 and n = 4 symbolically (h_1, h_2, h_3; the bound e^{L_1} >= E and its monotonicity argument; both factorisations; the sign of each factor) and the claim Delta_2 < 0 for n = 8 at e^{2 y_2} = 1, e^D = 1001/1000 in exact arithmetic. (c) rem:sharpconvex: check the asymptotic argument term by term (L_k = b_k D + O(D^2); Delta_2 = (D^2/2) I_2 + O(D^3) — is the statement as worded justified for fixed n and D -> 0?; the expansion of c_k b_k^2 from eq:beta with X = C n^3; both second differences; the limit 6 - 1/(3C); the sentence about the best constant lying between 1/18 and 3/4). Compute I_2 with mpmath for n = 50, 100, 300, 1000 and C in {0.03, 0.05, 1/18, 0.06, 0.1}; recompute the thresholds C_n^* quoted in the remark and in Sections 1 and 10 for n = 8, 19, 100, 1200.` },
  { id: 'S3-compact-chart', part: `Section 7 (label sec:compact), largely REWRITTEN after the first pass: Lemma lem:nondeg, Lemma lem:local (new notation: parameter set M, transversal variable t, map Psi, neighbourhood W), and the whole of Section 7.2: the polynomial family eq:Ffamily, the identity eq:Epoly E_k(x;H) = F_k(x;1,H+1), the normalisation eq:normalise, the family Phi_k(a;eps,s) of eq:Phifamily on the closed square Q = [0,1]^2, the identity eq:PhiF, the equivalence eq:normalise2 (x solves the system iff Phi(a;eps,s) = 0 with a = x/||x||, eps = 1/(1+H), s = (1+H)/(1+H+||x||^2)), the identification of the three sides s = 0 (S_infinity), eps = 0 (S_alpha with alpha = s/(1-s)) and s = 1 (power sums), including the four corners, and Theorem thm:compact with its proof: Z closed; the set of polygon zeros open in Z by lem:local at EVERY point of the closed square including sides and corners — are the hypotheses of lem:nondeg on the radial profiles really satisfied by Phi for every (eps,s) in Q, also where a profile degenerates?; the non-polygon part of Z compact and disjoint from the three sides by thm:A, thm:B and the power-sum fact; the passage from "bounded away from the sides" to the constants H_n, c_n, C_n — check the direction of every inequality and the formulae c_n = ((1-s'')/s'')^{1/2}, C_n = ((1-s')/s')^{1/2}. Check that the side eps = 1 (that is H = 0) is NOT claimed to be free of non-polygon zeros, and that the theorem's statement matches what the proof gives. Verify eq:Epoly, eq:PhiF and eq:normalise2 numerically AND symbolically (sympy, n = 3..7), using code/nrcore.py for E_k.` },
  { id: 'S4-index-structure', part: `Section 9 (label sec:degree), REWRITTEN after the first pass. Read it as a differential topologist. (1) The bundles O(k) = (S x C)/((a,v) ~ (lambda a, lambda^k v)) over CP^{n-1} and their sum: is the section sigma_mu induced by Phi(.;eps,s) well defined (equivariance Phi_k(lambda a) = lambda^k Phi_k(a) for |lambda| = 1), continuous in mu on the closed square and smooth in a? (2) The definition of the index of a compact open subset of the zero set through a transverse perturbation: independence of choices, additivity, homotopy invariance for a compact open subset of the total zero set over the parameter square, Poincare-Hopf; are these exactly the standard statements, is orientation handled? (3) Theorem thm:index: (i) Euler number (n-1)! (check c_m of the sum of O(1),...,O(m) and the sign convention); (ii) polygon classes are nondegenerate zeros of index +1 for every mu in Q (identification of the intrinsic derivative with the restriction of the differential to the complex orthogonal complement of a; continuity and non-vanishing of the determinant over the connected square; the holomorphic corner); (iii) ind(sigma_mu, N_mu) = 0; (iv) NEW: ind(sigma_mu, C_mu) = 0 for every open-and-closed subset C of N and every mu — check the proof: compactness of C, the homotopy argument, the use of the sides where N is empty; is "open and closed in N" enough? (4) Lemma lem:rank NEW: ix in ker d_xE and rank_R d(E,||.||^2)(x) = 2n - 1 - dim ker D sigma_mu([a]): re-derive it completely (the radial direction, the circle direction ix, and the fact that the parameter s varies with ||x||). (5) The definition of "critical" (rank_R d_xE < 2n-2) and Theorem thm:structure (i)-(iv) with proofs; in particular the component-wise statement (iii) (at a point of a connected component of the non-polygon set where H is maximal — or minimal and positive — the solution is critical: check the implicit-function argument, why nearby solutions stay in the same component, why H = 0 must be excluded at the minimum) and the final equivalence "NR for all H in the strong form iff there is no critical non-polygonal solution" (BOTH directions, and the exact meaning of "strong form"). (6) Remark rem:collisions NEW: every solution with a repeated point is critical — check the proof and test it numerically. (7) The closing paragraph: NR(3,H) for all H from thm:B alone. Numerical tests with code/nrcore.py: real Jacobian ranks at polygons (n = 3..7, several H) and at configurations with a repeated point.` },
  { id: 'S5-limits-changed', part: `Sections 2-6 (labels sec:prelim, sec:pair, sec:convex, sec:limits, sec:transfer) as REVISED after the first pass. Re-derive every statement, with special attention to what changed: Lemma lem:fourier and Lemma lem:reduction (eq:Ylip and its strictness), Definition def:system (theta_j arbitrary when r_j = 0), Proposition prop:criterion with the stated symmetry of V_phi in (r,s) and evenness in theta, eq:pairidentity, Definition def:PC and the paragraph after it (the case s = 1/r), Lemma lem:convex in the Delta_j notation (identity eq:abel with summation index l; the reading at theta in 2 pi Z), the NEW Lemma lem:Vinf (V_infinity(tau,theta) >= Delta_1(tau) > 0 for tau != 0 and V_infinity(0,.) = F_n: convexity of g(t) = (1-t/n) cosh((m-t) tau) on [0,m], the boundary second differences, n = 2 and n = 3), Theorem thm:A (now a short proof from lem:Vinf and prop:criterion — is anything lost? the orthogonal-polynomial reformulation and the measure mu_a), Remark rem:poisson (formula eq:Vinfpoisson; the NEW proofs that consecutive translates of F_n by pi/m have no common zero and that the Toeplitz matrix is positive definite via the circulant (sinh(m tau) A_{i-j}) on Z/2m — check both line by line and numerically), Theorem thm:B, Theorem thm:transfer (identity eq:transfer, sign of the bracket, the case Y_H(r) = Y_H(s) with r != s), the NEW Remark rem:nonstrict (for H > 0 the non-strict inequality V_0 >= 0 on R, S >= sqrt(H+1)+sqrt(H) suffices: check the claim and its proof, including where strictness then comes from and whether equal mapped radii are handled), Corollary cor:606 (what exactly is assumed from the preprint). Numerics with mpmath for n in {2,3,4,7,19,100}.` },
  { id: 'S6-consistency', part: `You are the consistency reader. Do not re-prove theorems. Compare EVERY claim in the abstract, in Section 1 (sec:intro: the list of results (1)-(7), "What is not proved", "Organisation") and in Section 10 (sec:open: "At infinity this is a theorem", the experiments paragraph, the mechanisms (a)-(c), the open problems) with the statements actually proved in Sections 2-9 as they stand NOW. The explicit theorem changed after the first referee pass (threshold X_n = (n-1)(3n^2-13n+16)/4 < 3n^3/4; H >= 3n^3/16; new Proposition prop:small for n <= 7 and n <= 20): hunt for every leftover of the old numbers (2n^3, n^3/2), every sentence that now over- or under-claims, any place where prop:small (computer-assisted) is presented as a hand proof or where the cases n <= 7 are presented as new although they are covered by the cited preprints, and any inconsistency with "n <= 606 is conditional on a preprint that was not verified". Check every cross-reference: does the cited label state what the citing sentence says? List notation clashes across sections with both locations (candidates: e_k, delta_k, eps, s, D, Delta_j, X, U, q, R_j, N_j, M_j, C, c_n, C_n, C_n^*, E, the letters of the exceptional sets). Re-run the scripts Section 10 relies on and compare with the text and with logs/: python3 code/check_convex.py ; python3 code/certify_convexity.py (default run) ; python3 code/scout_regimes.py ; python3 code/scout_global.py 19 100. Recompute T_n/(n-1)^2 for n = 4, 19, 100, 607 exactly. Compare README.md, notes/STATUS.md (sections 3-5) and notes/BRIEF.md (section 2 and the blocks at its end) with the paper and list every disagreement. Bibliography: every \\cite has a \\bibitem and vice versa; list the entries marked "to be verified" (no web access: do not try to verify them).` },
  { id: 'S7-falsify', part: `You are the counterexample hunter. Do not referee the prose; attack the STATEMENTS numerically with independent code (you may import code/nrcore.py for f_k and h_k, but write your own solvers; you may read but must not trust code/referee/R7-*.py, the scripts of an earlier hunter who was interrupted before reporting — its raw logs are in logs/referee-R7/). Targets, in order of priority. (a) Theorem thm:convex at its NEW threshold: exact rational arithmetic at X = e^{2 y_2} in {X_n, X_n + 1/1000} for n = 3..60 and a wide range of rational w = e^D, looking for any Delta_j < 0 or Delta_1 <= 0; then V_0(e^{y_1}, e^{y_2}, theta) >= Delta_1 on a theta grid (mpmath). (b) Theorem thm:explicitH at the boundary of its hypothesis: for n = 3, 4, 5, 6 and H with (sqrt(H+1)+sqrt(H))^2 = X_n (and 10 per cent above), search for solutions of the shifted system eq:Ek that are not regular n-gons, from thousands of random starts including repeated points, points at 0, clusters, very unequal moduli; polish to residual 1e-12 and confirm anything suspicious with mpmath. (c) Proposition prop:small (a): for n = 5, 6, 7 search for non-polygonal solutions at H in {0, 0.01, 0.3, 1, 3}; a hit would contradict the proposition AND the literature, so treat a hit as a probable bug and investigate before reporting. (d) Corollary cor:annulus: for n = 4, 5 look for near-solutions (small residual, not polygons) and record where their points lie. (e) Theorem thm:index and Lemma lem:rank: the real Jacobian of the system at polygons has rank 2n-2 for every H (n = 3..8, H in {0, 0.5, 5, 500}); test the algebraic claim behind Remark rem:collisions at configurations with x_1 = x_2 exactly as its proof states it. (f) Theorems thm:A and thm:B for n = 3..6: a confirmation run with your own code (the earlier hunter's logs report no non-polygonal solution in 137,500 and 86,250 starts). Report for each target: number of starts, converged, polygons, others, smallest residual among non-polygons; label everything NUMERICAL EVIDENCE (float) or MACHINE-CHECKED (exact).` },
  { id: 'S8-latex', part: `You are the LaTeX checker. The paper has NEVER been compiled. First run: which pdflatex xelatex lualatex latexmk tectonic. If a TeX engine exists, copy paper/main.tex to a temporary directory OUTSIDE the repository, compile it there (two passes) and report every error and warning with line numbers. Do NOT install or download anything. If no engine exists, do a rigorous static check with a script you write plus a complete careful reading of the source: (1) every \\begin has its \\end; math delimiters and display environments balanced and not illegally nested; no blank line inside display math; (2) \\left/\\right and \\bigl/\\bigr style pairs; (3) every control sequence is defined by amsart, amsmath, amssymb, amsthm, mathtools, enumitem, booktabs, hyperref, geometry, fontenc (T1) or the preamble — list any that is not, and any preamble definition that clashes with a package; (4) & and \\\\ only inside alignment environments; (5) labels unique, every \\ref and \\eqref resolves, \\eqref only to numbered equations, no label in an unnumbered display; (6) every \\cite has a \\bibitem; (7) text-mode problems: unescaped _, ^, %, &, #; \\texttt with underscores; non-ASCII characters (list each with its line number; there is no inputenc line — say whether that matters for a current LaTeX kernel); (8) enumerate optional arguments use enumitem syntax; (9) theorem environments used but not declared; (10) over-long displayed formulas that will overflow the text width of amsart with 1.15in margins — flag them and suggest line breaks; (11) the empty \\author{} (intentional): what does amsart do with it, does \\maketitle still work? For each finding give the line number, the offending source and a corrected source line. You may NOT edit paper/main.tex: put corrected lines in your report. Severity scale for you: "fatal" = will stop compilation; "gap" = compiles but the output is wrong or unreadable; "minor" = cosmetic; "typo".` },
]

const verifyPrompt = (t, r) => `You are an adversarial VERIFIER (ID ${t.id}-verify) for a referee report on a mathematics paper draft about the Nikolov-Rafailov conjecture.

${RULES(t.id + '-verify')}

A referee (ID ${t.id}) examined this part of the paper:
${t.part}

and reported the following SERIOUS issues (severity fatal or gap). The referee's full report is referee/${t.id}.md and its scripts are code/referee/${t.id}_*.py.

${JSON.stringify(r.issues.filter(i => i.severity === 'fatal' || i.severity === 'gap'), null, 1)}

For EACH issue decide independently whether the referee is right: re-derive the step yourself and test it numerically or symbolically with your own code. Referees also make mistakes: a wrong "error" entering the paper as a "correction" is as harmful as a missed error. Status "confirmed" only if you can reproduce the problem from the paper's text alone; "refuted" only if you can show that the paper's step is correct as written (give the derivation); otherwise "unclear" and say what is missing. If confirmed, say whether the STATEMENT is false or only the PROOF is incomplete, and give a concrete repair (a corrected statement, or the missing proof step written out).
Write your findings to referee/${t.id}-verify.md and return the structured result (id = "${t.id}-verify").`

phase('Referee')
const results = await pipeline(
  TASKS,
  t => agent(COMMON(t.id) + t.part, { label: `ref:${t.id}`, phase: 'Referee', schema: SCHEMA })
    .then(r => r || { id: t.id, verdict: 'gap', summary: 'REFEREE DID NOT RETURN (agent failed or was skipped)', issues: [], checks_run: [], not_verified: ['everything'] }),
  (r, t) => {
    const serious = (r.issues || []).filter(i => i.severity === 'fatal' || i.severity === 'gap')
    if (!serious.length) return { referee: r, verification: null }
    return agent(verifyPrompt(t, r), { label: `verify:${t.id}`, phase: 'Verify', schema: VERIFY_SCHEMA })
      .then(v => ({ referee: r, verification: v || { id: t.id + '-verify', verdicts: [] } }),
            e => ({ referee: r, verification: { id: t.id + '-verify', verdicts: [], error: String(e && e.message || e) } }))
  }
)
const done = results.filter(Boolean)
log(`${done.length}/${TASKS.length} referees returned; verdicts: ${done.map(x => x.referee.id + '=' + x.referee.verdict).join(', ')}`)
const seriousCount = done.reduce((s, x) => s + (x.referee.issues || []).filter(i => i.severity === 'fatal' || i.severity === 'gap').length, 0)
log(`serious issues reported: ${seriousCount}; verified by a second agent: ${done.filter(x => x.verification).length} referee(s)`)
return done
