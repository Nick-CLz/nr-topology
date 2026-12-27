#!/usr/bin/env python3
"""P4-notes: the replacement texts of the report referee/P4-notes.md as exact (issue, file, old, new) pairs, and two tests.

    python3 P4-notes_1_fixes.py README.md STATUS.md                 every old text occurs exactly once; all pairs can be applied together
    python3 P4-notes_1_fixes.py README.md STATUS.md paper.txt       in addition: every number of a theorem, lemma, ... and section in the notes
                                                                    exists in the plain text of the typeset paper
    python3 P4-notes_1_fixes.py --show [issue ...]                  print the pairs

Nothing is written.  Texts are compared after joining the lines (a quotation mark ">" at the start of a line is dropped)."""
import re, sys

R, S = 'README', 'STATUS'
FIX = [
# ---- issue 1: credit for the main theorem
('1a', R, "by V. Hornung (public since 9 December, with a Lean development), in notes in the repository `FlareZ123/sniper` (12 December, distinct points, all shifts H ≥ 0), by the AFTD project (15 December, Lean), in an unsigned text in the repository `vinnor/proof-ledger` (15 December), and, in the most general form (all shifts H ≥ 0, all real exponents), by T. Khandhawit and N. Nikolov (Zenodo, 17 December).",
 "by V. Hornung (public since 9 December, H = 0, with a Lean development), in notes in the repository `FlareZ123/sniper` (dated 12 December, all shifts H ≥ 0; one of the notes allows repeated points, another one shows that nonintegral exponents cannot occur; by their own account these two have not been reviewed independently), by the AFTD project (15 December, H = 0, Lean), in an unsigned text in the repository `vinnor/proof-ledger` (15 December, H = 0, distinct points), and, for all shifts H ≥ 0 and all real exponents, by T. Khandhawit and N. Nikolov (Zenodo, 17 December)."),
('1b', R, "(Khandhawit and Nikolov; for distinct points also sniper; for H = 0 also Hornung, AFTD, proof-ledger)",
 "(Khandhawit and Nikolov; see also the sniper notes; the first statement for H = 0 also Hornung and AFTD, for distinct points proof-ledger)"),
('1c', S, "**Yes**: Khandhawit–Nikolov (17 Dec 2026); n ≥ 3 distinct points, H ≥ 0: FlareZ123/sniper (12 Dec); H = 0: Hornung (9 Dec), AFTD, proof-ledger",
 "**Yes**: Khandhawit–Nikolov (17 Dec 2026); also the notes FlareZ123/sniper (dated 12 Dec: all H ≥ 0, repeated points allowed; another of these notes shows that nonintegral exponents cannot occur; both not reviewed independently, by their own account). First statement for H = 0: Hornung (9 Dec), AFTD (15 Dec); for distinct points proof-ledger (15 Dec)"),
('1d', S, "n ≥ 3 distinct points, all H ≥ 0, integer exponents; no zero with exactly two moduli for general increasing functions; square-root stability in an annulus | read by R13 and by a web reader",
 "all H ≥ 0, integer exponents, n ≥ 3 distinct points; another note allows repeated points, and also weights and different shifts under a condition on pairs of points (its hypotheses admit every common shift H ≥ −1 with nonnegative summands); a third note shows that nonintegral exponents cannot occur (the last two not reviewed independently, by their own account); the cosine sums of the powers ((n−1)²−ν)^i, i ≥ 2; no zero with exactly two moduli for general increasing functions; square-root stability in an annulus; for n = 3 irregular solutions with unequal weights or unequal shifts | read by R13, by M3 and by a web reader"),
('1e', S, "all n ≥ 3, H = 0; written proof with exact finite checks; no author named",
 "all n ≥ 3, H = 0, distinct points; written proof with exact finite checks; the cosine sums of the powers ((n−1)²−ν)^i, i ≥ 2; no author named"),
('1f', S, "For φ = ((n−1)²−ν)^i: Lemma 3 of Khandhawit–Nikolov; by Bernstein's theorem",
 "For φ = ((n−1)²−ν)^i: Lemma 3 of Khandhawit–Nikolov, for i ≥ 2 also in FlareZ123/sniper and in proof-ledger; by Bernstein's theorem"),
('1g', R, "For the powers φ(ν) = ((n−1)² − ν)^i this is a lemma of Khandhawit and Nikolov, and a discrete form",
 "For the powers φ(ν) = ((n−1)² − ν)^i this is a lemma of Khandhawit and Nikolov (for i ≥ 2 also in the sniper notes and in proof-ledger), and a discrete form"),
# ---- issue 2: the list of additions is longer than in the paper
('2a', R, "negative shifts H > −1 as long as all summands stay nonnegative on the circle.",
 "negative shifts H > −1 as long as all summands stay nonnegative on the circle. (For integer exponents the argument of the sniper notes also uses only these coefficients, and the hypotheses of one of these notes admit such shifts, although negative shifts are not mentioned there. Only the case of real exponents was not found.)"),
('2b', S, "For integer exponents and H ≥ 0 the argument of FlareZ123/sniper also uses only these coefficients; real exponents and negative H: not found",
 "For integer exponents the argument of FlareZ123/sniper also uses only these coefficients, and the hypotheses of one of these notes admit, although negative shifts are not mentioned there, every common shift H ≥ −1 for which all summands are ≥ 0 on the circle (M3, issue 1). Real exponents: not found"),
('2c', R, "the polynomials to which everything reduces are sums of squares of Gegenbauer polynomials with an explicit formula for the coefficients (all real parameters λ ≥ 1), and they satisfy an explicit lower bound. (That these polynomials are nonnegative, for the integer parameters the conjecture needs, is already in the AFTD Lean files.)",
 "the polynomials to which everything reduces are written as sums of squares of Gegenbauer polynomials; the additions are an explicit formula for the coefficients (a terminating sum of positive terms, for all real parameters λ > 1) and an explicit lower bound for these polynomials, also for λ > 1. (For the integer parameters the conjecture needs, the nonnegativity of the polynomials is already in the AFTD Lean files and, as far as we can tell, it is proved there with the same squares.)"),
('2d', R, "What the paper offers is a different proof and some further results, listed below.",
 "What the paper offers is another proof (its main steps are different from those of Khandhawit and Nikolov, but close to those in the AFTD Lean files, which were not known when it was found) and some further results, listed below."),
# ---- issue 3: squares, STATUS
('3a', S, "Sum of squares of Gegenbauer polynomials with a closed formula for the coefficients, all real λ ≥ 1",
 "Sum of squares of Gegenbauer polynomials with nonnegative coefficients, all real λ ≥ 1; for λ > 1 an explicit formula for the coefficients (a terminating sum of positive terms)"),
('3b', S, "Nonnegativity of the coefficients for λ = 2 and real λ ≥ 3: equivalent to an AFTD lemma (per the second opinion on referee A7). Closed formula, other λ: not found",
 "The same squares are used in the AFTD Lean files, as far as we can tell; nonnegativity of the coefficients for λ = 2 and real λ ≥ 3 is equivalent to a lemma there (per the second opinion on referee A7). Explicit formula, other λ: not found"),
('3c', S, "Lower bound T(θ) ≥ T(0) cos(θ/2)^{2N(N+λ)/(λ−1)}, elementary proof", "Lower bound T(θ) ≥ T(0) cos(θ/2)^{2N(N+λ)/(λ−1)} for λ > 1 and \\|θ\\| ≤ π, elementary proof"),
# ---- issue 4: smaller credits in README
('4a', R, "(For H = 0, that the regular n-gons are nondegenerate is already in `jacksundaynature/lts-stopped-targets`.)",
 "(For H = 0, that the regular n-gons are nondegenerate is already in `jacksundaynature/lts-stopped-targets`, and it is stated in the sniper notes.)"),
('4b', R, "(not explicit; Shmalo has explicit constants for n ≤ 18)",
 "(not explicit; Shmalo has explicit constants for n ≤ 18, and for every n under a condition on the norms; for H = 0 the sniper notes have an estimate with a square root for points in an annulus)"),
('4c', R, "even with polynomials g_k with nonnegative coefficients, that have further solutions.",
 "even with polynomials g_k with nonnegative coefficients, that have further solutions. (Related, in the sniper notes: the nonzero coordinates of such a further solution have at least three different moduli. For n = 3 and n = 4 elementary proofs of the conjecture itself were known.)"),
# ---- issue 5: who found what, and when
('5a', R, "and it learned of the complete proofs later the same day, from a literature check made by one of its own AI referees.",
 "and it learned of the complete proofs afterwards, from literature checks made by its own AI referees (of most of them later the same day, of the sniper notes on 27 December)."),
('5b', R, "one of them found the earlier proofs listed above.", "two of them (A7 and R13) found the earlier proofs listed above."),
('5c', S, "## 3. Prior work (found on 26 and 27 December 2026, after the proof)",
 "## 3. Prior work (found on 26 and 27 December 2026, after the proof, except for two preprints that were known from the start: Shmalo, and Khandhawit, arXiv:2612.15239)"),
('5d', S, "the archive this project started from described only the first two preprints",
 "the archive this project started from described only the preprints of Shmalo and of Khandhawit (arXiv:2612.15239)"),
# ---- issue 6: Theorem 1.2 needs continuity on the closed interval
('6a', R, "for every φ that is completely monotone up to order n−1 on (0, (n−1)²).",
 "for every φ that is continuous on [0, (n−1)²] and completely monotone up to order n−1 on (0, (n−1)²)."),
('6b', R, "For every completely monotone φ on (0, (n−1)²) the sum",
 "For every φ that is continuous on [0, (n−1)²] and completely monotone up to order n−1 inside, the sum"),
('6c', S, "≥ 0 for φ completely monotone up to order n−1 on (0,(n−1)²)",
 "≥ 0 for φ continuous on [0,(n−1)²] and completely monotone up to order n−1 on (0,(n−1)²)"),
# ---- issue 7: the class of functions in Theorem 1.6
('7a', R, "by arbitrary nondecreasing positive functions g_k, that is,", "by arbitrary nondecreasing C¹ functions g_k that are positive on (0, ∞), that is,"),
('7b', S, "with nondecreasing C¹ functions g_k > 0 has only", "with nondecreasing C¹ functions g_k that are > 0 on (0,∞) has only"),
# ---- issue 8: n >= 3 in Theorem 1.5
('8a', R, "- Theorem 1.5: the topological form for the full range. For every H ≥ −1", "- Theorem 1.5: the topological form for the full range, for n ≥ 3. For every H ≥ −1"),
('8b', S, "Topological form for the full range: for H ≥ −1 exactly", "Topological form for the full range, n ≥ 3: for H ≥ −1 exactly"),
# ---- issue 9: "cannot be proved by topology alone"
('9', R, "But it cannot be *proved* by topology alone: the section is not holomorphic, so topology does not exclude extra zeros whose indices cancel, and by Theorem 1.6 this really happens for every n ≥ 5 in systems with the same symmetry, the same bundle and increasing radial functions. For n ≤ 4 these properties are enough, and for n = 3 there is a short proof by the theorem of Poincaré and Hopf (Remark 8.6).",
 "But for n ≥ 5 it cannot be *proved* by topology alone, not even together with the monotonicity of the radial functions: the section is not holomorphic, so topology does not exclude extra zeros whose indices cancel, and by Theorem 1.6 there are, for every n ≥ 5, systems with the same symmetry, the same bundle and increasing radial functions that have extra zeros. For n ≤ 4 the monotonicity is enough, and for n = 3 there is also a short proof by the theorem of Poincaré and Hopf (Remark 8.6)."),
# ---- issue 10: what is OPEN after Proposition 8.5
('10', R, "What remains OPEN: a topological proof for n ≥ 5 that uses more special properties of the radial functions. The bound n−1−k for the degree of g_k is enough for n = 5 and not enough for n ≥ 45 (Proposition 8.5).",
 "Together with the bound n−1−k for the degree of g_k these properties are enough for n = 5 (by an estimate of the kernel) and still not enough for n ≥ 45; for 6 ≤ n ≤ 44 we do not know (Proposition 8.5). What remains OPEN: a proof for all n that uses topology and more special properties of the radial functions, but not the positivity of the kernel."),
# ---- issue 11: which steps Section 9 replaces
('11', R, "(the radial functions belong to two different solutions of the differential equation), and Section 9 of the paper replaces steps 3–5 by the arguments described under Theorem 1.4 above.",
 "(the radial functions belong to two different families of solutions of the differential equation), and Section 9 of the paper replaces it by the arguments described under Theorem 1.4 above; of step 4 it still uses the case φ(ν) = ((n−1)² − ν)^i."),
# ---- issue 12: Theorem 1.4 is an equivalence
('12', S, "Theorem 1.4 = Proposition 9.2(ii) + Theorem 9.1", "Proposition 9.2(ii) + Theorem 9.1; together with item 11 this is Theorem 1.4"),
# ---- issue 13: "was answered"
('13a', S, "and the question how much topology alone can prove was answered (Theorem 1.6, Proposition 8.5).",
 "and the question how much topology and the monotonicity of the radial functions can prove was answered (Theorem 1.6). If the degrees are bounded as in the conjecture, it is answered for n ≤ 5 and for n ≥ 45 (Proposition 8.5) and OPEN for 6 ≤ n ≤ 44."),
('13b', S, "(items 14–17 below)", "(items 14–16b below)"),
# ---- issue 14: the searches behind "not found"
('14', S, "and in the later credit checks `referee/R13-credit.md` and `referee/L6-sceptic.md`. It is not a claim of novelty.",
 "and in the later credit checks `referee/R13-credit.md`, `referee/L6-sceptic.md` and `referee/M3-sources.md`. It is not a claim of novelty. Proposition 8.5 (items 16a and 16b) was stated after these searches; L6 had searched for the more general systems of Theorem 1.6, but no separate search was made for bounded degrees."),
# ---- issue 15: Theorem 1.3
('15', R, "Modulo rotation and scaling the solutions are the (n−1)! nondegenerate zeros of a section of the bundle",
 "For every H ≥ 0 and every value of the norm the solutions, modulo rotation, are the (n−1)! nondegenerate zeros of a section of the bundle"),
# ---- issue 16: numbers of runs
('16a', S, "9 in round A; 5 in the team for negative shifts; 6 in round F; 6 in round N;",
 "9 in round A (A1–A8 and a second opinion on A7); 5 in the team for negative shifts; 6 in round F (of 8 that were planned); 6 in round N;"),
('16b', S, "8 readers of web sources (second opinions not counted).", "8 readers of web sources."),
('16c', S, "(interrupted: F3, F5–F8 did not report)", "(interrupted: six of the eight planned referees were started; F3 and F5–F8 left no report)"),
('16d', S, "| R01–R13 (+ rechecks) |", "| R01–R13 |"),
# ---- issue 17: the tasks of round L
('17a', S, "| L2-small-n-first | Theorem 1.6(i), first reader |", "| L2-small-n-first | Theorem 1.6(i) from the beginning to case (d) for n = 4, line by line |"),
('17b', S, "| L3-small-n-last | Theorem 1.6(i), second reader |", "| L3-small-n-last | Theorem 1.6(i): case (e) for n = 4 and completeness of the cases (a)–(e), line by line |"),
('17c', S, "| L4-falsifier | counterexample hunter for part (i) |", "| L4-falsifier | counterexample hunter for Theorem 1.6 and Remark 8.6 |"),
('17d', S, "15 exact counts and 76 direct cases agree with the statement for H < −1", "15 exact counts and 76 direct numerical cases agree with the remark, for H ≥ −1 and for H < −1"),
# ---- issue 18: "all their fixes"
('18', S, "All their fixes are in the paper.", "All their corrections are in the paper (not the references for classical facts that R12 proposed from memory, F1–F5 of its report)."),
# ---- issue 19: "every displayed identity"
('19a', R, "checks of every displayed identity and inequality of the paper; logs in", "checks of the displayed identities (directly or through their consequences) and of the main inequalities of the paper; logs in"),
('19b', S, "Sections 4, 5: every displayed identity, the coefficients κ_i", "Sections 4, 5: the displayed identities, directly or through their consequences; the coefficients κ_i"),
# ---- issue 20: pair test, empty folder
('20a', R, "(Shmalo; Khandhawit; also the starting point of Khandhawit–Nikolov)", "(Khandhawit; in a directed form `mxym/math` and Shmalo; also the starting point of Khandhawit–Nikolov)"),
('20b', R, "other files in `code/`, `logs/`, `attempts/`, `workflows/`, `notes/BRIEF.md`", "other files in `code/` (also `code/attempts/`) and `logs/`, `workflows/`, `notes/BRIEF.md`"),
# ---- issue 21: small numbers and words
('21a', S, "71,821 points for 14 ≤ m ≤ 28", "71,820 points without failure for 14 ≤ m ≤ 28"),
('21b', S, "were derived again; nothing lost |", "were derived again; nothing lost that a later proof needs |"),
('21c', S, "11 minor points, mostly credits that were too small (adopted)", "11 minor points, among them five credits that were too small or missing (adopted)"),
('21d', S, "Round A (three referees returned their report as a result instead of writing the file; those reports were saved from the returned results by the coordinator and are marked as such):",
 "Round A (A2, A4 and A8, and later L3, L5, L6, P1 and P3, returned their report as a result instead of writing the file; those reports were saved from the returned results by the coordinator and are marked as such):"),
('21e', S, "Reports in `referee/`, scripts in `code/referee/`. Which prefix is which round:",
 "Reports in `referee/`, scripts in `code/referee/`. Which prefix is which round (the reports P1–P4 in `notes/negative-shifts-wip/` belong to the team of section 4, not to round P):"),
('21f', S, "PROVED here always means: complete written argument, checked by AI runs and computer tests only.",
 "PROVED here always means: complete written argument (for items 12 and 16b together with an exact computation), checked by AI runs and computer tests only."),
]


def join(t):
    return re.sub(r'\s+', ' ', re.sub(r'(?m)^> ?', '', t))


def main(a):
    if a[:1] == ['--show']:
        for i, f, o, n in FIX:
            if not a[1:] or re.sub(r'\D', '', i) in a[1:] or i in a[1:]: print(f'**{i}** (`{"notes/" if f == S else ""}{f}.md`)\n\n- old: {o}\n- new: {n}\n')
        return 0
    if len(a) not in (2, 3): print(__doc__); return 2
    T = {R: join(open(a[0], encoding='utf-8').read()), S: join(open(a[1], encoding='utf-8').read())}
    bad = 0; N = dict(T)
    for i, f, o, n in FIX:
        c = T[f].count(join(o)); d = N[f].count(join(o))
        if c != 1 or d != 1: bad += 1; print(f'{i}: old text found {c} times in {f}.md ({d} times after the pairs before it)')
        N[f] = N[f].replace(join(o), join(n))
    print(f'{len(FIX)} pairs, {sum(f == R for _, f, _, _ in FIX)} for README.md and {sum(f == S for _, f, _, _ in FIX)} for STATUS.md; not applicable: {bad}')
    if len(a) == 3:
        P = open(a[2], encoding='utf-8').read()
        have = {(m.group(1), m.group(2)) for m in re.finditer(r'\b(Theorem|Proposition|Lemma|Remark)\s+(\d+\.\d+)(?:\.(?!\d)|\s*\()', P)}
        secs = set(re.findall(r'(?m)^\s*(\d+(?:\.\d+)?)\.\s+[A-Z]', P))
        # statements of other works which the notes quote (Bosuwan 2020; Hartman 1979; Khandhawit, arXiv:2612.15239; arXiv:2610.04136)
        other = {('Corollary', '2.5'), ('Theorem', '2.3'), ('Theorem', '3.1'), ('Theorem', '3.3'), ('Theorem', '6.1')}
        for name, text in (('README.md', T[R]), ('STATUS.md', T[S]), ('README.md with the new texts', N[R]), ('STATUS.md with the new texts', N[S])):
            got = set()
            for m in re.finditer(r'\b(Theorem|Proposition|Lemma|Remark|Corollar)(?:s|y|ies)?\s+((?:\d+\.\d+)(?:\s*(?:,|and|–|-)\s*\d+\.\d+)*)', text):
                k = 'Corollary' if m.group(1) == 'Corollar' else m.group(1)
                got |= {(k, x) for x in re.findall(r'\d+\.\d+', m.group(2))}
            sec = {x for m in re.finditer(r'\bSections?\s+((?:\d+(?:\.\d+)?)(?:\s*(?:,|and|–|-)\s*\d+(?:\.\d+)?)*)', text) for x in re.findall(r'\d+(?:\.\d+)?', m.group(1))}
            miss = sorted(got - have - other); ms = sorted(sec - secs); bad += len(miss) + len(ms)
            print(f'{name}: {len(got)} different numbers of statements ({len(got & other - have)} of other works), {len(sec)} of sections; not in the paper: {miss + ms}')
    print('ok' if not bad else 'PROBLEMS'); return 1 if bad else 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
