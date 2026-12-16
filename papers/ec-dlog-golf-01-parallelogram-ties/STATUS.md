Status: complete.

Attribution: Released by Cypher Stack in collaboration with Freeman Slaughter. Authors: Joshua Babb (Cypher Stack), Brandon Goodell (Cypher Stack and Metropolitan State University of Denver), Rigo Salazar (Cypher Stack and New Mexico State University, Las Cruces, NM), Freeman Slaughter (University of South Florida), and Luke Szramowski (Cypher Stack).

This seven-page follow-up note is the first incremental refinement to the
December 16, 2026 preprint (commit 50ed6776ed8af0c3823a7fe0f94edb66f8f244a2),
modifying only Sections A.1 and A.2 of Appendix A while preserving Sections
1 through 10 and Sections A.3 and A.4 verbatim.

Main results established and verified:

1. Proposition 2.1 (Sharp universal tie bound): For every rank r >= 0,
   positive definite lattice Lambda in R^r, and real shift h in R^r,
   sum_a |T(h,a)| <= 3^r, with equality if and only if 2h in Lambda and
   Lambda admits an orthogonal basis.
2. Theorem 3.1 (Inductive prefix tie-recovery): Recovering all unshifted
   tie lists T(0,b) inside the existing Section A.2 Voronoi prefix loop
   via the parallelogram identity and exact inner-product test
   <w^*, z>_D = -||z||_D^2 uses zero additional closest-vector queries
   for h = 0 and costs O((12*sqrt(2))^r poly(L)) bit operations,
   completely independent of the target shift c and frequency xi.
3. Theorem 3.2 (Target tie-recovery with decoupled denominators): Using
   decoupled denominators q_F and q_c, each new rational shift c costs
   at most 2^r closest-vector queries on Lambda (down from 2*4^r parity
   queries on 2*Lambda) and at most 6^r inner-product tests, taking
   O(12^r poly(L+t)) bit operations.
4. Corollary 4.1 (Amortization in Section A.4): Hoisting the shared (G,F)
   preprocessing once per recursion depth lowers the quadratic-phase
   dimension factor per level from 2304^s to 576^s while preserving all
   Section A.3 precision/error bounds and Section 10 space allowances.

Verification command:

    python3 -B papers/ec-dlog-golf-01-parallelogram-ties/verify_paper_01.py

Exit 0. Quoted output:
- "Suite A passed: A4=51, D4=49, E8=2401 (3^4=81, 3^8=6561)"
- "Suite B passed: 34 lattices verified across all prefix ranks"
- "Suite C passed: 96 shifted cosets across q_c=1..6 (2^r queries each)"
- "Suite D passed: doubling recursion complex error = 8.442e-17"
- "Suite E passed: 5/5 deliberate mutants rejected"
- "All finite checks passed."
Verifier SHA-256: 4ba9ae9f12aac5d80476c187a0e2db1bbe746659b4bb711ae243bee0b9c39786.

Build command:

    cd papers/ec-dlog-golf-01-parallelogram-ties && latexmk -pdflua -interaction=nonstopmode -file-line-error -g main.tex

Exit 0. All source files passed strict ASCII and punctuation checks (zero
non-ASCII bytes, zero prose semicolons, zero double-dashes). All rendered PDF
pages were visually inspected with zero hard errors, zero undefined references
or citations, zero multiply-defined labels, and zero overfull or underfull boxes.

## Dead Math Society Typesetting Record

- Document class: `deadmath-paper.cls` (LuaLaTeX via local `.latexmkrc`, series number `CS-DMS-2026-ECDLP-01`).
- Build command: `cd papers/ec-dlog-golf-01-parallelogram-ties && latexmk -pdflua -interaction=nonstopmode -file-line-error -g main.tex`
- Measured output: `5` pages (`111,860` bytes), `0` hard errors, `0` undefined or multiply-defined labels/citations, `0` hyperref warnings, `0` overfull boxes, `100%` embedded non-Type-3 fonts, all cross-references closed.
- Source `main.tex`: `22,008` bytes, SHA-256 `66de7f4e097583e1731dc99f2956d154b021064a051698d2a4ece1de97d2daab`.
- Compiled `main.pdf`: SHA-256 `2820eb5283b4f4a9100df408cd4883ecc320eb766bc88a59125421eac5c06cee`.
