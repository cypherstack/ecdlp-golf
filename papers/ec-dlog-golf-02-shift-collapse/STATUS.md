Status: complete.

Attribution: Released by Cypher Stack in collaboration with Freeman Slaughter. Authors: Joshua Babb (Cypher Stack), Brandon Goodell (Cypher Stack and Metropolitan State University of Denver), Rigo Salazar (Cypher Stack and New Mexico State University, Las Cruces, NM), Freeman Slaughter (University of South Florida), and Luke Szramowski (Cypher Stack).

This twelve-page follow-up note is the second incremental refinement to the
December 16, 2026 preprint (commit 50ed6776ed8af0c3823a7fe0f94edb66f8f244a2),
building directly on Paper 01 (ec-dlog-golf-01-parallelogram-ties) and
modifying only Section A.4 together with a purely real carry-signed
specialization of Section A.3 doubling when invoked from Section A.4.

Main results established and verified:

1. Lemma 2.1 (Universal shift collapse): At any nonterminal depth of
   Section A.4, all 8^s Poisson-dual shift cosets c(eps, eta, rho) + Lambda
   collapse modulo Lambda onto the 4^s half translates S_{c_base, (sigma, rho)}
   of the single base shift c_base = (-a, -2*b_0)^t, where sigma = eps XOR eta.
   One call to Paper 01 Theorem 3.1 (O(288^s poly(N+P))) and one call to
   Paper 01 Theorem 3.2 at c_base (at most 4^s CVP queries, O(144^s poly(N+P)))
   initialize the entire recursion depth.
2. Theorem 2.2 (Fourth-root phase cancellation and Gram transform): Every
   continuous parameter (C, b_0, c_0, a) cancels identically out of the
   combined outside and reference phase, leaving exact fourth roots of unity
   (-1)^{rho^t eta} i^{rho^t (eps XOR eta)} multiplying 4^s purely real
   signed lattice Gaussian sums R(sigma, rho). All 2^s diagonal entries
   |A_eps|^2 come from a single real Walsh-Hadamard transform of R(0, rho).
3. Theorem 3.1 (Purely real carry-signed doubling): Using the exact carry
   relation z_x = z_u + z_v + ((1 - alpha) AND b), each R(sigma, rho) is
   evaluated by purely real dyadic doubling initialized from exact signed
   integers at tau = 2^J, with zero complex or trigonometric evaluations,
   costing O(16^s poly(L+t)) bit operations per pair (at most 4^s pairs,
   or 2^s pairs on an early diagonal zero-test exit).
4. Theorem 4.1 (Quadratic-phase complexity and multi-target amortization):
   Single-target quadratic-phase evaluation drops from 2304^s (base preprint)
   and 576^s (Paper 01) to O(288^s poly(N+P)) per depth with at most 4^s
   post-prefix CVP queries. Across M targets sharing (A_0, C_0), breadth-first
   depth-synchronous batching exploits (A_k, C_k) = (4^k A_0, 4^k C_0)
   independent of adaptive pivot paths to achieve O((288^s + M*144^s) poly(N+P))
   bit operations and 2^{O(s)} poly(N+P) + M poly(N+P) space.

Verification command:

    python3 -B papers/ec-dlog-golf-02-shift-collapse/verify_paper_02.py

Exit 0. Quoted output:
- "Suite A passed: 2336 shift-collapse tuples verified across s=1..3"
- "Suite B passed: exact 4th-root phase cancellation & WHT Gram max err = 4.163e-16"
- "Suite C passed: multi-level solver max err = 1.569e-15, shared depths = 3, distinct paths = 3"
- "Suite D passed: 5/5 deliberate mutants rejected"
- "All finite checks passed."
Verifier SHA-256: 06981090014b3f4c7490406ef66faf6e83b2f3989747ec1a383c60b3345acc23.

Build command:

    cd papers/ec-dlog-golf-02-shift-collapse && latexmk -pdflua -interaction=nonstopmode -file-line-error -g main.tex

Exit 0. All source files passed strict ASCII and punctuation checks (zero
non-ASCII bytes, zero prose semicolons, zero double-dashes). All rendered PDF
pages were visually inspected with zero hard errors, zero undefined references
or citations, zero multiply-defined labels, and zero overfull or underfull boxes.

## Dead Math Society Typesetting Record

- Document class: `deadmath-paper.cls` (LuaLaTeX via local `.latexmkrc`, series number `CS-DMS-2026-ECDLP-02`).
- Build command: `cd papers/ec-dlog-golf-02-shift-collapse && latexmk -pdflua -interaction=nonstopmode -file-line-error -g main.tex`
- Measured output: `9` pages (`146,201` bytes), `0` hard errors, `0` undefined or multiply-defined labels/citations, `0` hyperref warnings, `0` overfull boxes, `100%` embedded non-Type-3 fonts, all cross-references closed.
- Source `main.tex`: `36,450` bytes, SHA-256 `ca8d3a96b35e7b8bdd42266feeff644038bc938ad1cca5cf34e6bb7ddaf9f27e`.
- Compiled `main.pdf`: SHA-256 `d4c589f7c8a4a8dd33d1c4689d1f8cf2da9523a0d04f58c771bbb17319431d5f`.
