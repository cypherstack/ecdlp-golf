# Status: Paper 03 (Strict Voronoi Descent, LLL-Free Index-Two Extensions, and Triangular Tie Initialization)

Status: verified and compiled (7 pages, zero errors, zero warnings, zero overfull/underfull boxes).

Attribution: Released by Cypher Stack in collaboration with Freeman Slaughter. Authors: Joshua Babb (Cypher Stack), Brandon Goodell (Cypher Stack and Metropolitan State University of Denver), Rigo Salazar (Cypher Stack and New Mexico State University, Las Cruces, NM), Freeman Slaughter (University of South Florida), and Luke Szramowski (Cypher Stack).

## Deliverables

- Manuscript source: `main.tex` (`19050` bytes, `0` non-ASCII bytes, `0` semicolons, `0` `--`/`---`).
- Compiled PDF: `main.pdf` (7 pages, SHA-256 `54f1e40b2a15295008275e53c3d5b3f7fc2e93ced77c638105290d0ad63120d9`).
- Standalone verification suite: `verify_paper_03.py` (SHA-256 `877550dcb226f15474b5947deb830dd3bad23d2c0c8ff294b39cd22ac629279e`).

## Verification Record

1. **Verification suite (`verify_paper_03.py`):**
   Command: `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 papers/ec-dlog-golf-03-lll-free-batch-voronoi/verify_paper_03.py`
   Exit status: `0`
   Output:
   - `Prop 2.1 strict 2^m descent: PASS (129 targets, max_ratio=0.500 <= 1.000)`
   - `Thm 3.1 LLL-free batch Voronoi: PASS (12 lattice/shift checks exact)`
   - `Thm 4.1 triangular ties & chars: PASS (5 lattices, max_tie=8, max_err=0.00e+00)`
   - `Thm 4.1 Gray track bubbling: PASS (r=1..9 exact r*n^2/4, r=9 swaps=589824)`
   - `Deliberate mutants: PASS (5/5 rejected: M1_drop_lex_perturbation, M2_undersized_M_scaling, M3_include_self_b_term, M4_drop_carry_factor, M5_binary_instead_of_gray)`

2. **LaTeX build and visual checks:**
   - `latexmk -pdflua -interaction=nonstopmode -file-line-error -g main.tex`: exit `0`
   - Log audit: `0` hard errors, `0` undefined or multiply-defined labels/citations, `0` overfull boxes, `0` underfull boxes.
   - Cross-references: `6` labels, `10` refs, `11` cites, `4` bibitems (all closed).
   - Direct visual review of rendered PNG pages confirmed balanced layout, readable equations, intact tags, and crisp bibliography formatting.

## Dead Math Society Typesetting Record

- Document class: `deadmath-paper.cls` (LuaLaTeX via local `.latexmkrc`, series number `CS-DMS-2026-ECDLP-03`).
- Build command: `cd papers/ec-dlog-golf-03-lll-free-batch-voronoi && latexmk -pdflua -interaction=nonstopmode -file-line-error -g main.tex`
- Measured output: `5` pages (`100,793` bytes), `0` hard errors, `0` undefined or multiply-defined labels/citations, `0` hyperref warnings, `0` overfull boxes, `100%` embedded non-Type-3 fonts, all cross-references closed.
- Source `main.tex`: `19,620` bytes, SHA-256 `8e8df033eb6234c5484b51b7ed6a006b89dcec630c831bb3515dc654b1a6d248`.
- Compiled `main.pdf`: SHA-256 `f7f7c43d8c7d55727ad89516293ac49a1fafec23ad4c7c00f2511b162ada9ed5`.
