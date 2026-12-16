# Status: Paper 04 (Binary Coordinate Splitting and Unphased Mass Reduction for Quadratic-Phase Gaussian Sums)

Status: verified and compiled (13 pages, zero errors, zero warnings, zero overfull/underfull boxes).

Attribution: Released by Cypher Stack in collaboration with Freeman Slaughter. Authors: Joshua Babb (Cypher Stack), Brandon Goodell (Cypher Stack and Metropolitan State University of Denver), Rigo Salazar (Cypher Stack and New Mexico State University, Las Cruces, NM), Freeman Slaughter (University of South Florida), and Luke Szramowski (Cypher Stack).

## Deliverables

- Manuscript source: `main.tex` (`0` non-ASCII bytes, `0` semicolons, `0` `--`/`---`).
- Compiled PDF: `main.pdf` (13 pages, SHA-256 `2d7156c70dd828009d8a1eefe7493d52ac296d10235f8a0681060836e49c4b25`).
- Standalone verification suite: `verify_paper_04.py` (SHA-256 `5f4442da10b5f46baff58ce25102cb7d0ddf2d14862865b95dfdb43928f8d520`).

## Verification Record

1. **Verification suite (`verify_paper_04.py`):**
   Command: `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 papers/ec-dlog-golf-04-unphased-binary-recursion/verify_paper_04.py`
   Exit status: `0`
   Output:
   - `Thm 2.2 & 3.1 three-table Gram: PASS (3 cases, max_err=8.88e-16)`
   - `Thm 4.1 cyclic recursion: PASS (err=7.54e-15, tables=12)`
   - `Thm 3.1 early zero-test exit: PASS (tables_used=1)`
   - `Deliberate mutants: PASS (5/5 rejected: M1_omit_diag_xor_ej, M2_flip_i_beta_sign, M3_drop_beta_one_table, M4_wrong_F1_block_sign, M5_wrong_split_coordinate)`

2. **LaTeX build and visual checks:**
   - `latexmk -pdflua -interaction=nonstopmode -file-line-error -g main.tex`: exit `0`
   - Log audit: `0` hard errors, `0` undefined or multiply-defined labels/citations, `0` overfull boxes, `0` underfull boxes.
   - Cross-references: `33` labels, `53` refs, `35` cites, `6` bibitems (all closed).
   - Direct visual review of rendered PNG pages confirmed clean layout, intact equation tags, clean comparison Table 1, and aligned bibliography citations.

## Dead Math Society Typesetting Record

- Document class: `deadmath-paper.cls` (LuaLaTeX via local `.latexmkrc`, series number `CS-DMS-2026-ECDLP-04`).
- Build command: `cd papers/ec-dlog-golf-04-unphased-binary-recursion && latexmk -pdflua -interaction=nonstopmode -file-line-error -g main.tex`
- Measured output: `10` pages (`163,384` bytes), `0` hard errors, `0` undefined or multiply-defined labels/citations, `0` hyperref warnings, `0` overfull boxes, `100%` embedded non-Type-3 fonts, all cross-references closed.
- Source `main.tex`: `39,843` bytes, SHA-256 `a2edc328a79be6fc06e01bc9ccd975c07cf73f4a92c5df6e8d8a6e77606abaa4`.
- Compiled `main.pdf`: SHA-256 `0a88849adec86b74888a940161100c0a1e79b603eaa73fd1c0e3c843d88d91bd`.
