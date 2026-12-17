# Paper 13: Structural Mirror Barriers for Subexponential Elliptic Curve Discrete Logarithms

Status: verified and compiled (`5` pages, zero errors, zero warnings, zero overfull/underfull boxes).

Attribution: Released by Cypher Stack in collaboration with Freeman Slaughter. Authors: Joshua Babb (Cypher Stack), Brandon Goodell (Cypher Stack and Metropolitan State University of Denver), Rigo Salazar (Cypher Stack and New Mexico State University, Las Cruces, NM), Freeman Slaughter (University of South Florida), and Luke Szramowski (Cypher Stack).

## Bundle Contents

- `main.tex` (`20,807` bytes, SHA-256 `9309f7f14fd6524428b5dc4207e15ec82336b6806c4230133a0b0095bdd56296`): plain ASCII, zero prose semicolons, zero prose em-dashes, `\texorpdfstring` on math headings.
- `main.pdf` (`5` pages, `121,406` bytes, SHA-256 `c8c5407813c02b003b20a0977c6e008139b162f3fe16eb8aed751db08bfe8819`).
- `verify_paper_13.py` (`22,415` bytes, SHA-256 `372fdb1bc3252bc1268dc381ee7769eac984d075110cc4d8339db0d927304940`): self-contained pure-Python + `numpy` verification suite (`6/6` theorem checks PASS, `12/12` deliberate mutants rejected, exit `0`).

## Dead Math Society Typesetting Record

- Document class: `deadmath-paper.cls` (LuaLaTeX via local `.latexmkrc`, series number `CS-DMS-2026-ECDLP-13`).
- Build command: `cd papers/ec-dlog-golf-13-mirror-barriers-fwht-and-x0b-conservation && latexmk -pdflua -interaction=nonstopmode -file-line-error -g main.tex`
- Verification command: `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 papers/ec-dlog-golf-13-mirror-barriers-fwht-and-x0b-conservation/verify_paper_13.py --red`
- Measured output: `5` pages (`121,406` bytes), `0` hard errors, `0` undefined or multiply-defined labels/citations, `0` hyperref warnings, `0` overfull boxes, `100%` embedded non-Type-3 fonts (`11/11`), all cross-references closed.
- Source `main.tex`: `20,807` bytes, SHA-256 `9309f7f14fd6524428b5dc4207e15ec82336b6806c4230133a0b0095bdd56296`.
- Compiled `main.pdf`: SHA-256 `c8c5407813c02b003b20a0977c6e008139b162f3fe16eb8aed751db08bfe8819`.
