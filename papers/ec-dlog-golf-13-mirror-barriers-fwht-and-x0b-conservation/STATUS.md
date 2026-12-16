# Paper 13: Structural Mirror Barriers for Subexponential Elliptic Curve Discrete Logarithms

Status: verified and compiled (`5` pages, zero errors, zero warnings, zero overfull/underfull boxes).

Attribution: Released by Cypher Stack in collaboration with Freeman Slaughter. Authors: Joshua Babb (Cypher Stack), Brandon Goodell (Cypher Stack and Metropolitan State University of Denver), Rigo Salazar (Cypher Stack and New Mexico State University, Las Cruces, NM), Freeman Slaughter (University of South Florida), and Luke Szramowski (Cypher Stack).

## Bundle Contents

- `main.tex` (`20,564` bytes, SHA-256 `bbd8b8fb4937ee8b11c14a21ac5a5845c118c5ad1b991e03813c907f4e9c66d3`): plain ASCII, zero prose semicolons, zero prose em-dashes, `\texorpdfstring` on math headings.
- `main.pdf` (`5` pages, `121,438` bytes, SHA-256 `406ab18d61b1f1349dd0e90ec0adee8d0669295275c191e777f2c7fd9df460a2`).
- `verify_paper_13.py` (`22,415` bytes, SHA-256 `372fdb1bc3252bc1268dc381ee7769eac984d075110cc4d8339db0d927304940`): self-contained pure-Python + `numpy` verification suite (`6/6` theorem checks PASS, `12/12` deliberate mutants rejected, exit `0`).

## Dead Math Society Typesetting Record

- Document class: `deadmath-paper.cls` (LuaLaTeX via local `.latexmkrc`, series number `CS-DMS-2026-ECDLP-13`).
- Build command: `cd papers/ec-dlog-golf-13-mirror-barriers-fwht-and-x0b-conservation && latexmk -pdflua -interaction=nonstopmode -file-line-error -g main.tex`
- Verification command: `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 papers/ec-dlog-golf-13-mirror-barriers-fwht-and-x0b-conservation/verify_paper_13.py --red`
- Measured output: `5` pages (`121,438` bytes), `0` hard errors, `0` undefined or multiply-defined labels/citations, `0` hyperref warnings, `0` overfull boxes, `100%` embedded non-Type-3 fonts (`11/11`), all cross-references closed.
- Source `main.tex`: `20,564` bytes, SHA-256 `bbd8b8fb4937ee8b11c14a21ac5a5845c118c5ad1b991e03813c907f4e9c66d3`.
- Compiled `main.pdf`: SHA-256 `406ab18d61b1f1349dd0e90ec0adee8d0669295275c191e777f2c7fd9df460a2`.
