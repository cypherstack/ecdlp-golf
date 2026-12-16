# Paper 10: Adjoint Scalar Projection, Smolyak Sparse-Grid Windows, and Constant-Depth Coarse-Shell Interpolation

Status: verified and compiled (`6` pages, zero errors, zero warnings, zero overfull/underfull boxes).

Attribution: Released by Cypher Stack in collaboration with Freeman Slaughter. Authors: Joshua Babb (Cypher Stack), Brandon Goodell (Cypher Stack and Metropolitan State University of Denver), Rigo Salazar (Cypher Stack and New Mexico State University, Las Cruces, NM), Freeman Slaughter (University of South Florida), and Luke Szramowski (Cypher Stack).

## Bundle Contents

- `main.tex` (`28,295` bytes, SHA-256 `c0d4a4ea4919e7be91868732aff9e95f1d456d8ab488d2b59d8f9718df7dd70f`): plain ASCII, zero prose semicolons, zero prose em-dashes, `\texorpdfstring` on all math headings.
- `main.pdf` (`7` pages, `140,386` bytes, SHA-256 `3fd463f27eb909be3e93739aa29a632e53105d06a5c553bff092da59a835aef0`).
- `verify_paper_10.py` (`16,593` bytes, SHA-256 `ff6ee6a506d8bc684a4a9cf782ec06745c620adb6b87425b87a153f5cc25e353`): self-contained pure-Python verification suite (`6/6` positive theorem checks PASS, `8/8` deliberate mutants rejected, exit `0`).

## Dead Math Society Typesetting Record

- Document class: `deadmath-paper.cls` (LuaLaTeX via local `.latexmkrc`, series number `CS-DMS-2026-ECDLP-10`).
- Build command: `cd papers/ec-dlog-golf-10-adjoint-projection-smolyak-and-coarse-shells && latexmk -pdflua -interaction=nonstopmode -file-line-error -g main.tex`
- Verification command: `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 papers/ec-dlog-golf-10-adjoint-projection-smolyak-and-coarse-shells/verify_paper_10.py --red`
- Measured output: `7` pages (`140,386` bytes), `0` hard errors, `0` undefined or multiply-defined labels/citations, `0` hyperref warnings, `0` overfull boxes, `100%` embedded non-Type-3 fonts (`10/10`), all cross-references closed.
- Source `main.tex`: `28,295` bytes, SHA-256 `c0d4a4ea4919e7be91868732aff9e95f1d456d8ab488d2b59d8f9718df7dd70f`.
- Compiled `main.pdf`: SHA-256 `3fd463f27eb909be3e93739aa29a632e53105d06a5c553bff092da59a835aef0`.
