# Paper 10: Adjoint Scalar Projection, Smolyak Sparse-Grid Windows, and Constant-Depth Coarse-Shell Interpolation

Status: verified and compiled (`7` pages, zero errors, zero warnings, zero overfull/underfull boxes).

Attribution: Released by Cypher Stack in collaboration with Freeman Slaughter. Authors: Joshua Babb (Cypher Stack), Brandon Goodell (Cypher Stack and Metropolitan State University of Denver), Rigo Salazar (Cypher Stack and New Mexico State University, Las Cruces, NM), Freeman Slaughter (University of South Florida), and Luke Szramowski (Cypher Stack).

## Bundle Contents

- `main.tex` (`28,596` bytes, SHA-256 `d883f3b0caf8cd2ad0949e1e033e8c6d0dbfd80e340113c1e4d908b0dc1ddbba`): plain ASCII, zero prose semicolons, zero prose em-dashes, `\texorpdfstring` on all math headings.
- `main.pdf` (`7` pages, `140,598` bytes, SHA-256 `a6c7bc53fca12facf0c76d249c41a3ccce0df82e987072105e7e5fe0bf0b06f9`).
- `verify_paper_10.py` (`23,532` bytes, SHA-256 `2103e6d57faa385656aecc10680398435d450963f4bbb0b8adba9db8a0ae95f5`): self-contained pure-Python verification suite (`6/6` positive theorem checks PASS, `8/8` deliberate mutants rejected, exit `0`).

## Dead Math Society Typesetting Record

- Document class: `deadmath-paper.cls` (LuaLaTeX via local `.latexmkrc`, series number `CS-DMS-2026-ECDLP-10`).
- Build command: `cd papers/ec-dlog-golf-10-adjoint-projection-smolyak-and-coarse-shells && latexmk -pdflua -interaction=nonstopmode -file-line-error -g main.tex`
- Verification command: `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 papers/ec-dlog-golf-10-adjoint-projection-smolyak-and-coarse-shells/verify_paper_10.py --red`
- Measured output: `7` pages (`140,598` bytes), `0` hard errors, `0` undefined or multiply-defined labels/citations, `0` hyperref warnings, `0` overfull boxes, `100%` embedded non-Type-3 fonts (`10/10`), all cross-references closed.
- Source `main.tex`: `28,596` bytes, SHA-256 `d883f3b0caf8cd2ad0949e1e033e8c6d0dbfd80e340113c1e4d908b0dc1ddbba`.
- Compiled `main.pdf`: SHA-256 `a6c7bc53fca12facf0c76d249c41a3ccce0df82e987072105e7e5fe0bf0b06f9`.
