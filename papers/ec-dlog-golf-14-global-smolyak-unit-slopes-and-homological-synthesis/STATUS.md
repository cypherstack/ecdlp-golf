# Paper 14: Global Single-Scale Smolyak Windows, Unit-Fraction Slope Cancellation, and Homological Synthesis

Status: verified and compiled (`6` pages, zero errors, zero warnings, zero overfull/underfull boxes).

Attribution: Released by Cypher Stack in collaboration with Freeman Slaughter. Authors: Joshua Babb (Cypher Stack), Brandon Goodell (Cypher Stack and Metropolitan State University of Denver), Rigo Salazar (Cypher Stack and New Mexico State University, Las Cruces, NM), Freeman Slaughter (University of South Florida), and Luke Szramowski (Cypher Stack).

## Bundle Contents

- `main.tex` (`24,450` bytes, SHA-256 `86053e1a0ad9e8cf9106f7009a526ce1a42584631cf68e865ed6cec781f05a40`): plain ASCII, zero prose semicolons, zero prose em-dashes, `\texorpdfstring` on math headings.
- `main.pdf` (`6` pages, `131,619` bytes, SHA-256 `31efb30f50f47cc20c44826bd045e76fafcf67752d42629e7cbc80d86ec14596`).
- `verify_paper_14.py` (`46,014` bytes, SHA-256 `030fb61b6b9e6f6271324199ed6cd5ee6a26b05930d1ca82e15f7b65b179d17d`): self-contained pure-Python + `numpy` verification suite (`6/6` theorem checks PASS, `12/12` deliberate mutants rejected, exit `0`).

## Dead Math Society Typesetting Record

- Document class: `deadmath-paper.cls` (LuaLaTeX via local `.latexmkrc`, series number `CS-DMS-2026-ECDLP-14`).
- Build command: `cd papers/ec-dlog-golf-14-global-smolyak-unit-slopes-and-homological-synthesis && latexmk -pdflua -interaction=nonstopmode -file-line-error -g main.tex`
- Verification command: `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 papers/ec-dlog-golf-14-global-smolyak-unit-slopes-and-homological-synthesis/verify_paper_14.py --red`
- Measured output: `6` pages (`131,619` bytes), `0` hard errors, `0` undefined or multiply-defined labels/citations, `0` hyperref warnings, `0` overfull boxes, `100%` embedded non-Type-3 fonts (`10/10`), all cross-references closed.
- Source `main.tex`: `24,450` bytes, SHA-256 `86053e1a0ad9e8cf9106f7009a526ce1a42584631cf68e865ed6cec781f05a40`.
- Compiled `main.pdf`: SHA-256 `31efb30f50f47cc20c44826bd045e76fafcf67752d42629e7cbc80d86ec14596`.
