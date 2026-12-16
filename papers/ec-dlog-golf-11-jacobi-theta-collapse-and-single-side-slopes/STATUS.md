# Paper 11: Jacobi Parity-Squared Theta Collapse and Exact Single-Side Slope Counting

Status: verified and compiled (`4` pages, zero errors, zero warnings, zero overfull/underfull boxes).

Attribution: Released by Cypher Stack in collaboration with Freeman Slaughter. Authors: Joshua Babb (Cypher Stack), Brandon Goodell (Cypher Stack and Metropolitan State University of Denver), Rigo Salazar (Cypher Stack and New Mexico State University, Las Cruces, NM), Freeman Slaughter (University of South Florida), and Luke Szramowski (Cypher Stack).

## Bundle Contents

- `main.tex` (`16,381` bytes, SHA-256 `19dd50bf49b250ec5ea402ed3e263d1ae873dbdb086a9a9c50f15d5b34a2be12`): plain ASCII, zero prose semicolons, zero prose em-dashes, `\texorpdfstring` on math headings.
- `main.pdf` (`4` pages, `101,176` bytes, SHA-256 `43a8e9a6a7d4e92c46cb34ccd8683511bc1e35dfd94d45bd2e5b61bc5aab8d48`).
- `verify_paper_11.py` (`12,068` bytes, SHA-256 `d64d405cb1b88d0891dcd383febf9453a8e4f4c2e38d7b362e6c1fbfbd71a404`): self-contained pure-Python verification suite (`4/4` positive theorem checks PASS, `6/6` deliberate mutants rejected, exit `0`).

## Dead Math Society Typesetting Record

- Document class: `deadmath-paper.cls` (LuaLaTeX via local `.latexmkrc`, series number `CS-DMS-2026-ECDLP-11`).
- Build command: `cd papers/ec-dlog-golf-11-jacobi-theta-collapse-and-single-side-slopes && latexmk -pdflua -interaction=nonstopmode -file-line-error -g main.tex`
- Verification command: `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 papers/ec-dlog-golf-11-jacobi-theta-collapse-and-single-side-slopes/verify_paper_11.py --red`
- Measured output: `4` pages (`101,176` bytes), `0` hard errors, `0` undefined or multiply-defined labels/citations, `0` hyperref warnings, `0` overfull boxes, `100%` embedded non-Type-3 fonts (`11/11`), all cross-references closed.
- Source `main.tex`: `16,381` bytes, SHA-256 `19dd50bf49b250ec5ea402ed3e263d1ae873dbdb086a9a9c50f15d5b34a2be12`.
- Compiled `main.pdf`: SHA-256 `43a8e9a6a7d4e92c46cb34ccd8683511bc1e35dfd94d45bd2e5b61bc5aab8d48`.
