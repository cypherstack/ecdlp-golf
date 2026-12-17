# Paper 14: Global Single-Scale Smolyak Windows, Unit-Fraction Slope Cancellation, and Homological Synthesis

Status: verified and compiled (`6` pages, zero errors, zero warnings, zero overfull/underfull boxes).

Attribution: Released by Cypher Stack in collaboration with Freeman Slaughter. Authors: Joshua Babb (Cypher Stack), Brandon Goodell (Cypher Stack and Metropolitan State University of Denver), Rigo Salazar (Cypher Stack and New Mexico State University, Las Cruces, NM), Freeman Slaughter (University of South Florida), and Luke Szramowski (Cypher Stack).

## Bundle Contents

- `main.tex` (`24,693` bytes, SHA-256 `c5b62837e9bd0d643c1ce30247f2a85d4c8db9efabc57e3c09b18543961868b7`): plain ASCII, zero prose semicolons, zero prose em-dashes, `\texorpdfstring` on math headings.
- `main.pdf` (`6` pages, `131,991` bytes, SHA-256 `38414afbdc3161f6bc41dae11bd6978a7f9052b2aa48c926da65b9adbce6f6d3`).
- `verify_paper_14.py` (`46,014` bytes, SHA-256 `030fb61b6b9e6f6271324199ed6cd5ee6a26b05930d1ca82e15f7b65b179d17d`): self-contained pure-Python + `numpy` verification suite (`6/6` theorem checks PASS, `12/12` deliberate mutants rejected, exit `0`).

## Dead Math Society Typesetting Record

- Document class: `deadmath-paper.cls` (LuaLaTeX via local `.latexmkrc`, series number `CS-DMS-2026-ECDLP-14`).
- Build command: `cd papers/ec-dlog-golf-14-global-smolyak-unit-slopes-and-homological-synthesis && latexmk -pdflua -interaction=nonstopmode -file-line-error -g main.tex`
- Verification command: `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 papers/ec-dlog-golf-14-global-smolyak-unit-slopes-and-homological-synthesis/verify_paper_14.py --red`
- Measured output: `6` pages (`131,991` bytes), `0` hard errors, `0` undefined or multiply-defined labels/citations, `0` hyperref warnings, `0` overfull boxes, `100%` embedded non-Type-3 fonts (`10/10`), all cross-references closed.
- Source `main.tex`: `24,693` bytes, SHA-256 `c5b62837e9bd0d643c1ce30247f2a85d4c8db9efabc57e3c09b18543961868b7`.
- Compiled `main.pdf`: SHA-256 `38414afbdc3161f6bc41dae11bd6978a7f9052b2aa48c926da65b9adbce6f6d3`.
