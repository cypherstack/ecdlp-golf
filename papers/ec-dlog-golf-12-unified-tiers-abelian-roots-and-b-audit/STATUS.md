# Paper 12: Abelian-Root Extension-Field Evaluation, Automorphism-Stabilizer Shells, Smolyak Shell-Continuum Hybrids, and Explicit-B Finite-Scale Auditing

Status: verified and compiled (`6` pages, zero errors, zero warnings, zero overfull/underfull boxes).

Attribution: Released by Cypher Stack in collaboration with Freeman Slaughter. Authors: Joshua Babb (Cypher Stack), Brandon Goodell (Cypher Stack and Metropolitan State University of Denver), Rigo Salazar (Cypher Stack and New Mexico State University, Las Cruces, NM), Freeman Slaughter (University of South Florida), and Luke Szramowski (Cypher Stack).

## Bundle Contents

- `main.tex` (`27,175` bytes, SHA-256 `62bae78121751d0b20c680389aac7a1c540be0c23315595d9498bb1d8c1039c8`): plain ASCII, zero prose semicolons, zero prose em-dashes, `\texorpdfstring` on math headings.
- `main.pdf` (`6` pages, `132,181` bytes, SHA-256 `3416d88745e9c5bd2b817fe9600f29966f433f1bea722be28360c04c80c41a1a`).
- `verify_paper_12.py` (`28,940` bytes, SHA-256 `13dcb9b0dc6f7be116bb2bbbbc038735d8540157a5ae7276462cddb0337b0c69`): self-contained pure-Python verification suite (`5/5` theorem checks PASS, `10/10` deliberate mutants rejected, exit `0`).

## Dead Math Society Typesetting Record

- Document class: `deadmath-paper.cls` (LuaLaTeX via local `.latexmkrc`, series number `CS-DMS-2026-ECDLP-12`).
- Build command: `cd papers/ec-dlog-golf-12-unified-tiers-abelian-roots-and-b-audit && latexmk -pdflua -interaction=nonstopmode -file-line-error -g main.tex`
- Verification command: `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 papers/ec-dlog-golf-12-unified-tiers-abelian-roots-and-b-audit/verify_paper_12.py --red`
- Measured output: `6` pages (`132,181` bytes), `0` hard errors, `0` undefined or multiply-defined labels/citations, `0` hyperref warnings, `0` overfull boxes, `100%` embedded non-Type-3 fonts (`10/10`), all cross-references closed.
- Source `main.tex`: `27,175` bytes, SHA-256 `62bae78121751d0b20c680389aac7a1c540be0c23315595d9498bb1d8c1039c8`.
- Compiled `main.pdf`: SHA-256 `3416d88745e9c5bd2b817fe9600f29966f433f1bea722be28360c04c80c41a1a`.
