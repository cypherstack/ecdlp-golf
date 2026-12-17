# Paper 09: Outer Search Collapse, Split-Nodal Rational Pencils, Balanced Slope Wedges, and Finite-Scale Practicality Bounds

Status: verified and compiled (`7` pages, zero errors, zero warnings, zero overfull/underfull boxes).

Attribution: Released by Cypher Stack in collaboration with Freeman Slaughter. Authors: Joshua Babb (Cypher Stack), Brandon Goodell (Cypher Stack and Metropolitan State University of Denver), Rigo Salazar (Cypher Stack and New Mexico State University, Las Cruces, NM), Freeman Slaughter (University of South Florida), and Luke Szramowski (Cypher Stack).

## Bundle Contents

- `main.tex` (`29,381` bytes, SHA-256 `6d574241420e9b646166e3440ad3ca9520d423a37038abb428c456347ae4cff3`): plain ASCII, zero prose semicolons, zero prose em-dashes.
- `main.pdf` (`7` pages, `139,763` bytes, SHA-256 `d8a3016b532f81f5bee27e97c64253009e05314d0da71a67de9f4c7e7af1b904`).
- `verify_paper_09.py` (`18,282` bytes, SHA-256 `c84fe8226101c487cbbacab8b5996ab08f80f6aa193d3cf11744d00ba2336d47`): self-contained pure-Python verification suite (`7/7` positive theorem checks, `9/9` deliberate mutants rejected, exit `0`).

## Dead Math Society Typesetting Record

- Document class: `deadmath-paper.cls` (LuaLaTeX via local `.latexmkrc`, series number `CS-DMS-2026-ECDLP-09`).
- Build command: `cd papers/ec-dlog-golf-09-outer-collapse-pencils-and-walls && latexmk -pdflua -interaction=nonstopmode -file-line-error -g main.tex`
- Verification command: `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 papers/ec-dlog-golf-09-outer-collapse-pencils-and-walls/verify_paper_09.py --red`
- Measured output: `7` pages (`139,763` bytes), `0` hard errors, `0` undefined or multiply-defined labels/citations, `0` hyperref warnings, `0` overfull boxes, `100%` embedded non-Type-3 fonts (`12/12`), all cross-references closed.
- Source `main.tex`: `29,381` bytes, SHA-256 `6d574241420e9b646166e3440ad3ca9520d423a37038abb428c456347ae4cff3`.
- Compiled `main.pdf`: SHA-256 `d8a3016b532f81f5bee27e97c64253009e05314d0da71a67de9f4c7e7af1b904`.
