# Paper 14: Global Single-Scale Smolyak Windows, Unit-Fraction Slope Cancellation, and Homological Synthesis

Status: verified and compiled (`6` pages, zero errors, zero warnings, zero overfull/underfull boxes).

## Bundle Contents

- `main.tex` (`24,115` bytes, SHA-256 `aac00d50404fc2dc24b732af68c40e4be39fc75256621bebca6efb5b3eeec457`): plain ASCII, zero prose semicolons, zero prose em-dashes, `\texorpdfstring` on math headings.
- `main.pdf` (`6` pages, `131,680` bytes, SHA-256 `2483ed6274876f3d7eb0b007a46065d593f89f219e14bdd75e0fb1c83e458c04`).
- `verify_paper_14.py` (`46,014` bytes, SHA-256 `030fb61b6b9e6f6271324199ed6cd5ee6a26b05930d1ca82e15f7b65b179d17d`): self-contained pure-Python + `numpy` verification suite (`6/6` theorem checks PASS, `12/12` deliberate mutants rejected, exit `0`).

## Dead Math Society Typesetting Record

- Document class: `deadmath-paper.cls` (LuaLaTeX via local `.latexmkrc`, series number `CS-DMS-2026-ECDLP-14`).
- Build command: `cd papers/ec-dlog-golf-14-global-smolyak-unit-slopes-and-homological-synthesis && latexmk -pdflua -interaction=nonstopmode -file-line-error -g main.tex`
- Verification command: `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 papers/ec-dlog-golf-14-global-smolyak-unit-slopes-and-homological-synthesis/verify_paper_14.py --red`
- Measured output: `6` pages (`131,680` bytes), `0` hard errors, `0` undefined or multiply-defined labels/citations, `0` hyperref warnings, `0` overfull boxes, `100%` embedded non-Type-3 fonts (`10/10`), all cross-references closed.
- Source `main.tex`: `24,115` bytes, SHA-256 `aac00d50404fc2dc24b732af68c40e4be39fc75256621bebca6efb5b3eeec457`.
- Compiled `main.pdf`: SHA-256 `2483ed6274876f3d7eb0b007a46065d593f89f219e14bdd75e0fb1c83e458c04`.
