# Paper 12: Abelian-Root Extension-Field Evaluation, Automorphism-Stabilizer Shells, Smolyak Shell-Continuum Hybrids, and Explicit-B Finite-Scale Auditing

Status: verified and compiled (`6` pages, zero errors, zero warnings, zero overfull/underfull boxes).

## Bundle Contents

- `main.tex` (`26,840` bytes, SHA-256 `f51cc6fc1faee90778cb993375f714aa87c5b9dfbaab3ab63fe1f4578690dc08`): plain ASCII, zero prose semicolons, zero prose em-dashes, `\texorpdfstring` on math headings.
- `main.pdf` (`6` pages, `131,213` bytes, SHA-256 `54c857f27d7a438e4bec5755ffeafacbfec06193c71b5263775fc2c4e4572146`).
- `verify_paper_12.py` (`28,940` bytes, SHA-256 `13dcb9b0dc6f7be116bb2bbbbc038735d8540157a5ae7276462cddb0337b0c69`): self-contained pure-Python verification suite (`5/5` theorem checks PASS, `10/10` deliberate mutants rejected, exit `0`).

## Dead Math Society Typesetting Record

- Document class: `deadmath-paper.cls` (LuaLaTeX via local `.latexmkrc`, series number `CS-DMS-2026-ECDLP-12`).
- Build command: `cd papers/ec-dlog-golf-12-unified-tiers-abelian-roots-and-b-audit && latexmk -pdflua -interaction=nonstopmode -file-line-error -g main.tex`
- Verification command: `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 papers/ec-dlog-golf-12-unified-tiers-abelian-roots-and-b-audit/verify_paper_12.py --red`
- Measured output: `6` pages (`131,213` bytes), `0` hard errors, `0` undefined or multiply-defined labels/citations, `0` hyperref warnings, `0` overfull boxes, `100%` embedded non-Type-3 fonts (`10/10`), all cross-references closed.
- Source `main.tex`: `26,840` bytes, SHA-256 `f51cc6fc1faee90778cb993375f714aa87c5b9dfbaab3ab63fe1f4578690dc08`.
- Compiled `main.pdf`: SHA-256 `54c857f27d7a438e4bec5755ffeafacbfec06193c71b5263775fc2c4e4572146`.
