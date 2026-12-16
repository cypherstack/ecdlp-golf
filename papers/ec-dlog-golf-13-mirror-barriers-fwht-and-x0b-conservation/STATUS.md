# Paper 13: Structural Mirror Barriers for Subexponential Elliptic Curve Discrete Logarithms

Status: verified and compiled (`5` pages, zero errors, zero warnings, zero overfull/underfull boxes).

## Bundle Contents

- `main.tex` (`20,229` bytes, SHA-256 `2dc66e490c548b117bd458879a19430005a659d007ad2a56b63d7b572523e72c`): plain ASCII, zero prose semicolons, zero prose em-dashes, `\texorpdfstring` on math headings.
- `main.pdf` (`5` pages, `119,976` bytes, SHA-256 `7d8e632b5568aced8054018bcad234643f846f39089ac6b2bdf859cbe278bdab`).
- `verify_paper_13.py` (`22,415` bytes, SHA-256 `372fdb1bc3252bc1268dc381ee7769eac984d075110cc4d8339db0d927304940`): self-contained pure-Python + `numpy` verification suite (`6/6` theorem checks PASS, `12/12` deliberate mutants rejected, exit `0`).

## Dead Math Society Typesetting Record

- Document class: `deadmath-paper.cls` (LuaLaTeX via local `.latexmkrc`, series number `CS-DMS-2026-ECDLP-13`).
- Build command: `cd papers/ec-dlog-golf-13-mirror-barriers-fwht-and-x0b-conservation && latexmk -pdflua -interaction=nonstopmode -file-line-error -g main.tex`
- Verification command: `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 papers/ec-dlog-golf-13-mirror-barriers-fwht-and-x0b-conservation/verify_paper_13.py --red`
- Measured output: `5` pages (`119,976` bytes), `0` hard errors, `0` undefined or multiply-defined labels/citations, `0` hyperref warnings, `0` overfull boxes, `100%` embedded non-Type-3 fonts (`11/11`), all cross-references closed.
- Source `main.tex`: `20,229` bytes, SHA-256 `2dc66e490c548b117bd458879a19430005a659d007ad2a56b63d7b572523e72c`.
- Compiled `main.pdf`: SHA-256 `7d8e632b5568aced8054018bcad234643f846f39089ac6b2bdf859cbe278bdab`.
