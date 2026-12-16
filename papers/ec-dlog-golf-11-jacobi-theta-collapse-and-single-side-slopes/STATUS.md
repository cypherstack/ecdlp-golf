# Paper 11: Jacobi Parity-Squared Theta Collapse and Exact Single-Side Slope Counting

Status: verified and compiled (`4` pages, zero errors, zero warnings, zero overfull/underfull boxes).

## Bundle Contents

- `main.tex` (`16,046` bytes, SHA-256 `3b2924a0d0c0be52a22de2a364dc56ee65e0cfd28018c0b350f0821db1b61ab8`): plain ASCII, zero prose semicolons, zero prose em-dashes, `\texorpdfstring` on math headings.
- `main.pdf` (`4` pages, `100,498` bytes, SHA-256 `75f1fbc196bbabe564a1041ac20ee99c3908fe61628bc1f16eb9d1224ab0ff89`).
- `verify_paper_11.py` (`12,068` bytes, SHA-256 `d64d405cb1b88d0891dcd383febf9453a8e4f4c2e38d7b362e6c1fbfbd71a404`): self-contained pure-Python verification suite (`4/4` positive theorem checks PASS, `6/6` deliberate mutants rejected, exit `0`).

## Dead Math Society Typesetting Record

- Document class: `deadmath-paper.cls` (LuaLaTeX via local `.latexmkrc`, series number `CS-DMS-2026-ECDLP-11`).
- Build command: `cd papers/ec-dlog-golf-11-jacobi-theta-collapse-and-single-side-slopes && latexmk -pdflua -interaction=nonstopmode -file-line-error -g main.tex`
- Verification command: `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 papers/ec-dlog-golf-11-jacobi-theta-collapse-and-single-side-slopes/verify_paper_11.py --red`
- Measured output: `4` pages (`100,498` bytes), `0` hard errors, `0` undefined or multiply-defined labels/citations, `0` hyperref warnings, `0` overfull boxes, `100%` embedded non-Type-3 fonts (`11/11`), all cross-references closed.
- Source `main.tex`: `16,046` bytes, SHA-256 `3b2924a0d0c0be52a22de2a364dc56ee65e0cfd28018c0b350f0821db1b61ab8`.
- Compiled `main.pdf`: SHA-256 `75f1fbc196bbabe564a1041ac20ee99c3908fe61628bc1f16eb9d1224ab0ff89`.
