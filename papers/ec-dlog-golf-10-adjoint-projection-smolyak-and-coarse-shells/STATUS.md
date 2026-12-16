# Paper 10: Adjoint Scalar Projection, Smolyak Sparse-Grid Windows, and Constant-Depth Coarse-Shell Interpolation

Status: verified and compiled (`6` pages, zero errors, zero warnings, zero overfull/underfull boxes).

## Bundle Contents

- `main.tex` (`27,960` bytes, SHA-256 `ef347d6af4953cf54863bc3435c9d726ab3f7656e9650e8d3d27118c460ad58d`): plain ASCII, zero prose semicolons, zero prose em-dashes, `\texorpdfstring` on all math headings.
- `main.pdf` (`6` pages, `137,933` bytes, SHA-256 `6b8397ba051a3583928a700af6d94ba7856f7201aeece9a04796206798eea9fc`).
- `verify_paper_10.py` (`16,593` bytes, SHA-256 `ff6ee6a506d8bc684a4a9cf782ec06745c620adb6b87425b87a153f5cc25e353`): self-contained pure-Python verification suite (`6/6` positive theorem checks PASS, `8/8` deliberate mutants rejected, exit `0`).

## Dead Math Society Typesetting Record

- Document class: `deadmath-paper.cls` (LuaLaTeX via local `.latexmkrc`, series number `CS-DMS-2026-ECDLP-10`).
- Build command: `cd papers/ec-dlog-golf-10-adjoint-projection-smolyak-and-coarse-shells && latexmk -pdflua -interaction=nonstopmode -file-line-error -g main.tex`
- Verification command: `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 papers/ec-dlog-golf-10-adjoint-projection-smolyak-and-coarse-shells/verify_paper_10.py --red`
- Measured output: `6` pages (`137,933` bytes), `0` hard errors, `0` undefined or multiply-defined labels/citations, `0` hyperref warnings, `0` overfull boxes, `100%` embedded non-Type-3 fonts (`10/10`), all cross-references closed.
- Source `main.tex`: `27,960` bytes, SHA-256 `ef347d6af4953cf54863bc3435c9d726ab3f7656e9650e8d3d27118c460ad58d`.
- Compiled `main.pdf`: SHA-256 `6b8397ba051a3583928a700af6d94ba7856f7201aeece9a04796206798eea9fc`.
