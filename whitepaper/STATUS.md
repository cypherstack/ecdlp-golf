# Release Whitepaper Status

Status: current.

Attribution: Released by Cypher Stack in collaboration with Freeman Slaughter. Authors: Joshua Babb (Cypher Stack), Brandon Goodell (Cypher Stack and Metropolitan State University of Denver), Rigo Salazar (Cypher Stack and New Mexico State University, Las Cruces, NM), Freeman Slaughter (University of South Florida), and Luke Szramowski (Cypher Stack).

## Summary

Standalone 28-page Dead Math Society synthesis whitepaper (`main.tex` -> `main.pdf`, series `CS-DMS-2026-ECDLP`) covering the algorithmic reductions, finite-scale complexity audits, structural lower bounds, and three open conjectures with proved conditional reductions for subexponential elliptic curve discrete logarithms over finite fields, together with a self-contained end-to-end algorithm specification (Appendix A) and complete proofs of all claims (Appendix B).

## Deliverables

- `main.tex`: Dead Math Society LuaLaTeX class (`deadmath-paper.cls`, `10pt` TeX Gyre Pagella, `135,693` bytes, SHA-256 `621dfb52f9460b6f1d55e9aaf1af0a715214f09def696c9625af97e29f0b3f77`, plain ASCII, zero prose semicolons, zero prose em-dashes, pure mathematics, algorithms, and computational complexity terminology).
- `main.pdf`: `28` pages (`367,667` bytes, US Letter `612 x 792 pts`, SHA-256 `d034a8a12002bf114c9b252c7e8080b24a42600cf55d3cc75a8bf47d6e381780`), `0` hard errors, `0` undefined or multiply-defined labels/citations, `0` hyperref warnings, `0` overfull boxes, `0` underfull boxes, `11/11` embedded subsetted non-Type-3 fonts, all cross-references closed (`77` labels, `265` refs, `129` cites, `20` bibitems), rendered pages visually inspected.
- `.latexmkrc`: local LuaLaTeX configuration (`$pdf_mode = 4`) resolving `../templates/dead-math-paper//` so `latexmk -pdflua -interaction=nonstopmode -file-line-error -g main.tex` builds cleanly out of the box.
- `verify_whitepaper.py`: Standalone Python 3 + `numpy` verification suite (`6/6` checks passing, `10/10` deliberate mutants rejected).

## Verification Record

- Build command: `cd whitepaper && latexmk -pdflua -interaction=nonstopmode -file-line-error -g main.tex`
- Verification command: `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 whitepaper/verify_whitepaper.py --red`
- IACR ePrint bundle command: `python3 scripts/build_iacr_submission.py --self-test`
- Result: `6/6` checks passed (`Check 1` unphased binary doubling and bounded-`tau` FWHT, `Check 2` Jacobi parity-squared identity and `Y^2 | K` unit-fraction slopes `0.6428 / 0.6714` b/d, `Check 3` Global `N_G = 1` Smolyak `M_unif = 0.8639` and proved scoreboard `8800/8608` and `13728/13472`, `Check 4` structural barriers `N_pts = 6951109153`, Mellin-Gamma, Szego ratio, `Check 5` conditional conjectures `6208, 4896, 3520, 1824` and Semaev `35.7, 48.0, 368.0`, `Check 6` ASCII, vocabulary, prose punctuation, and 28-page check `CLEAN`), `10/10` deliberate mutants rejected.
