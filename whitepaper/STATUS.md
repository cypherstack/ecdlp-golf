# Release Whitepaper Status

Status: current.

Attribution: Released by Cypher Stack in collaboration with Freeman Slaughter. Authors: Joshua Babb (Cypher Stack), Brandon Goodell (Cypher Stack and Metropolitan State University of Denver), Rigo Salazar (Cypher Stack and New Mexico State University, Las Cruces, NM), Freeman Slaughter (University of South Florida), and Luke Szramowski (Cypher Stack).

## Summary

Standalone 34-page Dead Math Society synthesis whitepaper (`main.tex` -> `main.pdf`, series `CS-DMS-2026-ECDLP`, Revision 1.2) covering the algorithmic reductions, finite-scale complexity audits, structural lower bounds, and three open conjectures with proved conditional reductions for subexponential elliptic curve discrete logarithms over finite fields, together with a self-contained end-to-end algorithm specification (Appendix A) and complete proofs of all claims (Appendix B).

## Deliverables

- `main.tex`: Dead Math Society LuaLaTeX class (`deadmath-paper.cls`, `10pt` TeX Gyre Pagella, `174,967` bytes, SHA-256 `532b831242ac8cc229484f910dc0e13e59dace7d732137391ad1d7aba482580f`, plain ASCII, zero prose semicolons, zero prose em-dashes, pure mathematics, algorithms, and computational complexity terminology).
- `main.pdf`: `34` pages (`446,200` bytes, US Letter `612 x 792 pts`, SHA-256 `53885cc0d4206213c1e896cdb9dec21ce9e06ecdfb642d34329089a17ce4cf46`), `0` hard errors, `0` undefined or multiply-defined labels/citations, `0` hyperref warnings, `0` overfull boxes, `0` underfull boxes, `11/11` embedded subsetted non-Type-3 fonts, all cross-references closed (`79` labels, `323` refs, `114` cites, `20` bibitems), rendered pages visually inspected.
- `.latexmkrc`: local LuaLaTeX configuration (`$pdf_mode = 4`) resolving `../templates/dead-math-paper//` so `latexmk -pdflua -interaction=nonstopmode -file-line-error -g main.tex` builds cleanly out of the box.
- `verify_whitepaper.py`: Standalone Python 3 + `numpy` verification suite (`58,455` bytes, SHA-256 `1ca0da32df9c0192fb9128672b16457027d5678b7284c51770673ac11263ea95`, `8/8` checks passing, `18/18` deliberate mutants rejected).

## Verification Record

- Build command: `cd whitepaper && latexmk -pdflua -interaction=nonstopmode -file-line-error -g main.tex`
- Verification command: `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 whitepaper/verify_whitepaper.py --red`
- IACR ePrint bundle command: `python3 scripts/build_iacr_submission.py --self-test`
- Result: `8/8` checks passed (`Check 1` unphased binary doubling and bounded-`tau` FWHT, `Check 2` Jacobi parity-squared identity and `Y^2 | K` unit-fraction slopes `0.6428 / 0.6714` b/d, `Check 3` Global `N_G = 1` Smolyak `M_unif = 0.8639` with coupled non-separable multi-point lattice sum and proved scoreboard `8800/8608` and `13728/13472`, `Check 4` structural barriers `N_pts = 6951109153`, Mellin-Gamma, Szego ratio, `Check 5` conditional conjectures `6208, 4896, 3520, 1824` and Semaev `35.7, 48.0, 368.0`, `Check 6` ASCII, vocabulary, prose punctuation, and 34-page check `CLEAN`, `Check 7` unit-denominator Pade positivization and lacunary Hankel failure, Hermite rank `6`, quadratic-`E(z)` `theta = 1` objective `714.6 / 708.6` and `9888 / 9728`, exact annihilator multiplier `L(v)^{2 S_1}`, discrete Siegel saddle `58.83`, and 256-bit ceiling `158.4`, `Check 8` universal GRH composite Gaussian periods, Case-1 Frobenius/parity/flat-Gauss checks, smooth-cutoff mod-2 corruption `mod2_sum=10`, Riemann quartic `8` quadratic sign patterns, and Semaev Coppersmith/MITM/Freiman barriers), `18/18` deliberate mutants rejected.
