# Status: Paper 05 (Epsilon-Free Rational Gaussian Windows and Minimal Damped Congruence Periods)

Status: verified and compiled (12 pages, zero errors, zero warnings, zero overfull/underfull boxes).

Attribution: Released by Cypher Stack in collaboration with Freeman Slaughter. Authors: Joshua Babb (Cypher Stack), Brandon Goodell (Cypher Stack and Metropolitan State University of Denver), Rigo Salazar (Cypher Stack and New Mexico State University, Las Cruces, NM), Freeman Slaughter (University of South Florida), and Luke Szramowski (Cypher Stack).

## Deliverables

- Manuscript source: `main.tex` (`49,105` bytes, `0` non-ASCII bytes, `0` semicolons, `0` `--`/`---`).
- Compiled PDF: `main.pdf` (12 pages, SHA-256 `e4aa71339cc5641d3324df72290774f58c7571de0e854d4ac027b55c2e65f961`).
- Standalone verification suite: `verify_paper_05.py` (SHA-256 `d8e1bbd905f87db2d50fe2000474ae0233710233e19fa6c2947b9d6769e7d4f2`).

## Verification Record

1. **Verification suite (`verify_paper_05.py`):**
   Command: `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 papers/ec-dlog-golf-05-epsilon-free-windows/verify_paper_05.py`
   Exit status: `0`
   Output:
   - `Thm 2.1 rational Gaussian conv: PASS (M0=313, err_half=8.08e-31, err_shift=7.39e-30)`
   - `Thm 3.1 tail & aliasing: PASS (max|A|=0.500000<=0.5, interp_err=5.73e-15, alias=-0.5000)`
   - `Thm 4.1 minimal periods & primes: PASS (damped_err=0.00e+00, min_prime_margin=5.6)`
   - `Deliberate mutants: PASS (5/5 rejected: M1_wrong_sigma1_sq, M2_undersized_M0_truncation, M3_unboxed_m_aliasing, M4_period_below_m_plus_1, M5_undersized_prime_J)`

2. **LaTeX build and visual checks:**
   - `latexmk -pdflua -interaction=nonstopmode -file-line-error -g main.tex`: exit `0`
   - Log audit: `0` hard errors, `0` undefined or multiply-defined labels/citations, `0` overfull boxes, `0` underfull boxes.
   - Cross-references: `56` labels, `63` refs, `54` cites, `2` bibitems (all closed).
   - Direct visual review of rendered PNG pages confirmed balanced layout, intact equation tags, clean comparison table, and crisp bibliography formatting.

## Dead Math Society Typesetting Record

- Document class: `deadmath-paper.cls` (LuaLaTeX via local `.latexmkrc`, series number `CS-DMS-2026-ECDLP-05`).
- Build command: `cd papers/ec-dlog-golf-05-epsilon-free-windows && latexmk -pdflua -interaction=nonstopmode -file-line-error -g main.tex`
- Measured output: `12` pages (`186,217` bytes), `0` hard errors, `0` undefined or multiply-defined labels/citations, `0` hyperref warnings, `0` overfull boxes, `100%` embedded non-Type-3 fonts, all cross-references closed.
- Source `main.tex`: `49,105` bytes, SHA-256 `87365d1166f47e168c4970e3664ab397ba7ab86cb556aeeb189fbd9a267a816b`.
- Compiled `main.pdf`: SHA-256 `e4aa71339cc5641d3324df72290774f58c7571de0e854d4ac027b55c2e65f961`.
