# Status: Paper 07 (Modular-Form-Free Subexponential Elliptic-Curve Discrete Logarithms, Small-Characteristic Zero-CRT Reconstruction, and Physical-Space Window Enumeration)

Status: verified and compiled (`8` pages, zero errors, zero warnings, zero overfull/underfull boxes).

Attribution: Released by Cypher Stack in collaboration with Freeman Slaughter. Authors: Joshua Babb (Cypher Stack), Brandon Goodell (Cypher Stack and Metropolitan State University of Denver), Rigo Salazar (Cypher Stack and New Mexico State University, Las Cruces, NM), Freeman Slaughter (University of South Florida), and Luke Szramowski (Cypher Stack).

## Deliverables

- Manuscript source: `main.tex` (`37,146` bytes, `0` non-ASCII bytes, `0` prose semicolons, `0` prose em-dashes, SHA-256 `8b1ca525555b309979034fe9004aeb4601b6ff22e3a0d510b67c6809861a189b`).
- Compiled PDF: `main.pdf` (`8` pages, `160,881` bytes, SHA-256 `1bec207fa3ecb1d7ae5d2bfa278e76c85e14c6d45a7d45dd645128503066fafb`).
- Standalone verification suite: `verify_paper_07.py` (`24,499` bytes, SHA-256 `f48b562e71523ea1dc9c059df3c674a8e936931a797f5ed4f91c2044c9d3ff7cf`).

## Verification Record

1. **Verification suite (`verify_paper_07.py --red`):**
   Command: `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 papers/ec-dlog-golf-07-modular-form-free-tiers/verify_paper_07.py --red`
   Exit status: `0`
   Output:
   - `Thm 2.1 Weighted AM-GM ellipsoid: PASS (max |mu*k|/(B^2 K) = 0.2007)`
   - `Thm 2.2 Exact N_0=KW+1 & streaming Lagrange: PASS (N_req=21, truth=[6, 30, 125, 435, 312])`
   - `Prop 2.3 Theta-split optimality: PASS (theta=2 c^2=(24.0, 28.0) < theta=1 c^2=(28.0, 32.0))`
   - `Thm 3.1 Char-p F_{p^r} zero-CRT: PASS (F_2^3 via F_32 D_Z=14, F_3^2 via F_27 D_Z=10)`
   - `Thm 4.1 Tier 3 physical l_2 m-ball: PASS (d=2 err=5.231e-18, pts=101765, tail=0.000e+00, cross~13056b)`
   - `Prop 5.1 Folding & K_rec walls: PASS (B=5 folded 56/625 broken, K_rec 2d=4.301 vs 1d=2.151)`
   - `Thm 5.2 Continuous 4^s no-go seal: PASS (valley=2.003e-84, moat_Re=500.0, max|S+S-|=4.013e-168, Weyl_med=0.969/eps)`
   - `Deliberate mutants: PASS (7/7 rejected: M1_unweighted_ball, M2_naive_K_plus_1_nodes, M3_undersized_Fpr, M4_undersized_m_ball_radius, M5_level_folding_claim, M6_diagonal_zero_delta_continuation, M7_wrong_moat_sign)`

## Dead Math Society Typesetting Record

- Document class: `deadmath-paper.cls` (LuaLaTeX via local `.latexmkrc`, series number `CS-DMS-2026-ECDLP-07`).
- Build command: `cd papers/ec-dlog-golf-07-modular-form-free-tiers && latexmk -pdflua -interaction=nonstopmode -file-line-error -g main.tex`
- Measured output: `8` pages (`160,881` bytes), `0` hard errors, `0` undefined or multiply-defined labels/citations, `0` hyperref warnings, `0` overfull boxes, `100%` embedded non-Type-3 fonts (`11/11`), all cross-references closed.
- Source `main.tex`: `37,146` bytes, SHA-256 `8b1ca525555b309979034fe9004aeb4601b6ff22e3a0d510b67c6809861a189b`.
- Compiled `main.pdf`: SHA-256 `1bec207fa3ecb1d7ae5d2bfa278e76c85e14c6d45a7d45dd645128503066fafb`.
