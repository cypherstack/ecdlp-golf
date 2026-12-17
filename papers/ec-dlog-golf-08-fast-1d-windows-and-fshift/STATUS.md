# Status: Paper 08 (One-Dimensional Short Boxes, Fast Contour Extrapolation, and One-Variable Richardson-Midpoint Shift Windows)

Status: verified and compiled (`6` pages, zero errors, zero warnings, zero overfull/underfull boxes).

Attribution: Released by Cypher Stack in collaboration with Freeman Slaughter. Authors: Joshua Babb (Cypher Stack), Brandon Goodell (Cypher Stack and Metropolitan State University of Denver), Rigo Salazar (Cypher Stack and New Mexico State University, Las Cruces, NM), Freeman Slaughter (University of South Florida), and Luke Szramowski (Cypher Stack).

## Deliverables

- Manuscript source: `main.tex` (`22,419` bytes, `0` non-ASCII bytes, `0` prose semicolons, `0` prose em-dashes, SHA-256 `4c790826da3f5a74a2fb0442c2a668bc00b07505c8b31715a1fe334ebe74f789`).
- Compiled PDF: `main.pdf` (`6` pages, `117,828` bytes, SHA-256 `519f69a13b6a7ff6a5771c28975041fd0007ab13512818ccba1a3003af8f85c5`).
- Standalone verification suite: `verify_paper_08.py` (`12,536` bytes, SHA-256 `57c1abecf0b70a66a0e4c9c745d1d5276da3e18f78e8a655b825971c3beebae2`).

## Verification Record

1. **Verification suite (`verify_paper_08.py --red`):**
   Command: `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 papers/ec-dlog-golf-08-fast-1d-windows-and-fshift/verify_paper_08.py --red`
   Exit status: `0`
   Output:
   - `Thm 2.1 Unboxed-j_i 1d-box: PASS (err=6.010e-14, max|A|=0.3183<=0.5, K_rec 4.301->2.151)`
   - `Thm 3.1 Fast eps=1/32 contour: PASS (l0=16 err=6.180e-21, wt=3.634*l0<5*l0, P-cut=1365.3x)`
   - `Prop 3.2 Outer-tail R1=8R D=20R: PASS (R=2 D=40 alias=6.04e-69, D-cut=546.1x)`
   - `Thm 4.1 Richardson f_shift: PASS (M in [20..30] err=7.887e-31, [50..64] err=9.961e-51)`
   - `Prop 4.2 Mellin/Haar f_half: PASS (rep_err=1.476e-15, Mellin_err=1.829e-14)`
   - `Deliberate mutants: PASS (6/6 rejected: M1_eps_zero_aliasing, M2_base_eps2_at_l0_16, M3_unscaled_R1_outer_tail, M4_undersized_D_16R, M5_raw_midpoint_no_richardson, M6_odd_h_powers_richardson)`

## Dead Math Society Typesetting Record

- Document class: `deadmath-paper.cls` (LuaLaTeX via local `.latexmkrc`, series number `CS-DMS-2026-ECDLP-08`).
- Build command: `cd papers/ec-dlog-golf-08-fast-1d-windows-and-fshift && latexmk -pdflua -interaction=nonstopmode -file-line-error -g main.tex`
- Measured output: `6` pages (`117,828` bytes), `0` hard errors, `0` undefined or multiply-defined labels/citations, `0` hyperref warnings, `0` overfull boxes, `100%` embedded non-Type-3 fonts (`11/11`), all cross-references closed.
- Source `main.tex`: `22,419` bytes, SHA-256 `4c790826da3f5a74a2fb0442c2a668bc00b07505c8b31715a1fe334ebe74f789`.
- Compiled `main.pdf`: SHA-256 `519f69a13b6a7ff6a5771c28975041fd0007ab13512818ccba1a3003af8f85c5`.
