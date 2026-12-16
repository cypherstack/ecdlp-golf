# Status: Paper 06 (Dual-Lattice Mod-p Shell Weights, Signed-Odd Chains, and Theta-Difference Outer Collapse)

Status: verified and compiled (9 pages, zero errors, zero warnings, zero overfull/underfull boxes).

## Deliverables

- Manuscript source: `main.tex` (`24058` bytes, `0` non-ASCII bytes, `0` semicolons, `0` `--`/`---`).
- Compiled PDF: `main.pdf` (9 pages, SHA-256 `3750b483a7667a79eb7657608f8ec2e3b17bbe8a85fd644e69c1f48c28009eb1`).
- Standalone verification suite: `verify_paper_06.py` (SHA-256 `a6ccc0ed903a71ca5a14b151f0203ea69bbbdb510302b47478b977e153e34cae`).

## Verification Record

1. **Verification suite (`verify_paper_06.py`):**
   Command: `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 papers/ec-dlog-golf-06-dual-lattice-modp-and-outer-newton/verify_paper_06.py`
   Exit status: `0`
   Output:
   - `Thm 2.1 odd primes & Ex 6.2: PASS (200 coprime pairs, Ex 6.2 mod-3 exact)`
   - `Thm 2.1 hex Weil & F_2 solver: PASS (|D|=147, N0=21, err=1.68e-14, h=1..3 {1: (36, 2, 36), 2: (73, 3, 72), 3: (110, 4, 108)})`
   - `Prop 3.1 signed-odd chains: PASS (1659 reconstructions exact, len <= d+1)`
   - `Thm 4.1 theta-diff & t-Newton: PASS (3 pairs exact mod t^16, unimodular Z lift mod t^11)`
   - `Deliberate mutants: PASS (5/5 rejected: M1_non_coprime_A_pair, M2_hex_A_1_mod_3, M3_wrong_weil_level_B, M4_even_base_Y_chain, M5_wrong_theta_diff_sign)`

2. **LaTeX build and visual checks:**
   - `latexmk -pdflua -interaction=nonstopmode -file-line-error -g main.tex`: exit `0`
   - Log audit: `0` hard errors, `0` undefined or multiply-defined labels/citations, `0` overfull boxes, `0` underfull boxes.
   - Cross-references: `9` labels, `11` refs, `29` cites, `9` bibitems (all closed).
   - Direct visual review of rendered PNG pages confirmed crisp typography, intact right-aligned equation tags, balanced display blocks, and clean bibliography entries.

## Dead Math Society Typesetting Record

- Document class: `deadmath-paper.cls` (LuaLaTeX via local `.latexmkrc`, series number `CS-DMS-2026-ECDLP-06`).
- Build command: `cd papers/ec-dlog-golf-06-dual-lattice-modp-and-outer-newton && latexmk -pdflua -interaction=nonstopmode -file-line-error -g main.tex`
- Measured output: `7` pages (`120341` bytes), `0` hard errors, `0` undefined or multiply-defined labels/citations, `0` hyperref warnings, `0` overfull boxes, `100%` embedded non-Type-3 fonts, all cross-references closed.
- Source `main.tex`: `24345` bytes, SHA-256 `bc702fb1474318dce7e0b34b8876dc45a40e5ba7e7b8c774ed9d5db0c99c81ab`.
- Compiled `main.pdf`: SHA-256 `8739dd8ec3a65ac2bea5c9a4323afdf74455c0d167c9bfb837444e9f25e1060a`.
