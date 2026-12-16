# Elliptic Curve Discrete Logarithms at Finite Input Sizes (`ecdlp-golf`)

Status: preprint release candidate.

Released by **Cypher Stack in collaboration with Freeman Slaughter**.

We release [Algorithmic Reductions, Structural Barriers, and Open Conjectures for Subexponential Elliptic Curve Discrete Logarithms](whitepaper/main.pdf) (`CS-DMS-2026-ECDLP`), synthesizing [fourteen standalone follow-up studies](papers/) (`CS-DMS-2026-ECDLP-01` through `CS-DMS-2026-ECDLP-14`) of Kaiyi Zhang's December 16, 2026 deterministic `L_q[1/2, sqrt(12)]` algorithm (`reference/base-preprint-2026-12-16/`, pinned at commit `50ed6776ed8af0c3823a7fe0f94edb66f8f244a2`).

At `256` bits our modeled operation counts range from `2^701.2` to `2^885.9` bit operations, compared with about `2^128` group operations for square-root search (`Pollard rho` or baby-step giant-step). At `16,384` bits even the larger full radix estimate, `2^7516.3`, falls below the `2^8192` square-root benchmark. These are operation-count model comparisons rather than elapsed-time forecasts.

Zhang estimates a crossover at `122,080` bits without padding and `266,925` bits with padding. In odd characteristic and characteristic two, respectively, our multi-digit block model (omitting the separate `B^15` radix factor) first falls below the square-root benchmark at `8,800` and `8,608` bits on a `32`-bit grid. Counting the full `B^15 Y^12` algebraic factor and allowing single-digit blocks moves those thresholds to `13,728` and `13,472` bits.

We prove a reduction in the rank-`s` lattice cost factor from `2304^s` to `16^s` by summing positive Gaussian masses, along with unconditional structural barriers covering sign recovery by products, linear integration over scales, and isogeny parametrization in single-relation methods. Faster sign recovery, direct vanishing tests in the original finite field, and efficient collection of short relations remain open conjectures.

## Authors and Affiliations

This research is released by **Cypher Stack in collaboration with Freeman Slaughter**:

- **Joshua Babb** (Cypher Stack)
- **Brandon Goodell** (Cypher Stack and Metropolitan State University of Denver)
- **Rigo Salazar** (Cypher Stack and New Mexico State University, Las Cruces, NM)
- **Freeman Slaughter** (University of South Florida)
- **Luke Szramowski** (Cypher Stack)

## Quick Start: Verify All 15 Suites and Build the IACR ePrint Bundle

Every follow-up paper and the synthesis whitepaper ship with standalone Python verification suites that also test whether deliberately introduced errors (perturbed mutant checks) are detected. Keep `whitepaper/main.pdf` in place and `pdfinfo` installed so the document hygiene check runs in full:

```sh
git clone https://github.com/cypherstack/ecdlp-golf.git
cd ecdlp-golf
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 scripts/verify_all.py
```

All fifteen manuscripts (`whitepaper/main.tex` and `papers/ec-dlog-golf-01-*/main.tex` through `14-*/main.tex`) are typeset with the vendored Dead Math Society LuaLaTeX class (`templates/dead-math-paper/deadmath-paper.cls`) and include local `.latexmkrc` files so `latexmk -pdflua main.tex` compiles cleanly in any paper directory. To build and self-test the standalone IACR ePrint PDF and LuaLaTeX source zip:

```sh
python3 scripts/build_iacr_submission.py --self-test
```

## Operation Counts by Input Size (Visual Suite)

Each visual below shows **one single idea** in plain English (`Runtime = 2^X` steps, where nested loop exponents add: `2^A * 2^B = 2^{A+B}`). Regenerate the 9-file gallery with `python3 scripts/generate_golf_visuals.py`.

### 1. Three Scales: Padded Visual Suite vs Table 1 Conventions
- **Input-size crossover:** The padded 11-step visual suite crosses square-root search at `9,296` bits (`1,162` bytes), well below galactic matrix and integer multiplication thresholds. Table 1 of [whitepaper/main.pdf](whitepaper/main.pdf) uses two explicit conventions on a `32`-bit grid: `8,800` bits (odd characteristic) and `8,608` bits (characteristic two) in the multi-digit block model (`g >= 2`, omitting `B^15`), and `13,728` / `13,472` bits under the full `B^15 Y^12` radix count.
- **Actual operation counts at small input sizes:** At `256` bits, Table 1's block exponents are `709.2` (odd characteristic) and `701.2` (characteristic two), and the full radix exponents are `885.9` and `877.9`, far above `2^128` for square-root search.

![Three Scales Thermometer Animation](docs/figures/suite/01-three-scales-thermometer.gif)

![Three Scales Static Comparison](docs/figures/suite/02-three-scales-static.svg)

### 2. Where the Estimates Cross Square-Root Search

![Where Are We Crossover Animation](docs/figures/suite/03-where-we-are-crossover.gif)

### 3. Watching the Algorithm Shrink Step-by-Step (`16,384`-Bit Curve, Square-Root Baseline `2^8,192`)

- **Animated 1D Stacked Bars:** In the padded 11-step illustration at `16,384` bits, the base-two exponent falls from `32,305` to `6,204.7` (an `81%` exponent reduction, crossing `2^8,192` while Table 1's unpadded block model reaches `2^5,993.8` in characteristic two):

![Shrinking 1D Stacked Bars Animation](docs/figures/suite/04-shrinking-1d-bars.gif)

- **Animated 2D Area-Scaled Flowchart** (each square's area equals its runtime exponent `X`, with `Recursive Box Splitter` deleted to `0` at Step 6):

![Shrinking 2D Flowchart Animation](docs/figures/suite/05-shrinking-2d-flowchart.gif)

### 4. Standalone Static Charts & Interactive Explorer
- **Static Stacked 1D Bars:** ![Static Stacked 1D Bars](docs/figures/suite/06-static-1d-bars.svg)
- **Four-Frame 2D Flowchart Comic Strip:** ![Four-Frame Flowchart Comic](docs/figures/suite/07-static-flowchart-comic.svg)
- **Shrinking Area Treemap Squares (with true-scale Earth & Desktop specks on the right):** ![Shrinking Area Treemaps](docs/figures/suite/08-static-treemap-squares.svg)
- **Proportional Log-Cost Pipeline Waterfall:** ![Proportional Log-Cost Pipeline Waterfall](docs/figures/golf-log-cost-pipeline.svg)
- **Interactive Zero-Dependency Browser Explorer (step slider, Play/Pause, key sizes `64..65,536` bits, live 3-scale cards):** [docs/figures/suite/09-interactive-explorer.html](docs/figures/suite/09-interactive-explorer.html)

## Results by Paper

In the table below, RAM denotes a multitape random-access machine and 1-tape denotes a single-tape Turing machine.

| Paper | Sections of Zhang's Preprint | Method | Bound or Estimate |
| --- | --- | --- | --- |
| Base Preprint | A.1-A.4, 4-10 | `2^s`-child split, `3^m` Voronoi, LLL, `p`-adic lift, epsilon-contour | `2304^s` local RAM, `D_* Y^{10}` outer 1-tape, ~38 pp |
| [Paper 01](papers/ec-dlog-golf-01-parallelogram-ties/) | A.1, A.4 | Sharp `sum_a \|T(h,a)\| <= 3^r` iff characterization + inductive Parallelogram Tie-Recovery | `2304^s -> 576^s` local RAM |
| [Paper 02](papers/ec-dlog-golf-02-shift-collapse/) | A.3, A.4 | Universal Shift Collapse + exact fourth-root phase cancellation + real carry-signed doubling | `576^s -> 288^s` single-target (`144^s` multi-target) |
| [Paper 03](papers/ec-dlog-golf-03-lll-free-batch-voronoi/) | A.1-A.3 | Strict `2^m` Voronoi descent + LLL-free index-two batch Voronoi + tie-list-free triangular recurrences + Gray-order 1-tape bubbling (`r n^2 / 4` swaps) | `4^r` multitape / `8^r` 1-tape per table (`64^s` with Paper 02) |
| [Paper 04](papers/ec-dlog-golf-04-unphased-binary-recursion/) | A.4 | Single-coordinate binary split + unconstrained `x = u - y` Poisson summation eliminating `rho` and `Z_tau` + 3 unphased positive-real coset mass tables | **`16^s` multitape**, **`64^s` 1-tape**, **`4^s` space**, `0` phased tables |
| [Paper 05](papers/ec-dlog-golf-05-epsilon-free-windows/) | 8, 9 | Rational `(1/4, 7/4, 15/16)` Gaussian convolution deleting Section 9.2 + proof-only `\|j_i\| <= J` splitting + minimal damped periods `L'_i = m_i + 1` + binomial prime squeeze | `> 16,384x` window precision cut, `2d` short-box preserved, `(8h)^h` deleted, `J = 8 T ceil(log_2(2T))` |
| [Paper 06](papers/ec-dlog-golf-06-dual-lattice-modp-and-outer-newton/) | 4-7, 10 | Dual-lattice mod-`p` shell weights (square `N_0 = 4B` odd `p`, hexagonal Eisenstein odd `N_0 = 3B` at `p = 2`) deleting Section 7 + signed-odd chains + Tate theta-difference identity + direct `t`-Newton | Section 7 deleted, `t <= d + 1`, `H_W <= D_*`, outer `D_* Y^8 -> D_* Y^3 / Y^2` RAM and `D_* Y^{10} -> D_* Y^5 / Y^4` 1-tape |
| [Paper 07](papers/ec-dlog-golf-07-modular-form-free-tiers/) | 6-9, A | Weighted AM-GM ellipsoid + exact `N_0 = D_* Y^4` streaming Lagrange + char-`p` `F_{p^r}` zero-CRT (`p <= D_*`) + physical-space `l_2` `m`-ball Tier 3 + continuous `4^s` no-go seal | Section 6, 7, 8.1 (`p <= D_*`), 9.2-9.4 & `lemma:short` deleted, `c = sqrt(24)` Tier 2 / `sqrt(60)` Tier 3 (`-Y^2` for `p <= D_*`), `~16x` lower full-cost rho crossover |
| [Paper 08](papers/ec-dlog-golf-08-fast-1d-windows-and-fshift/) | 9 | Unboxed-`j_i` `1 d` short-box reduction + fast `eps = 1/32` Cauchy contour (`R_1 = 8 R, D = 20 R`) + `1`-variable Richardson-midpoint `f_shift` + multiplicative Haar lock on `f_half` | `lemma:short` halved `2 d -> 1 d` (`K_rec: 4.301 -> 2.151`), `l_0` cut `512x`, precision `P` cut `1,365x`, `D` cut `546x`, `f_shift` `1` var (`9.96e-51`) |
| [Paper 09](papers/ec-dlog-golf-09-outer-collapse-pencils-and-walls/) | 4-6, 8 | Non-increasing odd mixed-radix isolation + Fermat-radix subset cover + single-pass Sphere DFT & unique-sphere binary extraction + joint `(a, d)` rebalancing + balanced-AM-GM slope wedges + split-nodal degree-`1` Weierstrass (`r = 2`) & plane-cubic (`r = 5`) pencils + `\overline{M}_{1, s}` wall + explicit `L'_0` & `n = 64..16,384` practicality bounds | Outer search `O(a^3 B^5) -> O(a^2 B^2 log B)`, branches cut `8x` (`r = 2` + negation) and `K`/RAM halved, Tier 3 crossover dropped to `10,208` bits hoisted (`11,392` bits low-RAM), `n = 256` bound (`2^{752.6}` proved, `2^{192.0}` assuming five unproved improvements) |
| [Paper 10](papers/ec-dlog-golf-10-adjoint-projection-smolyak-and-coarse-shells/) | 5, 6, 9 | Adjoint `S = 1` scalar projection (`Psi_{eps, i} in k`) + dyadic nested Clenshaw-Curtis Smolyak sparse-grid Tier 3 windows (`2`-Gaussian split, uniform `\rho = 4.14` ellipse) + constant-depth `m`-level coarse mod-`p` shell interpolation (`M = Y^{1/m}`) | Hoisting RAM tax eliminated (`+0.00` exponent overhead, `-52.5` to `-459.3` exponent bits saved), Tier 3 lowered from `c = sqrt(60)` to **`c = sqrt(48) = 4 sqrt(3)`** (`sqrt(56)` ext.), coarse shells `\alpha(m) = 6 + 6/m` (`c = 6.000 / sqrt(18)` at `m = 2`), crossover **`9,440` bits** |
| [Paper 11](papers/ec-dlog-golf-11-jacobi-theta-collapse-and-single-side-slopes/) | 5, 6, A | Integral Jacobi parity-squared theta collapse (`\Theta(Z, t)^2 = \vartheta_3 E_{even} - \vartheta_2^* E_{odd}`) with Hamming-weight adjoint folding + exact single-side `\nu = 0` slope count (`H_0 - H_{\lambda_0} = 1_{\nu = 0} 1_{k >= 0}`) | Rank cut `s = a + 5 d -> a + 4 d` (`-3 d` exponent bits odd char, `-4 d` char `2`), slopes `(2 r + 4)^d -> (2 r + 3)^d` (`5^d` at `g = 1`), `n = 256` exponent `697.9 / 689.8`, crossover `8,672 / 8,448` input bits |
| [Paper 12](papers/ec-dlog-golf-12-unified-tiers-abelian-roots-and-b-audit/) | 5, 6, 8, 9, A | Abelian-root zero-`D_Z` extension-field CRT (`\alpha_{ext}: 14 -> 12`) + `G_B^{hex}` `24 x` Sturm shells & unary `G_T^{unary}` (`W_l = 3`, `7^m` Chernoff) + Smolyak shell-continuum hybrids & `(1/2, 7/2, 1/2)` `O(K)` Dual Horner weights + exact binomial `\nu = 0` slope sum `(2 r + 2 + 1/16)^d` + explicit `B^{15}` audit (`K = C_K B^2 Y^2`, `m_{ball} = 8 K^2`, `g >= 2`) | Extension Tier 3 `c: sqrt(56) -> sqrt(48)`, `24 x` hex shells (`576^g` in `N_f`), `4.0625^d` slopes, block model (`g >= 2`) crossover `9,056 / 8,832` input bits (`719.1 / 712.1` exponent at `n = 256`) and full radix count `14,048 / 13,760` input bits (`896.2 / 888.2` at `n = 256`) |
| [Paper 13](papers/ec-dlog-golf-13-mirror-barriers-fwht-and-x0b-conservation/) | 5, 6, A | Four classes of structural obstructions + bounded-`\tau` fast Walsh-Hadamard transform (FWHT) doubling: `Sp_{2s}(Z)` Siegel floor & HS width, rank-`s` `Z_\tau^2` sign flips & `(Z/4Z)^s` restoration, `O(s * 4^s)` FWHT vs large-`\tau` `(min,+)` wall, real-lifted Jacobi `(b^2-1)^d` recurrence & indefinite `q^{\nu k}`, exact `X_0(b)` field-degree conservation & Frobenius vanishing, single-relation `L[1/2]` lock | `O(s * 4^s)` FWHT speedup on Paper 04's bounded-`\tau` trailing steps (`3.75e-15`), algebraic seal on isogeny parametrization for all `b >= 2` (`deg_S(j) >= psi(b) >= b + 1`, closing genus-`0` `X_0(2, 3, 5, 7, 13)`), `6/6` checks and `12/12` mutants rejected |
| [Paper 14](papers/ec-dlog-golf-14-global-smolyak-unit-slopes-and-homological-synthesis/) | 6, 8, 9, A | `Y^2 \| K` unit-fraction slope cancellation (`M_j \nu - k >= 1`, `1.000x` zero-overhead under `K = C_K B^2 Y^2`) + Single-Scale Global Smolyak (`N_G = 1`, `5%` uniform Bernstein backoff `M_{unif} = 0.8639 < 1`) deleting `(1 + 2 J)^d` scale groups + quadrature/recursion/lattice obstructions + Morse-cone `P_+ (+) P_-` & logistic-matroid Koszul conservation + Ordered-Gap Filtration Theorem A & 2-adic Bockstein synthesis | `0.643..0.671` exponent bits/block unit-slope cut (`31,253x` interval shrink) + `0.468` asymptotic (`2.2x..71.3x` discrete DP) Global Smolyak cut, block model (`g >= 2`) crossover **`8,800 / 8,608` input bits** (`2^{5,993.8}` at `16,384` char `2`), full radix count **`13,728 / 13,472` input bits**, padded visual crossover `9,296` bits (`14/14` paper suites, `100/100` paper mutants rejected) |

## Repository Layout

- `whitepaper/`: standalone synthesis whitepaper (`main.tex`, `main.pdf`, `verify_whitepaper.py`, `STATUS.md`, `.latexmkrc`, series `CS-DMS-2026-ECDLP`) covering all 14 follow-up papers, structural barriers, three open conjectures with conditional reductions, Appendix A (self-contained end-to-end algorithm specification), and Appendix B (prose proofs of all claims).
- `templates/dead-math-paper/`: vendored self-contained Dead Math Society LuaLaTeX class (`deadmath-paper.cls` and `lua/` modules) used by the whitepaper and all 14 follow-up papers.
- `papers/ec-dlog-golf-01-parallelogram-ties/` through `papers/ec-dlog-golf-14-global-smolyak-unit-slopes-and-homological-synthesis/`: verified follow-up papers (`main.tex`, `main.pdf`, `verify_paper_XX.py`, `STATUS.md`, `.latexmkrc`, series `CS-DMS-2026-ECDLP-01` through `CS-DMS-2026-ECDLP-14`).
- `reference/base-preprint-2026-12-16/`: frozen verbatim 14-file LaTeX snapshot of K. Zhang's December 16, 2026 preprint (`50ed6776ed8af0c3823a7fe0f94edb66f8f244a2`).
- `scripts/verify_all.py`: runs all fifteen standalone verification suites in parallel (`110/110` deliberate mutants rejected across the 14 papers and whitepaper).
- `scripts/build_iacr_submission.py`: compiles and verifies `ecdlp-lhalf-iacr-eprint.pdf` (100% embedded fonts, zero warnings) and self-contained `ecdlp-lhalf-iacr-source.zip`.
- `scripts/generate_golf_visuals.py`, `scripts/plot_golf_pipeline.py`, `docs/figures/`: reproducible figure generators and rendered SVG, PNG, GIF, and interactive HTML charts.
- `docs/flaw-audit-report.md`: technical soundness audit of the base December 16, 2026 preprint.

## Known Limitations by Method

See Sections 5 and 6 and Appendix B of [whitepaper/main.pdf](whitepaper/main.pdf) and Papers 07, 09, 13, and 14 for full proofs of the structural barriers summarized below:
- `H_min = Theta(h B^2)` is locked for `L_B^h` even on `E_8` (`N_0 = B`), and `Gamma_0(4B)` trace averaging conserves `Y^2 * Y^2 = Y^4`.
- Level-folding `k = k_0 + Y k_1` across shared levels `0..g-1` breaks representation weight `1` (`56/625` failures at `B = 5, h = 2`), while adding an extra window trades `alpha: 6 -> 4` against `beta: 1/2 -> 1` (`c: sqrt(12) -> 4`).
- Continuous Gaussian weights fail in both Section 6 (Truncation-Congruence Lock) and Lemma 9.2 (precision truncation stalls contraction).
- Geometric step ratios `Lambda = 2^{n^beta}` in `windows.tex` obey `K_rec >= m / d >= 1` (`4.301` in the preprint).
- Naive distance-bucketing on Paper 04 hits a `16^s` wall at `F_1 = I, B = diag(4^i)`.
- Scalar complex-`tau` continuation of `4^s` rank-`s` complex doubling hits a near-zero value of order `exp(-pi * 2^n / 8)` along the 2D semicircular continuation path on `A = eps I_2, C = diag(1/2 + delta, 1/2 - delta)`.
- Replacing Section 8.1's prime sieve with a single prime power `3^e` fails (Fourier period `phi(3^e) ~ U_Z` and only `3` mutually invertible classes mod `3^e`).
- Unboxing `m_i` in Paper 05 fails via period-`2D` aliasing (`-0.500000` at `4u = 2D`).
- Direct single-theta division `Theta_2(X^b, Y^b, t) / Theta_2(X, Y, t)` in genus 2 has a non-removable pole (`f(X, Y) = 1 - X - Y + 2 X Y` vanishes at `(2, 1/3)` while `f(8, 1/27) = -58/9`, forced by Hartogs' theorem in codimension `g >= 2`).
- Four classes of obstructions (Paper 13): `Sp_{2s}(Z)` Siegel-floor enumeration visits `N_{pts}(8, 800) = 6,951,109,153 > 16^8`, unconjugated rank-`s` `Z_\tau^2` doubling suffers `\pi`-radian sign flips whose off-diagonal resolution expands `(Z/2Z)^s -> (Z/4Z)^s` (restoring `16^s`), FWHT doubling hits large-`\tau` `(min,+)` underflow at `\tau_0 = 2^{\Theta(N)}`, real-lifted single-curve Jacobi (`N_0 = 1`) hits `(b^2 - 1)^d` recurrence growth and indefinite `Re(A)` (`det < 0`), and every non-isotrivial 1-parameter `b`-isogeny family obeys `\deg_S(j) >= \psi(b) >= b + 1` for all `b >= 2` (closing genus-`0` `X_0(2, 3, 5, 7, 13)` while `Frob_Y` vanishes to order `Y - 1` at `O`).
- Limitations of quadrature, recursion, and lattice separation (Paper 14): 4D dyadic hyperbolic-cross truncation fails at corner `(0, 0, 0, 0)` (`err = 0.666 / 0.174`), `r`-adic ball-volume pigeonhole locks contraction `\rho <= 2` (`\beta_{total}(\alpha) >= 1/2`), Mellin-Gamma / Szego rank `(4 / \pi^2) (\ln L) \ln(1/\varepsilon)` locks pure linear Gaussian windows at `\beta = 1`, Paper 04's lifted Gram matrix forms a rank-`a` petal clique (`k_0`-Schur decouples while `(u_0, k_0)` stays dense), `M_\tau = \sqrt{\cdots}` + bent `(-1)^{\alpha_u^t \alpha_k}` blocks linear adjoint contraction, and 1D petal `J_{ball}` hits the two-horn `SL_2(Z)` + APR-CL `lcm(p - 1)` wall (`340` vs `1,379` bits across `167` odd primes `<= 1,000`).

## License

Original code, figures, and manuscripts in this repository are released by Cypher Stack in collaboration with Freeman Slaughter under the [MIT License](LICENSE). The frozen baseline snapshot in `reference/base-preprint-2026-12-16/` is a verbatim reference copy of Kaiyi Zhang's December 16, 2026 preprint (`50ed6776ed8af0c3823a7fe0f94edb66f8f244a2`), whose copyright remains with its author.
