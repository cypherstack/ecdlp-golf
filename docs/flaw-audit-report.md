# Flaw Audit Report: Elliptic Curve Discrete Logarithms in L[1/2] Time

Status: complete.

Attribution: Prepared by Cypher Stack in collaboration with Freeman Slaughter (University of South Florida).

## Ground-Truth Pinning and Scope

- Repository: `https://github.com/kzoacn/math` at commit `50ed6776ed8af0c3823a7fe0f94edb66f8f244a2`
- Target directory: `preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026/`
- Pinned PDF: `paper.pdf`, SHA-256 `fc682a2fe65856ab5a1b4a9f66a64c9dc8ff0909346977a341f211a921a86b80`, 421,050 bytes, 37 pages (printed pages 1 through 37 match 1-based PDF pages 1 through 37)
- Integrity check: all 22 entries in `SHA256SUMS.txt` passed `sha256sum -c`
- Associated in-repo evidence audited:
  - `lean/ec-dlog-lean/` (cited by Theorem 1.1 and Section 2 `build/formal.tex`)
  - `lean/ec-dlog-sqrt12/` (cited by Section 10 `build/cost.tex` for Theorem 1.2)
  - `experiments/ec-dlog-sqrt12/` (7 Python scripts) and `experiments/ec-dlog-lean/check_examples.py`
  - `preprints/A-deterministic-subexponential-algorithm-for-elliptic-curve-discrete-logarithms-December-15-2026/`

## Executive Verdict

- **Fatal soundness flaws:** 0 found across Theorem 1.1, Theorem 1.2, `lean/ec-dlog-lean`, `lean/ec-dlog-sqrt12`, and adversarial numerical probes.
- **Major proof or complexity gaps:** 0 found.
- **Minor technical or expositional omissions:** 8 confirmed (`M1` through `M8`), all locally patchable without changing Theorem 1.1, Theorem 1.2, or the leading constant $\sqrt{12}$.
- **Experimental, pre-asymptotic, and formal-verification scope boundaries:** 3 documented (`E1` through `E3`).

## How Five Classical Prime-Field Obstructions Are Resolved

Each natural failure mode that would normally break a subexponential prime-field ECDLP proof was traced across section boundaries and verified mathematically:

1. **Prime-field $\Omega(p)$ Fourier or Frobenius degree blowup (Sections 7 and 8):**
   At a unit interpolation node $\lambda \in R = (\mathbb{Z}/M_0\mathbb{Z})[t_0]/(\widetilde f)$ with $M_0 = p^{e+1}$, the algorithm never takes a Fourier transform modulo $p$ or $M_0$. Instead, it lifts nonzero bases and cleared weights to integer polynomials $Z(X) \in \mathbb{Z}[X]$ of degree $\le D_Z = (m-1)W \le D_*$ and coefficient norm $\|Z\|_1 \le U_Z$ with bit length $\log_2 U_Z \le D_*$ (`build/arithmetic.tex` lines 7-12, pages 19-20). Reconstructing $Z(X)$ over $\mathbb{Z}$ by signed CRT requires odd auxiliary primes $\ell \le 16 T^2 \le D_*$, so $\log_2 \ell = O(\sqrt n)$ remains polynomial in $n$ even when $q = p \approx 2^n \gg Y^4$. Reduction modulo $(M_0, \widetilde f)$ occurs only after exact integer recovery.

2. **Elliptic-surface canonical height $\Theta(q^2)$ in the deformation parameter (Sections 4.3 and 5.1):**
   The algorithm does not deform $[x]P$ along a single algebraic section. Instead, `build/search.tex` lines 81-98 (pages 9-10) first applies Stange's change of variables (equations (4.5)-(4.6)) to $s = O(a + gd) = O(\sqrt n)$ shifted base-$B$ columns ($B^j e_1$ and $Y^j e_2$), absorbing all group-law dependencies among those columns into constant external factors $c_\rho^{Q_\rho(x)}$ evaluated via the rank-2 Ward recurrence in $\operatorname{poly}(n)$ bit time. Section 5.1 (`build/tate.tex` lines 5-43, page 11) then deforms the $s$ column points independently along $E_S$ without maintaining a group law for $S \neq 1$, keeping the polynomial degree in $S$ bounded by $K \le D_* Y^2$ rather than $q^2$.

3. **Degree-$Y^2$ node exponents inflating integer polynomial height (`build/lifting.tex` line 53, page 19):**
   Although the formal polynomial $\widehat H(t) \in R[t]$ has degree $< N \le Y^2 D_*$ due to large basis coefficients $e_q = O(Y^2)$ in $E(z) = \sum_q e_q P_q(z)$, specializing $t \mapsto \lambda \in R^\times$ at a scalar unit node collapses each $\lambda^{e_q}$ by binary exponentiation into two scalar units $u_q = \lambda^{e_q}$ and $u'_q = \lambda^{-e_q}$ in $R^\times$. Rewriting $\lambda^{e_q P_q(z)} = u_q^{P_q(z) + J_0} (u'_q)^{J_0}$ caps every shifted exponent at $2 J_0 \le D_*$, keeping $W \le D_*$ and $\log_2 U_Z \le D_*$ in Section 8.

4. **Lattice reduction blowup $s^{\Theta(s)} = 2^{\Theta(s \log s)}$ altering $\sqrt{12}$ (Appendix A):**
   For $s = O(\sqrt n)$ and $d \sim \sqrt{12 n / \log_2 n}$, any $2^{\Theta(s \log s)}$ factor would exceed $L_q[1/2, \sqrt{12}]$. Appendix A (`build/gaussian.tex`, pages 32-35) avoids HKZ enumeration completely. Section A.2 uses LLL with parameter $3/4$ to build Micciancio-Voulgaris Voronoi lists in $2^{O(r)} L^{O(1)}$ time. Sections A.1 and A.3 use half-translate doubling with the linear phase placed only on $x = u + v$, keeping real denominators $M_\tau \ge 1$ regardless of complex cancellation. Section A.4 eliminates the quadratic phase in the Gram matrix $G_{\epsilon \eta} = A_\epsilon \overline{A_\eta}$ via $4x^t C x - 4y^t C y = 4 u^t C v$ (bilinear in $u, v$), applies Poisson summation in $v$ to reduce each Gram entry to $2^s$ rank-$2s$ linear-phase calls with unimodular $F$ and $G = \operatorname{diag}(B, B^{-1})$, and recurses on only one child $A_*$ (largest diagonal entry) per level for polynomial depth $k \le 4 H_0$, achieving $2^{O(s)} (N + P)^{O(1)}$ time and space.

5. **Characteristic-$p$ division by zero, mod-$p$ cancellation, and modular-form poles (Sections 3, 4.2, 6, and 7):**
   Domain-level regularized multiplication quotients $C_{b,v}$ and zero-free telescoping $\Omega(v)$ (`build/nets.tex` Proposition 3.2, pages 6-7) remain regular even when intermediate terms vanish or $p \mid b_j$. Unique minimal balanced base-$B$ sphere isolation (`build/search.tex` Lemma 4.1, page 9) ensures that the decisive sphere has a single nonzero term and cannot suffer mod-$p$ cancellation (whereas non-minimal spheres can cancel mod $p$, confirmed computationally below). When Lemma 6.1 produces rational shell weights whose common denominator $D_{\rm w} = p^e D'$ is divisible by $p$, Section 7 (`build/lifting.tex`, pages 17-19) evaluates numerator and denominator representatives separately over $R = (\mathbb{Z}/p^{e+1}\mathbb{Z})[t_0]/(\widetilde f)$, interpolates in $R[t]$ using pairwise unit node differences, and divides the low power-series coefficients by $p^e$ only after interpolation.

## Confirmed Minor Mathematical and Expositional Findings

| ID | File and lines | Location and `paper.pdf` page | Issue summary | Impact |
| --- | --- | --- | --- | --- |
| `M1` | `build/shells.tex` 19, 65 | Sec. 6.1, Lemma 6.1 (pp. 14-15) | "polynomial bit length" means $(B+h)^{O(1)} = D_*$, not $n^{O(1)}$ | Expositional only |
| `M2` | `build/cost.tex` 107-114, 126-132 | Sec. 10.4, Lemma 10.4 (p. 29) | Leftward head excursion is $S_0 + (1+R_0)^{O(1)}$, not literally $S_0$ | Interface detail for `buffer_return` |
| `M3` | `build/tate.tex` 7, `build/cost.tex` 140 | Sec. 5.1 (p. 11), Sec. 10.5 (pp. 30-31) | Small-$q$ fallback omits $u_j$ availability ($q \ge 2s+3$) and $n \le 2048$ ($d > a$) | Bounded-size edge case |
| `M4` | `build/cost.tex` 108, 145 | Sec. 10.4-10.5 (pp. 29, 31) | Eq. (10.4) omits explicit lower-bound check $R_0 \ge \lceil \log_2(2+S+S_0) \rceil$ | Trivial one-line check |
| `M5` | `build/windows.tex` 20-31 | Sec. 9.1, Lemma 9.2 (p. 23) | Standalone box statement omits non-emptiness ($a_i \le b_i$) | Inherited from Thm. 9.1 |
| `M6` | `build/nets.tex` 26, 60, 102 | Sec. 3.1-3.2 (pp. 5-6), Sec. 5.1 (p. 11) | Lemma 3.1 states $O(s^2 H^2)$, while (3.8) and (5.2) use explicit constant $24$ from proof | Statement vs proof |
| `M7` | `build/search.tex` 23 | Sec. 4.1 (p. 8) | "leading monomial" should be "leading term", plus non-verticality check in Miller chain | Expositional only |
| `M8` | `build/search.tex` 9-10 | Sec. 4.1 (pp. 7-8) | Schoof algebra splitting omits idempotent solve $1_B = e_1 + e_2$ and $O$-branch | Standard detail omitted |

### Details of `M1` through `M8`

- **`M1` (Ambiguous "polynomial bit length" in Lemma 6.1):**
  - Location: `build/shells.tex` lines 19 and 65, Section 6.1, Lemma 6.1, printed/PDF pages 14-15.
  - Quote: `"The weights and a positive common denominator of polynomial bit length can be found in $(B+h)^{O(1)}$ bit operations."`
  - Analysis: The retained pivot minor has dimension at most $H_h + 1 = \Theta(h B^2)$ and entries bounded by $(1 + 2\sqrt{H_h})^{2h}$. Hadamard's inequality yields common-denominator bit length $O(h^2 B^2 \log(hB)) = (B+h)^{O(1)}$. Under equation (4.1) ($B \approx 2^{\sqrt n}$), this bit length is $2^{2\sqrt n + O(\log n)} = D_*$, not $n^{O(1)}$ (whereas "polynomial bit length" in Sections 7 through 10 means $n^{O(1)}$). Downstream proofs are unaffected because `build/lifting.tex` line 12 and `build/cost.tex` line 49 explicitly bound $\log_2 M_0 \le D_*$, and `build/arithmetic.tex` line 24 reduces weights modulo $M_0$ and then modulo $\ell \le D_*$ so inner Gaussian precision stays polynomial in $n$.
  - Patch: Write `"of bit length $(B+h)^{O(1)}$"` in Lemma 6.1 and its proof.

- **`M2` (Left-side buffer overhang in Lemma 10.4 vs `LocalTape.buffer_return`):**
  - Location: `build/cost.tex` lines 107-114 and 126-132, Section 10.4, Lemma 10.4, printed/PDF page 29, cross-checked against `lean/ec-dlog-sqrt12/LocalTape.lean`.
  - Quote: `"Local arithmetic on short inputs can use a separate, reusable polynomial-size buffer growing away from the origin. Its cost is absorbed in the same polynomial factor."`
  - Analysis: Lemma 10.4 bounds live local data by $S_0$ bits, while its proof places a travelling short buffer of $O(R_0)$ bits plus a reusable arithmetic track of $(1+R_0)^{O(1)}$ bits extending left of the origin ($x \le 0$). Thus the leftward head excursion is $S_0 + (1+R_0)^{O(1)} \le D_*$ rather than literally $S_0$. Confinement to $x \le 0$ (`LocalTape.left_return`), the transition bound (10.3), and the $D_*$ bound still hold, while instantiating `LocalTape.buffer_return` needs window width at least $S_0 + (1+R_0)^{O(1)}$.
  - Patch: State explicitly that total leftward excursion including working buffers is at most $S_0 + (1+R_0)^{O(1)}$.

- **`M3` (Incomplete bounded-size fallback enumeration in Section 10.5):**
  - Location: `build/tate.tex` line 7 (Section 5.1, printed/PDF page 11) and `build/cost.tex` line 140 (Section 10.5, printed/PDF pages 30-31).
  - Quote (`tate.tex:7`): `"Choose $u_j\in k^\times$ different from $\pm1$ and pairwise distinct up to inversion. Only $O(s)$ exclusions are needed."`
  - Quote (`cost.tex:140`): `"If the prescribed shifts or distinct residues are unavailable, compute the answer by consecutive multiples until the first return. For the shifts there are $O(a)$ exclusions and the base has passed the small-order test. For the nodes the required number is $2^{o(n)}<q-1$ eventually."`
  - Analysis: Selecting $s$ elements $u_j \in k^\times \setminus \{\pm 1\}$ distinct up to inversion requires $q \ge 2s + 2$ ($p=2$) or $q \ge 2s + 3$ (odd $p$), which is omitted from Section 10.5's explicit fallback checklist. Also, for $n \le 2048$ ($\lceil \log_2 n \rceil < 12$), $d > a$ gives $g = 1$ and $s = O(d)$ rather than $O(a)$. Both hold automatically for all sufficiently large $n$, so the fallback still covers only bounded input sizes.
  - Patch: Include the $u_j$ exclusion count and note $d \le a$ for $n > 2048$ in Section 10.5.

- **`M4` (Unstated lower-bound check on $R_0$ in Section 10.5):**
  - Location: `build/cost.tex` lines 108 and 145, Sections 10.4-10.5, printed/PDF pages 29 and 31.
  - Quote (`cost.tex:108`): `"Let $R_0$ bound the length of a short record and assume $R_0\ge\lceil\log_2(2+S+S_0)\rceil$."`
  - Quote (`cost.tex:145`): `"$G\le\SM Y^8$, $S\le\SM Y^2$, $R_0\le\SM$"`
  - Analysis: Equation (10.4) verifies only $R_0 \le D_*$ without noting that $\lceil \log_2(2 + S + S_0) \rceil = O(X_n) \le D_*$ allows taking $R_0 = \max(\text{max record length}, \lceil \log_2(2+S+S_0) \rceil) \le D_*$.
  - Patch: Add one sentence verifying both inequalities on $R_0$ after (10.4).

- **`M5` (Empty box intervals not explicitly excluded in standalone Lemma 9.2):**
  - Location: `build/windows.tex` lines 20-31, Section 9.1, Lemma 9.2, printed/PDF page 23.
  - Quote: `"Let $x\in\Z^m$ range over a box with integer half-open endpoints of absolute value at most $B_0=n^{O(1)}$, $B_0\ge1$. ... write each interval as a difference of translates of $H(y)=\ind_{y\ge0}$."`
  - Analysis: If $a_i > b_i$, then $H(x_i - a_i) - H(x_i - b_i)$ equals $-\mathbf{1}_{[b_i, a_i)}(x_i)$ rather than $0$. Theorem 9.1 (`windows.tex` line 4) discards empty terms up front and all Section 9.4 calls (`[-J, J)` and `[0, P')`) are nonempty, so no theorem is affected.
  - Patch: State $a_i < b_i$ (or nonempty intervals) in Lemma 9.2.

- **`M6` (Explicit constant `24` used outside Lemma 3.1 omitted from its statement):**
  - Location: `build/nets.tex` lines 26, 60, and 102 (Sections 3.1-3.2, printed/PDF pages 5-6) and `build/tate.tex` line 34 (Section 5.1, printed/PDF page 11).
  - Quote (`nets.tex:26`): `"If $\|v\|_1\le H$ for an integer $H\ge1$, then $D^{H^2}W_v\in\cA$ and its weighted degree is $O(s^2H^2)$."`
  - Analysis: Equations (3.8) and (5.2) rely quantitatively on the explicit constant $24 s^2 H^2$ established inside the proof at `nets.tex` line 60 (independent verification gives $21 s^2 H^2 \le 24 s^2 H^2$ and confirms the constant $30$ in (3.8)).
  - Patch: Replace `$O(s^2H^2)$` with `at most $24s^2H^2$` in the statement of Lemma 3.1.

- **`M7` ("Leading monomial" wording and non-verticality check in Semaev-Miller chain):**
  - Location: `build/search.tex` line 23, Section 4.1, printed/PDF page 8.
  - Quote: `"In Miller's addition chain [15, Algorithm 1] for the divisor $j[R]-[jR]-(j-1)[O]$, record the linear coefficient after factoring out the leading monomial of each function in $w$."`
  - Analysis: Normalizing to $1 + c_1 w + O(w^2)$ requires factoring out the leading term $u w^d$ (including its scalar coefficient $u \in k^\times$). Because the chord $y - y_1 - \lambda(x - x_1)$ and vertical $x - x_3$ are already monic in $w^{-1}$, the stated slope rule $-\lambda$ and vertical rule $0$ are exact. The text also omits the one-line check that in a binary chain for odd $p > 3$, intermediate doublings ($2j < p$) and additions ($2 \le j \le p-3$) are non-vertical before the final $(p-1) \to p$ step.
  - Patch: Write `"leading term"` and note intermediate non-verticality.

- **`M8` (Compressed idempotent extraction and $O$-branch in Schoof splitting):**
  - Location: `build/search.tex` lines 9-10, Section 4.1, printed/PDF pages 7-8.
  - Quote: `"If a denominator or equality test separates components, split by the kernel and image of multiplication by the element in question. Over the product of fields these are complementary ideals. Their dimensions add, and linear algebra suffices."`
  - Analysis: Computing arithmetic in the split factor algebras $B = \ker(\mu_a) \oplus \operatorname{im}(\mu_a)$ also requires solving $1_B = e_1 + e_2$ by linear algebra for the factor identities and tracking components where $\pi^2 R + [q]R = O$ (matching $j \equiv 0 \pmod \ell$). Both are deterministic polynomial-time steps.
  - Patch: Add two sentences noting idempotent extraction and the $O$-component case.

## Experimental, Pre-Asymptotic, and Formal Verification Boundaries

### `E1`: Experiment Suite Coverage vs Adversarial Red-Team Results

All 8 scripts in the repository (`experiments/ec-dlog-sqrt12/check_{cones,gaussian,lift,locality,net,spheres,tate}.py` and `experiments/ec-dlog-lean/check_examples.py`) exited with code `0` and reproduced their committed transcripts. However, the repository scripts leave major coverage gaps:

- None implements an end-to-end ECDLP solver or tests $p > Y^4$.
- `check_net.py` tests prime fields only, $b \in \{1, 3, 5\}$, and Proposition 3.2 only on the single $\mathbb{F}_{13}$ example.
- `check_tate.py` starts on an already-Tate curve mod $t^8$, skipping the Section 5.1-5.2 nodal deformation $E_S$, implicit solver, and branch projection completely.
- `check_cones.py` tests a single quotient only (never $h_1 \ge 2$ quotients sharing level weights and top ball).
- `check_lift.py` and `check_locality.py` hardcode weights instead of running Lemma 6.1, test only $p = 3$, omit negative off-support $t$-exponents $E(z) < 0$, and replace Section 8-9 Gaussian sums with brute-force grid enumeration.
- `check_gaussian.py` is strictly 1D (never tests $s \ge 2$ lattices, LLL/Voronoi CVP, doubling precision recursion, or Section 9 extrapolations).

Five new adversarial Python scripts were executed (all bounded to single-threaded execution, all exiting `0` on the final verified runs) to close those test gaps:

1. **Characteristics 2 and 3, anomalous curves, non-cyclic groups, and $p \mid b_j$:** Verified confluent determinants (3.2) and division-polynomial recurrences through $b = 11$ on 10 nonsingular ordinary and supersingular curves over $\mathbb{F}_8, \mathbb{F}_{16}, \mathbb{F}_9, \mathbb{F}_{27}, \mathbb{F}_5, \mathbb{F}_7$ (nonzero $a_1, a_2, a_3$), non-cyclic $E(\mathbb{F}_{13}) \cong \mathbb{Z}/3\mathbb{Z} \times \mathbb{Z}/3\mathbb{Z}$ with $Q \notin \langle P \rangle$, char-3 chain $[0, 1, 4, 7]$ over $\mathbb{F}_9$ with $p \mid b_j$ and intermediate zeros, and exact recovery of all $p$ discrete logarithms via Semaev-Miller on anomalous prime curves for $p \in \{5, 7, 11, 13, 17, 101\}$ plus the $5$-torsion subgroup of $E(\mathbb{F}_{25})$. Confirmed that the rank-2 recurrence (`search.tex` line 96) self-loops at $(\pm 3, 0)$ and $(\pm 4, 0)$ if the base cutoff is below $4$, matching line 98 ("within distance four").
2. **Mod-$p$ sphere cancellation vs minimal-sphere isolation:** Constructed an explicit non-minimal sphere cancellation on $y^2 = x^3 + x + 1$ over $\mathbb{F}_{13}$ ($\ord(P) = 9$, $C = 0$, $B = 3$, $k_0 = 3$, $J = 13$): six nonzero gate terms sum to $52 \equiv 0 \pmod{13}$. Confirmed that minimal balanced spheres isolate $r = 9$ cleanly across all centers $C \in [6, 12]$.
3. **Full Section 5.1-5.2 deformation, Lemma 6.1 solver, multi-quotient pairing, and char-2 lifting:** Implemented the full $E_S \to \text{Tate} \to G(S)$ branch projection through $S^{28}$ on char-2 and char-3 ordinary and supersingular curves ($\mathbb{F}_8, \mathbb{F}_9$), implemented the exact Lemma 6.1 solver for $B \in \{5, 17, 37, 65\}$, verified two-quotient ($b_1 = 3, b_2 = 5$) zero-slice reflection with parity substitution and shared level weights (41,046 paired terms cancelled, 2,415 nonzero monomials exact), verified proper $Z(0) = 1$ with $p \mid b$ simultaneously ($p=3, b=3$ and $p=5, b=5$), and verified char-2 lifting over $(\mathbb{Z}/4\mathbb{Z})[u]/(f_8)$ with $D_{\rm w} = 2$ and 40 negative off-support $t$-exponents across 170 unit nodes.
4. **Large-prime CRT, Section 9 extrapolations, and 2D Appendix A lattice sums:** Verified end-to-end Section 8 CRT and damped congruence recovery for $p = 1{,}000{,}003 > Y^4 = 625$ using 39 auxiliary primes ($\ell_{\max} = 179 \ll p$, damped error $2.236 \times 10^{-91}$), Lemma 9.2 2D short-box step ($W = 8, T = 5$, 289 lattice points exact), smoothed dyadic telescoping (error $9.497 \times 10^{-90}$), half-integer grid (error $3.094 \times 10^{-151}$), $\epsilon$-extrapolation ($l_0 = 120$: fails at 500-bit precision with error $8.457 \times 10^{187}$, succeeds at paper's $P = 16 l_0 \approx 1920$-bit precision with error $4.710 \times 10^{-46}$, weight sum $2^{1129.0} < 2^{1200}$), $t$-extrapolation (error $2.396 \times 10^{-62}$), 2D ill-conditioned ($\kappa \approx 39$) Gram-Poisson single-column reconstruction (error $1.405 \times 10^{-26}$), 1D zero-test branch, and 2D skewed-lattice doubling with 5 tied global translates (error $1.301 \times 10^{-88}$, also confirming that non-global parity classes can have multiple tied closest vectors while global minimizers remain unique per parity class as claimed in `gaussian.tex` line 40).

### `E2`: Pre-Asymptotic Regime and Practical Crossover

Quantitative parameter evaluation of equation (4.1) and Section 7-10 bounds confirms that Theorem 1.2 is strictly asymptotic:

| $n$ | $a$ | $d$ | $g$ | $\log_2 Y$ | $X_n$ | Normalized $\max(\frac{10}{\alpha}, \frac{6}{\alpha} + \frac{\alpha}{2})$ | $\log_2 N_{\text{nodes}}$ | $\log_2 N_f$ |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 256 | 16 | 20 | 1 | 16.0 | 45.3 | 3.8891 | 270.9 | 412.3 |
| 4096 | 64 | 64 | 1 | 64.0 | 221.7 | 3.4641 | 696.7 | 1046.3 |
| 8192 | 91 | 87 | 2 | 184.0 | 326.3 | 5.6383 | N/A | N/A |
| 65536 | 256 | 222 | 2 | 512.0 | 1024.0 | 5.0000 | N/A | N/A |

- At 256-bit cryptographic sizes ($n = 256$, $q \approx 2^{253}$), the required interpolation node count $N \approx 2^{270.9}$ exceeds $q - 1$, forcing the Section 10.5 brute-force fallback. Even ignoring $D_* = 2^{O(\sqrt n)}$ factors, the bare leading term $\exp(\sqrt{12}\sqrt{\ln q \ln \ln q})$ is $2^{151.50}$ at 256 bits (vs Pollard's rho $2^{128.0}$) and crosses below $q^{1/2}$ only above $\log_2 q \approx 387.29$ bits.
- Because $g = \lceil a/d \rceil$ jumps from $1$ to $2$ at $n = 8192$, the pre-asymptotic normalized exponent rises to $5.6383$ at $n = 8192$ and remains $5.0000$ at $n = 65536$, converging slowly at rate $O(1/\sqrt{\log_2 n})$ toward $\sqrt{12} \approx 3.4641$.

### `E3`: Formal Verification Trust Boundaries

- **Theorem 1.1 (`lean/ec-dlog-lean/`):** Source and log inspection found zero specification loopholes, zero `sorry`, and zero non-standard axioms. `Specification.lean` (98 lines) and `PrimaryInput.lean` trace directly to Mathlib `ZMod`, `Polynomial`, `WeierstrassCurve.Affine.Point` (`AddCommGroup` `nsmul`), `Turing.TM0.Machine`, `Real.log`/`sqrt`/`exp`, and `Filter.Tendsto`, with `Coverage.lean` proving `all_finite_fields` for every finite field (including prime fields $\mathbb{F}_p$). Committed checker logs record acceptance by `Lean 4.30.0-rc2`, `nanoda` (81,087 declarations), and `con-leche` (78,373 declarations) with axioms `{propext, Classical.choice, Quot.sound}`. Because this audit ran read-only without building `Lean 4.30.0-rc2` locally, independent binary confirmation requires executing `certified/check.py --fresh` and the external export checkers directly on the pinned toolchain (`4.30.0-rc2`, Mathlib `5450b53e5ddc75d46418fabb605edbf36bd0beb6`).
- **Theorem 1.2 (`lean/ec-dlog-sqrt12/`):** `LocalTape.lean`, `RateSqrtTwelve.lean`, and `AgainstV1.lean` are mathematically clean and definitionally compatible with `ECSolve.Specification`, but they verify only conditional implications assuming the confinement and `Schedule` cost hypotheses proved in prose in Section 10 (disclosed accurately in `cost.tex` line 177 and `lean/ec-dlog-sqrt12/README.md`).
