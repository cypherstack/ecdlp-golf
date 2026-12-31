# Numerical audit of a candidate damped-witness sign-recovery rule for the branch-sign step of Conj 6.1(b)

**Status:** independent numerical study, contributed as a reference + tooling. Not a verification or
refutation of the whitepaper's `Õ(2^s)` claim.

## What this is

The whitepaper's Conj 6.1(b) leaves *sign recovery* (the branch-sign step) as an open problem. This
contributor studied **a candidate rule** for that step — a top-`k` damped-witness sign rule — and
reports its measured numerical accuracy profile. The candidate rule is **proposed here for the audit**;
it is not part of the whitepaper, and nothing below should be read as a claim about the whitepaper's
correctness. The aim is to give anyone attacking the same open step a quantified starting point.

**The rule.** For
`Z_tau = sum_{x in alpha + 2Z^s} exp(-pi*tau * x^T A x) * exp(2*pi*i * x^T C x)`,
keep the `k` smallest-norm "shells" of lattice points and predict `sign(Re Z_tau)` from the truncated
sum. The question: where does the rule's 0.99-accuracy threshold lie as a function of `(s, tau)` on
well-conditioned families, and how does it move along a spectral-shape axis?

## Key findings (all reproducible from per-probe verdict artifacts)

1. **A conditional 0.99 threshold for `k=4`.** Per-`s` point-estimate brackets:
   `s=2 (0.06,0.07]`, `s=3 (0.07,0.08]`, `s=4 (0.06,0.07]`, `s=5 (0.07,0.08]`,
   `s=6 (0.06,0.065]` (endpoint Wilson intervals contain 0.99 — resolution-limited). On the regular
   pool `k=4` is 963/963 (Wilson95 lower 0.996). At the recommended `tau=0.08` the pooled `k=4`
   accuracy carries a **Wilson95 lower bound of 0.992** (1/712 errors) — a stated confidence, not a grid
   crossing — while `k=2` misses it (26/712, lower 0.947) and `k=3` is borderline (point 0.990, lower
   0.980). So **`k=4` is the smallest shell count whose confidence bound clears 0.99.**

2. **A spectral-shape axis.** Along `A = diag(1,1,1,rho)`, `tau*` rises from a plateau (0.0736 at
   rho=1; 0.0779 at rho=0.5) to 0.245 (rho=.2), 0.268 (rho=.1), 0.4 (rho=.05), 0.75 (rho=.01);
   extending to eight points, a log-linear fit `0.023 + 0.308(-log10 rho)` (RMSE 0.065) is a coarse
   trend, not a law. `kappa(A)` alone is **not** a sufficient statistic (Spearman +0.577, n=8).

3. **A rigorous evaluator for the hard regime, and the rule's true error there.** In the low-`rho` /
   truncation-limited regime, simple tail *bounds* cannot certify the sign (the bound exceeds `|Re Z|`).
   A **theta-duplication** evaluator (Elkies–Kieffer, via FLINT `acb_theta`) gives the *full, untruncated*
   sum and determines `sign(Re Z)` there: 40/40 cells at scale, cross-validated against independent
   Decimal-80 enumeration to ~1e-45, and feasible for **non-diagonal `A`** (genus-`s` multidim theta).
   Using it as ground truth, the `k=4` shell rule's measured sign agreement in that hard regime is
   **37/40 = 0.925** (≈7.5% sign error) — a rate a bound could only upper-bound, not measure.

## Methodology (brief)

Each measurement is a pre-registered probe: criterion frozen before the run, Wilson confidence bounds
for proportions, canary-validated numerical mappings (a mapping that cannot be reproduced against an
independent high-precision method is rejected), and no runtime randomness. The theta evaluator's
argument mapping is validated to ~1e-38 against brute force before use.

## Caveats

- The rule studied is a **candidate** proposed for this audit, not the whitepaper's algorithm.
- All results are **numerical**, not proofs; brackets are resolution-limited at the reported `n`.
- The ~7.5% error rate is in the **below-threshold / low-`rho`** regime; the rule is recommended for
  the well-conditioned regime (`rho >= 0.5`, `tau >= 0.08`) where it attains 0.99+.

## Tooling in this contribution

`scripts/theta_sign_recovery.py` — a standalone theta-duplication evaluator: given `A, C, tau, alpha`
it returns `sign(Re Z_tau)` with the full (untruncated) sum, handles diagonal and non-diagonal `A`, and
ships a `--selftest`. Requires `python-flint`. It is intended as a verification aid for the open
sign-recovery step.
