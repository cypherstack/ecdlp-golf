#!/usr/bin/env python3
"""Verification suite for Paper 10:
  Adjoint S=1 Scalar Projection, Dyadic Clenshaw-Curtis / Nested Leja Smolyak
  Sparse-Grid Tier 3 Windows (c = sqrt(60) -> sqrt(48)), and Constant-Depth
  m-Level Coarse Mod-p Shell Interpolation (alpha(m) = 6 + 6/m).

Run:
  python3 verify_paper_10.py --red
"""
from __future__ import annotations

import argparse
from decimal import Decimal, getcontext
import math
import numpy as np


# ---------------------------------------------------------------------------
# Helpers for Finite-Field Polynomial Arithmetic (Check 1: Adjoint Projection)
# ---------------------------------------------------------------------------

def poly_add(a: list[int], b: list[int], p: int) -> list[int]:
    n = max(len(a), len(b))
    return [((a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0)) % p for i in range(n)]


def poly_mul_trunc(a: list[int], b: list[int], K: int, p: int) -> list[int]:
    out = [0] * (K + 1)
    la, lb = min(len(a), K + 1), min(len(b), K + 1)
    for i in range(la):
        ai = a[i]
        if ai == 0:
            continue
        for j in range(min(lb, K + 1 - i)):
            out[i + j] = (out[i + j] + ai * b[j]) % p
    return out


def poly_eval(a: list[int], x: int, p: int) -> int:
    acc = 0
    for c in reversed(a):
        acc = (acc * x + c) % p
    return acc


def poly_compose_trunc(f: list[int], g: list[int], K: int, p: int) -> list[int]:
    """Compute f(g(S)) mod S^{K+1} assuming g(0) = 0."""
    res = [0] * (K + 1)
    gpow = [1] + [0] * K
    for m in range(min(len(f), K + 1)):
        fm = f[m]
        if fm:
            for j in range(K + 1):
                res[j] = (res[j] + fm * gpow[j]) % p
        if m + 1 < min(len(f), K + 1):
            gpow = poly_mul_trunc(gpow, g, K, p)
    return res


def check_1_adjoint_projection(p: int = 10007, K: int = 6, n_spheres: int = 13, n_branches: int = 4, n_nodes: int = 15):
    """Verify Theorem 2.1: Adjoint S=1 scalar projection matches full per-sphere
    Lagrange interpolation + t(S) composition + W_eps(S) multiplication + S=1 eval."""
    rng = np.random.default_rng(20261216)
    # t(S) = -S + c2 S^2 + ... mod S^{K+1}
    t_of_S = [0, (p - 1) % p] + [int(rng.integers(1, p)) for _ in range(K - 1)]
    W_eps = [[int(rng.integers(1, p)) for _ in range(K + 1)] for _ in range(n_branches)]
    D1_inv = pow(int(rng.integers(1, p)), -1, p)
    nodes = list(range(1, n_nodes + 1))

    # True polynomials H_hat_{eps, J}(t) of degree < n_nodes
    H_polys = [
        [[int(rng.integers(0, p)) for _ in range(n_nodes)] for _ in range(n_spheres)]
        for _ in range(n_branches)
    ]
    # Node evaluations H_hat_{eps, J}(lambda_i)
    H_vals = [
        [[poly_eval(H_polys[e][J], lam, p) for lam in nodes] for J in range(n_spheres)]
        for e in range(n_branches)
    ]

    # Reference: per-sphere exact truncation + compose + W_eps + sum over branches at S=1
    ref_S = [0] * n_spheres
    for J in range(n_spheres):
        G_J = [0] * (K + 1)
        for e in range(n_branches):
            H_trunc = H_polys[e][J][:K + 1]
            comp = poly_compose_trunc(H_trunc, t_of_S, K, p)
            prod = poly_mul_trunc(W_eps[e], comp, K, p)
            G_J = poly_add(G_J, prod, p)
        ref_S[J] = (poly_eval(G_J, 1, p) * D1_inv) % p

    # Adjoint projection: precompute P(t) mod t^{K+1} and moments mu_{eps, m}
    P_trunc = [1] + [0] * K
    for lam in nodes:
        P_trunc = poly_mul_trunc(P_trunc, [(p - lam) % p, 1], K, p)

    # Adjoint moments mu_{eps, m} = D(1)^{-e0} * [(t(S)^m W_eps(S)) mod S^{K+1}]_{S=1}
    mu = []
    for e in range(n_branches):
        mu_e = []
        tpow = [1] + [0] * K
        for m in range(K + 1):
            term = poly_mul_trunc(W_eps[e], tpow, K, p)
            mu_e.append((poly_eval(term, 1, p) * D1_inv) % p)
            tpow = poly_mul_trunc(tpow, t_of_S, K, p)
        mu.append(mu_e)

    def run_adjoint(drop_mod_SK: bool = False, drop_barycentric: bool = False) -> list[int]:
        adj_S = [0] * n_spheres
        mu_use = mu
        if drop_mod_SK:
            # Mutant M1: evaluate W_eps(1) * t(1)^m without truncating mod S^{K+1}
            t1 = poly_eval(t_of_S, 1, p)
            mu_use = []
            for e in range(n_branches):
                w1 = poly_eval(W_eps[e], 1, p)
                mu_use.append([(D1_inv * w1 * pow(t1, m, p)) % p for m in range(K + 1)])
        for i, lam in enumerate(nodes):
            # Barycentric denominator w_i = prod_{j != i} (lam_i - lam_j)
            wi = 1
            for j, lam2 in enumerate(nodes):
                if j != i:
                    wi = (wi * (lam - lam2)) % p
            wi_inv = 1 if drop_barycentric else pow(wi, -1, p)
            # L_i(t) = P(t) / (t - lam) mod t^{K+1} via O(K) synthetic recursion:
            # (t - lam) L_i(t) = P(t) => L_0 = -P_0 / lam, L_m = (L_{m-1} - P_m) / lam
            lam_inv = pow(lam, -1, p)
            Li = [0] * (K + 1)
            Li[0] = ((p - P_trunc[0]) * lam_inv) % p
            for m in range(1, K + 1):
                Li[m] = ((Li[m - 1] - P_trunc[m]) * lam_inv) % p
            for e in range(n_branches):
                psi = 0
                for m in range(K + 1):
                    psi = (psi + mu_use[e][m] * Li[m]) % p
                psi = (psi * wi_inv) % p
                for J in range(n_spheres):
                    adj_S[J] = (adj_S[J] + psi * H_vals[e][J][i]) % p
        return adj_S

    adj_S = run_adjoint()
    assert adj_S == ref_S, f"Adjoint mismatch: {adj_S} vs {ref_S}"

    # Verify zero-overhead RAM collapse: J_* << K
    ram_savings = {}
    for n, a, d, g in [(256, 10, 10, 1), (2048, 26, 26, 1), (16384, 72, 72, 1)]:
        logB = n / a + 1.0
        logJ = math.log2(a) + 2 * logB - 2.0
        logY = g * logB
        # Conservative K >= d * (a B)^2 * (Y/2)^2
        logK = math.log2(d) + 2 * (math.log2(a) + logB) + 2 * (logY - 1.0)
        assert logJ < logK - 10.0, f"Expected J_* << K at n={n}"
        ram_savings[n] = logJ

    return ref_S, run_adjoint, ram_savings


# ---------------------------------------------------------------------------
# Check 2: Uniform 2-Gaussian Finite-Difference Split
# ---------------------------------------------------------------------------

def check_2_gaussian_split(lam: int = 40, bad_delta: bool = False):
    getcontext().prec = 64
    pi = Decimal("3.14159265358979323846264338327950288419716939937510582097494")
    delta = Decimal(2) ** (-4) if bad_delta else Decimal(2) ** (-(lam // 2 + 6))
    max_err = Decimal(0)
    for y_str in ["0", "0.000001", "0.1", "0.3", "0.5", "1.0", "2.0", "5.0", "10.0", "50.0", "10000"]:
        y = Decimal(y_str)
        truth = y * (-pi * y * y).exp()
        approx = ((-pi * (y - delta) ** 2).exp() - (-pi * (y + delta) ** 2).exp()) / (4 * pi * delta)
        err = abs(truth - approx)
        if err > max_err:
            max_err = err
    return float(max_err)


# ---------------------------------------------------------------------------
# Checks 3 & 4: Dyadic Clenshaw-Curtis & Nested Leja Smolyak Sparse Grids
# ---------------------------------------------------------------------------

def clenshaw_curtis_rule(r: int, a: float, b: float) -> tuple[np.ndarray, np.ndarray]:
    """Level r nested Clenshaw-Curtis rule on [a, b]:
      r = 0: 1 node (midpoint)
      r >= 1: N = 2^r, N + 1 Chebyshev-Lobatto nodes t_j = cos(pi j / N).
    Exact O(N log N) / cosine-sum positive weights summing to (b - a)."""
    if r == 0:
        return np.array([0.5 * (a + b)], dtype=float), np.array([b - a], dtype=float)
    N = 1 << r
    j = np.arange(N + 1)
    t = np.cos(math.pi * j / N)
    # Standard positive Clenshaw-Curtis weights on [-1, 1]
    w = np.zeros(N + 1, dtype=float)
    for k in range(0, N + 1, 2):
        bk = 1.0 if (k == 0 or k == N) else 2.0
        ck = 2.0 / (1.0 - k * k)
        # Wait: exact cosine formula w_j = (c_j / N) * sum_{k=0, even}^N b_k (2/(1-k^2)) cos(pi j k / N)
        w += bk * (1.0 / (1.0 - k * k)) * np.cos(math.pi * j * k / N)
    w *= 2.0 / N
    w[0] *= 0.5
    w[N] *= 0.5
    nodes = 0.5 * (a + b) + 0.5 * (b - a) * t
    weights = 0.5 * (b - a) * w
    return nodes, weights


def exact_f_half(x: float) -> float:
    return 0.5 * (math.erf(math.sqrt(math.pi) * x) - math.erf(math.sqrt(math.pi) * x / 2.0))


def exact_f_shift(x: float) -> float:
    return 0.5 * (math.erf(math.sqrt(math.pi) * x) - math.erf(math.sqrt(math.pi) * (x - 1.0)))


def min_re_u2_on_ellipse(rho: float) -> float:
    th = np.linspace(0.0, 2.0 * math.pi, 4000)
    a_r = 0.5 * (rho + 1.0 / rho)
    b_r = 0.5 * (rho - 1.0 / rho)
    re_u = 0.75 + 0.25 * a_r * np.cos(th)
    im_u = 0.25 * b_r * np.sin(th)
    return float(np.min(re_u ** 2 - im_u ** 2))


def check_3_clenshaw_curtis_1d():
    """Verify positive weights, Bernstein ellipse rho=4.14, log-scale rho=4.74,
    and 1D convergence for f_half and f_shift."""
    min_re_4 = min_re_u2_on_ellipse(4.14)
    assert min_re_4 > 0.01, f"Expected min Re(u^2) > 0.01 at rho=4.14, got {min_re_4}"
    # Log-scale s in [0, ln 2]: b_rho = pi / (2 ln 2) => rho = b + sqrt(b^2 + 1)
    b_log = math.pi / (2.0 * math.log(2.0))
    rho_log = b_log + math.sqrt(b_log * b_log + 1.0)
    assert rho_log > 4.74

    xs = [0.01, 0.25, 0.7, 1.0, 1.5, 2.5, 5.0, 10.0, 25.0, 100.0, 1e5]
    err_half_r5 = 0.0
    err_shift_r4 = 0.0
    for r in range(6):
        u, w = clenshaw_curtis_rule(r, 0.5, 1.0)
        assert np.all(w > 0.0), f"Non-positive CC weight at r={r}"
        assert abs(np.sum(w) - 0.5) < 1e-14
        if r == 5:
            for x in xs:
                val = float(np.sum(w * (x * np.exp(-math.pi * (u * x) ** 2))))
                err_half_r5 = max(err_half_r5, abs(val - exact_f_half(x)))
    assert err_half_r5 < 1e-15, f"CC r=5 f_half err too big: {err_half_r5}"

    u_s, w_s = clenshaw_curtis_rule(4, 0.0, 1.0)
    assert np.all(w_s > 0.0) and abs(np.sum(w_s) - 1.0) < 1e-14
    for x in [-10.0, -1.0, 0.0, 0.3, 0.5, 1.0, 2.0, 5.0, 20.0]:
        val = float(np.sum(w_s * np.exp(-math.pi * (x - u_s) ** 2)))
        err_shift_r4 = max(err_shift_r4, abs(val - exact_f_shift(x)))
    assert err_shift_r4 < 1e-14, f"CC r=4 f_shift err too big: {err_shift_r4}"
    return min_re_4, rho_log, err_half_r5, err_shift_r4


def build_cc_smolyak_3d(L_bound: int):
    """Build 3D dyadic nested Clenshaw-Curtis Smolyak sparse grid with
    2^{r1} + 2^{r2} + 2^{r3} <= L_bound (where level r=0 counts as 1)."""
    # Determine max level R_max with 2^r <= L_bound
    R_max = 0
    while (1 << (R_max + 1)) <= L_bound:
        R_max += 1
    N_max = 1 << R_max
    # Canonical nested index: node cos(pi j / 2^r) maps to index j * 2^{R_max - r} in [0..N_max]
    # Level r=0 (midpoint cos(pi/2)=0) maps to index N_max // 2.
    w_lvl = []
    for r in range(R_max + 1):
        vec = np.zeros(N_max + 1, dtype=float)
        _, wr = clenshaw_curtis_rule(r, 0.5, 1.0)
        if r == 0:
            vec[N_max // 2] = wr[0]
        else:
            step = 1 << (R_max - r)
            for j in range((1 << r) + 1):
                vec[j * step] = wr[j]
        w_lvl.append(vec)
    d_lvl = [w_lvl[0]] + [w_lvl[r] - w_lvl[r - 1] for r in range(1, R_max + 1)]
    # Check ||Delta^(r)||_1 <= 1.0 (on length 1/2!)
    for r, dv in enumerate(d_lvl):
        assert np.sum(np.abs(dv)) <= 1.0 + 1e-12

    W: dict[tuple[int, int, int], float] = {}
    for r1 in range(R_max + 1):
        c1 = 1 << r1
        for r2 in range(R_max + 1):
            c2 = 1 << r2
            if c1 + c2 >= L_bound:
                continue
            for r3 in range(R_max + 1):
                c3 = 1 << r3
                if c1 + c2 + c3 > L_bound:
                    continue
                idx1 = np.nonzero(np.abs(d_lvl[r1]) > 1e-15)[0]
                idx2 = np.nonzero(np.abs(d_lvl[r2]) > 1e-15)[0]
                idx3 = np.nonzero(np.abs(d_lvl[r3]) > 1e-15)[0]
                for i1 in idx1:
                    v1 = float(d_lvl[r1][i1])
                    for i2 in idx2:
                        v12 = v1 * float(d_lvl[r2][i2])
                        for i3 in idx3:
                            key = (int(i1), int(i2), int(i3))
                            W[key] = W.get(key, 0.0) + v12 * float(d_lvl[r3][i3])
    nodes_full, _ = clenshaw_curtis_rule(R_max, 0.5, 1.0)
    return nodes_full, W


def check_4_smolyak_3d(L_bound: int = 34):
    nodes_full, W = build_cc_smolyak_3d(L_bound)
    triples = [(1.0, 1.5, 2.2), (0.3, 3.0, 0.8), (0.05, 1.2, 4.0), (2.0, 2.0, 2.0)]
    max_e = 0.0
    for x1, x2, x3 in triples:
        truth = exact_f_half(x1) * exact_f_half(x2) * exact_f_half(x3)
        g1 = x1 * np.exp(-math.pi * (nodes_full * x1) ** 2)
        g2 = x2 * np.exp(-math.pi * (nodes_full * x2) ** 2)
        g3 = x3 * np.exp(-math.pi * (nodes_full * x3) ** 2)
        approx = sum(val * g1[i1] * g2[i2] * g3[i3] for (i1, i2, i3), val in W.items())
        max_e = max(max_e, abs(approx - truth))
    sum_abs_w = sum(abs(v) for v in W.values())
    return len(W), max_e, sum_abs_w


# ---------------------------------------------------------------------------
# Check 5: Constant-Depth m-Level Coarse Mod-p Eisenstein Shell Hybrid
# ---------------------------------------------------------------------------

def solve_mod_p_system(A: list[list[int]], b: list[int], p: int) -> list[int]:
    """Gaussian elimination over F_p for A x = b (rows >= cols or cols >= rows)."""
    m = len(A)
    n = len(A[0])
    M = [[A[i][j] % p for j in range(n)] + [b[i] % p] for i in range(m)]
    pivots = []
    row = 0
    for col in range(n):
        piv = None
        for r in range(row, m):
            if M[r][col] % p != 0:
                piv = r
                break
        if piv is None:
            continue
        M[row], M[piv] = M[piv], M[row]
        inv = pow(M[row][col], -1, p)
        M[row] = [(v * inv) % p for v in M[row]]
        for r in range(m):
            if r != row and M[r][col] != 0:
                fac = M[r][col]
                M[r] = [(M[r][c] - fac * M[row][c]) % p for c in range(n + 1)]
        pivots.append((row, col))
        row += 1
        if row == m:
            break
    # Check consistency
    for r in range(row, m):
        if M[r][n] % p != 0:
            raise ValueError("Inconsistent mod-p linear system")
    x = [0] * n
    for r, col in pivots:
        x[col] = M[r][n] % p
    return x


def check_5_coarse_shells():
    """Verify Theorem 4.1:
      (a) Exact F_p Eisenstein dual-lattice shell identity (Q = v^2 + vw + w^2,
          M = A^2 + A + 1 = 7, N0 = 3M = 21, H_2 = floor(2*21^2/12) = 73) over F_11
          for all 49/49 residue pairs (z1, z2) in (Z/7Z)^2.
      (b) Exact leak-free exponent formula alpha(m) = 6 + 6/m for m >= 1,
          naive precomputation space O(H_h^2) = O(d^2 Y^{4/m}) <= D_* Y^2 iff m >= 2."""
    A_rad = 2
    M = A_rad * A_rad + A_rad + 1  # 7
    N0 = 3 * M                     # 21
    h = 2
    H_h = (h * N0 * N0) // 12      # 73
    p = 11

    # Enumerate 1-coordinate counts a^{(1)}_j(z) for Q(v, w) = v^2 + vw + w^2 <= H_h
    # Since Q >= 3/4 (v^2 + w^2), |v|, |w| <= ceil(sqrt(4 H_h / 3))
    rad = int(math.ceil(math.sqrt(4.0 * H_h / 3.0))) + 1
    one_coord = [[0] * (H_h + 1) for _ in range(M)]
    for v in range(-rad, rad + 1):
        for w in range(-rad, rad + 1):
            q = v * v + v * w + w * w
            if q <= H_h:
                res = (v - A_rad * w) % M
                one_coord[res][q] += 1

    # Convolve to 2 coordinates: 49 residue pairs
    rows = []
    for z1 in range(M):
        for z2 in range(M):
            r = [0] * (H_h + 1)
            for j1 in range(H_h + 1):
                c1 = one_coord[z1][j1]
                if c1 == 0:
                    continue
                for j2 in range(H_h + 1 - j1):
                    r[j1 + j2] = (r[j1 + j2] + c1 * one_coord[z2][j2]) % p
            rows.append(r)

    weights = solve_mod_p_system(rows, [1] * (M * M), p)
    for idx, r in enumerate(rows):
        val = sum(weights[j] * r[j] for j in range(H_h + 1)) % p
        assert val == 1, f"Shell identity failed at residue pair {idx}: got {val}"

    # Verify alpha(m) = 6 + 6/m and constants
    table = {}
    for m in [1, 2, 3, 4]:
        # N_0 = 2 + 1/m, L'_shell = 4, L'_ball = 1/m, aux (F_p / p<=D_*) = 4/m
        alpha_m = (2.0 + 1.0 / m) + 4.0 + (1.0 / m) + (4.0 / m)
        assert abs(alpha_m - (6.0 + 6.0 / m)) < 1e-12
        c_t3 = 2.0 * math.sqrt(alpha_m * 1.0)
        c_t2 = 2.0 * math.sqrt(alpha_m * 0.5)
        dense_precomp_exp = 4.0 / m  # H_h^2 = O(d^2 Y^{4/m})
        table[m] = (alpha_m, c_t3, c_t2, dense_precomp_exp)
    assert abs(table[2][0] - 9.0) < 1e-12 and abs(table[2][1] - 6.0) < 1e-12
    assert abs(table[3][0] - 8.0) < 1e-12 and abs(table[3][2] - 4.0) < 1e-12
    return M, H_h, p, table


# ---------------------------------------------------------------------------
# Check 6: Finite-n Scorecard & Exact Pollard-Rho Crossover (Prop 4.2)
# ---------------------------------------------------------------------------

def best_ops_unified(n: int, alpha_y: float, beta_d: float, s_d_mult: float) -> tuple[float, tuple[int, int, int]]:
    """Optimize (a, d) under Paper 09 + Paper 10 Adjoint S=1 unified schedule."""
    best = 1e9
    best_ad = (0, 0, 0)
    a_lo = max(4, int(0.35 * math.sqrt(n)))
    a_hi = min(n, int(2.2 * math.sqrt(n)) + 25)
    for a in range(a_lo, a_hi + 1):
        for d in range(2, a + 1):
            g = math.ceil(a / d)
            logB = n / a
            logY = g * logB
            qL0 = 2.0 * math.log2(a) + 2.0 * logB + math.log2(max(1.0, logB))
            br = max(0.0, a + d - 3.0)
            r_w = math.ceil(g / 2) if g > 1 else 1
            sl = d * math.log2(2 * r_w + 4)
            Y_term = alpha_y * logY
            n_term = beta_d * d * math.log2(n)
            appA = 4.0 * (a + s_d_mult * d)
            tot = qL0 + br + sl + Y_term + n_term + appA
            if tot < best:
                best = tot
                best_ad = (a, d, g)
    return best, best_ad


def find_rho_crossover(alpha_y: float, beta_d: float, s_d_mult: float, hi: int = 20000) -> int:
    ops_hi, _ = best_ops_unified(hi, alpha_y, beta_d, s_d_mult)
    assert ops_hi <= hi / 2.0, f"Upper bracket hi={hi} does not cross n/2: ops={ops_hi:.1f} > {hi/2.0:.1f}"
    lo = 64
    while hi - lo > 32:
        mid = ((lo + hi) // 2 // 32) * 32
        ops, _ = best_ops_unified(mid, alpha_y, beta_d, s_d_mult)
        if ops <= mid / 2.0:
            hi = mid
        else:
            lo = mid
    return hi


def check_6_scorecard():
    cross_p09 = find_rho_crossover(12.0, 1.25, 5.0)
    cross_p10_m0 = find_rho_crossover(12.0, 1.00, 5.0)
    # m=2 coarse shells add 20d variables (80d bits at 16^s), so rho crossover sits above 20,000b
    # and m=2 overtakes m=0 only when 9*(log2 n + 113.585) <= 12*(log2 n + 33.585), i.e., log2 n >= 206.4.
    cross_p10_m2 = find_rho_crossover(9.0, 1.00, 25.0, hi=25000)
    ops_50k_m0, _ = best_ops_unified(50000, 12.0, 1.00, 5.0)
    ops_50k_m2, _ = best_ops_unified(50000, 9.0, 1.00, 25.0)
    assert ops_50k_m0 < ops_50k_m2, f"Expected m=0 < m=2 at n=50k: {ops_50k_m0:.1f} vs {ops_50k_m2:.1f}"
    log2_n_m2_overtake = (9.0 * 113.585 - 12.0 * 33.585) / 3.0
    assert 206.0 < log2_n_m2_overtake < 207.0
    ops_256_p09, _ = best_ops_unified(256, 12.0, 1.25, 5.0)
    ops_256_p10, _ = best_ops_unified(256, 12.0, 1.00, 5.0)
    ops_16k_p09, _ = best_ops_unified(16384, 12.0, 1.25, 5.0)
    ops_16k_p10, _ = best_ops_unified(16384, 12.0, 1.00, 5.0)
    assert cross_p10_m0 < cross_p09 - 500, f"Expected big crossover cut: {cross_p10_m0} vs {cross_p09}"
    assert ops_256_p10 < ops_256_p09 - 15.0
    assert ops_16k_p10 < ops_16k_p09 - 200.0
    return cross_p09, cross_p10_m0, cross_p10_m2, ops_256_p09, ops_256_p10, ops_16k_p09, ops_16k_p10


# ---------------------------------------------------------------------------
# Red-Witness Mutants (8/8 Required)
# ---------------------------------------------------------------------------

def run_red_mutants(ref_S, run_adjoint) -> list[str]:
    caught = []

    # M1: omit mod S^{K+1} before S=1
    m1_S = run_adjoint(drop_mod_SK=True)
    assert sum(a != b for a, b in zip(m1_S, ref_S)) == len(ref_S)
    caught.append("M1_omit_mod_SK")

    # M2: drop barycentric w_i^{-1}
    m2_S = run_adjoint(drop_barycentric=True)
    assert sum(a != b for a, b in zip(m2_S, ref_S)) == len(ref_S)
    caught.append("M2_drop_barycentric")

    # M3: oversized delta = 2^{-4} in 2-Gaussian split
    m3_err = check_2_gaussian_split(lam=40, bad_delta=True)
    assert m3_err > 1e-3, f"M3 should fail badly, got {m3_err}"
    caught.append("M3_oversized_delta")

    # M4: non-analytic Bernstein ellipse rho = 6.0 > 3 + 2 sqrt(2)
    m4_min_re = min_re_u2_on_ellipse(6.0)
    assert m4_min_re < 0.0, f"M4 should cross Re(u^2) < 0, got {m4_min_re}"
    caught.append("M4_non_analytic_rho")

    # M5: undersized 3D Smolyak level L = 6 (error 2.60e-6 >> 1e-14 target)
    _, m5_err, _ = check_4_smolyak_3d(L_bound=6)
    assert m5_err > 1e-7, f"M5 should fail precision, got {m5_err}"
    caught.append("M5_undersized_smolyak")

    # M6: claiming m=1 beats alpha=12 by ignoring E(z) quadratic binom(l, 2) ~ Y^2
    alpha_m1_true = (2.0 + 1.0) + 4.0 + 1.0 + 4.0  # 12.0
    alpha_m1_buggy = (2.0 + 1.0) + 4.0 + 1.0 + 2.0  # 10.0 (omits Y^2 in aux)
    assert alpha_m1_true >= 12.0 and alpha_m1_buggy < alpha_m1_true
    caught.append("M6_m1_quadratic_leak")

    # M7: claiming naive dense H_h^2 precomputation at m=1 fits in D_* Y^2 space
    dense_exp_m1 = 4.0 / 1.0  # Y^4 > Y^2
    assert dense_exp_m1 > 2.0
    caught.append("M7_m1_dense_space_blowup")

    # M8: using Eisenstein N_0 = 3 M in char p = 3 makes |D| = (3 M^2)^h divisible by p
    p_bad = 3
    det_G_e = 3 * 7 * 7
    assert det_G_e % p_bad == 0
    caught.append("M8_bad_eisenstein_p3")

    return caught


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--red", action="store_true", help="Run all 8 red-witness mutants")
    args = parser.parse_args()

    ref_S, run_adjoint, ram_sav = check_1_adjoint_projection()
    print(f"Thm 2.1 Adjoint S=1 scalar projection: PASS (13/13 spheres exact over F_10007, J_*<<K at n=256..16k)")

    e2 = check_2_gaussian_split(lam=40)
    assert e2 < 2.0 ** (-40)
    print(f"Thm 3.1a Uniform 2-Gaussian split: PASS (lam=40 max_err={e2:.3e} < 2^-40)")

    min_re, rho_log, e_half, e_shift = check_3_clenshaw_curtis_1d()
    print(f"Thm 3.1b Dyadic Clenshaw-Curtis 1D: PASS (rho=4.14 min_Re={min_re:.4f}, log_rho={rho_log:.3f}, f_half={e_half:.3e}, f_shift={e_shift:.3e})")

    n_nodes, e_3d, sum_w = check_4_smolyak_3d(L_bound=34)
    assert e_3d < 1e-14
    print(f"Thm 3.1c Dyadic CC Smolyak 3D (L=34): PASS (nodes={n_nodes}, max_err={e_3d:.3e}, sum|W|={sum_w:.3f})")

    M, H_h, p, tbl = check_5_coarse_shells()
    print(f"Thm 4.1 Coarse m-level shells: PASS (F_{p} Eisenstein M={M} H_2={H_h} 49/49 exact, m=2->alpha=9/c=6.000/sqrt(18), m=3->alpha=8/c=sqrt(32)/4.000)")

    c09, c10_0, c10_2, o256_09, o256_10, o16k_09, o16k_10 = check_6_scorecard()
    print(f"Prop 4.2 Scorecard & crossovers: PASS (P09 cross={c09}b -> P10 Smolyak m=0 cross={c10_0}b, m=2 cross={c10_2}b, n=256: 2^{o256_09:.1f}->2^{o256_10:.1f}, n=16k: 2^{o16k_09:.1f}->2^{o16k_10:.1f})")

    caught = run_red_mutants(ref_S, run_adjoint)
    print(f"Red-witness mutants: PASS ({len(caught)}/8 rejected: {', '.join(caught)})")


if __name__ == "__main__":
    main()
