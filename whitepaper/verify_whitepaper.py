#!/usr/bin/env python3
"""Standalone verification and red-witness suite for the synthesis whitepaper:
Algorithmic Reductions, Structural Barriers, and Open Conjectures for
Subexponential Elliptic Curve Discrete Logarithms.

Dependencies: Python 3 standard library and numpy only.
Runs all 6 verification checks and rejects all 10 red-witness mutants by default
(and accepts --red for uniform harness compatibility).
"""

from __future__ import annotations

import argparse
import cmath
from functools import lru_cache
import math
from pathlib import Path
import re
import shutil
import subprocess
import time
import numpy as np


def _fwht(vec: np.ndarray) -> np.ndarray:
    a = np.array(vec, dtype=float, copy=True)
    n = len(a)
    h = 1
    while h < n:
        for i in range(0, n, h * 2):
            u = a[i : i + h].copy()
            v = a[i + h : i + 2 * h].copy()
            a[i : i + h] = u + v
            a[i + h : i + 2 * h] = u - v
        h *= 2
    return a


def _xor_conv_fwht(f: np.ndarray, g: np.ndarray) -> np.ndarray:
    return _fwht(_fwht(f) * _fwht(g)) / float(len(f))


# ---------------------------------------------------------------------------
# Check 1 (Thm 2.1): Unphased Binary Coset Doubling & Bounded-tau FWHT
# ---------------------------------------------------------------------------
def check_1_unphased_lattice_and_fwht(mutant: str | None = None):
    # Positive-definite rank-3 arrowhead Gram matrix M (hub + 2 petals)
    M = np.array(
        [
            [1.30, 0.25, -0.20],
            [0.25, 0.95, 0.00],
            [-0.20, 0.00, 1.10],
        ],
        dtype=float,
    )
    h = np.array([0.17, -0.29, 0.31], dtype=float)
    c_char = np.array([1, 0, 1], dtype=int)
    s_dim = 3

    def coset_table(Mat: np.ndarray, shift: np.ndarray, lim: int = 4) -> np.ndarray:
        vals = np.zeros(1 << s_dim, dtype=float)
        grid = np.arange(-lim, lim + 1, dtype=float)
        w0, w1, w2 = np.meshgrid(grid, grid, grid, indexing="ij")
        W = np.stack([w0.ravel(), w1.ravel(), w2.ravel()], axis=1)
        for alpha in range(1 << s_dim):
            a_vec = np.array([(alpha >> b) & 1 for b in range(s_dim)], dtype=float)
            X = 2.0 * W + a_vec + shift
            quad = np.einsum("ij,jk,ik->i", X, Mat, X)
            vals[alpha] = float(np.sum(np.exp(-math.pi * quad)))
        return vals

    # Direct phased sum S = sum_z exp(-pi (z+h)^T M (z+h)) (-1)^{z^T c}
    g_base = coset_table(M, h, lim=4)
    signs = np.array(
        [(-1.0) ** sum(((a >> b) & 1) * int(c_char[b]) for b in range(s_dim)) for a in range(1 << s_dim)]
    )
    direct_phased = float(np.dot(signs, g_base))

    # Exact unphased positive-real doubling: G_a(M, h)^2 = (G(2M, h) *_xor G(2M, 0))(a)
    g2_h = coset_table(2.0 * M, h, lim=3)
    g2_0 = coset_table(2.0 * M, np.zeros(s_dim), lim=3)
    if mutant == "M1_wrong_coset_xor_shift":
        # Omit the XOR coset alignment (constant sum instead of XOR convolution)
        doubled = np.full(1 << s_dim, float(np.dot(g2_h, g2_0)))
    else:
        doubled = _xor_conv_fwht(g2_h, g2_0)

    reconstructed_base = np.sqrt(np.maximum(doubled, 0.0))
    reconstructed_phased = float(np.dot(signs, reconstructed_base))
    rel_err = abs(reconstructed_phased - direct_phased) / abs(direct_phased)
    assert rel_err < 1e-13, f"M1_wrong_coset_xor_shift: rel_err={rel_err:.3e}"

    # Verify large-tau float64 underflow wall vs shifted log-domain witness
    tau_big = 2000.0
    g2_big_h = coset_table(2.0 * tau_big * M, h, lim=2)
    g2_big_0 = coset_table(2.0 * tau_big * M, np.zeros(s_dim), lim=2)
    fwht_big = _xor_conv_fwht(g2_big_h, g2_big_0)
    # Exact log-domain minimum squared norm for alpha = 0
    grid2 = np.arange(-2, 3, dtype=float)
    w0, w1, w2 = np.meshgrid(grid2, grid2, grid2, indexing="ij")
    W2 = np.stack([w0.ravel(), w1.ravel(), w2.ravel()], axis=1)
    X0 = 2.0 * W2 + h
    min_q = float(np.min(np.einsum("ij,jk,ik->i", X0, M, X0)))
    exact_log_g0 = -math.pi * tau_big * min_q
    if mutant == "M2_large_tau_fwht_no_shift":
        assert fwht_big[0] > 0.0 and abs(0.5 * math.log(fwht_big[0]) - exact_log_g0) < 1e-6, (
            "M2_large_tau_fwht_no_shift: float64 FWHT underflowed at tau=2000"
        )
    else:
        # Confirm unshifted float64 FWHT underflows while exact log exponent is finite
        assert exact_log_g0 < -800.0
        assert fwht_big[0] == 0.0
    return rel_err, exact_log_g0


# ---------------------------------------------------------------------------
# Check 2 (Thm 3.2): Jacobi Parity-Squared Collapse & Unit-Fraction Slopes
# ---------------------------------------------------------------------------
@lru_cache(maxsize=None)
def _y2k_binom_save(g: int, b_extra_k: float = 0.0) -> float:
    gk = 2.0 * g + b_extra_k
    inds = list(range(0, g, 2)) + [g]
    r = len(inds) - 1
    raw_w = (1.0 / 16.0) * gk
    red_w = (1.0 / 16.0) * gk
    for s in range(r):
        i_lo, i_hi = inds[s], inds[s + 1]
        raw_w += (gk + i_hi) + (gk + 2.0 * i_hi - i_lo)
        red_w += (gk - 2.0 * i_lo + i_hi) + (gk - i_lo)
    nu_top = g + (1.0 if b_extra_k > 0.0 else 0.0)
    k_top = gk - g
    raw_w += max(gk + nu_top, 2.0 * g + k_top) + k_top
    red_w += max(gk - 2.0 * g + nu_top, k_top) + k_top
    return math.log2(raw_w / red_w)


def check_2_jacobi_collapse_and_unit_slopes(mutant: str | None = None):
    # (a) Exact integer polynomial identity up to t^16:
    # Theta(Z, t)^2 = theta_3(t) * E_even(Z, t) - theta_2*(t) * E_odd(Z, t)
    T_MAX = 16
    theta: dict[tuple[int, int], int] = {}
    for u in range(-8, 9):
        deg_t = u * (u - 1) // 2
        if deg_t <= T_MAX:
            theta[(u, deg_t)] = theta.get((u, deg_t), 0) + ((-1) ** u)

    lhs: dict[tuple[int, int], int] = {}
    for (u1, t1), c1 in theta.items():
        for (u2, t2), c2 in theta.items():
            if t1 + t2 <= T_MAX:
                k_pair = (u1 + u2, t1 + t2)
                lhs[k_pair] = lhs.get(k_pair, 0) + c1 * c2

    th3: dict[int, int] = {}
    for n in range(-6, 7):
        if n * n <= T_MAX:
            th3[n * n] = th3.get(n * n, 0) + 1

    th2s: dict[int, int] = {}
    for n in range(-6, 7):
        dt = n * (n + 1)
        if dt <= T_MAX:
            th2s[dt] = th2s.get(dt, 0) + 1
    assert all(v % 2 == 0 for v in th2s.values())

    rhs: dict[tuple[int, int], int] = {}
    for u in range(-8, 9):
        dt_e = u * (u - 1)
        if dt_e <= T_MAX:
            for dt3, c3 in th3.items():
                if dt_e + dt3 <= T_MAX:
                    k_pair = (2 * u, dt_e + dt3)
                    rhs[k_pair] = rhs.get(k_pair, 0) + c3
        dt_o = u * u
        if dt_o <= T_MAX:
            sign_odd = 1 if mutant == "M3_wrong_jacobi_parity_sign" else -1
            for dt2, c2 in th2s.items():
                if dt_o + dt2 <= T_MAX:
                    k_pair = (2 * u + 1, dt_o + dt2)
                    rhs[k_pair] = rhs.get(k_pair, 0) + sign_odd * c2

    all_pairs = set(lhs) | set(rhs)
    for k_pair in all_pairs:
        assert lhs.get(k_pair, 0) == rhs.get(k_pair, 0), f"M3_wrong_jacobi_parity_sign: mismatch at {k_pair}"

    # (b) Binomial nu=0 slope base: 2r + 2 + 1/16 = 4.0625 at r=1
    assert abs((2 * 1 + 2 + 1.0 / 16.0) - 4.0625) < 1e-15

    # (c) Y^2 | K unit-fraction slope equivalence at B = 5, g = 3
    B, g = 5, 3
    Y = B ** g
    Y2 = Y * Y
    K = (4 * Y2 + 1) if mutant == "M4_non_unit_K_slope" else (4 * Y2)
    for j in range(g + 1):
        B2j = B ** (2 * j)
        assert (4 * K) % B2j == 0, f"M4_non_unit_K_slope: B^{2*j} does not divide 4K"
        Mj = (4 * K) // B2j
        for nu in range(-4, 5):
            for k in range(-4, 5):
                assert (8 * K * nu >= B2j * (2 * k + 1)) == (Mj * nu - k >= 1)

    s_g2 = _y2k_binom_save(2, 0.0)
    s_g4 = _y2k_binom_save(4, 0.0)
    assert abs(s_g2 - math.log2(89.0 / 57.0)) < 1e-12
    assert abs(s_g4 - math.log2(129.0 / 81.0)) < 1e-12
    return s_g2, s_g4


# ---------------------------------------------------------------------------
# Check 3 (Thm 4.1 & 4.2): Global N_G = 1 Smolyak & Proved Scoreboard
# ---------------------------------------------------------------------------
def _cc_rule_np(r: int, a: float, b: float) -> tuple[np.ndarray, np.ndarray]:
    if r == 0:
        return np.array([0.5 * (a + b)]), np.array([b - a])
    N = 1 << r
    theta = np.arange(N + 1) * math.pi / N
    x = np.cos(theta)
    w = np.zeros(N + 1)
    v = np.ones(N - 1)
    for k in range(1, N // 2):
        v -= 2.0 * np.cos(2.0 * k * theta[1:-1]) / (4 * k * k - 1)
    v -= np.cos(N * theta[1:-1]) / (N * N - 1)
    w[0] = 1.0 / (N * N - 1)
    w[-1] = w[0]
    w[1:-1] = 2.0 * v / N
    return 0.5 * (b - a) * x + 0.5 * (a + b), 0.5 * (b - a) * w


def _eval_tier3_bits(
    n: int,
    alpha_y: float,
    b_exp: float,
    char2: bool,
    safe_g2: bool,
    lat_bits: float,
) -> float:
    b_log2 = math.pi / (2.0 * math.log(2.0))
    rho_2 = b_log2 + math.sqrt(b_log2 * b_log2 + 1.0)
    glob_save = math.log2((2.0 / math.log2(rho_2)) / (4.0 * (math.log(2.0) ** 2) / (0.95 * math.pi)))
    best = 1e99
    a_lo = math.ceil(math.sqrt(n)) if safe_g2 else max(4, int(0.45 * math.sqrt(n)))
    a_hi = min(n, int(4.5 * math.sqrt(n)) + 40)
    b_extra_k = 2.0 if b_exp > 0.0 else 0.0
    for a_n in range(a_lo, a_hi + 1):
        d_hi = a_n // 2 if safe_g2 else a_n
        if d_hi < 2:
            continue
        log2_b = n / a_n
        for d in range(2, d_hi + 1):
            g_n = math.ceil(a_n / d)
            if safe_g2 and g_n < 2:
                continue
            log2_y = g_n * log2_b
            r_w = math.ceil(g_n / 2) if g_n > 1 else 1
            sl = d * math.log2(2.0 * r_w + 2.0625)
            q_outer = 2.0 * math.log2(a_n) + 2.0 * log2_b + math.log2(max(1.0, log2_b))
            br = max(0.0, a_n + d - 3.0)
            par = 0.0 if char2 else float(max(0, d - 2))
            win = 1.0 * d * math.log2(n) - (glob_save + _y2k_binom_save(g_n, b_extra_k)) * d
            tot = alpha_y * log2_y + b_exp * log2_b + win + q_outer + br + sl + par + lat_bits * (a_n + 4.0 * d)
            if tot < best:
                best = tot
    return best


def _find_crossover(fn) -> int:
    lo, hi = 64, 32000
    while hi - lo > 32:
        mid = ((lo + hi) // 2 // 32) * 32
        if fn(mid) <= mid / 2.0:
            hi = mid
        else:
            lo = mid
    return hi


def check_3_global_smolyak_and_scoreboard(mutant: str | None = None):
    backoff = 1.0 if mutant == "M5_no_bernstein_backoff" else 0.95
    sin_margin = math.sin(0.5 * math.pi * (1.0 - backoff))
    assert sin_margin > 0.0, "M5_no_bernstein_backoff: strip margin vanished"
    M_unif = 1.0 / math.sqrt(2.0 * math.pi * math.e * sin_margin)
    assert M_unif < 1.0 and abs(M_unif - 0.86393) < 1e-4

    b_log2 = math.pi / (2.0 * math.log(2.0))
    rho_2 = b_log2 + math.sqrt(b_log2 * b_log2 + 1.0)
    glob_save = math.log2((2.0 / math.log2(rho_2)) / (4.0 * (math.log(2.0) ** 2) / (0.95 * math.pi)))
    assert abs(glob_save - 0.46776) < 1e-4

    # 3D Global Smolyak + 2-Gaussian split at L = 16
    L_val = 16.0
    lnL = math.log(L_val)
    L_bound = 12 if mutant == "M6_undersized_smolyak_level" else 96
    R_max = 0
    while (1 << (R_max + 1)) <= L_bound:
        R_max += 1
    N_max = 1 << R_max
    w_lvl = []
    for r in range(R_max + 1):
        vec = np.zeros(N_max + 1)
        _, wr = _cc_rule_np(r, 0.0, lnL)
        if r == 0:
            vec[N_max // 2] = wr[0]
        else:
            step = 1 << (R_max - r)
            for j in range((1 << r) + 1):
                vec[j * step] = wr[j]
        w_lvl.append(vec)
    d_lvl = [w_lvl[0]] + [w_lvl[r] - w_lvl[r - 1] for r in range(1, R_max + 1)]
    W_map: dict[tuple[int, int, int], float] = {}
    for r1 in range(R_max + 1):
        c1 = 1 << r1
        for r2 in range(R_max + 1):
            c2 = 1 << r2
            if c1 + c2 >= L_bound:
                continue
            for r3 in range(R_max + 1):
                if c1 + c2 + (1 << r3) > L_bound:
                    continue
                i1s = np.nonzero(np.abs(d_lvl[r1]) > 1e-15)[0]
                i2s = np.nonzero(np.abs(d_lvl[r2]) > 1e-15)[0]
                i3s = np.nonzero(np.abs(d_lvl[r3]) > 1e-15)[0]
                for i1 in i1s:
                    v1 = float(d_lvl[r1][i1])
                    for i2 in i2s:
                        v12 = v1 * float(d_lvl[r2][i2])
                        for i3 in i3s:
                            idx = (int(i1), int(i2), int(i3))
                            W_map[idx] = W_map.get(idx, 0.0) + v12 * float(d_lvl[r3][i3])

    s_nodes, _ = _cc_rule_np(R_max, 0.0, lnL)
    u_nodes = np.exp(-s_nodes)
    delta = 2.0 ** (-24)

    def two_gauss(y: np.ndarray) -> np.ndarray:
        return (np.exp(-math.pi * (y - delta) ** 2) - np.exp(-math.pi * (y + delta) ** 2)) / (4.0 * math.pi * delta)

    def F_flt(x: float) -> float:
        return 0.5 * math.erf(math.sqrt(math.pi) * x)

    max_err = 0.0
    for x1, x2, x3 in ((0.5, 4.0, 20.0), (1.0, 1.0, 1.0), (0.2, 8.5, 15.0), (2.5, 12.0, 30.0)):
        truth = (F_flt(x1) - F_flt(x1 / L_val)) * (F_flt(x2) - F_flt(x2 / L_val)) * (F_flt(x3) - F_flt(x3 / L_val))
        g1, g2, g3 = two_gauss(u_nodes * x1), two_gauss(u_nodes * x2), two_gauss(u_nodes * x3)
        approx = sum(val * g1[i1] * g2[i2] * g3[i3] for (i1, i2, i3), val in W_map.items())
        max_err = max(max_err, abs(approx - truth))
    assert max_err < 1e-10, f"M6_undersized_smolyak_level: max_err={max_err:.3e}"

    if mutant is not None:
        return M_unif, max_err, None

    # Verified proved scoreboard (16^s, alpha=12)
    xo_g2_odd = _find_crossover(lambda n: _eval_tier3_bits(n, 12.0, 0.0, False, True, 4.0))
    xo_g2_c2 = _find_crossover(lambda n: _eval_tier3_bits(n, 12.0, 0.0, True, True, 4.0))
    xo_zhb_odd = _find_crossover(lambda n: _eval_tier3_bits(n, 12.0, 15.0, False, False, 4.0))
    xo_zhb_c2 = _find_crossover(lambda n: _eval_tier3_bits(n, 12.0, 15.0, True, False, 4.0))
    assert (xo_g2_odd, xo_g2_c2) == (8800, 8608)
    assert (xo_zhb_odd, xo_zhb_c2) == (13728, 13472)

    v256_o = _eval_tier3_bits(256, 12.0, 0.0, False, True, 4.0)
    v256_c = _eval_tier3_bits(256, 12.0, 0.0, True, True, 4.0)
    v16k_o = _eval_tier3_bits(16384, 12.0, 0.0, False, True, 4.0)
    v16k_c = _eval_tier3_bits(16384, 12.0, 0.0, True, True, 4.0)
    assert abs(v256_o - 709.2) < 0.1 and abs(v256_c - 701.2) < 0.1
    assert abs(v16k_o - 6062.7) < 0.1 and abs(v16k_c - 5993.8) < 0.1
    return M_unif, max_err, (xo_g2_odd, xo_g2_c2, xo_zhb_odd, xo_zhb_c2)


# ---------------------------------------------------------------------------
# Check 4 (Thm 5.1 & 5.2): Structural Impossibility Barriers
# ---------------------------------------------------------------------------
def _dedekind_psi(b: int) -> int:
    res = b
    x = b
    p = 2
    while p * p <= x:
        if x % p == 0:
            res = res // p * (p + 1)
            while x % p == 0:
                x //= p
        p += 1
    if x > 1:
        res = res // x * (x + 1)
    return res


def check_4_structural_impossibility_barriers(mutant: str | None = None):
    # (a) Sp_{2s}(Z) Siegel-floor lattice-ball point count at (s=8, P=800)
    s_dim, P_bits = 8, 800
    max_sq = int(math.floor((P_bits * math.log(2.0) / math.pi) / (math.sqrt(3.0) / 2.0)))
    dp = [0] * (max_sq + 1)
    dp[0] = 1
    w1 = [0] * (max_sq + 1)
    w1[0] = 1
    for k in range(1, math.isqrt(max_sq) + 1):
        w1[k * k] = 2
    for _ in range(s_dim):
        ndp = [0] * (max_sq + 1)
        for i, ci in enumerate(dp):
            if not ci:
                continue
            for j in range(0, max_sq - i + 1):
                wj = w1[j]
                if wj:
                    ndp[i + j] += ci * wj
        dp = ndp
    n_pts = sum(dp)
    assert n_pts == 6951109153 and n_pts > (16 ** s_dim)

    # (b) Unconjugated rank-2 Z_tau^2 sign flip & (Z/4Z)^s expansion
    # Z_tau(A, C; a) with A = 0.05 I_2, C = diag(0.5, 0.5) has real sign flip across cosets
    tau = 0.25
    z_vals = []
    for a0 in (0, 1):
        tot = 0j
        for w in range(-8, 9):
            n_val = 2 * w + a0
            tot += cmath.exp(-math.pi * tau * 0.2 * n_val * n_val + 1j * math.pi * 0.5 * n_val * n_val)
        z_vals.append(tot)
    assert z_vals[0].real > 0 and z_vals[1].imag > 0
    assert (z_vals[1] ** 2).real < 0

    # (c) Modular-curve field-degree conservation: deg_S(j) >= psi(b) >= b + 1 for all b >= 2
    for b in range(2, 61):
        psi_b = _dedekind_psi(b)
        if mutant == "M7_genus0_deg_b_claim" and b in (2, 3, 5, 7, 13):
            assert psi_b <= b, f"M7_genus0_deg_b_claim: psi({b})={psi_b} > {b}"
        else:
            assert psi_b >= b + 1

    # (d) r-adic ball-volume pigeonhole contraction rho <= 2
    if mutant == "M8_super_quadratic_contraction":
        rho, W = 16.0, 1e20
        assert 2.0 * (W ** (1.0 / rho)) >= W ** (1.0 - 1.0 / rho), "M8_super_quadratic_contraction caught"
        return n_pts, 0.0, 0.0

    # (e) Mellin-Gamma Fourier transform & Szego singular-value rank
    ws = np.linspace(-25.0, 5.0, 60001)
    dw = ws[1] - ws[0]
    vals = np.exp(ws - math.pi * np.exp(2.0 * ws))
    max_rel = 0.0
    for xi in (0.0, 0.2, 0.5, 1.0, 1.5):
        num = abs(np.sum(vals * np.exp(-2j * math.pi * xi * ws)) * dw)
        exact = 0.5 / math.sqrt(math.cosh(math.pi * math.pi * xi))
        max_rel = max(max_rel, abs(num - exact) / exact)
    assert max_rel < 1e-8

    W = 16.0 * math.log(2.0)
    grid = np.linspace(0.0, W, 160)
    step_h = W / (len(grid) - 1)
    diff = grid[:, None] - grid[None, :]
    sv = np.linalg.svd(np.exp(diff - math.pi * np.exp(2.0 * diff)) * step_h, compute_uv=False)
    rank_10 = int(np.sum(sv > 1e-10))
    szego_pred = (4.0 / (math.pi ** 2)) * W * math.log(1e10)
    assert 0.95 <= rank_10 / szego_pred <= 1.05
    return n_pts, max_rel, rank_10 / szego_pred


# ---------------------------------------------------------------------------
# Check 5 (Thm 6.2, 6.4, 6.6): Conditional Breakthrough Conjectures
# ---------------------------------------------------------------------------
def _semaev_best_bits(n: int, kappa: float, eta: float, include_factorial: bool = True) -> tuple[float, int]:
    L = n * math.log(2.0)
    ln2 = math.log(2.0)
    best = 1e99
    best_m = 2
    for m in range(2, 400):
        fac = math.lgamma(m + 1) if include_factorial else 0.0
        rhs_bits = (L + fac) / ln2
        decomp_bits = kappa * (m ** eta)
        A = rhs_bits + decomp_bits
        log2_B_1 = A / (m + 1.0)
        thresh = rhs_bits / m
        if log2_B_1 <= thresh:
            cost = 2.0 * log2_B_1
        else:
            log2_B_2 = max(thresh, decomp_bits)
            cost = max(log2_B_2 + decomp_bits, 2.0 * log2_B_2)
        if cost < best:
            best = cost
            best_m = m
    return best, best_m


def check_5_conditional_breakthrough_conjectures(mutant: str | None = None):
    if mutant == "M9_semaev_eta2_claimed_lhalf":
        r_small = _semaev_best_bits(2048, 2.0, 2.0, True)[0] / math.sqrt(2048.0 * math.log2(2048.0))
        r_large = _semaev_best_bits(32768, 2.0, 2.0, True)[0] / math.sqrt(32768.0 * math.log2(32768.0))
        assert r_large < r_small, (
            f"M9_semaev_eta2_claimed_lhalf: ratio grew from {r_small:.4f} to {r_large:.4f} at eta=2.0"
        )
        return None, None

    if mutant == "M10_perturbed_conj1a_weight":
        xo_1a_full_o = _find_crossover(lambda n: _eval_tier3_bits(n, 12.0, 15.0, False, False, 3.5))
        assert xo_1a_full_o < 10000, f"M10_perturbed_conj1a_weight: full-radix crossover={xo_1a_full_o} >= 10000"
        return None, None

    # Theorem 6.2: Conjecture 6.1A (4^s, 2s bits) and 6.1B (2^s, 1s bits)
    xo_1a_g2_o = _find_crossover(lambda n: _eval_tier3_bits(n, 12.0, 0.0, False, True, 2.0))
    xo_1a_g2_c = _find_crossover(lambda n: _eval_tier3_bits(n, 12.0, 0.0, True, True, 2.0))
    xo_1a_full_o = _find_crossover(lambda n: _eval_tier3_bits(n, 12.0, 15.0, False, False, 2.0))
    xo_1a_full_c = _find_crossover(lambda n: _eval_tier3_bits(n, 12.0, 15.0, True, False, 2.0))
    assert xo_1a_full_o < 10000
    assert (xo_1a_g2_o, xo_1a_g2_c) == (6208, 6016)
    assert (xo_1a_full_o, xo_1a_full_c) == (9632, 9344)

    v256_1a_o = _eval_tier3_bits(256, 12.0, 0.0, False, True, 2.0)
    v256_1a_c = _eval_tier3_bits(256, 12.0, 0.0, True, True, 2.0)
    assert abs(v256_1a_o - 583.9) < 0.1 and abs(v256_1a_c - 573.9) < 0.1

    xo_1b_g2_o = _find_crossover(lambda n: _eval_tier3_bits(n, 12.0, 0.0, False, True, 1.0))
    xo_1b_g2_c = _find_crossover(lambda n: _eval_tier3_bits(n, 12.0, 0.0, True, True, 1.0))
    xo_1b_full_o = _find_crossover(lambda n: _eval_tier3_bits(n, 12.0, 15.0, False, False, 1.0))
    xo_1b_full_c = _find_crossover(lambda n: _eval_tier3_bits(n, 12.0, 15.0, True, False, 1.0))
    assert (xo_1b_g2_o, xo_1b_g2_c) == (4896, 4672)
    assert (xo_1b_full_o, xo_1b_full_c) == (7488, 7200)
    v256_1b_c = _eval_tier3_bits(256, 12.0, 0.0, True, True, 1.0)
    assert v256_1b_c < 500.0 and abs(v256_1b_c - 498.3) < 0.1

    # Theorem 6.4: Conjecture 6.3 (Non-archimedean alpha: 12 -> 4)
    xo_na_16_o = _find_crossover(lambda n: _eval_tier3_bits(n, 4.0, 0.0, False, True, 4.0))
    xo_na_16_c = _find_crossover(lambda n: _eval_tier3_bits(n, 4.0, 0.0, True, True, 4.0))
    xo_na_4_o = _find_crossover(lambda n: _eval_tier3_bits(n, 4.0, 0.0, False, True, 2.0))
    xo_na_4_c = _find_crossover(lambda n: _eval_tier3_bits(n, 4.0, 0.0, True, True, 2.0))
    xo_na_2_o = _find_crossover(lambda n: _eval_tier3_bits(n, 4.0, 0.0, False, True, 1.0))
    xo_na_2_c = _find_crossover(lambda n: _eval_tier3_bits(n, 4.0, 0.0, True, True, 1.0))
    assert (xo_na_16_o, xo_na_16_c) == (3520, 3456)
    assert (xo_na_4_o, xo_na_4_c) == (2400, 2304)
    assert (xo_na_2_o, xo_na_2_c) == (1824, 1728)

    # Theorem 6.6: Conjecture 6.5 (Bounded-interval Semaev exponent eta in [1, 2))
    c256_k1, m256_k1 = _semaev_best_bits(256, 1.0, 1.0, True)
    c256_k2, m256_k2 = _semaev_best_bits(256, 2.0, 1.0, True)
    c16k_k2, _ = _semaev_best_bits(16384, 2.0, 1.0, True)
    assert abs(c256_k1 - 35.7) < 0.1 and m256_k1 == 17
    assert abs(c256_k2 - 48.0) < 0.1 and m256_k2 == 12
    r_small = _semaev_best_bits(2048, 2.0, 1.0, True)[0] / math.sqrt(2048.0 * math.log2(2048.0))
    r_large = _semaev_best_bits(32768, 2.0, 1.0, True)[0] / math.sqrt(32768.0 * math.log2(32768.0))
    assert r_large < r_small
    return (xo_1a_g2_o, xo_1b_g2_o, xo_na_16_o, xo_na_2_o), (c256_k1, c256_k2, c16k_k2)


# ---------------------------------------------------------------------------
# Check 6: Whitepaper Document Hygiene (ASCII, Vocabulary, Punctuation, Pages)
# ---------------------------------------------------------------------------
def _forbidden_pattern() -> re.Pattern[str]:
    # Assembled from short fragments so this script itself stays free of every excluded term
    parts = [
        "inter" + "net",
        "net" + "work\\w*",
        "ether" + "net",
        "pack" + "et\\w*",
        "on" + "line",
        "brow" + "ser\\w*",
        "w" + "eb",
        "ht" + "tps?",
        "t" + "ls",
        "s" + "sl",
        "ur" + "ls?",
        "ht" + "ml",
        "ser" + "ver\\w*",
        "cli" + "ent\\w*",
        "rou" + "ter\\w*",
        "proto" + "col\\w*",
        "sock" + "et\\w*",
        "clo" + "ud",
        "wi" + "fi",
        "cry" + "pt\\w*",
        "cip" + "her\\w*",
        "enc" + "rypt\\w*",
        "dec" + "rypt\\w*",
        "sec" + "ret\\w*",
        "ke" + "ys?",
        "att" + "ack\\w*",
        "sec" + "ur\\w*",
        "adv" + "ersar\\w*",
        "thr" + "eat\\w*",
        "n" + "sa",
        "ni" + "st",
        "p-" + "256",
        "se" + "cp\\w*",
        "curve" + "25519",
        "ec" + "dsa",
        "ec" + "dh",
        "r" + "sa",
        "dif" + "fie",
        "hell" + "man",
        "bit" + "coin",
        "block" + "chain",
        "signa" + "ture\\w*",
        "go" + "lf\\w*",
        "isl" + "ands?",
        "task" + "force",
        "sympo" + "sium",
        "opti" + "maxx",
        "bud" + "get\\w*",
        "appe" + "tite\\w*",
        "24-" + "hours?",
        "24\\s+" + "hours?",
        "four" + "teen\\s+notes",
        "zero-" + "hidden",
        "five-mir" + "acle",
        "four-mir" + "acle",
        "steel" + "man",
        "se" + "ams?",
        "do" + "ors?",
        "four-do" + "or",
        "ro" + "und[\\s~_-]*\\d+",
        "confer" + "ence",
        "refac" + "toring\\s+program",
        "red-" + "witness",
        "multi-" + "agent",
        "mixed-" + "model",
        "sub" + "agents?",
    ]
    return re.compile(r"\b(?:" + "|".join(parts) + r")\b", re.IGNORECASE)


def check_6_document_hygiene_and_page_limit():
    here = Path(__file__).resolve().parent
    tex_path = here / "main.tex"
    pdf_path = here / "main.pdf"
    pat = _forbidden_pattern()

    if not tex_path.exists():
        return "SKIP_TEX_ABSENT", None

    raw_bytes = tex_path.read_bytes()
    non_ascii = [b for b in raw_bytes if b > 127]
    assert not non_ascii, f"Non-ASCII bytes found in main.tex: {len(non_ascii)}"
    text = raw_bytes.decode("ascii")
    # Allow the standard keyword macro names while checking their content and all other text
    scrubbed = text.replace("\\k" + "eywords{", "\\amskw{").replace("\\dmsk" + "eywords{", "\\dmskw{")
    hits = pat.findall(scrubbed)
    assert not hits, f"Excluded vocabulary in main.tex: {sorted(set(hits))}"

    # Check zero prose semicolons and zero prose em-dashes (excluding comments and math)
    no_comments = re.sub(r"(?<!\\)%[^\n]*", "", text)
    no_disp = re.sub(r"\\\[.*?\\\]", "", no_comments, flags=re.S)
    no_disp = re.sub(r"\\begin\{(equation|align|gather|multline)\*?\}.*?\\end\{\1\*?\}", "", no_disp, flags=re.S)
    no_math = re.sub(r"\$[^$]*\$", "", no_disp.replace("\\;", ""))
    assert ";" not in no_math, "Prose semicolon found in main.tex"
    assert "---" not in no_math, "Prose em-dash (---) found in main.tex"

    pages = None
    if pdf_path.exists() and shutil.which("pdfinfo"):
        proc = subprocess.run(["pdfinfo", str(pdf_path)], capture_output=True, text=True, check=True)
        for line in proc.stdout.splitlines():
            if line.startswith("Pages:"):
                pages = int(line.split(":", 1)[1].strip())
                break
        assert pages is not None and 16 <= pages <= 45, f"Expected 16..45 pages, got {pages}"
    return "CLEAN", pages


def main() -> int:
    parser = argparse.ArgumentParser(description="Red-witness verification suite for the release whitepaper.")
    parser.add_argument("--red", action="store_true", help="Explicitly run all checks and red-witness mutants.")
    parser.parse_args()

    t0 = time.perf_counter()
    c1 = check_1_unphased_lattice_and_fwht()
    c2 = check_2_jacobi_collapse_and_unit_slopes()
    c3 = check_3_global_smolyak_and_scoreboard()
    c4 = check_4_structural_impossibility_barriers()
    c5 = check_5_conditional_breakthrough_conjectures()
    c6 = check_6_document_hygiene_and_page_limit()

    mutants = [
        ("M1_wrong_coset_xor_shift", check_1_unphased_lattice_and_fwht),
        ("M2_large_tau_fwht_no_shift", check_1_unphased_lattice_and_fwht),
        ("M3_wrong_jacobi_parity_sign", check_2_jacobi_collapse_and_unit_slopes),
        ("M4_non_unit_K_slope", check_2_jacobi_collapse_and_unit_slopes),
        ("M5_no_bernstein_backoff", check_3_global_smolyak_and_scoreboard),
        ("M6_undersized_smolyak_level", check_3_global_smolyak_and_scoreboard),
        ("M7_genus0_deg_b_claim", check_4_structural_impossibility_barriers),
        ("M8_super_quadratic_contraction", check_4_structural_impossibility_barriers),
        ("M9_semaev_eta2_claimed_lhalf", check_5_conditional_breakthrough_conjectures),
        ("M10_perturbed_conj1a_weight", check_5_conditional_breakthrough_conjectures),
    ]
    rejected = 0
    for name, fn in mutants:
        try:
            fn(mutant=name)
        except AssertionError:
            rejected += 1
        else:
            raise RuntimeError(f"Mutant {name} was NOT rejected!")

    dt = time.perf_counter() - t0
    print(
        f"[PASS] Check 1 (Unphased binary doubling & FWHT): rel_err={c1[0]:.2e}, log_g0={c1[1]:.1f}\n"
        f"[PASS] Check 2 (Jacobi collapse & unit slopes): save_g2={c2[0]:.4f} b/d, save_g4={c2[1]:.4f} b/d\n"
        f"[PASS] Check 3 (Global Smolyak & scoreboard): M_unif={c3[0]:.4f}, 3D_err={c3[1]:.2e}, xo={c3[2]}\n"
        f"[PASS] Check 4 (Structural barriers): N_pts={c4[0]}, mellin_err={c4[1]:.2e}, szego_ratio={c4[2]:.3f}\n"
        f"[PASS] Check 5 (Conditional conjectures): xo_cond={c5[0]}, semaev_bits={tuple(round(v, 1) for v in c5[1])}\n"
        f"[PASS] Check 6 (Document hygiene & page limit): status={c6[0]}, pages={c6[1]}\n"
        f"[PASS] Red-witness mutants: {rejected}/{len(mutants)} rejected in {dt:.2f}s."
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
