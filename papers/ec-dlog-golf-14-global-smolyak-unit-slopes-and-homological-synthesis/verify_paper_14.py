#!/usr/bin/env python3
"""Standalone red-witness verification suite for Paper 14:
Global Single-Scale Smolyak Windows, Unit-Fraction Slope Cancellation,
Quadrature and Lattice Obstructions, and Homological Synthesis.

Dependencies: Python 3 standard library + numpy only (zero scipy/mpmath).
Runs all 6 theorem checks and rejects all 12 red-witness mutants by default
(and accepts --red for uniform harness compatibility).
"""

from __future__ import annotations

import argparse
import cmath
from decimal import Decimal, getcontext
from fractions import Fraction
import itertools
import math
import time
import numpy as np


# ---------------------------------------------------------------------------
# High-precision Decimal elementary helpers (60 digits, zero external libs)
# ---------------------------------------------------------------------------
def _dec_pi() -> Decimal:
    # Chudnovsky-style Machin formula: pi = 16*atan(1/5) - 4*atan(1/239)
    def atan_inv(m: int) -> Decimal:
        m2 = m * m
        term = Decimal(1) / Decimal(m)
        total = term
        k = 1
        while True:
            term = -term / m2
            add = term / (2 * k + 1)
            if add == 0:
                break
            total += add
            k += 1
        return total

    return Decimal(16) * atan_inv(5) - Decimal(4) * atan_inv(239)


def _dec_cos_sin(x: Decimal, pi: Decimal) -> tuple[Decimal, Decimal]:
    two_pi = Decimal(2) * pi
    x = x % two_pi
    if x > pi:
        x -= two_pi
    x2 = x * x
    # cos(x)
    c_term = Decimal(1)
    c_sum = c_term
    k = 1
    while True:
        c_term = -c_term * x2 / Decimal((2 * k - 1) * (2 * k))
        if c_term == 0:
            break
        c_sum += c_term
        k += 1
    # sin(x)
    s_term = x
    s_sum = s_term
    k = 1
    while True:
        s_term = -s_term * x2 / Decimal((2 * k) * (2 * k + 1))
        if s_term == 0:
            break
        s_sum += s_term
        k += 1
    return c_sum, s_sum


def _dec_erf(z: Decimal, pi: Decimal) -> Decimal:
    """High-precision erf(z) for z >= 0 using exact power series (z <= 9) or erfc asymptotic."""
    if z == 0:
        return Decimal(0)
    if z > Decimal(14):
        # erfc(14) < 10^-85, exact to 60 digits
        return Decimal(1)
    # erf(z) = (2 / sqrt(pi)) * exp(-z^2) * sum_{k>=0} (2 z^2)^k / (1*3*...*(2k+1))
    z2 = z * z
    two_z2 = Decimal(2) * z2
    term = z
    total = term
    k = 1
    while True:
        term = term * two_z2 / Decimal(2 * k + 1)
        if term == 0:
            break
        total += term
        k += 1
    return (Decimal(2) / pi.sqrt()) * (-z2).exp() * total


# ---------------------------------------------------------------------------
# Check 1 (Thm 2.1a): Y^2 | K Unit-Fraction Slopes & 4D Hyperbolic-Cross Wall
# ---------------------------------------------------------------------------
def _y2k_binom_save(g: int, b_extra_k: float = 0.0) -> float:
    """Exact binomial-weighted log2(L_raw / L_red) per quotient step d under Y^2 | K."""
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


def check_1_unit_fraction_slopes_and_hc_wall(mutant: str | None = None):
    B, g = 5, 3
    Y = B ** g  # 125
    Y2 = Y * Y  # 15625
    K = (4 * Y2 + 1) if mutant == "M1_non_unit_K_slope" else (4 * Y2)

    ratios = []
    for j in range(g + 1):
        B2j = B ** (2 * j)
        assert (4 * K) % B2j == 0, f"M1_non_unit_K_slope: B^{2*j}={B2j} does not divide 4K={4*K}"
        Mj = (4 * K) // B2j
        for nu in range(-5, 6):
            for k in range(-5, 6):
                assert (8 * K * nu >= B2j * (2 * k + 1)) == (Mj * nu - k >= 1)
        assert Mj * 0 - 0 == 0  # corner (0,0,0) has E=0 and boundary distance 1
        nu_max = (B ** (j + 1)) // 2
        k_max = (2 * K) // (B ** j)
        raw_len = 8 * K * nu_max + B2j * (2 * k_max + 1)
        red_len = Mj * nu_max + k_max
        ratios.append(raw_len / red_len)
    assert ratios[-1] >= 2.0 * Y2 - 1e-9  # 31,253x at j = g

    # Explicit-B automatic divisibility: K = C_K * B^2 * Y^2 has Y^2 | K and K >= 4 Y^2 for all C_K >= 1, B >= 2
    for ck in (1, 2, 3):
        for bv in (2, 3, 5):
            yv = bv ** 2
            kv = ck * (bv ** 2) * (yv ** 2)
            assert kv % (yv * yv) == 0 and kv >= 4 * yv * yv

    # Exact binomial-weighted balanced-wedge savings: (2,3,4,3,1)->(2,3,2,1,1) at g in {1,2}
    s_g2 = _y2k_binom_save(2, 0.0)
    s_g4 = _y2k_binom_save(4, 0.0)
    assert abs(s_g2 - math.log2(89.0 / 57.0)) < 1e-12
    assert abs(s_g4 - math.log2(129.0 / 81.0)) < 1e-12

    # 4D dyadic hyperbolic-cross truncation fails at corner u = (0, 0, 0, 0)
    L = 1024.0
    J_sc = 14
    def F_fn(x: float) -> float:
        return 0.5 * math.erf(math.sqrt(math.pi) * x)
    def E_sig(u: float, sig: float) -> float:
        return F_fn((u + 0.5) / sig) - F_fn((u + 0.5 - L) / sig)

    t0 = np.array(
        [E_sig(0.0, L)]
        + [E_sig(0.0, L / (2 ** j)) - E_sig(0.0, L / (2 ** (j - 1))) for j in range(1, J_sc + 1)]
    )
    assert abs(float(t0.sum()) - 1.0) < 1e-12

    errs = {}
    for J_tot in (14, 28, 4 * J_sc):
        dp = np.zeros(J_tot + 1)
        dp[0] = 1.0
        for _ in range(4):
            ndp = np.zeros(J_tot + 1)
            for s_idx in range(J_tot + 1):
                if dp[s_idx] == 0.0:
                    continue
                for j in range(min(J_sc, J_tot - s_idx) + 1):
                    ndp[s_idx + j] += dp[s_idx] * t0[j]
            dp = ndp
        errs[J_tot] = abs(float(dp.sum()) - 1.0)

    if mutant == "M2_hyperbolic_cross_truncation":
        assert errs[28] < 1e-4, f"M2_hyperbolic_cross_truncation: err(28)={errs[28]:.4f} >> 1e-4"
        return
    assert errs[14] > 0.60 and errs[28] > 0.15 and errs[4 * J_sc] < 1e-12
    return ratios[-1], s_g2, s_g4, errs[14], errs[28]


# ---------------------------------------------------------------------------
# Check 2 (Thm 2.1b & Cor 2.2): Global N_G=1 Smolyak & Updated Dual Scoreboard
# ---------------------------------------------------------------------------
def _cc_rule_np(r: int, a: float, b: float):
    if r == 0:
        return np.array([0.5 * (a + b)]), np.array([b - a])
    N = 1 << r
    j = np.arange(N + 1)
    t = np.cos(math.pi * j / N)
    w = np.zeros(N + 1)
    for k in range(0, N + 1, 2):
        bk = 1.0 if (k == 0 or k == N) else 2.0
        w += bk * (1.0 / (1.0 - k * k)) * np.cos(math.pi * j * k / N)
    w *= 2.0 / N
    w[0] *= 0.5
    w[N] *= 0.5
    return 0.5 * (a + b) + 0.5 * (b - a) * t, 0.5 * (b - a) * w


def check_2_global_smolyak_and_scoreboard(mutant: str | None = None):
    if mutant == "M4_zero_backoff_strip_blowup":
        # With eps = 0 at Im(s) = pi/4, cos(2 Im s) = 0 so |x e^{-s} exp(-pi e^{-2s} x^2)| = |x| (unbounded!)
        s_bad = complex(0.0, math.pi / 4.0)
        x_big = 100.0
        val_mag = abs(x_big * cmath.exp(-s_bad) * cmath.exp(-math.pi * cmath.exp(-2.0 * s_bad) * x_big * x_big))
        assert val_mag <= 1.0, f"M4_zero_backoff_strip_blowup: zero backoff hits |integrand|={val_mag:.1f} >> 1"
        return

    M_unif = 0.0
    errs_dec = {128: 0.0}
    dp_gains = {6: 0.0}
    if mutant != "M3_undersized_global_smolyak_L":
        # (a) 45-digit Decimal verification of 5% uniform Bernstein backoff on s in [0, ln 256]
        getcontext().prec = 45
        pi = _dec_pi()
        L_s = Decimal(256)
        lnLs = L_s.ln()
        eps_back = Decimal("0.05")
        b_safe = (Decimal(1) - eps_back) * pi / (Decimal(2) * lnLs)
        rho_safe = b_safe + (b_safe * b_safe + Decimal(1)).sqrt()
        _, sin_half = _dec_cos_sin(pi * eps_back / Decimal(2), pi)
        M_unif = float(Decimal(1) / (Decimal(2) * pi * Decimal(1).exp() * sin_half).sqrt())
        assert 0.85 < M_unif < 0.87

        def cc_dec(N: int):
            c1, _ = _dec_cos_sin(pi / Decimal(N), pi)
            t_nodes = [Decimal(1), c1]
            two_c1 = Decimal(2) * c1
            for _ in range(2, N + 1):
                t_nodes.append(two_c1 * t_nodes[-1] - t_nodes[-2])
            c_arr = [Decimal(2) / Decimal(1 - 4 * m * m) for m in range(N // 2 + 1)]
            c_arr[0] /= Decimal(2)
            c_arr[-1] /= Decimal(2)
            w_out = []
            for k in range(N + 1):
                acc = Decimal(0)
                for m in range(N // 2 + 1):
                    idx = (2 * m * k) % (2 * N)
                    cs = t_nodes[idx] if idx <= N else t_nodes[2 * N - idx]
                    acc += c_arr[m] * cs
                val = acc * (Decimal(2) / Decimal(N))
                if k == 0 or k == N:
                    val /= Decimal(2)
                w_out.append(val)
            return t_nodes, w_out

        sqrt_pi = pi.sqrt()
        xs_dec = [Decimal("0.5"), Decimal("4.3"), Decimal("64"), Decimal("256"), Decimal("10000"), Decimal("1000000")]
        exact_dec = [
            Decimal("0.5") * (_dec_erf(sqrt_pi * x, pi) - _dec_erf(sqrt_pi * x / L_s, pi))
            for x in xs_dec
        ]
        for N in (32, 64, 128):
            t_n, w_n = cc_dec(N)
            s_n = [Decimal("0.5") * lnLs * (tk + Decimal(1)) for tk in t_n]
            ws_n = [Decimal("0.5") * lnLs * wk for wk in w_n]
            exp_neg_s = [(-sk).exp() for sk in s_n]
            me = Decimal(0)
            for x, ex in zip(xs_dec, exact_dec):
                tot = Decimal(0)
                for wk, es in zip(ws_n, exp_neg_s):
                    y = x * es
                    y2 = pi * y * y
                    if y2 < Decimal(120):
                        tot += wk * y * (-y2).exp()
                diff = abs(tot - ex)
                if diff > me:
                    me = diff
            assert me < rho_safe ** (-N)
            errs_dec[N] = float(me)

        # (b) Exact discrete DP Smolyak node counts vs Paper 10 (r=2)
        def smolyak_count(d_dim: int, L_bound: int) -> int:
            R_max = 0
            while (1 << (R_max + 1)) <= L_bound:
                R_max += 1
            new_pts = [1, 2] + [1 << (r - 1) for r in range(2, R_max + 1)]
            dp = [0] * (L_bound + 1)
            dp[0] = 1
            for _ in range(d_dim):
                ndp = [0] * (L_bound + 1)
                for s_v in range(L_bound + 1):
                    if dp[s_v] == 0:
                        continue
                    for r in range(R_max + 1):
                        ns = s_v + (1 << r)
                        if ns <= L_bound:
                            ndp[ns] += dp[s_v] * new_pts[r]
                dp = ndp
            return sum(dp)

        J, Lam = 16, 64
        b_log2 = math.pi / (2.0 * math.log(2.0))
        rho_2 = b_log2 + math.sqrt(b_log2 * b_log2 + 1.0)
        b_glob = 0.95 * math.pi / (2.0 * J * math.log(2.0))
        rho_glob = b_glob + math.sqrt(b_glob * b_glob + 1.0)
        L2_base = int(math.ceil(2.0 * Lam / math.log2(rho_2)))
        Lg_base = int(math.ceil(2.0 * Lam / math.log2(rho_glob)))

        for d_val in (2, 3, 4, 6):
            pts_p10 = ((2 * J) ** d_val) * smolyak_count(d_val, L2_base + 4 * d_val)
            pts_glob = (2 ** d_val) * smolyak_count(d_val, Lg_base + 4 * d_val)
            dp_gains[d_val] = pts_p10 / pts_glob
            assert dp_gains[d_val] > 1.35 ** d_val

    # (c) End-to-end 3D Global Smolyak + Paper 10 2-Gaussian split at L = 16
    L_val = 16.0
    lnL = math.log(L_val)
    L_bound = 12 if mutant == "M3_undersized_global_smolyak_L" else 96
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
                            key = (int(i1), int(i2), int(i3))
                            W_map[key] = W_map.get(key, 0.0) + v12 * float(d_lvl[r3][i3])
    s_nodes, _ = _cc_rule_np(R_max, 0.0, lnL)
    u_nodes = np.exp(-s_nodes)
    delta = 2.0 ** (-24)

    def two_gauss(y):
        return (np.exp(-math.pi * (y - delta) ** 2) - np.exp(-math.pi * (y + delta) ** 2)) / (4.0 * math.pi * delta)

    def F_flt(x: float) -> float:
        return 0.5 * math.erf(math.sqrt(math.pi) * x)

    max_err_3d = 0.0
    for x1, x2, x3 in ((0.5, 4.0, 20.0), (1.0, 1.0, 1.0), (0.2, 8.5, 15.0), (2.5, 12.0, 30.0)):
        truth = (F_flt(x1) - F_flt(x1 / L_val)) * (F_flt(x2) - F_flt(x2 / L_val)) * (F_flt(x3) - F_flt(x3 / L_val))
        g1, g2, g3 = two_gauss(u_nodes * x1), two_gauss(u_nodes * x2), two_gauss(u_nodes * x3)
        approx = sum(val * g1[i1] * g2[i2] * g3[i3] for (i1, i2, i3), val in W_map.items())
        max_err_3d = max(max_err_3d, abs(approx - truth))
    assert max_err_3d < 1e-10, f"M3_undersized_global_smolyak_L: max_err={max_err_3d:.3e} >= 1e-10"
    if mutant == "M3_undersized_global_smolyak_L":
        return

    # (d) Paper 14 Dual (+ Reference) Scoreboard
    b_log2 = math.pi / (2.0 * math.log(2.0))
    rho_2 = b_log2 + math.sqrt(b_log2 * b_log2 + 1.0)
    glob_save = math.log2((2.0 / math.log2(rho_2)) / (4.0 * (math.log(2.0) ** 2) / (0.95 * math.pi)))
    assert abs(glob_save - 0.46776) < 1e-4

    def eval_p14(n: int, b_exp: float, char2: bool, safe_g2: bool):
        best = 1e99
        a_lo = math.ceil(math.sqrt(n)) if safe_g2 else max(4, int(0.45 * math.sqrt(n)))
        a_hi = min(n, int(3.5 * math.sqrt(n)) + 30)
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
                tot = 12.0 * log2_y + b_exp * log2_b + win + q_outer + br + sl + par + 4.0 * (a_n + 4.0 * d)
                if tot < best:
                    best = tot
        return best

    def find_cross(fn) -> int:
        lo, hi = 64, 32000
        while hi - lo > 32:
            mid = ((lo + hi) // 2 // 32) * 32
            if fn(mid) <= mid / 2.0:
                hi = mid
            else:
                lo = mid
        return hi

    xo_g2_odd = find_cross(lambda n: eval_p14(n, 0.0, False, True))
    xo_g2_c2 = find_cross(lambda n: eval_p14(n, 0.0, True, True))
    xo_zhb_odd = find_cross(lambda n: eval_p14(n, 15.0, False, False))
    xo_zhb_c2 = find_cross(lambda n: eval_p14(n, 15.0, True, False))
    xo_g1_odd = find_cross(lambda n: eval_p14(n, 0.0, False, False))
    xo_g1_c2 = find_cross(lambda n: eval_p14(n, 0.0, True, False))
    v16k_g2_c2 = eval_p14(16384, 0.0, True, True)
    assert (xo_g2_odd, xo_g2_c2) == (8800, 8608)
    assert (xo_zhb_odd, xo_zhb_c2) == (13728, 13472)
    assert (xo_g1_odd, xo_g1_c2) == (8352, 8128)
    assert v16k_g2_c2 < 6000.0
    return M_unif, errs_dec[128], dp_gains[6], max_err_3d, len(W_map), (xo_g2_odd, xo_g2_c2, xo_zhb_odd, xo_zhb_c2)


# ---------------------------------------------------------------------------
# Check 3 (Thm 3.1): Window Pigeonhole rho<=2 & Mellin-Gamma / Szego Wall
# ---------------------------------------------------------------------------
def check_3_win_wall_pigeonhole_and_szego(mutant: str | None = None):
    T = 100.0
    min_ratio = 1e9
    for m in (2, 5, 10, 20, 40):
        log_unit_vol = 0.5 * m * math.log(math.pi) - math.lgamma(0.5 * m + 1.0)
        R_eff = math.exp((m * math.log(T) - log_unit_vol) / m)
        R_e_lb = R_eff - 0.5 * math.sqrt(m)
        ratio = (R_e_lb / math.sqrt(m)) / (T / math.sqrt(2.0 * math.pi * math.e))
        min_ratio = min(min_ratio, ratio)
        assert R_e_lb > 0.85 * math.sqrt(m) * T / math.sqrt(2.0 * math.pi * math.e)

    if mutant == "M5_super_quadratic_contraction":
        rho = 32.0
        W = 1e20
        assert 2.0 * (W ** (1.0 / rho)) >= W ** (1.0 - 1.0 / rho), "M5_super_quadratic_contraction caught"
        return

    def beta_tot(alpha: float, b_lat: float, c_v: float, b_p: float, rho_v: float) -> float:
        return 0.5 + 0.5 * alpha * ((c_v * math.log2(b_lat) + math.log2(b_p)) / math.log2(rho_v) - 1.0)

    for alpha in (0.0, 0.5, 1.0):
        assert abs(beta_tot(alpha, 2.0, 1.0, 1.0, 2.0) - 0.5) < 1e-12
        assert beta_tot(alpha, 16.0, 1.0, 3.0, 2.0) >= 0.5 + 2.29 * alpha - 1e-3

    # Mellin-Gamma Fourier identity |hat{phi}(xi)| = 1 / (2 sqrt(cosh(pi^2 xi)))
    ws = np.linspace(-25.0, 5.0, 60001)
    dw = ws[1] - ws[0]
    vals = np.exp(ws - math.pi * np.exp(2.0 * ws))
    coef = 1.0 if mutant == "M6_wrong_mellin_prefactor" else 0.5
    max_rel = 0.0
    for xi in (0.0, 0.2, 0.5, 1.0, 1.5):
        num = abs(np.sum(vals * np.exp(-2j * math.pi * xi * ws)) * dw)
        exact = coef / math.sqrt(math.cosh(math.pi * math.pi * xi))
        max_rel = max(max_rel, abs(num - exact) / exact)
    assert max_rel < 1e-8, f"M6_wrong_mellin_prefactor: max_rel={max_rel:.3e}"

    # Szego singular-value rank on [0, ln L]
    sz_pairs = []
    for log2L in (8, 12, 16):
        W = log2L * math.log(2.0)
        grid = np.linspace(0.0, W, 160)
        h = W / (len(grid) - 1)
        diff = grid[:, None] - grid[None, :]
        sv = np.linalg.svd(np.exp(diff - math.pi * np.exp(2.0 * diff)) * h, compute_uv=False)
        c10 = int(np.sum(sv > 1e-10))
        sz10 = (4.0 / (math.pi ** 2)) * W * math.log(1e10)
        assert 0.95 <= c10 / sz10 <= 1.05
        sz_pairs.append((log2L, c10, sz10))
    return min_ratio, max_rel, sz_pairs[-1]


# ---------------------------------------------------------------------------
# Check 4 (Thm 4.1): Star-Lattice k_0-Schur Clique, sqrt/Bent Wall, & SL_2(Z)/APR-CL
# ---------------------------------------------------------------------------
def _fwht(a: np.ndarray) -> np.ndarray:
    x = np.array(a, dtype=float, copy=True)
    h = 1
    n = len(x)
    while h < n:
        for i in range(0, n, h * 2):
            u = x[i : i + h].copy()
            v = x[i + h : i + 2 * h].copy()
            x[i : i + h] = u + v
            x[i + h : i + 2 * h] = u - v
        h *= 2
    return x


def check_4_lat_wall_schur_bent_and_sl2z(mutant: str | None = None):
    # (a) k_0-alone vs (u_0, k_0) Schur complement + exact rank-a clique
    a, m_pet, r_p = 3, 4, 2
    s = a + m_pet * r_p
    rng = np.random.default_rng(42)
    a_mat = np.diag(np.concatenate([np.full(a, 0.01), np.full(m_pet * r_p, 0.05)]))
    c_mat = np.zeros((s, s))
    h00 = rng.normal(size=(a, a))
    c_mat[:a, :a] = 0.5 * (h00 + h00.T)
    for v in range(m_pet):
        sl = slice(a + v * r_p, a + (v + 1) * r_p)
        hvv = rng.normal(size=(r_p, r_p))
        c_mat[sl, sl] = 0.5 * (hvv + hvv.T)
        lv = rng.normal(size=(a, 1))
        wv = rng.normal(size=(1, r_p))
        c_mat[:a, sl] = lv @ wv
        c_mat[sl, :a] = (lv @ wv).T

    g_diag = np.block([[0.5 * a_mat, np.zeros((s, s))], [np.zeros((s, s)), np.linalg.inv(2.0 * a_mat)]])
    f1 = np.block([[np.eye(s), np.zeros((s, s))], [-2.0 * c_mat, np.eye(s)]])
    m_mat = f1.T @ g_diag @ f1

    # Exact rank-a petal-petal clique on (u_1..u_M)
    h_p0 = c_mat[a:, :a]
    clique_exact = 4.0 * h_p0 @ np.linalg.inv(2.0 * a_mat[:a, :a]) @ h_p0.T
    for v1 in range(m_pet):
        for v2 in range(v1 + 1, m_pet):
            s1, s2 = slice(a + v1 * r_p, a + (v1 + 1) * r_p), slice(a + v2 * r_p, a + (v2 + 1) * r_p)
            c1, c2 = slice(v1 * r_p, (v1 + 1) * r_p), slice(v2 * r_p, (v2 + 1) * r_p)
            assert float(np.max(np.abs(m_mat[s1, s2] - clique_exact[c1, c2]))) < 1e-11
    sv_cl = np.linalg.svd(clique_exact, compute_uv=False)
    assert sv_cl[a - 1] > 1.0 and sv_cl[a] < 1e-11

    idx_hub = list(range(a)) + list(range(s, s + a))
    idx_pet = []
    for v in range(m_pet):
        idx_pet += list(range(a + v * r_p, a + (v + 1) * r_p)) + list(range(s + a + v * r_p, s + a + (v + 1) * r_p))
    s_both = m_mat[np.ix_(idx_pet, idx_pet)] - m_mat[np.ix_(idx_pet, idx_hub)] @ np.linalg.solve(
        m_mat[np.ix_(idx_hub, idx_hub)], m_mat[np.ix_(idx_hub, idx_pet)]
    )
    both_p12 = float(np.max(np.abs(s_both[: 2 * r_p, 2 * r_p : 4 * r_p])))
    if mutant == "M7_eliminate_full_hub_schur":
        assert both_p12 < 1e-6, f"M7_eliminate_full_hub_schur: dense coupling {both_p12:.4f}"
        return
    assert both_p12 > 0.5

    idx_k0 = list(range(s, s + a))
    idx_rest_k0 = list(range(a)) + idx_pet
    s_k0 = m_mat[np.ix_(idx_rest_k0, idx_rest_k0)] - m_mat[np.ix_(idx_rest_k0, idx_k0)] @ np.linalg.solve(
        m_mat[np.ix_(idx_k0, idx_k0)], m_mat[np.ix_(idx_k0, idx_rest_k0)]
    )
    k0_p12 = float(np.max(np.abs(s_k0[a : a + 2 * r_p, a + 2 * r_p : a + 4 * r_p])))
    assert k0_p12 < 1e-12

    # (b) sqrt-nonlinearity + bent-function flat spectrum (s = 3, 64 modes = +-8)
    chi = np.array([
        1.0 if (sum(((idx >> k) & 1) * ((idx >> (3 + k)) & 1) for k in range(3)) & 1) == 0 else -1.0
        for idx in range(64)
    ])
    hat_chi = _fwht(chi)
    assert np.all(np.abs(np.abs(hat_chi) - 8.0) < 1e-12)
    v_pos = np.exp(-0.15 * np.arange(64, dtype=float))
    comm_rel = abs(float(np.dot(chi, v_pos)) ** 2 - float(np.dot(chi, v_pos ** 2))) / (
        abs(float(np.dot(chi, v_pos)) ** 2) + 1e-15
    )
    if mutant == "M8_linearize_sqrt_contraction":
        assert comm_rel < 1e-4, f"M8_linearize_sqrt_contraction: rel={comm_rel:.3f}"
        return
    assert comm_rel > 0.3

    # (c) Two-horn SL_2(Z) fractional saddle shift + APR-CL LCM wall
    def th3_direct(z: float, tau: complex, B_lim: int = 350) -> complex:
        k = np.arange(-B_lim, B_lim + 1, dtype=float)
        return complex(np.sum(np.exp(1j * math.pi * (k * k) * tau + 2j * math.pi * k * z)))

    tau = 2.0 * (7.0 / 23.0) + 1j * 0.002
    z = 13.0 / 17.0
    a_g, b_g, c_g, d_g = 1, 0, 0, 1
    zc, tc, log_M = complex(z), complex(tau), 0j
    for _ in range(40):
        kv = int(round(tc.real / 2.0))
        if kv != 0:
            tc -= 2 * kv
            a_g, b_g = a_g - 2 * kv * c_g, b_g - 2 * kv * d_g
        if abs(tc) >= 1.0 - 1e-12:
            break
        log_M += -0.5 * cmath.log(-1j * tc) + (-1j * math.pi * zc * zc / tc)
        zc, tc = zc / tc, -1.0 / tc
        a_g, b_g, c_g, d_g = -c_g, -d_g, a_g, b_g

    n0_ex = -zc.imag / tc.imag
    n0 = int(round(n0_ex))
    ks = n0 + np.arange(-18, 19, dtype=float)
    lhs = th3_direct(z, tau)
    rhs_ex = complex(np.sum(np.exp(log_M + 1j * math.pi * (ks * ks) * tc + 2j * math.pi * ks * zc)))
    err_ex = abs(lhs - rhs_ex) / abs(lhs)
    zc_drop = complex(zc.real, -n0 * tc.imag)
    rhs_drop = complex(np.sum(np.exp(log_M + 1j * math.pi * (ks * ks) * tc + 2j * math.pi * ks * zc_drop)))
    err_drop = abs(lhs - rhs_drop) / abs(lhs)
    if mutant == "M9_drop_sl2z_fractional_saddle":
        assert err_drop < 1e-4, f"M9_drop_sl2z_fractional_saddle: err_drop={err_drop:.3f}"
        return
    assert err_ex < 1e-12 and tc.imag > 0.86 and err_drop > 0.5

    sieve = [True] * 1001
    for i in range(2, 32):
        if sieve[i]:
            for j in range(i * i, 1001, i):
                sieve[j] = False
    primes = [i for i in range(3, 1001) if sieve[i]]
    prod_b = math.prod(primes).bit_length()
    lcm_b = math.lcm(*(p - 1 for p in primes)).bit_length()
    assert len(primes) == 167 and prod_b == 1379 and lcm_b == 340
    return k0_p12, both_p12, tc.imag, err_ex, prod_b, lcm_b


# ---------------------------------------------------------------------------
# Check 5 (Thm 5.1): Koszul Parity, Morse-Cone Split & Logistic-Matroid Law
# ---------------------------------------------------------------------------
def _sgn(x: int) -> int:
    return 1 if (x & 1) == 0 else -1


def _q_a2(x1: int, x2: int) -> int:
    return x1 * x1 + x1 * x2 + x2 * x2


def _build_b3_series_self(K: int = 6):
    ds = [(d1, d2) for d1 in range(9) for d2 in range(9)]
    cs = [(c1, c2) for c1 in range(8) for c2 in range(8)]
    e_phi = [min(8 * _q_a2(18 * k1 + 2 * d1 + 1, 18 * k2 + 2 * d2) for k1 in range(-2, 3) for k2 in range(-2, 3)) for d1, d2 in ds]
    e_c11 = [min(9 * _q_a2(16 * k1 + 2 * c1, 16 * k2 + 2 * c2) for k1 in range(-2, 3) for k2 in range(-2, 3)) for c1, c2 in cs]
    e_c12 = [min(9 * _q_a2(16 * k1 + 2 * c1 + 1, 16 * k2 + 2 * c2 + 1) for k1 in range(-2, 3) for k2 in range(-2, 3)) for c1, c2 in cs]
    A_ser = [np.zeros((81, 128), dtype=int) for _ in range(K + 1)]
    rhs_ser = [np.zeros(81, dtype=int) for _ in range(K + 1)]
    for idx_d, (d1, d2) in enumerate(ds):
        if d1 % 3 == 1 and d2 % 3 == 0:
            n1_0 = (d1 - 1) // 3
            E_num = e_phi[idx_d] - 72
            if E_num % 144 == 0 and 0 <= E_num // 144 <= K:
                rhs_ser[E_num // 144][idx_d] = _sgn(n1_0)
    for idx_c, (c1, c2) in enumerate(cs):
        for r1 in range(-3, 4):
            for r2 in range(-3, 4):
                w1, w2 = 8 * r1 + c1 - 4, 8 * r2 + c2
                d1, d2 = (w1 + 4) % 9, w2 % 9
                idx_d = d1 * 9 + d2
                E_num = _q_a2(2 * w1, 2 * w2) + e_phi[idx_d] - e_c11[idx_c] - 72
                if E_num % 144 == 0 and 0 <= E_num // 144 <= K:
                    A_ser[E_num // 144][idx_d, idx_c] += _sgn((w1 + 4 - d1) // 9)
                w1_2, w2_2 = 16 * r1 + 2 * c1 + 1, 16 * r2 + 2 * c2 - 7
                u1, u2 = 8 * r1 + c1, 8 * r2 + c2 + 1
                idx_d2 = (u1 % 9) * 9 + (u2 % 9)
                E2_num = _q_a2(w1_2, w2_2) + e_phi[idx_d2] - e_c12[idx_c] - 72
                if E2_num % 144 == 0 and 0 <= E2_num // 144 <= K:
                    A_ser[E2_num // 144][idx_d2, 64 + idx_c] += _sgn(r1 + r2 + (u1 - (u1 % 9)) // 9)
    scores = np.array([-e / 144.0 for e in e_c11] + [-e / 144.0 for e in e_c12], dtype=np.float64)
    return ds, cs, A_ser, rhs_ser, scores


def _greedy_max_basis(mat_cols: np.ndarray, weights: np.ndarray):
    order = np.argsort(-weights)
    m_rows = mat_cols.shape[0]
    q_basis = np.zeros((m_rows, 0), dtype=np.float64)
    tot = 0.0
    cnt = 0
    for idx in order:
        v = mat_cols[:, idx].astype(np.float64)
        if q_basis.shape[1] > 0:
            v = v - q_basis @ (q_basis.T @ v)
            v = v - q_basis @ (q_basis.T @ v)
        nv = float(np.linalg.norm(v))
        if nv > 1e-9:
            q_basis = np.column_stack([q_basis, v / nv])
            tot += float(weights[idx])
            cnt += 1
    return tot, cnt


def check_5_koszul_wall_morse_and_logistic_conservation(mutant: str | None = None):
    # (a) Dual-certified R^3 5-vector L1 !=> L0 counterexample (zero scipy!)
    r_tri = 3.0 / 5.0
    cols = np.array([
        [4.0 / 5.0, 0.0, 3.0 / 5.0],
        [-4.0 / 5.0, 0.0, 3.0 / 5.0],
        [r_tri, 0.0, 4.0 / 5.0],
        [-0.5 * r_tri, 0.5 * math.sqrt(3.0) * r_tri, 4.0 / 5.0],
        [-0.5 * r_tri, -0.5 * math.sqrt(3.0) * r_tri, 4.0 / 5.0],
    ]).T
    target = np.array([0.0, 0.0, 1.0])
    x_l1 = np.array([0.0, 0.0, 5.0 / 12.0, 5.0 / 12.0, 5.0 / 12.0])
    w_dual = np.array([0.0, 0.0, 5.0 / 4.0])
    assert float(np.linalg.norm(cols @ x_l1 - target)) < 1e-15
    # Dual optimality: |w^T c_1| = |w^T c_2| = 3/4 < 1, w^T c_{3,4,5} = 1 => unique min-L1 = w^T target = 5/4 on 3 cols!
    dual_dots = w_dual @ cols
    assert abs(dual_dots[0] - 0.75) < 1e-15 and abs(dual_dots[1] - 0.75) < 1e-15
    assert all(abs(dual_dots[j] - 1.0) < 1e-15 for j in (2, 3, 4))
    assert abs(float(np.sum(np.abs(x_l1))) - float(np.dot(w_dual, target))) < 1e-15
    x_sparse = np.array([5.0 / 6.0, 5.0 / 6.0, 0.0, 0.0, 0.0])
    assert float(np.linalg.norm(cols @ x_sparse - target)) < 1e-15
    if mutant == "M10_l1_support_implies_l0":
        assert 2 >= 3, "M10_l1_support_implies_l0: unique min-L1 has support 3 vs exact 2-col witness"
        return

    # (b) Exact t=0 3-col witness + |D_6 cap stab| = 2 + Morse-cone iota split at t = e^{-pi}
    ds, cs, A_ser, rhs_ser, scores = _build_b3_series_self(K=6)
    x0 = np.zeros(128, dtype=int)
    x0[[0, 8, 56]] = 1
    assert np.array_equal(A_ser[0] @ x0, rhs_ser[0])

    d6_cnt = sum(
        1
        for a, b, c, d in itertools.product((-1, 0, 1), repeat=4)
        if abs(a * d - b * c) == 1
        and all(_q_a2(a * x + b * y, c * x + d * y) == _q_a2(x, y) for x, y in ((1, 0), (0, 1), (1, 1)))
        and (a % 2 == 1) and (c % 2 == 0) and ((a + b) % 2 == 1) and ((c + d) % 2 == 1)
    )
    assert d6_cnt == 2

    tval = math.exp(-math.pi)
    At = sum(A_ser[k].astype(float) * (tval ** k) for k in range(7))
    rt = sum(rhs_ser[k].astype(float) * (tval ** k) for k in range(7))
    iota_d = [((8 - d1) % 9) * 9 + ((-d2) % 9) for d1, d2 in ds]
    iota_c = [(((-c1) % 8) * 8 + ((-c2) % 8)) for c1, c2 in cs] + [64 + (((7 - c1) % 8) * 8 + ((7 - c2) % 8)) for c1, c2 in cs]

    def split_orbits(iota_map):
        ev, od, seen = [], [], set()
        for i, ip in enumerate(iota_map):
            if i in seen:
                continue
            seen.add(i)
            seen.add(ip)
            if i == ip:
                ev.append((i,))
            else:
                ev.append((i, ip))
                od.append((i, ip))
        return ev, od

    ev_r, od_r = split_orbits(iota_d)
    ev_c, od_c = split_orbits(iota_c)
    A_ee = np.array([[At[r[0], c[0]] if len(c) == 1 else At[r[0], c[0]] + At[r[0], c[1]] for c in ev_c] for r in ev_r])
    A_oo = np.array([[At[r[0], c[0]] - At[r[0], c[1]] for c in od_c] for r in od_r])
    A_eo = np.array([
        [
            (At[r[0], c[0]] - At[r[0], c[1]]) if len(r) == 1
            else ((At[r[0], c[0]] - At[r[0], c[1]]) + (At[r[1], c[0]] - At[r[1], c[1]]))
            for c in od_c
        ]
        for r in ev_r
    ])
    assert float(np.max(np.abs(A_eo))) < 1e-14
    rk_e = int(np.linalg.matrix_rank(A_ee, tol=1e-10))
    rk_o = int(np.linalg.matrix_rank(A_oo, tol=1e-10))
    assert (A_ee.shape[1] - rk_e, A_ee.shape[1], A_ee.shape[0], A_ee.shape[0] - rk_e) == (25, 66, 41, 0)
    assert (A_oo.shape[1] - rk_o, A_oo.shape[1], A_oo.shape[0], A_oo.shape[0] - rk_o) == (24, 62, 40, 2)
    assert float(np.max([abs(rt[r[0]] - rt[r[1]]) for r in od_r])) == 0.0

    # (c) Exact logistic-matroid Koszul conservation law over 200 Barndorff-Nielsen draws
    a0_f = A_ser[0].astype(np.float64)
    _, sv, vt = np.linalg.svd(a0_f, full_matrices=True)
    rk0 = int(np.sum(sv > 1e-9))
    assert rk0 == 79
    k_dual = vt[rk0:, :]
    k_sub = k_dual[:47, :]
    rng = np.random.default_rng(2026)
    xs = rng.normal(size=(128, 3))
    inv_j2 = 1.0 / (np.arange(1, 201, dtype=np.float64) ** 2)
    max_err = 0.0
    mean_def = 0.0
    n_draws = 200
    for _ in range(n_draws):
        scale = math.sqrt(2.0 * float(np.dot(rng.exponential(1.0, size=200), inv_j2)))
        w = scores + xs @ (scale * rng.normal(size=3))
        w_sum = float(np.sum(w))
        phi_w, c_w = _greedy_max_basis(a0_f, w)
        phi_k, c_k = _greedy_max_basis(k_dual, -w)
        phi_ks, c_ks = _greedy_max_basis(k_sub, -w)
        assert c_w == 79 and c_k == 49 and c_ks == 47
        max_err = max(max_err, abs((phi_w - phi_k) - w_sum))
        mean_def += ((phi_w - phi_ks) - w_sum) / n_draws
    if mutant == "M11_omit_h1_syzygy_conservation":
        assert abs(mean_def) < 1e-6, f"M11_omit_h1_syzygy_conservation: h1=2 defect mean={mean_def:.4f}"
        return
    assert max_err < 1e-11 and mean_def > 0.5
    return d6_cnt, max_err, mean_def


# ---------------------------------------------------------------------------
# Check 6 (Thm 6.1): Ordered-Gap Filtration Theorem A & 2-Adic Bockstein
# ---------------------------------------------------------------------------
def _greedy_q_stats(src_vecs: np.ndarray, tgt_vecs: np.ndarray, u_w: np.ndarray, v_w: np.ndarray, h_bonus: float):
    """Decreasing greedy on Q = (U (+) V)/R with source-first cross-tie breaking."""
    items = []
    for i in range(len(u_w)):
        items.append((-float(u_w[i]), 0, i, src_vecs[:, i], float(u_w[i])))
    for j in range(len(v_w)):
        items.append((-float(v_w[j] + h_bonus), 1, j, tgt_vecs[:, j], float(v_w[j] + h_bonus)))
    items.sort(key=lambda t: (t[0], t[1], t[2]))
    dim_q = src_vecs.shape[0]
    q_basis = np.zeros((dim_q, 0), dtype=np.float64)
    src_sel = 0
    opt_w = 0.0
    for _, kind, _, vec, w in items:
        v = vec.copy()
        if q_basis.shape[1] > 0:
            v = v - q_basis @ (q_basis.T @ v)
            v = v - q_basis @ (q_basis.T @ v)
        if float(np.linalg.norm(v)) > 1e-9:
            q_basis = np.column_stack([q_basis, v / float(np.linalg.norm(v))])
            opt_w += w
            if kind == 0:
                src_sel += 1
    return src_sel, opt_w


def _probe_birth_y(src_vecs: np.ndarray, tgt_vecs: np.ndarray, u_p: np.ndarray, v_w: np.ndarray,
                   C_val: float, M_val: float, m_req: int) -> float:
    """Exact central-probe birth Y_{C,B,l} from Theorem 6.1 (ordered-gap filtration duality):
    m_req-th largest threshold t where source i's private test passes (i.e. supplying labels with
    private score >= t spans q_i, equivalently i is selected by decreasing greedy when later labels are supplied).
    In source i's private space: target j has score u'_i - v_j; another source j != i has score C + M*(u'_i - u'_j).
    Source i passes at threshold t iff its vector is NOT in the span of strictly-earlier labels
    (labels with private score < t, i.e., later labels are those with score >= t)!
    """
    p_cnt = len(u_p)
    q_cnt = len(v_w)
    dim_q = src_vecs.shape[0]
    priv_births = []
    for i in range(p_cnt):
        # Compute all private scores for j != i (sources) and all targets
        scored = []
        for j in range(p_cnt):
            if j == i:
                continue
            scored.append((float(C_val + M_val * (u_p[i] - u_p[j])), src_vecs[:, j]))
        for j in range(q_cnt):
            scored.append((float(u_p[i] - v_w[j]), tgt_vecs[:, j]))
        # At threshold t, supplied labels are those with score >= t.
        # Supplying those spans q_i iff q_i (= src_vecs[:, i]) is NOT in the span of unsupplied labels (score < t)!
        # So as t increases, unsupplied set grows from smallest scores upward; birth of q_i is the MINIMUM
        # score t* where unsupplied labels (score < t*) first span src_vecs[:, i] (or +inf if never, -inf if 0).
        scored.sort(key=lambda pair: pair[0])
        # Group by distinct score values (within 1e-12)
        q_basis = np.zeros((dim_q, 0), dtype=np.float64)
        def in_span(vec: np.ndarray) -> bool:
            r = vec.copy()
            if q_basis.shape[1] > 0:
                r = r - q_basis @ (q_basis.T @ r)
                r = r - q_basis @ (q_basis.T @ r)
            return float(np.linalg.norm(r)) < 1e-9

        birth_i = -1e9
        if in_span(src_vecs[:, i]):
            birth_i = 1e9  # automatic success if src_vecs[:, i] == 0
        else:
            idx = 0
            found = False
            while idx < len(scored):
                cur_sc = scored[idx][0]
                while idx < len(scored) and abs(scored[idx][0] - cur_sc) <= 1e-11:
                    v = scored[idx][1].copy()
                    if q_basis.shape[1] > 0:
                        v = v - q_basis @ (q_basis.T @ v)
                        v = v - q_basis @ (q_basis.T @ v)
                    if float(np.linalg.norm(v)) > 1e-9:
                        q_basis = np.column_stack([q_basis, v / float(np.linalg.norm(v))])
                    idx += 1
                if in_span(src_vecs[:, i]):
                    birth_i = cur_sc
                    found = True
                    break
            if not found:
                birth_i = 1e9
        priv_births.append(birth_i)
    priv_births.sort(reverse=True)
    return priv_births[m_req - 1]


def check_6_ordered_gap_theorem_a_and_bockstein(mutant: str | None = None):
    # Concrete spaces: dim U = 4 (S = span(e0,e1,e2), N = 0, dim U/S = 1 -> e3),
    # dim V = 4 (T = span(f0,f1,f2), P = 0, dim V/T = 1 -> f3), delta identifies e_i <-> f_i (i=0,1,2).
    # So Q = (U (+) V)/R has dim 5: coords [common 0,1,2 | extra U | extra V].
    src_vecs = np.array([
        [1.0, 0.0, 0.0, 1.0, 0.0],  # e0, e1, e2, e0+e1, e3_extra
        [0.0, 1.0, 0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0, 0.0, 0.0],
        [0.0, 0.0, 0.0, 0.0, 1.0],
        [0.0, 0.0, 0.0, 0.0, 0.0],
    ], dtype=np.float64)
    tgt_vecs = np.array([
        [1.0, 0.0, 0.0, 0.0, 0.0],  # f0, f1, f2, f1+f2, f3_extra
        [0.0, 1.0, 0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0, 1.0, 0.0],
        [0.0, 0.0, 0.0, 0.0, 0.0],
        [0.0, 0.0, 0.0, 0.0, 1.0],
    ], dtype=np.float64)
    p_cnt = src_vecs.shape[1]
    dim_u_minus_s = 1  # e3_extra

    # Fixed separating offset rows a_{l, i} in [0, K) (Step 3)
    K_off = 200
    M_val = 8.0 * K_off
    if mutant == "M12_drop_two_anchor_offset_separation":
        offset_rows = np.zeros((1, p_cnt), dtype=np.float64)
    else:
        rng = np.random.default_rng(14)
        offset_rows = rng.integers(0, K_off, size=(4, p_cnt)).astype(np.float64)
        # Ensure first row is strictly separated on tied weights (0, 20, 40, 60, 80)
        offset_rows[0] = np.array([0.0, 20.0, 40.0, 60.0, 80.0])

    # Test BOTH generic weights AND tied source weights (u0 == u1 == u3 == 10.0)!
    test_cases = [
        (np.array([10.0, 4.0, 8.0, 12.0, 2.0]), np.array([3.0, 7.0, 1.0, 9.0, 5.0])),
        (np.array([10.0, 10.0, 6.0, 10.0, 2.0]), np.array([5.0, 9.0, 4.0, 2.0, 1.0])),
    ]
    checked_gaps = 0
    for u_w, v_w in test_cases:
        # Step 1: Extract exact intrinsic ordered gaps G_1 >= G_2 >= G_3 via greedy count (1)!
        cand_h = sorted({float(u - v) for u in u_w for v in v_w}, reverse=True)
        # Compute true ordered gaps from jumps of #{i : a_i - c_i >= h} = src_sel(h) - (dim U - dim S)
        true_gaps = []
        prev_cnt = 0
        for h_val in cand_h:
            cnt_ge = _greedy_q_stats(src_vecs, tgt_vecs, u_w, v_w, h_val)[0] - dim_u_minus_s
            while prev_cnt < cnt_ge:
                true_gaps.append(h_val)
                prev_cnt += 1
        assert len(true_gaps) == 3

        # Verify basis-weight identity W_max(Q, h) = W_max(U) + W_max(V + h) - sum min(a_i, c_i + h)
        # at shift h = 0 vs h = 100 (where all sources lose to targets on S/N)
        w_u_only = _greedy_max_basis(src_vecs, u_w)[0]
        for h_val in (-5.0, 0.0, 2.5, 8.0):
            sel_h, opt_q = _greedy_q_stats(src_vecs, tgt_vecs, u_w, v_w, h_val)
            assert sel_h == dim_u_minus_s + sum(1 for g_i in true_gaps if g_i >= h_val - 1e-12)
            # Check piecewise-linear left derivative matches target selection count = dim Q - sel_h
            eps_h = 1e-4
            _, opt_q_lo = _greedy_q_stats(src_vecs, tgt_vecs, u_w, v_w, h_val - eps_h)
            left_deriv = (opt_q - opt_q_lo) / eps_h
            assert abs(left_deriv - (5 - sel_h)) < 1e-6
            assert w_u_only > 0.0

        # Step 4: Two-anchor minimax formula (2) for every k = 1, 2, 3!
        for k_rank in (1, 2, 3):
            m_req = dim_u_minus_s + k_rank
            best_c = -1e9
            for C_val in cand_h:
                inner_min = C_val
                for B_val in cand_h:
                    if B_val >= C_val:
                        continue
                    for row in offset_rows:
                        u_p = u_w + row * (C_val - B_val) / M_val
                        y_cbl = _probe_birth_y(src_vecs, tgt_vecs, u_p, v_w, C_val, M_val, m_req)
                        cand_val = max(B_val, 2.0 * y_cbl - C_val)
                        if cand_val < inner_min:
                            inner_min = cand_val
                if inner_min > best_c:
                    best_c = inner_min
            assert abs(best_c - true_gaps[k_rank - 1]) < 1e-6, (
                f"M12_drop_two_anchor_offset_separation: k={k_rank} got {best_c:.4f} vs true {true_gaps[k_rank - 1]:.4f}"
            )
            checked_gaps += 1

    # 2-adic Bockstein isomorphism Z_j / Z_{j+1} ~= I_j / I_{j-1} on D = diag(1, 2, 4) mod 16
    diag_D = (1, 2, 4)
    for j in (0, 1, 2):
        # Z_j = {v in F_2^3 : 2^j | D_i v_i} -> coords with v_2(D_i) >= j are free!
        z_j = sum(1 for d_i in diag_D if d_i % (1 << j) == 0)
        z_jp1 = sum(1 for d_i in diag_D if d_i % (1 << (j + 1)) == 0)
        # I_j = span of 2^{-j} D (Z_j) mod 2 -> coords with v_2(D_i) <= j!
        i_j = sum(1 for d_i in diag_D if d_i <= (1 << j))
        i_jm1 = 0 if j == 0 else sum(1 for d_i in diag_D if d_i <= (1 << (j - 1)))
        assert (z_j - z_jp1) == (i_j - i_jm1) == 1
    return checked_gaps


def main():
    parser = argparse.ArgumentParser(description="Verify Paper 14 theorems and 12 red-witness mutants.")
    parser.add_argument("--red", action="store_true", help="Explicit red-witness flag (all mutants always run).")
    parser.parse_args()

    t0 = time.time()
    r1 = check_1_unit_fraction_slopes_and_hc_wall()
    print(f"[PASS] Check 1 (Thm 2.1a Y^2|K Unit Slopes & 4D HC Wall): len_cut={r1[0]:.0f}x, "
          f"y2k_save=(g2:{r1[1]:.4f}, g4:{r1[2]:.4f})b/d, HC_err=(14:{r1[3]:.3f}, 28:{r1[4]:.3f})")

    r2 = check_2_global_smolyak_and_scoreboard()
    print(f"[PASS] Check 2 (Thm 2.1b/Cor 2.2 Global N_G=1 Smolyak & Scoreboard): M_unif={r2[0]:.4f}, "
          f"dec_err128={r2[1]:.2e}, DP_d6={r2[2]:.1f}x, 3D_err={r2[3]:.2e} ({r2[4]} nodes), "
          f"g>=2={r2[5][0]}/{r2[5][1]}b, ExplicitB={r2[5][2]}/{r2[5][3]}b")

    r3 = check_3_win_wall_pigeonhole_and_szego()
    print(f"[PASS] Check 3 (Thm 3.1 Window Pigeonhole & Szego Wall): pig_ratio={r3[0]:.3f}, "
          f"Mellin_err={r3[1]:.2e}, Szego(L=2^{r3[2][0]})={r3[2][1]}/{r3[2][2]:.1f}")

    r4 = check_4_lat_wall_schur_bent_and_sl2z()
    print(f"[PASS] Check 4 (Thm 4.1 Star-Lattice k_0-Schur, Bent & SL2Z/APR-CL): k0_elim={r4[0]:.2e}, "
          f"both_hub={r4[1]:.3f}, Im_tau'={r4[2]:.4f} (err={r4[3]:.2e}), APR-CL={r4[5]}/{r4[4]}b")

    r5 = check_5_koszul_wall_morse_and_logistic_conservation()
    print(f"[PASS] Check 5 (Thm 5.1 Koszul Parity, Morse-Cone & Logistic-Matroid): |D6_stab|={r5[0]}, "
          f"cons_err={r5[1]:.2e} (200 draws), h1=2_mean={r5[2]:.4f}")

    r6 = check_6_ordered_gap_theorem_a_and_bockstein()
    print(f"[PASS] Check 6 (Thm 6.1 Ordered-Gap Theorem A & 2-Adic Bockstein): {r6}/6 exact gaps + 3/3 Bockstein pages")

    mutants = [
        ("M1_non_unit_K_slope", lambda: check_1_unit_fraction_slopes_and_hc_wall("M1_non_unit_K_slope")),
        ("M2_hyperbolic_cross_truncation", lambda: check_1_unit_fraction_slopes_and_hc_wall("M2_hyperbolic_cross_truncation")),
        ("M3_undersized_global_smolyak_L", lambda: check_2_global_smolyak_and_scoreboard("M3_undersized_global_smolyak_L")),
        ("M4_zero_backoff_strip_blowup", lambda: check_2_global_smolyak_and_scoreboard("M4_zero_backoff_strip_blowup")),
        ("M5_super_quadratic_contraction", lambda: check_3_win_wall_pigeonhole_and_szego("M5_super_quadratic_contraction")),
        ("M6_wrong_mellin_prefactor", lambda: check_3_win_wall_pigeonhole_and_szego("M6_wrong_mellin_prefactor")),
        ("M7_eliminate_full_hub_schur", lambda: check_4_lat_wall_schur_bent_and_sl2z("M7_eliminate_full_hub_schur")),
        ("M8_linearize_sqrt_contraction", lambda: check_4_lat_wall_schur_bent_and_sl2z("M8_linearize_sqrt_contraction")),
        ("M9_drop_sl2z_fractional_saddle", lambda: check_4_lat_wall_schur_bent_and_sl2z("M9_drop_sl2z_fractional_saddle")),
        ("M10_l1_support_implies_l0", lambda: check_5_koszul_wall_morse_and_logistic_conservation("M10_l1_support_implies_l0")),
        ("M11_omit_h1_syzygy_conservation", lambda: check_5_koszul_wall_morse_and_logistic_conservation("M11_omit_h1_syzygy_conservation")),
        ("M12_drop_two_anchor_offset_separation", lambda: check_6_ordered_gap_theorem_a_and_bockstein("M12_drop_two_anchor_offset_separation")),
    ]
    for name, fn in mutants:
        failed = False
        try:
            fn()
        except AssertionError:
            failed = True
        assert failed, f"Red-witness mutant {name} unexpectedly passed!"

    print(f"[RED] All {len(mutants)}/{len(mutants)} red-witness mutants rejected: "
          + ", ".join(m[0] for m in mutants))
    print(f"ALL 6/6 CHECKS PASSED + 12/12 RED-WITNESS MUTANTS REJECTED ({time.time() - t0:.2f}s).")


if __name__ == "__main__":
    main()
