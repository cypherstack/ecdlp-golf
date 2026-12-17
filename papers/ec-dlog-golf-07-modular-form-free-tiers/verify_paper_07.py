#!/usr/bin/env python3
"""
Standalone verification and red-witness suite for Paper 07:
Modular-Form-Free Subexponential Elliptic-Curve Discrete Logarithms,
Small-Characteristic Zero-CRT Reconstruction, and Physical-Space Window Enumeration.

Usage:
  python3 verify_paper_07.py          # run all theorem checks + all 7 red-witness mutants
  python3 verify_paper_07.py --red    # identical (explicit red-witness flag for harness parity)
"""

import cmath
import math
import sys
import numpy as np


# ---------------------------------------------------------------------------
# Theorem 2.1: Weighted AM-GM Ellipsoid (zero Sec 6 modular forms)
# ---------------------------------------------------------------------------
def check_thm_2_1_amgm(mutant_unweighted=False):
    B, g = 5, 2
    Y = B ** g
    K = Y * Y
    if mutant_unweighted:
        mu_bad, k_bad = K, K
        if not (mu_bad * mu_bad + k_bad * k_bad <= (2 * K) ** 2):
            raise RuntimeError("Unexpected setup failure")
        ratio = abs(mu_bad * k_bad) / (B * K)
        assert ratio <= 2.0, f"M1_unweighted_ball leaked |mu*k|={mu_bad*k_bad} >> B*K={B*K}"
        return

    worst_ratio = 0.0
    for j in range(g + 1):
        w_mu = B ** (2 * (2 * g - j))
        w_k = B ** (2 * j)
        mu_max = max(1, B ** (j + 1) // 2)
        k_max = 2 * K // (B ** j)
        m_ball = w_mu * (mu_max ** 2) + w_k * (k_max ** 2)
        assert m_ball <= 5 * (B ** 2) * (Y ** 4), f"m_ball too large at j={j}"
        max_prod = 0
        for mu in range(0, math.isqrt(m_ball // w_mu) + 1):
            k_lim = math.isqrt((m_ball - w_mu * mu * mu) // w_k)
            if mu * k_lim > max_prod:
                max_prod = mu * k_lim
        amgm_bound = m_ball / (2.0 * (Y ** 2))
        assert max_prod <= amgm_bound + 1e-9
        worst_ratio = max(worst_ratio, max_prod / (B * B * K))
    return worst_ratio


# ---------------------------------------------------------------------------
# Theorem 2.2: Exact N_0 = K * W + 1 degree floor & streaming mod-t^{K+1} Lagrange
# ---------------------------------------------------------------------------
def _poly_mul_trunc(a, b, mod_p, K):
    res = [0] * (K + 1)
    for i, ai in enumerate(a[: K + 1]):
        if not ai:
            continue
        for j in range(min(len(b), K + 1 - i)):
            res[i + j] = (res[i + j] + ai * b[j]) % mod_p
    return res


def _poly_eval(a, x, mod_p):
    val = 0
    for c in reversed(a):
        val = (val * x + c) % mod_p
    return val


def check_thm_2_2_node_floor(mutant_naive_nodes=False):
    p, K, W = 1009, 4, 5
    U = [1, 2, 3, 5, 7]

    truth = [0] * (K + 1)
    cur = [1] + [0] * K
    for _ in range(W + 1):
        for i in range(K + 1):
            truth[i] = (truth[i] + cur[i]) % p
        cur = _poly_mul_trunc(cur, U, p, K)

    def eval_H_hat(lam):
        uv = _poly_eval(U, lam, p)
        s, pw = 0, 1
        for _ in range(W + 1):
            s = (s + pw) % p
            pw = (pw * uv) % p
        return s

    def streaming_lagrange_trunc(nodes):
        P = [1] + [0] * K
        for x in nodes:
            P = _poly_mul_trunc(P, [(-x) % p, 1], p, K)
        acc = [0] * (K + 1)
        for i, xi in enumerate(nodes):
            den = 1
            for j, xj in enumerate(nodes):
                if j != i:
                    den = (den * (xi - xj)) % p
            scale = (eval_H_hat(xi) * pow(den, p - 2, p)) % p
            inv_x = pow(xi, p - 2, p)
            geom = [0] * (K + 1)
            pw = (-inv_x) % p
            for m in range(K + 1):
                geom[m] = pw
                pw = (pw * inv_x) % p
            Li = _poly_mul_trunc(P, geom, p, K)
            for m in range(K + 1):
                acc[m] = (acc[m] + scale * Li[m]) % p
        return acc

    if mutant_naive_nodes:
        rec = streaming_lagrange_trunc(list(range(1, K + 2)))
        assert rec == truth, f"M2_naive_K_plus_1_nodes aliased: {rec} != {truth}"
        return

    rec_exact = streaming_lagrange_trunc(list(range(1, K * W + 2)))
    assert rec_exact == truth
    rec_mid = streaming_lagrange_trunc(list(range(1, 2 * K + 2)))
    assert rec_mid != truth
    return K * W + 1, truth


# ---------------------------------------------------------------------------
# Proposition 2.3: Optimality of unsplit theta=2 among modular-form-free splits
# ---------------------------------------------------------------------------
def check_prop_2_3_theta_splits():
    vals = {}
    for theta in [2.0, 1.0, 2.0 / 3.0, 0.5, 1.0 / 3.0, 0.25]:
        r1 = math.ceil(1.0 / theta - 1e-12)
        r2 = math.ceil(2.0 / theta - 1e-12)
        n_int = 1 + 4 * (r1 - 1) + (r2 - 1)
        beta = 0.5 * n_int
        alpha_fp = (6.0 + 3.0 * theta) if theta >= 1.0 else (2.0 + 5.0 * theta)
        alpha_ext = (8.0 + 3.0 * theta) if theta >= 1.0 else (2.0 + 6.0 * theta)
        c2_fp = 4.0 * alpha_fp * beta
        c2_ext = 4.0 * alpha_ext * beta
        vals[theta] = (c2_fp, c2_ext)
    assert abs(vals[2.0][0] - 24.0) < 1e-12
    assert abs(vals[2.0][1] - 28.0) < 1e-12
    assert abs(vals[1.0][0] - 36.0) < 1e-12
    assert abs(vals[1.0][1] - 44.0) < 1e-12
    for theta, (c2_fp, c2_ext) in vals.items():
        if theta < 2.0:
            assert c2_fp > vals[2.0][0] and c2_ext > vals[2.0][1]
    return vals[2.0], vals[1.0]


# ---------------------------------------------------------------------------
# Theorem 3.1: Characteristic-p Extension-Field F_{p^r} Zero-CRT (p=2 and p=3)
# ---------------------------------------------------------------------------
def _gf2_mul(a, b, mod_poly):
    res = 0
    deg_m = mod_poly.bit_length() - 1
    while b:
        if b & 1:
            res ^= a
        b >>= 1
        a <<= 1
        if a & (1 << deg_m):
            a ^= mod_poly
    return res


def _gf2_pow(a, e, mod_poly):
    res, base = 1, a
    while e > 0:
        if e & 1:
            res = _gf2_mul(res, base, mod_poly)
        base = _gf2_mul(base, base, mod_poly)
        e >>= 1
    return res


def _gf2_poly_eval(coeffs_f2, alpha, mod_poly):
    val, pw = 0, 1
    for c in coeffs_f2:
        if c & 1:
            val ^= pw
        pw = _gf2_mul(pw, alpha, mod_poly)
    return val


def _gfp_mul(a, b, p, mod_poly):
    deg = len(mod_poly) - 1
    res = [0] * (2 * deg - 1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                res[i + j] = (res[i + j] + ai * bj) % p
    for k in range(len(res) - 1, deg - 1, -1):
        c = res[k]
        if c:
            for j in range(deg + 1):
                res[k - deg + j] = (res[k - deg + j] - c * mod_poly[j]) % p
    return tuple(res[:deg])


def _gfp_add(a, b, p):
    return tuple((x + y) % p for x, y in zip(a, b))


def _gfp_pow(a, e, p, mod_poly):
    deg = len(mod_poly) - 1
    res = (1,) + (0,) * (deg - 1)
    base = a
    while e > 0:
        if e & 1:
            res = _gfp_mul(res, base, p, mod_poly)
        base = _gfp_mul(base, base, p, mod_poly)
        e >>= 1
    return res


def check_thm_3_1_charp_zero_crt(mutant_small_field=False):
    # Case 1: F_{2^3} via F_{32} (zero auxiliary CRT primes)
    f_poly = 0b1011
    b0_c, b1_c = [0, 1], [1, 1]
    zs = [(z0, z1) for z0 in range(3) for z1 in range(3)]
    P0 = lambda z: z[0] * z[0] + z[0] * z[1] + 1
    P1 = lambda z: z[1] * z[1] + 1
    D_Z = max(P0(z) + P1(z) for z in zs)

    truth_f2 = 0
    for z in zs:
        truth_f2 ^= _gf2_mul(_gf2_pow(0b10, P0(z), f_poly), _gf2_pow(0b11, P1(z), f_poly), f_poly)

    r, g_poly = (4, 0b10011) if mutant_small_field else (5, 0b100101)
    q_ext = 1 << r
    order = q_ext - 1
    pow_tbl = [0] * order
    log_tbl = {}
    cur = 1
    for k in range(order):
        pow_tbl[k] = cur
        log_tbl[cur] = k
        cur = _gf2_mul(cur, 2, g_poly)

    alphas = [a for a in range(q_ext) if _gf2_poly_eval(b0_c, a, g_poly) != 0 and _gf2_poly_eval(b1_c, a, g_poly) != 0]
    assert len(alphas) >= D_Z + 1, f"M3_undersized_Fpr: only {len(alphas)} < {D_Z + 1} nodes in F_{q_ext}"
    alphas = alphas[: D_Z + 1]

    c_hat = [
        [sum(((pow_tbl[k] >> u) & 1) * cmath.exp(-2j * math.pi * b * k / order) for k in range(order)) / order for b in range(order)]
        for u in range(r)
    ]
    evals = []
    for alpha in alphas:
        e0 = log_tbl[_gf2_poly_eval(b0_c, alpha, g_poly)]
        e1 = log_tbl[_gf2_poly_eval(b1_c, alpha, g_poly)]
        inners = [sum(cmath.exp(2j * math.pi * b * (e0 * P0(z) + e1 * P1(z)) / order) for z in zs) for b in range(order)]
        v_bits = 0
        for u in range(r):
            tot = sum(c_hat[u][b] * inners[b] for b in range(order))
            assert abs(tot.imag) < 1e-10
            iv = round(tot.real)
            assert abs(tot.real - iv) < 1e-10
            if iv & 1:
                v_bits |= 1 << u
        evals.append(v_bits)

    Z_c = [0] * (D_Z + 1)
    for i in range(D_Z + 1):
        num, den = [1], 1
        for j in range(D_Z + 1):
            if j == i:
                continue
            den = _gf2_mul(den, alphas[i] ^ alphas[j], g_poly)
            nn = [0] * (len(num) + 1)
            for k, c in enumerate(num):
                nn[k] ^= _gf2_mul(c, alphas[j], g_poly)
                nn[k + 1] ^= c
            num = nn
        sc = _gf2_mul(evals[i], _gf2_pow(den, q_ext - 2, g_poly), g_poly)
        for k, c in enumerate(num):
            Z_c[k] ^= _gf2_mul(c, sc, g_poly)
    assert all(c in (0, 1) for c in Z_c)
    rec_f2 = 0
    for k in range(D_Z, -1, -1):
        rec_f2 = _gf2_mul(rec_f2, 0b10, f_poly) ^ Z_c[k]
    assert rec_f2 == truth_f2

    # Case 2: Odd characteristic F_{3^2} (mod X^2 + 1) via F_{27} (mod T^3 + 2T + 1)
    p3 = 3
    f3 = (1, 0, 1)       # X^2 + 1 irreducible over F_3
    g3 = (1, 2, 0, 1)    # T^3 + 2T + 1 primitive over F_3
    order3 = 26
    gen3 = (0, 1, 0)
    pow3, log3 = [], {}
    cur3 = (1, 0, 0)
    for k in range(order3):
        pow3.append(cur3)
        log3[cur3] = k
        cur3 = _gfp_mul(cur3, gen3, p3, g3)
    assert len(log3) == order3

    # Quadratic exponent sum in F_{3^2}: sum_{z in {0,1,2}^2} (X)^{z0^2+1} (X+1)^{z1^2+1}
    zs3 = [(z0, z1) for z0 in range(3) for z1 in range(3)]
    Q0 = lambda z: z[0] * z[0] + 1
    Q1 = lambda z: z[1] * z[1] + 1
    DZ3 = max(Q0(z) + Q1(z) for z in zs3)  # = 10
    truth_f3 = (0, 0)
    for z in zs3:
        t0 = _gfp_pow((0, 1), Q0(z), p3, f3)
        t1 = _gfp_pow((1, 1), Q1(z), p3, f3)
        truth_f3 = _gfp_add(truth_f3, _gfp_mul(t0, t1, p3, f3), p3)

    # Nodes in F_{27} avoiding 0 and -1 = (2, 0, 0)
    alphas3 = [el for el in pow3 if el != (2, 0, 0)][: DZ3 + 1]
    assert len(alphas3) == DZ3 + 1
    c_hat3 = [
        [sum(pow3[k][u] * cmath.exp(-2j * math.pi * b * k / order3) for k in range(order3)) / order3 for b in range(order3)]
        for u in range(3)
    ]
    evals3 = []
    for al in alphas3:
        e0 = log3[al]
        al_p1 = _gfp_add(al, (1, 0, 0), p3)
        e1 = log3[al_p1]
        inners3 = [sum(cmath.exp(2j * math.pi * b * (e0 * Q0(z) + e1 * Q1(z)) / order3) for z in zs3) for b in range(order3)]
        vec = []
        for u in range(3):
            tot = sum(c_hat3[u][b] * inners3[b] for b in range(order3))
            assert abs(tot.imag) < 1e-10
            iv = round(tot.real)
            assert abs(tot.real - iv) < 1e-10
            vec.append(iv % p3)
        evals3.append(tuple(vec))

    # Lagrange over F_{27}
    Z3 = [(0, 0, 0)] * (DZ3 + 1)
    for i in range(DZ3 + 1):
        num = [(1, 0, 0)]
        den = (1, 0, 0)
        for j in range(DZ3 + 1):
            if j == i:
                continue
            neg_aj = tuple((-c) % p3 for c in alphas3[j])
            den = _gfp_mul(den, _gfp_add(alphas3[i], neg_aj, p3), p3, g3)
            nn = [(0, 0, 0)] * (len(num) + 1)
            for k, c in enumerate(num):
                nn[k] = _gfp_add(nn[k], _gfp_mul(c, neg_aj, p3, g3), p3)
                nn[k + 1] = _gfp_add(nn[k + 1], c, p3)
            num = nn
        sc = _gfp_mul(evals3[i], _gfp_pow(den, order3 - 1, p3, g3), p3, g3)
        for k, c in enumerate(num):
            Z3[k] = _gfp_add(Z3[k], _gfp_mul(c, sc, p3, g3), p3)
    assert all(c[1] == 0 and c[2] == 0 for c in Z3)
    rec_f3 = (0, 0)
    for k in range(DZ3, -1, -1):
        rec_f3 = _gfp_add(_gfp_mul(rec_f3, (0, 1), p3, f3), (Z3[k][0], 0), p3)
    assert rec_f3 == truth_f3
    return (D_Z, q_ext, rec_f2), (DZ3, 27, rec_f3)


# ---------------------------------------------------------------------------
# Theorem 4.1 & Prop 4.2: Tier 3 physical-space l_2-ball m-enumeration & crossover
# ---------------------------------------------------------------------------
def check_thm_4_1_tier3_mball(mutant_undersized_radius=False):
    # Paper 05 rational Gaussian convolution for F(x) = (1/2) erf(sqrt(pi) x):
    # (a, b, sigma_1^2) = (1/4, 7/4, 15/16) satisfies a^2 + sigma_1^2 = 1, b^2 + sigma_1^2 = 4.
    # g_half(u) = F(u/a) - F(u/b) = F(4u) - F(4u/7), |g_half(u)| <= 0.5 * exp(-16 pi u^2 / 49).
    a, b_par = 0.25, 1.75
    sig1_sq = 15.0 / 16.0
    sig1 = math.sqrt(sig1_sq)
    F_erf = lambda x: 0.5 * math.erf(math.sqrt(math.pi) * x)

    def g_half(u):
        return F_erf(u / a) - F_erf(u / b_par)

    def exact_f_half(x):
        return F_erf(x) - F_erf(0.5 * x)

    # Test d = 2 physical-space l_2-ball enumeration at target Lambda_0 = 50 bits
    S0 = 4.0
    h = 1.0 / (5.0 * S0)  # = 0.05
    R_m = 45 if mutant_undersized_radius else 180  # R_m * h = 9.0 (exact) vs 2.25 (mutant)

    pts_2d = [(0.3, -1.7), (2.4, 0.8), (-3.1, 4.2), (0.0, 0.0)]
    max_err = 0.0
    ms = []
    for m0 in range(-R_m, R_m + 1):
        rem = math.isqrt(R_m * R_m - m0 * m0)
        for m1 in range(-rem, rem + 1):
            ms.append((m0, m1))
    ball_count = len(ms)
    gh = {m: g_half(m * h) for m in range(-R_m, R_m + 1)}
    scale = (h / sig1) ** 2

    for x0, x1 in pts_2d:
        exact = exact_f_half(x0) * exact_f_half(x1)
        k0 = {m: math.exp(-math.pi * ((x0 - m * h) ** 2) / sig1_sq) for m in range(-R_m, R_m + 1)}
        k1 = {m: math.exp(-math.pi * ((x1 - m * h) ** 2) / sig1_sq) for m in range(-R_m, R_m + 1)}
        approx = scale * sum(gh[m0] * gh[m1] * k0[m0] * k1[m1] for m0, m1 in ms)
        max_err = max(max_err, abs(approx - exact))

    if mutant_undersized_radius:
        assert max_err < 1e-12, f"M4_undersized_m_ball_radius failed: max_err={max_err:.3e}"
        return

    assert max_err < 1e-14, f"Unexpected m-ball error {max_err}"

    # Verify analytic tail bound: |g_*(u)| <= exp(-16 pi u^2 / 49),
    # splitting 1 = 1/2 + 1/2 gives (1/sig1 * (h + 7/(2 sqrt(2))))^d <= 4^d * exp(-8 pi h^2 R^2 / 49)
    d_test, Lam0 = 10, 60.0
    h_t = 1.0 / (5.0 * math.ceil(math.sqrt(Lam0)))
    R_an = math.ceil((10.0 / h_t) * math.sqrt(Lam0 + 4.0 * d_test))
    tail_bound = (4.0 ** d_test) * math.exp(-8.0 * math.pi * ((h_t * R_an) ** 2) / 49.0)
    assert tail_bound < 2.0 ** (-Lam0 - 4.0)

    # Verify beta = 5/4 slope + corrected finite-n crossover (alpha=12 -> ~13,056 bits)
    def log2_ball_vol(d, R):
        return (0.5 * d * math.log(math.pi) + d * math.log(R) - math.lgamma(0.5 * d + 1.0)) / math.log(2.0)

    def tier3_cost(n, alpha_val=12.0):
        a_n = math.ceil(math.sqrt(n))
        log2_B = n / a_n
        best = 1e99
        d_min = max(2, int(0.5 * math.sqrt(n / math.log2(n))))
        d_max = max(d_min + 5, int(12.0 * math.sqrt(n / math.log2(n))))
        step = max(1, (d_max - d_min) // 80)
        for d in range(d_min, d_max + 1, step):
            g_n = max(1, math.ceil(a_n / d))
            log2_Y = g_n * log2_B
            tot = (
                alpha_val * log2_Y
                + d * math.log2(2.0 * log2_Y + 2.0 * math.log2(n))
                + log2_ball_vol(d, 4.0 * n)
                + 3.0 * log2_B + 2.0 * math.log2(a_n)
                + (a_n + d)
                + d * math.log2(2.0 * g_n + 4.0)
                + d
                + 4.0 * (a_n + 5.0 * d)
            )
            if tot < best:
                best = tot
        return best

    assert tier3_cost(13056, 12.0) < 0.5 * 13056
    assert tier3_cost(12000, 12.0) > 0.5 * 12000
    return max_err, ball_count, tail_bound


# ---------------------------------------------------------------------------
# Proposition 5.1: Fourier level-folding wall (56/625) & K_rec >= m/d
# ---------------------------------------------------------------------------
def check_prop_5_1_walls(mutant_folding=False):
    B, A = 5, 2
    vecs_h2 = []
    for v0 in range(-2, 3):
        for w0 in range(-2, 3):
            for v1 in range(-2, 3):
                for w1 in range(-2, 3):
                    if v0 * v0 + w0 * w0 + v1 * v1 + w1 * w1 in (0, 2):
                        vecs_h2.append((v0 + A * w0, v1 + A * w1))
    assert len(vecs_h2) == 25
    M = B ** 4
    counts = [0] * M
    for d00, d10 in vecs_h2:
        for d01, d11 in vecs_h2:
            counts[(d00 + B * d01 + B * B * d10 + (B ** 3) * d11) % M] += 1
    bad = sum(1 for c in counts if c != 1)
    if mutant_folding:
        assert bad == 0, f"M5_level_folding_claim failed: {bad}/{M} broken residues"
        return

    assert bad == 56
    # Unfolded 4-level positive control: 0/625 failures
    vecs_h1 = [0, 1, -1, 2, -2]
    unfolded = [0] * M
    for d0 in vecs_h1:
        for d1 in vecs_h1:
            for d2 in vecs_h1:
                for d3 in vecs_h1:
                    unfolded[(d0 + B * d1 + B * B * d2 + (B ** 3) * d3) % M] += 1
    assert all(c == 1 for c in unfolded)

    K_rec_2d = 2.0 * math.log(3.0) / math.log(5.0 / 3.0)
    K_rec_1d = 1.0 * math.log(3.0) / math.log(5.0 / 3.0)
    assert K_rec_2d > 4.30 and K_rec_1d > 2.15 and K_rec_1d >= 1.0
    return bad, M, K_rec_2d, K_rec_1d


# ---------------------------------------------------------------------------
# Theorem 5.2: Complete Continuous-Path No-Go Seal on Rank-s 4^s Continuation
# ---------------------------------------------------------------------------
def _theta_1d(A, C):
    # Exact 1D sum_{z in Z} exp(-pi A z^2 + 2 pi i C z^2) via Poisson when A is small
    # Note: sum exp(-pi (A - 2 i C) z^2) = (A - 2 i C)^{-1/2} sum exp(-pi m^2 / (A - 2 i C))
    w = complex(A, -2.0 * C)
    if A >= 0.5:
        R = int(math.ceil(math.sqrt(50.0 / (math.pi * A)))) + 2
        return sum(cmath.exp(-math.pi * w * (z * z)) for z in range(-R, R + 1))
    # Jacobi transformation for small Re(w) near C = 1/2 + delta:
    # Shift C -> C - 1/2 since z^2 = z mod 2: exp(i pi z^2) = (-1)^z!
    # sum (-1)^z exp(-pi w' z^2) = (w')^{-1/2} sum exp(-pi (m + 1/2)^2 / w')
    delta = C - 0.5
    wp = complex(A, -2.0 * delta)
    inv_wp = 1.0 / wp
    pref = 1.0 / cmath.sqrt(wp)
    # Check real part of inv_wp
    R = int(math.ceil(math.sqrt(60.0 / (math.pi * max(inv_wp.real, 1e-12))))) + 2
    R = min(R, 2000)
    return pref * sum(cmath.exp(-math.pi * inv_wp * ((m + 0.5) ** 2)) for m in range(-R, R + 1))


def check_thm_5_2_continuation_seal(mutant_zero_delta=False, mutant_moat_sign=False):
    # (a) 1D real-tau valley-and-rebound on A = eps = 1e-6, C = 1/2 + delta (delta = 1e-2)
    eps = 1e-6
    delta = 0.0 if mutant_zero_delta else 1e-2
    C = 0.5 + delta
    s_start = abs(_theta_1d(eps, C))
    # Valley at tau = 2*delta / eps = 2e4? Wait: A_tau = tau * eps = 2*delta -> Re(1/(A_tau - 2 i delta)) = 1/(4 delta)
    # Actually valley is at tau = 2*delta/eps -> A_tau = 2*delta -> Re(1/wp) = (2 delta)/(8 delta^2) = 1/(4 delta) = 25!
    # Minimum of exp(-pi / (4 * 4 delta)) = exp(-pi / (16 * 1e-2))? Check exact tau_val = 2*delta/eps:
    # Wait: at delta = 1e-3, Re(1/wp) = 250 -> exp(-pi * 250 / 4) = exp(-196.3) = 5e-86!
    delta_v = 0.0 if mutant_zero_delta else 1e-3
    C_v = 0.5 + delta_v
    eps_v = 1e-8
    s0 = abs(_theta_1d(eps_v, C_v))
    tau_val = (2.0 * delta_v / eps_v) if delta_v > 0 else 1e5
    s_val = abs(_theta_1d(tau_val * eps_v, C_v))
    s_end = abs(_theta_1d(1.0 / eps_v * eps_v, C_v))  # tau = 1/eps -> A=1

    if mutant_zero_delta:
        assert s0 > 100.0 and s_val < 1e-20, (
            f"M6_diagonal_zero_delta_continuation has no rebound at tau=1: s0={s0:.3e}, s_val={s_val:.3e}"
        )
        return

    assert s0 > 400.0 and s_val < 1e-80 and s_end > 0.5

    # (b) 2D semicircle moat on A = eps I_2, C = diag(1/2 + delta, 1/2 - delta)
    # Semicircle tau = (2*delta/eps) * exp(i * theta), theta in (-pi/2, pi/2)
    # w_+ = 2*delta*(exp(i*theta) - i), w_- = 2*delta*(exp(i*theta) + i)
    thetas = np.linspace(-1.45, 1.45, 121)
    min_re_sum = 1e99
    max_prod = 0.0
    for th in thetas:
        eith = cmath.exp(1j * th)
        wp = 2.0 * delta_v * (eith - 1j)
        wm = 2.0 * delta_v * (eith - 1j) if mutant_moat_sign else 2.0 * delta_v * (eith + 1j)
        re_sum = (1.0 / wp).real + (1.0 / wm).real
        min_re_sum = min(min_re_sum, re_sum)
        # Leading Jacobi terms: |S_+ S_-| ~ |wp wm|^{-1/2} * 4 * exp(-(pi/4) * Re(1/wp + 1/wm))
        prod_est = (4.0 / abs(cmath.sqrt(wp * wm))) * math.exp(-0.25 * math.pi * re_sum)
        max_prod = max(max_prod, prod_est)

    if mutant_moat_sign:
        assert abs(min_re_sum - 1.0 / (2.0 * delta_v)) < 1e-6, (
            f"M7_wrong_moat_sign broke semicircle identity: min_re_sum={min_re_sum:.3f} != {1/(2*delta_v):.1f}"
        )
        return

    assert abs(min_re_sum - 1.0 / (2.0 * delta_v)) < 1e-9
    assert max_prod < 1e-160

    # (c) 1D quadratic Weyl-fractal wall at eps_w = 1e-3 on C in [0.1, 0.4]
    eps_w = 1e-3
    R_w = int(math.ceil(math.sqrt(35.0 / (math.pi * eps_w)))) + 2
    zs_w = np.arange(-R_w, R_w + 1, dtype=np.float64)
    z2 = zs_w * zs_w
    g_w = np.exp(-math.pi * eps_w * z2)
    Cs = np.linspace(0.11, 0.39, 40)
    ratios = []
    for c_val in Cs:
        ph = np.exp(2j * math.pi * c_val * z2)
        S = np.sum(g_w * ph)
        Sp = np.sum(g_w * (2j * math.pi * z2) * ph)
        ratios.append(abs(Sp / S) * eps_w)
    med_slope = float(np.median(ratios))
    assert med_slope > 0.5
    return s_val, min_re_sum, max_prod, med_slope


def main():
    # Always run both positive theorem checks and all 7 red-witness mutants
    worst_ratio = check_thm_2_1_amgm()
    print(f"Thm 2.1 Weighted AM-GM ellipsoid: PASS (max |mu*k|/(B^2 K) = {worst_ratio:.4f})")

    n_req, truth = check_thm_2_2_node_floor()
    print(f"Thm 2.2 Exact N_0=KW+1 & streaming Lagrange: PASS (N_req={n_req}, truth={truth})")

    c2_unsplit, c2_ksplit = check_prop_2_3_theta_splits()
    print(f"Prop 2.3 Theta-split optimality: PASS (theta=2 c^2={c2_unsplit} < theta=1 c^2={c2_ksplit})")

    res_f2, res_f3 = check_thm_3_1_charp_zero_crt()
    print(f"Thm 3.1 Char-p F_{{p^r}} zero-CRT: PASS (F_2^3 via F_{res_f2[1]} D_Z={res_f2[0]}; F_3^2 via F_{res_f3[1]} D_Z={res_f3[0]})")

    m_err, b_cnt, t_bnd = check_thm_4_1_tier3_mball()
    print(f"Thm 4.1 Tier 3 physical l_2 m-ball: PASS (d=2 err={m_err:.3e}, pts={b_cnt}, tail={t_bnd:.3e}, cross~13056b)")

    bad, M_tot, k2d, k1d = check_prop_5_1_walls()
    print(f"Prop 5.1 Folding & K_rec walls: PASS (B=5 folded {bad}/{M_tot} broken, K_rec 2d={k2d:.3f} vs 1d={k1d:.3f})")

    s_val, min_re, max_p, med_sl = check_thm_5_2_continuation_seal()
    print(f"Thm 5.2 Continuous 4^s no-go seal: PASS (valley={s_val:.3e}, moat_Re={min_re:.1f}, max|S+S-|={max_p:.3e}, Weyl_med={med_sl:.3f}/eps)")

    # Run all 7 red-witness mutants and assert each is REJECTED
    mutants = [
        ("M1_unweighted_ball", lambda: check_thm_2_1_amgm(mutant_unweighted=True)),
        ("M2_naive_K_plus_1_nodes", lambda: check_thm_2_2_node_floor(mutant_naive_nodes=True)),
        ("M3_undersized_Fpr", lambda: check_thm_3_1_charp_zero_crt(mutant_small_field=True)),
        ("M4_undersized_m_ball_radius", lambda: check_thm_4_1_tier3_mball(mutant_undersized_radius=True)),
        ("M5_level_folding_claim", lambda: check_prop_5_1_walls(mutant_folding=True)),
        ("M6_diagonal_zero_delta_continuation", lambda: check_thm_5_2_continuation_seal(mutant_zero_delta=True)),
        ("M7_wrong_moat_sign", lambda: check_thm_5_2_continuation_seal(mutant_moat_sign=True)),
    ]
    rejected = []
    for name, fn in mutants:
        try:
            fn()
            print(f"RED MUTANT UNEXPECTEDLY PASSED: {name}")
            sys.exit(1)
        except AssertionError:
            rejected.append(name)
    print(f"Red-witness mutants: PASS ({len(rejected)}/{len(mutants)} rejected: {', '.join(rejected)})")


if __name__ == "__main__":
    main()
