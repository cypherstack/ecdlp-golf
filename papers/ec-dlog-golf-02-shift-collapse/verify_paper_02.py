#!/usr/bin/env python3
"""Standalone verification and red-witness mutant suite for Paper 02:
Universal shift collapse and real-signed doubling for lattice Gaussian sums.
"""
import cmath
from fractions import Fraction
import itertools
import math
import numpy as np


# ---------------------------------------------------------------------------
# Self-contained Paper 01 exact LLL + Voronoi slicer + Parallelogram recovery
# ---------------------------------------------------------------------------

def exact_lll(D_int):
    r = D_int.shape[0]
    U = [[1 if i == j else 0 for j in range(r)] for i in range(r)]

    def gram_matrix():
        M = [[0] * r for _ in range(r)]
        for i in range(r):
            for j in range(r):
                s = 0
                for a in range(r):
                    if U[a][i] == 0:
                        continue
                    row_a = D_int[a]
                    for b in range(r):
                        if U[b][j] != 0:
                            s += U[a][i] * int(row_a[b]) * U[b][j]
                M[i][j] = s
        return M

    def gs(G):
        mu = [[Fraction(0) for _ in range(r)] for _ in range(r)]
        h2 = [Fraction(0) for _ in range(r)]
        for i in range(r):
            for j in range(i):
                s = Fraction(G[i][j])
                for t in range(j):
                    s -= mu[i][t] * mu[j][t] * h2[t]
                mu[i][j] = s / h2[j]
            s = Fraction(G[i][i])
            for j in range(i):
                s -= (mu[i][j] ** 2) * h2[j]
            h2[i] = s
        return mu, h2

    def nearest_int(q):
        num, den = q.numerator, q.denominator
        if num >= 0:
            return (2 * num + den) // (2 * den)
        return -((-2 * num + den) // (2 * den))

    while True:
        G = gram_matrix()
        mu, h2 = gs(G)
        for i in range(1, r):
            for j in range(i - 1, -1, -1):
                q = nearest_int(mu[i][j])
                if q != 0:
                    for row in range(r):
                        U[row][i] -= q * U[row][j]
                    G = gram_matrix()
                    mu, h2 = gs(G)
        swapped = False
        for i in range(r - 1):
            if h2[i + 1] + (mu[i + 1][i] ** 2) * h2[i] < Fraction(3, 4) * h2[i]:
                for row in range(r):
                    U[row][i], U[row][i + 1] = U[row][i + 1], U[row][i]
                swapped = True
                break
        if not swapped:
            return np.array(U, dtype=int), np.array(G, dtype=int)


def voronoi_cvp_integer(x_vec, A_list, D_int):
    if len(A_list) == 0:
        return x_vec.copy()
    D_py = [[int(D_int[i, j]) for j in range(D_int.shape[1])] for i in range(D_int.shape[0])]
    r = len(D_py)

    def dot(u, v):
        s = 0
        for i in range(r):
            ui = u[i]
            if ui == 0:
                continue
            row = D_py[i]
            for j in range(r):
                if v[j] != 0:
                    s += ui * row[j] * v[j]
        return s

    x = [int(t) for t in x_vec]
    A_py = [tuple(int(t) for t in v) for v in A_list]
    A_norms = [dot(v, v) for v in A_py]

    nx2 = dot(x, x)
    if nx2 == 0:
        return np.zeros(r, dtype=int)
    j = 0
    while (1 << j) <= 1 or ((1 << j) - 1) ** 2 < 4 * nx2:
        j += 1

    for s in range(j - 1, -1, -1):
        scale = 1 << s
        while True:
            best_num, best_den, best_idx = 1, 1, -1
            for idx, v in enumerate(A_py):
                num = 2 * dot(x, v)
                den = scale * A_norms[idx]
                if num * best_den > best_num * den:
                    best_num, best_den, best_idx = num, den, idx
            if best_idx == -1:
                break
            v = A_py[best_idx]
            x = [x[k] - scale * v[k] for k in range(r)]
    return np.array(x, dtype=int)


def paper01_prefix_preprocess(D_int):
    """Paper 01 Theorem 3.1: returns (U, G_lll, A_lll, T_r) in LLL coords."""
    r = D_int.shape[0]
    U, G_full = exact_lll(D_int)
    T_prev = {(): (0, {()})}
    A_prev = []
    for i in range(1, r + 1):
        Gi = G_full[:i, :i]
        kmax = int(math.isqrt((1 << i) - 1))
        A_2prev = [tuple(list(2 * np.array(v, dtype=int)) + [0]) for v in A_prev]
        mu_ik, wstar_ik = {}, {}
        for eps_prev in itertools.product((0, 1), repeat=i - 1):
            for k in range(-kmax, kmax + 1):
                target = np.array(list(eps_prev) + [k], dtype=int)
                w0 = target if i == 1 else voronoi_cvp_integer(target, A_2prev, Gi)
                mu_ik[(eps_prev, k)] = int(w0 @ Gi @ w0)
                wstar_ik[(eps_prev, k)] = tuple(int(t) for t in w0)
        T_curr = {}
        A_curr = []
        for eps in itertools.product((0, 1), repeat=i):
            eps_prev, ei = eps[:-1], eps[-1]
            ks = [k for k in range(-kmax, kmax + 1) if (k & 1) == ei]
            d_best = min(mu_ik[(eps_prev, k)] for k in ks)
            ties = set()
            for k in ks:
                if mu_ik[(eps_prev, k)] != d_best:
                    continue
                w0 = np.array(wstar_ik[(eps_prev, k)], dtype=int)
                for delta, (d_del, t_del) in T_prev.items():
                    eps_xor = tuple(a ^ b for a, b in zip(eps_prev, delta))
                    if mu_ik[(eps_xor, k)] + d_del == d_best:
                        for z_prev in t_del:
                            z_full = np.zeros(i, dtype=int)
                            if i > 1:
                                z_full[:i - 1] = z_prev
                            if int(w0 @ Gi @ z_full) == -d_del:
                                cand = w0 + 2 * z_full
                                ties.add(tuple(int(t) for t in cand))
            T_curr[eps] = (d_best, ties)
            if any(eps):
                rep = sorted(ties)[0]
                A_curr.append(rep)
                neg_rep = tuple(-t for t in rep)
                if neg_rep != rep:
                    A_curr.append(neg_rep)
        T_prev, A_prev = T_curr, A_curr
    return U, G_full, A_prev, T_prev


def rational_matrix_denom(M):
    d = 1
    for row in M:
        for val in row:
            d = math.lcm(d, Fraction(val).denominator)
    return d


def rational_vec_denom(v):
    d = 1
    for val in v:
        d = math.lcm(d, Fraction(val).denominator)
    return d


def invert_rational_matrix(M):
    n = len(M)
    A = [[Fraction(M[i][j]) for j in range(n)] + [Fraction(1 if i == j else 0) for j in range(n)]
         for i in range(n)]
    for col in range(n):
        piv = next(r for r in range(col, n) if A[r][col] != 0)
        A[col], A[piv] = A[piv], A[col]
        div = A[col][col]
        A[col] = [x / div for x in A[col]]
        for r in range(n):
            if r != col and A[r][col] != 0:
                fac = A[r][col]
                A[r] = [A[r][c] - fac * A[col][c] for c in range(2 * n)]
    return [row[n:] for row in A]


def mat_mul_frac(A, B):
    m, k, n = len(A), len(B), len(B[0])
    return [[sum(A[i][t] * B[t][j] for t in range(k)) for j in range(n)] for i in range(m)]


def mat_vec_frac(A, v):
    return [sum(A[i][j] * v[j] for j in range(len(v))) for i in range(len(A))]


# ---------------------------------------------------------------------------
# Suite A: Universal Shift Collapse (Lemma 2.1)
# ---------------------------------------------------------------------------

def suite_a_universal_shift_collapse():
    rng = np.random.default_rng(20261216)
    checked = 0
    for s in (1, 2, 3):
        for _ in range(4):
            M = rng.integers(-3, 4, size=(s, s))
            C_num = M + M.T
            C_den = int(rng.integers(2, 7))
            C = [[Fraction(int(C_num[i, j]), C_den) for j in range(s)] for i in range(s)]
            a = [Fraction(int(rng.integers(-5, 6)), int(rng.integers(1, 5))) for _ in range(s)]
            b0 = [Fraction(int(rng.integers(-5, 6)), int(rng.integers(1, 5))) for _ in range(s)]

            r = 2 * s
            F = [[Fraction(1 if i == j else 0) for j in range(r)] for i in range(r)]
            F_inv = [[Fraction(1 if i == j else 0) for j in range(r)] for i in range(r)]
            for i in range(s):
                for j in range(s):
                    F[s + i][j] = -4 * C[i][j]
                    F_inv[s + i][j] = 4 * C[i][j]

            c_base = [-x for x in a] + [-2 * x for x in b0]

            for eps in itertools.product((0, 1), repeat=s):
                for eta in itertools.product((0, 1), repeat=s):
                    sigma = tuple(eps[j] ^ eta[j] for j in range(s))
                    w = tuple(eps[j] & eta[j] for j in range(s))
                    a_eps = [(a[j] - eps[j]) / 2 for j in range(s)]
                    a_eta = [(a[j] - eta[j]) / 2 for j in range(s)]
                    b_eps = [4 * sum(C[i][j] * eps[j] for j in range(s)) + 2 * b0[i] for i in range(s)]
                    b_eta = [4 * sum(C[i][j] * eta[j] for j in range(s)) + 2 * b0[i] for i in range(s)]
                    a_prime = [a_eps[j] + a_eta[j] for j in range(s)]
                    for rho in itertools.product((0, 1), repeat=s):
                        g_vec = [(b_eps[j] + b_eta[j] - rho[j]) / 2 for j in range(s)]
                        c_shift = [-x for x in a_prime] + [-x for x in g_vec]
                        half_alpha = [Fraction(sigma[j], 2) for j in range(s)] + [Fraction(rho[j], 2) for j in range(s)]
                        x_ref = [c_base[i] + mat_vec_frac(F, half_alpha)[i] for i in range(r)]
                        diff = [c_shift[i] - x_ref[i] for i in range(r)]
                        lat_coord = mat_vec_frac(F_inv, diff)
                        expected_lat = [Fraction(w[j]) for j in range(s)] + [Fraction(0) for _ in range(s)]
                        assert lat_coord == expected_lat, f"Collapse mismatch: {lat_coord} != {expected_lat}"
                        checked += 1
    return checked


# ---------------------------------------------------------------------------
# Suite B: Exact Fourth-Root Phase Cancellation & WHT Gram Formula (Thm 2.2)
# ---------------------------------------------------------------------------

def suite_b_phase_cancellation_and_wht(
    use_fourth_root=True, use_eta_sign=True, use_2b0=True
):
    A = np.array([[0.65, 0.15], [0.15, 0.75]])
    C_frac = [[Fraction(1, 7), Fraction(2, 11)], [Fraction(2, 11), Fraction(-3, 13)]]
    b0_frac = [Fraction(3, 5), Fraction(-2, 9)]
    a_frac = [Fraction(4, 7), Fraction(-5, 8)]
    c0_frac = Fraction(1, 3)
    s = 2
    r = 2 * s

    C = np.array([[float(x) for x in row] for row in C_frac])
    b0 = np.array([float(x) for x in b0_frac])
    a = np.array([float(x) for x in a_frac])
    c0 = float(c0_frac)

    # 1. Exact rational check of F^T xi and combined phase across all (eps, eta, rho)
    F_frac = [[Fraction(1 if i == j else 0) for j in range(r)] for i in range(r)]
    for i in range(s):
        for j in range(s):
            F_frac[s + i][j] = -4 * C_frac[i][j]
    F_T = [[F_frac[j][i] for j in range(r)] for i in range(r)]
    c_base_frac = [-x for x in a_frac] + [(-2 if use_2b0 else -1) * x for x in b0_frac]

    for eps in itertools.product((0, 1), repeat=s):
        for eta in itertools.product((0, 1), repeat=s):
            sigma = tuple(eps[j] ^ eta[j] for j in range(s))
            w = tuple(eps[j] & eta[j] for j in range(s))
            c_eps = sum(eps[i] * C_frac[i][j] * eps[j] for i in range(s) for j in range(s)) + sum(b0_frac[i] * eps[i] for i in range(s)) + c0_frac
            c_eta = sum(eta[i] * C_frac[i][j] * eta[j] for i in range(s) for j in range(s)) + sum(b0_frac[i] * eta[i] for i in range(s)) + c0_frac
            c_prime = c_eps - c_eta
            a_prime = [a_frac[j] - Fraction(eps[j] + eta[j], 2) for j in range(s)]
            b_prime = [-Fraction(eps[j] - eta[j], 2) for j in range(s)]
            for rho in itertools.product((0, 1), repeat=s):
                f_vec = [2 * sum(C_frac[i][j] * (eps[j] - eta[j]) for j in range(s)) + Fraction(rho[i], 2) for i in range(s)]
                xi_vec = f_vec + [-x for x in b_prime]
                ft_xi = mat_vec_frac(F_T, xi_vec)
                expected_ft_xi = [Fraction(rho[j], 2) for j in range(s)] + [Fraction(eps[j] - eta[j], 2) for j in range(s)]
                assert ft_xi == expected_ft_xi

                half_alpha = [Fraction(sigma[j], 2) for j in range(s)] + [Fraction(rho[j], 2) for j in range(s)]
                x_ref = [c_base_frac[i] + mat_vec_frac(F_frac, half_alpha)[i] for i in range(r)]
                tot_phase = c_prime + sum(f_vec[j] * a_prime[j] for j in range(s)) + sum(xi_vec[j] * x_ref[j] for j in range(r))
                expected_phase = Fraction(sum(rho[j] * (eps[j] - eta[j] - 2 * w[j]) for j in range(s)), 4)
                assert tot_phase == expected_phase, f"Phase cancellation failed: {tot_phase} != {expected_phase}"

    # 2. Numerical Gram matrix reconstruction
    def eval_A_eps(eps, lim=7):
        ev = np.array(eps, dtype=float)
        val = 0j
        for z_int in itertools.product(range(-lim, lim + 1), repeat=s):
            z = 2.0 * np.array(z_int, dtype=float) + ev
            dz = z - a
            val += math.exp(-math.pi * float(dz @ A @ dz)) * cmath.exp(2j * math.pi * float(z @ C @ z + b0 @ z + c0))
        return val

    A_true = {eps: eval_A_eps(eps) for eps in itertools.product((0, 1), repeat=s)}
    B = 2.0 * A
    B_inv = np.linalg.inv(B)
    detB_inv_sqrt = 1.0 / math.sqrt(np.linalg.det(B))
    R_real = {}
    for sigma in itertools.product((0, 1), repeat=s):
        for rho in itertools.product((0, 1), repeat=s):
            sv, rv = np.array(sigma, dtype=float), np.array(rho, dtype=float)
            acc = 0.0
            for z1 in itertools.product(range(-6, 7), repeat=s):
                z1v = np.array(z1, dtype=float)
                x1 = -a + 0.5 * sv + z1v
                re1 = float(x1 @ B @ x1)
                if re1 > 28:
                    continue
                base2 = (-2.0 if use_2b0 else -1.0) * b0 - 4.0 * (C @ (0.5 * sv + z1v)) + 0.5 * rv
                z2_c = np.round(-base2).astype(int)
                for dz2 in itertools.product(range(-5, 6), repeat=s):
                    z2 = tuple(int(z2_c[j] + dz2[j]) for j in range(s))
                    x2 = base2 + np.array(z2, dtype=float)
                    re2 = float(x2 @ B_inv @ x2)
                    if re1 + re2 > 32:
                        continue
                    sgn = -1.0 if ((sum(rho[j] * z1[j] + sigma[j] * z2[j] for j in range(s))) & 1) else 1.0
                    acc += sgn * math.exp(-math.pi * (re1 + re2))
            R_real[(sigma, rho)] = acc

    max_err = 0.0
    for eps in itertools.product((0, 1), repeat=s):
        for eta in itertools.product((0, 1), repeat=s):
            sigma = tuple(eps[j] ^ eta[j] for j in range(s))
            est = 0j
            for rho in itertools.product((0, 1), repeat=s):
                s_eta = ((-1) ** sum(rho[j] * eta[j] for j in range(s))) if use_eta_sign else 1
                s_sig = ((1j) ** sum(rho[j] * sigma[j] for j in range(s))) if use_fourth_root else (
                    (-1) ** sum(rho[j] * sigma[j] for j in range(s))
                )
                est += s_eta * s_sig * R_real[(sigma, rho)]
            est *= detB_inv_sqrt / (2 ** s)
            max_err = max(max_err, abs(est - A_true[eps] * np.conj(A_true[eta])))
    assert max_err < 1e-13, f"Gram reconstruction error too large: {max_err}"
    return max_err


# ---------------------------------------------------------------------------
# Suite C: Integrated Paper 01 + Paper 02 Multi-Level Quadratic-Phase Solver
# ---------------------------------------------------------------------------

def build_shared_depth_tables(A_frac, C_frac):
    """Paper 01 Theorem 3.1 preprocessing for a given depth (A_k, C_k) alone."""
    s = len(A_frac)
    r = 2 * s
    B_frac = [[2 * A_frac[i][j] for j in range(s)] for i in range(s)]
    B_inv_frac = invert_rational_matrix(B_frac)

    G_frac = [[Fraction(0) for _ in range(r)] for _ in range(r)]
    for i in range(s):
        for j in range(s):
            G_frac[i][j] = B_frac[i][j]
            G_frac[s + i][s + j] = B_inv_frac[i][j]
    F_frac = [[Fraction(1 if i == j else 0) for j in range(r)] for i in range(r)]
    for i in range(s):
        for j in range(s):
            F_frac[s + i][j] = -4 * C_frac[i][j]

    g0 = rational_matrix_denom(G_frac)
    D_int = np.array([[int(g0 * G_frac[i][j]) for j in range(r)] for i in range(r)], dtype=int)
    # q_F = denominator of F/2
    F_half_frac = [[F_frac[i][j] / 2 for j in range(r)] for i in range(r)]
    q_F = rational_matrix_denom(F_half_frac)
    F_half_int = np.array([[int(q_F * F_half_frac[i][j]) for j in range(r)] for i in range(r)], dtype=int)
    B_orig = 2 * F_half_int  # q_F * F
    D_lat = B_orig.T @ D_int @ B_orig

    U, G_lll, A_lll, T_r = paper01_prefix_preprocess(D_lat)
    return {
        "s": s, "r": r, "B_frac": B_frac, "G_frac": G_frac, "F_frac": F_frac,
        "g0": g0, "D_int": D_int, "q_F": q_F, "F_half_int": F_half_int,
        "B_orig": B_orig, "U": U, "A_lll": A_lll, "T_r": T_r,
    }


def eval_gram_level_paper02(
    depth_cache, a_frac, b0_frac, J=14,
    use_carry=True, use_plus_2v=True
):
    """Run Paper 01 Theorem 3.2 ONCE at c_base + Paper 02 purely real carry-signed doubling.

    Returns (diag_dict, col_fn, cvp_queries) where diag_dict[eps] = |A_eps|^2,
    col_fn(star) computes sum_eps G_{eps, star} using purely real carry-signed doubling,
    and cvp_queries == 4^s.
    """
    s, r = depth_cache["s"], depth_cache["r"]
    g0, D_int, q_F = depth_cache["g0"], depth_cache["D_int"], depth_cache["q_F"]
    B_orig, U, A_lll, T_r = depth_cache["B_orig"], depth_cache["U"], depth_cache["A_lll"], depth_cache["T_r"]
    F_frac = depth_cache["F_frac"]
    B_lll = B_orig @ U
    U_inv = np.round(np.linalg.inv(U)).astype(int)

    c_base_frac = [-x for x in a_frac] + [-2 * x for x in b0_frac]
    q_c = rational_vec_denom(c_base_frac)
    q0 = q_F * q_c
    # Scale by 2*q0: two_q0_c = 2 * q_F * (q_c * c_base)
    two_q0_c = np.array([int(2 * q0 * x) for x in c_base_frac], dtype=int)
    A_scaled = [2 * q_c * (B_lll @ np.array(v, dtype=int)) for v in A_lll]

    # Origin tie table in 2*q0 coordinates
    T_0_by_F = {}
    for b in itertools.product((0, 1), repeat=r):
        eps = tuple(int(x) & 1 for x in (U_inv @ np.array(b, dtype=int)))
        d_lll, ties_lll = T_r[eps]
        vecs = [q_c * (B_lll @ np.array(v, dtype=int)) for v in ties_lll]
        T_0_by_F[b] = ((q_c ** 2) * d_lll, vecs)

    # ONE call to Paper 01 Theorem 3.2 at c_base: EXACTLY 2^r = 4^s CVP queries!
    d_ca, xstar_ca = {}, {}
    cvp_queries = 0
    for alpha in itertools.product((0, 1), repeat=r):
        shift = two_q0_c + q_c * (B_orig @ np.array(alpha, dtype=int))
        cvp_queries += 1
        x0 = voronoi_cvp_integer(shift, A_scaled, D_int)
        d_ca[alpha] = int(x0 @ D_int @ x0)
        xstar_ca[alpha] = x0
    assert cvp_queries == (1 << r) == (4 ** s)

    T_ca = {}
    for alpha in itertools.product((0, 1), repeat=r):
        x0, d0 = xstar_ca[alpha], d_ca[alpha]
        ties = set()
        for b, (d_0b, vecs_0b) in T_0_by_F.items():
            ab = tuple(alpha[j] ^ b[j] for j in range(r))
            if d_ca[ab] + d_0b == d0:
                for v in vecs_0b:
                    if use_plus_2v:
                        if int(x0 @ D_int @ v) == -d_0b:
                            ties.add(tuple(int(t) for t in (x0 + 2 * v)))
                    else:
                        cand = x0 + v
                        if int(cand @ D_int @ cand) == d0:
                            ties.add(tuple(int(t) for t in cand))
        T_ca[alpha] = ties

    # Extract integer lattice coordinates z in Z^r for every x in T(h, alpha):
    # x_real = h + F (alpha/2 + z)  <=>  z = F^{-1} (x_real - h) - alpha/2
    F_inv_frac = invert_rational_matrix(F_frac)
    denom_norm = g0 * (2 * q0) ** 2
    d_table = {}
    T_z = {}
    for alpha in itertools.product((0, 1), repeat=r):
        # h = 0
        d_0a, vecs_0a = T_0_by_F[alpha]
        d_table[(0, alpha)] = d_0a / denom_norm
        zs_0 = []
        for v in vecs_0a:
            x_r = [Fraction(int(v[j]), 2 * q0) for j in range(r)]
            f_inv_x = mat_vec_frac(F_inv_frac, x_r)
            z = tuple(int(f_inv_x[j] - Fraction(alpha[j], 2)) for j in range(r))
            zs_0.append(z)
        T_z[(0, alpha)] = zs_0

        # h = c_base
        d_table[(1, alpha)] = d_ca[alpha] / denom_norm
        zs_1 = []
        for v in T_ca[alpha]:
            diff_r = [Fraction(int(v[j]), 2 * q0) - c_base_frac[j] for j in range(r)]
            f_inv_d = mat_vec_frac(F_inv_frac, diff_r)
            z = tuple(int(f_inv_d[j] - Fraction(alpha[j], 2)) for j in range(r))
            zs_1.append(z)
        T_z[(1, alpha)] = zs_1

    def eval_R_real(sigma, rho):
        """Purely real carry-signed doubling for R(sigma, rho) with exact integer top init."""
        gamma = rho + sigma
        M_curr = {(h, al): float(len(T_z[(h, al)]))
                  for h in (0, 1) for al in itertools.product((0, 1), repeat=r)}
        Z_curr = {}
        for h in (0, 1):
            for al in itertools.product((0, 1), repeat=r):
                Z_curr[(h, al)] = float(sum(
                    -1 if (sum(gamma[j] * z[j] for j in range(r)) & 1) else 1
                    for z in T_z[(h, al)]
                ))
        for step in range(J - 1, -1, -1):
            tau = float(1 << step)
            M_next, Z_next = {}, {}
            for h in (0, 1):
                for al in itertools.product((0, 1), repeat=r):
                    acc_M = 0.0
                    acc_Z = 0.0
                    for b in itertools.product((0, 1), repeat=r):
                        ab = tuple(al[j] ^ b[j] for j in range(r))
                        diff = max(0.0, d_table[(h, ab)] + d_table[(0, b)] - d_table[(h, al)])
                        w = math.exp(-2.0 * math.pi * tau * diff)
                        acc_M += w * M_curr[(h, ab)] * M_curr[(0, b)]
                        if use_carry:
                            carry_p = sum(gamma[j] * ((1 - al[j]) & b[j]) for j in range(r)) & 1
                            sgn = -1.0 if carry_p else 1.0
                        else:
                            sgn = 1.0
                        acc_Z += sgn * w * Z_curr[(h, ab)] * Z_curr[(0, b)]
                    m_val = math.sqrt(acc_M)
                    M_next[(h, al)] = m_val
                    Z_next[(h, al)] = acc_Z / m_val
            M_curr, Z_curr = M_next, Z_next
        al0 = sigma + rho
        return math.exp(-math.pi * d_table[(1, al0)]) * Z_curr[(1, al0)]

    B_float = np.array([[float(x) for x in row] for row in depth_cache["B_frac"]])
    scale_factor = (1.0 / math.sqrt(np.linalg.det(B_float))) / (2 ** s)

    # Diagonal via WHT on 2^s real values R(0, rho)
    zero_sig = (0,) * s
    R_diag = {rho: eval_R_real(zero_sig, rho) for rho in itertools.product((0, 1), repeat=s)}
    diag = {}
    for eps in itertools.product((0, 1), repeat=s):
        acc = sum(((-1) ** sum(rho[j] * eps[j] for j in range(s))) * R_diag[rho]
                  for rho in itertools.product((0, 1), repeat=s))
        diag[eps] = scale_factor * acc

    def eval_column_sum(star):
        col_sum = complex(diag[star], 0.0)
        for sigma in itertools.product((0, 1), repeat=s):
            if sigma == zero_sig:
                continue
            g_entry = 0j
            for rho in itertools.product((0, 1), repeat=s):
                r_val = eval_R_real(sigma, rho)
                s_star = (-1) ** sum(rho[j] * star[j] for j in range(s))
                i_pow = (1j) ** sum(rho[j] * sigma[j] for j in range(s))
                g_entry += s_star * i_pow * r_val
            col_sum += scale_factor * g_entry
        return col_sum

    return diag, eval_column_sum, cvp_queries


def solve_quadratic_gaussian(
    A0_frac, C0_frac, a_frac, b0_frac, c0_frac, shared_cache,
    max_depth=3, use_carry=True, use_plus_2v=True
):
    """End-to-end multi-level Section A.4 solver using Paper 01 + Paper 02.

    Shares (A_k, C_k) = (4^k A0, 4^k C0) preprocessing in shared_cache across targets.
    """
    s = len(A0_frac)
    pivot_path = []
    total_cvp = 0

    def rec(depth, a_cur, b_cur, c_cur):
        nonlocal total_cvp
        scale4 = 4 ** depth
        A_cur = [[scale4 * A0_frac[i][j] for j in range(s)] for i in range(s)]
        C_cur = [[scale4 * C0_frac[i][j] for j in range(s)] for i in range(s)]

        # Stopping rule when min eigenvalue is large (direct 1-point evaluation)
        A_fl = np.array([[float(x) for x in row] for row in A_cur])
        min_eig = float(np.linalg.eigvalsh(A_fl)[0])
        if depth >= max_depth or min_eig >= 18.0:
            z_star = [round(float(x)) for x in a_cur]
            dz = np.array([z_star[j] - float(a_cur[j]) for j in range(s)])
            re_e = float(dz @ A_fl @ dz)
            C_fl = np.array([[float(x) for x in row] for row in C_cur])
            zf = np.array(z_star, dtype=float)
            ph = float(zf @ C_fl @ zf + sum(float(b_cur[j]) * z_star[j] for j in range(s)) + float(c_cur))
            return math.exp(-math.pi * re_e) * cmath.exp(2j * math.pi * ph)

        if depth not in shared_cache:
            shared_cache[depth] = build_shared_depth_tables(A_cur, C_cur)
        diag, eval_col_sum, q_cnt = eval_gram_level_paper02(
            shared_cache[depth], a_cur, b_cur, J=14,
            use_carry=use_carry, use_plus_2v=use_plus_2v
        )
        total_cvp += q_cnt

        star = max(diag.keys(), key=lambda e: diag[e])
        if diag[star] <= 1e-26:
            return 0j
        pivot_path.append(star)
        col_sum = eval_col_sum(star)

        # Child parameters for z = 2x + star
        a_child = [(a_cur[j] - star[j]) / 2 for j in range(s)]
        b_child = [4 * sum(C_cur[i][j] * star[j] for j in range(s)) + 2 * b_cur[i] for i in range(s)]
        c_child = (sum(star[i] * C_cur[i][j] * star[j] for i in range(s) for j in range(s))
                   + sum(b_cur[i] * star[i] for i in range(s)) + c_cur)
        A_star = rec(depth + 1, a_child, b_child, c_child)
        return col_sum / A_star.conjugate()

    val = rec(0, a_frac, b0_frac, c0_frac)
    return val, tuple(pivot_path), total_cvp


def direct_quadratic_sum(A_frac, C_frac, a_frac, b0_frac, c0_frac, lim=10):
    s = len(A_frac)
    A_fl = np.array([[float(x) for x in row] for row in A_frac])
    C_fl = np.array([[float(x) for x in row] for row in C_frac])
    a_fl = np.array([float(x) for x in a_frac])
    b_fl = np.array([float(x) for x in b0_frac])
    c_fl = float(c0_frac)
    acc = 0j
    for z in itertools.product(range(-lim, lim + 1), repeat=s):
        zv = np.array(z, dtype=float)
        dz = zv - a_fl
        re_e = float(dz @ A_fl @ dz)
        if re_e > 35:
            continue
        ph = float(zv @ C_fl @ zv + b_fl @ zv + c_fl)
        acc += math.exp(-math.pi * re_e) * cmath.exp(2j * math.pi * ph)
    return acc


def suite_c_end_to_end_and_multitarget(use_carry=True, use_plus_2v=True):
    """Test multi-level Paper 01 + Paper 02 solver on 3 targets sharing (A0, C0)
    with distinct adaptive pivot paths.
    """
    A0 = [[Fraction(1, 2), Fraction(1, 8)], [Fraction(1, 8), Fraction(3, 5)]]
    C0 = [[Fraction(1, 6), Fraction(1, 8)], [Fraction(1, 8), Fraction(-1, 5)]]
    targets = [
        ([Fraction(1, 5), Fraction(-1, 3)], [Fraction(1, 4), Fraction(-1, 5)], Fraction(1, 7)),
        ([Fraction(4, 5), Fraction(2, 3)], [Fraction(-1, 3), Fraction(2, 7)], Fraction(-1, 4)),
        ([Fraction(-2, 7), Fraction(5, 6)], [Fraction(3, 8), Fraction(1, 6)], Fraction(2, 9)),
        ([Fraction(0), Fraction(0)], [Fraction(0), Fraction(0)], Fraction(0)),
    ]
    shared_cache = {}
    paths = []
    max_err = 0.0
    for a_t, b_t, c_t in targets:
        est, path, q_cnt = solve_quadratic_gaussian(
            A0, C0, a_t, b_t, c_t, shared_cache,
            max_depth=3, use_carry=use_carry, use_plus_2v=use_plus_2v
        )
        truth = direct_quadratic_sum(A0, C0, a_t, b_t, c_t, lim=10)
        err = abs(est - truth)
        max_err = max(max_err, err)
        assert err < 1e-11, f"Multi-level error too large: {err}"
        assert q_cnt == len(path) * 16  # 4^s = 16 CVP queries per level!
        paths.append(path)
    # Confirm targets actually took distinct adaptive pivot paths while sharing depth cache!
    assert len(set(paths)) >= 2, f"Expected distinct pivot paths, got {paths}"
    assert len(shared_cache) >= 2  # Multiple depths cached and reused across targets
    return max_err, len(shared_cache), paths


# ---------------------------------------------------------------------------
# Suite D: Five Red-Witness Mutants
# ---------------------------------------------------------------------------

def suite_d_red_witness_mutants():
    mutants = [
        ("M1_omit_carry_sign", lambda: suite_c_end_to_end_and_multitarget(use_carry=False)),
        ("M2_drop_fourth_root_i", lambda: suite_b_phase_cancellation_and_wht(use_fourth_root=False)),
        ("M3_drop_eta_sign", lambda: suite_b_phase_cancellation_and_wht(use_eta_sign=False)),
        ("M4_wrong_cbase_b0", lambda: suite_b_phase_cancellation_and_wht(use_2b0=False)),
        ("M5_paper01_plus_v_bug", lambda: suite_c_end_to_end_and_multitarget(use_plus_2v=False)),
    ]
    rejected = 0
    for name, fn in mutants:
        try:
            fn()
        except AssertionError:
            rejected += 1
        else:
            raise AssertionError(f"Mutant {name} was NOT rejected!")
    assert rejected == 5
    return rejected


def main():
    n_collapse = suite_a_universal_shift_collapse()
    err_b = suite_b_phase_cancellation_and_wht()
    err_c, n_depths, paths = suite_c_end_to_end_and_multitarget()
    n_mutants = suite_d_red_witness_mutants()
    print(f"Suite A passed: {n_collapse} shift-collapse tuples verified across s=1..3")
    print(f"Suite B passed: exact 4th-root phase cancellation & WHT Gram max err = {err_b:.3e}")
    print(f"Suite C passed: multi-level solver max err = {err_c:.3e}, shared depths = {n_depths}, distinct paths = {len(set(paths))}")
    print(f"Suite D passed: {n_mutants}/5 red-witness mutants rejected")
    print("All finite checks passed.")


if __name__ == "__main__":
    main()
