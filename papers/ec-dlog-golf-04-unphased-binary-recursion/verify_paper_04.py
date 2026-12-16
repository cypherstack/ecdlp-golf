#!/usr/bin/env python3
"""Standalone red-witness verification suite for Paper 04.

Checks:
1. Lemma 2.1 and Theorem 2.2: single-coordinate binary split D = I + e_j e_j^T,
   unconstrained x = u - y substitution, Poisson summation in y, and exact
   continuous-parameter cancellation leaving Phi(u, k) = k^T u / 2 + (p-q) k_j / 4 (mod 1).
2. Theorem 3.1: 3-table unphased positive-real coset mass formula (1 diagonal table
   yielding BOTH |A_0|^2 and |A_1|^2 via XOR e_j, plus 2 off-diagonal tables for
   G_{1,0} = A_1 * conj(A_0)), verified against direct summation (< 1e-13).
3. Integrated end-to-end cyclic binary coordinate recursion using Paper 03's
   unphased parity minima + triangular tie counts + unphased mass doubling
   (zero parity projector rho, zero phased Z_tau table) across s = 1, 2
   and early zero-test exit after 1 table (< 1e-12 error vs direct sum).
4. Five red-witness mutants, each deliberately breaking one core claim and
   confirmed rejected by the verification suite.
"""

import os

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")

import cmath
import itertools
import math
import numpy as np


def direct_gaussian_sum(A, a, C, b0, c0, box=8):
    """Direct evaluation of sum_{z in Z^s} exp(-pi ||z-a||_A^2) e(z^T C z + b0^T z + c0)."""
    s = len(a)
    total = 0.0 + 0.0j
    for z in itertools.product(range(-box, box + 1), repeat=s):
        zv = np.array(z, dtype=float)
        diff = zv - a
        quad = float(diff @ A @ diff)
        phase = float(zv @ C @ zv + b0 @ zv + c0)
        total += math.exp(-math.pi * quad) * cmath.exp(2j * math.pi * phase)
    return total


def split_params(A, a, C, b0, c0, j):
    """Single-coordinate binary split along coordinate j (0-indexed)."""
    s = len(a)
    e = np.zeros(s)
    e[j] = 1.0
    D = np.eye(s) + np.outer(e, e)
    D_inv = np.eye(s) - 0.5 * np.outer(e, e)
    A_p = D @ A @ D
    H = D @ C @ D
    out = []
    for p in (0, 1):
        a_p = D_inv @ (a - p * e)
        b_p = 2.0 * p * (D @ C @ e) + D @ b0
        c_p = (p * p) * C[j, j] + p * b0[j] + c0
        out.append((A_p, a_p, H, b_p, c_p))
    return D, D_inv, e, A_p, H, out


def unphased_coset_mass_direct(G_mat, F, shift_c, box=5):
    """Compute exact unphased positive-real coset mass table Theta(alpha) for
    sum_{m in Z^r} exp(-pi ||shift_c + F (alpha + 2 m)||_{G_mat}^2)
    over all alpha in {0, 1}^r.
    """
    r = F.shape[0]
    table = {}
    for alpha in itertools.product((0, 1), repeat=r):
        av = np.array(alpha, dtype=float)
        val = 0.0
        for m in itertools.product(range(-box, box + 1), repeat=r):
            mv = np.array(m, dtype=float)
            v = shift_c + F @ (av + 2.0 * mv)
            q = float(v @ G_mat @ v)
            if q < 30.0:
                val += math.exp(-math.pi * q)
        table[alpha] = val
    return table


def unphased_coset_mass_doubling(G_mat, F, shift_c, J_steps=6, base_box=3):
    """Compute unphased positive-real coset mass table via Paper 03's unphased
    mass doubling (starting from scaled lattice 2^{J_steps} Z^r parity minima/ties,
    zero phased table Z_tau, zero complex numbers).
    """
    r = F.shape[0]
    # Exact Gram matrix in Z^r coords of L = F Z^r:
    G_L = F.T @ G_mat @ F
    # Shift in L coords: h = F^{-1} shift_c
    h = np.linalg.solve(F, shift_c)

    # At scale tau = 2^{J_steps}, find exact unphased masses on (h + alpha) + 2 tau Z^r
    # and on (0 + alpha) + 2 tau Z^r, then double J_steps times using strictly real
    # unphased coset doubling:
    # M_{tau/2}(h, a) = sum_b exp(-pi * delta(h, a, b)) * M_tau(h, a xor b) * M_tau(0, b)
    # Wait: even simpler in direct mass form (since here tau = 2^J is small for test):
    # At scale t = 2^J, define Theta_t(h, a) = sum_{v in h + a + 2 Z^r} exp(-pi t ||v||^2).
    # By parallelogram law: ||u||^2 + ||v||^2 = 2 ||(u+v)/2||^2 + 2 ||(u-v)/2||^2, so
    # Theta_{t/2}(h, a)^2 = sum_b Theta_t(h, a xor b) * Theta_t(0, b) !!
    # WAIT: check that identity!
    # sum_{u, v in h + a + 2 Z^r} exp(-pi (t/2) (||u||^2 + ||v||^2))
    #   = sum_{x in h + (a xor b) + 2 Z^r, y in b + 2 Z^r} exp(-pi t (||x||^2 + ||y||^2))
    #   = sum_b Theta_t(h, a xor b) * Theta_t(0, b)!
    # Taking the positive square root gives Theta_{t/2}(h, a) with ZERO complex arithmetic!
    # (Normalized by exp(-pi t d_{h,a}) in Paper 03/04 to prevent underflow at large t.)
    t_scale = 1 << J_steps

    def base_table(shift_vec):
        # Normalized Paper 03/04 base table using exact lower-triangular Babai centering
        # on F = [[I, 0], [F21, F22]] (zero skew miss even when H grows across levels!)
        s_half = r // 2
        F21 = F[s_half:, :s_half]
        F22_inv = np.linalg.inv(F[s_half:, s_half:])
        c_u = shift_c[:s_half]
        c_k = shift_c[s_half:]
        d_min = {}
        M_t = {}
        for a in itertools.product((0, 1), repeat=r):
            au = np.array(a[:s_half], dtype=float)
            ak = np.array(a[s_half:], dtype=float)
            cu_center = np.round((-c_u - au) / 2.0)
            qs = []
            for dmu in itertools.product(range(-base_box, base_box + 1), repeat=s_half):
                mu = cu_center + np.array(dmu, dtype=float)
                u_part = au + 2.0 * mu
                # Optimal k_part solves c_k + F21 u_part + F22 (ak + 2 mk) ~ 0
                target_k = -F22_inv @ (c_k + F21 @ u_part)
                ck_center = np.round((target_k - ak) / 2.0)
                for dmk in itertools.product(range(-base_box, base_box + 1), repeat=s_half):
                    mk = ck_center + np.array(dmk, dtype=float)
                    k_part = ak + 2.0 * mk
                    v = shift_c + F @ np.concatenate([u_part, k_part])
                    qs.append(float(v @ G_mat @ v))
            q0 = min(qs)
            d_min[a] = q0
            s_val = 0.0
            for q in qs:
                arg = t_scale * (q - q0)
                if arg < 60.0:
                    s_val += math.exp(-math.pi * arg)
            M_t[a] = s_val
        return d_min, M_t

    d_h, M_h = base_table(h)
    # Zero-shift base table: temporarily use zero shift_c
    orig_shift_c = shift_c
    shift_c = np.zeros(r)
    d_0, M_0 = base_table(np.zeros(r))
    shift_c = orig_shift_c

    cur_t = t_scale
    for _ in range(J_steps):
        half_t = cur_t * 0.5
        new_M_h = {}
        new_M_0 = {}
        for a in itertools.product((0, 1), repeat=r):
            acc_h = 0.0
            acc_0 = 0.0
            for b in itertools.product((0, 1), repeat=r):
                ab = tuple(a[i] ^ b[i] for i in range(r))
                # Theta_{cur_t}(ab) * Theta_{cur_t}(b) / exp(-pi * cur_t * d[a])
                # = exp(-pi * cur_t * (d[ab] + d_0[b] - d[a])) * M[ab] * M_0[b]
                dh_gap = cur_t * (d_h[ab] + d_0[b] - d_h[a])
                if dh_gap < 60.0:
                    acc_h += math.exp(-math.pi * dh_gap) * M_h[ab] * M_0[b]
                d0_gap = cur_t * (d_0[ab] + d_0[b] - d_0[a])
                if d0_gap < 60.0:
                    acc_0 += math.exp(-math.pi * d0_gap) * M_0[ab] * M_0[b]
            new_M_h[a] = math.sqrt(acc_h)
            new_M_0[a] = math.sqrt(acc_0)
        M_h = new_M_h
        M_0 = new_M_0
        cur_t = half_t

    return {a: math.exp(-math.pi * d_h[a]) * M_h[a] for a in M_h}


def three_table_gram(
    A,
    a,
    C,
    b0,
    c0,
    j,
    use_doubling=True,
    wrong_diag_xor=False,
    wrong_off_phase=False,
    drop_beta_one=False,
    wrong_F1_sign=False,
    early_zero_thresh=None,
):
    """Compute (G_{0,0}, G_{1,1}, G_{1,0}) using Paper 04's 3 unphased tables (Theorem 3.1)."""
    s = len(a)
    D, D_inv, e, A_p, H, _ = split_params(A, a, C, b0, c0, j)
    det_fac = 1.0 / math.sqrt(float(np.linalg.det(2.0 * A_p)))

    B_new = 0.5 * A_p
    M_y_inv = np.linalg.inv(2.0 * A_p)
    G_diag = np.block([[B_new, np.zeros((s, s))], [np.zeros((s, s)), M_y_inv]])

    sign_H = 2.0 if wrong_F1_sign else -2.0
    F1 = np.block([[np.eye(s), np.zeros((s, s))], [sign_H * H, np.eye(s)]])
    c_diag = np.concatenate([-2.0 * (D_inv @ a), -2.0 * (D @ b0)])

    eval_mass = unphased_coset_mass_doubling if use_doubling else unphased_coset_mass_direct

    # Table 1: single diagonal unphased positive-real table for BOTH |A_0|^2 and |A_1|^2
    th_diag = eval_mass(G_diag, F1, c_diag)

    G00 = 0.0
    G11 = 0.0
    for alpha, val in th_diag.items():
        au = alpha[:s]
        ak = alpha[s:]
        dot0 = sum(au[i] * ak[i] for i in range(s)) & 1
        G00 += ((-1.0) if dot0 else 1.0) * val
        if wrong_diag_xor:
            au1 = au
        else:
            au1 = tuple(au[i] ^ (1 if i == j else 0) for i in range(s))
        dot1 = sum(au1[i] * ak[i] for i in range(s)) & 1
        G11 += ((-1.0) if dot1 else 1.0) * val
    G00 *= det_fac
    G11 *= det_fac

    tables_used = 1
    if early_zero_thresh is not None and max(G00, G11) <= early_zero_thresh:
        return G00, G11, 0.0 + 0.0j, tables_used

    # Tables 2 and 3: off-diagonal G_{1,0} = A_1 * conj(A_0)
    E_j = np.eye(s) + np.outer(e, e)
    F_off = np.block([[np.eye(s), np.zeros((s, s))], [sign_H * H, E_j]])

    G10 = 0.0 + 0.0j
    betas = (0,) if drop_beta_one else (0, 1)
    for beta in betas:
        c_beta = np.concatenate([
            -(D_inv @ (2.0 * a - e)),
            -2.0 * (D @ b0) - 2.0 * (D @ C @ e) + float(beta) * e,
        ])
        th_off = eval_mass(G_diag, F_off, c_beta)
        tables_used += 1
        i_fac = (1.0 + 0.0j) if beta == 0 else (1.0j if not wrong_off_phase else -1.0j)
        acc = 0.0
        for alpha, val in th_off.items():
            au = alpha[:s]
            ak_tilde = alpha[s:]
            exp_bit = 0
            for i in range(s):
                if i != j:
                    exp_bit ^= (ak_tilde[i] & au[i])
            exp_bit ^= (beta & au[j])
            exp_bit ^= ak_tilde[j]
            acc += ((-1.0) if exp_bit else 1.0) * val
        G10 += i_fac * acc
    G10 *= det_fac

    return G00, G11, G10, tables_used


def recursive_paper04_eval(A, a, C, b0, c0, depth=0, min_eig_thresh=1.5, tau0=1e-9):
    """End-to-end cyclic binary coordinate recursion (Theorem 4.1)."""
    s = len(a)
    # Base case when A is already large enough that nearest lattice points suffice
    eigs = np.linalg.eigvalsh(A)
    if float(eigs[0]) >= min_eig_thresh:
        # Direct evaluation on tiny ball around round(a)
        center = np.round(a).astype(int)
        total = 0.0 + 0.0j
        for dz in itertools.product(range(-3, 4), repeat=s):
            zv = (center + np.array(dz)).astype(float)
            diff = zv - a
            quad = float(diff @ A @ diff)
            phase = float(zv @ C @ zv + b0 @ zv + c0)
            total += math.exp(-math.pi * quad) * cmath.exp(2j * math.pi * phase)
        return total, 0

    j = depth % s
    G00, G11, G10, tbls = three_table_gram(
        A, a, C, b0, c0, j, use_doubling=True, early_zero_thresh=4.0 * tau0 * tau0
    )
    if max(G00, G11) <= 4.0 * tau0 * tau0:
        return 0.0 + 0.0j, tbls

    _, _, _, _, _, children = split_params(A, a, C, b0, c0, j)
    # Pick larger child p*
    if G00 >= G11:
        p_star = 0
        # A_0 + A_1 = A_0 * (1 + G_{1,0} / G_{0,0})
        ratio = G10 / G00
    else:
        p_star = 1
        # A_0 + A_1 = A_1 * (1 + conj(G_{1,0}) / G_{1,1})
        ratio = G10.conjugate() / G11

    A_c, a_c, H_c, b_c, c_c = children[p_star]
    val_child, sub_tbls = recursive_paper04_eval(
        A_c, a_c, H_c, b_c, c_c, depth=depth + 1, min_eig_thresh=min_eig_thresh, tau0=tau0
    )
    return val_child * (1.0 + ratio), tbls + sub_tbls


def test_cancellation_and_three_tables():
    """Verify Theorem 2.2 and Theorem 3.1 on rank s = 1 and s = 2 instances."""
    cases = [
        (
            "s1_generic",
            np.array([[0.35]]),
            np.array([0.27]),
            np.array([[0.19]]),
            np.array([-0.41]),
            0.13,
            0,
        ),
        (
            "s2_j0",
            np.array([[0.42, 0.11], [0.11, 0.37]]),
            np.array([0.31, -0.23]),
            np.array([[0.17, -0.09], [-0.09, 0.29]]),
            np.array([0.14, -0.37]),
            0.22,
            0,
        ),
        (
            "s2_j1",
            np.array([[0.38, -0.13], [-0.13, 0.45]]),
            np.array([-0.18, 0.44]),
            np.array([[-0.21, 0.13], [0.13, 0.11]]),
            np.array([-0.29, 0.18]),
            -0.31,
            1,
        ),
    ]
    max_err = 0.0
    for name, A, a, C, b0, c0, j in cases:
        _, _, _, _, _, children = split_params(A, a, C, b0, c0, j)
        A0 = direct_gaussian_sum(*children[0], box=8)
        A1 = direct_gaussian_sum(*children[1], box=8)
        S_full = direct_gaussian_sum(A, a, C, b0, c0, box=10)
        assert abs((A0 + A1) - S_full) < 1e-13

        G00, G11, G10, tbls = three_table_gram(A, a, C, b0, c0, j, use_doubling=True)
        assert tbls == 3
        e00 = abs(G00 - abs(A0) ** 2)
        e11 = abs(G11 - abs(A1) ** 2)
        e10 = abs(G10 - A1 * A0.conjugate())
        max_err = max(max_err, e00, e11, e10)
        assert max(e00, e11, e10) < 1e-12, f"Mismatch on {name}: {(e00, e11, e10)}"
    return len(cases), max_err


def test_end_to_end_recursion_and_early_exit():
    """Verify full cyclic binary recursion and 1-table early zero-test exit."""
    # Nonzero cyclic recursion (s = 2, starts with small eigenvalues so depth >= 4)
    A = np.array([[0.22, 0.05], [0.05, 0.19]])
    a = np.array([0.33, -0.17])
    C = np.array([[0.13, 0.07], [0.07, -0.19]])
    b0 = np.array([0.21, -0.35])
    c0 = 0.09
    S_rec, total_tbls = recursive_paper04_eval(A, a, C, b0, c0, depth=0, min_eig_thresh=1.5)
    S_dir = direct_gaussian_sum(A, a, C, b0, c0, box=12)
    err_rec = abs(S_rec - S_dir)
    assert err_rec < 1e-12, f"Recursive error {err_rec}"

    # Zero-sum test (exact cancellation: a = 0, C = 0, b0 = (1/2, 0), A_0 + A_1 = 0
    # Wait: even better, construct a sum with A_0 = 0 AND A_1 = 0 by choosing
    # C = 0, b0 = (1/4, 0), wait: for A_0 = 0 and A_1 = 0, take b0 = (1/4, 1/2) and a = (0, 0)
    # with diagonal A: in coord 1, z_1 -> -z_1 gives real sum; shift a_1 = 1/2 with b_{0,1} = 1/2:
    # sum_{z_1} exp(-pi A_{11} (z_1 - 1/2)^2) (-1)^{z_1} = 0 identically by z_1 <-> 1 - z_1!
    # Splitting coord j = 0 leaves BOTH A_0 = 0 and A_1 = 0 identically!)
    A_z = np.array([[0.35, 0.0], [0.0, 0.35]])
    a_z = np.array([0.15, 0.5])
    C_z = np.zeros((2, 2))
    b0_z = np.array([0.11, 0.5])
    c0_z = 0.0
    S_zero, zero_tbls = recursive_paper04_eval(A_z, a_z, C_z, b0_z, c0_z, depth=0, tau0=1e-6)
    assert S_zero == 0.0 + 0.0j
    assert zero_tbls == 1, f"Expected early exit after 1 table, used {zero_tbls}"
    return err_rec, total_tbls, zero_tbls


def run_red_witness_mutants():
    """Five targeted red-witness mutants; every one must fail verification."""
    A = np.array([[0.42, 0.11], [0.11, 0.37]])
    a = np.array([0.31, -0.23])
    C = np.array([[0.17, -0.09], [-0.09, 0.29]])
    b0 = np.array([0.14, -0.37])
    c0 = 0.22
    j = 0
    _, _, _, _, _, children = split_params(A, a, C, b0, c0, j)
    A0 = direct_gaussian_sum(*children[0], box=8)
    A1 = direct_gaussian_sum(*children[1], box=8)
    true_G00, true_G11, true_G10 = abs(A0) ** 2, abs(A1) ** 2, A1 * A0.conjugate()

    rejected = []

    # Mutant 1: Omit XOR e_j when reading |A_1|^2 from the diagonal table
    _, G11_m1, _, _ = three_table_gram(A, a, C, b0, c0, j, wrong_diag_xor=True)
    assert abs(G11_m1 - true_G11) > 1e-2
    rejected.append("M1_omit_diag_xor_ej")

    # Mutant 2: Flip i^beta to (-i)^beta on the beta=1 off-diagonal table
    _, _, G10_m2, _ = three_table_gram(A, a, C, b0, c0, j, wrong_off_phase=True)
    assert abs(G10_m2 - true_G10) > 1e-2
    rejected.append("M2_flip_i_beta_sign")

    # Mutant 3: Drop beta=1 table from off-diagonal G_{1,0}
    _, _, G10_m3, _ = three_table_gram(A, a, C, b0, c0, j, drop_beta_one=True)
    assert abs(G10_m3 - true_G10) > 1e-2
    rejected.append("M3_drop_beta_one_table")

    # Mutant 4: Flip sign of -2H block in F_1 / F_off
    G00_m4, _, G10_m4, _ = three_table_gram(A, a, C, b0, c0, j, wrong_F1_sign=True)
    assert max(abs(G00_m4 - true_G00), abs(G10_m4 - true_G10)) > 1e-2
    rejected.append("M4_wrong_F1_block_sign")

    # Mutant 5: Wrong child coordinate (split j=1 but compare against j=0 children)
    G00_m5, G11_m5, G10_m5, _ = three_table_gram(A, a, C, b0, c0, j=1)
    assert max(abs(G00_m5 - true_G00), abs(G11_m5 - true_G11), abs(G10_m5 - true_G10)) > 1e-2
    rejected.append("M5_wrong_split_coordinate")

    return rejected


def main():
    n_cases, max_err = test_cancellation_and_three_tables()
    err_rec, total_tbls, zero_tbls = test_end_to_end_recursion_and_early_exit()
    rejected = run_red_witness_mutants()

    print(f"Thm 2.2 & 3.1 three-table Gram: PASS ({n_cases} cases, max_err={max_err:.2e})")
    print(f"Thm 4.1 cyclic recursion: PASS (err={err_rec:.2e}, tables={total_tbls})")
    print(f"Thm 3.1 early zero-test exit: PASS (tables_used={zero_tbls})")
    print(f"Red-witness mutants: PASS ({len(rejected)}/5 rejected: {', '.join(rejected)})")


if __name__ == "__main__":
    main()
