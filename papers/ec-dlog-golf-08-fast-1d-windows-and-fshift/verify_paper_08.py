#!/usr/bin/env python3
"""
Standalone verification and red-witness suite for Paper 08:
One-Dimensional Short Boxes, Fast eps=1/32 Contour Extrapolation,
and One-Variable Richardson-Midpoint Shift Windows.

Usage:
  python3 verify_paper_08.py          # run all theorem checks + all 6 red-witness mutants
  python3 verify_paper_08.py --red    # identical
"""

import cmath
from decimal import Decimal, getcontext
import math
import sys

getcontext().prec = 65


def _dec_pi():
    def atan_inv(m):
        md = Decimal(m)
        term = Decimal(1) / md
        m2 = md * md
        tot = term
        k = 1
        while True:
            term = -term / m2
            add = term / (2 * k + 1)
            if abs(add) < Decimal("1e-60"):
                break
            tot += add
            k += 1
        return tot
    return Decimal(4) * (Decimal(4) * atan_inv(5) - atan_inv(239))


PI_DEC = _dec_pi()


def _dec_F(x):
    ax = abs(x)
    if ax > Decimal("6.2"):
        return Decimal("0.5") if x > 0 else Decimal("-0.5")
    x2 = x * x
    term = x
    tot = term
    for k in range(1, 500):
        term = -term * PI_DEC * x2 / Decimal(k)
        add = term / Decimal(2 * k + 1)
        tot += add
        if abs(add) < Decimal("1e-58"):
            break
    return tot


def _lagrange_at_zero_dec(xs):
    ws = []
    for i in range(len(xs)):
        w = Decimal(1)
        for j in range(len(xs)):
            if i != j:
                w *= (-xs[j]) / (xs[i] - xs[j])
        ws.append(w)
    return ws


def _F_float(x):
    return 0.5 * math.erf(math.sqrt(math.pi) * x)


def _A_recip(Pq, odd_m):
    tot = 0.0 + 0.0j
    for k in range(Pq):
        tot += cmath.exp(2j * math.pi * (odd_m * k) / (2.0 * Pq))
    return -tot / (2.0 * Pq)


# ---------------------------------------------------------------------------
# Theorem 2.1: Unboxed-j_i 1d-box reduction of lemma:short
# ---------------------------------------------------------------------------
def check_thm_2_1_1d_box(mutant_eps_zero=False):
    D = 6.0
    P_nodes = [80, 105, 138, 180, 236, 310, 405]
    t_nodes = [1.0 / p for p in P_nodes]
    w_p = []
    for i in range(len(t_nodes)):
        w = 1.0
        for j in range(len(t_nodes)):
            if i != j:
                w *= (0.0 - t_nodes[j]) / (t_nodes[i] - t_nodes[j])
        w_p.append(w)

    def eval_unboxed_j(x, Pq, eps_val):
        damp = math.exp(-math.pi * eps_val * x * x) if eps_val * x * x < 200 else 0.0
        if damp == 0.0:
            return 0.0j
        tot = 0.0j
        for j in range(-75, 76):
            r = 2 * j + 1
            xi = r / (2.0 * D)
            g = math.exp(-math.pi * xi * xi)
            if g < 1e-30:
                continue
            tot += g * _A_recip(Pq, r) * (cmath.exp(2j * math.pi * xi * x) - cmath.exp(2j * math.pi * xi * 0.5 * x))
        return damp * tot

    # Verify pole-free node bound |A(1/P', 2j+1)| <= 1/2 across odd r
    max_A = max(abs(_A_recip(80, 2 * j + 1)) for j in range(-80, 80))
    assert max_A <= 0.5 + 1e-12

    if mutant_eps_zero:
        est = sum(w * eval_unboxed_j(2.0 * D + 2.0, p, 0.0) for w, p in zip(w_p, P_nodes))
        truth = _F_float(2.0 * D + 2.0) - _F_float(D + 1.0)
        err = abs(est - truth)
        assert err < 1e-6, f"M1_eps_zero_aliasing caught at x=2D+2: err={err:.6f}"
        return

    pts = (-12.0, -0.42, 0.37, 1.25, 2.0 * D + 2.0)
    max_err = max(
        abs(sum(w * eval_unboxed_j(x, p, 2.0) for w, p in zip(w_p, P_nodes))
            - math.exp(-math.pi * 2.0 * x * x) * (_F_float(x) - _F_float(0.5 * x)))
        for x in pts
    )
    assert max_err < 1e-12
    k2d = 2.0 * math.log(3.0) / math.log(5.0 / 3.0)
    k1d = 1.0 * math.log(3.0) / math.log(5.0 / 3.0)
    assert abs(k2d / k1d - 2.0) < 1e-12
    return max_err, max_A, k2d, k1d


# ---------------------------------------------------------------------------
# Theorem 3.1: Fast eps=1/32 Cauchy contour (512x l0, 1365x P)
# ---------------------------------------------------------------------------
def check_thm_3_1_fast_eps(mutant_eps2=False):
    xs = [Decimal(z) - Decimal("0.3") for z in range(-10, 11)]
    zs = [Decimal(z) for z in range(-10, 11)]
    fvals = [_dec_F(x) - _dec_F(x / Decimal(2)) for x in xs]

    def H_dec(eps):
        return sum((-PI_DEC * (Decimal("0.2") * z * z + eps * x * x)).exp() * fv for z, x, fv in zip(zs, xs, fvals))

    truth = H_dec(Decimal(0))
    l0 = 16
    if mutant_eps2:
        es = [Decimal(2) + Decimal(j) / Decimal(64 * l0) for j in range(l0 + 1)]
        ws = _lagrange_at_zero_dec(es)
        err = float(abs(sum(w * H_dec(e) for w, e in zip(ws, es)) - truth))
        assert err < 1e-10, f"M2_base_eps2_at_l0_16 failed: err={err:.3e}"
        return

    es = [Decimal(1) / Decimal(32) + Decimal(j) / Decimal(64 * l0) for j in range(l0 + 1)]
    ws = _lagrange_at_zero_dec(es)
    err = float(abs(sum(w * H_dec(e) for w, e in zip(ws, es)) - truth))
    assert err < 1e-19

    # Verify weight sum bound sum |w_j| < 2^{5 * l0} across l0 = 8, 16, 24, 32
    max_bits_per_l0 = 0.0
    for l_test in (8, 16, 24, 32):
        e_t = [Decimal(1) / Decimal(32) + Decimal(j) / Decimal(64 * l_test) for j in range(l_test + 1)]
        w_t = _lagrange_at_zero_dec(e_t)
        wsum = sum(abs(w) for w in w_t)
        bits_per = math.log2(float(wsum)) / l_test
        max_bits_per_l0 = max(max_bits_per_l0, bits_per)
        assert bits_per < 5.0, f"weight bound failed at l0={l_test}: {bits_per}"

    # Verify Cauchy contraction ratio <= 1/2 on c=1/32, r=7/64
    c_val, r_val = 1.0 / 32.0, 7.0 / 64.0
    assert c_val - r_val > -1.0 / 8.0
    max_cauchy_ratio = (3.0 / 64.0) / (r_val - 1.0 / 64.0)
    assert abs(max_cauchy_ratio - 0.5) < 1e-15
    return err, max_bits_per_l0, 16384.0 / 12.0


# ---------------------------------------------------------------------------
# Proposition 3.2: Mandatory outer-tail fix R_1 = 8 R, D = 20 R
# ---------------------------------------------------------------------------
def check_prop_3_2_outer_tail(mutant_unscaled_r1=False, mutant_d16=False):
    eps = 1.0 / 32.0
    R = 4.0
    R1 = R if mutant_unscaled_r1 else 8.0 * R
    D = 16.0 * R if mutant_d16 else 20.0 * R

    outer_decay = math.exp(-math.pi * eps * (R1 ** 2))
    target_decay = math.exp(-2.0 * math.pi * (R ** 2))
    if mutant_unscaled_r1:
        assert outer_decay <= target_decay * 1.01, (
            f"M3_unscaled_R1_outer_tail failed: {outer_decay:.3e} >> {target_decay:.3e}"
        )
        return

    assert abs(outer_decay - target_decay) <= 1e-15 * target_decay + 1e-300

    # Poisson wrap error on |u| <= 2 R_1 = 16 R: 4 * exp(-pi * (D - 2 R_1)^2)
    wrap_margin = D - 2.0 * R1
    wrap_err = 4.0 * math.exp(-math.pi * (wrap_margin ** 2))
    if mutant_d16:
        assert wrap_err < 2.0 ** (-2.0 * R), (
            f"M4_undersized_D_16R failed: wrap_margin={wrap_margin}, wrap_err={wrap_err:.3e}"
        )
        return

    assert wrap_margin == 4.0 * R and wrap_err < 2.0 ** (-2.0 * R)
    # Concrete R=2 aliasing check: D=40 -> exp(-pi * (1/32) * 40^2) = 6.04e-69
    alias_r2 = math.exp(-math.pi * eps * (40.0 ** 2))
    assert alias_r2 < 1e-65
    d_shrink = (16384.0 / 12.0) * (8.0 / 20.0)
    return outer_decay, alias_r2, d_shrink


# ---------------------------------------------------------------------------
# Theorem 4.1: 1-variable Richardson-midpoint f_shift collapse
# ---------------------------------------------------------------------------
def check_thm_4_1_richardson_fshift(mutant_raw=False, mutant_odd_h=False):
    def I_M(M, x):
        t = Decimal(1) / Decimal(M)
        return t * sum((-PI_DEC * (x - (Decimal(m) + Decimal("0.5")) * t) ** 2).exp() for m in range(M))

    if mutant_raw:
        x = Decimal("0.37")
        err = float(abs(I_M(20, x) - (_dec_F(x) - _dec_F(x - Decimal(1)))))
        assert err < 1e-12, f"M5_raw_midpoint_no_richardson failed: err={err:.3e}"
        return

    Ps = list(range(20, 31))
    xs_test = [Decimal(s) for s in ("-1.3", "-0.2", "0.0", "0.37", "0.5", "1.1")]

    if mutant_odd_h:
        # Extrapolate in 1/M instead of 1/M^2 on same nodes
        ts1 = [Decimal(1) / Decimal(p) for p in Ps]
        ws1 = _lagrange_at_zero_dec(ts1)
        x = Decimal("0.37")
        truth = _dec_F(x) - _dec_F(x - Decimal(1))
        err1 = float(abs(sum(w * I_M(p, x) for w, p in zip(ws1, Ps)) - truth))
        assert err1 < 1e-25, f"M6_odd_h_powers_richardson lost >10^10 accuracy: err={err1:.3e}"
        return

    ts2 = [Decimal(1) / Decimal(p * p) for p in Ps]
    ws2 = _lagrange_at_zero_dec(ts2)
    max_err_30 = 0.0
    for x in xs_test:
        truth = _dec_F(x) - _dec_F(x - Decimal(1))
        est = sum(w * I_M(p, x) for w, p in zip(ws2, Ps))
        max_err_30 = max(max_err_30, float(abs(est - truth)))
    assert max_err_30 < 1e-29

    # Higher order check: M in [50..64] -> < 1e-44
    Ps_hi = list(range(50, 65))
    ws_hi = _lagrange_at_zero_dec([Decimal(1) / Decimal(p * p) for p in Ps_hi])
    x0 = Decimal("0.37")
    err_hi = float(abs(sum(w * I_M(p, x0) for w, p in zip(ws_hi, Ps_hi)) - (_dec_F(x0) - _dec_F(x0 - Decimal(1)))))
    assert err_hi < 1e-43
    return max_err_30, err_hi


# ---------------------------------------------------------------------------
# Proposition 4.2: Multiplicative Haar / Mellin identity for f_half
# ---------------------------------------------------------------------------
def check_prop_4_2_mellin_haar():
    # Verify f_half(x) = int_{1/2}^1 x exp(-pi (t x)^2) dt (exact multiplicative Haar representation)
    # and Mellin transform: int_0^infty x^{s-1} (F(x) - F(x/2)) dx
    # = (2^s - 1) Gamma((s+1)/2) / (2 s pi^{(s+1)/2}) for s > 0.
    N_int = 2000
    a_i, b_i = 0.5, 1.0
    h_i = (b_i - a_i) / N_int
    max_rep_err = 0.0
    for x in (0.15, 0.73, 1.85, 3.2):
        # Simpson rule on [1/2, 1]
        tot = 0.0
        for k in range(N_int + 1):
            t = a_i + k * h_i
            wt = 1.0 if (k == 0 or k == N_int) else (4.0 if k % 2 == 1 else 2.0)
            tot += wt * x * math.exp(-math.pi * (t * x) ** 2)
        approx = tot * h_i / 3.0
        exact = _F_float(x) - _F_float(0.5 * x)
        max_rep_err = max(max_rep_err, abs(approx - exact))
    assert max_rep_err < 1e-13

    # Verify Mellin transform at s = 1.5, 2.0, 3.0 via trapezoidal rule in u = log x
    max_mellin_err = 0.0
    du = 0.02
    us = [-12.0 + k * du for k in range(800)]  # x from e^{-12} to e^4
    for s in (1.5, 2.0, 3.0):
        num = sum(du * (math.exp(u) ** s) * (_F_float(math.exp(u)) - _F_float(0.5 * math.exp(u))) for u in us)
        exact = ((2.0 ** s) - 1.0) * math.gamma(0.5 * (s + 1.0)) / (2.0 * s * (math.pi ** (0.5 * (s + 1.0))))
        max_mellin_err = max(max_mellin_err, abs(num - exact))
    assert max_mellin_err < 1e-10
    return max_rep_err, max_mellin_err


def main():
    e1d, mA, k2d, k1d = check_thm_2_1_1d_box()
    print(f"Thm 2.1 Unboxed-j_i 1d-box: PASS (err={e1d:.3e}, max|A|={mA:.4f}<=0.5, K_rec {k2d:.3f}->{k1d:.3f})")

    ef, bpl, pcut = check_thm_3_1_fast_eps()
    print(f"Thm 3.1 Fast eps=1/32 contour: PASS (l0=16 err={ef:.3e}, wt={bpl:.3f}*l0<5*l0, P-cut={pcut:.1f}x)")

    od, al2, dsh = check_prop_3_2_outer_tail()
    print(f"Prop 3.2 Outer-tail R1=8R D=20R: PASS (R=2 D=40 alias={al2:.2e}, D-cut={dsh:.1f}x)")

    er30, erhi = check_thm_4_1_richardson_fshift()
    print(f"Thm 4.1 Richardson f_shift: PASS (M in [20..30] err={er30:.3e}, [50..64] err={erhi:.3e})")

    rep_e, mel_e = check_prop_4_2_mellin_haar()
    print(f"Prop 4.2 Mellin/Haar f_half: PASS (rep_err={rep_e:.3e}, Mellin_err={mel_e:.3e})")

    mutants = [
        ("M1_eps_zero_aliasing", lambda: check_thm_2_1_1d_box(mutant_eps_zero=True)),
        ("M2_base_eps2_at_l0_16", lambda: check_thm_3_1_fast_eps(mutant_eps2=True)),
        ("M3_unscaled_R1_outer_tail", lambda: check_prop_3_2_outer_tail(mutant_unscaled_r1=True)),
        ("M4_undersized_D_16R", lambda: check_prop_3_2_outer_tail(mutant_d16=True)),
        ("M5_raw_midpoint_no_richardson", lambda: check_thm_4_1_richardson_fshift(mutant_raw=True)),
        ("M6_odd_h_powers_richardson", lambda: check_thm_4_1_richardson_fshift(mutant_odd_h=True)),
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
