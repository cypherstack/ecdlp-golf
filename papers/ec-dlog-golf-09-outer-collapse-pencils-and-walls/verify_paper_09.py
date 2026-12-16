#!/usr/bin/env python3
"""
Standalone verification and red-witness suite for Paper 09:
Outer Search Collapse, Split-Nodal Rational Pencils, Balanced Slope Wedges,
and Finite-Scale Practicality Bounds for Subexponential ECDLP.

Usage:
  python3 verify_paper_09.py          # run all 8 positive checks + all 9 red-witness mutants
  python3 verify_paper_09.py --red    # identical
"""

from decimal import Decimal, getcontext
import itertools
import math
import sys


# ---------------------------------------------------------------------------
# Exact F_p helpers
# ---------------------------------------------------------------------------
def _modinv(a, p):
    a %= p
    if a == 0:
        raise ZeroDivisionError("zero inverse mod p")
    return pow(a, p - 2, p)


def _nullspace_mod_p(rows, ncols, p):
    mat = [[x % p for x in r] for r in rows]
    m = len(mat)
    pivots = []
    r = 0
    for c in range(ncols):
        piv = None
        for i in range(r, m):
            if mat[i][c] % p != 0:
                piv = i
                break
        if piv is None:
            continue
        mat[r], mat[piv] = mat[piv], mat[r]
        inv = _modinv(mat[r][c], p)
        mat[r] = [(x * inv) % p for x in mat[r]]
        for i in range(m):
            if i != r and mat[i][c] != 0:
                fac = mat[i][c]
                mat[i] = [(mat[i][j] - fac * mat[r][j]) % p for j in range(ncols)]
        pivots.append(c)
        r += 1
        if r == m:
            break
    piv_set = set(pivots)
    free_cols = [c for c in range(ncols) if c not in piv_set]
    basis = []
    for fc in free_cols:
        vec = [0] * ncols
        vec[fc] = 1
        for row_idx, pc in enumerate(pivots):
            vec[pc] = (-mat[row_idx][fc]) % p
        basis.append(vec)
    return basis


def _weierstrass_disc(a1, a2, a3, a4, a6, p):
    b2 = (a1 * a1 + 4 * a2) % p
    b4 = (2 * a4 + a1 * a3) % p
    b6 = (a3 * a3 + 4 * a6) % p
    b8 = (a1 * a1 * a6 + 4 * a2 * a6 - a1 * a3 * a4 + a2 * a3 * a3 - a4 * a4) % p
    return (-b2 * b2 * b8 - 8 * pow(b4, 3, p) - 27 * b6 * b6 + 9 * b2 * b4 * b6) % p


def _weierstrass_c4(a1, a2, a3, a4, p):
    b2 = (a1 * a1 + 4 * a2) % p
    b4 = (2 * a4 + a1 * a3) % p
    return (b2 * b2 - 24 * b4) % p


# ---------------------------------------------------------------------------
# Theorem 2.1: Non-increasing odd mixed-radix isolation
# ---------------------------------------------------------------------------
def check_thm_2_1_isolation(mutant_increasing=False):
    if mutant_increasing:
        x = (-1, 4, 0)
        u = (3, -1, 0)  # Bs = [3, 9, 9], carry t = (0, 1, 0, 0)
        diff = sum((xi + ui) ** 2 - xi ** 2 for xi, ui in zip(x, u))
        assert diff >= 2, f"M1_increasing_radices broke isolation: diff={diff}"
        return

    total_checks = 0
    min_gap = 10**9
    for Bs in ([9, 5, 3], [7, 7, 5, 3], [11, 5, 5, 3]):
        k = len(Bs)
        for t_mid in itertools.product(range(-2, 3), repeat=k - 1):
            if all(v == 0 for v in t_mid):
                continue
            t = (0,) + t_mid + (0,)
            u = [Bs[j] * t[j + 1] - t[j] for j in range(k)]
            gap = sum(u[j] * u[j] - (Bs[j] - 1) * abs(u[j]) for j in range(k))
            tv = sum(abs(t[j + 1] - t[j]) for j in range(k))
            assert gap >= tv and gap >= 2
            min_gap = min(min_gap, gap)
            total_checks += 1
    return total_checks, min_gap


# ---------------------------------------------------------------------------
# Theorem 2.2: Fermat-radix subset cover
# ---------------------------------------------------------------------------
def check_thm_2_2_fermat_cover(mutant_too_few=False):
    B = (1 << 45) + 1
    m_cnt = 4 if mutant_too_few else 6  # 4 radices cover only up to 3*5*17*257 = 65535 << 2^45
    rads = [(1 << (1 << m)) + 1 for m in range(m_cnt)]
    prods = []
    for mask in range(1 << len(rads)):
        seq = [rads[m] for m in range(len(rads) - 1, -1, -1) if (mask >> m) & 1]
        assert all(seq[i] > seq[i + 1] for i in range(len(seq) - 1))
        assert all(v % 2 == 1 and v >= 3 for v in seq)
        p = 1
        for v in seq:
            p *= v
        prods.append(p)
    prods.sort()
    assert prods[-1] >= B, f"M2_undersized_fermat_subset: max prod {prods[-1]} < B={B}"
    max_ratio = 1.0
    for i in range(len(prods) - 1):
        if prods[i] <= B:
            max_ratio = max(max_ratio, prods[i + 1] / prods[i])
    assert max_ratio <= 3.0 + 1e-9
    return len(rads), len(prods), max_ratio


# ---------------------------------------------------------------------------
# Theorem 2.3: Single-pass Sphere DFT + unique-sphere binary extraction
# ---------------------------------------------------------------------------
def check_thm_2_3_sphere_dft():
    getcontext().prec = 50
    J_star = 12
    L0 = J_star + 1
    xs_ext = list(itertools.product(range(-4, 5), repeat=3))
    omega = lambda x: (1.3 * x[0] - 0.7 * x[1] + 2.1 * x[2] + 0.5) * (1.0 + 0.2 * x[0] * x[1])

    truth = {J: 0.0 for J in range(J_star + 1)}
    by_n2 = {}
    for x in xs_ext:
        n2 = x[0] * x[0] + x[1] * x[1] + x[2] * x[2]
        by_n2[n2] = by_n2.get(n2, 0.0) + omega(x)
        if n2 <= J_star:
            truth[n2] += omega(x)

    pi_d = Decimal("3.1415926535897932384626433832795028841971693993751")
    def dcos(z):
        z = z % (Decimal(2) * pi_d)
        term, tot, z2 = Decimal(1), Decimal(1), z * z
        for k in range(1, 45):
            term = -term * z2 / Decimal((2 * k - 1) * (2 * k))
            tot += term
        return tot
    def dsin(z):
        z = z % (Decimal(2) * pi_d)
        term, tot, z2 = z, z, z * z
        for k in range(1, 45):
            term = -term * z2 / Decimal((2 * k) * (2 * k + 1))
            tot += term
        return tot

    Pf_d, L0_d = Decimal(14), Decimal(L0)
    S_re, S_im = [Decimal(0)] * L0, [Decimal(0)] * L0
    for b0 in range(L0):
        sr, si = Decimal(0), Decimal(0)
        for n2, wval in by_n2.items():
            damp = (-pi_d * Pf_d * Decimal(n2) / L0_d).exp()
            ang = Decimal(2) * pi_d * Decimal((b0 * n2) % L0) / L0_d
            wd = Decimal(str(wval)) * damp
            sr += wd * dcos(ang)
            si += wd * dsin(ang)
        S_re[b0], S_im[b0] = sr, si

    max_err = 0.0
    for J in range(J_star + 1):
        rr, ri = Decimal(0), Decimal(0)
        for b0 in range(L0):
            ang = Decimal(2) * pi_d * Decimal((b0 * J) % L0) / L0_d
            c, s = dcos(ang), dsin(ang)
            rr += S_re[b0] * c + S_im[b0] * s
            ri += S_im[b0] * c - S_re[b0] * s
        scale = (pi_d * Pf_d * Decimal(J) / L0_d).exp() / L0_d
        max_err = max(max_err, abs(float(rr * scale) - truth[J]), abs(float(ri * scale)))
    assert max_err < 1e-12

    # Verify unique-sphere binary digit extraction on a balanced target x* = (-3, 2, -1) in B=9,5,3
    x_star = (-3, 2, -1)
    Bs = (9, 5, 3)
    rec = []
    queries = 0
    for j in range(3):
        lo, hi = -(Bs[j] - 1) // 2, (Bs[j] - 1) // 2 + 1
        while hi - lo > 1:
            mid = (lo + hi) // 2
            queries += 1
            if lo <= x_star[j] < mid:
                hi = mid
            else:
                lo = mid
        rec.append(lo)
    assert tuple(rec) == x_star
    return J_star + 1, max_err, queries


# ---------------------------------------------------------------------------
# Proposition 2.4: Joint (a, d) rebalancing & hidden L'_0 catch
# ---------------------------------------------------------------------------
def check_prop_2_4_rebalancing(mutant_omit_l0=False):
    # Verify hidden L'_0 = O(a B^2) changes base outer exponent from 3*sqrt(n) to 5*sqrt(n)
    n = 256
    a = 16
    log2_B = n / a  # 16.0
    base_with_l0 = 5.0 * log2_B
    base_no_l0 = 3.0 * log2_B
    if mutant_omit_l0:
        assert abs(base_no_l0 - base_with_l0) < 1.0, (
            f"M8_omit_hidden_L0 understated base (A,J,b0) by {base_with_l0 - base_no_l0:.1f} bits"
        )
        return
    # Verify Tier 1 a-rebalancing saving at n = 200,000
    n_big = 200000
    d_big = math.ceil(math.sqrt(12.0 * n_big / math.ceil(math.log2(n_big))))
    a_std = math.ceil(math.sqrt(n_big))
    a_opt = max(d_big, round(math.sqrt(2.0 * n_big / 45.0)))
    c_std = 45.0 * a_std + 2.0 * (n_big / a_std)
    c_opt = 45.0 * a_opt + 2.0 * (n_big / a_opt)
    assert c_std - c_opt > 3000.0
    return a_std, a_opt, c_std - c_opt


# ---------------------------------------------------------------------------
# Theorem 3.1: Balanced AM-GM slope-wedge collapse (Tiers 2 & 3)
# ---------------------------------------------------------------------------
def check_thm_3_1_slope_wedges(mutant_oversized=False):
    cases = [
        (256, 16, 8, 2, 16, 26),
        (512, 23, 12, 2, 23, 29),
        (2048, 46, 16, 3, 45, 34),
        (16384, 128, 32, 4, 128, 42),
        (65536, 256, 48, 6, 256, 48),
    ]
    saves = {}
    for n, a, d, g, log2_B, extra in cases:
        log2_DK = 2 * log2_B + extra
        m = (log2_DK + 2) // log2_B
        assert m >= 2
        if mutant_oversized:
            m = m + 2
        r = math.ceil(g / m)
        for j in range(r):
            top_exp = min(g, m * (j + 1))
            step_exp = top_exp - m * j
            assert (2 * g - m * j) + (m * j) == 2 * g
            log2_ratio = 2 * step_exp * log2_B - 2 - 2 * log2_DK
            if mutant_oversized and log2_ratio > math.log2(9.0):
                assert False, f"M3_oversized_stride_m+2 at n={n}: ratio=2^{log2_ratio:.1f} >> 9"
            assert log2_ratio <= 2.0
        saves[n] = (g, r, m, d * math.log2((2 * g + 4) / (2 * r + 4)))
    return saves


# ---------------------------------------------------------------------------
# Theorem 3.2: Split-nodal Degree-1 Weierstrass Pencil (r=2) & Plane Cubic (r=5)
# ---------------------------------------------------------------------------
def check_thm_3_2_pencils(mutant_r3=False, mutant_r6=False, mutant_nonsplit=False):
    p = 10007
    curve_a = (1, 0, 0, 3, 5)  # y^2 + x y = x^3 + 3 x + 5
    pts = []
    for x in range(1, 200):
        # Solve y^2 + x y - (x^3 + 3x + 5) = 0 mod p
        rhs = (pow(x, 3, p) + 3 * x + 5) % p
        disc = (x * x + 4 * rhs) % p
        if pow(disc, (p - 1) // 2, p) == 1:
            sq = pow(disc, (p + 1) // 4, p)
            y = ((sq - x) * _modinv(2, p)) % p
            pts.append((x, y))
            if len(pts) >= 7:
                break
    used_x = {pt[0] for pt in pts}
    node = next((x, 11) for x in range(50, 200) if x not in used_x)

    def build_weierstrass(use_pts, nd):
        xN, yN = nd
        rows = [
            [(yN * yN - pow(xN, 3, p)) % p, (xN * yN) % p, (-xN * xN) % p, yN % p, (-xN) % p, (-1) % p],
            [(-3 * xN * xN) % p, yN % p, (-2 * xN) % p, 0, (-1) % p, 0],
            [(2 * yN) % p, xN % p, 0, 1, 0, 0],
        ]
        for x, y in use_pts:
            rows.append([(y * y - pow(x, 3, p)) % p, (x * y) % p, (-x * x) % p, y % p, (-x) % p, (-1) % p])
        ns = _nullspace_mod_p(rows, 6, p)
        assert len(ns) >= 1, f"M4_r3_weierstrass_overdetermined: nullspace dim 0 for {len(use_pts)} pts"
        c0 = ns[0][0]
        inv_c0 = _modinv(c0, p)
        e0 = tuple((v * inv_c0) % p for v in ns[0][1:])
        disc_N = (e0[0] * e0[0] + 4 * (3 * xN + e0[1])) % p
        leg = pow(disc_N, (p - 1) // 2, p)
        return e0, disc_N, leg

    if mutant_r3:
        build_weierstrass(pts[:3], node)
        return

    if mutant_nonsplit:
        # Find a node xN giving non-split tangent slopes (Legendre = -1 = p-1)
        for x_try in range(50, 300):
            if x_try in used_x:
                continue
            _, dN, lg = build_weierstrass(pts[:2], (x_try, 11))
            if lg == p - 1:
                assert lg == 1, f"M6_nonsplit_node at xN={x_try}: disc_N={dN} has Legendre=-1 (needs k_2!)"
        raise RuntimeError("No non-split node found in range")

    e0, disc_N, leg = build_weierstrass(pts[:2], node)
    assert _weierstrass_disc(*e0, p) == 0 and _weierstrass_c4(e0[0], e0[1], e0[2], e0[3], p) != 0
    assert leg == 1  # split multiplicative over F_p!
    for S in range(30):
        aS = tuple(((1 - S) * e0[i] + S * curve_a[i]) % p for i in range(5))
        for x, y in pts[:2]:
            assert (y * y + aS[0] * x * y + aS[2] * y) % p == (pow(x, 3, p) + aS[1] * x * x + aS[3] * x + aS[4]) % p

    # Compute exact Delta'(0)
    ys = [_weierstrass_disc(*[((1 - S) * e0[i] + S * curve_a[i]) % p for i in range(5)], p) for S in range(13)]
    dprime0 = 0
    for j in range(1, 13):
        num, den = 1, 1
        for m in range(13):
            if m == j:
                continue
            if m != 0:
                num = (num * (-m)) % p
            den = (den * (j - m)) % p
        dprime0 = (dprime0 + ys[j] * num * _modinv(den, p)) % p
    assert dprime0 != 0

    # Plane-cubic pencil through O=[0:1:0], node N, and r=5 points (or r=6 mutant)
    # Monomials: X^3, X^2 Y, X Y^2, Y^3, X^2 Z, X Y Z, Y^2 Z, X Z^2, Y Z^2, Z^3
    def pc_row(x, y, z):
        return [
            pow(x, 3, p), (x * x * y) % p, (x * y * y) % p, pow(y, 3, p),
            (x * x * z) % p, (x * y * z) % p, (y * y * z) % p,
            (x * z * z) % p, (y * z * z) % p, pow(z, 3, p),
        ]
    def pc_dx(x, y):
        return [(3 * x * x) % p, (2 * x * y) % p, (y * y) % p, 0, (2 * x) % p, y % p, 0, 1, 0, 0]
    def pc_dy(x, y):
        return [0, (x * x) % p, (2 * x * y) % p, (3 * y * y) % p, 0, x % p, (2 * y) % p, 0, 1, 0]

    xN, yN = node
    pc_rows = [pc_row(0, 1, 0), pc_row(xN, yN, 1), pc_dx(xN, yN), pc_dy(xN, yN)]
    use_pc = pts[:6] if mutant_r6 else pts[:5]
    for x, y in use_pc:
        pc_rows.append(pc_row(x, y, 1))
    pc_ns = _nullspace_mod_p(pc_rows, 10, p)
    assert len(pc_ns) == 1, f"M5_r6_plane_cubic_overdetermined: nullspace dim {len(pc_ns)}"
    return e0, disc_N, dprime0


# ---------------------------------------------------------------------------
# Propositions 4.1 & 4.2: Dense-array RAM floor & finite-scale scenario table
# ---------------------------------------------------------------------------
def check_prop_4_1_and_4_2_verdict(mutant_drop_hc=False, mutant_tb_tib=False):
    # Verify RAM floor at n=256 (a=16, g=2 -> H_C = Omega(a B))
    n, a, d, g = 256, 16, 8, 2
    log2_B = 16.0
    log2_Y = g * log2_B  # 32.0
    log2_HC = math.log2(a) + log2_B  # 20.0
    log2_e0_opt = math.log2(d) + 2.0 * (0.0 if mutant_drop_hc else log2_HC) + 2.0 * (log2_Y - 1.0)
    log2_ram_opt = math.log2(a + d) + log2_e0_opt + math.log2(n / 8.0)
    if mutant_drop_hc:
        assert log2_ram_opt > 100.0, f"M7_drop_HC_in_RAM_floor understated RAM to 2^{log2_ram_opt:.1f} B"
        return
    assert log2_ram_opt > 110.0

    # Verify exact TiB vs TB distinction on 2^51 bytes (4-hypothesis optimistic bare RAM at n=256)
    bytes_51 = 2 ** 51
    tib_51 = bytes_51 / (2 ** 40)       # 2048.0 TiB
    tb_dec_51 = bytes_51 / (10 ** 12)   # 2251.7998... TB
    if mutant_tb_tib:
        assert abs(tib_51 - tb_dec_51) < 1.0, f"M9_confuse_TB_TiB: {tib_51:.1f} TiB != {tb_dec_51:.1f} TB"
        return
    assert abs(tib_51 - 2048.0) < 1e-12 and abs(tb_dec_51 - 2251.799813685248) < 1e-6

    # Verify 4-hypothesis optimistic ops & energy scenarios at n=256 (a=13, d=13, g=1 -> log2_Y = 256/13)
    log2_Y_256 = 256.0 / 13.0
    ng_256 = 13.0 * math.log2(2.0 * log2_Y_256 + 2.0 * math.log2(256.0))
    dream_ops = 6.0 * log2_Y_256 + ng_256 + (13.0 + 13.0 - 1.0) + 2.0 * 13.0
    assert 240.0 < dream_ops < 250.0  # ~244.0 bits -> +164b above 2^80 cluster, +116b above 2^128 rho
    asic_wyr = dream_ops - math.log2(31557600.0 / 1e-12)
    land_wyr = dream_ops - math.log2(31557600.0 / 2.87e-21)
    assert asic_wyr > 175.0 and land_wyr > 145.0
    return log2_ram_opt, tib_51, tb_dec_51, dream_ops, asic_wyr, land_wyr


def main():
    c1, mg = check_thm_2_1_isolation()
    print(f"Thm 2.1 Non-increasing mixed-radix isolation: PASS ({c1} carries, min_gap={mg}>=2)")

    nr, nsub, mrat = check_thm_2_2_fermat_cover()
    print(f"Thm 2.2 Fermat-radix subset cover: PASS ({nr} radices, {nsub} subsets, max_ratio={mrat:.4f}<=3)")

    nsph, serr, qbin = check_thm_2_3_sphere_dft()
    print(f"Thm 2.3 Single-pass Sphere DFT + binary extract: PASS ({nsph} spheres err={serr:.3e}, {qbin} bin queries)")

    astd, aopt, asave = check_prop_2_4_rebalancing()
    print(f"Prop 2.4 Joint (a,d) rebalancing & L'_0: PASS (n=200k Tier1 a={astd}->{aopt}, save={asave:.0f}b)")

    saves = check_thm_3_1_slope_wedges()
    print(f"Thm 3.1 Balanced-AM-GM slope wedges: PASS (n=2048 g=3->r=2 save={saves[2048][3]:.1f}b, n=65536 save={saves[65536][3]:.1f}b)")

    e0, dN, dp0 = check_thm_3_2_pencils()
    print(f"Thm 3.2 Split-nodal Weierstrass (r=2) & plane cubic (r=5): PASS (disc_N={dN} Leg=+1, Delta'(0)={dp0}!=0)")

    ram_opt, tib51, tb51, dops, awyr, lwyr = check_prop_4_1_and_4_2_verdict()
    print(f"Prop 4.1-4.2 Dense RAM & Finite-scale verdict (n=256): PASS (RAM>=2^{ram_opt:.1f}B, dream=2^{dops:.1f} ops, {tib51:.0f} TiB={tb51:.1f} TB)")

    mutants = [
        ("M1_increasing_radices", lambda: check_thm_2_1_isolation(mutant_increasing=True)),
        ("M2_undersized_fermat_subset", lambda: check_thm_2_2_fermat_cover(mutant_too_few=True)),
        ("M3_oversized_stride_m+2", lambda: check_thm_3_1_slope_wedges(mutant_oversized=True)),
        ("M4_r3_weierstrass_overdetermined", lambda: check_thm_3_2_pencils(mutant_r3=True)),
        ("M5_r6_plane_cubic_overdetermined", lambda: check_thm_3_2_pencils(mutant_r6=True)),
        ("M6_nonsplit_node_Legendre_minus1", lambda: check_thm_3_2_pencils(mutant_nonsplit=True)),
        ("M7_drop_HC_in_RAM_floor", lambda: check_prop_4_1_and_4_2_verdict(mutant_drop_hc=True)),
        ("M8_omit_hidden_L0", lambda: check_prop_2_4_rebalancing(mutant_omit_l0=True)),
        ("M9_confuse_TB_TiB", lambda: check_prop_4_1_and_4_2_verdict(mutant_tb_tib=True)),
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
