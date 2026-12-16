#!/usr/bin/env python3
"""Standalone verification and red-witness mutant suite for Paper 01:
Parallelogram tie-recovery for lattice Gaussian sums.
"""
import cmath
from fractions import Fraction
import itertools
import math
import numpy as np


def exact_lll(D_int):
    """Exact rational LLL with parameter 3/4 matching Section A.2 of gaussian.tex.

    Uses full backward size reduction in increasing column order before checking
    for an exchange, restarting after each exchange.
    """
    r = D_int.shape[0]
    U = [[1 if i == j else 0 for j in range(r)] for i in range(r)]

    def gram_matrix():
        # G = U^T D U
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
        # Round half to nearest integer deterministically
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
            return np.array(U, dtype=int), np.array(G, dtype=int), h2


def voronoi_cvp_integer(x_vec, A_list, D_int):
    """Exact Section A.2 Voronoi CVP slicer on integral lattice L_0.

    Given target x_vec in Z^r, Voronoi relevant list A_list (subset of L_0
    containing one shortest vector per nonzero class of L_0/2L_0 and its
    negative), and integral SPD metric D_int, returns a shortest vector
    y in x_vec + L_0 under y^T D_int y.
    """
    if len(A_list) == 0:
        return x_vec.copy()
    x = x_vec.astype(object).copy()
    # Compute squared norms and inner products in exact Python integers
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

    A_py = [tuple(int(t) for t in v) for v in A_list]
    A_norms = [dot(v, v) for v in A_py]

    nx2 = dot(x, x)
    if nx2 == 0:
        return np.zeros(r, dtype=int)
    # Least j >= 0 with 2^j >= 2*sqrt(nx2) + 1  <=>  (2^j - 1)^2 >= 4*nx2
    j = 0
    while (1 << j) <= 1 or ((1 << j) - 1) ** 2 < 4 * nx2:
        j += 1

    # Descend successively for 2^{j-1} L_0, ..., L_0
    for s in range(j - 1, -1, -1):
        scale = 1 << s
        while True:
            best_num = 1
            best_den = 1
            best_idx = -1
            for idx, v in enumerate(A_py):
                num = 2 * dot(x, v)
                den = scale * A_norms[idx]
                if num * best_den > best_num * den:
                    best_num = num
                    best_den = den
                    best_idx = idx
            if best_idx == -1:
                break
            v = A_py[best_idx]
            x = [x[k] - scale * v[k] for k in range(r)]
    return np.array([int(t) for t in x], dtype=int)


def inductive_prefix_ties_voronoi(D_int, kmax_offset=0, only_zero_delta=False):
    """Run Section A.2 LLL prefix construction augmented with Theorem 3.1
    Inductive Prefix Parallelogram Tie-Recovery using the real Voronoi slicer.

    Returns (U, G_lll, A_list_lll, T_r, query_count).
    """
    r = D_int.shape[0]
    U, G_full, _ = exact_lll(D_int)
    T_prev = {(): (0, {()})}
    A_prev = []  # Voronoi list for L_{i-1} in Z^{i-1} LLL coordinates
    queries = 0

    for i in range(1, r + 1):
        Gi = G_full[:i, :i]
        kmax = max(1, int(math.isqrt((1 << i) - 1)) + kmax_offset)
        # Scaled Voronoi list for 2 * L_{i-1} embedded into Z^i (last coord 0)
        A_2prev = [tuple(list(2 * np.array(v, dtype=int)) + [0]) for v in A_prev]

        mu_ik = {}
        wstar_ik = {}
        for eps_prev in itertools.product((0, 1), repeat=i - 1):
            for k in range(-kmax, kmax + 1):
                target = np.array(list(eps_prev) + [k], dtype=int)
                if i == 1:
                    w0 = target
                else:
                    queries += 1
                    w0 = voronoi_cvp_integer(target, A_2prev, Gi)
                n2 = int(w0 @ Gi @ w0)
                mu_ik[(eps_prev, k)] = n2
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
                deltas = [(0,) * (i - 1)] if only_zero_delta else list(T_prev.keys())
                for delta in deltas:
                    d_del, t_del = T_prev[delta]
                    eps_xor = tuple(a ^ b for a, b in zip(eps_prev, delta))
                    if mu_ik[(eps_xor, k)] + d_del == d_best:
                        for z_prev in t_del:
                            z_full = np.zeros(i, dtype=int)
                            if i > 1:
                                z_full[:i - 1] = z_prev
                            if int(w0 @ Gi @ z_full) == -d_del:
                                cand = w0 + 2 * z_full
                                assert int(cand @ Gi @ cand) == d_best
                                ties.add(tuple(int(t) for t in cand))
            T_curr[eps] = (d_best, ties)
            if any(eps):
                rep = sorted(ties)[0]
                A_curr.append(rep)
                neg_rep = tuple(-t for t in rep)
                if neg_rep != rep:
                    A_curr.append(neg_rep)
        T_prev = T_curr
        A_prev = A_curr

    return U, G_full, A_prev, T_prev, queries


def target_ties_parallelogram(
    two_q0_c, q_F, q_c, F_half_int, U, A_lll, T_r, D_int,
    use_plus_2v=True, use_xor=True
):
    """Run Theorem 3.2 Target Parallelogram Tie-Recovery for shift c.

    Inputs in scaled integer coordinates:
      - F_half_int = q_F * (F / 2) in Z^{r x r}, so q_F * F = 2 * F_half_int.
      - L_r = (q_F * F) Z^r = (q_F * F * U) Z^r in standard coords, with LLL Gram
        G_lll = (q_F * F * U)^T D_int (q_F * F * U).
      - q_0 = q_F * q_c. In 2 * q_0 coordinates:
          2 * q_0 * S_{c, a} = (2 * q_0 * c) + q_c * (q_F * F * a) + 2 * q_c * L_r
        Wait: S_{c, a} = c + (F/2) a + F Z^r, so scaling by q_0 = q_F * q_c:
          q_0 * S_{c, a} = (q_0 * c) + q_c * (q_F * F / 2) a + q_c * L_r.
      - Here two_q0_c is 2 * q_0 * c (an integer vector, allowing even half-scaled
        inputs cleanly; in practice q_0 * c is integral so two_q0_c is even).
    Returns (d_ca, T_ca, cvp_queries) in 2*q_0 coordinates (squared norms under D_int).
    """
    r = D_int.shape[0]
    B_orig = 2 * F_half_int  # q_F * F
    B_lll = B_orig @ U       # basis of L_r = q_F * Lambda
    # Scale Voronoi list of L_r by 2 * q_c to get Voronoi list of 2 * q_c * L_r = 2 * q_0 * Lambda
    A_scaled = [2 * q_c * (B_lll @ np.array(v, dtype=int)) for v in A_lll]

    # Map original F-parity b to LLL-parity eps = U^{-1} b mod 2
    U_inv = np.round(np.linalg.inv(U)).astype(int)
    assert np.array_equal(U @ U_inv, np.eye(r, dtype=int))

    # Build origin tie table in 2*q_0 coordinates:
    # 2 * q_0 * S_{0, b} = q_c * (2 * q_F * S_{0, b}) = q_c * (q_F * F * b + 2 * L_r)
    # Each v_lll in T_r[eps] represents B_lll @ v_lll in L_r (which is in 2 * q_F * S_{0, b}).
    # Scaling by q_c puts v_scaled = q_c * (B_lll @ v_lll) in 2 * q_0 * S_{0, b}!
    # Its squared norm under D_int is (q_c^2) * d_0b_lll.
    T_0_by_F = {}
    for b in itertools.product((0, 1), repeat=r):
        eps = tuple(int(x) & 1 for x in (U_inv @ np.array(b, dtype=int)))
        d_lll, ties_lll = T_r[eps]
        vecs = [q_c * (B_lll @ np.array(v, dtype=int)) for v in ties_lll]
        T_0_by_F[b] = ((q_c ** 2) * d_lll, vecs)

    d_ca = {}
    xstar_ca = {}
    cvp_queries = 0
    for a in itertools.product((0, 1), repeat=r):
        shift = two_q0_c + q_c * (B_orig @ np.array(a, dtype=int))
        cvp_queries += 1
        x0 = voronoi_cvp_integer(shift, A_scaled, D_int)
        d_ca[a] = int(x0 @ D_int @ x0)
        xstar_ca[a] = x0

    T_ca = {}
    for a in itertools.product((0, 1), repeat=r):
        x0 = xstar_ca[a]
        d0 = d_ca[a]
        ties = set()
        for b, (d_0b, vecs_0b) in T_0_by_F.items():
            ab = tuple(ai ^ bi for ai, bi in zip(a, b)) if use_xor else a
            if d_ca[ab] + d_0b == d0:
                for v in vecs_0b:
                    if use_plus_2v:
                        # Exact linear test <x0, v>_D == -||v||_D^2
                        if int(x0 @ D_int @ v) == -d_0b:
                            cand = x0 + 2 * v
                            assert int(cand @ D_int @ cand) == d0
                            ties.add(tuple(int(t) for t in cand))
                    else:
                        cand = x0 + v
                        if int(cand @ D_int @ cand) == d0:
                            ties.add(tuple(int(t) for t in cand))
        T_ca[a] = ties
    return d_ca, T_ca, cvp_queries


def brute_coset_ties_L(Gi, eps, bound=6):
    g = np.array(list(itertools.product(*[range(-bound + e, bound + 1, 2) for e in eps])), dtype=int)
    n2 = np.einsum('ni,ij,nj->n', g, Gi, g)
    m = int(n2.min())
    idx = np.where(n2 == m)[0]
    return m, {tuple(int(t) for t in g[j]) for j in idx}


def suite_a_universal_3r_bound(upper_delta=0):
    """Suite A: Verify sum_b |T(0,b)| <= 3^r and sum_a |T(c,a)| <= 3^r,
    exact sharpness on orthogonal lattices, exact root-lattice counts
    (A4=51, D4=49, E8=2401=7^4), and Voronoi / mod-3 injectivity.
    """
    # 1. Orthogonal lattices I_1..I_5 and anisotropic orthogonal diag(2,4,6,8)
    for r in range(1, 6):
        G = np.eye(r, dtype=int)
        total = 0
        for eps in itertools.product((0, 1), repeat=r):
            _, ties = brute_coset_ties_L(G, eps, bound=2)
            total += len(ties)
        assert total == 3 ** r, f"I_{r} expected {3**r}, got {total}"
        assert total <= (3 ** r) + upper_delta

    # Orthogonal lattice characterization: for I_4 with m coordinates of 2h integral,
    # total ties = 3^m * 2^{4-m} for all m = 0, 1, 2, 3, 4 (equality 3^4 iff m = 4).
    for m in range(5):
        # 4*h = (2, ..., 2 [m times], 1, ..., 1 [4-m times]) -> 2*h has exactly m integral coords
        four_h = np.array([2] * m + [1] * (4 - m), dtype=int)
        tot_m = 0
        for a in itertools.product((0, 1), repeat=4):
            shift = four_h + 2 * np.array(a, dtype=int)
            g = np.array(list(itertools.product(range(-2, 3), repeat=4)), dtype=int)
            pts = shift + 4 * g
            n2 = np.sum(pts * pts, axis=1)
            mn = int(n2.min())
            tot_m += int(np.sum(n2 == mn))
        expected_m = (3 ** m) * (2 ** (4 - m))
        assert tot_m == expected_m, f"m={m}: expected {expected_m}, got {tot_m}"

    # Verify distance-equality false-candidate example: Lambda=Z, h=0, a=b=1, y=v=1/2.
    # d_{0,0} + d_{0,1} = 0 + 1/4 = 1/4 = d_{0,1}, yet y + 2v = 3/2 fails <y, v> = -||v||^2.
    y_ex, v_ex = Fraction(1, 2), Fraction(1, 2)
    assert y_ex * v_ex != -(v_ex * v_ex) and (y_ex + 2 * v_ex) ** 2 != y_ex ** 2
    assert y_ex * (-v_ex) == -((-v_ex) ** 2) and (y_ex + 2 * (-v_ex)) ** 2 == y_ex ** 2

    # Anisotropic orthogonal diag(2, 4, 6, 8)
    G_aniso = np.diag([2, 4, 6, 8])
    tot_aniso = sum(len(brute_coset_ties_L(G_aniso, eps, bound=2)[1])
                    for eps in itertools.product((0, 1), repeat=4))
    assert tot_aniso == 81 == 3 ** 4

    # 2. Root lattices A_4 and D_4
    A4 = np.array([[2,-1,0,0],[-1,2,-1,0],[0,-1,2,-1],[0,0,-1,2]], dtype=int)
    D4 = np.array([[2,0,0,1],[0,2,0,1],[0,0,2,1],[1,1,1,2]], dtype=int)
    tot_A4 = sum(len(brute_coset_ties_L(A4, eps, bound=4)[1])
                 for eps in itertools.product((0, 1), repeat=4))
    tot_D4 = sum(len(brute_coset_ties_L(D4, eps, bound=4)[1])
                 for eps in itertools.product((0, 1), repeat=4))
    assert tot_A4 == 51 < 81
    assert tot_D4 == 49 < 81

    # 3. Exact E_8 coset tie count via orthogonal 2*E_8 coordinates:
    # 2*E_8 = {y in Z^8 : all y_i have same parity and sum(y_i) == 0 mod 4}.
    # Every shortest vector of E_8 / 2 E_8 has norm^2 in {0, 2, 4} in E_8,
    # hence norm^2 in {0, 8, 16} in 2*E_8, so |y_i| <= 4!
    # Even simpler: directly enumerate all y in 2*E_8 with ||y||^2 <= 16 and group by E_8 / 2E_8!
    # Basis B_E8 of 2*E_8 (columns):
    B_2E8 = np.array([
        [ 2, 0, 0, 0, 0, 0, 0, 1],
        [-2, 2, 0, 0, 0, 0, 0, 1],
        [ 0,-2, 2, 0, 0, 0, 0, 1],
        [ 0, 0,-2, 2, 0, 0, 0, 1],
        [ 0, 0, 0,-2, 2, 0, 0, 1],
        [ 0, 0, 0, 0,-2, 2, 0, 1],
        [ 0, 0, 0, 0, 0,-2, 2, 1],
        [ 0, 0, 0, 0, 0, 0, 0, 1],
    ], dtype=int)
    # Fix last column sign so sum(col) = 8 == 0 mod 4 (valid in 2*E_8!), det = 2^7 * 1 = 128?
    # Wait: det(E_8) = 1, so det(2*E_8) = 2^8 = 256! Column 6 should be (0,0,0,0,0,0,2,2)?
    # Standard basis of 2*E_8: e1-e2, e2-e3, ..., e6-e7, e6+e7 -> wait: (2,-2,0..), ..., (0..0,2,2,0), (1,1,1,1,1,1,1,1)
    B_2E8 = np.array([
        [ 2, 0, 0, 0, 0, 0, 0, 1],
        [-2, 2, 0, 0, 0, 0, 0, 1],
        [ 0,-2, 2, 0, 0, 0, 0, 1],
        [ 0, 0,-2, 2, 0, 0, 0, 1],
        [ 0, 0, 0,-2, 2, 0, 0, 1],
        [ 0, 0, 0, 0,-2, 2, 2, 1],
        [ 0, 0, 0, 0, 0,-2, 2, 1],
        [ 0, 0, 0, 0, 0, 0, 0, 1],
    ], dtype=int)
    # Check: col 6 is (0,0,0,0,0,2,2,0), sum=4; col 7 is (1,1,1,1,1,1,1,1), sum=8.
    # Let's check det(B_2E8) = 256!
    det_check = int(round(abs(np.linalg.det(B_2E8))))
    assert det_check == 256, f"det(2E8) expected 256, got {det_check}"
    B_inv_256 = np.round(256 * np.linalg.inv(B_2E8)).astype(int)
    assert np.array_equal(B_inv_256 @ B_2E8, 256 * np.eye(8, dtype=int))

    # Generate all y in 2*E_8 with ||y||^2 <= 16 (norm^2 <= 4 in E_8):
    # Norm^2 = 0: (0..0) -> 1 vector
    # Norm^2 = 8: (+-2, +-2, 0^6) [112] and (+-1)^8 with even # of -1 [128] -> 240 vectors
    # Norm^2 = 16: (+-4, 0^7) [16], (+-2^4, 0^4) [1120], (+-3, +-1^7) with sum=0 mod 4 [1024] -> 2160 vectors
    e8_cosets = {}

    def record_y(y_tuple):
        yv = np.array(y_tuple, dtype=int)
        n2 = int(yv @ yv)
        coords = B_inv_256 @ yv
        assert all(c % 256 == 0 for c in coords)
        parity = tuple(int((c // 256) & 1) for c in coords)
        if parity not in e8_cosets or n2 < e8_cosets[parity][0]:
            e8_cosets[parity] = (n2, {y_tuple})
        elif n2 == e8_cosets[parity][0]:
            e8_cosets[parity][1].add(y_tuple)

    record_y((0,) * 8)
    # Norm^2 = 8
    for i, j in itertools.combinations(range(8), 2):
        for si, sj in itertools.product((-2, 2), repeat=2):
            v = [0] * 8
            v[i], v[j] = si, sj
            record_y(tuple(v))
    for signs in itertools.product((-1, 1), repeat=8):
        if sum(signs) % 4 == 0:
            record_y(signs)
    # Norm^2 = 16
    for i in range(8):
        for s in (-4, 4):
            v = [0] * 8
            v[i] = s
            record_y(tuple(v))
    for idxs in itertools.combinations(range(8), 4):
        for signs in itertools.product((-2, 2), repeat=4):
            v = [0] * 8
            for pos, val in zip(idxs, signs):
                v[pos] = val
            record_y(tuple(v))
    for i in range(8):
        for signs in itertools.product((-1, 1), repeat=8):
            v = list(signs)
            v[i] *= 3
            if sum(v) % 4 == 0:
                record_y(tuple(v))

    assert len(e8_cosets) == 256
    tot_E8 = sum(len(s) for _, s in e8_cosets.values())
    assert tot_E8 == 2401 == 7 ** 4 < 6561 == 3 ** 8, f"E8 total expected 2401, got {tot_E8}"

    # 4. Mod-3 injectivity and Voronoi check on 20 random SPD rank-4 lattices
    rng = np.random.default_rng(12345)
    for _ in range(20):
        M = rng.integers(-3, 4, size=(4, 4))
        G = M.T @ M + np.eye(4, dtype=int)
        U, G_lll, _, T_r, _ = inductive_prefix_ties_voronoi(G)
        mod3_images = set()
        total = 0
        for eps, (_, ties) in T_r.items():
            for w in ties:
                total += 1
                img = tuple(int(x) % 3 for x in w)
                assert img not in mod3_images, "Mod-3 injectivity violated!"
                mod3_images.add(img)
        assert total <= (3 ** 4) + upper_delta
    return tot_A4, tot_D4, tot_E8


def suite_b_inductive_prefix(kmax_offset=0, only_zero_delta=False):
    """Suite B: Verify Theorem 3.1 Inductive Prefix Parallelogram Tie-Recovery
    with the real Section A.2 Voronoi slicer across I_4, A_4, D_4, skewed D_4,
    rank 1..5 lattices, and 25 random integral SPD lattices.
    """
    D4 = np.array([[2,0,0,1],[0,2,0,1],[0,0,2,1],[1,1,1,2]], dtype=int) * 2
    A4 = np.array([[2,-1,0,0],[-1,2,-1,0],[0,-1,2,-1],[0,0,-1,2]], dtype=int) * 2
    S = np.array([[1,2,-1,3],[0,1,2,-2],[0,0,1,2],[0,0,0,1]], dtype=int)
    # Rank-3 LLL-reduced witness where parity (1,1,0) requires |k_3| = 2:
    # h_1^2=32, h_2^2=24, h_3^2=13, mu_21=0, mu_31=mu_32=1/2 -> norm(-1,-1,2)^2 = 52 < 56.
    K2_WITNESS = np.array([[32, 0, 16], [0, 24, 12], [16, 12, 27]], dtype=int)
    tests = [
        ("I_1", np.eye(1, dtype=int) * 2),
        ("I_2", np.eye(2, dtype=int) * 2),
        ("I_3", np.eye(3, dtype=int) * 2),
        ("K2_WITNESS", K2_WITNESS),
        ("I_4", np.eye(4, dtype=int) * 4),
        ("I_5", np.eye(5, dtype=int) * 2),
        ("A_4", A4),
        ("D_4", D4),
        ("skewed_D4", S.T @ D4 @ S),
    ]
    rng = np.random.default_rng(20261216)
    for idx in range(25):
        M = rng.integers(-3, 4, size=(4, 4))
        tests.append((f"rand_{idx}", M.T @ M + np.eye(4, dtype=int)))

    for name, D in tests:
        U, G_lll, _, T_r, q_cnt = inductive_prefix_ties_voronoi(
            D, kmax_offset=kmax_offset, only_zero_delta=only_zero_delta
        )
        r = D.shape[0]
        bound = 4 if r == 5 else 6
        for eps, (d_best, ties) in T_r.items():
            bf_d, bf_ties = brute_coset_ties_L(G_lll, eps, bound=bound)
            assert d_best == bf_d, f"{name} eps={eps}: norm {d_best} != {bf_d}"
            assert ties == bf_ties, f"{name} eps={eps}: ties {len(ties)} != {len(bf_ties)}"
        # Verify exact query count matches sum_{i=2}^r 2^{i-1} (2*kmax_i + 1)
        expected_q = sum((1 << (i - 1)) * (2 * max(1, int(math.isqrt((1 << i) - 1)) + kmax_offset) + 1)
                         for i in range(2, r + 1))
        assert q_cnt == expected_q
    return len(tests)


def suite_c_target_and_decoupling(use_plus_2v=True, use_xor=True):
    """Suite C: Verify Theorem 3.2 Target Parallelogram Tie-Recovery and
    q_F / q_c denominator decoupling across varying q_c in {1..6}.
    """
    D4 = np.array([[2,0,0,1],[0,2,0,1],[0,0,2,1],[1,1,1,2]], dtype=int)
    S = np.array([[1,1,0,-1],[0,1,1,0],[0,0,1,1],[0,0,0,1]], dtype=int)
    # Use non-trivial rational F = (2 / q_F) * F_half_int with q_F = 3
    q_F = 3
    F_half_int = S  # so F = (2/3) S, q_F * (F/2) = S integral!
    B_orig = 2 * F_half_int
    # Lattice Gram in q_F * Lambda coordinates: B_orig^T D4 B_orig
    D_lat = B_orig.T @ D4 @ B_orig
    U, G_lll, A_lll, T_r, prefix_q = inductive_prefix_ties_voronoi(D_lat)
    B_lll = B_orig @ U
    B_lll_inv = np.linalg.inv(B_lll)

    grid = np.array(list(itertools.product(range(-3, 4), repeat=4)), dtype=int)
    rng = np.random.default_rng(777)
    checked_cosets = 0

    for q_c in [1, 2, 3, 4, 5, 6]:
        # Random shift c = c_num / q_c -> 2 * q_0 * c = 2 * q_F * c_num
        c_num = rng.integers(-4, 5, size=4)
        two_q0_c = 2 * q_F * c_num
        d_ca, T_ca, cvp_q = target_ties_parallelogram(
            two_q0_c, q_F, q_c, F_half_int, U, A_lll, T_r, D4,
            use_plus_2v=use_plus_2v, use_xor=use_xor
        )
        assert cvp_q == 16 == 2 ** 4, f"Expected 2^r=16 queries, got {cvp_q}"

        # Brute force check for each a in {0,1}^4 in 2*q_0 coordinates
        total_target_ties = 0
        for a in itertools.product((0, 1), repeat=4):
            shift = two_q0_c + q_c * (B_orig @ np.array(a, dtype=int))
            z_center = np.round(-B_lll_inv @ shift / (2 * q_c)).astype(int)
            pts = shift + (2 * q_c) * ((grid + z_center) @ B_lll.T)
            n2 = np.einsum('ni,ij,nj->n', pts, D4, pts)
            m = int(n2.min())
            idx = np.where(n2 == m)[0]
            bf_ties = {tuple(int(t) for t in pts[j]) for j in idx}
            assert d_ca[a] == m, f"q_c={q_c} a={a}: norm {d_ca[a]} != {m}"
            assert T_ca[a] == bf_ties, f"q_c={q_c} a={a}: ties {len(T_ca[a])} != {len(bf_ties)}"
            total_target_ties += len(T_ca[a])
            checked_cosets += 1
        assert total_target_ties <= 81 == 3 ** 4
    return checked_cosets


def suite_d_doubling_end_to_end():
    """Suite D: End-to-end doubling recursion eq (2) initialized by Parallelogram
    Tie-Recovery compared against direct lattice Gaussian summation.
    """
    r = 3
    G_num = np.array([[3, 1, 0], [1, 4, -1], [0, -1, 3]], dtype=int)
    g0 = 2  # G = G_num / 2
    F_half_int = np.array([[1, 1, 0], [0, 1, 1], [0, 0, 1]], dtype=int)
    q_F = 2  # F/2 = F_half_int / 2, so F = F_half_int
    q_c = 3
    c_num = np.array([1, -2, 1], dtype=int)  # c = c_num / 3
    xi = np.array([Fraction(1, 5), Fraction(-2, 7), Fraction(3, 11)])

    B_orig = 2 * F_half_int  # q_F * F
    D_lat = B_orig.T @ G_num @ B_orig
    U, G_lll, A_lll, T_r, _ = inductive_prefix_ties_voronoi(D_lat)
    B_lll = B_orig @ U
    U_inv = np.round(np.linalg.inv(U)).astype(int)

    two_q0_c = 2 * q_F * c_num
    d_ca_int, T_ca_int, cvp_q = target_ties_parallelogram(
        two_q0_c, q_F, q_c, F_half_int, U, A_lll, T_r, G_num
    )
    assert cvp_q == 8 == 2 ** r

    # Convert to real coordinates: x_real = x_int / (2 * q_0), q_0 = q_F * q_c = 6
    q0 = q_F * q_c
    denom_norm = g0 * (2 * q0) ** 2
    d_table = {}
    M_table = {}
    Z_table = {}
    for a in itertools.product((0, 1), repeat=r):
        # h = 0
        eps = tuple(int(x) & 1 for x in (U_inv @ np.array(a, dtype=int)))
        d_lll, ties_lll = T_r[eps]
        d_table[(0, a)] = ((q_c ** 2) * d_lll) / denom_norm
        M_table[(0, a)] = float(len(ties_lll))
        z_sum = 0j
        for v in ties_lll:
            x_real = (q_c * (B_lll @ np.array(v, dtype=int))) / (2 * q0)
            phase = sum(float(xi[j]) * float(x_real[j]) for j in range(r))
            z_sum += cmath.exp(2j * math.pi * phase)
        Z_table[(0, a)] = z_sum

        # h = c
        d_table[(1, a)] = d_ca_int[a] / denom_norm
        M_table[(1, a)] = float(len(T_ca_int[a]))
        z_sum = 0j
        for x_int in T_ca_int[a]:
            x_real = np.array(x_int, dtype=float) / (2 * q0)
            phase = sum(float(xi[j]) * float(x_real[j]) for j in range(r))
            z_sum += cmath.exp(2j * math.pi * phase)
        Z_table[(1, a)] = z_sum

    # Run J = 12 doubling steps from tau = 2^12 down to tau = 1
    J = 12
    for step in range(J - 1, -1, -1):
        tau = float(1 << step)
        new_M = {}
        new_Z = {}
        for h in (0, 1):
            for a in itertools.product((0, 1), repeat=r):
                sM = 0.0
                sZ = 0j
                for b in itertools.product((0, 1), repeat=r):
                    ab = tuple(ai ^ bi for ai, bi in zip(a, b))
                    diff = d_table[(h, ab)] + d_table[(0, b)] - d_table[(h, a)]
                    assert diff >= -1e-12
                    w = math.exp(-2.0 * math.pi * tau * max(0.0, diff))
                    sM += w * M_table[(h, ab)] * M_table[(0, b)]
                    sZ += w * Z_table[(h, ab)] * Z_table[(0, b)]
                m_val = math.sqrt(sM)
                new_M[(h, a)] = m_val
                new_Z[(h, a)] = sZ / m_val
        M_table, Z_table = new_M, new_Z

    approx = math.exp(-math.pi * d_table[(1, (0,) * r)]) * Z_table[(1, (0,) * r)]

    # Direct truncated lattice Gaussian sum
    F_real = (2.0 / q_F) * F_half_int.astype(float)
    G_real = G_num.astype(float) / g0
    c_real = c_num.astype(float) / q_c
    xi_real = np.array([float(x) for x in xi])
    direct = 0j
    for z in itertools.product(range(-6, 7), repeat=r):
        x = F_real @ np.array(z, dtype=float) + c_real
        n2 = float(x @ G_real @ x)
        direct += math.exp(-math.pi * n2) * cmath.exp(2j * math.pi * float(xi_real @ x))

    err = abs(approx - direct)
    assert err < 1e-12, f"Doubling error too large: {err}"
    return err


def suite_e_red_witness_mutants():
    """Suite E: Five red-witness mutants that MUST be rejected."""
    mutants = [
        ("M1_plus_v_instead_of_2v", lambda: suite_c_target_and_decoupling(use_plus_2v=False)),
        ("M2_drop_xor_gate", lambda: suite_c_target_and_decoupling(use_xor=False)),
        ("M3_shrink_lll_kbound", lambda: suite_b_inductive_prefix(kmax_offset=-1)),
        ("M4_only_zero_delta_prefix", lambda: suite_b_inductive_prefix(only_zero_delta=True)),
        ("M5_falsify_3r_bound", lambda: suite_a_universal_3r_bound(upper_delta=-1)),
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
    tot_A4, tot_D4, tot_E8 = suite_a_universal_3r_bound()
    n_lat = suite_b_inductive_prefix()
    n_cosets = suite_c_target_and_decoupling()
    doubling_err = suite_d_doubling_end_to_end()
    n_mutants = suite_e_red_witness_mutants()
    print(f"Suite A passed: A4={tot_A4}, D4={tot_D4}, E8={tot_E8} (3^4=81, 3^8=6561)")
    print(f"Suite B passed: {n_lat} lattices verified across all prefix ranks")
    print(f"Suite C passed: {n_cosets} shifted cosets across q_c=1..6 (2^r queries each)")
    print(f"Suite D passed: doubling recursion complex error = {doubling_err:.3e}")
    print(f"Suite E passed: {n_mutants}/5 red-witness mutants rejected")
    print("All finite checks passed.")


if __name__ == "__main__":
    main()
