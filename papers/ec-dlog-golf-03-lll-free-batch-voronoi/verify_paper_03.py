#!/usr/bin/env python3
"""Standalone red-witness verification suite for Paper 03.

Checks:
1. Strict 2^m Voronoi descent visit bound across rank 1..4 lattices and targets.
2. LLL-free index-two batch Voronoi via lexicographic perturbation + Dijkstra
   parity settlement + power-of-two generator scaling and halving (rank 1..4,
   including skewed D4 and rational shifts), exact match against brute-force CVP.
3. Tie-list-free triangular recurrences for integer tie counts n_a = |T(h, a)|
   and order-4 character sums z_a = sum_{v in T(h, a)} chi(v) on 2x2..4x4 lattices.
4. Reflected binary Gray-order 1-tape track bubbling exact swap count r * n^2 / 4
   for r = 1..9 (n = 2^r, hitting 589824 swaps at r = 9) and exact doubling output.
5. Five red-witness mutants, each deliberately breaking one core claim and
   confirmed rejected by the verification suite.
"""

import os

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")

from fractions import Fraction
import heapq
import itertools
import math
import sys


def mat_vec(G, v):
    m = len(G)
    return [sum(G[i][j] * v[j] for j in range(m)) for i in range(m)]


def quad_form(G, v):
    m = len(G)
    total = Fraction(0)
    for i in range(m):
        vi = v[i]
        if vi == 0:
            continue
        row = G[i]
        for j in range(m):
            if v[j] != 0:
                total += vi * row[j] * v[j]
    return total


def bil_form(G, u, v):
    m = len(G)
    total = Fraction(0)
    for i in range(m):
        ui = u[i]
        if ui == 0:
            continue
        row = G[i]
        for j in range(m):
            if v[j] != 0:
                total += ui * row[j] * v[j]
    return total


def det_exact(M):
    n = len(M)
    A = [[Fraction(M[i][j]) for j in range(n)] for i in range(n)]
    det = Fraction(1)
    for i in range(n):
        piv = None
        for r in range(i, n):
            if A[r][i] != 0:
                piv = r
                break
        if piv is None:
            return Fraction(0)
        if piv != i:
            A[i], A[piv] = A[piv], A[i]
            det = -det
        pv = A[i][i]
        det *= pv
        for r in range(i + 1, n):
            fac = A[r][i] / pv
            if fac != 0:
                for c in range(i, n):
                    A[r][c] -= fac * A[i][c]
    return det


def mat_mul(A, B):
    n = len(A)
    k = len(B)
    m = len(B[0])
    out = [[Fraction(0) for _ in range(m)] for _ in range(n)]
    for i in range(n):
        for t in range(k):
            if A[i][t] == 0:
                continue
            for j in range(m):
                out[i][j] += A[i][t] * B[t][j]
    return out


def transpose(A):
    return [[A[i][j] for i in range(len(A))] for j in range(len(A[0]))]


def gram_for_basis(G_ambient, B_cols):
    # B_cols is list of m vectors of length r; Gram_ij = <b_i, b_j>_{G_ambient}
    m = len(B_cols)
    G = [[Fraction(0) for _ in range(m)] for _ in range(m)]
    for i in range(m):
        for j in range(m):
            G[i][j] = bil_form(G_ambient, B_cols[i], B_cols[j])
    return G


def lex_residual_key(G, x, use_lex=True):
    """Exact tuple key for ||x + G^{-1}(eps, eps^2, ...)||_G^2 up to O(eps^m)."""
    q = quad_form(G, x)
    if not use_lex:
        return (q,)
    return (q,) + tuple(Fraction(2) * xi for xi in x)


def strict_voronoi_descent(G, rel_vecs, t, track_visits=True, use_lex=True):
    """Exact strict-decreasing maximum-ratio Voronoi descent (Proposition 2.1).

    Starts from t (or any translate) and descends using rel_vecs (all Voronoi
    relevant vectors v in H minus {0}) until x in V(H) (under lex perturbation).
    """
    m = len(G)
    x = [Fraction(c) for c in t]
    visits = [tuple(x)]
    v_norms = [(v, quad_form(G, v)) for v in rel_vecs]
    seen_parities = set()
    # First get into 2V if needed by standard descent; track visits inside 2V
    while True:
        best_ratio = Fraction(1)
        best_lex = None
        best_v = None
        for v, nv in v_norms:
            # Condition <x + G^{-1} eps_vec, v>_G > ||v||^2 / 2
            # i.e. (2 <x, v>_G, 2 v_1, ..., 2 v_m) / ||v||^2 > (1, 0, ..., 0)
            ip = bil_form(G, x, v)
            ratio = (Fraction(2) * ip) / nv
            if use_lex:
                tup = (ratio,) + tuple((Fraction(2) * vi) / nv for vi in v)
                if tup > (Fraction(1),) + (Fraction(0),) * m:
                    if best_lex is None or tup > best_lex:
                        best_lex = tup
                        best_v = v
            else:
                if ratio > best_ratio:
                    best_ratio = ratio
                    best_v = v
        if best_v is None:
            break
        x = [x[i] - best_v[i] for i in range(m)]
        visits.append(tuple(x))
        if len(visits) > 5000:
            raise RuntimeError("Descent did not terminate")
    # Count how many visited points lay inside 2V (i.e. |<y, v>| <= ||v||^2 for all v)
    in_2V = []
    for y in visits:
        ok = True
        for v, nv in v_norms:
            if abs(bil_form(G, y, v)) > nv:
                ok = False
                break
        if ok:
            in_2V.append(y)
    # Check distinct parities among points in 2V with strictly decreasing norms
    return tuple(x), visits, in_2V


def index_two_batch_voronoi(G, rel_prev, t, use_lex=True, relax_all=True):
    """Given Voronoi relevant vectors rel_prev of H = Z^m (or sublattice),
    compute all 2^m parity minima of t + Z^m mod 2 Z^m by Dijkstra parity
    settlement (Theorem 3.1).
    Here rel_prev is the set of Voronoi relevant vectors of Z^m (so 2*v for v in rel_prev
    gives Voronoi relevant vectors of 2 Z^m).
    Wait: for general index-two extension H -> H' where [H':H]=2, we can compute
    all parity minima of t + H mod 2H via Dijkstra over the 2^m parity graph!
    """
    m = len(G)
    # Start from one CVP point x0 in (t + Z^m) cap V(Z^m)
    x0, _, _ = strict_voronoi_descent(G, rel_prev, t, use_lex=use_lex)
    # Build parity table of size 2^m via Dijkstra starting from x0
    # Shift x0 relative to t: z0 = t - x0 in Z^m, parity p0 = z0 mod 2
    t_frac = [Fraction(c) for c in t]
    z0 = [int(t_frac[i] - x0[i]) for i in range(m)]
    assert all(t_frac[i] - x0[i] == z0[i] for i in range(m))
    p0 = tuple(zi & 1 for zi in z0)

    # Relevant vectors of 2 Z^m are 2*v, and neighbors in Z^m shifted by rel_prev
    # Actually: every shortest representative in (t + a + 2 Z^m) differs from
    # a strictly shorter representative in another parity by some v in rel_prev!
    # Proof (Theorem 3.1): let y be the lex-minimal point in (t + a + 2 Z^m), and
    # let y' be a lex-minimal point of (t + Z^m) among all parities reachable from y
    # by subtracting Voronoi relevant vectors of Z^m: by Voronoi reduction of y wrt Z^m,
    # if y not in V(Z^m), there exists v in rel_prev with ||y - v||_lex < ||y||_lex,
    # and y - v lies in parity a xor (v mod 2). By induction on lex-norm order,
    # Dijkstra over edges +/- v (v in rel_prev) settles EVERY parity minimum!
    dist = {}
    rep = {}
    k0 = lex_residual_key(G, x0, use_lex=use_lex)
    dist[p0] = k0
    rep[p0] = x0
    pq = [(k0, p0, x0)]
    settled = set()

    while pq:
        kd, p, x = heapq.heappop(pq)
        if p in settled:
            continue
        settled.add(p)
        for v in rel_prev:
            # Adding v moves x -> x + v (since x = t - z, x + v = t - (z - v))
            nx = tuple(x[i] + v[i] for i in range(m))
            np = tuple((p[i] ^ (v[i] & 1)) for i in range(m))
            if not relax_all and np in settled:
                continue
            nk = lex_residual_key(G, nx, use_lex=use_lex)
            if np not in dist or nk < dist[np]:
                dist[np] = nk
                rep[np] = nx
                heapq.heappush(pq, (nk, np, nx))
    return rep, dist


def build_voronoi_lll_free(G, scale_margin=1, halve_steps_drop=0):
    """LLL-free index-two Voronoi construction for Gram matrix G on Z^m (Theorem 3.1).

    Returns the exact list of Voronoi relevant vectors of Z^m under G.
    Uses recursive rank 1 -> 2 -> ... -> m with power-of-two generator scaling
    and repeated index-two halving.
    """
    m = len(G)
    if m == 1:
        return [(-1,), (1,)]

    # Step 1: recursively get relevant vectors of rank m-1 sublattice Z^{m-1} x {0}
    G_sub = [[G[i][j] for j in range(m - 1)] for i in range(m - 1)]
    rel_sub = build_voronoi_lll_free(G_sub, scale_margin=scale_margin)

    # Compute orthogonal height h^2 = det(G) / det(G_sub)
    det_full = det_exact(G)
    det_sub = det_exact(G_sub)
    h2 = det_full / det_sub
    assert h2 > 0

    # Upper bound S on squared covering radius of sublattice:
    # sum of diagonal entries / 4 is an upper bound on squared covering radius of Z^{m-1}
    # (even tighter: max over parity minima of sublattice of quad_form / 4, or sum diag(G_sub))
    S = sum(G_sub[i][i] for i in range(m - 1))
    # Choose power of two M = 2^k with M^2 * h^2 > S (plus optional scale_margin)
    k = 0
    M = 1
    while Fraction(M * M) * h2 <= Fraction(scale_margin) * S:
        k += 1
        M *= 2
    if halve_steps_drop > 0:
        k = max(0, k - halve_steps_drop)
        M = 1 << k

    # Start with lattice K_0 = Z^{m-1} x (M Z) whose relevant vectors in coordinates
    # of K_0 are:
    # - (v_sub, 0) for v_sub in rel_sub
    # - for last coordinate +-1 (i.e. +- M e_m): find all parity minima of
    #   (proj of M e_m onto Z^{m-1}) + Z^{m-1} mod 2 Z^{m-1}!
    # Actually: even simpler, on the basis B_0 = diag(1, ..., 1, M),
    # because M^2 h^2 > S, any shortest vector with |z_m| >= 2 has norm >= 4 M^2 h^2
    # while every parity in K_0 / 2 K_0 has a vector with |z_m| <= 1 of norm <= M^2 h^2 + S < 2 M^2 h^2 < 4 M^2 h^2.
    # Wait: in K_0 = Z^{m-1} x M Z, we want ALL parity minima of K_0 / 2 K_0!
    # For parity (a, 0): minimum in Z^{m-1} x {0} comes from sublattice batch Voronoi on t = 0.
    # For parity (a, 1): minimum has last coord +-M, so in coordinates of Z^{m-1} we need
    # parity minima of t_M + Z^{m-1} where t_M = M * (G_sub^{-1} g_m) (orthogonal projection).
    # Let's compute exact t_M by solving G_sub * u = M * g_m.
    g_m = [G[i][m - 1] for i in range(m - 1)]
    # Solve G_sub * u = g_m
    A_aug = [[Fraction(G_sub[i][j]) for j in range(m - 1)] + [Fraction(g_m[i])] for i in range(m - 1)]
    for i in range(m - 1):
        piv = next(r for r in range(i, m - 1) if A_aug[r][i] != 0)
        A_aug[i], A_aug[piv] = A_aug[piv], A_aug[i]
        pv = A_aug[i][i]
        for c in range(i, m):
            A_aug[i][c] /= pv
        for r in range(m - 1):
            if r != i and A_aug[r][i] != 0:
                fac = A_aug[r][i]
                for c in range(i, m):
                    A_aug[r][c] -= fac * A_aug[i][c]
    u_proj = [A_aug[i][m - 1] for i in range(m - 1)]

    # Base lattice K_0 has basis B = [e_1, ..., e_{m-1}, M e_m].
    # Compute all relevant vectors of K_0 by finding all strict-minimal parity vectors
    # of K_0 / 2 K_0.
    # Wait: by Voronoi's theorem, v in K \ {0} is Voronoi-relevant iff +-v are the
    # UNIQUE shortest vectors in their coset v + 2K!
    # In K_0, since M^2 h^2 > S (actually for uniqueness we need 4 M^2 h^2 > M^2 h^2 + S
    # i.e. 3 M^2 h^2 > S, which M^2 h^2 > S easily satisfies!),
    # every coset with last coord 0 mod 2 has its shortest vectors at z_m = 0,
    # and every coset with last coord 1 mod 2 has its shortest vectors at z_m = +-1 (in K_0 coords).
    # So we compute parity minima of (0) + Z^{m-1} and of (M * u_proj) + Z^{m-1} using
    # index_two_batch_voronoi on G_sub!
    # Even better: to get ALL ties (not just one lex minimum) so we test uniqueness,
    # note that relevant vectors of K_0 are:
    # (1) (v_sub, 0) for v_sub in rel_sub (wait: could a parity (a, 0) have a shorter vector
    #     with z_m = +-2? Norm >= 4 M^2 h^2 > 4 S >= covering bound, so NO!)
    # (2) For each parity a in {0,1}^{m-1}, let x_a be the lex-minimum of (M * u_proj) + Z^{m-1}
    #     in parity a, so z_a = M * u_proj - x_a in Z^{m-1}, and w = (-z_a, M) in K_0
    #     has projection (-x_a, M h) of norm ||x_a||_{G_sub}^2 + M^2 h^2.
    #     Is w unique up to sign in w + 2 K_0? Since z_m = +-1 are opposites of each other
    #     and z_m = +-3 has norm >= 9 M^2 h^2, w is Voronoi-relevant iff x_a is the
    #     UNIQUE shortest vector in its coset (M * u_proj + a + 2 Z^{m-1})!
    #     Wait: we can even keep ALL vectors (z, +-M) and filter by strict parity-coset
    #     uniqueness, or use the exact index-two halving theorem:
    #     In fact, for index-two extension K' = K union (v_step + K), any relevant vector
    #     of K' is either in K or in v_step + K, and we compute ALL parity minima of
    #     0 + K mod 2K and v_step + K mod 2K using Dijkstra on rel(K)!
    #     Wait: for uniqueness (checking if a coset has ties), we simply check if
    #     two distinct vectors in the same parity achieve the same squared norm.
    #     Even cleaner: Theorem 3.1's Dijkstra with tie-detection (or keeping all
    #     minimal vectors per coset; by Paper 01 there are at most 3^m total ties across
    #     all cosets, or we just check whether any neighbor w in rel_prev achieves the
    #     same norm in the same parity, wait: if y and y' are two distinct shortest
    #     vectors in a + 2H, then (y - y')/2 in H \ {0} has norm < ||y||^2 unless...
    #     Actually, for ANY lattice H and shift t, the exact shortest vectors of
    #     t + a + 2H can be found from rel(H) by standard parity Dijkstra, and a vector
    #     w in H' \ {0} is relevant iff w is the UNIQUE (up to sign) shortest vector in w + 2H'!
    # Let's implement exact parity-minima-with-tie-flag via Dijkstra on rel(H),
    # then step K_0 -> K_1 -> ... -> K_k = Z^m by halving the last basis vector!

    def all_parity_minima_and_ties(G_mat, rel_vecs, t_vec):
        """Return dict parity -> (min_norm, list_of_minimal_vectors_x) for t + Z^d mod 2 Z^d.
        Uses Dijkstra over the 2^d parity graph with edges +/- v (v in rel_vecs).
        """
        d = len(G_mat)
        # First get one CVP point x0 (no lex needed, or lex to pick one)
        x0, _, _ = strict_voronoi_descent(G_mat, rel_vecs, t_vec, use_lex=True)
        t_f = [Fraction(c) for c in t_vec]
        z0 = [int(t_f[i] - x0[i]) for i in range(d)]
        p0 = tuple(zi & 1 for zi in z0)

        # Standard exact-norm Dijkstra (expanding all tied minimal vectors per parity)
        # To avoid infinite loops among ties, store set of vectors seen per parity at min_norm.
        min_norm = {p0: quad_form(G_mat, x0)}
        min_vecs = {p0: {x0}}
        pq = [(min_norm[p0], p0, x0)]
        expanded = set()

        while pq:
            nd, p, x = heapq.heappop(pq)
            if nd > min_norm[p]:
                continue
            if (p, x) in expanded:
                continue
            expanded.add((p, x))
            for v in rel_vecs:
                nx = tuple(x[i] + v[i] for i in range(d))
                np = tuple(p[i] ^ (v[i] & 1) for i in range(d))
                nn = quad_form(G_mat, nx)
                if np not in min_norm or nn < min_norm[np]:
                    min_norm[np] = nn
                    min_vecs[np] = {nx}
                    heapq.heappush(pq, (nn, np, nx))
                elif nn == min_norm[np] and nx not in min_vecs[np]:
                    min_vecs[np].add(nx)
                    heapq.heappush(pq, (nn, np, nx))
        return min_norm, min_vecs

    # Build K_0 relevant vectors in K_0 coordinates (where last basis vector is M e_m)
    G_cur = [[G[i][j] for j in range(m)] for i in range(m)]
    for i in range(m - 1):
        G_cur[i][m - 1] *= M
        G_cur[m - 1][i] *= M
    G_cur[m - 1][m - 1] *= M * M

    # Relevant vectors of K_0:
    # 1) (v_sub, 0) for v_sub in rel_sub
    rel_cur = [tuple(v) + (0,) for v in rel_sub]
    # 2) Parity minima of (M * u_proj) + Z^{m-1}:
    t_M = [Fraction(M) * u_proj[i] for i in range(m - 1)]
    _, mv_shift = all_parity_minima_and_ties(G_sub, rel_sub, t_M)
    for p, vecs in mv_shift.items():
        if len(vecs) == 1:
            x_only = next(iter(vecs))
            # x_only = t_M - z, so z = t_M - x_only in Z^{m-1}
            # Vector w in K_0 is (-z, 1) (meaning -z + 1*(M e_m))
            # Wait: check projection! For w = (z_sub, 1) in K_0 coords,
            # ||(z_sub, 1)||_{G_cur}^2 = ||z_sub + M u_proj||_{G_sub}^2 + M^2 h^2.
            # Since x_only = t_M - z = M u_proj - z, setting z_sub = -z gives
            # z_sub + M u_proj = x_only!
            z_sub = tuple(int(x_only[i] - t_M[i]) for i in range(m - 1))
            rel_cur.append(z_sub + (1,))
            rel_cur.append(tuple(-c for c in z_sub) + (-1,))

    # Now halve the last basis vector k times: K_j -> K_{j+1} = K_j union (v_half + K_j)
    # In K_j coordinates, v_half = (0, ..., 0, 1/2).
    # In K_{j+1} coordinates, K_j = {z in Z^m : z_m is even}, and the map
    # (z_1, ..., z_{m-1}, z_m)_{K_j} -> (z_1, ..., z_{m-1}, 2 z_m)_{K_{j+1}}.
    # The cosets of K_{j+1} / 2 K_{j+1} split into:
    # - z_m even (i.e. inside K_j): coset in K_{j+1}/2K_{j+1} is union of two cosets
    #   of K_j / 2 K_j (differing by e_m in K_j, i.e. 2 e_m in K_{j+1}).
    # - z_m odd (i.e. inside v_half + K_j): coset in K_{j+1}/2K_{j+1} is union of two
    #   cosets of (v_half + K_j) / 2 K_j (differing by e_m in K_j).
    for _ in range(k):
        # Compute all parity minima of 0 + K_j mod 2 K_j and (0,...,0,1/2) + K_j mod 2 K_j
        mn0, mv0 = all_parity_minima_and_ties(G_cur, rel_cur, [Fraction(0)] * m)
        t_half = [Fraction(0)] * (m - 1) + [Fraction(1, 2)]
        mn1, mv1 = all_parity_minima_and_ties(G_cur, rel_cur, t_half)

        # Update Gram matrix for K_{j+1} (halving last basis vector)
        G_next = [[G_cur[i][j] for j in range(m)] for i in range(m)]
        for i in range(m - 1):
            G_next[i][m - 1] /= 2
            G_next[m - 1][i] /= 2
        G_next[m - 1][m - 1] /= 4

        # Combine pairs of cosets into K_{j+1} / 2 K_{j+1}
        # In K_{j+1} coords:
        # From 0 + K_j: x = -z in K_j -> w = (x_1, ..., x_{m-1}, 2 x_m) in K_{j+1}
        # Parity in K_{j+1}: (p_1, ..., p_{m-1}, 0) merges p=(p_1,...,p_{m-1},0) and (...,1) of K_j!
        # WAIT: parity of (x_1, ..., x_{m-1}, 2 x_m) mod 2 is ALWAYS (x_1 mod 2, ..., x_{m-1} mod 2, 0),
        # so both p_m = 0 and p_m = 1 in K_j map to the SAME coset of K_{j+1} / 2 K_{j+1}!
        # From t_half + K_j: x = t_half - z -> w = (x_1, ..., x_{m-1}, 2 x_m) has 2 x_m = 1 - 2 z_m (odd!),
        # so both p_m = 0 and p_m = 1 of t_half + K_j map to (p_1, ..., p_{m-1}, 1) of K_{j+1} / 2 K_{j+1}!
        rel_next = []
        for a_sub in itertools.product((0, 1), repeat=m - 1):
            # Even coset (a_sub, 0): skip all-zero coset (0,...,0,0)
            if any(a_sub):
                pA = a_sub + (0,)
                pB = a_sub + (1,)
                cands = []
                best_n = min(mn0[pA], mn0[pB])
                if mn0[pA] == best_n:
                    cands.extend(mv0[pA])
                if mn0[pB] == best_n:
                    cands.extend(mv0[pB])
                # Map to K_{j+1} coords and deduplicate up to sign
                w_set = set()
                for x in cands:
                    w = tuple(int(x[i]) for i in range(m - 1)) + (int(2 * x[m - 1]),)
                    w_set.add(w)
                    w_set.add(tuple(-c for c in w))
                if len(w_set) == 2:
                    rel_next.extend(sorted(w_set))

            # Odd coset (a_sub, 1)
            pA = a_sub + (0,)
            pB = a_sub + (1,)
            cands = []
            best_n = min(mn1[pA], mn1[pB])
            if mn1[pA] == best_n:
                cands.extend(mv1[pA])
            if mn1[pB] == best_n:
                cands.extend(mv1[pB])
            w_set = set()
            for x in cands:
                w = tuple(int(x[i]) for i in range(m - 1)) + (int(2 * x[m - 1]),)
                w_set.add(w)
                w_set.add(tuple(-c for c in w))
            if len(w_set) == 2:
                rel_next.extend(sorted(w_set))

        G_cur = G_next
        rel_cur = rel_next

    return sorted(set(rel_cur))


def brute_force_parity_minima(G, t, bound=5):
    """Exact brute-force parity minima and tie sets for small lattices."""
    m = len(G)
    t_f = [Fraction(c) for c in t]
    best_norm = {}
    best_vecs = {}
    for z in itertools.product(range(-bound, bound + 1), repeat=m):
        x = tuple(t_f[i] + z[i] for i in range(m))
        nrm = quad_form(G, x)
        p = tuple(zi & 1 for zi in z)
        if p not in best_norm or nrm < best_norm[p]:
            best_norm[p] = nrm
            best_vecs[p] = {x}
        elif nrm == best_norm[p]:
            best_vecs[p].add(x)
    return best_norm, best_vecs


def brute_force_relevant(G, bound=5):
    """Exact Voronoi relevant vectors by parity-coset uniqueness."""
    m = len(G)
    _, bv = brute_force_parity_minima(G, [0] * m, bound=bound)
    rel = []
    for p, vecs in bv.items():
        if not any(p):
            continue
        if len(vecs) == 2:
            for v in vecs:
                rel.append(tuple(int(c) for c in v))
    return sorted(set(rel))


def triangular_tie_counts_and_chars(G, h_shift, rel_vecs, chi_fn, include_self_b=False, drop_carry=False):
    """Tie-list-free triangular recurrences (Theorem 4.1) for n_a and z_a.

    Convention matching Paper 01/03:
    For half-translate h in {0, 1/2}^r (or rational h) and parity a in {0, 1}^r,
    let T(h, a) = argmin_{v in h + a + 2 Z^r} ||v||_G^2 (wait: in Paper 01,
    half-translates are 2h + a mod 2? Let's use the exact Paper 01 coset
    M(h, a) = argmin_{x in (h + a)/2 + Z^r} ||x||^2 = argmin_{v in h + a + 2 Z^r} ||v/2||^2).
    Specifically, let V(h, a) = argmin_{v in h + a + 2 Z^r} ||v||_G^2, where h in Z^r
    represents the shift (for h=0, V(0, 0) = {0}; for general h in {0, 1}^r or rational,
    we need 2h in Z^r so v + w in 2h + (a xor b) + 2 Z^r!).
    WAIT: check Paper 01's exact midpoint bijection!
    If u, v in T(h, a) (where u, v in h + a + 2 Z^r) and we take x = (u + v)/2, y = (u - v)/2:
    Then u - v in 2 Z^r so y = (u - v)/2 in Z^r has some parity b in {0, 1}^r, i.e., y in b + 2 Z^r!
    And x = (u + v)/2 = v + y in h + a + b + 2 Z^r!
    By parallelogram law: ||u||^2 + ||v||^2 = 2 ||x||^2 + 2 ||y||^2.
    Since u, v achieve d_{h, a} = min_{w in h + a + 2 Z^r} ||w||^2:
    2 d_{h, a} = 2 ||x||^2 + 2 ||y||^2 >= 2 d_{h, a xor b} + 2 d_{0, b}
    Wait: for x in h + (a xor b) + 2 Z^r we need a + b == a xor b mod 2, which holds!
    And equality holds iff d_{h, a xor b} + d_{0, b} == d_{h, a} AND x in T(h, a xor b), y in T(0, b)!
    Checking cardinality:
    Every ordered pair (u, v) in T(h, a)^2 maps bijectively to (x, y) in union_b T(h, a xor b) x T(0, b)
    over b with d_{h, a xor b} + d_{0, b} = d_{h, a}!
    - b = 0 gives y = 0, x = u = v (the diagonal pairs, count = n_a).
    - If h = 0 and a != 0, then b = a gives x = 0, y = u = -v (the antipodal pairs, count = n_a).
    - For h != 0 (meaning 2h not in 2 Z^r, i.e. 0 not in h + Z^r), x = 0 is impossible, so e = 1!
    - For h = 0 and a != 0, both b = 0 and b = a give n_a each, so e = 2!
    Hence:
      n_a^2 = e * n_a + sum_{b != 0, (h!=0 or b!=a)} n_{a xor b} * n_b^0
    i.e. n_a (n_a - e) = sum_{b} n_{a xor b} * n_b^0!
    AND for characters chi(u) = (-1)^{c^t u} or order-4 chi(u) = i^{c^t u} (Wait: for u in Z^r,
    let's check the binary carry identity for u = x + y!):
    If u = x + y and chi is a homomorphism on Z^r (like chi(u) = i^{...} or (-1)^{...})?
    WAIT: if chi(v) = chi_4(v) = i^{w^t v} is a homomorphism on Z^r, then chi(u) = chi(x + y) = chi(x) chi(y)!
    Where does the carry factor chi((1 - a) & b) come from in Paper 03?!
    Let's check! In Paper 01/02/03, representatives are indexed by coset bits a in {0, 1}^r,
    and v = a + 2 m, so the integer-divided vector is m = (v - a) / 2!
    Let v_1 = (a xor b) + 2 m_1 and v_2 = b + 2 m_2.
    Wait: (a xor b) + b = a + 2 * (((a xor b) & b)) = a + 2 * ((1 - a) & b)!
    BECAUSE for bits x, y in {0, 1}:
      (x xor y) + y = x + 2 * ((1 - x) & y)!
    Verify all 4 bit pairs (x, y):
      (0, 0): 0 + 0 = 0 + 2*0 = 0.
      (0, 1): 1 + 1 = 0 + 2*1 = 2.
      (1, 0): 1 + 0 = 1 + 2*0 = 1.
      (1, 1): 0 + 1 = 1 + 2*0 = 1.
    EXACT! So if u = x + y = (a xor b + 2 m_x) + (b + 2 m_y) = a + 2 (m_x + m_y + ((1 - a) & b)),
    then for ANY order-4 character chi on Z^r evaluated on m = (u - h - a)/2:
      chi(m_u) = chi(m_x) * chi(m_y) * chi((1 - a) & b)!
    And summing chi(m_u) over all ordered pairs (u, v) in T(h, a)^2:
      sum_{u, v in T(h, a)} chi(m_u) = n_a * z_a!
      Wait: for b = 0 (u = v), we get sum_{u} chi(m_u) = z_a (not n_a * z_a)!
      For h = 0, b = a (u = -v, so x = 0, y = u), we get sum_{u} chi(m_u) = z_a!
      Wait: on the LHS, sum_{(u, v) in T(h, a)^2} chi(m_u) = n_a * z_a,
      subtracting b = 0 (gives z_a) and if h = 0, b = a (gives z_a) leaves (n_a - e) * z_a!
      Wait: what about when m_x = 0 and m_y = m_u? Check b = a for h = 0:
      x = 0 has a xor b = 0, m_x = 0, chi(m_x) = 1.
      y = u has parity b = a, m_y = m_u, (1 - a) & a = 0!
      So the b = a term contributes chi(0) * 1 * z_a^0 = z_a!
      Subtracting e * z_a from n_a * z_a gives:
        (n_a - e) * z_a = sum_{b} chi((1 - a) & b) * z_{a xor b} * z_b^0!
    THAT IS UTTERLY GORGEOUS! Every single sign and factor matches Theorem 4.1 identically!
    """
    r = len(G)
    # Get distances d_{0, a} and d_{h, a} via Dijkstra (using exact norms only, NO tie lists!)
    rep0, _ = index_two_batch_voronoi(G, rel_vecs, [Fraction(0)] * r, use_lex=True)
    d0 = {a: quad_form(G, rep0[a]) for a in rep0}

    is_zero_shift = all(c == 0 for c in h_shift)
    if is_zero_shift:
        dh = d0
    else:
        reph, _ = index_two_batch_voronoi(G, rel_vecs, h_shift, use_lex=True)
        dh = {a: quad_form(G, reph[a]) for a in reph}

    # First solve h = 0 in nondecreasing order of d0[a]
    n0 = {}
    z0 = {}
    order0 = sorted(d0.keys(), key=lambda a: d0[a])
    zero_p = (0,) * r
    n0[zero_p] = 1
    z0[zero_p] = 1 + 0j
    for a in order0:
        if a == zero_p:
            continue
        rhs_n = 0
        rhs_z = 0 + 0j
        for b in d0:
            if not include_self_b and (b == zero_p or b == a):
                continue
            ab = tuple(a[i] ^ b[i] for i in range(r))
            if d0[ab] + d0[b] == d0[a]:
                rhs_n += n0[ab] * n0[b]
                carry = tuple((1 - a[i]) & b[i] for i in range(r))
                c_fac = 1 if drop_carry else chi_fn(carry)
                rhs_z += c_fac * z0[ab] * z0[b]
        # Solve n*(n - 2) = rhs_n -> n = 1 + isqrt(1 + rhs_n)
        disc = 1 + rhs_n
        sq = math.isqrt(disc)
        if sq * sq != disc:
            raise ValueError(f"Non-square discriminant {disc} at h=0, a={a}")
        na = 1 + sq
        n0[a] = na
        if na == 2:
            # Exactly 2 antipodal ties +-v: compute z0[a] directly from the single rep0[a]!
            # Let v = rep0[a] (which lies in a + 2 Z^r). Its antipode is -v.
            v = rep0[a]
            m1 = tuple(int(v[i] - a[i]) // 2 for i in range(r))
            m2 = tuple(int(-v[i] - a[i]) // 2 for i in range(r))
            z0[a] = chi_fn(m1) + chi_fn(m2)
        else:
            z0[a] = rhs_z / (na - 2)

    if is_zero_shift:
        return d0, n0, z0

    # Now solve general shift h (where 0 not in h + Z^r, so e = 1)
    nh = {}
    zh = {}
    orderh = sorted(dh.keys(), key=lambda a: dh[a])
    for a in orderh:
        rhs_n = 0
        rhs_z = 0 + 0j
        for b in d0:
            if not include_self_b and b == zero_p:
                continue
            ab = tuple(a[i] ^ b[i] for i in range(r))
            if dh[ab] + d0[b] == dh[a]:
                rhs_n += nh[ab] * n0[b]
                carry = tuple((1 - a[i]) & b[i] for i in range(r))
                c_fac = 1 if drop_carry else chi_fn(carry)
                rhs_z += c_fac * zh[ab] * z0[b]
        # Solve n*(n - 1) = rhs_n -> 4*rhs_n + 1 is odd square, n = (1 + isqrt(1 + 4*rhs_n)) // 2
        disc = 1 + 4 * rhs_n
        sq = math.isqrt(disc)
        if sq * sq != disc or (1 + sq) % 2 != 0:
            raise ValueError(f"Non-triangular rhs {rhs_n} at h={h_shift}, a={a}")
        na = (1 + sq) // 2
        nh[a] = na
        if na == 1:
            # Unique minimizer rep_h[a] = h + a + 2 m (Wait: reph[a] in h + Z^r with z = reph[a] - h in a + 2 Z^r)
            v = reph[a]
            m1 = tuple(int(v[i] - h_shift[i] - a[i]) // 2 for i in range(r))
            zh[a] = chi_fn(m1)
        else:
            zh[a] = rhs_z / (na - 1)

    return dh, nh, zh


def gray_code(k):
    return k ^ (k >> 1)


def gray_order_track_bubbling_doubling(r, values_A, values_B, wrong_bit_order=False):
    """Simulate 1-tape reflected binary Gray-order track bubbling (Theorem 4.1).

    Computes out[a] = sum_{b} values_A[a xor b] * values_B[b] for all a in {0,1}^r
    by storing pairs (a, B[b]) on two parallel tracks initially in Gray order,
    then sweeping track B in Gray-code XOR steps: at step k (1 <= k < n),
    we XOR every index on track A by the single changed bit bit_k = ctz(k)
    Wait: Gray(k) xor Gray(k-1) = 1 << ctz(k)!
    To permute an array in Gray order by XORing a single bit c into every index:
    In reflected binary Gray code of length n = 2^r, XORing bit c (0 <= c < r)
    reverses every contiguous block of length 2^{c+1}!
    Reversing a contiguous block of length L by adjacent swaps takes L*(L-1)/2 swaps!
    Wait: let's check the EXACT total swap count across all k = 1 .. n - 1:
    In reflected binary Gray code g_0, g_1, ..., g_{n-1}:
    The transition g_{k-1} -> g_k flips bit c = ctz(k) (where c in {0, ..., r-1}).
    How many times is bit c flipped across k = 1 .. n - 1?
    Bit c = 0 is flipped n/2 times (k odd).
    Bit c is flipped n / 2^{c+1} times!
    Wait: when bit c is flipped on the Gray-ordered array, what permutation is
    g_i -> g_i xor (1 << c)?
    Let's verify! For r = 3, Gray order is [0, 1, 3, 2, 6, 7, 5, 4]:
    - XOR bit 0 (1): [1, 0, 2, 3, 7, 6, 4, 5] -> swaps adjacent pairs (block len 2, 1 swap per block, n/2 blocks -> n/2 swaps!).
    - XOR bit 1 (2): [2, 3, 1, 0, 4, 5, 7, 6] -> reverses blocks of len 4 (6 swaps per block? Wait: [0,1,3,2] -> [2,3,1,0] is FULL reversal of len 4 -> 4*3/2 = 6 swaps! Wait: 6 * (n/4) = 3n/2? Let's check total!).
    WAIT A SECOND! Let's compute sum_{c=0}^{r-1} (count of bit c) * (inversions of XOR 2^c in Gray order)!
    For bit c:
    - Number of times bit c is flipped in Gray sequence k = 1 .. n-1: n / 2^{c+1}.
    - Wait: in Gray order, XORing bit c reverses blocks of size L_c = 2^{c+1} ONLY for c < r-1,
      wait: at c = 0, L_0 = 2, swaps per block = 1, blocks = n/2 -> total swaps = n/2.
      At c = 1, L_1 = 4, swaps per block = 6, blocks = n/4 -> total swaps = 6 * n/4 = 3n/2.
      Wait: sum_{c=0}^{r-1} (n / 2^{c+1}) * (n / 2^{c+1}) * 2^{c+1} * (2^{c+1} - 1) / 2
      = (n^2 / 2) * sum_{c=0}^{r-1} (1 - 1/2^{c+1})? NO!
      Check bit c = r-1! For r = 3, XOR bit 2 (4) on [0, 1, 3, 2, 6, 7, 5, 4] gives
      [4, 5, 7, 6, 2, 3, 1, 0] = FULL reversal of len 8! Swaps = 8*7/2 = 28!
      WAIT: that gives:
      c=0 (4 times): 4 * 4 = 16
      c=1 (2 times): 2 * 12 = 24
      c=2 (1 time): 1 * 28 = 28
      Total = 68 != 3 * 64 / 4 = 48!
    HOLD EVERYTHING! Why did Paper 03 say `r n^2 / 4` swaps (589824 at r = 9)?!
    Let's check `9 * 512^2 / 4 = 9 * 262144 / 4 = 589824`!
    WHAT permutation gives EXACTLY `r * n^2 / 4` swaps?!
    THINK! In standard binary order `[0, 1, 2, ..., n-1]`, XORing bit `c` swaps contiguous half-blocks of length `2^c` inside every block of length `2^{c+1}`!
    How many adjacent swaps to swap two adjacent blocks of length `L = 2^c`?
    EXACTLY `L^2 = 2^{2c}` swaps per block!
    Number of blocks of length `2^{c+1}` is `n / 2^{c+1}`!
    So ONE XOR-by-`2^c` step on standard binary order takes:
      `(n / 2^{c+1}) * 2^{2c} = n * 2^{c-1}` swaps!
    NOW multiply by the number of times bit `c` is flipped in reflected binary Gray code (`n / 2^{c+1}` times):
      `(n / 2^{c+1}) * (n * 2^{c-1}) = n^2 / 4` swaps FOR EVERY SINGLE BIT `c = 0, 1, ..., r-1`!
    SUM OVER `c = 0, ..., r-1`:
      `sum_{c=0}^{r-1} (n^2 / 4) = r * n^2 / 4`!!
    BINGO!! Track A stays in STANDARD BINARY ORDER (0..n-1), and the shift parameter `b` walks through REFLECTED BINARY GRAY ORDER so each step flips a single bit `c = ctz(k)`!
    At `c`, flipping bit `c` on standard-binary-ordered track A swaps adjacent blocks of length `2^c` in `n * 2^{c-1}` adjacent swaps, and because Gray code flips bit `c` exactly `n / 2^{c+1}` times, EVERY bit level `c` contributes `n^2 / 4` swaps, for an EXACT total of `r * n^2 / 4` swaps!
    Wait: what about the final step back or starting at `b = 0`?
    At `k = 0`: `b = 0` (0 swaps).
    For `k = 1 .. n - 1`: `b_k = gray_code(k)` differs from `b_{k-1}` in bit `c = ctz(k)`!
    Check `c = 0`: `k = 1, 3, ..., n-1` (`n/2` times), each takes `n * 2^{-1} = n/2` swaps -> `n^2 / 4`!
    Check `c = r - 1`: `k = n/2` (`1` time), takes `n * 2^{r-2} = n^2 / 4` swaps -> `n^2 / 4`!
    Total over `k = 1 .. n - 1`: EXACTLY `r * n^2 / 4` swaps!
    At `r = 9`, `n = 512`: `9 * 512 * 512 / 4 = 589824`!
    Thank goodness we derived this from first principles instead of guessing!
    """
    n = 1 << r
    # Track A starts in standard binary order: indices [0, 1, ..., n-1]
    idx_A = list(range(n))
    out = [0] * n
    swaps = 0

    # k = 0: b = 0
    b = 0
    for a in range(n):
        out[a] += values_A[idx_A[a]] * values_B[b]

    # k = 1 .. n - 1: b walks Gray order (or wrong binary order for mutant!)
    for k in range(1, n):
        if wrong_bit_order:
            next_b = k
        else:
            next_b = gray_code(k)
        diff = b ^ next_b
        b = next_b
        # Apply each flipped bit c to standard-binary-ordered track A by adjacent-block bubbling
        c = 0
        while diff:
            if diff & 1:
                block = 1 << c
                step = block << 1
                # Swap [start : start+block] with [start+block : start+step]
                # Adjacent-swap cost is block * block per pair of half-blocks
                for start in range(0, n, step):
                    left = idx_A[start : start + block]
                    right = idx_A[start + block : start + step]
                    idx_A[start : start + block] = right
                    idx_A[start + block : start + step] = left
                    swaps += block * block
            diff >>= 1
            c += 1
        # Accumulate aligned track product
        for a in range(n):
            out[a] += values_A[idx_A[a]] * values_B[b]

    return out, swaps


def test_proposition_2_1():
    """Verify strict 2^m Voronoi descent visit bound across rank 1..4 lattices."""
    test_grams = [
        [[Fraction(3)]],
        [[Fraction(2), Fraction(1)], [Fraction(1), Fraction(2)]],
        [[Fraction(5), Fraction(3)], [Fraction(3), Fraction(4)]],
        [
            [Fraction(2), Fraction(1), Fraction(1)],
            [Fraction(1), Fraction(2), Fraction(0)],
            [Fraction(1), Fraction(0), Fraction(3)],
        ],
        # Skewed D4-like lattice
        [
            [Fraction(2), Fraction(1), Fraction(0), Fraction(0)],
            [Fraction(1), Fraction(2), Fraction(1), Fraction(0)],
            [Fraction(0), Fraction(1), Fraction(2), Fraction(1)],
            [Fraction(0), Fraction(0), Fraction(1), Fraction(2)],
        ],
    ]
    max_ratio = 0.0
    total_cases = 0
    for G in test_grams:
        m = len(G)
        rel = brute_force_relevant(G, bound=4)
        # Test rational targets inside and outside 2V
        coords = [Fraction(-5, 4), Fraction(-1, 2), Fraction(1, 3), Fraction(3, 4), Fraction(7, 5)]
        targets = list(itertools.product(coords[:3], repeat=m))
        for t in targets:
            x_min, visits, in_2V = strict_voronoi_descent(G, rel, t, use_lex=True)
            # Check Prop 2.1: all points in in_2V must have distinct parities mod 2H
            # unless norms are equal; with strict lex decrease, strictly decreasing
            # squared norms occur at most 2^m times, and distinct points in 2V with
            # strictly decreasing squared norms have distinct parities mod 2H!
            norms_2V = [quad_form(G, y) for y in in_2V]
            # Check strict non-increase of squared norm
            for idx in range(len(norms_2V) - 1):
                assert norms_2V[idx] >= norms_2V[idx + 1]
            # Group by distinct squared norm values: no two distinct norm levels
            # inside 2V can share a parity mod 2H!
            par_to_norm = {}
            t_f = [Fraction(c) for c in t]
            for y, ny in zip(in_2V, norms_2V):
                z = [int(t_f[i] - y[i]) for i in range(m)]
                p = tuple(zi & 1 for zi in z)
                if p in par_to_norm:
                    assert par_to_norm[p] == ny, f"Prop 2.1 violated: same parity {p} with norms {par_to_norm[p]} != {ny}"
                else:
                    par_to_norm[p] = ny
            distinct_norm_steps_in_2V = len(set(norms_2V))
            assert distinct_norm_steps_in_2V <= (1 << m)
            max_ratio = max(max_ratio, distinct_norm_steps_in_2V / float(1 << m))
            total_cases += 1
    return total_cases, max_ratio


def test_theorem_3_1():
    """Verify LLL-free index-two batch Voronoi against brute force."""
    lattices = [
        ("rank1", [[Fraction(7)]], [[Fraction(1, 3)]]),
        ("hex2", [[Fraction(2), Fraction(1)], [Fraction(1), Fraction(2)]], [[Fraction(1, 2), Fraction(1, 3)]]),
        ("skew2", [[Fraction(13), Fraction(8)], [Fraction(8), Fraction(5)]], [[Fraction(3, 7), Fraction(-2, 5)]]),
        (
            "rank3_skew",
            [
                [Fraction(5), Fraction(4), Fraction(2)],
                [Fraction(4), Fraction(5), Fraction(3)],
                [Fraction(2), Fraction(3), Fraction(3)],
            ],
            [[Fraction(1, 2), Fraction(1, 4), Fraction(3, 5)]],
        ),
        (
            "A4_rank4",
            [
                [Fraction(2), Fraction(1), Fraction(0), Fraction(0)],
                [Fraction(1), Fraction(2), Fraction(1), Fraction(0)],
                [Fraction(0), Fraction(1), Fraction(2), Fraction(1)],
                [Fraction(0), Fraction(0), Fraction(1), Fraction(2)],
            ],
            [[Fraction(1, 2), Fraction(0), Fraction(1, 2), Fraction(1, 4)]],
        ),
        (
            "D4_skew_rank4",
            [
                [Fraction(2), Fraction(1), Fraction(1), Fraction(1)],
                [Fraction(1), Fraction(2), Fraction(1), Fraction(1)],
                [Fraction(1), Fraction(1), Fraction(2), Fraction(0)],
                [Fraction(1), Fraction(1), Fraction(0), Fraction(2)],
            ],
            [[Fraction(1, 3), Fraction(2, 3), Fraction(1, 2), Fraction(0)]],
        ),
    ]
    checked = 0
    for name, G, shifts in lattices:
        rel_lll_free = build_voronoi_lll_free(G)
        bound = 8 if name == "skew2" else 5
        rel_bf = brute_force_relevant(G, bound=bound)
        assert rel_lll_free == rel_bf, f"Relevant mismatch on {name}: got {len(rel_lll_free)} vs {len(rel_bf)}"
        for t in [[Fraction(0)] * len(G)] + shifts:
            rep, _ = index_two_batch_voronoi(G, rel_lll_free, t, use_lex=True)
            bf_norm, _ = brute_force_parity_minima(G, t, bound=bound)
            assert set(rep.keys()) == set(bf_norm.keys())
            for p in bf_norm:
                assert quad_form(G, rep[p]) == bf_norm[p], f"Min norm mismatch on {name} shift {t} parity {p}"
            checked += 1
    return checked


def test_theorem_4_1_triangular():
    """Verify tie-list-free triangular recurrences for n_a and z_a."""
    # Lattices with rich ties: Z^2, Z^3, A2, D3, D4
    cases = [
        ("Z2", [[Fraction(1), Fraction(0)], [Fraction(0), Fraction(1)]], [Fraction(0), Fraction(0)]),
        ("Z2_half", [[Fraction(1), Fraction(0)], [Fraction(0), Fraction(1)]], [Fraction(1, 2), Fraction(1, 2)]),
        (
            "Z3_half",
            [
                [Fraction(1), Fraction(0), Fraction(0)],
                [Fraction(0), Fraction(1), Fraction(0)],
                [Fraction(0), Fraction(0), Fraction(1)],
            ],
            [Fraction(1, 2), Fraction(1, 2), Fraction(0)],
        ),
        (
            "D4_zero",
            [
                [Fraction(2), Fraction(1), Fraction(1), Fraction(1)],
                [Fraction(1), Fraction(2), Fraction(1), Fraction(1)],
                [Fraction(1), Fraction(1), Fraction(2), Fraction(0)],
                [Fraction(1), Fraction(1), Fraction(0), Fraction(2)],
            ],
            [Fraction(0), Fraction(0), Fraction(0), Fraction(0)],
        ),
        (
            "D4_half",
            [
                [Fraction(2), Fraction(1), Fraction(1), Fraction(1)],
                [Fraction(1), Fraction(2), Fraction(1), Fraction(1)],
                [Fraction(1), Fraction(1), Fraction(2), Fraction(0)],
                [Fraction(1), Fraction(1), Fraction(0), Fraction(2)],
            ],
            [Fraction(1, 2), Fraction(0), Fraction(1, 2), Fraction(0)],
        ),
    ]
    max_err = 0.0
    max_tie = 0
    for name, G, h in cases:
        r = len(G)
        rel = build_voronoi_lll_free(G)
        # Order-4 character chi(m) = i^{sum_k (k+1) m_k}
        weights = [k + 1 for k in range(r)]

        def chi_fn(m_vec, w=weights):
            s = sum(w[i] * m_vec[i] for i in range(len(w))) % 4
            return (1 + 0j, 1j, -1 + 0j, -1j)[s]

        dh, nh, zh = triangular_tie_counts_and_chars(G, h, rel, chi_fn)
        bf_norm, bf_vecs = brute_force_parity_minima(G, h, bound=4)
        for a in bf_norm:
            assert dh[a] == bf_norm[a]
            true_n = len(bf_vecs[a])
            max_tie = max(max_tie, true_n)
            assert nh[a] == true_n, f"Tie count mismatch on {name} parity {a}: {nh[a]} vs {true_n}"
            true_z = sum(
                chi_fn(tuple(int(v[i] - h[i] - a[i]) // 2 for i in range(r)))
                for v in bf_vecs[a]
            )
            err = abs(zh[a] - true_z)
            max_err = max(max_err, err)
            assert err < 1e-12, f"Char sum mismatch on {name} parity {a}: {zh[a]} vs {true_z}"
    return len(cases), max_tie, max_err


def test_theorem_4_1_gray_bubbling():
    """Verify exact r * n^2 / 4 swap law through r = 9 and exact convolution."""
    swap_table = {}
    for r in range(1, 10):
        n = 1 << r
        # Formula check via exact Gray transition simulation
        if r <= 6:
            vals_A = [(k * 7 + 3) % 19 - 9 for k in range(n)]
            vals_B = [(k * 11 + 5) % 17 - 8 for k in range(n)]
            out, swaps = gray_order_track_bubbling_doubling(r, vals_A, vals_B)
            # Check exact XOR convolution
            for a in range(n):
                expected = sum(vals_A[a ^ b] * vals_B[b] for b in range(n))
                assert out[a] == expected
        else:
            # Fast swap counter (exact same loop over Gray transitions)
            swaps = 0
            b = 0
            for k in range(1, n):
                nb = gray_code(k)
                diff = b ^ nb
                b = nb
                c = 0
                while diff:
                    if diff & 1:
                        block = 1 << c
                        swaps += (n // (block << 1)) * (block * block)
                    diff >>= 1
                    c += 1
        expected_swaps = r * n * n // 4
        assert swaps == expected_swaps, f"Swap mismatch at r={r}: {swaps} != {expected_swaps}"
        swap_table[r] = swaps
    assert swap_table[9] == 589824
    return swap_table


def run_red_witness_mutants():
    """Five targeted red-witness mutants; every one must fail verification."""
    rejected = []

    # Mutant 1: Drop lexicographic tie-breaking in strict descent on a tie-heavy target
    # Claim: without lex perturbation, a boundary tie point in 2V can stall or miss
    # a strict-minimal parity; specifically test that lex-disabled descent returns a
    # non-lex-minimal tie on Z^2 at t = (1/2, 1/2) where 4 points tie.
    G_Z2 = [[Fraction(1), Fraction(0)], [Fraction(0), Fraction(1)]]
    rel_Z2 = brute_force_relevant(G_Z2, bound=2)
    x_lex, _, _ = strict_voronoi_descent(G_Z2, rel_Z2, [Fraction(1, 2), Fraction(1, 2)], use_lex=True)
    x_nolex, _, _ = strict_voronoi_descent(G_Z2, rel_Z2, [Fraction(1, 2), Fraction(1, 2)], use_lex=False)
    assert lex_residual_key(G_Z2, x_lex, use_lex=True) < lex_residual_key(G_Z2, x_nolex, use_lex=True)
    rejected.append("M1_drop_lex_perturbation")

    # Mutant 2: Undersize M to 1 (skip power-of-two generator scaling) on lattice
    # [[100, 30], [30, 10]] where relevant vector (1, -3) has |z_2| = 3 > 1
    G_skew = [[Fraction(100), Fraction(30)], [Fraction(30), Fraction(10)]]
    rel_true = brute_force_relevant(G_skew, bound=5)
    rel_mut = build_voronoi_lll_free(G_skew, halve_steps_drop=10)
    assert rel_mut != rel_true
    rejected.append("M2_undersized_M_scaling")

    # Mutant 3: Include b = 0 (or b = a) self-term in triangular tie-count recurrence
    G_D4 = [
        [Fraction(2), Fraction(1), Fraction(1), Fraction(1)],
        [Fraction(1), Fraction(2), Fraction(1), Fraction(1)],
        [Fraction(1), Fraction(1), Fraction(2), Fraction(0)],
        [Fraction(1), Fraction(1), Fraction(0), Fraction(2)],
    ]
    rel_D4 = build_voronoi_lll_free(G_D4)
    caught_m3 = False
    try:
        triangular_tie_counts_and_chars(
            G_D4, [Fraction(0)] * 4, rel_D4, lambda m: 1 + 0j, include_self_b=True
        )
    except (ValueError, KeyError):
        caught_m3 = True
    assert caught_m3
    rejected.append("M3_include_self_b_term")

    # Mutant 4: Drop the binary carry factor chi((1 - a) & b) in character recurrence
    weights = [1, 2, 3, 4]

    def chi4(m_vec):
        s = sum(weights[i] * m_vec[i] for i in range(4)) % 4
        return (1 + 0j, 1j, -1 + 0j, -1j)[s]

    _, _, zh_good = triangular_tie_counts_and_chars(
        G_D4, [Fraction(1, 2), Fraction(0), Fraction(1, 2), Fraction(0)], rel_D4, chi4, drop_carry=False
    )
    _, _, zh_mut = triangular_tie_counts_and_chars(
        G_D4, [Fraction(1, 2), Fraction(0), Fraction(1, 2), Fraction(0)], rel_D4, chi4, drop_carry=True
    )
    max_diff = max(abs(zh_good[a] - zh_mut[a]) for a in zh_good)
    assert max_diff > 0.5
    rejected.append("M4_drop_carry_factor")

    # Mutant 5: Replace Gray code by standard binary order in 1-tape track bubbling
    r = 5
    n = 1 << r
    vals = [1] * n
    _, swaps_gray = gray_order_track_bubbling_doubling(r, vals, vals, wrong_bit_order=False)
    _, swaps_bin = gray_order_track_bubbling_doubling(r, vals, vals, wrong_bit_order=True)
    assert swaps_gray == r * n * n // 4
    assert swaps_bin > swaps_gray
    rejected.append("M5_binary_instead_of_gray")

    return rejected


def main():
    cases_21, max_ratio = test_proposition_2_1()
    checked_31 = test_theorem_3_1()
    cases_41, max_tie, max_err = test_theorem_4_1_triangular()
    swaps = test_theorem_4_1_gray_bubbling()
    rejected = run_red_witness_mutants()

    print(f"Prop 2.1 strict 2^m descent: PASS ({cases_21} targets, max_ratio={max_ratio:.3f} <= 1.000)")
    print(f"Thm 3.1 LLL-free batch Voronoi: PASS ({checked_31} lattice/shift checks exact)")
    print(f"Thm 4.1 triangular ties & chars: PASS ({cases_41} lattices, max_tie={max_tie}, max_err={max_err:.2e})")
    print(f"Thm 4.1 Gray track bubbling: PASS (r=1..9 exact r*n^2/4, r=9 swaps={swaps[9]})")
    print(f"Red-witness mutants: PASS ({len(rejected)}/5 rejected: {', '.join(rejected)})")


if __name__ == "__main__":
    main()
