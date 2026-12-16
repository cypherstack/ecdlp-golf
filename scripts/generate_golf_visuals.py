#!/usr/bin/env python3
"""Generate 9 standalone plain-English visuals of the ECDLP algorithm golf,
anchored directly on three real-world and theoretical scales:
  1. Genuinely Galactic Algorithms (Harvey-van der Hoeven, Matrix Mult)
  2. Future Earth Planetary Computer (~2^90 operations ceiling)
  3. Desktop Computer Today (~2^45 ops/hour, ~2^55 ops/year - laughable ATM!)

Outputs under docs/figures/suite/:
  01-three-scales-thermometer.gif      Animated Desktop vs Earth vs Galactic rulers
  02-three-scales-static.{svg,png}     Static two-ruler comparison of all 3 scales
  03-where-we-are-crossover.gif        Animated Key Size vs Runtime with 3 scale bands
  04-shrinking-1d-bars.gif             Animated 1D stacked bar shrinking past Rho
  05-shrinking-2d-flowchart.gif        Animated 5-node 2D area-scaled flowchart
  06-static-1d-bars.{svg,png}          Clean static stacked 1D bars + Earth/PC line
  07-static-flowchart-comic.{svg,png}  4-frame 2D area-scaled flowchart comic strip
  08-static-treemap-squares.{svg,png}  Shrinking treemap squares + Earth/PC specks
  09-interactive-explorer.html         Zero-dependency interactive slider + 3 scale cards
"""
from __future__ import annotations

import argparse
import io
import json
import math
import os
import pathlib
import sys

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import matplotlib

matplotlib.use("Agg")
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
from PIL import Image


STAGE_KEYS = ("outer", "grid_y", "grid_n", "short", "app")
STAGE_META = {
    "outer": {
        "name": "Outer Curve Search",
        "short": "Outer\nSearch",
        "short_1l": "Outer Search",
        "desc": "Point additions, guesses, slopes",
        "color": "#0072B2",
        "text": "#FFFFFF",
    },
    "grid_y": {
        "name": "Modular & Polynomial Grid",
        "short": "Modular &\nPoly Grid",
        "short_1l": "Modular Grid",
        "desc": "Divisor polynomial node grid",
        "color": "#009E73",
        "text": "#FFFFFF",
    },
    "grid_n": {
        "name": "Smooth Window Filter",
        "short": "Window\nFilter",
        "short_1l": "Window Filter",
        "desc": "Interval / physical ball grid",
        "color": "#56B4E9",
        "text": "#0F172A",
    },
    "short": {
        "name": "Recursive Box Splitter",
        "short": "Box\nSplitter",
        "short_1l": "Box Splitter",
        "desc": "Chopping wide boxes (deleted in Step 6!)",
        "color": "#E69F00",
        "text": "#0F172A",
    },
    "app": {
        "name": "Lattice Gaussian Sum",
        "short": "Lattice\nGaussian",
        "short_1l": "Lattice Sum",
        "desc": "High-dim lattice bell-curve sum",
        "color": "#D55E00",
        "text": "#FFFFFF",
    },
}

MILESTONES = [
    {
        "id": "base",
        "step": 1,
        "title": "Step 1: Original Preprint (Dec 16)",
        "short_title": "1. Original Preprint",
        "subtitle": "Baseline algorithm: huge lattice Gaussian sum + wide 2-way box splitter",
        "what_changed": "",
        "color": "#991B1B",
        "alpha_y": 6.0,
        "beta_d": 0.5,
        "s_mult": 11.0,
        "s_d_mult": 0.0,
        "app_base": 2304.0,
        "m_box_mult": 2.0,
        "has_y10": True,
        "unary_short": False,
        "b_query_exp": 5.0,
        "a_query_exp": 3.0,
        "branch_shift": 0.0,
        "slope_collapsed": False,
        "optimize_a": False,
    },
    {
        "id": "p01_03",
        "step": 2,
        "title": "Step 2: Papers 01-03 (Faster Lattice Search)",
        "short_title": "2. Papers 01-03",
        "subtitle": "Parallelogram ties, shift collapse, and batch Voronoi cut lattice cost nearly in half",
        "what_changed": "",
        "color": "#B45309",
        "alpha_y": 6.0,
        "beta_d": 0.5,
        "s_mult": 11.0,
        "s_d_mult": 0.0,
        "app_base": 64.0,
        "m_box_mult": 2.0,
        "has_y10": True,
        "unary_short": False,
        "b_query_exp": 5.0,
        "a_query_exp": 3.0,
        "branch_shift": 0.0,
        "slope_collapsed": False,
        "optimize_a": False,
    },
    {
        "id": "p04_06",
        "step": 3,
        "title": "Step 3: Papers 04-06 (Unphased Doubling & Direct Lift)",
        "short_title": "3. Papers 04-06",
        "subtitle": "Real-only binary lattice recursion + direct mod-p weights delete p-adic lifting",
        "what_changed": "",
        "color": "#D97706",
        "alpha_y": 6.0,
        "beta_d": 0.5,
        "s_mult": 11.0,
        "s_d_mult": 0.0,
        "app_base": 16.0,
        "m_box_mult": 2.0,
        "has_y10": False,
        "unary_short": False,
        "b_query_exp": 5.0,
        "a_query_exp": 3.0,
        "branch_shift": 0.0,
        "slope_collapsed": False,
        "optimize_a": False,
    },
    {
        "id": "p08_t1",
        "step": 4,
        "title": "Step 4: Paper 08 (1D Box Splitter & 1,365x Fast Contour)",
        "short_title": "4. Paper 08 (1D + Fast)",
        "subtitle": "Unboxed Fourier indices + 1,365x faster eps=1/32 contour slash box-splitting overhead in half",
        "what_changed": "",
        "color": "#0284C7",
        "alpha_y": 6.0,
        "beta_d": 0.5,
        "s_mult": 11.0,
        "s_d_mult": 0.0,
        "app_base": 16.0,
        "m_box_mult": 1.0,
        "has_y10": False,
        "unary_short": True,
        "poly_shift": -4.0,
        "b_query_exp": 5.0,
        "a_query_exp": 3.0,
        "branch_shift": 0.0,
        "slope_collapsed": False,
        "optimize_a": False,
    },
    {
        "id": "p07_t2",
        "step": 5,
        "title": "Step 5: Paper 07a (Remove Modular Forms -> Smaller Lattice)",
        "short_title": "5. Paper 07a (No Mod Forms)",
        "subtitle": "Weighted ellipsoid deletes modular shells, shrinking lattice rank from 11a to a + 5d",
        "what_changed": "",
        "color": "#0D9488",
        "alpha_y": 12.0,
        "beta_d": 0.5,
        "s_mult": 1.0,
        "s_d_mult": 5.0,
        "app_base": 16.0,
        "m_box_mult": 1.0,
        "has_y10": False,
        "unary_short": True,
        "b_query_exp": 5.0,
        "a_query_exp": 3.0,
        "branch_shift": 0.0,
        "slope_collapsed": False,
        "optimize_a": False,
    },
    {
        "id": "p07_t3",
        "step": 6,
        "title": "Step 6: Paper 07b (Physical Ball -> Box Splitter Deleted!)",
        "short_title": "6. Paper 07b (Physical Ball)",
        "subtitle": "Direct physical-space Gaussian ball eliminates the entire Recursive Box Splitter",
        "what_changed": "",
        "color": "#047857",
        "alpha_y": 12.0,
        "beta_d": 1.25,
        "s_mult": 1.0,
        "s_d_mult": 5.0,
        "app_base": 16.0,
        "m_box_mult": 0.0,
        "has_y10": False,
        "unary_short": False,
        "b_query_exp": 5.0,
        "a_query_exp": 3.0,
        "branch_shift": 0.0,
        "slope_collapsed": False,
        "optimize_a": False,
    },
    {
        "id": "p09",
        "step": 7,
        "title": "Step 7: Paper 09 (Outer Collapse, Degree-1 Pencils & a-Opt)",
        "short_title": "7. Paper 09 (Outer + a-Opt)",
        "subtitle": "Fermat-radix cover, Sphere DFT, degree-1 Weierstrass pencils, slope collapse & optimal (a, d)",
        "what_changed": "",
        "color": "#059669",
        "alpha_y": 12.0,
        "beta_d": 1.25,
        "s_mult": 1.0,
        "s_d_mult": 5.0,
        "app_base": 16.0,
        "m_box_mult": 0.0,
        "has_y10": False,
        "unary_short": False,
        "b_query_exp": 2.0,
        "a_query_exp": 2.0,
        "branch_shift": 3.0,
        "slope_collapsed": True,
        "optimize_a": True,
    },
    {
        "id": "p10",
        "step": 8,
        "title": "Step 8: Paper 10 (Adjoint S=1 Projection & Smolyak Windows)",
        "short_title": "8. Paper 10 (Smolyak c=4*sqrt3)",
        "subtitle": "Zero-RAM-overhead scalar hoisting + Smolyak sparse-grid windows cut Tier 3 beta 5/4 -> 1 (c=sqrt(48))!",
        "what_changed": "",
        "color": "#047857",
        "alpha_y": 12.0,
        "beta_d": 1.0,
        "s_mult": 1.0,
        "s_d_mult": 5.0,
        "app_base": 16.0,
        "m_box_mult": 0.0,
        "has_y10": False,
        "unary_short": False,
        "b_query_exp": 2.0,
        "a_query_exp": 2.0,
        "branch_shift": 3.0,
        "slope_collapsed": True,
        "optimize_a": True,
    },
    {
        "id": "p11",
        "step": 9,
        "title": "Step 9: Paper 11 (Jacobi Theta-Square Collapse & 5^d Slopes)",
        "short_title": "9. Paper 11 (Jacobi s=a+4d)",
        "subtitle": "Integral Jacobi parity split cuts squared Ward nets from 2 to 1 lattice var + single-side nu=0 slopes",
        "what_changed": "",
        "color": "#16A34A",
        "alpha_y": 12.0,
        "beta_d": 1.0,
        "s_mult": 1.0,
        "s_d_mult": 4.0,
        "app_base": 16.0,
        "m_box_mult": 0.0,
        "has_y10": False,
        "unary_short": False,
        "b_query_exp": 2.0,
        "a_query_exp": 2.0,
        "branch_shift": 3.0,
        "slope_collapsed": True,
        "single_side_slope": True,
        "parity_split_d": 1.0,
        "optimize_a": True,
    },
    {
        "id": "p12",
        "step": 10,
        "title": "Step 10: Paper 12 (Abelian Roots, Stabilizers & Honest-B Audit)",
        "short_title": "10. Paper 12 (Abelian + Honest-B)",
        "subtitle": "Abelian-root zero-D_Z (alpha_ext 14->12), 24x hex shells, Smolyak hybrids, 4.06^d slopes & honest g>=2 audit",
        "what_changed": "",
        "color": "#15803D",
        "alpha_y": 12.0,
        "beta_d": 1.0,
        "s_mult": 1.0,
        "s_d_mult": 4.0,
        "app_base": 16.0,
        "m_box_mult": 0.0,
        "has_y10": False,
        "unary_short": False,
        "b_query_exp": 2.0,
        "a_query_exp": 2.0,
        "branch_shift": 3.0,
        "slope_collapsed": True,
        "single_side_slope": True,
        "binom_slope": True,
        "parity_split_d": 1.0,
        "optimize_a": True,
    },
    {
        "id": "p14",
        "step": 11,
        "title": "Step 11: Paper 14 (Global N_G=1 Smolyak & Y^2|K Slopes)",
        "short_title": "11. Paper 14 (Global Smolyak)",
        "subtitle": "Single-scale N_G=1 Smolyak (5% Bernstein backoff) deletes (1+2J)^d scale groups + Y^2|K unit-fraction slopes",
        "what_changed": "",
        "color": "#166534",
        "alpha_y": 12.0,
        "beta_d": 1.0,
        "s_mult": 1.0,
        "s_d_mult": 4.0,
        "app_base": 16.0,
        "m_box_mult": 0.0,
        "has_y10": False,
        "unary_short": False,
        "b_query_exp": 2.0,
        "a_query_exp": 2.0,
        "branch_shift": 3.0,
        "slope_collapsed": True,
        "single_side_slope": True,
        "binom_slope": True,
        "parity_split_d": 1.0,
        "optimize_a": True,
        "global_smolyak_y2k": True,
    },
]

BENCH_N = 16384
BENCH_RHO = BENCH_N // 2  # 8192
DESKTOP_YR_EXP = 55.0     # ~2^55 ops/year (~10^16.5 ops/yr on a high-end desktop)
EARTH_MAX_EXP = 90.0      # ~2^90 ops (future planetary exascale / global hash grid)

_B_LOG2 = math.pi / (2.0 * math.log(2.0))
_RHO_2 = _B_LOG2 + math.sqrt(_B_LOG2 * _B_LOG2 + 1.0)
_GLOB_SMOLYAK_SAVE = math.log2((2.0 / math.log2(_RHO_2)) / (4.0 * (math.log(2.0) ** 2) / (0.95 * math.pi)))


def _p14_window_save_per_d(g: int) -> float:
    """Exact Global N_G=1 Smolyak (5% backoff) + Y^2|K binomial-weighted saving per quotient step d."""
    gk = 2.0 * g
    inds = list(range(0, g, 2)) + [g]
    r = len(inds) - 1
    raw_w = (1.0 / 16.0) * gk
    red_w = (1.0 / 16.0) * gk
    for s in range(r):
        i_lo, i_hi = inds[s], inds[s + 1]
        raw_w += (gk + i_hi) + (gk + 2.0 * i_hi - i_lo)
        red_w += (gk - 2.0 * i_lo + i_hi) + (gk - i_lo)
    raw_w += 3.0 * g + g
    red_w += 1.0 * g + g
    return _GLOB_SMOLYAK_SAVE + math.log2(raw_w / red_w)


def cost_at_ad(n: int, a: int, d: int, m: dict) -> dict[str, float]:
    """Exact additive log_2(ops) component breakdown synced with Papers 07-14 finite-scale parameters."""
    lg_n = max(1, math.ceil(math.log2(n)))
    g = math.ceil(a / d)
    lg_b = n / a
    lg_y = g * lg_b

    b_q = m.get("b_query_exp", 5.0)
    a_q = m.get("a_query_exp", 3.0)
    br_shift = m.get("branch_shift", 0.0)
    if m.get("slope_collapsed", False):
        r_w = math.ceil(g / 2.0)
        if m.get("binom_slope", False):
            slope_add = 2.0625
        elif m.get("single_side_slope", False):
            slope_add = 3.0
        else:
            slope_add = 4.0
        slope_bits = d * math.log2(2.0 * r_w + slope_add)
        q_log_b = math.log2(max(lg_b, 1.0))
    else:
        slope_bits = d * math.log2(2.0 * g + 4.0)
        q_log_b = 0.0

    c_outer = (
        a_q * math.log2(max(a, 1))
        + b_q * lg_b
        + q_log_b
        + max(0.0, float(a + d) - br_shift)
        + slope_bits
        + d
        + max(0.0, float(d - 2)) * m.get("parity_split_d", 0.0)
        + 4.0 * math.log2(n)
        + 16.0
        + m.get("poly_shift", 0.0)
    )

    # Always preserve Stage 3's window-filter cost n^{beta d}; charge any Y^10 1-tape excess to Stage 2.
    y_term = m["alpha_y"] * lg_y
    n_term = m["beta_d"] * d * math.log2(n)
    if m.get("global_smolyak_y2k", False):
        n_term = max(1.0, n_term - _p14_window_save_per_d(g) * d)
    c_grid_n = n_term
    if m["has_y10"] and 10.0 * lg_y > y_term + n_term:
        c_grid_y = 10.0 * lg_y - n_term
    else:
        c_grid_y = y_term

    lg_2b0 = 2.0 * lg_n + 5.0
    if m["m_box_mult"] == 0.0:
        c_short = 0.0
    else:
        ell = max(1, math.ceil(math.log(lg_2b0) / math.log(5.0 / 3.0)))
        m_box = m["m_box_mult"] * d
        vars_per_step = 1.0 if m["unary_short"] else 2.0
        c_short_branch = m_box + m_box * ell * math.log2(3.0)
        c_short_gauss = (m_box + vars_per_step * m_box * ell) * math.log2(m["app_base"])
        c_short = c_short_branch + c_short_gauss

    s_app = m["s_mult"] * a + m.get("s_d_mult", 0.0) * d
    c_app = s_app * math.log2(m["app_base"])
    tot = c_outer + c_grid_y + c_grid_n + c_short + c_app
    return {
        "outer": c_outer,
        "grid_y": c_grid_y,
        "grid_n": c_grid_n,
        "short": c_short,
        "app": c_app,
        "tot": tot,
    }


def optimal_cost(n: int, m: dict) -> dict[str, float]:
    a_fixed = math.ceil(math.sqrt(n))
    if m.get("optimize_a", False):
        # Honest continuity audit (Paper 12 Thm 6.1): enforce a >= ceil(sqrt(n)) and g >= 2 to prevent g=1 hidden-B^{15} artifacts.
        a_lo = a_fixed
        a_hi = min(n, max(a_fixed + 8, int(2.2 * math.sqrt(n))))
        if a_hi - a_lo <= 120:
            a_vals = list(range(a_lo, a_hi + 1))
        else:
            step = max(1, (a_hi - a_lo) // 60)
            a_vals = list(range(a_lo, a_hi + 1, step))
            if a_fixed not in a_vals:
                a_vals.append(a_fixed)
    else:
        a_vals = [a_fixed]

    best = None
    for a in a_vals:
        if m.get("optimize_a", False):
            d_max = max(1, a // 2)
        else:
            d_max = min(a, max(8, int(2.2 * math.sqrt(n)) + 8))
        if d_max <= 140:
            d_vals = list(range(1, d_max + 1))
        else:
            d_vals = list(range(1, 100)) + list(range(100, d_max + 1, max(1, (d_max - 100) // 40)))
            if d_max not in d_vals:
                d_vals.append(d_max)
        for d in d_vals:
            if m.get("optimize_a", False) and math.ceil(a / d) < 2:
                continue
            val = cost_at_ad(n, a, d, m)
            if best is None or val["tot"] < best["tot"]:
                best = val
    assert best is not None
    return best


def populate_dynamic_descriptions(costs_16k: list[dict[str, float]], crossovers: dict[str, int]) -> None:
    """Fill every milestone's what_changed line directly from measured optimal_cost(16384)."""
    base_tot = costs_16k[0]["tot"]
    for i, (m, c) in enumerate(zip(MILESTONES, costs_16k)):
        pct = (1.0 - c["tot"] / base_tot) * 100.0
        xo = crossovers[m["id"]]
        if i == 0:
            m["what_changed"] = f"Starting point: 2^{c['tot']:,.0f} steps at 16,384 bits (crossover {xo:,} bits, honest + L'_0)"
        elif i == 1:
            m["what_changed"] = f"Lattice Gaussian Sum drops {costs_16k[0]['app']:,.0f} -> {c['app']:,.0f} (-{pct:.0f}% total exponent)"
        elif i == 2:
            m["what_changed"] = f"Total exponent cut more than in half: {base_tot:,.0f} -> {c['tot']:,.0f} (-{pct:.0f}%)"
        elif i == 3:
            m["what_changed"] = f"1D Box Splitter cuts box cost {costs_16k[2]['short']:,.0f} -> {c['short']:,.0f} (-{pct:.0f}% total exponent)"
        elif i == 4:
            m["what_changed"] = f"Lattice collapses {costs_16k[3]['app']:,.0f} -> {c['app']:,.0f} (rank a+5d, total 2^{c['tot']:,.0f}, -{pct:.0f}%)"
        elif i == 5:
            m["what_changed"] = f"Box Splitter DELETED (0)! Beats Pollard Rho at 16,384 bits: 2^{c['tot']:,.0f} < 2^{BENCH_RHO:,} (-{pct:.0f}%)"
        elif i == 6:
            m["what_changed"] = f"Outer B^5->B^2 + pencils + a-opt: 2^{c['tot']:,.0f} (-{pct:.0f}%, crossover {xo:,} bits)"
        elif i == 7:
            m["what_changed"] = f"Smolyak c=sqrt(48) + 0-RAM hoist (honest g>=2): 2^{c['tot']:,.0f} (-{pct:.0f}%, crossover {xo:,} bits)"
        elif i == 8:
            m["what_changed"] = f"BREAKS 10K BITS (honest g>=2)! Jacobi s=a+4d + 5^d slopes: 2^{c['tot']:,.0f} (-{pct:.0f}%, crossover {xo:,} bits!)"
        elif i == 9:
            m["what_changed"] = f"Abelian zero-D_Z + 24x hex + 4.06^d slopes (honest g>=2): 2^{c['tot']:,.0f} (-{pct:.0f}%, crossover {xo:,} bits!)"
        else:
            m["what_changed"] = f"Global N_G=1 Smolyak + Y^2|K unit slopes + structural walls: 2^{c['tot']:,.0f} (-{pct:.0f}%, crossover {xo:,} bits!)"


def rho_crossover_n(m: dict) -> int:
    lo, hi = 64, 524288
    while optimal_cost(hi, m)["tot"] >= hi / 2.0 and hi < 2_000_000:
        hi *= 2
    while lo < hi:
        mid = (lo + hi) // 2
        if optimal_cost(mid, m)["tot"] < mid / 2.0:
            hi = mid
        else:
            lo = mid + 1
    return lo


def ease_in_out(t: float) -> float:
    return 3.0 * t * t - 2.0 * t * t * t


def fig_to_pil(fig: plt.Figure, dpi: int = 100) -> Image.Image:
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=dpi, facecolor="#FFFFFF")
    plt.close(fig)
    buf.seek(0)
    im = Image.open(buf).convert("RGB")
    im.load()
    return im


def save_gif(frames: list[Image.Image], durations_ms: list[int], out_path: pathlib.Path) -> None:
    pal_frames = [
        fr.quantize(colors=256, method=Image.Quantize.MEDIANCUT, dither=Image.Dither.NONE)
        for fr in frames
    ]
    pal_frames[0].save(
        out_path,
        save_all=True,
        append_images=pal_frames[1:],
        duration=durations_ms,
        loop=0,
        optimize=True,
    )


def draw_legend_strip(fig: plt.Figure, y_pos: float = 0.03) -> None:
    handles = [
        mpatches.Patch(facecolor=STAGE_META[k]["color"], edgecolor="#1E293B", linewidth=0.7, label=STAGE_META[k]["name"])
        for k in STAGE_KEYS
    ]
    fig.legend(
        handles=handles,
        loc="lower center",
        bbox_to_anchor=(0.5, y_pos),
        ncol=5,
        frameon=True,
        facecolor="#F8FAFC",
        edgecolor="#CBD5E1",
        fontsize=10.0,
        handlelength=1.4,
        columnspacing=1.2,
    )


# ---------------------------------------------------------------------------
# Visuals 01 (GIF) & 02 (Static): Three-Scale Cosmic-to-Desktop Thermometer
# ---------------------------------------------------------------------------
def _input_pos(bits: float) -> float:
    """Map input size in bits onto [0..100] thermometer scale (log10(bits) on [1.5..85] -> [4..86], break -> [95])."""
    lg10 = math.log10(max(10.0, bits))
    # Map [1.5 (32 bits) .. 30 (10^30 bits)] smoothly onto [5 .. 68]
    # Map [30 .. 80 (atoms in universe)] onto [68 .. 84]
    if lg10 <= 30.0:
        return 5.0 + (lg10 - 1.5) / (30.0 - 1.5) * 63.0
    return 68.0 + min(1.0, (lg10 - 30.0) / 50.0) * 16.0


def _runtime_pos(exp_x: float) -> float:
    """Map runtime exponent X (Runtime = 2^X) onto [0..100] scale via log10(X) on [1.3 (2^20)..5.6 (2^400k)]."""
    lg10 = math.log10(max(20.0, exp_x))
    return 5.0 + min(1.0, max(0.0, (lg10 - 1.3) / (5.6 - 1.3))) * 79.0


def draw_three_scales_canvas(
    fig: plt.Figure,
    xover_bits: float,
    exp_64: float,
    exp_256: float,
    exp_xover: float,
    step_num: int | None,
    headline: str,
    subline: str,
    accent: str,
    show_static_both: bool = False,
    base_tuple: tuple[float, float, float, float] | None = None,
) -> None:
    """Draw the Two-Yardstick Thermometer comparing Desktop, Future Earth, and Galactic Giants."""
    if step_num is not None:
        fig.text(
            0.035,
            0.935,
            f"STEP {step_num} OF {len(MILESTONES)}",
            fontsize=11.0,
            fontweight="bold",
            color="#FFFFFF",
            bbox=dict(boxstyle="round,pad=0.32", facecolor=accent, edgecolor="none"),
        )
        fig.text(0.155, 0.935, headline, fontsize=15.0, fontweight="bold", color="#0F172A", va="center")
    else:
        fig.text(0.035, 0.935, headline, fontsize=15.5, fontweight="bold", color="#0F172A", va="center")

    fig.text(0.035, 0.875, subline, fontsize=10.6, color="#334155")

    # ---- TOP RULER: INPUT SIZE NEEDED TO BEAT PRIOR BEST ----
    ax1 = fig.add_axes([0.03, 0.48, 0.94, 0.34])
    ax1.set_xlim(0.0, 100.0)
    ax1.set_ylim(0.0, 28.0)
    ax1.axis("off")

    ax1.text(
        0.5,
        25.8,
        "YARDSTICK 1 (Input Size Crossover): How big must the input be before this algorithm beats simpler methods?",
        fontsize=11.5,
        fontweight="bold",
        color="#0F172A",
    )

    # Colored physical zones on Ruler 1
    y_bar, h_bar = 10.5, 4.4
    z_ram_end = _input_pos(1e11)     # ~12 GB Desktop RAM
    z_earth_end = _input_pos(1e23)   # ~All Earth storage (~10^23 bits)
    ax1.add_patch(mpatches.Rectangle((5.0, y_bar), z_ram_end - 5.0, h_bar, facecolor="#DBEAFE", edgecolor="#3B82F6", lw=1.1))
    ax1.add_patch(mpatches.Rectangle((z_ram_end, y_bar), z_earth_end - z_ram_end, h_bar, facecolor="#CCFBF1", edgecolor="#0D9488", lw=1.1))
    ax1.add_patch(mpatches.Rectangle((z_earth_end, y_bar), 85.0 - z_earth_end, h_bar, facecolor="#FCE7F3", edgecolor="#BE185D", lw=1.1))
    # Axis break & extreme Galactic cap
    ax1.text(86.4, y_bar + h_bar / 2.0, "//", ha="center", va="center", fontsize=14, fontweight="bold", color="#9F1239")
    ax1.add_patch(mpatches.Rectangle((88.0, y_bar), 10.5, h_bar, facecolor="#FFE4E6", edgecolor="#9F1239", lw=1.3))

    ax1.text((5.0 + z_ram_end) / 2.0, y_bar + h_bar / 2.0, "3. Fits on Desktop PC", ha="center", va="center", fontsize=9.0, fontweight="bold", color="#1E40AF")
    ax1.text((z_ram_end + z_earth_end) / 2.0, y_bar + h_bar / 2.0, "2. Needs Earth-Scale Storage", ha="center", va="center", fontsize=8.8, fontweight="bold", color="#115E59")
    ax1.text((z_earth_end + 85.0) / 2.0, y_bar + h_bar / 2.0, "1. Galactic (> Earth)", ha="center", va="center", fontsize=8.8, fontweight="bold", color="#9D174D")
    ax1.text(93.25, y_bar + h_bar / 2.0, "1. Ultra-Galactic", ha="center", va="center", fontsize=8.4, fontweight="bold", color="#881337")

    # Static benchmarks below Ruler 1
    in_marks = [
        (_input_pos(256), "256 bits\n(TLS key)", "#475569"),
        (_input_pos(1e11), "12 GB\n(PC RAM)", "#1E40AF"),
        (_input_pos(1e23), "~10^23 bits\n(All Earth Disk)", "#115E59"),
        (_input_pos(1e45), "~10^45+ bits\n(Galactic Matrix\nMult w<2.37)", "#9D174D"),
        (_input_pos(1e80), "~10^80\n(Atoms in\nUniverse)", "#881337"),
        (93.25, "2^(10^38) bits!\n(Harvey-vdH\nN log N Mult)", "#881337"),
    ]
    for mx, mlbl, mcol in in_marks:
        ax1.plot([mx, mx], [y_bar, y_bar - 1.6], color=mcol, lw=1.3)
        ax1.text(mx, y_bar - 2.1, mlbl, ha="center", va="top", fontsize=8.1, fontweight="bold", color=mcol)

    # Our algorithm crossover pin(s) above Ruler 1
    if show_static_both and base_tuple is not None:
        b_xover = base_tuple[0]
        bx = _input_pos(b_xover)
        cx = _input_pos(xover_bits)
        ax1.scatter([bx], [y_bar + h_bar], color="#991B1B", s=85, zorder=6)
        ax1.annotate(
            f"Original Dec 16:\n{b_xover:,.0f} bits (33 KB)",
            xy=(bx, y_bar + h_bar + 0.3),
            xytext=(bx + 12.0, 21.8),
            ha="center",
            va="center",
            fontsize=9.0,
            fontweight="bold",
            color="#991B1B",
            bbox=dict(boxstyle="round,pad=0.25", facecolor="#FEF2F2", edgecolor="#DC2626"),
            arrowprops=dict(arrowstyle="-|>", color="#991B1B", lw=1.5),
            zorder=7,
        )
        ax1.scatter([cx], [y_bar + h_bar], color="#15803D", s=110, zorder=7)
        ax1.annotate(
            f"Golfed Step {len(MILESTONES)} (WE ARE HERE):\n{xover_bits:,.0f} bits ({xover_bits / 8:.0f} bytes = 1 packet!)\nESCAPED GALACTIC INPUT SIZE!",
            xy=(cx, y_bar + h_bar + 0.3),
            xytext=(cx + 39.0, 20.6),
            ha="center",
            va="center",
            fontsize=9.2,
            fontweight="bold",
            color="#14532D",
            bbox=dict(boxstyle="round,pad=0.30", facecolor="#DCFCE7", edgecolor="#15803D", lw=1.5),
            arrowprops=dict(arrowstyle="-|>", color="#15803D", lw=1.8),
            zorder=8,
        )
    else:
        cx = _input_pos(xover_bits)
        if base_tuple is not None:
            bx = _input_pos(base_tuple[0])
            ax1.scatter([bx], [y_bar + h_bar], color="#94A3B8", s=55, zorder=5)
        ax1.scatter([cx], [y_bar + h_bar], color=accent, edgecolor="#FFFFFF", s=140, lw=1.5, zorder=7)
        kb_str = f"{xover_bits / 8:.0f} bytes" if xover_bits < 12000 else f"{xover_bits / 8192:.1f} KB"
        verdict = "Fits in ONE network packet -- NOT galactic input!" if xover_bits < 10000 else "Already fits in Desktop RAM (unlike Matrix Mult / Harvey-vdH!)"
        ax1.annotate(
            f"Our Crossover: {xover_bits:,.0f}-bit key ({kb_str})\n{verdict}",
            xy=(cx, y_bar + h_bar + 0.4),
            xytext=(max(28.0, cx + 18.0), 20.8),
            ha="center",
            va="center",
            fontsize=9.5,
            fontweight="bold",
            color=accent,
            bbox=dict(boxstyle="round,pad=0.32", facecolor="#FFFFFF", edgecolor=accent, lw=1.7),
            arrowprops=dict(arrowstyle="-|>", color=accent, lw=1.8),
            zorder=8,
        )

    # ---- BOTTOM RULER: ACTUAL RUNTIME OPERATIONS 2^X ----
    ax2 = fig.add_axes([0.03, 0.04, 0.94, 0.39])
    ax2.set_xlim(0.0, 100.0)
    ax2.set_ylim(0.0, 32.0)
    ax2.axis("off")

    ax2.text(
        0.5,
        29.6,
        "YARDSTICK 2 (Actual Runtime Steps = 2^X): Can a Desktop PC or Future Earth Computer actually run it?",
        fontsize=11.5,
        fontweight="bold",
        color="#0F172A",
    )

    yb, hb = 11.0, 4.6
    p_pc = _runtime_pos(DESKTOP_YR_EXP)
    p_earth = _runtime_pos(EARTH_MAX_EXP)
    ax2.add_patch(mpatches.Rectangle((5.0, yb), p_pc - 5.0, hb, facecolor="#DBEAFE", edgecolor="#2563EB", lw=1.2))
    ax2.add_patch(mpatches.Rectangle((p_pc, yb), p_earth - p_pc, hb, facecolor="#CCFBF1", edgecolor="#0D9488", lw=1.2))
    ax2.add_patch(mpatches.Rectangle((p_earth, yb), 85.0 - p_earth, hb, facecolor="#FEE2E2", edgecolor="#DC2626", lw=1.2))
    ax2.text(86.4, yb + hb / 2.0, "//", ha="center", va="center", fontsize=14, fontweight="bold", color="#9F1239")
    ax2.add_patch(mpatches.Rectangle((88.0, yb), 10.5, hb, facecolor="#FFE4E6", edgecolor="#9F1239", lw=1.3))

    ax2.text((5.0 + p_pc) / 2.0, yb + hb / 2.0, "3. Desktop PC", ha="center", va="center", fontsize=8.8, fontweight="bold", color="#1E40AF")
    ax2.text((p_pc + p_earth) / 2.0, yb + hb / 2.0, "Earth", ha="center", va="center", fontsize=8.0, fontweight="bold", color="#115E59")
    ax2.text((p_earth + 85.0) / 2.0, yb + hb / 2.0, "1. UNRUNNABLE / GALACTIC RUNTIME ZONE  (needs > 2^90 steps!)", ha="center", va="center", fontsize=9.4, fontweight="bold", color="#991B1B")
    ax2.text(93.25, yb + hb / 2.0, "Ultra-Galactic", ha="center", va="center", fontsize=8.2, fontweight="bold", color="#881337")

    # Staggered bottom tick labels so 2^32, 2^55, 2^90, and 2^128 never collide!
    rt_marks = [
        (_runtime_pos(32), 6.2, yb - 2.0, "2^32\n0.1s PC (64b Rho)", "#1E40AF"),
        (p_pc, 13.5, yb - 6.8, "2^55\n1 Yr Desktop PC", "#1E40AF"),
        (p_earth, 21.8, yb - 2.0, "2^90\nFuture Earth Max", "#0F766E"),
        (_runtime_pos(128), 31.2, yb - 6.8, "2^128\n256-bit Pollard Rho", "#15803D"),
        (_runtime_pos(1000), _runtime_pos(1000), yb - 2.0, "2^1,000\n(>10^200 Universes)", "#991B1B"),
        (_runtime_pos(10000), _runtime_pos(10000), yb - 2.0, "2^10,000", "#991B1B"),
        (_runtime_pos(100000), _runtime_pos(100000), yb - 2.0, "2^100,000", "#991B1B"),
        (93.25, 93.25, yb - 2.0, "2^(10^38)\nHarvey-vdH Runtime", "#881337"),
    ]
    for mx, tx, ty, mlbl, mcol in rt_marks:
        ax2.plot([mx, mx, tx], [yb, ty + 0.5, ty + 0.5], color=mcol, lw=1.2, alpha=0.85)
        ax2.text(tx, ty, mlbl, ha="center", va="top", fontsize=7.9, fontweight="bold", color=mcol)

    # Three runtime markers for our algorithm: 64-bit toy, 256-bit standard, and Crossover!
    pins = [
        (exp_64, f"64-bit Toy Curve:\n2^{exp_64:,.0f} steps\n(PC Rho = 0.1s, laughable!)", "#0072B2", 25.0, -7.0),
        (exp_256, f"256-bit Key:\n2^{exp_256:,.0f} steps\n({exp_256 - EARTH_MAX_EXP:,.0f} bits > Earth!)" if exp_256 < 700 else f"256-bit Key:\n2^{exp_256:,.0f} steps", "#D55E00", 23.0, 2.5),
        (exp_xover, f"At Rho Crossover:\n2^{exp_xover:,.0f} steps\n(Still galactic runtime!)", accent, 23.0, 12.0),
    ]
    # Position callouts cleanly left-to-right with guaranteed separation
    call_xs = [28.0, 56.0, 82.0]
    for (val, txt, col, ty, _), tx in zip(pins, call_xs):
        px = _runtime_pos(val)
        ax2.scatter([px], [yb + hb], color=col, edgecolor="#FFFFFF", s=115, lw=1.4, zorder=7)
        ax2.annotate(
            txt,
            xy=(px, yb + hb + 0.35),
            xytext=(tx, 23.2),
            ha="center",
            va="center",
            fontsize=8.6,
            fontweight="bold",
            color=col,
            bbox=dict(boxstyle="round,pad=0.28", facecolor="#FFFFFF", edgecolor=col, lw=1.4),
            arrowprops=dict(arrowstyle="-|>", color=col, lw=1.5),
            zorder=8,
        )


def build_01_02_three_scales(
    crossovers: dict[str, int], out_dir: pathlib.Path, kf_dir: pathlib.Path | None
) -> None:
    tuples = []
    for m in MILESTONES:
        xo = float(crossovers[m["id"]])
        e64 = optimal_cost(64, m)["tot"]
        e256 = optimal_cost(256, m)["tot"]
        exo = xo / 2.0
        tuples.append((xo, e64, e256, exo))

    # 01: Animated GIF
    frames: list[Image.Image] = []
    durs: list[int] = []
    n_tween = 7
    base_t = tuples[0]

    base_xo = tuples[0][0]
    final_xo = tuples[-1][0]
    base_kb = base_xo / 8192.0
    final_lbl = f"{final_xo / 8.0:,.0f} bytes" if final_xo < 12000 else f"{final_xo / 8192.0:.2f} KiB"
    ratio_xo = base_xo / final_xo
    sub_anim = f"Two honest yardsticks: Input-Size Crossover escaped Galactic territory ({base_kb:.1f} KiB -> {final_lbl}), while Runtime stays far above Desktop & Earth!"

    for i, m in enumerate(MILESTONES):
        fig = plt.figure(figsize=(12.4, 6.8), facecolor="#FFFFFF")
        xo, e64, e256, exo = tuples[i]
        draw_three_scales_canvas(
            fig,
            xo,
            e64,
            e256,
            exo,
            m["step"],
            m["title"],
            sub_anim,
            m["color"],
            show_static_both=False,
            base_tuple=base_t,
        )
        im = fig_to_pil(fig, dpi=100)
        frames.append(im)
        durs.append(2500 if i in (0, len(MILESTONES) - 1) else 1600)
        if kf_dir and i in (0, len(MILESTONES) - 2, len(MILESTONES) - 1):
            im.save(kf_dir / f"01-scales-step{i+1}.png")
        if i + 1 < len(MILESTONES):
            nxt = MILESTONES[i + 1]
            t0, t1 = tuples[i], tuples[i + 1]
            for j in range(1, n_tween + 1):
                w = ease_in_out(j / (n_tween + 1))
                it = tuple(math.exp((1 - w) * math.log(a) + w * math.log(b)) for a, b in zip(t0, t1))
                fig = plt.figure(figsize=(12.4, 6.8), facecolor="#FFFFFF")
                draw_three_scales_canvas(
                    fig,
                    it[0],
                    it[1],
                    it[2],
                    it[3],
                    nxt["step"],
                    nxt["title"],
                    sub_anim,
                    nxt["color"],
                    show_static_both=False,
                    base_tuple=base_t,
                )
                frames.append(fig_to_pil(fig, dpi=100))
                durs.append(85)

    p_gif = out_dir / "01-three-scales-thermometer.gif"
    save_gif(frames, durs, p_gif)
    print(f"WROTE {p_gif.name} ({len(frames)} frames, {p_gif.stat().st_size} bytes)")

    # 02: Static SVG + PNG
    fig = plt.figure(figsize=(13.6, 7.3), facecolor="#FFFFFF")
    xo, e64, e256, exo = tuples[-1]
    draw_three_scales_canvas(
        fig,
        xo,
        e64,
        e256,
        exo,
        None,
        "Three Scales: Desktop PC Today vs Future Earth Computer vs Genuinely Galactic Algorithms",
        f"After 14 follow-up papers (honest g>=2, Global Smolyak + Y^2|K): input crossover dropped {ratio_xo:.0f}x to {final_lbl}, yet runtime stays far beyond Earth.",
        "#15803D",
        show_static_both=True,
        base_tuple=base_t,
    )
    for ext in ("svg", "png"):
        p = out_dir / f"02-three-scales-static.{ext}"
        fig.savefig(p, format=ext, dpi=160, facecolor="#FFFFFF")
        print(f"WROTE {p.name} ({p.stat().st_size} bytes)")
    plt.close(fig)


# ---------------------------------------------------------------------------
# Visual 03: Animated "Where Are We?" Crossover with All 3 Scale Zones
# ---------------------------------------------------------------------------
def build_03_crossover_gif(
    crossovers: dict[str, int], out_dir: pathlib.Path, kf_dir: pathlib.Path | None
) -> None:
    ns = sorted(
        set(
            [int(round(2 ** (6.0 + 13.0 * i / 50.0))) for i in range(51)]
            + [64, 128, 256, 1024, 6921, 16384, 65536, 262945, 524288]
            + list(crossovers.values())
        )
    )
    curves = [[optimal_cost(n, m)["tot"] for n in ns] for m in MILESTONES]
    rho_line = [n / 2.0 for n in ns]

    def render_cross(
        active_ys: list[float],
        active_xover: float,
        active_64: float,
        active_256: float,
        step_idx: int,
        title: str,
        trail_up_to: int,
        color: str,
    ) -> Image.Image:
        fig = plt.figure(figsize=(12.4, 7.0), facecolor="#FFFFFF")
        ax = fig.add_axes([0.105, 0.13, 0.855, 0.65])

        fig.text(
            0.105,
            0.93,
            f"STEP {step_idx + 1} OF {len(MILESTONES)}",
            fontsize=11.0,
            fontweight="bold",
            color="#FFFFFF",
            bbox=dict(boxstyle="round,pad=0.32", facecolor=color, edgecolor="none"),
        )
        fig.text(0.225, 0.93, title, fontsize=14.5, fontweight="bold", color="#0F172A", va="center")
        fig.text(
            0.105,
            0.86,
            "All 3 scales on one map: Desktop PC (blue floor), Future Earth Computer (teal band), and Galactic Runtime (above 2^90) vs Pollard Rho.",
            fontsize=10.3,
            color="#334155",
        )

        # Horizontal physical hardware bands at bottom
        ax.axhspan(20.0, DESKTOP_YR_EXP, color="#DBEAFE", alpha=0.80, zorder=0)
        ax.axhspan(DESKTOP_YR_EXP, EARTH_MAX_EXP, color="#CCFBF1", alpha=0.75, zorder=0)
        ax.axhline(DESKTOP_YR_EXP, color="#1D4ED8", linestyle=":", linewidth=1.6, zorder=2)
        ax.axhline(EARTH_MAX_EXP, color="#0F766E", linestyle=":", linewidth=1.6, zorder=2)

        # Faster/Slower than Pollard Rho shading above Earth band
        ax.fill_between(ns, [max(EARTH_MAX_EXP, r) for r in rho_line], 300000.0, color="#FEE2E2", alpha=0.28, zorder=0)
        ax.fill_between(ns, EARTH_MAX_EXP, [max(EARTH_MAX_EXP, r) for r in rho_line], color="#DCFCE7", alpha=0.45, zorder=0)

        ax.text(
            480000.0,
            34.0,
            "3. DESKTOP PC ZONE (<= 2^55/yr): Pollard Rho cracks 64-bit keys in 0.1s here!",
            fontsize=8.8,
            fontweight="bold",
            color="#1E40AF",
            ha="right",
            va="center",
        )
        ax.text(
            480000.0,
            70.0,
            "2. FUTURE EARTH SUPERCOMPUTER ZONE (~2^90 max)",
            fontsize=8.8,
            fontweight="bold",
            color="#115E59",
            ha="right",
            va="center",
        )
        ax.text(
            90.0,
            115000.0,
            "1. GALACTIC RUNTIME ZONE (> 2^90)\nAbove green line = slower than Pollard Rho",
            fontsize=9.6,
            fontweight="bold",
            color="#991B1B",
            va="top",
        )
        ax.text(
            460000.0,
            420.0,
            "FASTER than Pollard Rho\n(below green diagonal,\nstill galactic runtime!)",
            fontsize=9.2,
            fontweight="bold",
            color="#15803D",
            ha="right",
            va="bottom",
        )

        # Pollard Rho diagonal
        ax.plot(ns, rho_line, color="#15803D", linestyle="--", linewidth=2.5, zorder=3)

        # Trails
        for p in range(trail_up_to):
            ax.plot(ns, curves[p], color="#94A3B8", linewidth=1.2, alpha=0.50, zorder=2)
            px = crossovers[MILESTONES[p]["id"]]
            ax.scatter([px], [px / 2.0], color="#94A3B8", s=24, alpha=0.65, zorder=4)

        # Active curve
        ax.plot(ns, active_ys, color=color, linewidth=3.4, zorder=5)

        # Crossover callout
        ax.scatter([active_xover], [active_xover / 2.0], color=color, edgecolor="#FFFFFF", s=160, lw=2.0, zorder=7)
        speedup = crossovers["base"] / active_xover
        kb_s = f"{active_xover / 8:.0f} B" if active_xover < 12000 else f"{active_xover / 8192:.1f} KB"
        here = (
            f"WE ARE HERE (Crossover)\nBeats Rho above {active_xover:,.0f}-bit ({kb_s}) keys"
            + (f"\n({speedup:.0f}x smaller input than Original!)" if speedup > 1.2 else "\n(Original Dec 16 baseline)")
        )
        tx = max(650.0, min(active_xover * 0.36, 36000.0))
        ty = min(155000.0, max((active_xover / 2.0) * 4.0, 14000.0))
        ax.annotate(
            here,
            xy=(active_xover, active_xover / 2.0),
            xytext=(tx, ty),
            fontsize=9.6,
            fontweight="bold",
            color=color,
            ha="center",
            va="center",
            bbox=dict(boxstyle="round,pad=0.35", facecolor="#FFFFFF", edgecolor=color, lw=1.7),
            arrowprops=dict(arrowstyle="-|>", color=color, lw=1.9),
            zorder=8,
        )

        # 64-bit desktop toy curve callout
        ax.scatter([64], [32], color="#1D4ED8", edgecolor="#FFFFFF", s=65, zorder=6)
        ax.scatter([64], [active_64], color=color, edgecolor="#FFFFFF", s=65, zorder=6)
        ax.annotate(
            f"64-bit Desktop Toy:\nRho = 2^32 (0.1s on PC)\nOurs = 2^{active_64:,.0f} (laughable!)",
            xy=(64, active_64),
            xytext=(340.0, max(active_64 * 0.45, 220.0)),
            fontsize=8.7,
            fontweight="bold",
            color="#1E293B",
            va="center",
            bbox=dict(boxstyle="round,pad=0.28", facecolor="#FFFFFF", edgecolor="#94A3B8", alpha=0.95),
            arrowprops=dict(arrowstyle="-|>", color="#475569", lw=1.3),
            zorder=7,
        )

        final_xo = crossovers[MILESTONES[-1]["id"]]
        base_xo = crossovers["base"]
        ax.set_xscale("log", base=2)
        ax.set_yscale("log", base=10)
        ax.set_xlim(52, 524288)
        ax.set_ylim(22, 300000)
        final_b_lbl = f"{final_xo:,}\n({final_xo / 8:.0f} B!)" if final_xo < 12000 else f"{final_xo:,}\n({final_xo / 8192:.2f} KiB)"
        ax.set_xticks([64, 256, 1024, final_xo, 65536, base_xo])
        ax.set_xticklabels(
            ["64 bits\n(PC Toy)", "256 bits\n(TLS)", "1,024", final_b_lbl, "65,536", f"{base_xo:,}\n(Orig.)"],
            fontsize=9.2,
        )
        ax.set_yticks([32, 90, 500, 3000, 20000, 150000])
        ax.set_yticklabels(["2^32\n(0.1s PC)", "2^90\n(Earth)", "2^500", "2^3,000", "2^20,000", "2^150,000"], fontsize=9.1)
        ax.set_xlabel("Elliptic-Curve Key Size  (bits, log scale)", fontsize=10.8, fontweight="bold", color="#1E293B")
        ax.set_ylabel("Total Runtime  (steps = 2^X, log scale)", fontsize=10.8, fontweight="bold", color="#1E293B")
        ax.grid(True, which="major", linestyle=":", alpha=0.5, color="#94A3B8", zorder=1)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        return fig_to_pil(fig, dpi=100)

    frames: list[Image.Image] = []
    durs: list[int] = []
    n_tween = 7
    idx64 = ns.index(64)
    idx256 = ns.index(256)
    for i, m in enumerate(MILESTONES):
        x0 = float(crossovers[m["id"]])
        im = render_cross(curves[i], x0, curves[i][idx64], curves[i][idx256], i, m["title"], i, m["color"])
        frames.append(im)
        durs.append(2500 if i in (0, len(MILESTONES) - 1) else 1600)
        if kf_dir and i in (0, len(MILESTONES) - 2, len(MILESTONES) - 1):
            im.save(kf_dir / f"03-cross-step{i+1}.png")
        if i + 1 < len(MILESTONES):
            nxt = MILESTONES[i + 1]
            x1 = float(crossovers[nxt["id"]])
            for j in range(1, n_tween + 1):
                t = ease_in_out(j / (n_tween + 1))
                iy = [math.exp((1 - t) * math.log(a) + t * math.log(b)) for a, b in zip(curves[i], curves[i + 1])]
                ix = math.exp((1 - t) * math.log(x0) + t * math.log(x1))
                frames.append(render_cross(iy, ix, iy[idx64], iy[idx256], i + 1, nxt["title"], i + 1, nxt["color"]))
                durs.append(85)

    out_path = out_dir / "03-where-we-are-crossover.gif"
    save_gif(frames, durs, out_path)
    print(f"WROTE {out_path.name} ({len(frames)} frames, {out_path.stat().st_size} bytes)")


# ---------------------------------------------------------------------------
# Visual 04: Animated 1D Stacked Bars (Polished + Desktop/Earth Origin Note)
# ---------------------------------------------------------------------------
def render_bar_frame(
    costs: dict[str, float],
    base_costs: dict[str, float],
    step_num: int,
    title: str,
    what_changed: str,
    is_milestone: bool,
) -> Image.Image:
    fig = plt.figure(figsize=(12.0, 6.3), facecolor="#FFFFFF")
    ax = fig.add_axes([0.055, 0.25, 0.90, 0.43])

    pill_col = "#15803D" if costs["tot"] < BENCH_RHO else "#1E293B"
    fig.text(
        0.055,
        0.92,
        f"STEP {step_num} OF {len(MILESTONES)}",
        fontsize=11.0,
        fontweight="bold",
        color="#FFFFFF",
        bbox=dict(boxstyle="round,pad=0.32", facecolor=pill_col, edgecolor="none"),
    )
    fig.text(0.175, 0.92, title, fontsize=14.8, fontweight="bold", color="#0F172A", va="center")
    fig.text(
        0.055,
        0.845,
        what_changed,
        fontsize=11.3,
        fontweight="bold" if costs["tot"] < BENCH_RHO else "normal",
        color="#15803D" if costs["tot"] < BENCH_RHO else "#334155",
    )
    fig.text(
        0.055,
        0.775,
        "16,384-bit curve (2 KB key). Bar width = exponent X where Runtime = 2^X steps. Desktop PC (2^55) & Future Earth (2^90) sit inside the 1-px left border!",
        fontsize=9.8,
        color="#475569",
    )

    x_max = max(36500.0, base_costs["tot"] * 1.15)
    ax.axvspan(0.0, BENCH_RHO, color="#DCFCE7", alpha=0.65, zorder=0)
    ax.axvline(BENCH_RHO, color="#15803D", linestyle="--", linewidth=2.4, zorder=4)
    ax.text(
        BENCH_RHO + 350.0,
        0.87,
        "Pollard Rho Finish Line: 2^8,192 steps  (left of green line beats Pollard Rho)",
        fontsize=10.3,
        fontweight="bold",
        color="#15803D",
        va="center",
        bbox=dict(boxstyle="round,pad=0.24", facecolor="#FFFFFF", edgecolor="#86EFAC", alpha=0.95),
        zorder=6,
    )

    # Tiny blue/teal hairline at x = 90 showing Earth/Desktop limit
    ax.axvline(EARTH_MAX_EXP, color="#1D4ED8", linestyle="-", linewidth=2.2, zorder=5)

    ghost = mpatches.Rectangle(
        (0.0, 0.14),
        base_costs["tot"],
        0.48,
        facecolor="#F1F5F9",
        edgecolor="#94A3B8",
        linestyle=":",
        linewidth=1.6,
        zorder=1,
    )
    ax.add_patch(ghost)
    if costs["tot"] < base_costs["tot"] - 3500:
        ax.text(
            base_costs["tot"] - 350,
            0.38,
            f"Original: 2^{base_costs['tot']:,.0f}",
            ha="right",
            va="center",
            fontsize=10.0,
            color="#64748B",
            style="italic",
            zorder=2,
        )

    left = 0.0
    for k in STAGE_KEYS:
        w = costs[k]
        if w <= 1.0:
            continue
        rect = mpatches.Rectangle(
            (left, 0.14),
            w,
            0.48,
            facecolor=STAGE_META[k]["color"],
            edgecolor="#FFFFFF",
            linewidth=1.8,
            zorder=3,
        )
        ax.add_patch(rect)
        if w >= 3400.0:
            lbl = f"{STAGE_META[k]['short']}\n{w:,.0f}"
            ax.text(
                left + w / 2.0,
                0.38,
                lbl,
                ha="center",
                va="center",
                fontsize=9.6,
                fontweight="bold",
                color=STAGE_META[k]["text"],
                zorder=5,
            )
        elif w >= 1200.0:
            ax.text(
                left + w / 2.0,
                0.38,
                f"{w:,.0f}",
                ha="center",
                va="center",
                fontsize=9.4,
                fontweight="bold",
                color=STAGE_META[k]["text"],
                zorder=5,
            )
        left += w

    pct = (1.0 - costs["tot"] / base_costs["tot"]) * 100.0
    if costs["tot"] < BENCH_RHO:
        badge_txt = f"Current Total: 2^{costs['tot']:,.0f} steps  (-{pct:.0f}%, BEATS RHO!)"
        badge_bg, badge_ec, badge_fg = "#DCFCE7", "#15803D", "#14532D"
    elif step_num == 1 and is_milestone:
        badge_txt = f"Current Total: 2^{costs['tot']:,.0f} steps  (Baseline)"
        badge_bg, badge_ec, badge_fg = "#FEF2F2", "#DC2626", "#7F1D1D"
    else:
        badge_txt = f"Current Total: 2^{costs['tot']:,.0f} steps  (-{pct:.0f}% vs Original)"
        badge_bg, badge_ec, badge_fg = "#F8FAFC", "#475569", "#0F172A"

    badge_x = min(max(left, 7500.0), 25500.0)
    ax.annotate(
        badge_txt,
        xy=(left, 0.14),
        xytext=(badge_x, -0.06),
        ha="center",
        va="top",
        fontsize=10.8,
        fontweight="bold",
        color=badge_fg,
        bbox=dict(boxstyle="round,pad=0.33", facecolor=badge_bg, edgecolor=badge_ec, linewidth=1.4),
        arrowprops=dict(arrowstyle="-|>", color=badge_ec, lw=1.6),
        zorder=7,
    )

    ax.set_xlim(0.0, x_max)
    ax.set_ylim(-0.28, 1.03)
    ax.set_yticks([])
    ax.set_xlabel("Runtime Exponent X  (Runtime = 2^X steps; blue line at X=90 marks Future Earth ceiling, X=55 is 1 yr on Desktop)", fontsize=10.0, color="#334155")
    ax.tick_params(axis="x", labelsize=10.0)
    ax.grid(axis="x", linestyle=":", alpha=0.55, color="#94A3B8", zorder=1)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_visible(False)

    draw_legend_strip(fig, y_pos=0.03)
    return fig_to_pil(fig, dpi=100)


def build_04_bars_gif(costs_list: list[dict[str, float]], out_dir: pathlib.Path, kf_dir: pathlib.Path | None) -> None:
    frames: list[Image.Image] = []
    durs: list[int] = []
    base_c = costs_list[0]
    n_tween = 7
    for i, m in enumerate(MILESTONES):
        im = render_bar_frame(costs_list[i], base_c, m["step"], m["title"], m["what_changed"], True)
        frames.append(im)
        durs.append(2400 if i in (0, len(MILESTONES) - 1) else 1600)
        if kf_dir and i in (0, len(MILESTONES) - 1):
            im.save(kf_dir / f"04-bar-step{i+1}.png")
        if i + 1 < len(MILESTONES):
            nxt = MILESTONES[i + 1]
            c0, c1 = costs_list[i], costs_list[i + 1]
            for j in range(1, n_tween + 1):
                t = ease_in_out(j / (n_tween + 1))
                interp = {k: c0[k] + t * (c1[k] - c0[k]) for k in STAGE_KEYS}
                interp["tot"] = sum(interp[k] for k in STAGE_KEYS)
                frames.append(render_bar_frame(interp, base_c, nxt["step"], nxt["title"], nxt["what_changed"], False))
                durs.append(85)
    p = out_dir / "04-shrinking-1d-bars.gif"
    save_gif(frames, durs, p)
    print(f"WROTE {p.name} ({len(frames)} frames, {p.stat().st_size} bytes)")


# ---------------------------------------------------------------------------
# Visual 05 (GIF) & 07 (Static Comic): 2D Area-Scaled Flowchart (Fixed Stage 3)
# ---------------------------------------------------------------------------
def draw_2d_flowchart_axes(
    ax: plt.Axes,
    costs: dict[str, float],
    base_costs: dict[str, float],
    compact: bool = False,
) -> None:
    ax.set_xlim(0.0, 100.0)
    ax.set_ylim(0.0, 52.0 if not compact else 56.0)
    ax.axis("off")

    max_exp = 16000.0
    max_side = 15.0 if not compact else 14.5
    cy = 28.0 if not compact else 29.0
    xs = [12.0, 29.0, 46.5, 64.5, 83.5]

    ax.plot([3.5, 95.5], [cy, cy], color="#94A3B8", lw=2.0 if not compact else 1.5, zorder=1)
    if not compact:
        ax.text(
            2.2,
            cy,
            "Input\nKey",
            ha="center",
            va="center",
            fontsize=9.5,
            fontweight="bold",
            color="#334155",
            bbox=dict(boxstyle="round,pad=0.3", facecolor="#F1F5F9", edgecolor="#64748B"),
            zorder=4,
        )
        ax.text(
            97.3,
            cy,
            "Secret\nx",
            ha="center",
            va="center",
            fontsize=9.5,
            fontweight="bold",
            color="#14532D",
            bbox=dict(boxstyle="round,pad=0.3", facecolor="#DCFCE7", edgecolor="#15803D"),
            zorder=4,
        )

    for idx, k in enumerate(STAGE_KEYS):
        cx = xs[idx]
        val = max(0.0, costs[k])
        bval = max(0.0, base_costs[k])

        if idx > 0:
            ax.annotate(
                "",
                xy=(cx - max_side * 0.52, cy),
                xytext=(xs[idx - 1] + max_side * 0.52, cy),
                arrowprops=dict(arrowstyle="-|>", color="#475569", lw=1.8 if not compact else 1.3, mutation_scale=13 if not compact else 10),
                zorder=2,
            )

        if bval > 1.0:
            bs = max(2.2, max_side * math.sqrt(bval / max_exp))
            ghost = mpatches.Rectangle(
                (cx - bs / 2.0, cy - bs / 2.0),
                bs,
                bs,
                facecolor="none",
                edgecolor="#CBD5E1",
                linestyle="--",
                linewidth=1.4,
                zorder=2,
            )
            ax.add_patch(ghost)

        if val <= 5.0:
            ds = 5.4 if not compact else 5.0
            dead = mpatches.Rectangle(
                (cx - ds / 2.0, cy - ds / 2.0),
                ds,
                ds,
                facecolor="#F8FAFC",
                edgecolor="#94A3B8",
                linestyle=":",
                linewidth=1.8,
                zorder=3,
            )
            ax.add_patch(dead)
            ax.text(
                cx,
                cy,
                "REMOVED\n(0)",
                ha="center",
                va="center",
                fontsize=8.2 if not compact else 7.2,
                fontweight="bold",
                color="#64748B",
                zorder=5,
            )
        else:
            side = max(2.2, max_side * math.sqrt(val / max_exp))
            sq = mpatches.FancyBboxPatch(
                (cx - side / 2.0, cy - side / 2.0),
                side,
                side,
                boxstyle="round,pad=0.0,rounding_size=0.6",
                facecolor=STAGE_META[k]["color"],
                edgecolor="#1E293B",
                linewidth=1.2,
                zorder=3,
            )
            ax.add_patch(sq)
            if side >= 5.6:
                ax.text(
                    cx,
                    cy,
                    f"{val:,.0f}",
                    ha="center",
                    va="center",
                    fontsize=10.5 if not compact else 8.8,
                    fontweight="bold",
                    color=STAGE_META[k]["text"],
                    zorder=5,
                )

        top_y = cy + max_side / 2.0 + (3.2 if not compact else 3.8)
        bot_y = cy - max_side / 2.0 - (3.0 if not compact else 3.8)
        ax.text(
            cx,
            top_y,
            f"{idx + 1}. {STAGE_META[k]['short']}",
            ha="center",
            va="bottom",
            fontsize=9.6 if not compact else 8.2,
            fontweight="bold",
            color="#0F172A",
        )
        val_lbl = "0 (deleted)" if val <= 5.0 else f"2^{val:,.0f}"
        ax.text(
            cx,
            bot_y,
            val_lbl,
            ha="center",
            va="top",
            fontsize=9.4 if not compact else 8.0,
            fontweight="bold" if val > 5.0 else "normal",
            color="#0F172A" if val > 5.0 else "#64748B",
        )

    tot = costs["tot"]
    beats = tot < BENCH_RHO
    bar_bg = "#DCFCE7" if beats else "#F8FAFC"
    bar_ec = "#15803D" if beats else "#94A3B8"
    bar_fg = "#14532D" if beats else "#1E293B"
    pct = (1.0 - tot / base_costs["tot"]) * 100.0
    status = f"BEATS RHO (2^{BENCH_RHO:,})!" if beats else f"Pollard Rho: 2^{BENCH_RHO:,}"
    earth_note = " | Future Earth (2^90) = 1.1-unit dot, Desktop (2^55) = 0.9-unit speck" if not compact else ""
    summary = f"Total Area = 2^{tot:,.0f} (-{pct:.0f}%)  |  {status}{earth_note}"
    ax.text(
        50.0,
        4.2 if not compact else 4.8,
        summary,
        ha="center",
        va="center",
        fontsize=9.8 if not compact else 8.6,
        fontweight="bold",
        color=bar_fg,
        bbox=dict(boxstyle="round,pad=0.36", facecolor=bar_bg, edgecolor=bar_ec, linewidth=1.3),
    )


def build_05_flowchart_gif(costs_list: list[dict[str, float]], out_dir: pathlib.Path, kf_dir: pathlib.Path | None) -> None:
    frames: list[Image.Image] = []
    durs: list[int] = []
    base_c = costs_list[0]
    n_tween = 7

    def render_one(c: dict[str, float], step_num: int, title: str, what_changed: str) -> Image.Image:
        fig = plt.figure(figsize=(12.0, 6.5), facecolor="#FFFFFF")
        pill_col = "#15803D" if c["tot"] < BENCH_RHO else "#1E293B"
        fig.text(
            0.04,
            0.925,
            f"STEP {step_num} OF {len(MILESTONES)}",
            fontsize=11.0,
            fontweight="bold",
            color="#FFFFFF",
            bbox=dict(boxstyle="round,pad=0.32", facecolor=pill_col, edgecolor="none"),
        )
        fig.text(0.16, 0.925, title, fontsize=14.8, fontweight="bold", color="#0F172A", va="center")
        fig.text(
            0.04,
            0.855,
            what_changed,
            fontsize=11.2,
            fontweight="bold" if c["tot"] < BENCH_RHO else "normal",
            color="#15803D" if c["tot"] < BENCH_RHO else "#334155",
        )
        fig.text(
            0.04,
            0.795,
            "16,384-bit curve: Each square's 2D AREA equals its runtime exponent X (Runtime = 2^X). Dashed outlines show Original Step 1 sizes.",
            fontsize=9.9,
            color="#475569",
        )
        ax = fig.add_axes([0.02, 0.04, 0.96, 0.72])
        draw_2d_flowchart_axes(ax, c, base_c, compact=False)
        return fig_to_pil(fig, dpi=100)

    for i, m in enumerate(MILESTONES):
        im = render_one(costs_list[i], m["step"], m["title"], m["what_changed"])
        frames.append(im)
        durs.append(2400 if i in (0, len(MILESTONES) - 1) else 1600)
        if kf_dir and i in (0, len(MILESTONES) - 1):
            im.save(kf_dir / f"05-flow-step{i+1}.png")
        if i + 1 < len(MILESTONES):
            nxt = MILESTONES[i + 1]
            c0, c1 = costs_list[i], costs_list[i + 1]
            for j in range(1, n_tween + 1):
                t = ease_in_out(j / (n_tween + 1))
                interp = {k: c0[k] + t * (c1[k] - c0[k]) for k in STAGE_KEYS}
                interp["tot"] = sum(interp[k] for k in STAGE_KEYS)
                frames.append(render_one(interp, nxt["step"], nxt["title"], nxt["what_changed"]))
                durs.append(85)

    p = out_dir / "05-shrinking-2d-flowchart.gif"
    save_gif(frames, durs, p)
    print(f"WROTE {p.name} ({len(frames)} frames, {p.stat().st_size} bytes)")


# ---------------------------------------------------------------------------
# Visual 06: Static Stacked 1D Bars (Fixed Right Margin + Earth/Desktop Line)
# ---------------------------------------------------------------------------
def build_06_static_bars(costs_list: list[dict[str, float]], out_dir: pathlib.Path) -> None:
    fig = plt.figure(figsize=(14.0, 8.8), facecolor="#FFFFFF")
    ax = fig.add_axes([0.22, 0.18, 0.75, 0.62])

    fig.suptitle(
        "Shrinking the ECDLP Algorithm: Stacked Log-Cost Bars (16,384-Bit Curve)",
        fontsize=15.0,
        fontweight="bold",
        y=0.955,
        color="#0F172A",
    )
    fig.text(
        0.5,
        0.895,
        "Bar length = exponent X where Runtime = 2^X steps.  Notice: Desktop PC (2^55) & Future Earth (2^90) sit inside the blue hairline at X = 0!",
        ha="center",
        fontsize=10.5,
        color="#475569",
    )

    x_max = max(43500.0, costs_list[0]["tot"] * 1.32)
    n_rows = len(MILESTONES)
    ax.axvspan(0.0, BENCH_RHO, color="#DCFCE7", alpha=0.60, zorder=0)
    ax.axvline(BENCH_RHO, color="#15803D", linestyle="--", linewidth=2.2, zorder=4)
    ax.axvline(EARTH_MAX_EXP, color="#1D4ED8", linestyle="-", linewidth=2.4, zorder=5)
    ax.text(
        BENCH_RHO + 450.0,
        n_rows - 0.12,
        "Pollard Rho = 2^8,192 steps  (left of green line beats Pollard Rho)",
        fontsize=10.0,
        fontweight="bold",
        color="#15803D",
        va="center",
        bbox=dict(boxstyle="round,pad=0.24", facecolor="#FFFFFF", edgecolor="#86EFAC", alpha=0.96),
        zorder=6,
    )

    base_tot = costs_list[0]["tot"]
    for i, (m, c) in enumerate(zip(MILESTONES, costs_list)):
        y = n_rows - 1 - i
        left = 0.0
        for k in STAGE_KEYS:
            w = c[k]
            if w <= 1.0:
                continue
            rect = mpatches.Rectangle(
                (left, y - 0.30),
                w,
                0.60,
                facecolor=STAGE_META[k]["color"],
                edgecolor="#FFFFFF",
                linewidth=1.4,
                zorder=2,
            )
            ax.add_patch(rect)
            if w >= 2200.0:
                ax.text(
                    left + w / 2.0,
                    y,
                    f"{w:,.0f}",
                    ha="center",
                    va="center",
                    fontsize=9.3,
                    fontweight="bold",
                    color=STAGE_META[k]["text"],
                    zorder=5,
                )
            left += w

        pct = (1.0 - c["tot"] / base_tot) * 100.0
        if i == 0:
            lbl = f"2^{c['tot']:,.0f} steps (Baseline)"
            col = "#1E293B"
        elif c["tot"] < BENCH_RHO:
            lbl = f"2^{c['tot']:,.0f}  (-{pct:.0f}%, beats Rho!)"
            col = "#14532D"
        else:
            lbl = f"2^{c['tot']:,.0f}  (-{pct:.0f}%)"
            col = "#1E293B"

        ax.text(
            left + 480.0,
            y,
            lbl,
            ha="left",
            va="center",
            fontsize=10.2,
            fontweight="bold" if (i == 0 or c["tot"] < BENCH_RHO) else "normal",
            color=col,
            bbox=dict(boxstyle="round,pad=0.16", facecolor="#FFFFFF", edgecolor="none", alpha=0.92),
            zorder=6,
        )

    ax.set_yticks([n_rows - 1 - i for i in range(n_rows)])
    ax.set_yticklabels([m["short_title"] for m in MILESTONES], fontsize=10.8, fontweight="bold", color="#0F172A")
    ax.set_xlim(0.0, x_max)
    ax.set_ylim(-0.62, n_rows + 0.28)
    ax.set_xlabel("Runtime Exponent X  (Runtime = 2^X steps; blue hairline at left edge = Future Earth 2^90 & Desktop 2^55)", fontsize=10.4, color="#334155")
    ax.tick_params(axis="x", labelsize=10.0)
    ax.grid(axis="x", linestyle=":", alpha=0.5, color="#94A3B8", zorder=1)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    draw_legend_strip(fig, y_pos=0.025)
    for ext in ("svg", "png"):
        p = out_dir / f"06-static-1d-bars.{ext}"
        fig.savefig(p, format=ext, dpi=160, facecolor="#FFFFFF")
        print(f"WROTE {p.name} ({p.stat().st_size} bytes)")
    plt.close(fig)


# ---------------------------------------------------------------------------
# Visual 07: Static 4-Frame Flowchart Comic Strip (Fixed Stage 3 & Labels)
# ---------------------------------------------------------------------------
def build_07_flowchart_comic(costs_list: list[dict[str, float]], out_dir: pathlib.Path) -> None:
    n_m = len(MILESTONES)
    chosen = [0, min(2, n_m - 1), max(0, n_m - 2), n_m - 1]
    fig, axes = plt.subplots(2, 2, figsize=(15.5, 9.6), facecolor="#FFFFFF")
    fig.subplots_adjust(left=0.025, right=0.975, top=0.845, bottom=0.04, wspace=0.08, hspace=0.22)

    fig.suptitle(
        "Four-Frame Flowchart Comic Strip: Watch Each Algorithm Box Shrink & Disappear",
        fontsize=15.5,
        fontweight="bold",
        y=0.955,
        color="#0F172A",
    )
    fig.text(
        0.5,
        0.905,
        "16,384-bit curve (Pollard Rho = 2^8,192). Every square's 2D AREA equals its runtime exponent X. Dashed outlines = Original Step 1 sizes.",
        ha="center",
        fontsize=10.8,
        color="#475569",
    )

    base_tot = costs_list[0]["tot"]
    frame_titles = []
    for k_i, idx in enumerate(chosen, start=1):
        tot = costs_list[idx]["tot"]
        pct = (1.0 - tot / base_tot) * 100.0
        tag = "BEATS RHO!" if tot < BENCH_RHO else (f"-{pct:.0f}%" if idx > 0 else "Baseline")
        frame_titles.append(f"Frame {k_i}: {MILESTONES[idx]['short_title']}  ->  2^{tot:,.0f} steps ({tag})")

    for ax, idx, ftitle in zip(axes.flat, chosen, frame_titles):
        beats = costs_list[idx]["tot"] < BENCH_RHO
        ax.set_title(ftitle, fontsize=11.5, fontweight="bold", color="#14532D" if beats else "#0F172A", pad=6)
        draw_2d_flowchart_axes(ax, costs_list[idx], costs_list[0], compact=True)
        border = mpatches.FancyBboxPatch(
            (0.6, 0.6),
            98.8,
            54.8,
            boxstyle="round,pad=0.0,rounding_size=1.8",
            facecolor="none",
            edgecolor="#86EFAC" if beats else "#CBD5E1",
            linewidth=2.0 if beats else 1.2,
            zorder=0,
        )
        ax.add_patch(border)

    for ext in ("svg", "png"):
        p = out_dir / f"07-static-flowchart-comic.{ext}"
        fig.savefig(p, format=ext, dpi=160, facecolor="#FFFFFF")
        print(f"WROTE {p.name} ({p.stat().st_size} bytes)")
    plt.close(fig)


# ---------------------------------------------------------------------------
# Visual 08: Shrinking Treemap Squares + True-Scale Future Earth & Desktop Specks!
# ---------------------------------------------------------------------------
def layout_treemap_in_square(
    x0: float, y0: float, side: float, costs: dict[str, float]
) -> list[tuple[str, float, float, float, float, float]]:
    items = [(k, costs[k]) for k in STAGE_KEYS if costs[k] > 1.0]
    items.sort(key=lambda kv: -kv[1])
    rects: list[tuple[str, float, float, float, float, float]] = []

    def split(x: float, y: float, w: float, h: float, grp: list[tuple[str, float]]) -> None:
        if len(grp) == 1:
            rects.append((grp[0][0], x, y, w, h, grp[0][1]))
            return
        tot = sum(v for _, v in grp)
        acc = 0.0
        cut = 1
        for i, (_, v) in enumerate(grp[:-1], start=1):
            acc += v
            cut = i
            if acc >= tot * 0.42:
                break
        left_g, right_g = grp[:cut], grp[cut:]
        frac = sum(v for _, v in left_g) / tot
        if w >= h:
            w1 = w * frac
            split(x, y, w1, h, left_g)
            split(x + w1, y, w - w1, h, right_g)
        else:
            h1 = h * frac
            split(x, y + (h - h1), w, h1, left_g)
            split(x, y, w, h - h1, right_g)

    split(x0, y0, side, side, items)
    return rects


def build_08_treemap_squares(costs_list: list[dict[str, float]], out_dir: pathlib.Path) -> None:
    fig = plt.figure(figsize=(16.0, 7.0), facecolor="#FFFFFF")
    ax = fig.add_axes([0.015, 0.14, 0.97, 0.68])
    ax.set_xlim(0.0, 100.0)
    ax.set_ylim(0.0, 38.0)
    ax.axis("off")

    fig.suptitle(
        "Shrinking Area Treemaps: Our Golfed Algorithm vs Pollard Rho vs Future Earth & Desktop PC",
        fontsize=14.8,
        fontweight="bold",
        y=0.955,
        color="#0F172A",
    )
    fig.text(
        0.5,
        0.89,
        "16,384-bit curve: Every square's 2D AREA equals its runtime exponent X (Runtime = 2^X). Look at the tiny true-scale Earth & Desktop specks on the far right!",
        ha="center",
        fontsize=10.3,
        color="#475569",
    )

    max_tot = costs_list[0]["tot"]
    max_side = 21.8
    base_y = 6.8

    n_m = len(MILESTONES)
    pick = [0, 1, 2, max(0, n_m - 2), n_m - 1]
    entries: list[tuple[str, float, str, dict[str, float] | None]] = [
        (MILESTONES[i]["short_title"].replace(" (", "\n("), costs_list[i]["tot"], "alg", costs_list[i])
        for i in pick
    ] + [
        ("Target:\nPollard Rho", float(BENCH_RHO), "rho", None),
        ("Future Earth\n(2^90) &\nDesktop (2^55)", EARTH_MAX_EXP, "earth", None),
    ]

    sides = [max(max_side * math.sqrt(tot / max_tot), 1.15) for _, tot, _, _ in entries]
    # Reserve horizontal width for the Earth/Desktop callout column on the far right
    slot_widths = [s for s in sides[:-1]] + [8.2]
    gap = 2.05
    total_w = sum(slot_widths) + gap * (len(slot_widths) - 1)
    x_cur = (100.0 - total_w) / 2.0

    for idx, ((label, tot, kind, cdict), side, sw) in enumerate(zip(entries, sides, slot_widths)):
        if kind == "alg" and cdict is not None:
            rects = layout_treemap_in_square(x_cur, base_y, side, cdict)
            for k, rx, ry, rw, rh, val in rects:
                patch = mpatches.Rectangle(
                    (rx, ry), rw, rh, facecolor=STAGE_META[k]["color"], edgecolor="#FFFFFF", linewidth=1.2, zorder=2
                )
                ax.add_patch(patch)
                if rw >= 4.0 and rh >= 3.3:
                    txt = f"{STAGE_META[k]['short']}\n{val:,.0f}" if (rw >= 6.4 and rh >= 5.0) else f"{val:,.0f}"
                    ax.text(
                        rx + rw / 2.0,
                        ry + rh / 2.0,
                        txt,
                        ha="center",
                        va="center",
                        fontsize=8.1 if (rw >= 6.4 and rh >= 5.0) else 7.6,
                        fontweight="bold",
                        color=STAGE_META[k]["text"],
                        zorder=4,
                    )
            ax.add_patch(
                mpatches.Rectangle(
                    (x_cur, base_y),
                    side,
                    side,
                    facecolor="none",
                    edgecolor="#15803D" if tot < BENCH_RHO else "#0F172A",
                    linewidth=2.2 if tot < BENCH_RHO else 1.5,
                    zorder=5,
                )
            )
            cx = x_cur + side / 2.0
            ax.text(cx, base_y + side + 1.2, f"2^{tot:,.0f}", ha="center", va="bottom", fontsize=10.3, fontweight="bold", color="#14532D" if tot < BENCH_RHO else "#0F172A")
            ax.text(cx, base_y - 1.3, label, ha="center", va="top", fontsize=9.4, fontweight="bold", color="#1E293B")
        elif kind == "rho":
            ax.add_patch(
                mpatches.Rectangle(
                    (x_cur, base_y), side, side, facecolor="#DCFCE7", edgecolor="#15803D", linestyle="--", linewidth=2.3, zorder=3
                )
            )
            cx = x_cur + side / 2.0
            ax.text(cx, base_y + side / 2.0, f"Pollard\nRho\n2^{BENCH_RHO:,}", ha="center", va="center", fontsize=9.8, fontweight="bold", color="#14532D", zorder=5)
            ax.text(cx, base_y + side + 1.2, f"2^{BENCH_RHO:,}", ha="center", va="bottom", fontsize=10.3, fontweight="bold", color="#14532D")
            ax.text(cx, base_y - 1.3, label, ha="center", va="top", fontsize=9.4, fontweight="bold", color="#14532D")
        else:
            # True-scale speck squares for Future Earth (2^90) and Desktop PC (2^55)!
            earth_s = max_side * math.sqrt(EARTH_MAX_EXP / max_tot)  # ~1.15 units!
            pc_s = max_side * math.sqrt(DESKTOP_YR_EXP / max_tot)    # ~0.90 units!
            ex = x_cur + 1.4
            px = ex + earth_s + 1.6
            ax.add_patch(mpatches.Rectangle((ex, base_y), earth_s, earth_s, facecolor="#0D9488", edgecolor="#0F172A", lw=1.0, zorder=4))
            ax.add_patch(mpatches.Rectangle((px, base_y), pc_s, pc_s, facecolor="#1D4ED8", edgecolor="#0F172A", lw=1.0, zorder=4))
            cx = x_cur + sw / 2.0
            ax.annotate(
                "True-scale specks!\nTeal = Future Earth (2^90)\nBlue = Desktop 1yr (2^55)",
                xy=(ex + earth_s / 2.0, base_y + earth_s + 0.35),
                xytext=(99.0, base_y + 17.2),
                ha="right",
                va="bottom",
                fontsize=8.4,
                fontweight="bold",
                color="#0F172A",
                bbox=dict(boxstyle="round,pad=0.32", facecolor="#F8FAFC", edgecolor="#0D9488", lw=1.3),
                arrowprops=dict(arrowstyle="-|>", color="#0D9488", lw=1.5),
                zorder=6,
            )
            ax.text(cx, base_y - 1.3, "True Scale:\nEarth & PC", ha="center", va="top", fontsize=9.3, fontweight="bold", color="#1E40AF")

        if idx < 4:
            ax.annotate(
                "",
                xy=(x_cur + sw + gap - 0.25, base_y + 3.8),
                xytext=(x_cur + sw + 0.25, base_y + 3.8),
                arrowprops=dict(arrowstyle="-|>", color="#64748B", lw=1.5),
                zorder=4,
            )
        elif idx == 4:
            ax.text(x_cur + sw + gap / 2.0, base_y + 4.3, "vs", ha="center", va="center", fontsize=9.8, fontweight="bold", color="#15803D")

        x_cur += sw + gap

    draw_legend_strip(fig, y_pos=0.03)
    for ext in ("svg", "png"):
        p = out_dir / f"08-static-treemap-squares.{ext}"
        fig.savefig(p, format=ext, dpi=160, facecolor="#FFFFFF")
        print(f"WROTE {p.name} ({p.stat().st_size} bytes)")
    plt.close(fig)


# ---------------------------------------------------------------------------
# Visual 09: Zero-Dependency Interactive Explorer with 3-Scale Reality Cards
# ---------------------------------------------------------------------------
def build_09_interactive_html(crossovers: dict[str, int], out_dir: pathlib.Path) -> None:
    final_xo = crossovers[MILESTONES[-1]["id"]]
    key_sizes = sorted(set([64, 256, 2048, final_xo, 16384, 65536]))
    data_by_n = {}
    for n in key_sizes:
        data_by_n[str(n)] = [
            {
                "id": m["id"],
                "step": m["step"],
                "title": m["title"],
                "subtitle": m["subtitle"],
                "xover": crossovers[m["id"]],
                "costs": {k: round(v, 1) for k, v in optimal_cost(n, m).items()},
            }
            for m in MILESTONES
        ]

    payload = json.dumps(
        {
            "keySizes": key_sizes,
            "stageKeys": list(STAGE_KEYS),
            "stageMeta": STAGE_META,
            "dataByN": data_by_n,
        },
        indent=2,
    )

    html = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>ECDLP Algorithm Golf: Interactive 3-Scale &amp; Flowchart Explorer</title>
<style>
  * {{ box-sizing: border-box; }}
  body {{
    margin: 0;
    padding: 20px 26px 30px;
    font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, Helvetica, Arial, sans-serif;
    background: #FFFFFF;
    color: #0F172A;
  }}
  .wrap {{
    max-width: 1180px;
    margin: 0 auto;
    background: #FFFFFF;
    border: 1px solid #CBD5E1;
    border-radius: 14px;
    padding: 20px 26px 24px;
  }}
  h1 {{ margin: 0 0 5px; font-size: 23px; }}
  .sub {{ margin: 0 0 14px; color: #475569; font-size: 13.5px; line-height: 1.45; }}
  .controls {{
    display: flex;
    flex-wrap: wrap;
    gap: 16px;
    align-items: center;
    background: #F1F5F9;
    border: 1px solid #CBD5E1;
    border-radius: 10px;
    padding: 12px 16px;
    margin-bottom: 14px;
  }}
  .ctrl-group {{ display: flex; align-items: center; gap: 10px; }}
  .ctrl-group label {{ font-weight: 700; font-size: 13px; color: #1E293B; }}
  button {{
    background: #0F172A;
    color: #FFFFFF;
    border: none;
    border-radius: 8px;
    padding: 8px 15px;
    font-weight: 700;
    font-size: 13px;
    cursor: pointer;
  }}
  button:hover {{ background: #334155; }}
  input[type="range"] {{ width: 210px; accent-color: #0072B2; }}
  select {{
    padding: 6px 10px;
    border-radius: 6px;
    border: 1px solid #94A3B8;
    background: #FFFFFF;
    font-size: 13px;
    font-weight: 600;
  }}
  .scale-grid {{
    display: grid;
    grid-template-columns: repeat(3, 1fr);
    gap: 12px;
    margin-bottom: 14px;
  }}
  .scale-card {{
    border-radius: 10px;
    padding: 10px 14px;
    border: 1px solid #CBD5E1;
    background: #F8FAFC;
  }}
  .scale-card.pc {{ border-left: 5px solid #1D4ED8; background: #EFF6FF; }}
  .scale-card.earth {{ border-left: 5px solid #0D9488; background: #F0FDFA; }}
  .scale-card.gal {{ border-left: 5px solid #9D174D; background: #FDF2F8; }}
  .sc-head {{ font-size: 11.5px; font-weight: 800; text-transform: uppercase; letter-spacing: 0.03em; color: #334155; }}
  .sc-val {{ font-size: 15px; font-weight: 800; margin: 3px 0 2px; color: #0F172A; }}
  .sc-note {{ font-size: 12px; color: #475569; line-height: 1.35; }}
  .headline-box {{
    display: flex;
    justify-content: space-between;
    align-items: center;
    flex-wrap: wrap;
    gap: 10px;
    border-left: 5px solid #0072B2;
    background: #F8FAFC;
    padding: 10px 15px;
    border-radius: 8px;
    margin-bottom: 12px;
  }}
  .headline-box.beats {{ border-left-color: #15803D; background: #F0FDF4; }}
  .step-title {{ font-size: 17px; font-weight: 800; }}
  .step-desc {{ font-size: 13px; color: #334155; margin-top: 2px; }}
  .kpi {{
    font-size: 15px;
    font-weight: 800;
    padding: 7px 13px;
    border-radius: 8px;
    background: #FFFFFF;
    border: 1px solid #CBD5E1;
  }}
  .kpi.beats {{ color: #14532D; border-color: #86EFAC; background: #DCFCE7; }}
  .section-lbl {{
    font-size: 12.5px;
    font-weight: 700;
    text-transform: uppercase;
    letter-spacing: 0.04em;
    color: #475569;
    margin: 12px 0 5px;
  }}
  svg {{
    width: 100%;
    height: auto;
    display: block;
    background: #FFFFFF;
    border: 1px solid #E2E8F0;
    border-radius: 10px;
  }}
  .legend {{
    display: flex;
    flex-wrap: wrap;
    gap: 14px;
    margin-top: 12px;
    padding-top: 10px;
    border-top: 1px solid #E2E8F0;
    font-size: 12.5px;
  }}
  .leg-item {{ display: flex; align-items: center; gap: 6px; font-weight: 600; }}
  .swatch {{ width: 14px; height: 14px; border-radius: 3px; border: 1px solid #1E293B; }}
</style>
</head>
<body>
<div class="wrap">
  <h1>ECDLP Algorithm Golf: 3-Scale &amp; Flowchart Shrinkage Explorer</h1>
  <p class="sub" style="margin-bottom:6px;">
    Released by <strong>Cypher Stack in collaboration with Freeman Slaughter</strong> (Joshua Babb, Brandon Goodell, Rigo Salazar, Freeman Slaughter, and Luke Szramowski).
  </p>
  <p class="sub">
    Runtime equals <strong>2<sup>X</sup> steps</strong>. Drag the milestone slider (or press Play) and switch key sizes to compare this algorithm against a <strong>Desktop PC</strong>, a <strong>Future Earth Supercomputer</strong>, and <strong>Genuinely Galactic Algorithms</strong>.
  </p>

  <div class="controls">
    <button id="playBtn" type="button">Play Animation</button>
    <div class="ctrl-group">
      <label for="stepSlider">Golf Milestone:</label>
      <input id="stepSlider" type="range" min="0" max="{len(MILESTONES) - 1}" step="1" value="{len(MILESTONES) - 1}">
      <span id="stepBadge" style="font-weight:800;font-size:13px;">Step {len(MILESTONES)} / {len(MILESTONES)}</span>
    </div>
    <div class="ctrl-group">
      <label for="keySelect">Curve Key Size:</label>
      <select id="keySelect">
        <option value="64">64 bits (Desktop Toy Curve, Rho = 2^32 = 0.1s!)</option>
        <option value="256">256 bits (TLS / Bitcoin, Rho = 2^128)</option>
        <option value="2048">2,048 bits (Rho = 2^1,024)</option>
        <option value="{final_xo}">{final_xo:,} bits ({final_xo // 8:,}-byte Paper 14 Crossover)</option>
        <option value="16384" selected>16,384 bits (2 KB key, Rho = 2^8,192)</option>
        <option value="65536">65,536 bits (8 KB key, Rho = 2^32,768)</option>
      </select>
    </div>
  </div>

  <div class="scale-grid">
    <div class="scale-card gal">
      <div class="sc-head">1. vs Genuinely Galactic Algorithms</div>
      <div id="galVal" class="sc-val"></div>
      <div id="galNote" class="sc-note"></div>
    </div>
    <div class="scale-card earth">
      <div class="sc-head">2. vs Future Earth Computer (~2^90 ops)</div>
      <div id="earthVal" class="sc-val"></div>
      <div id="earthNote" class="sc-note"></div>
    </div>
    <div class="scale-card pc">
      <div class="sc-head">3. vs Desktop PC Today (~2^55 ops/yr)</div>
      <div id="pcVal" class="sc-val"></div>
      <div id="pcNote" class="sc-note"></div>
    </div>
  </div>

  <div id="headlineBox" class="headline-box">
    <div>
      <div id="stepTitle" class="step-title"></div>
      <div id="stepDesc" class="step-desc"></div>
    </div>
    <div id="kpiBox" class="kpi"></div>
  </div>

  <div class="section-lbl">1. Proportional 2D Flowchart (each square area = exponent X; dashed outline = Original Step 1)</div>
  <svg id="flowSvg" viewBox="0 0 1100 250"></svg>

  <div class="section-lbl">2. Stacked 1D Color Bar on Shared Runtime Exponent Scale (left of green line beats Pollard Rho)</div>
  <svg id="barSvg" viewBox="0 0 1100 120"></svg>

  <div id="legend" class="legend"></div>
</div>

<script>
const MODEL = {payload};
const NS = "http://www.w3.org/2000/svg";

function el(tag, attrs, text) {{
  const node = document.createElementNS(NS, tag);
  for (const [k, v] of Object.entries(attrs || {{}})) node.setAttribute(k, String(v));
  if (text !== undefined) node.textContent = text;
  return node;
}}

const legendDiv = document.getElementById("legend");
MODEL.stageKeys.forEach(k => {{
  const m = MODEL.stageMeta[k];
  const d = document.createElement("div");
  d.className = "leg-item";
  d.innerHTML = `<span class="swatch" style="background:${{m.color}}"></span><span>${{m.name}}</span>`;
  legendDiv.appendChild(d);
}});

const slider = document.getElementById("stepSlider");
const keySel = document.getElementById("keySelect");
const playBtn = document.getElementById("playBtn");
let timer = null;

function fmt(x) {{ return Math.round(x).toLocaleString("en-US"); }}

function render() {{
  const nKey = keySel.value;
  const n = Number(nKey);
  const rho = n / 2;
  const idx = Number(slider.value);
  const list = MODEL.dataByN[nKey];
  const base = list[0].costs;
  const cur = list[idx];
  const c = cur.costs;
  const beats = c.tot < rho;
  const pct = Math.round((1 - c.tot / base.tot) * 100);

  // Update 3-Scale Reality Cards
  const kbStr = cur.xover < 12000 ? `${{Math.round(cur.xover / 8)}} bytes (1 packet!)` : `${{(cur.xover / 8192).toFixed(1)}} KB`;
  document.getElementById("galVal").textContent = `Input crossover: ${{fmt(cur.xover)}} bits (${{kbStr}})`;
  document.getElementById("galNote").textContent =
    `Escaped Galactic input size (Matrix Mult > 10^45 bits, Harvey-vdH = 2^(10^38) bits), yet runtime at crossover (2^${{fmt(cur.xover/2)}}) stays galactic.`;

  const gapEarth = Math.round(c.tot - 90);
  document.getElementById("earthVal").textContent = `2^${{fmt(gapEarth)}}x above Earth ceiling`;
  document.getElementById("earthNote").textContent =
    `At ${{fmt(n)}}-bit keys this step takes 2^${{fmt(c.tot)}} ops vs ~2^90 planet-scale limit (needs a ~10^${{Math.round(gapEarth * 0.30103)}}x future speedup).`;

  const gapPcYrs = Math.round(c.tot - 55);
  const uniLog10 = Math.round(gapPcYrs * 0.30103 - 10.14);
  document.getElementById("pcVal").textContent = `~10^${{fmt(uniLog10)}} universe lifetimes on a PC`;
  document.getElementById("pcNote").textContent =
    n === 64
      ? `Laughable ATM: your PC runs 64-bit Pollard Rho in 0.1 sec (2^32), while this step needs 2^${{fmt(c.tot)}} ops!`
      : `Laughable ATM: 1 desktop year is ~2^55 ops, leaving a gap of ${{fmt(gapPcYrs)}} powers of 2.`;

  document.getElementById("stepBadge").textContent = `Step ${{idx + 1}} / ${{list.length}}`;
  document.getElementById("stepTitle").textContent = cur.title;
  document.getElementById("stepDesc").textContent = cur.subtitle;
  const hb = document.getElementById("headlineBox");
  hb.className = beats ? "headline-box beats" : "headline-box";
  const kb = document.getElementById("kpiBox");
  kb.className = beats ? "kpi beats" : "kpi";
  kb.textContent = beats
    ? `Total: 2^${{fmt(c.tot)}} (-${{pct}}%, BEATS Rho 2^${{fmt(rho)}}!)`
    : `Total: 2^${{fmt(c.tot)}} (${{idx === 0 ? "Baseline" : "-" + pct + "%"}} | Rho: 2^${{fmt(rho)}})`;

  // --- 2D Flowchart ---
  const fsvg = document.getElementById("flowSvg");
  fsvg.innerHTML = "";
  const maxComp = Math.max(...MODEL.stageKeys.map(k => base[k]), 1);
  const maxSide = 132;
  const cy = 128;
  const xs = [170, 355, 540, 725, 910];

  fsvg.appendChild(el("line", {{ x1: 72, y1: cy, x2: 1018, y2: cy, stroke: "#94A3B8", "stroke-width": 2.4 }}));
  fsvg.appendChild(el("rect", {{ x: 14, y: cy - 24, width: 64, height: 48, rx: 8, fill: "#F1F5F9", stroke: "#475569", "stroke-width": 1.5 }}));
  fsvg.appendChild(el("text", {{ x: 46, y: cy + 5, "text-anchor": "middle", "font-size": 12, "font-weight": 700, fill: "#1E293B" }}, "Input"));
  fsvg.appendChild(el("rect", {{ x: 1016, y: cy - 24, width: 70, height: 48, rx: 8, fill: "#DCFCE7", stroke: "#15803D", "stroke-width": 1.5 }}));
  fsvg.appendChild(el("text", {{ x: 1051, y: cy + 5, "text-anchor": "middle", "font-size": 12, "font-weight": 700, fill: "#14532D" }}, "Key x"));

  MODEL.stageKeys.forEach((k, i) => {{
    const cx = xs[i];
    const m = MODEL.stageMeta[k];
    const bv = base[k];
    const v = c[k];
    if (bv > 1) {{
      const bs = Math.max(20, maxSide * Math.sqrt(bv / maxComp));
      fsvg.appendChild(el("rect", {{
        x: cx - bs / 2, y: cy - bs / 2, width: bs, height: bs,
        fill: "none", stroke: "#CBD5E1", "stroke-dasharray": "5,4", "stroke-width": 1.5
      }}));
    }}
    if (v <= 5) {{
      const ds = 54;
      fsvg.appendChild(el("rect", {{
        x: cx - ds / 2, y: cy - ds / 2, width: ds, height: ds, rx: 6,
        fill: "#F8FAFC", stroke: "#94A3B8", "stroke-dasharray": "3,3", "stroke-width": 2
      }}));
      fsvg.appendChild(el("text", {{ x: cx, y: cy + 4, "text-anchor": "middle", "font-size": 10.5, "font-weight": 700, fill: "#64748B" }}, "REMOVED"));
    }} else {{
      const s = Math.max(20, maxSide * Math.sqrt(v / maxComp));
      fsvg.appendChild(el("rect", {{
        x: cx - s / 2, y: cy - s / 2, width: s, height: s, rx: 6,
        fill: m.color, stroke: "#1E293B", "stroke-width": 1.4
      }}));
      if (s >= 46) {{
        fsvg.appendChild(el("text", {{
          x: cx, y: cy + 5, "text-anchor": "middle", "font-size": 12.5, "font-weight": 800, fill: m.text
        }}, fmt(v)));
      }}
    }}
    fsvg.appendChild(el("text", {{ x: cx, y: 28, "text-anchor": "middle", "font-size": 13, "font-weight": 700, fill: "#0F172A" }}, `${{i + 1}}. ${{m.short_1l}}`));
    fsvg.appendChild(el("text", {{ x: cx, y: 232, "text-anchor": "middle", "font-size": 12.5, "font-weight": 700, fill: v <= 5 ? "#64748B" : "#0F172A" }}, v <= 5 ? "0 (deleted)" : `2^${{fmt(v)}}`));
  }});

  // --- 1D Stacked Bar ---
  const bsvg = document.getElementById("barSvg");
  bsvg.innerHTML = "";
  const padL = 24, padR = 30, barW = 1100 - padL - padR;
  const xMax = Math.max(base.tot * 1.12, rho * 1.15);
  const scale = v => padL + (v / xMax) * barW;
  const rhoX = scale(rho);
  const earthX = scale(90);

  bsvg.appendChild(el("rect", {{ x: padL, y: 16, width: Math.max(2, rhoX - padL), height: 74, fill: "#DCFCE7", opacity: 0.65 }}));
  bsvg.appendChild(el("rect", {{ x: padL, y: 34, width: scale(base.tot) - padL, height: 42, fill: "#F1F5F9", stroke: "#94A3B8", "stroke-dasharray": "4,4" }}));

  let curX = 0;
  MODEL.stageKeys.forEach(k => {{
    const v = c[k];
    if (v <= 1) return;
    const x0 = scale(curX);
    const w = scale(curX + v) - x0;
    bsvg.appendChild(el("rect", {{ x: x0, y: 34, width: w, height: 42, fill: MODEL.stageMeta[k].color, stroke: "#FFFFFF", "stroke-width": 1.6 }}));
    if (w >= 54) {{
      bsvg.appendChild(el("text", {{
        x: x0 + w / 2, y: 60, "text-anchor": "middle", "font-size": 12, "font-weight": 800, fill: MODEL.stageMeta[k].text
      }}, fmt(v)));
    }}
    curX += v;
  }});

  bsvg.appendChild(el("line", {{ x1: earthX, y1: 12, x2: earthX, y2: 96, stroke: "#1D4ED8", "stroke-width": 2.2 }}));
  bsvg.appendChild(el("line", {{ x1: rhoX, y1: 12, x2: rhoX, y2: 96, stroke: "#15803D", "stroke-width": 2.6, "stroke-dasharray": "6,4" }}));
  bsvg.appendChild(el("text", {{
    x: Math.min(rhoX + 8, 840), y: 26, "font-size": 11.5, "font-weight": 800, fill: "#15803D"
  }}, `Pollard Rho = 2^${{fmt(rho)}}`));
  bsvg.appendChild(el("text", {{
    x: padL, y: 110, "font-size": 11.2, fill: "#475569"
  }}, `Blue left hairline = Future Earth (2^90) & Desktop (2^55)   |   Current bar = 2^${{fmt(c.tot)}}   |   Original = 2^${{fmt(base.tot)}}`));
}}

slider.addEventListener("input", render);
keySel.addEventListener("change", render);
playBtn.addEventListener("click", () => {{
  if (timer) {{
    clearInterval(timer);
    timer = null;
    playBtn.textContent = "Play Animation";
    return;
  }}
  playBtn.textContent = "Pause";
  timer = setInterval(() => {{
    const total = MODEL.dataByN[keySel.value].length;
    slider.value = String((Number(slider.value) + 1) % total);
    render();
  }}, 1400);
}});
render();
</script>
</body>
</html>
"""
    p = out_dir / "09-interactive-explorer.html"
    p.write_text(html, encoding="ascii")
    print(f"WROTE {p.name} ({p.stat().st_size} bytes)")


def main() -> int:
    parser = argparse.ArgumentParser(description="Generate 9 three-scale plain-English ECDLP golf visuals.")
    parser.add_argument(
        "--out-dir",
        type=pathlib.Path,
        default=pathlib.Path(__file__).resolve().parents[1] / "docs" / "figures" / "suite",
    )
    parser.add_argument("--keyframes-dir", type=pathlib.Path, default=None)
    args = parser.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)
    if args.keyframes_dir:
        args.keyframes_dir.mkdir(parents=True, exist_ok=True)

    plt.rcParams["svg.fonttype"] = "none"
    plt.rcParams["font.family"] = "DejaVu Sans"
    plt.rcParams["axes.unicode_minus"] = False

    costs_16k = [optimal_cost(BENCH_N, m) for m in MILESTONES]
    crossovers = {m["id"]: rho_crossover_n(m) for m in MILESTONES}
    populate_dynamic_descriptions(costs_16k, crossovers)

    build_01_02_three_scales(crossovers, args.out_dir, args.keyframes_dir)
    build_03_crossover_gif(crossovers, args.out_dir, args.keyframes_dir)
    build_04_bars_gif(costs_16k, args.out_dir, args.keyframes_dir)
    build_05_flowchart_gif(costs_16k, args.out_dir, args.keyframes_dir)
    build_06_static_bars(costs_16k, args.out_dir)
    build_07_flowchart_comic(costs_16k, args.out_dir)
    build_08_treemap_squares(costs_16k, args.out_dir)
    build_09_interactive_html(crossovers, args.out_dir)
    return 0


if __name__ == "__main__":
    sys.exit(main())
