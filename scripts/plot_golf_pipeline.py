#!/usr/bin/env python3
"""Generate proportional log-cost flowchart waterfall for L_q[1/2] ECDLP golf.

Computes additive log_2(operation count) components directly from the
parameter equations in search.tex, windows.tex (Lemma 9.2), cost.tex,
and Papers 01-08, using finite-n optimal dimension d.

Outputs:
  docs/figures/golf-log-cost-pipeline.svg  (vector, native SVG text)
  docs/figures/golf-log-cost-pipeline.png  (180 DPI raster for inspection)
"""
from __future__ import annotations

import argparse
import math
import pathlib
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec


# Okabe-Ito colorblind-safe palette for the 5 pipeline stages.
STAGE_KEYS = ("outer", "grid_y", "grid_n", "short", "app")
STAGE_COLORS = {
    "outer": "#0072B2",   # Steel blue
    "grid_y": "#009E73",  # Teal
    "grid_n": "#56B4E9",  # Sky cyan
    "short": "#E69F00",   # Warm amber
    "app": "#D55E00",     # Vermilion
}
STAGE_TEXT_COLORS = {
    "outer": "#FFFFFF",
    "grid_y": "#FFFFFF",
    "grid_n": "#0F172A",
    "short": "#0F172A",
    "app": "#FFFFFF",
}

MILESTONES = [
    {
        "id": "base",
        "label_b": "1. Base Preprint (Dec 16)\n2304^s, Y^10 1-tape, 2d short-box",
        "label_c": "1. Base Dec 16",
        "short_name": "Base Dec 16",
        "color": "#7F1D1D",
        "alpha_y": 6.0,
        "beta_d": 0.5,
        "s_mult": 11.0,
        "app_base": 2304.0,
        "m_box_mult": 2.0,
        "has_y10": True,
        "unary_short": False,
    },
    {
        "id": "p01_03",
        "label_b": "2. Papers 01-03\n576^s -> 288^s -> 64^s Voronoi",
        "label_c": "2. Papers 01-03",
        "short_name": "Papers 01-03",
        "color": "#B45309",
        "alpha_y": 6.0,
        "beta_d": 0.5,
        "s_mult": 11.0,
        "app_base": 64.0,
        "m_box_mult": 2.0,
        "has_y10": True,
        "unary_short": False,
    },
    {
        "id": "p04_06",
        "label_b": "3. Papers 04-06\n16^s binary, Sec 7 del., outer Y^4",
        "label_c": "3. Papers 04-06",
        "short_name": "Papers 04-06",
        "color": "#D97706",
        "alpha_y": 6.0,
        "beta_d": 0.5,
        "s_mult": 11.0,
        "app_base": 16.0,
        "m_box_mult": 2.0,
        "has_y10": False,
        "unary_short": False,
    },
    {
        "id": "p08_t1",
        "label_b": "4. P08 Tier 1 (c = sqrt(12))\n1d short-box + eps=1/32 contour",
        "label_c": "4. P08 Tier 1",
        "short_name": "P08 Tier 1",
        "color": "#0284C7",
        "alpha_y": 6.0,
        "beta_d": 0.5,
        "s_mult": 11.0,
        "app_base": 16.0,
        "m_box_mult": 1.0,
        "has_y10": False,
        "unary_short": True,
    },
    {
        "id": "p07_t2",
        "label_b": "5. P07 Tier 2 (c = sqrt(20))\nSec 6 & 8.1 del. -> s drops 11x",
        "label_c": "5. P07 Tier 2",
        "short_name": "P07 Tier 2",
        "color": "#0D9488",
        "alpha_y": 10.0,
        "beta_d": 0.5,
        "s_mult": 1.0,
        "app_base": 16.0,
        "m_box_mult": 1.0,
        "has_y10": False,
        "unary_short": True,
    },
    {
        "id": "p07_t3",
        "label_b": "6. P07 Tier 3 (c = sqrt(50))\nPhysical m-ball -> Lemma 9.2 DEL.",
        "label_c": "6. P07 Tier 3",
        "short_name": "P07 Tier 3",
        "color": "#15803D",
        "alpha_y": 10.0,
        "beta_d": 1.25,
        "s_mult": 1.0,
        "app_base": 16.0,
        "m_box_mult": 0.0,
        "has_y10": False,
        "unary_short": False,
    },
]


def cost_at_d(n: int, d: int, m: dict) -> dict[str, float]:
    """Return exact additive log_2(ops) stage breakdown at curve size n and dim d."""
    lg_n = max(1, math.ceil(math.log2(n)))
    a = math.ceil(math.sqrt(n))
    g = math.ceil(a / d)
    lg_b = n / a
    lg_y = g * lg_b

    # Stage 1: Outer search queries a^2 B^3, branches 2^{a+d}, slopes (2g+4)^d, signs 2^d, poly(n).
    c_outer = (
        2.0 * math.log2(a)
        + 3.0 * lg_b
        + (a + d)
        + d * math.log2(2.0 * g + 4.0)
        + d
        + 4.0 * math.log2(n)
        + 16.0
    )

    # Stage 2: Modular shells, lifting, CRT / F_{p^r} node grid Y^alpha (or Y^10 1-tape outer scan).
    y_term = m["alpha_y"] * lg_y
    n_term = m["beta_d"] * d * math.log2(n)
    if m["has_y10"] and 10.0 * lg_y > y_term + n_term:
        c_grid_y = 10.0 * lg_y
        c_grid_n = 0.0
    else:
        c_grid_y = y_term
        c_grid_n = n_term

    # Stage 4: Lemma 9.2 short-box recursion (windows.tex line 57: (3/5)^ell ceil(log2(2 B_0)) <= 1).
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

    # Stage 5: Appendix A core rank-s local Gaussian evaluation.
    c_app = (m["s_mult"] * a) * math.log2(m["app_base"])

    tot = c_outer + c_grid_y + c_grid_n + c_short + c_app
    return {
        "outer": c_outer,
        "grid_y": c_grid_y,
        "grid_n": c_grid_n,
        "short": c_short,
        "app": c_app,
        "tot": tot,
        "d": float(d),
    }


def optimal_cost(n: int, m: dict) -> dict[str, float]:
    """Minimize finite-n log_2(ops) over integer dimension d."""
    d_max = max(8, int(2.2 * math.sqrt(n)) + 8)
    best = None
    for d in range(1, d_max + 1):
        val = cost_at_d(n, d, m)
        if best is None or val["tot"] < best["tot"]:
            best = val
    assert best is not None
    return best


def rho_crossover_n(m: dict) -> int:
    """Binary search for least n where optimal_cost(n, m)['tot'] < n / 2."""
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


def fmt_k(n: int) -> str:
    if n >= 10000:
        return f"{n / 1000:.0f}k"
    return f"{n / 1000:.1f}k"


def draw_panel_a(ax: plt.Axes) -> None:
    """Draw the 5-stage algorithm flowchart banner and master stage color key."""
    ax.set_xlim(0.0, 100.0)
    ax.set_ylim(0.0, 10.0)
    ax.axis("off")
    ax.set_title(
        "A. Algorithm Pipeline as a 5-Stage Multiplicative Flowchart (Log-Costs Add Left-to-Right)",
        fontsize=11.5,
        fontweight="bold",
        loc="left",
        pad=4,
        color="#0F172A",
    )

    # Input pill
    inp = mpatches.FancyBboxPatch(
        (0.4, 2.3),
        6.6,
        5.0,
        boxstyle="round,pad=0.35,rounding_size=0.6",
        facecolor="#F1F5F9",
        edgecolor="#475569",
        linewidth=1.2,
    )
    ax.add_patch(inp)
    ax.text(
        3.7,
        4.8,
        "Input\n(E/F_q,\nP, Q)",
        ha="center",
        va="center",
        fontsize=8.2,
        fontweight="bold",
        color="#1E293B",
    )

    stages = [
        (
            "outer",
            "1. Outer Search & Slopes",
            "Sec 2-5: a^2 B^3, 2^{a+d}, (2g+4)^d",
            "Queries + branches + poly(n)",
        ),
        (
            "grid_y",
            "2. Modular & Node Grid",
            "Sec 4, 6, 7, 8: Y^alpha grid",
            "P06 cuts Sec 7, P07 cuts Sec 6 & 8.1",
        ),
        (
            "grid_n",
            "3. Window / Ball Grid",
            "Sec 9: n^{beta d} scale/ball",
            "P07 T3 uses physical l_2 m-ball",
        ),
        (
            "short",
            "4. Lemma 9.2 Short-Box",
            "3^{m ell} * base^{2 m ell}",
            "2d -> 1d in T1/T2; DELETED in T3",
        ),
        (
            "app",
            "5. App A Local Gauss",
            "base^{s_core} rank-s eval",
            "2304^s -> 16^s; s drops 11x in T2/T3",
        ),
    ]

    x0 = 9.0
    box_w = 15.1
    gap = 1.65
    prev_right = 7.35

    for idx, (key, title, eq_line, note_line) in enumerate(stages):
        bx = x0 + idx * (box_w + gap)
        # Arrow from previous node
        ax.annotate(
            "",
            xy=(bx - 0.15, 4.8),
            xytext=(prev_right + 0.15, 4.8),
            arrowprops=dict(arrowstyle="-|>", color="#475569", lw=1.6, mutation_scale=12),
        )
        rect = mpatches.FancyBboxPatch(
            (bx, 1.5),
            box_w,
            6.6,
            boxstyle="round,pad=0.25,rounding_size=0.55",
            facecolor=STAGE_COLORS[key],
            edgecolor="#1E293B",
            linewidth=1.1,
        )
        ax.add_patch(rect)
        tc = STAGE_TEXT_COLORS[key]
        ax.text(bx + box_w / 2.0, 6.6, title, ha="center", va="center", fontsize=8.4, fontweight="bold", color=tc)
        ax.text(bx + box_w / 2.0, 4.65, eq_line, ha="center", va="center", fontsize=7.6, color=tc)
        ax.text(bx + box_w / 2.0, 2.7, note_line, ha="center", va="center", fontsize=7.1, style="italic", color=tc)
        prev_right = bx + box_w + 0.25

    # Output pill
    out_x = prev_right + 1.55
    ax.annotate(
        "",
        xy=(out_x - 0.15, 4.8),
        xytext=(prev_right + 0.15, 4.8),
        arrowprops=dict(arrowstyle="-|>", color="#475569", lw=1.6, mutation_scale=12),
    )
    outp = mpatches.FancyBboxPatch(
        (out_x, 2.3),
        5.8,
        5.0,
        boxstyle="round,pad=0.35,rounding_size=0.6",
        facecolor="#DCFCE7",
        edgecolor="#15803D",
        linewidth=1.3,
    )
    ax.add_patch(outp)
    ax.text(
        out_x + 2.9,
        4.8,
        "Output\nDLP x\nin Z/ord",
        ha="center",
        va="center",
        fontsize=8.2,
        fontweight="bold",
        color="#14532D",
    )


def draw_waterfall_panel(
    ax: plt.Axes,
    n: int,
    rows: list[tuple[dict, dict[str, float]]],
    title: str,
    label_key: str,
    x_max: float,
    min_label_width: float,
    show_flow_chevrons: bool = True,
    show_d1_floor: bool = False,
) -> None:
    """Draw proportional-width log-cost flowchart strips on a shared bit axis."""
    rho_bits = n / 2.0
    n_rows = len(rows)

    # Shaded "beats Pollard rho" zone
    ax.axvspan(0.0, rho_bits, color="#DCFCE7", alpha=0.55, zorder=0)
    ax.axvline(rho_bits, color="#15803D", linestyle="--", linewidth=2.0, zorder=4)

    if show_d1_floor:
        lnq = n * math.log(2.0)
        d1_sqrt12 = math.sqrt(12.0) * math.sqrt(lnq * math.log(lnq)) / math.log(2.0)
        ax.axvline(d1_sqrt12, color="#6D28D9", linestyle=":", linewidth=1.6, zorder=4)
        # Place clean non-overlapping reference key in the open bottom-right corner.
        ax.text(
            x_max * 0.97,
            0.12,
            f"Vertical reference lines:\n-- Pollard rho (n/2) = {rho_bits:,.0f} bits\n.. D_*=1 floor (sqrt12) = {d1_sqrt12:.1f} bits",
            fontsize=7.6,
            color="#1E293B",
            va="bottom",
            ha="right",
            bbox=dict(boxstyle="round,pad=0.35", facecolor="#F8FAFC", edgecolor="#CBD5E1", alpha=0.96),
            zorder=6,
        )

    bar_h = 0.62
    base_tot = rows[0][1]["tot"]

    for idx, (m, costs) in enumerate(rows):
        y = n_rows - 1 - idx
        left = 0.0
        for key in STAGE_KEYS:
            w = costs[key]
            if w <= 0.5:
                continue
            rect = mpatches.Rectangle(
                (left, y - bar_h / 2.0),
                w,
                bar_h,
                facecolor=STAGE_COLORS[key],
                edgecolor="#FFFFFF",
                linewidth=1.1,
                zorder=2,
            )
            ax.add_patch(rect)
            if show_flow_chevrons and left > 0.0:
                ax.plot(
                    left,
                    y,
                    marker=">",
                    markersize=4.5,
                    color="#FFFFFF",
                    markeredgecolor="#1E293B",
                    markeredgewidth=0.5,
                    zorder=5,
                )
            if w >= min_label_width:
                ax.text(
                    left + w / 2.0,
                    y,
                    f"{w:,.0f}b",
                    ha="center",
                    va="center",
                    fontsize=7.7,
                    fontweight="bold",
                    color=STAGE_TEXT_COLORS[key],
                    zorder=5,
                )
            left += w

        # Right-end total bit label
        pct_drop = (1.0 - costs["tot"] / base_tot) * 100.0
        if idx == 0:
            suffix = f"{costs['tot']:,.0f} bits"
            tcol = "#1E293B"
        elif costs["tot"] < rho_bits:
            margin = rho_bits - costs["tot"]
            suffix = f"{costs['tot']:,.0f} bits (-{pct_drop:.0f}%, beats rho by {margin:,.0f}b!)"
            tcol = "#14532D"
        else:
            suffix = f"{costs['tot']:,.0f} bits (-{pct_drop:.0f}%)"
            tcol = "#1E293B"
        ax.text(
            left + x_max * 0.012,
            y,
            suffix,
            ha="left",
            va="center",
            fontsize=8.2,
            fontweight="bold" if costs["tot"] < rho_bits or idx == 0 else "normal",
            color=tcol,
            bbox=dict(boxstyle="round,pad=0.16", facecolor="#FFFFFF", edgecolor="none", alpha=0.90),
            zorder=6,
        )

    # Pollard rho banner annotation (Panel B only; Panel C uses the clean bottom-right key).
    if rho_bits > x_max * 0.14:
        ax.text(
            rho_bits + x_max * 0.008,
            n_rows - 0.18,
            f"Pollard rho = n/2 = {rho_bits:,.0f} bits  (left of dashed line beats rho)",
            ha="left",
            va="center",
            fontsize=8.1,
            fontweight="bold",
            color="#15803D",
            bbox=dict(boxstyle="round,pad=0.24", facecolor="#FFFFFF", edgecolor="#86EFAC", alpha=0.95),
            zorder=6,
        )

    ax.set_yticks([n_rows - 1 - i for i in range(n_rows)])
    ax.set_yticklabels([m[label_key] for m, _ in rows], fontsize=8.3, color="#0F172A")
    ax.set_xlim(0.0, x_max)
    ax.set_ylim(-0.62, n_rows + 0.16 if rho_bits > x_max * 0.14 else n_rows - 0.25)
    ax.set_xlabel("Total log_2(operations)  [box width = exact stage bit cost]", fontsize=8.8, color="#334155")
    ax.set_title(title, fontsize=11.0, fontweight="bold", loc="left", pad=6, color="#0F172A")
    ax.grid(axis="x", linestyle=":", alpha=0.5, color="#94A3B8", zorder=1)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)


def draw_panel_d(ax: plt.Axes, crossovers: dict[str, int]) -> None:
    """Draw log_2(cost) / (n / 2) crossover curves across n = 256..524,288."""
    # ~55 log-spaced points keep the SVG compact while staying completely smooth.
    ns = sorted(
        set(
            [int(round(2 ** (8.0 + 11.0 * i / 54.0))) for i in range(55)]
            + [256, 512, 2048, 16384]
            + [v for v in crossovers.values() if v <= 524288]
        )
    )

    ax.axhspan(0.25, 1.0, color="#DCFCE7", alpha=0.55, zorder=0)
    ax.axhline(1.0, color="#15803D", linestyle="--", linewidth=1.8, zorder=3)
    ax.text(
        290,
        0.43,
        "Sub-rho zone (< 1.0x Pollard rho)",
        fontsize=8.0,
        fontweight="bold",
        color="#15803D",
        va="center",
    )

    label_offsets = {
        "base": (0.88, 1.48),
        "p01_03": (0.98, 1.52),
        "p04_06": (0.98, 1.52),
        "p08_t1": (0.98, 1.52),
        "p07_t2": (1.42, 0.62),
        "p07_t3": (0.58, 0.72),
    }

    for m in MILESTONES:
        ys = [optimal_cost(n, m)["tot"] / (n / 2.0) for n in ns]
        lw = 2.5 if m["id"] in ("base", "p07_t2", "p07_t3") else 1.7
        ax.plot(ns, ys, label=f"{m['short_name']} ({fmt_k(crossovers[m['id']])}b)", color=m["color"], lw=lw, zorder=4)

        nx = crossovers[m["id"]]
        if nx <= 524288:
            ax.scatter([nx], [1.0], color=m["color"], edgecolor="#FFFFFF", s=46, linewidth=0.9, zorder=6)
            dx_mul, y_pos = label_offsets[m["id"]]
            ax.annotate(
                fmt_k(nx),
                xy=(nx, 1.0),
                xytext=(nx * dx_mul, y_pos),
                fontsize=7.6,
                fontweight="bold",
                color=m["color"],
                ha="center",
                va="center",
                bbox=dict(boxstyle="round,pad=0.14", facecolor="#FFFFFF", edgecolor="none", alpha=0.88),
                arrowprops=dict(arrowstyle="-", color=m["color"], lw=0.85, alpha=0.75),
                zorder=7,
            )

    ax.set_xscale("log", base=2)
    ax.set_yscale("log")
    ax.set_xlim(256, 524288)
    ax.set_ylim(0.35, 42.0)
    ax.set_xticks([256, 1024, 4096, 16384, 65536, 262144])
    ax.set_xticklabels(["256", "1k", "4k", "16k", "64k", "256k"], fontsize=8.3)
    ax.set_yticks([0.5, 1.0, 2.0, 5.0, 10.0, 20.0, 40.0])
    ax.set_yticklabels(["0.5x", "1x (rho)", "2x", "5x", "10x", "20x", "40x"], fontsize=8.2)
    ax.set_xlabel("Elliptic-curve key size n = log_2(q)  [bits]", fontsize=8.8, color="#334155")
    ax.set_ylabel("Ratio: log_2(ops) / (n / 2)", fontsize=8.8, color="#334155")
    ax.set_title(
        "D. Crossover vs Pollard Rho: 42x Lower Key Size (263k -> 6.2k Bits)",
        fontsize=11.0,
        fontweight="bold",
        loc="left",
        pad=6,
        color="#0F172A",
    )
    ax.grid(True, which="major", linestyle=":", alpha=0.5, color="#94A3B8", zorder=1)
    ax.legend(
        loc="upper right",
        fontsize=7.6,
        frameon=True,
        facecolor="#FFFFFF",
        edgecolor="#CBD5E1",
        framealpha=0.95,
        title="Milestone (rho crossover)",
        title_fontsize=7.7,
    )
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)


def main() -> int:
    parser = argparse.ArgumentParser(description="Render L_q[1/2] ECDLP golf log-cost flowchart.")
    parser.add_argument(
        "--out-dir",
        type=pathlib.Path,
        default=pathlib.Path(__file__).resolve().parents[1] / "docs" / "figures",
        help="Directory for golf-log-cost-pipeline.{svg,png}",
    )
    args = parser.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    plt.rcParams["svg.fonttype"] = "none"
    plt.rcParams["font.family"] = "DejaVu Sans"
    plt.rcParams["axes.unicode_minus"] = False

    rows_16k = [(m, optimal_cost(16384, m)) for m in MILESTONES]
    rows_256 = [(m, optimal_cost(256, m)) for m in MILESTONES]
    crossovers = {m["id"]: rho_crossover_n(m) for m in MILESTONES}

    for m, c16 in rows_16k:
        c256 = dict(rows_256)[m["id"]] if False else next(c for mm, c in rows_256 if mm["id"] == m["id"])
        print(
            f"{m['short_name']:14s} | xover={crossovers[m['id']]:6d}b | "
            f"n=256: {c256['tot']:5.0f}b | n=16384: {c16['tot']:6.0f}b "
            f"(out={c16['outer']:.0f}, y={c16['grid_y']:.0f}, n={c16['grid_n']:.0f}, "
            f"short={c16['short']:.0f}, app={c16['app']:.0f})"
        )

    fig = plt.figure(figsize=(16.0, 11.8), facecolor="#FFFFFF")
    gs = GridSpec(
        3,
        2,
        figure=fig,
        height_ratios=[1.15, 2.45, 2.15],
        hspace=0.40,
        wspace=0.22,
        left=0.175,
        right=0.975,
        top=0.895,
        bottom=0.06,
    )

    fig.suptitle(
        "Golfing the L_q[1/2] Deterministic ECDLP Algorithm: Proportional Log-Cost Flowchart Waterfall",
        fontsize=14.5,
        fontweight="bold",
        y=0.968,
        color="#0F172A",
    )
    fig.text(
        0.5,
        0.933,
        "Multiplicative loop costs ADD in log_2(ops): each flowchart box width equals its exact stage bit cost on a shared scale (d-optimized from search.tex, windows.tex, cost.tex)",
        ha="center",
        va="center",
        fontsize=9.6,
        color="#475569",
    )

    # Panel A spans full width (use a dedicated sub-axes spanning left=0.03..0.975 so flowchart uses full canvas width).
    ax_a = fig.add_axes([0.025, 0.745, 0.95, 0.155])
    draw_panel_a(ax_a)

    # Hide gs[0, :] placeholder space and place Panel B cleanly below Panel A.
    ax_b = fig.add_subplot(gs[1, :])
    draw_waterfall_panel(
        ax_b,
        n=16384,
        rows=rows_16k,
        title="B. Proportional Log-Cost Flowchart Waterfall at n = 16,384 Bits (2 KB Curve): Watching Stages Shrink Past Pollard Rho",
        label_key="label_b",
        x_max=37800.0,
        min_label_width=2200.0,
        show_flow_chevrons=True,
        show_d1_floor=False,
    )

    ax_c = fig.add_subplot(gs[2, 0])
    draw_waterfall_panel(
        ax_c,
        n=256,
        rows=rows_256,
        title="C. Cryptographic Scale: n = 256 Bits (P-256)",
        label_key="label_c",
        x_max=4950.0,
        min_label_width=430.0,
        show_flow_chevrons=True,
        show_d1_floor=True,
    )

    ax_d = fig.add_subplot(gs[2, 1])
    draw_panel_d(ax_d, crossovers)

    svg_path = args.out_dir / "golf-log-cost-pipeline.svg"
    png_path = args.out_dir / "golf-log-cost-pipeline.png"
    fig.savefig(svg_path, format="svg", facecolor="#FFFFFF")
    fig.savefig(png_path, format="png", dpi=180, facecolor="#FFFFFF")
    plt.close(fig)

    print(f"WROTE {svg_path} ({svg_path.stat().st_size} bytes)")
    print(f"WROTE {png_path} ({png_path.stat().st_size} bytes)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
