#!/usr/bin/env python
"""WP2.1-C figure generation (deterministic; reads only persisted WP2.1 artifacts).

Reads ONLY already-persisted WP2.1 artifacts located next to this script and
writes four publication-style figures (PNG 300 dpi + PDF) into ./figures/:

  figures/fig_wp2_1_theta_posterior.{png,pdf}
  figures/fig_wp2_1_i2_heterogeneity.{png,pdf}
  figures/fig_wp2_1_loao_calibration.{png,pdf}
  figures/fig_wp2_1_donor_sensitivity.{png,pdf}

Inputs (read-only, all in this directory):
  wp2_1_theta_posterior_154.tsv    theta_mean/theta_sd/ci95_lo/ci95_hi/rank_theta/p_top20/p_bottom20 + delta_frozen/rank
  wp2_1_model_summary.json         hyper-parameters, theta summary, agreement with frozen Delta, I^2 summary
  wp2_1_i2_per_cell.tsv            per-cell k_atlases / Q / df / I^2 / atlas_list
  wp2_1_loao_pairs.tsv             140 leave-one-atlas-out held-out pairs (s_obs, theta_pred, delta_pred, covered, ...)
  wp2_1_loao_summary.json          pooled OLS / Spearman / Pearson / coverage / Delta control
  wp2_1_donor_sensitivity_theta.tsv  per-cell main vs donor-refit theta, sd, CI width, p_top20/p_bottom20, ratios
  wp2_1_donor_sensitivity.json     donor-refit comparison (mean-phi^2 and median-phi^2 variants), overlap counts
  wp2_1_donor_variance.json        donor variance components (phi_g^2, donor counts) - for the caption context

Every number drawn in a figure is read from the files above (no hand-typed data
values).  Derived layout quantities (axis limits, deterministic dot spreads) are
computed in this script from those values.  Style: English labels only, every
text element >= 8 pt (self-audited at the end of this script), ~9 in wide
canvas, 300 dpi, colorblind-friendly (Okabe-Ito categorical, checkered with
grey; no rainbow/jet, no pure red/green pairing).

Scientific boundary (WP2_1_SPEC.md): theta is a dimensionless latent IFN-tone
ordering/level, not an absolute IFN-activity measurement; Delta is the frozen
six-gene HPA z-mean.  Neither is an absolute viral measurement or a clinical
endpoint (D-024/D-025/D-026 boundaries preserved).
"""

from __future__ import annotations

import csv
import json
import math
import re
from pathlib import Path

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch, Rectangle  # noqa: E402
from scipy import stats  # noqa: E402

BASE = Path(__file__).resolve().parent
FIGDIR = BASE / "figures"
DPI = 300

# Okabe-Ito colorblind-safe categorical palette (+ neutral grey)
OI = {
    "blue": "#0072B2",
    "orange": "#D55E00",
    "green": "#009E73",
    "pink": "#CC79A7",
    "yellow": "#E69F00",
    "sky": "#56B4E9",
    "yg": "#F0E442",
    "black": "#000000",
}
GRAY = "#9e9e9e"
GRAY_LIGHT = "#c8c8c8"

plt.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans"],
        "font.size": 9.0,
        "axes.titlesize": 9.5,
        "axes.labelsize": 8.8,
        "xtick.labelsize": 8.2,
        "ytick.labelsize": 8.2,
        "legend.fontsize": 8.0,
        "figure.dpi": 110,
        "savefig.dpi": DPI,
        "pdf.fonttype": 42,   # TrueType embedding (no Type 3)
        "ps.fonttype": 42,
        "axes.linewidth": 0.8,
        "axes.edgecolor": "0.25",
    }
)


# --------------------------------------------------------------------------- #
# Loading + saving helpers
# --------------------------------------------------------------------------- #
def load_tsv(name: str) -> list[dict]:
    path = BASE / name
    with open(path, encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def load_json(name: str) -> dict:
    path = BASE / name
    with open(path, encoding="utf-8") as fh:
        return json.load(fh)


def save_fig(fig, stem: str, tight_rect=None) -> None:
    if tight_rect is None:
        fig.tight_layout()
    else:
        fig.tight_layout(rect=tight_rect)
    png = FIGDIR / f"{stem}.png"
    pdf = FIGDIR / f"{stem}.pdf"
    fig.savefig(png, dpi=DPI, bbox_inches="tight", facecolor="white")
    fig.savefig(pdf, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"[fig] wrote {png.name} ({png.stat().st_size} B) and {pdf.name} ({pdf.stat().st_size} B)")


# --------------------------------------------------------------------------- #
# Internal consistency checks (figure numbers vs source artifacts)
# --------------------------------------------------------------------------- #
def consistency_checks() -> dict:
    out = {}

    th = load_tsv("wp2_1_theta_posterior_154.tsv")
    ms = load_json("wp2_1_model_summary.json")
    tm = np.array([float(r["theta_mean"]) for r in th])
    lo = np.array([float(r["ci95_lo"]) for r in th])
    hi = np.array([float(r["ci95_hi"]) for r in th])
    sd = np.array([float(r["theta_sd"]) for r in th])
    dl = np.array([float(r["delta_frozen"]) for r in th])
    rk = np.array([int(r["rank_theta"]) for r in th])
    rd = np.array([int(r["rank"]) for r in th])
    if not (len(th) == ms["n_cells"] == 154 and ms["n_atlases"] == 18):
        raise RuntimeError("theta posterior table size / model summary mismatch")
    if not (np.all(lo <= tm) and np.all(tm <= hi) and np.all(sd > 0)):
        raise RuntimeError("theta CI ordering violated")
    sp = stats.spearmanr(tm, dl)
    ref = ms["agreement_with_frozen_delta"]
    if not (abs(sp.statistic - ref["spearman_theta_vs_frozen_delta"]) < 1e-9):
        raise RuntimeError(f"Spearman(theta, delta) mismatch: {sp.statistic} vs {ref['spearman_theta_vs_frozen_delta']}")
    if not (abs(sp.pvalue - ref["p"]) <= 1e-6 * abs(ref["p"])):
        raise RuntimeError(f"Spearman p mismatch: {sp.pvalue} vs {ref['p']}")
    top_ov = int(((rk <= 20) & (rd <= 20)).sum())
    bot_ov = int(((rk > 134) & (rd > 134)).sum())
    if not (top_ov == ref["top20_overlap"] == 13 and bot_ov == ref["bottom20_overlap"] == 17):
        raise RuntimeError(f"top/bottom-20 overlap mismatch: {top_ov}, {bot_ov}")
    # TSV stores theta_mean at 8 decimal places; summary JSON keeps full float precision
    if not (abs(tm.min() - ms["theta"]["min"]) < 1e-6 and abs(tm.max() - ms["theta"]["max"]) < 1e-6):
        raise RuntimeError("theta min/max mismatch")
    out["theta"] = {"n": len(th), "spearman": float(sp.statistic), "p": float(sp.pvalue), "top20_overlap": top_ov, "bottom20_overlap": bot_ov}
    print(f"[check] theta posterior: n=154, CI ordering ok, Spearman={sp.statistic:.6f} "
          f"(p={sp.pvalue:.4e}) == summary {ref['spearman_theta_vs_frozen_delta']:.6f}; "
          f"top-20 overlap {top_ov}/20, bottom-20 overlap {bot_ov}/20 == summary")

    i2 = load_tsv("wp2_1_i2_per_cell.tsv")
    k2 = [r for r in i2 if int(r["k_atlases"]) >= 2]
    sum_q = sum(float(r["Q"]) for r in k2)
    sum_df = sum(float(r["df"]) for r in k2)
    pooled = 1.0 - sum_df / sum_q
    n_gt = sum(1 for r in k2 if float(r["I2"]) > 0.5)
    if not (len(k2) == ms["i2"]["n_cells_with_k_ge_2"] == 20):
        raise RuntimeError(f"k>=2 cell count mismatch: {len(k2)}")
    if not (abs(sum_q - ms["i2"]["sum_Q"]) <= 1e-6 * ms["i2"]["sum_Q"] and abs(sum_df - ms["i2"]["sum_df"]) < 1e-9):
        raise RuntimeError(f"sum Q / sum df mismatch: {sum_q}, {sum_df}")
    if not (abs(pooled - ms["i2"]["I2_pooled"]) < 1e-7):
        raise RuntimeError(f"pooled I2 mismatch: {pooled} vs {ms['i2']['I2_pooled']}")
    if not (n_gt == ms["i2"]["n_cells_I2_gt_0.5"] == 5):
        raise RuntimeError(f"I2>0.5 count mismatch: {n_gt}")
    out["i2"] = {"n_k2": len(k2), "pooled_recomputed": float(pooled), "pooled_json": ms["i2"]["I2_pooled"], "n_gt_0.5": n_gt}
    print(f"[check] I2: {len(k2)} cells with k>=2; sum Q={sum_q:.4f}, sum df={sum_df:.1f}; "
          f"pooled I2 recomputed {pooled:.6f} == summary {ms['i2']['I2_pooled']:.6f}; {n_gt} cells with I2>0.5")

    lp = load_tsv("wp2_1_loao_pairs.tsv")
    ls = load_json("wp2_1_loao_summary.json")
    so = np.array([float(r["s_obs"]) for r in lp])
    tp = np.array([float(r["theta_pred"]) for r in lp])
    dp = np.array([float(r["delta_pred"]) for r in lp])
    folds = len({r["fold_id"] for r in lp})
    cov = sum(1 for r in lp if r["covered"] == "True")
    covd = sum(1 for r in lp if r["covered_delta_fixed"] == "True")
    covds = sum(1 for r in lp if r["covered_delta_same_width"] == "True")
    lr_t = stats.linregress(tp, so)
    lr_d = stats.linregress(dp, so)
    cmp0 = ls["comparison"][0]
    dc = ls["delta_control"]
    if not (len(lp) == 140 and folds == 18 and ls["calibration"]["pooled_ols"]["n"] == 140):
        raise RuntimeError("LOAO pair/fold count mismatch")
    if not (cov == cmp0["coverage_count"] == 133 and abs(cmp0["coverage_fraction"] - 0.95) < 1e-12):
        raise RuntimeError(f"hierarchical coverage mismatch: {cov}")
    if not (covd == dc["coverage_fixed_predictor"]["count"] == 112
            and covds == dc["coverage_same_interval_width"]["count"] == 116):
        raise RuntimeError(f"Delta-control coverage mismatch: {covd}, {covds}")
    ols = ls["calibration"]["pooled_ols"]
    if not (abs(lr_t.slope - ols["slope"]) < 1e-6 and abs(lr_t.intercept - ols["intercept"]) < 1e-6
            and abs(lr_t.rvalue ** 2 - ols["r2"]) < 1e-6):
        raise RuntimeError("LOAO OLS recompute mismatch")
    ols_d = dc["calibration_ols"]
    if not (abs(lr_d.slope - ols_d["slope"]) < 1e-6 and abs(lr_d.intercept - ols_d["intercept"]) < 1e-6):
        raise RuntimeError("Delta control OLS recompute mismatch")
    sp_t = stats.spearmanr(tp, so)
    pr_t = stats.pearsonr(tp, so)
    sp_d = stats.spearmanr(dp, so)
    if not (abs(sp_t.statistic - ls["calibration"]["pooled_spearman"]["rho"]) < 1e-9
            and abs(pr_t.statistic - ls["calibration"]["pooled_pearson"]["r"]) < 1e-9
            and abs(sp_d.statistic - dc["spearman"]["rho"]) < 1e-9):
        raise RuntimeError("LOAO correlation recompute mismatch")
    out["loao"] = {"n": len(lp), "folds": folds, "covered": cov, "cov_delta_fixed": covd, "cov_delta_same_width": covds}
    print(f"[check] LOAO: 18 folds / 140 held-out pairs; coverage {cov}/140={cov/140:.3f} == summary {cmp0['coverage_fraction']:.3f}; "
          f"Delta control coverage {covd}/140={covd/140:.3f} (same-width {covds}/140={covds/140:.3f}); "
          f"OLS slope {lr_t.slope:.4f} / intercept {lr_t.intercept:.4f} == summary; Spearman {sp_t.statistic:.4f}, Pearson {pr_t.statistic:.4f}")

    dt = load_tsv("wp2_1_donor_sensitivity_theta.tsv")
    ds = load_json("wp2_1_donor_sensitivity.json")
    dvar = load_json("wp2_1_donor_variance.json")
    ratio = np.array([float(r["theta_sd_ratio"]) for r in dt])
    cw_ratio = np.array([float(r["ci_width_ratio"]) for r in dt])
    linked = ratio > ratio.min() + 1e-6
    n_linked = int(linked.sum())
    n_hpa = int((~linked).sum())
    cmp_d = ds["comparison"]
    med_d = ds["comparison_median_phi2"]
    if not (len(dt) == cmp_d["n_cells"] == 154 and n_linked == cmp_d["n_atlas_linked_cells"] == 38
            and n_hpa == cmp_d["n_hpa_only_cells"] == 116):
        raise RuntimeError(f"donor cell counts mismatch: {len(dt)}, {n_linked}, {n_hpa}")
    med_linked = float(np.median(ratio[linked]))
    if not (abs(med_linked - cmp_d["theta_sd_ratio_atlas_linked_cells"]["median"]) < 1e-6):
        raise RuntimeError(f"donor linked median mismatch: {med_linked}")
    if not (abs(ratio.max() - cmp_d["theta_sd_ratio"]["max"]) < 1e-6
            and abs(ratio[~linked].max() - cmp_d["theta_sd_ratio_hpa_only_cells"]["max"]) < 1e-6):
        raise RuntimeError("donor ratio max / HPA-only mismatch")
    max_cell = dt[int(np.argmax(cw_ratio))]["cell_type"]
    if max_cell != cmp_d["ci_width"]["ratio_max_cell"]:
        raise RuntimeError(f"donor max cell mismatch: {max_cell}")
    rkm = np.array([int(r["rank_theta_main"]) for r in dt])
    rkd = np.array([int(r["rank_theta_donor"]) for r in dt])
    t20 = int(((rkm <= 20) & (rkd <= 20)).sum())
    b20 = int(((rkm > 134) & (rkd > 134)).sum())
    if not (t20 == cmp_d["top20_overlap"] == 17 and b20 == cmp_d["bottom20_overlap"] == 18):
        raise RuntimeError(f"donor top/bottom-20 overlap mismatch: {t20}, {b20}")
    if not (len(ds["comparison"]["top20_entered_in_refit"]) == 3 and len(ds["comparison"]["top20_dropped_from_main"]) == 3):
        raise RuntimeError("donor top-20 membership change lists unexpected")
    out["donor"] = {"n_linked": n_linked, "n_hpa": n_hpa, "median_linked": med_linked,
                    "max": float(ratio.max()), "max_cell": max_cell,
                    "hpa_ratio": float(ratio[~linked][0]), "top20_overlap": t20, "bottom20_overlap": b20,
                    "median_phi2_median": med_d["theta_sd_ratio_atlas_linked_cells"]["median"],
                    "median_phi2_max": med_d["theta_sd_ratio_atlas_linked_cells"]["max"]}
    print(f"[check] donor sensitivity: 154 cells = {n_linked} atlas-linked + {n_hpa} HPA-only; "
          f"linked theta_sd ratio median {med_linked:.4f} == summary {cmp_d['theta_sd_ratio_atlas_linked_cells']['median']:.4f}; "
          f"max {ratio.max():.4f} ({max_cell}); HPA-only {ratio[~linked][0]:.4f}; "
          f"top-20 overlap {t20}/20, bottom-20 overlap {b20}/20; "
          f"median-phi2 variant median {med_d['theta_sd_ratio_atlas_linked_cells']['median']:.4f}, max {med_d['theta_sd_ratio_atlas_linked_cells']['max']:.4f}")
    print(f"[check] donor variance components: 19 atlases, phi2 per gene {vc_str(dvar)}")
    return out


def vc_str(dvar: dict) -> str:
    phi = dvar["phi2_per_gene"]
    return ", ".join(f"{g}={phi[g]:.3g}" for g in ("IFNAR1", "IFNAR2", "IFNLR1", "IL10RB", "ISG15", "MX1"))


# --------------------------------------------------------------------------- #
# Figure 1: theta posterior (154 cells) + agreement with frozen Delta
# --------------------------------------------------------------------------- #
def fig_theta_posterior() -> None:
    th = load_tsv("wp2_1_theta_posterior_154.tsv")
    ms = load_json("wp2_1_model_summary.json")
    by_rank = sorted(th, key=lambda r: int(r["rank_theta"]))
    n = len(by_rank)
    x = np.arange(1, n + 1, dtype=float)
    tm = np.array([float(r["theta_mean"]) for r in by_rank])
    lo = np.array([float(r["ci95_lo"]) for r in by_rank])
    hi = np.array([float(r["ci95_hi"]) for r in by_rank])
    is_top = x <= 20
    is_bot = x > n - 20
    is_mid = ~(is_top | is_bot)

    fig, axes = plt.subplots(1, 2, figsize=(9.0, 5.3), gridspec_kw={"width_ratios": [1.32, 1.0]})

    # ---- panel (a): caterpillar of theta_mean +/- 95% CI, all 154 cells ----
    ax = axes[0]
    ax.axvspan(0.5, 20.5, color=OI["orange"], alpha=0.07, lw=0, zorder=0)
    ax.axvspan(n - 19.5, n + 0.5, color=OI["blue"], alpha=0.07, lw=0, zorder=0)
    ax.axhline(0.0, color="0.45", lw=0.8, ls="--", zorder=1)
    for mask, col, msize in ((is_mid, GRAY, 2.6), (is_top, OI["orange"], 3.2), (is_bot, OI["blue"], 3.2)):
        ax.errorbar(
            x[mask], tm[mask],
            yerr=np.vstack([tm[mask] - lo[mask], hi[mask] - tm[mask]]),
            fmt="o", ms=msize, color=col, ecolor=col, elinewidth=0.75,
            capsize=1.1, capthick=0.6, linestyle="none", zorder=3,
        )
    ax.set_xlim(0.0, n + 1.0)
    ax.set_ylim(-3.75, 3.95)
    ax.set_xticks([1, 20, 60, 100, 135, 154])
    ax.set_xlabel(
        "Cell-type rank by $\\hat{\\theta}$ (1 = highest of 154)\n"
        "orange = top-20, blue = bottom-20, grey = other 114 cells",
        fontsize=8.2,
    )
    ax.set_ylabel("$\\hat{\\theta}$ (posterior mean with 95% CI)", fontsize=8.6)
    ax.tick_params(axis="both", labelsize=8.2)
    ax.grid(axis="y", color="0.90", lw=0.5, zorder=0)
    ax.set_axisbelow(True)
    ax.set_title("(a) Posterior $\\hat{\\theta} \\pm$ 95% CI, all 154 cell types", loc="left", fontsize=9.3)

    top5 = "\n".join(f"{int(r['rank_theta'])}. {r['cell_type']}" for r in by_rank[:5])
    bot5 = "\n".join(f"{int(r['rank_theta'])}. {r['cell_type']}" for r in by_rank[-5:])
    ax.text(0.985, 0.975, "Top-5 by $\\hat{\\theta}$ (orange):\n" + top5, transform=ax.transAxes,
            ha="right", va="top", fontsize=8.0, zorder=5,
            bbox=dict(facecolor="white", alpha=0.86, edgecolor="0.7", lw=0.5, pad=2.0))
    ax.text(0.015, 0.025, "Bottom-5 by $\\hat{\\theta}$ (blue):\n" + bot5, transform=ax.transAxes,
            ha="left", va="bottom", fontsize=8.0, zorder=5,
            bbox=dict(facecolor="white", alpha=0.86, edgecolor="0.7", lw=0.5, pad=2.0))

    # ---- panel (b): theta_mean vs frozen Delta, top/bottom-20 sets overlaid ----
    ax = axes[1]
    dl = np.array([float(r["delta_frozen"]) for r in th])
    tm2 = np.array([float(r["theta_mean"]) for r in th])
    rd = np.array([int(r["rank"]) for r in th])
    rk = np.array([int(r["rank_theta"]) for r in th])
    top_th = rk <= 20
    bot_th = rk > 134
    other = ~(top_th | bot_th)
    ax.axhline(0.0, color="0.80", lw=0.6, zorder=0)
    ax.axvline(0.0, color="0.80", lw=0.6, zorder=0)
    ax.scatter(dl[other], tm2[other], s=12, c=GRAY, alpha=0.9, edgecolors="none", zorder=2)
    ax.scatter(dl[top_th], tm2[top_th], s=20, c=OI["orange"], edgecolors="none", zorder=3)
    ax.scatter(dl[bot_th], tm2[bot_th], s=20, c=OI["blue"], edgecolors="none", zorder=3)
    ax.scatter(dl[rd <= 20], tm2[rd <= 20], s=48, marker="D", facecolors="none",
               edgecolors="black", linewidths=0.7, zorder=4)
    ax.scatter(dl[rd > 134], tm2[rd > 134], s=46, marker="o", facecolors="none",
               edgecolors="black", linewidths=0.7, zorder=4)
    ax.set_xlim(-2.45, 2.15)
    ax.set_ylim(-3.65, 3.15)
    ax.set_xlabel("frozen $\\Delta$ (six-gene HPA z-mean)", fontsize=8.6)
    ax.set_ylabel("$\\hat{\\theta}$ (posterior mean)", fontsize=8.6)
    ax.set_title("(b) $\\hat{\\theta}$ vs frozen $\\Delta$", loc="left", fontsize=9.3)
    ax.tick_params(axis="both", labelsize=8.2)
    ax.grid(color="0.92", lw=0.5, zorder=0)
    ax.set_axisbelow(True)

    sp = stats.spearmanr(tm2, dl)
    top_ov = int(((rk <= 20) & (rd <= 20)).sum())
    bot_ov = int(((rk > 134) & (rd > 134)).sum())
    txt = (
        f"n = {n} cell types\n"
        f"Spearman $\\rho$ = {sp.statistic:.4f}\n"
        f"(p = {sp.pvalue:.2e})\n"
        f"top-20 overlap {top_ov}/20\n"
        f"bottom-20 overlap {bot_ov}/20"
    )
    ax.text(0.025, 0.975, txt, transform=ax.transAxes, ha="left", va="top", fontsize=8.0, zorder=6,
            bbox=dict(facecolor="white", alpha=0.9, edgecolor="0.7", lw=0.5, pad=2.2))

    def _pos(cell: str):
        r = next(xx for xx in th if xx["cell_type"] == cell)
        return float(r["delta_frozen"]), float(r["theta_mean"])

    ex, ey = _pos("extravillous trophoblasts")
    ax.annotate("extravillous trophoblasts", xy=(ex, ey), xytext=(-4, -20), textcoords="offset points",
                ha="right", va="center", fontsize=8.0, zorder=5,
                arrowprops=dict(arrowstyle="-", lw=0.5, color="0.4", shrinkA=0, shrinkB=2))
    rx, ry = _pos("erythrocytes")
    ax.annotate("erythrocytes", xy=(rx, ry), xytext=(10, 4), textcoords="offset points",
                ha="left", fontsize=8.0, zorder=5,
                arrowprops=dict(arrowstyle="-", lw=0.5, color="0.4", shrinkA=0, shrinkB=2))
    mx, my = _pos("microglia")
    ax.annotate("microglia", xy=(mx, my), xytext=(14, -12), textcoords="offset points",
                ha="left", fontsize=8.0, zorder=5,
                arrowprops=dict(arrowstyle="-", lw=0.5, color="0.4", shrinkA=0, shrinkB=2))

    handles = [
        Line2D([0], [0], marker="o", ls="none", ms=6, color=OI["orange"], label=r"top-20 by $\hat{\theta}$"),
        Line2D([0], [0], marker="o", ls="none", ms=6, color=OI["blue"], label=r"bottom-20 by $\hat{\theta}$"),
        Line2D([0], [0], marker="o", ls="none", ms=6, color=GRAY, label="other 114 cells"),
        Line2D([0], [0], marker="D", ls="none", ms=7, mfc="none", mec="black", mew=0.8,
               label=r"top-20 by frozen $\Delta$ (open diamond)"),
        Line2D([0], [0], marker="o", ls="none", ms=7, mfc="none", mec="black", mew=0.8,
               label=r"bottom-20 by frozen $\Delta$ (open circle)"),
    ]
    fig.legend(handles=handles, loc="lower center", ncol=3, fontsize=8.0, frameon=True,
               framealpha=0.95, edgecolor="0.7")
    fig.subplots_adjust(wspace=0.30)
    save_fig(fig, "fig_wp2_1_theta_posterior", tight_rect=(0.0, 0.095, 1.0, 1.0))


# --------------------------------------------------------------------------- #
# Figure 2: I^2 heterogeneity across the 20 k>=2 cell types (+ Q vs df)
# --------------------------------------------------------------------------- #
def fig_i2() -> None:
    i2 = load_tsv("wp2_1_i2_per_cell.tsv")
    ms = load_json("wp2_1_model_summary.json")
    k2 = [r for r in i2 if int(r["k_atlases"]) >= 2]
    k2.sort(key=lambda r: float(r["I2"]))  # ascending: largest I^2 on top in barh
    names = [r["cell"] for r in k2]
    vals = np.array([float(r["I2"]) for r in k2])
    ks = [int(r["k_atlases"]) for r in k2]
    dfs = np.array([float(r["df"]) for r in k2])
    qs = np.array([float(r["Q"]) for r in k2])
    pooled = ms["i2"]["I2_pooled"]
    n_gt = int((vals > 0.5).sum())

    fig, axes = plt.subplots(1, 2, figsize=(9.0, 5.0), gridspec_kw={"width_ratios": [1.75, 1.0]})

    # ---- panel (a): I^2 bars ----
    ax = axes[0]
    y = np.arange(len(k2), dtype=float)
    colors = [OI["orange"] if v > 0.5 else OI["blue"] for v in vals]
    ax.barh(y, vals, height=0.72, color=colors, zorder=3)
    for yi, v, k in zip(y, vals, ks):
        # value labels start right of the pooled-I2 line so the dashed line never crosses them
        x_txt = (v + 0.015) if v >= pooled else (pooled + 0.030)
        ax.text(x_txt, yi, f"{v:.3f}  (k={k})", va="center", ha="left", fontsize=8.0, color="0.15", zorder=4)
    ax.axvline(pooled, color="black", ls="--", lw=1.0, zorder=2)
    ax.set_yticks(y)
    ax.set_yticklabels(names, fontsize=8.2)
    ax.set_xlim(0.0, 1.30)
    ax.set_ylim(-2.45, len(k2) - 0.35)
    ax.set_xlabel("$I^2$ (proportion of between-atlas variance beyond chance)", fontsize=8.5)
    ax.set_title("(a) Between-atlas heterogeneity $I^2$ (20 cell types with k $\\geq$ 2 atlases)",
                 loc="left", fontsize=9.2)
    ax.tick_params(axis="x", labelsize=8.2)
    ax.grid(axis="x", color="0.90", lw=0.5, zorder=0)
    ax.set_axisbelow(True)
    ax.text(pooled + 0.025, -0.85,
            f"pooled $I^2$ = {pooled:.4f}  ($\\Sigma$Q = {ms['i2']['sum_Q']:.2f}, $\\Sigma$df = {ms['i2']['sum_df']:.0f}; "
            f"{ms['i2']['n_cells_with_k_ge_2']} cell types with k $\\geq$ 2)",
            fontsize=8.0, ha="left", va="center", zorder=5)
    ax.text(pooled + 0.025, -1.72,
            f"orange = $I^2 > 0.5$ ({n_gt} of 20 cell types); blue = $I^2 \\leq 0.5$ ({20 - n_gt} of 20 cell types)",
            fontsize=8.0, ha="left", va="center", zorder=5)

    # ---- panel (b): Cochran's Q vs df ----
    ax = axes[1]
    ax.scatter(dfs, qs, s=28, c=colors, edgecolors="white", linewidths=0.5, zorder=3)
    lim = 12.4
    ax.plot([0, lim], [0, lim], ls=":", lw=1.0, color="0.45", zorder=1)
    ax.set_xlim(0.0, lim)
    ax.set_ylim(0.0, 27.5)
    ax.set_xlabel("df = k − 1 (number of atlases − 1)", fontsize=8.5)
    ax.set_ylabel("Cochran's Q", fontsize=8.6)
    ax.set_title("(b) Q vs df (dotted: Q = df, $I^2$ = 0)", loc="left", fontsize=9.2)
    ax.tick_params(axis="both", labelsize=8.2)
    ax.grid(color="0.92", lw=0.5, zorder=0)
    ax.set_axisbelow(True)
    for cell, dx, dy, ha in (
        ("tuft cells", -4, 18, "left"),
        ("b-cells", -8, 2, "right"),
        ("lymphatic endothelial cells", 8, 2, "left"),
        ("mast cells", 8, -4, "left"),
    ):
        r = next(xx for xx in k2 if xx["cell"] == cell)
        lbl = "lymph. endoth." if cell == "lymphatic endothelial cells" else cell
        ax.annotate(lbl, xy=(float(r["df"]), float(r["Q"])), xytext=(dx, dy), textcoords="offset points",
                    fontsize=8.0, ha=ha, va="center", zorder=5,
                    bbox=dict(facecolor="white", edgecolor="none", pad=0.8, alpha=0.85),
                    arrowprops=dict(arrowstyle="-", lw=0.5, color="0.45", shrinkA=0, shrinkB=2))

    fig.subplots_adjust(wspace=0.42)
    save_fig(fig, "fig_wp2_1_i2_heterogeneity")


# --------------------------------------------------------------------------- #
# Figure 3: leave-one-atlas-out calibration (hierarchical theta + Delta control)
# --------------------------------------------------------------------------- #
def fig_loao() -> None:
    lp = load_tsv("wp2_1_loao_pairs.tsv")
    ls = load_json("wp2_1_loao_summary.json")
    cmp0 = ls["comparison"][0]
    dc = ls["delta_control"]
    so = np.array([float(r["s_obs"]) for r in lp])
    tp = np.array([float(r["theta_pred"]) for r in lp])
    dp = np.array([float(r["delta_pred"]) for r in lp])
    cov = np.array([r["covered"] == "True" for r in lp])
    covd = np.array([r["covered_delta_fixed"] == "True" for r in lp])
    names = [r["cell"] for r in lp]

    xlim = (-3.9, 2.8)
    ylim = (-2.8, 1.9)
    xs = np.linspace(xlim[0], xlim[1], 60)

    fig, axes = plt.subplots(1, 2, figsize=(9.0, 4.5), sharey=True)

    # ---- panel (a): hierarchical model ----
    ax = axes[0]
    ax.scatter(tp[cov], so[cov], s=26, c=OI["blue"], edgecolors="white", linewidths=0.4,
               zorder=3, label="inside 95% interval")
    ax.scatter(tp[~cov], so[~cov], s=36, c=OI["orange"], edgecolors="black", linewidths=0.45,
               zorder=4, label="outside 95% interval")
    ols = ls["calibration"]["pooled_ols"]
    ax.plot(xs, ols["slope"] * xs + ols["intercept"], color="black", lw=1.3, zorder=2)
    ax.plot(xs, xs, color="0.55", lw=1.0, ls=":", zorder=1)
    ax.axhline(0.0, color="0.85", lw=0.6, zorder=0)
    ax.axvline(0.0, color="0.85", lw=0.6, zorder=0)
    ax.set_xlim(*xlim)
    ax.set_ylim(*ylim)
    ax.set_xlabel("predicted score $\\hat{\\theta}_{pred}$", fontsize=8.6)
    ax.set_ylabel("held-out atlas score $s_{obs}$", fontsize=8.6)
    ax.set_title("(a) Hierarchical model: held-out calibration", loc="left", fontsize=9.2)
    ax.tick_params(axis="both", labelsize=8.2)
    ax.grid(color="0.92", lw=0.5, zorder=0)
    ax.set_axisbelow(True)
    sign = "+" if ols["intercept"] >= 0 else "−"
    txt = (
        f"n = {ols['n']} held-out pairs (18 folds)\n"
        f"OLS: $s_{{obs}}$ = {ols['slope']:.3f}·$\\hat{{\\theta}}$ {sign} {abs(ols['intercept']):.3f}; $R^2$ = {ols['r2']:.3f}\n"
        f"Spearman $\\rho$ = {ls['calibration']['pooled_spearman']['rho']:.3f}, "
        f"Pearson r = {ls['calibration']['pooled_pearson']['r']:.3f}\n"
        f"95% coverage: {cmp0['coverage_count']}/{cmp0['coverage_denominator']} = {cmp0['coverage_fraction']:.3f}"
    )
    ax.text(0.025, 0.975, txt, transform=ax.transAxes, ha="left", va="top", fontsize=8.0, zorder=6,
            bbox=dict(facecolor="white", alpha=0.9, edgecolor="0.65", lw=0.5, pad=2.2))
    # annotate two held-out outliers (labels from wp2_1_loao_pairs.tsv cell column)
    for cell, dx, dy, ha in (("erythrocytes", 10, 4, "left"), ("b-cells", 10, -12, "left")):
        idx = next(i for i, c in enumerate(names) if c == cell and not cov[i])
        ax.annotate(cell, xy=(tp[idx], so[idx]), xytext=(dx, dy), textcoords="offset points",
                    fontsize=8.0, ha=ha, zorder=5,
                    arrowprops=dict(arrowstyle="-", lw=0.5, color="0.45", shrinkA=0, shrinkB=2))

    # ---- panel (b): frozen-Delta control ----
    ax = axes[1]
    ax.scatter(dp[covd], so[covd], s=26, c=OI["blue"], edgecolors="white", linewidths=0.4, zorder=3)
    ax.scatter(dp[~covd], so[~covd], s=36, c=OI["orange"], edgecolors="black", linewidths=0.45, zorder=4)
    ols_d = dc["calibration_ols"]
    ax.plot(xs, ols_d["slope"] * xs + ols_d["intercept"], color="black", lw=1.3, zorder=2)
    ax.plot(xs, xs, color="0.55", lw=1.0, ls=":", zorder=1)
    ax.axhline(0.0, color="0.85", lw=0.6, zorder=0)
    ax.axvline(0.0, color="0.85", lw=0.6, zorder=0)
    ax.set_xlim(*xlim)
    ax.set_ylim(*ylim)
    ax.set_xlabel("predicted score $\\Delta_{pred}$ (frozen $\\Delta$, z-scaled)", fontsize=8.6)
    ax.set_title("(b) Frozen-$\\Delta$ control", loc="left", fontsize=9.2)
    ax.tick_params(axis="both", labelsize=8.2)
    ax.grid(color="0.92", lw=0.5, zorder=0)
    ax.set_axisbelow(True)
    sign_d = "+" if ols_d["intercept"] >= 0 else "−"
    txt_b = (
        f"n = {dc['n']} held-out pairs (18 folds)\n"
        f"OLS: $s_{{obs}}$ = {ols_d['slope']:.3f}·$\\Delta$ {sign_d} {abs(ols_d['intercept']):.3f}; $R^2$ = {ols_d['r2']:.3f}\n"
        f"Spearman $\\rho$ = {dc['spearman']['rho']:.3f}, Pearson r = {dc['pearson']['r']:.3f}\n"
        f"coverage: {dc['coverage_fixed_predictor']['count']}/{dc['coverage_fixed_predictor']['denominator']} "
        f"= {dc['coverage_fixed_predictor']['fraction']:.3f}\n"
        f"same-width coverage: {dc['coverage_same_interval_width']['count']}/"
        f"{dc['coverage_same_interval_width']['denominator']} = {dc['coverage_same_interval_width']['fraction']:.3f}"
    )
    ax.text(0.025, 0.975, txt_b, transform=ax.transAxes, ha="left", va="top", fontsize=8.0, zorder=6,
            bbox=dict(facecolor="white", alpha=0.9, edgecolor="0.65", lw=0.5, pad=2.2))

    handles = [
        Line2D([0], [0], marker="o", ls="none", ms=6, color=OI["blue"], label="inside 95% interval (covered)"),
        Line2D([0], [0], marker="o", ls="none", ms=7, color=OI["orange"], mec="black", mew=0.5,
               label="outside 95% interval"),
        Line2D([0], [0], color="black", lw=1.3, label="OLS calibration line"),
        Line2D([0], [0], color="0.55", lw=1.0, ls=":", label="identity (y = x)"),
    ]
    fig.legend(handles=handles, loc="lower center", ncol=4, fontsize=8.0, frameon=True,
               framealpha=0.95, edgecolor="0.7")
    fig.subplots_adjust(wspace=0.14)
    save_fig(fig, "fig_wp2_1_loao_calibration", tight_rect=(0.0, 0.11, 1.0, 1.0))


# --------------------------------------------------------------------------- #
# Figure 4: donor random-effect sensitivity (CI width ratio + top-20 probability)
# --------------------------------------------------------------------------- #
def fig_donor() -> None:
    dt = load_tsv("wp2_1_donor_sensitivity_theta.tsv")
    ds = load_json("wp2_1_donor_sensitivity.json")
    cmp_d = ds["comparison"]
    med_d = ds["comparison_median_phi2"]

    ratio = np.array([float(r["theta_sd_ratio"]) for r in dt])
    names = [r["cell_type"] for r in dt]
    linked = ratio > ratio.min() + 1e-6
    r_hpa = np.sort(ratio[~linked])
    r_ln = np.sort(ratio[linked])
    med_ln = float(np.median(r_ln))
    max_ln = float(r_ln.max())
    max_cell = names[int(np.argmax(ratio))]
    a2 = med_d["theta_sd_ratio_atlas_linked_cells"]

    fig, axes = plt.subplots(1, 2, figsize=(9.0, 4.7), gridspec_kw={"width_ratios": [1.42, 1.0]})

    # ---- panel (a): theta_sd ratio distribution ----
    ax = axes[0]
    ax.axhline(1.0, color="0.45", lw=0.8, ls="--", zorder=1)
    xj0 = np.linspace(-0.17, 0.17, r_hpa.size)
    ax.scatter(0.0 + xj0, r_hpa, s=10, c=OI["blue"], alpha=0.8, edgecolors="none", zorder=3)
    xj1 = np.linspace(-0.17, 0.17, r_ln.size)
    ax.scatter(1.0 + xj1, r_ln, s=15, c=OI["orange"], alpha=0.9, edgecolors="none", zorder=3)
    ax.hlines(med_ln, 0.70, 1.30, color="black", lw=1.4, zorder=4)
    ax.annotate("median", xy=(1.0, med_ln), xytext=(0.72, med_ln - 0.075), textcoords="data",
                fontsize=8.0, ha="center", va="top", zorder=5,
                arrowprops=dict(arrowstyle="-", lw=0.5, color="0.4", shrinkA=0, shrinkB=2))
    # median-phi2 variant: summary box (q2.5-q97.5) + whisker (min-max) + median tick
    ax.vlines(2.0, a2["min"], a2["max"], color=OI["green"], lw=1.2, zorder=3)
    ax.add_patch(Rectangle((2.0 - 0.13, a2["q025"]), 0.26, a2["q975"] - a2["q025"],
                           facecolor=OI["green"], alpha=0.32, edgecolor=OI["green"], lw=1.0, zorder=3))
    ax.plot([2.0], [a2["median"]], marker="D", ms=5.5, color=OI["green"], mec="black", mew=0.6, zorder=5)
    ax.annotate(f"max {max_ln:.3f} ({max_cell})", xy=(1.0 + xj1[int(np.argmax(r_ln))], max_ln),
                xytext=(10, -2), textcoords="offset points", fontsize=8.0, ha="left", va="center", zorder=5,
                arrowprops=dict(arrowstyle="-", lw=0.5, color="0.4", shrinkA=0, shrinkB=2))
    ax.annotate(f"max {a2['max']:.3f}", xy=(2.0, a2["max"]), xytext=(10, 0), textcoords="offset points",
                fontsize=8.0, ha="left", va="center", zorder=5,
                arrowprops=dict(arrowstyle="-", lw=0.5, color="0.4", shrinkA=0, shrinkB=2))
    ax.set_xlim(-0.48, 2.62)
    ax.set_ylim(0.962, 1.885)
    ax.set_xticks([0.0, 1.0, 2.0])
    ax.set_xticklabels(
        [
            f"HPA-only cells\n(n = {r_hpa.size})\nratio {r_hpa[0]:.4f}",
            f"atlas-linked, mean-$\\phi^2$\n(n = {r_ln.size})\nmedian {med_ln:.3f}",
            f"atlas-linked, median-$\\phi^2$\n(n = {a2['n']})\nmedian {a2['median']:.3f}",
        ],
        fontsize=8.0,
    )
    ax.set_ylabel("$\\theta$ posterior SD ratio (donor refit / main model)", fontsize=8.6)
    ax.set_title("(a) Posterior SD inflation from donor random effects", loc="left", fontsize=9.2)
    ax.tick_params(axis="y", labelsize=8.2)
    ax.grid(axis="y", color="0.90", lw=0.5, zorder=0)
    ax.set_axisbelow(True)
    h_a = [
        Line2D([0], [0], marker="o", ls="none", ms=6, color=OI["blue"], label="HPA-only cells (unchanged by construction)"),
        Line2D([0], [0], marker="o", ls="none", ms=6, color=OI["orange"], label="atlas-linked cells, mean-$\\phi^2$ refit"),
        Patch(facecolor=OI["green"], alpha=0.32, edgecolor=OI["green"],
              label="median-$\\phi^2$ variant (summary box: 2.5-97.5%; whisker: min-max)"),
    ]
    ax.legend(handles=h_a, loc="upper left", fontsize=8.0, frameon=True, framealpha=0.95, edgecolor="0.65")

    # ---- panel (b): top-20 membership probability, main vs donor refit ----
    ax = axes[1]
    pm = np.array([float(r["p_top20_main"]) for r in dt])
    pd = np.array([float(r["p_top20_donor"]) for r in dt])
    entered = set(cmp_d["top20_entered_in_refit"])
    dropped = set(cmp_d["top20_dropped_from_main"])
    is_en = np.array([c in entered for c in names])
    is_dr = np.array([c in dropped for c in names])
    other = ~(is_en | is_dr)
    ax.plot([0.0, 1.0], [0.0, 1.0], ls=":", color="0.55", lw=1.0, zorder=1)
    ax.scatter(pm[other], pd[other], s=12, c=GRAY, alpha=0.9, edgecolors="none", zorder=2)
    ax.scatter(pm[is_en], pd[is_en], s=44, c=OI["green"], edgecolors="black", linewidths=0.5, zorder=4)
    ax.scatter(pm[is_dr], pd[is_dr], s=44, c=OI["orange"], marker="s", edgecolors="black",
               linewidths=0.5, zorder=4)
    ax.set_xlim(-0.04, 1.05)
    ax.set_ylim(-0.04, 1.05)
    ax.set_xlabel("$P_{top20}$ under main model", fontsize=8.6)
    ax.set_ylabel("$P_{top20}$ under donor-refit model", fontsize=8.6)
    ax.set_title("(b) Top-20 membership probability (main vs donor refit)", loc="left", fontsize=9.2)
    ax.tick_params(axis="both", labelsize=8.2)
    ax.grid(color="0.92", lw=0.5, zorder=0)
    ax.set_axisbelow(True)
    txt = (
        f"top-20 overlap {cmp_d['top20_overlap']}/20\n"
        f"bottom-20 overlap {cmp_d['bottom20_overlap']}/20\n"
        f"Spearman $\\rho$($\\hat{{\\theta}}$) = {cmp_d['spearman_theta_mean_vs_main']['rho']:.4f}\n"
        f"max |$\\Delta\\hat{{\\theta}}$| = {cmp_d['max_abs_delta_theta_mean_vs_main']:.3f}"
    )
    ax.text(0.025, 0.975, txt, transform=ax.transAxes, ha="left", va="top", fontsize=8.0, zorder=6,
            bbox=dict(facecolor="white", alpha=0.9, edgecolor="0.65", lw=0.5, pad=2.2))

    # numbered pointers (full names in the figure footer to avoid label collisions)
    order = [
        "enterocytes",
        "neutrophils",
        "plasma cells",
        "alveolar cells type 1",
        "granulosa cells",
        "respiratory ciliated cells",
        "vascular endothelial cells",
    ]
    num_offsets = {
        "enterocytes": (8, 0, "left"),
        "neutrophils": (-9, -5, "right"),
        "plasma cells": (7, 8, "left"),
        "alveolar cells type 1": (8, -9, "left"),
        "granulosa cells": (-7, 7, "right"),
        "respiratory ciliated cells": (-7, -9, "right"),
        "vascular endothelial cells": (-8, 7, "right"),
    }
    for k_, cell in enumerate(order, start=1):
        idx = names.index(cell)
        col = OI["green"] if cell in entered else (OI["orange"] if cell in dropped else "0.25")
        dx, dy, ha = num_offsets[cell]
        ax.annotate(str(k_), xy=(pm[idx], pd[idx]), xytext=(dx, dy), textcoords="offset points",
                    fontsize=8.6, fontweight="bold", color=col, ha=ha, va="center", zorder=6)
    ax.legend(
        handles=[
            Line2D([0], [0], marker="o", ls="none", ms=6.5, color=OI["green"], mec="black", mew=0.5,
                   label="entered top-20 in donor refit (n = 3)"),
            Line2D([0], [0], marker="s", ls="none", ms=6.5, color=OI["orange"], mec="black", mew=0.5,
                   label="dropped from top-20 (n = 3)"),
        ],
        loc="lower right", fontsize=8.0, frameon=True, framealpha=0.95, edgecolor="0.65",
    )

    vi = names.index("vascular endothelial cells")
    foot = (
        "Panel (b) numbered cells — entered top-20 in donor refit (green): "
        "1 enterocytes, 2 neutrophils, 3 plasma cells.\n"
        "Dropped from top-20 (orange): 4 alveolar cells type 1, 5 granulosa cells, "
        "6 respiratory ciliated cells.\n"
        f"7 = vascular endothelial cells (largest $P_{{top20}}$ decrease: {pm[vi]:.3f} → {pd[vi]:.3f}; "
        "stays in the top-20 under the donor refit)."
    )
    fig.text(0.5, 0.006, foot, ha="center", va="bottom", fontsize=8.0, color="0.2")

    fig.subplots_adjust(wspace=0.30)
    save_fig(fig, "fig_wp2_1_donor_sensitivity", tight_rect=(0.0, 0.115, 1.0, 1.0))


# --------------------------------------------------------------------------- #
def font_audit() -> None:
    src = Path(__file__).resolve().read_text(encoding="utf-8")
    sizes = sorted({float(m) for m in re.findall(r"fontsize=([0-9.]+)", src)})
    rc = {k: float(re.search(r'"' + k.replace(".", r"\.") + r'":\s*([0-9.]+)', src).group(1))
          for k in ("font.size", "axes.titlesize", "axes.labelsize", "xtick.labelsize", "ytick.labelsize", "legend.fontsize")}
    print(f"[audit] explicit fontsize literals: {sizes} (min {min(sizes)}); rcParams {rc}")
    if min(sizes) < 8.0 or min(rc.values()) < 8.0:
        raise RuntimeError("font size below the 8 pt floor")


def main() -> None:
    FIGDIR.mkdir(parents=True, exist_ok=True)
    print(f"[info] workspace base = {BASE}")
    print(f"[info] figure dir     = {FIGDIR}")
    print(f"[info] matplotlib     = {matplotlib.__version__}, numpy = {np.__version__}, scipy = {__import__('scipy').__version__}")
    consistency_checks()
    fig_theta_posterior()
    fig_i2()
    fig_loao()
    fig_donor()
    font_audit()
    print("[done] all four WP2.1 figures written (PNG 300 dpi + PDF)")


if __name__ == "__main__":
    main()
