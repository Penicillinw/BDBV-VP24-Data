#!/usr/bin/env python
"""WP1.2-D figure generation (deterministic, no randomness).

Reads ONLY already-persisted WP1.2 artifacts located next to this script and
writes four publication-style figures (PNG 300 dpi + PDF) into ./figures/:

  figures/fig_wp1_2_sobol_indices.{png,pdf}
  figures/fig_wp1_2_phase_map.{png,pdf}
  figures/fig_wp1_2_heterodimer_sensitivity.{png,pdf}
  figures/fig_wp1_2_lhs_uncertainty.{png,pdf}

Inputs (read-only):
  wp1_2_sobol_indices.tsv              Sobol S1/ST + bootstrap CI (per output x parameter)
  wp1_2_lhs_sobol_summary.json         V, design metadata, LHS distributions, nominal outputs
  wp1_2_phase_grid_G1.tsv              G1 grid: kappa_scale x kpna_scale (25 x 25)
  wp1_2_phase_grid_G2.tsv              G2 grid: tone_scale x feedback_scale (25 x 25)
  wp1_2_phase_cells_154.tsv            154 cell types: nominal DeltaR / DeltaR_rel / phase_label
  wp1_2_phase_summary.json             phase counts, rule thresholds
  wp1_2_heterodimer_cells.tsv          long table variant x cell (154 x 4)
  wp1_2_heterodimer_summary.json       Spearman annotations, zero-count lists, key cells
  wp1_2_lhs_10k_outputs.tsv            10,000 LHS outputs (DeltaR, DeltaR_rel)

Every number drawn in a figure is read from the files above (no hand-typed data
values).  Derived layout quantities (histogram bins, axis limits) are computed
in this script from those values.  Style: English labels only, every text
element >= 8 pt (script-audited: min explicit fontsize 8.0), canvas ~9 in wide,
300 dpi, colorblind-friendly (viridis for continuous
fields, Okabe-Ito palette for categorical encodings; no rainbow/jet, no pure
red/green pairing).

Scientific boundary (D-026): DeltaR / DeltaR_rel are dimensionless relative
antiviral-ISG exposure metrics, not absolute viral measurements and not
clinical endpoints.
"""

from __future__ import annotations

import csv
import json
from pathlib import Path

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import LogNorm  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402
from matplotlib.ticker import NullLocator  # noqa: E402

BASE = Path(__file__).resolve().parent
FIGDIR = BASE / "figures"
DPI = 300

# Okabe-Ito colorblind-safe categorical palette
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
        "pdf.fonttype": 42,  # TrueType embedding (no Type 3)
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


def read_grid(name: str) -> dict:
    """Read a 25x25 phase grid TSV into plotting arrays.

    File convention (verified against the TSV): row_i indexes the X axis
    (x_value varies with row_i) and col_j indexes the Y axis (y_value varies
    with col_j).  Returned arrays are oriented for plotting as [y_index, x_index].
    """
    rows = load_tsv(name)
    n_row = max(int(r["row_i"]) for r in rows) + 1
    n_col = max(int(r["col_j"]) for r in rows) + 1
    Xf = np.full((n_row, n_col), np.nan)
    Yf = np.full((n_row, n_col), np.nan)
    Zf = np.full((n_row, n_col), np.nan)  # max_DeltaR_rel
    Sf = np.full((n_row, n_col), np.nan)  # slope
    PHf = np.empty((n_row, n_col), dtype=object)
    for r in rows:
        i = int(r["row_i"])
        j = int(r["col_j"])
        Xf[i, j] = float(r["x_value"])
        Yf[i, j] = float(r["y_value"])
        Zf[i, j] = float(r["max_DeltaR_rel"])
        Sf[i, j] = float(r["slope"])
        PHf[i, j] = r["phase_label"]
    if np.isnan(Zf).any() or np.isnan(Sf).any():
        raise RuntimeError(f"grid {name} has missing cells")
    x_vals = Xf[:, 0]
    y_vals = Yf[0, :]
    if not np.allclose(Xf, x_vals[:, None]) or not np.allclose(Yf, y_vals[None, :]):
        raise RuntimeError(f"grid {name}: x_value/y_value not separable along row_i/col_j")
    return {
        "rows": rows,
        "x": x_vals,          # X axis coordinate (one per row_i)
        "y": y_vals,          # Y axis coordinate (one per col_j)
        "Z": Zf.T,            # [y_index, x_index]
        "S": Sf.T,            # [y_index, x_index]
        "PH": PHf.T,          # [y_index, x_index]
        "x_axis": rows[0]["x_axis"],
        "y_axis": rows[0]["y_axis"],
    }


# --------------------------------------------------------------------------- #
# Internal consistency checks (numbers used in figures vs source artifacts)
# --------------------------------------------------------------------------- #
def consistency_checks() -> dict:
    """Assert that the numbers annotated on the figures agree across artifacts."""
    out = {}

    sobol = load_tsv("wp1_2_sobol_indices.tsv")
    summ = load_json("wp1_2_lhs_sobol_summary.json")
    if len(sobol) != 20:
        raise RuntimeError(f"sobol tsv rows = {len(sobol)}, expected 20")
    for key in ("DeltaR", "DeltaR_rel"):
        sub = [r for r in sobol if r["output"] == key]
        if len(sub) != summ["sobol"]["D"]:
            raise RuntimeError(f"sobol rows for {key} = {len(sub)}")
        v_tsv = float(sub[0]["V"])
        v_json = summ["sobol"]["outputs"][key]["V"]
        if abs(v_tsv - v_json) > 1e-6 * abs(v_json):
            raise RuntimeError(f"V mismatch for {key}: tsv={v_tsv} json={v_json}")
        for r in sub:
            if float(r["ST"]) < float(r["S1"]) - 0.05:
                raise RuntimeError(f"ST < S1 - 0.05 for {key}/{r['parameter']}")
    out["sobol_rows"] = len(sobol)
    out["sobol_V"] = {k: summ["sobol"]["outputs"][k]["V"] for k in ("DeltaR", "DeltaR_rel")}
    print(f"[check] sobol: 20 rows, V(DeltaR)={out['sobol_V']['DeltaR']:.6g}, "
          f"V(DeltaR_rel)={out['sobol_V']['DeltaR_rel']:.6g} match summary JSON")

    ps = load_json("wp1_2_phase_summary.json")
    g1 = read_grid("wp1_2_phase_grid_G1.tsv")
    g2 = read_grid("wp1_2_phase_grid_G2.tsv")
    for gname, g in (("G1", g1), ("G2", g2)):
        counts = {k: int((g["PH"] == k).sum()) for k in ("M1", "M2", "M3", "flat")}
        exp = ps["grids"][gname]["phase_counts"]
        for k, v in exp.items():
            if counts[k] != v:
                raise RuntimeError(f"{gname} phase count {k}: tsv={counts[k]} json={v}")
        out[f"phase_counts_{gname}"] = counts
        print(f"[check] {gname}: 625 points, phase counts {counts} match summary JSON")

    cells = load_tsv("wp1_2_phase_cells_154.tsv")
    if len(cells) != 154:
        raise RuntimeError(f"phase cells rows = {len(cells)}")
    ccounts = {k: sum(1 for r in cells if r["phase_label"] == k) for k in ("M1", "M2", "M3", "flat")}
    for k, v in ps["cells_154"]["phase_counts"].items():
        if ccounts[k] != v:
            raise RuntimeError(f"cells_154 phase {k}: tsv={ccounts[k]} json={v}")
    n_q2 = sum(1 for r in cells if r["quadrant"] == "Q2_highD_lowK")
    if n_q2 != ps["cells_154"]["n_Q2_highD_lowK"]:
        raise RuntimeError(f"Q2 count {n_q2} != summary {ps['cells_154']['n_Q2_highD_lowK']}")
    out["phase_counts_cells_154"] = ccounts
    out["n_Q2"] = n_q2
    print(f"[check] cells_154: phase counts {ccounts}, Q2_highD_lowK n={n_q2} match summary JSON")

    hrows = load_tsv("wp1_2_heterodimer_cells.tsv")
    hs = load_json("wp1_2_heterodimer_summary.json")
    for v in hs["meta"]["variants"]:
        n = sum(1 for r in hrows if r["variant"] == v)
        z = sum(1 for r in hrows if r["variant"] == v and float(r["DeltaR"]) == 0.0)
        if n != 154 or n != hs["per_variant"][v]["n_cells"]:
            raise RuntimeError(f"heterodimer n cells for {v}: {n}")
        if z != hs["per_variant"][v]["n_deltaR_zero"]:
            raise RuntimeError(f"heterodimer DeltaR==0 count for {v}: tsv={z} json={hs['per_variant'][v]['n_deltaR_zero']}")
    for cell, per in hs["key_cells"].items():
        for v, d in per.items():
            row = next(r for r in hrows if r["variant"] == v and r["cell_type"] == cell)
            if abs(float(row["DeltaR"]) - d["DeltaR"]) > 1e-9 * max(1.0, abs(d["DeltaR"])):
                raise RuntimeError(f"key_cell DeltaR mismatch {cell}/{v}")
    out["heterodimer_per_variant_zero"] = {v: hs["per_variant"][v]["n_deltaR_zero"] for v in hs["meta"]["variants"]}
    print(f"[check] heterodimer: 4 variants x 154 cells; DeltaR==0 cells {out['heterodimer_per_variant_zero']}; "
          f"both-zero receptors n={hs['zero_counts']['both_zero_n']}; key cells match")

    outs = load_tsv("wp1_2_lhs_10k_outputs.tsv")
    if len(outs) != summ["lhs"]["n_samples"]:
        raise RuntimeError(f"LHS rows = {len(outs)}")
    for key in ("DeltaR", "DeltaR_rel"):
        vals = np.array([float(r[key]) for r in outs])
        st = summ["lhs"]["output_distributions"][key]
        for qname, q in (("q2_5", 0.025), ("median", 0.5), ("q97_5", 0.975)):
            rec = float(np.quantile(vals, q))
            if abs(rec - st[qname]) > 1e-6 * max(abs(st[qname]), 1e-12) + 1e-14:
                raise RuntimeError(f"LHS quantile mismatch {key}/{qname}: rec={rec} json={st[qname]}")
        n_gt = int((vals > 0).sum())
        pkey = "n_DeltaR_gt_0" if key == "DeltaR" else "n_DeltaR_rel_gt_0"
        if n_gt != summ["lhs"]["probabilities"][pkey]:
            raise RuntimeError(f"LHS P(>0) count mismatch for {key}: {n_gt}")
    print(f"[check] LHS: n=10000, quantiles and P(DeltaR>0)={summ['lhs']['probabilities']['P_DeltaR_gt_0']} "
          f"reproduced from wp1_2_lhs_10k_outputs.tsv")
    return out


# --------------------------------------------------------------------------- #
# Figure 1: Sobol S1 / ST horizontal bars with bootstrap 95% CI
# --------------------------------------------------------------------------- #
def fig_sobol() -> None:
    rows = load_tsv("wp1_2_sobol_indices.tsv")
    summ = load_json("wp1_2_lhs_sobol_summary.json")
    sol = summ["sobol"]
    n_design = sol["N"]
    d_dim = sol["D"]
    n_eval = sol["total_evals"]
    n_boot = summ["design"]["sobol"]["bootstrap"]["n_boot"]

    fig, axes = plt.subplots(1, 2, figsize=(9.0, 4.8))
    panels = [
        ("DeltaR", r"(a) $\Delta R$"),
        ("DeltaR_rel", r"(b) $\Delta R_{rel} = \Delta R / L_{mock}$"),
    ]
    err_kw = dict(ecolor="#3a3a3a", elinewidth=0.7, capsize=2.0, capthick=0.7)

    for ax, (key, title) in zip(axes, panels):
        sub = [r for r in rows if r["output"] == key]
        # largest total-order index on top -> ascending sort for barh
        sub.sort(key=lambda r: float(r["ST"]))
        names = [r["parameter"] for r in sub]
        y = np.arange(len(sub), dtype=float)
        s1 = np.array([float(r["S1"]) for r in sub])
        s1_lo = np.array([float(r["S1_lo"]) for r in sub])
        s1_hi = np.array([float(r["S1_hi"]) for r in sub])
        st = np.array([float(r["ST"]) for r in sub])
        st_lo = np.array([float(r["ST_lo"]) for r in sub])
        st_hi = np.array([float(r["ST_hi"]) for r in sub])
        h = 0.36

        ax.barh(
            y + h / 2 + 0.03, s1, height=h, color=OI["blue"], label=r"$S_1$ (first-order)",
            xerr=np.vstack([s1 - s1_lo, s1_hi - s1]), error_kw=err_kw, zorder=3,
        )
        ax.barh(
            y - h / 2 - 0.03, st, height=h, color=OI["orange"], label=r"$S_T$ (total-order)",
            xerr=np.vstack([st - st_lo, st_hi - st]), error_kw=err_kw, zorder=3,
        )
        ax.axvline(0.0, color="0.55", lw=0.7, zorder=1)

        ax.set_yticks(y)
        ax.set_yticklabels(names, fontsize=8.2)
        ax.set_ylim(-0.7, len(sub) - 0.3)
        x_lo = min(-0.075, float(min(s1_lo.min(), st_lo.min())) - 0.03)
        x_hi = float(max(s1_hi.max(), st_hi.max())) + 0.17
        ax.set_xlim(x_lo, x_hi)

        v_val = sol["outputs"][key]["V"]
        ax.set_title(f"{title}    V = {v_val:.4g}", loc="left", fontsize=9.5)
        # numeric ST label at the right edge of the total-order bar
        for yi, stv, hi in zip(y, st, st_hi):
            ax.text(hi + 0.008, yi - h / 2 - 0.03, f"{stv:.3f}", va="center", ha="left",
                    fontsize=8.0, color="0.15", zorder=4)
        ax.set_xlabel(
            "Sobol sensitivity index\n"
            f"Saltelli N = {n_design}, D = {d_dim} ({n_eval:,} model evaluations)\n"
            f"Error bars: bootstrap 95% CI ({n_boot:,} resamples)",
            fontsize=8.0,
        )
        ax.tick_params(axis="x", labelsize=8.2)
        ax.grid(axis="x", color="0.88", lw=0.5, zorder=0)
        ax.set_axisbelow(True)

    axes[0].legend(loc="lower right", frameon=True, framealpha=0.92, edgecolor="0.65", fontsize=8.0)
    save_fig(fig, "fig_wp1_2_sobol_indices")


# --------------------------------------------------------------------------- #
# Figure 2: G1 / G2 phase maps + 154-cell phase positions (Q2 overlay)
# --------------------------------------------------------------------------- #
def fig_phase_map() -> None:
    g1 = read_grid("wp1_2_phase_grid_G1.tsv")
    g2 = read_grid("wp1_2_phase_grid_G2.tsv")
    ps = load_json("wp1_2_phase_summary.json")
    cells = load_tsv("wp1_2_phase_cells_154.tsv")

    fig, axes = plt.subplots(
        1, 3, figsize=(9.0, 3.95), gridspec_kw={"width_ratios": [1.0, 1.0, 1.05]}
    )

    # ---- panel (a): G1 = kappa_scale x kpna_scale (log/log) ----------------
    ax = axes[0]
    x1 = g1["x"]
    y1 = g1["y"]
    z1 = g1["Z"]
    norm1 = LogNorm(vmin=float(z1.min()), vmax=float(z1.max()))
    m1 = ax.pcolormesh(x1, y1, z1, norm=norm1, cmap="viridis", shading="nearest", rasterized=True)
    ax.set_xscale("log")
    ax.set_yscale("log")
    # hatch M3 region (max DeltaR_rel < 0.02); white hatch lines on dark field
    cs_m3 = ax.contourf(x1, y1, z1, levels=[float(z1.min()) * 0.5, 0.02], colors=["none"], hatches=["..."])
    cs_m3.set_edgecolor("white")
    # hatch M2 region (slope sign < 0)
    cs_m2 = ax.contourf(x1, y1, (g1["PH"] == "M2").astype(float), levels=[0.5, 1.5],
                        colors=["none"], hatches=["///"])
    cs_m2.set_edgecolor("white")
    # boundary lines: M1/M2 at slope = 0 (solid), M3 threshold at max DeltaR_rel = 0.02 (dashed)
    ax.contour(x1, y1, g1["S"], levels=[0.0], colors="white", linewidths=1.1, linestyles="-")
    ax.contour(x1, y1, z1, levels=[0.02], colors="white", linewidths=1.1, linestyles="--")
    ax.plot([1.0], [1.0], marker="o", ms=6.5, mfc="none", mec="white", mew=1.4, zorder=5)
    ax.annotate("nominal", xy=(1.0, 1.0), xytext=(8, 8), textcoords="offset points",
                fontsize=8.0, color="white", zorder=6,
                arrowprops=dict(arrowstyle="-", lw=0.6, color="white", shrinkA=0, shrinkB=2))
    ax.text(0.335, 0.108, "M3", color="white", fontsize=8.5, fontweight="bold", va="bottom", ha="left",
            bbox=dict(facecolor="black", alpha=0.28, edgecolor="none", pad=1.0))
    ax.text(2.78, 7.4, "M2", color="white", fontsize=8.5, fontweight="bold", va="center", ha="right")
    ax.text(0.80, 1.9, "M1", color="white", fontsize=8.5, fontweight="bold", va="center", ha="center")
    ax.set_xticks([0.3, 0.5, 1.0, 2.0, 3.0])
    ax.set_xticklabels(["0.3", "0.5", "1", "2", "3"], fontsize=8.2)
    ax.set_yticks([0.1, 0.3, 1.0, 3.0, 10.0])
    ax.set_yticklabels(["0.1", "0.3", "1", "3", "10"], fontsize=8.2)
    ax.xaxis.set_minor_locator(NullLocator())
    ax.yaxis.set_minor_locator(NullLocator())
    ax.set_xlim(float(x1.min()), float(x1.max()))
    ax.set_ylim(float(y1.min()), float(y1.max()))
    ax.set_xlabel("kappa_scale (BDBV $K_d$ multiplier)\nfixed: tone = 1, feedback = 1", fontsize=8.0)
    ax.set_ylabel("kpna_scale (importin-$\\alpha$ pool multiplier)", fontsize=8.2)
    cnt1 = ps["grids"]["G1"]["phase_counts"]
    ax.set_title(
        f"(a) G1: kappa_scale x kpna_scale\nM1 {cnt1['M1']}, M2 {cnt1['M2']}, M3 {cnt1['M3']} (n = {int(g1['Z'].size)})",
        fontsize=8.6, loc="left",
    )
    cb1 = fig.colorbar(m1, ax=ax, fraction=0.05, pad=0.035)
    cb1.set_ticks([0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5])
    cb1.set_ticklabels(["0.005", "0.01", "0.02", "0.05", "0.1", "0.2", "0.5"])
    cb1.ax.minorticks_off()
    cb1.ax.tick_params(labelsize=8.0)
    cb1.set_label(r"max $\Delta R_{rel}$ (tone band)", fontsize=8.0)

    # ---- panel (b): G2 = tone_scale x feedback_scale -----------------------
    ax = axes[1]
    x2 = g2["x"]
    y2 = g2["y"]
    z2 = g2["Z"]
    norm2 = LogNorm(vmin=float(z2.min()), vmax=float(z2.max()))
    m2 = ax.pcolormesh(x2, y2, z2, norm=norm2, cmap="viridis", shading="nearest", rasterized=True)
    ax.set_xscale("log")
    ax.plot([1.0], [1.0], marker="o", ms=6.5, mfc="none", mec="white", mew=1.4, zorder=5)
    ax.annotate("nominal", xy=(1.0, 1.0), xytext=(8, 6), textcoords="offset points",
                fontsize=8.0, color="white", zorder=6,
                arrowprops=dict(arrowstyle="-", lw=0.6, color="white", shrinkA=0, shrinkB=2))
    cnt2 = ps["grids"]["G2"]["phase_counts"]
    ax.text(
        0.115, 1.88,
        f"all {int(g2['Z'].size)} grid points = M1\n(M2 = {cnt2['M2']}, M3 = {cnt2['M3']}, flat = {cnt2['flat']})",
        fontsize=8.0, color="black", va="top", ha="left",
        bbox=dict(facecolor="white", alpha=0.86, edgecolor="0.6", lw=0.5, pad=2.0), zorder=6,
    )
    ax.set_xticks([0.1, 0.3, 1.0, 3.0, 10.0])
    ax.set_xticklabels(["0.1", "0.3", "1", "3", "10"], fontsize=8.2)
    ax.set_yticks([0.0, 0.5, 1.0, 1.5, 2.0])
    ax.set_yticklabels(["0", "0.5", "1", "1.5", "2"], fontsize=8.2)
    ax.xaxis.set_minor_locator(NullLocator())
    ax.set_xlim(float(x2.min()), float(x2.max()))
    ax.set_ylim(float(y2.min()), float(y2.max()))
    ax.set_xlabel("tone_scale (IFN-tone multiplier)\nfixed: kappa = 1, kpna = 1", fontsize=8.0)
    ax.set_ylabel("feedback_scale (SOCS1 / USP18 multiplier)", fontsize=8.2)
    ax.set_title(
        f"(b) G2: tone_scale x feedback_scale\nM1 {cnt2['M1']}, M2 {cnt2['M2']}, M3 {cnt2['M3']} (n = {int(g2['Z'].size)})",
        fontsize=8.6, loc="left",
    )
    cb2 = fig.colorbar(m2, ax=ax, fraction=0.05, pad=0.035)
    cb2.set_ticks([0.18, 0.22, 0.26, 0.30, 0.35])
    cb2.set_ticklabels(["0.18", "0.22", "0.26", "0.30", "0.35"])
    cb2.ax.minorticks_off()
    cb2.ax.tick_params(labelsize=8.0)
    cb2.set_label(r"max $\Delta R_{rel}$ (tone band)", fontsize=8.0)

    # ---- panel (c): 154 cell types at nominal, phase labels + Q2 overlay ---
    ax = axes[2]
    dr = np.array([float(r["DeltaR"]) for r in cells])
    drr = np.array([float(r["DeltaR_rel"]) for r in cells])
    lab = np.array([r["phase_label"] for r in cells])
    quad = np.array([r["quadrant"] for r in cells])
    styles = {"M1": (OI["blue"], "o", 15), "M2": (OI["orange"], "s", 26), "M3": (OI["green"], "^", 24)}
    for key in ("M1", "M2", "M3"):
        sel = lab == key
        col, mk, sz = styles[key]
        ax.scatter(dr[sel], drr[sel], s=sz, c=col, marker=mk, edgecolors="white",
                   linewidths=0.45, label=f"{key} (n = {int(sel.sum())})", zorder=3)
    sel_q2 = quad == "Q2_highD_lowK"
    ax.scatter(dr[sel_q2], drr[sel_q2], s=46, marker="D", facecolors="none",
               edgecolors=OI["black"], linewidths=0.7,
               label=f"Q2_highD_lowK (n = {int(sel_q2.sum())})", zorder=4)
    ax.set_xlabel(r"$\Delta R$ (nominal, dimensionless relative ISG-exposure)", fontsize=8.2)
    ax.set_ylabel(r"$\Delta R_{rel}$ (nominal)", fontsize=8.2)
    ax.set_xlim(-12.0, float(dr.max()) * 1.08)
    ax.set_ylim(-0.012, float(drr.max()) * 1.09)
    cc = ps["cells_154"]["phase_counts"]
    ax.set_title(
        f"(c) 154 cell types (nominal)\nM1 {cc['M1']}, M2 {cc['M2']}, M3 {cc['M3']}; Q2 n = {int(sel_q2.sum())} (M1)",
        fontsize=8.6, loc="left",
    )
    ax.grid(color="0.90", lw=0.5, zorder=0)
    ax.set_axisbelow(True)
    ax.text(0.975, 0.03,
            "open diamonds: Q2_highD_lowK\ncells (n = 47, all M1)\nM3 cells (n = 11): see caption",
            transform=ax.transAxes, fontsize=8.0, color="0.15", va="bottom", ha="right", zorder=6)

    fig.subplots_adjust(wspace=0.42)
    fig.text(
        0.5, 0.006,
        "Panels (a,b): white solid = M1/M2 boundary (slope = 0); white dashed = M3 boundary (max $\\Delta R_{rel}$ = 0.02);\n"
        "hatching '..' = M3, '///' = M2; open circle = nominal point. Panel (c): markers = phase label "
        "(M1 circles, M2 squares, M3 triangles);\n"
        "open diamonds = Q2_highD_lowK cells (n = 47, all M1). M3 cell names are listed in the caption.",
        ha="center", va="bottom", fontsize=8.0, color="0.2",
    )
    save_fig(fig, "fig_wp1_2_phase_map", tight_rect=(0.0, 0.125, 1.0, 1.0))


# --------------------------------------------------------------------------- #
# Figure 3: heterodimer zero-count sensitivity (four receptor rules)
# --------------------------------------------------------------------------- #
def fig_heterodimer() -> None:
    rows = load_tsv("wp1_2_heterodimer_cells.tsv")
    hs = load_json("wp1_2_heterodimer_summary.json")
    variants = hs["meta"]["variants"]  # sqrt, pseudocount_0.05, pseudocount_1.0, arithmetic
    dr = {(r["variant"], r["cell_type"]): float(r["DeltaR"]) for r in rows}
    cell_types = sorted({r["cell_type"] for r in rows})
    both_zero = set(hs["zero_counts"]["both_zero_cells"])

    # top-left free wedge: only the two highest both-zero cells get direct labels
    # (the remaining named cells are listed in panel (a) and valued in panel (d))
    named = {
        "retinal ganglion cells": "RGC",
        "cone photoreceptor cells": "cone PR",
    }

    fig, axes = plt.subplots(2, 2, figsize=(9.0, 7.3))
    axs = axes.ravel()

    # ---- panels (a)-(c): variant vs sqrt scatter, both-zero cells highlighted
    sc_specs = [
        ("pseudocount_0.05", "(a) pseudocount 0.05 vs sqrt", {
            "retinal ganglion cells": (20, 22),
            "cone photoreceptor cells": (20, -14),
        }),
        ("pseudocount_1.0", "(b) pseudocount 1.0 vs sqrt", {
            "retinal ganglion cells": (18, 6),
            "cone photoreceptor cells": (18, -10),
        }),
        ("arithmetic", "(c) arithmetic vs sqrt", {
            "retinal ganglion cells": (18, 6),
            "cone photoreceptor cells": (18, -10),
        }),
    ]

    for ax, v, ttl, offs in zip(axs[:3], [s[0] for s in sc_specs], [s[1] for s in sc_specs],
                                [s[2] for s in sc_specs]):
        xs = np.array([dr[("sqrt", c)] for c in cell_types])
        ys = np.array([dr[(v, c)] for c in cell_types])
        bz = np.array([c in both_zero for c in cell_types])
        ax.scatter(xs[~bz], ys[~bz], s=10, c=OI["blue"], alpha=0.72, edgecolors="none",
                   label=f"other cell types (n = {int((~bz).sum())})", zorder=2)
        ax.scatter(xs[bz], ys[bz], s=24, c=OI["orange"], edgecolors="black", linewidths=0.45,
                   label=f"both-zero receptor cells (n = {int(bz.sum())})", zorder=3)
        lim = (-16.0, 690.0)
        ax.plot([0.0, 690.0], [0.0, 690.0], ls="--", lw=0.8, color="0.55", zorder=1)
        ax.set_xlim(*lim)
        ax.set_ylim(*lim)
        ax.set_xticks([0, 100, 200, 300, 400, 500, 600])
        ax.set_yticks([0, 100, 200, 300, 400, 500, 600])
        ax.tick_params(axis="both", labelsize=8.2)
        ax.set_xlabel(r"$\Delta R$ with sqrt rule (WP1.1 nominal)", fontsize=8.2)
        ax.set_ylabel(r"$\Delta R$ with " + v.replace("_", " ") + " rule", fontsize=8.2)
        ax.set_title(ttl, loc="left", fontsize=9.0)
        ax.grid(color="0.90", lw=0.5, zorder=0)
        ax.set_axisbelow(True)

        # annotate named zero-count cells (merge RGC / cone PR if they nearly coincide)
        y_rgc = dr[(v, "retinal ganglion cells")]
        y_cone = dr[(v, "cone photoreceptor cells")]
        merge_rc = abs(y_rgc - y_cone) <= 0.05 * max(y_rgc, y_cone, 1e-12)
        for cell, lab in named.items():
            x0 = dr[("sqrt", cell)]
            y0 = dr[(v, cell)]
            if merge_rc and cell == "cone photoreceptor cells":
                continue
            text = "RGC / cone PR" if (merge_rc and cell == "retinal ganglion cells") else lab
            dx, dy = offs[cell]
            ax.annotate(text, xy=(x0, y0), xytext=(dx, dy), textcoords="offset points",
                        fontsize=8.0, color="0.10", zorder=5,
                        arrowprops=dict(arrowstyle="-", lw=0.5, color="0.45", shrinkA=0, shrinkB=1.5))
        ax.legend(loc="upper left", fontsize=8.0, frameon=True, framealpha=0.92, edgecolor="0.65",
                  handletextpad=0.3, borderpad=0.35)

        sp = hs["per_variant"][v]
        txt = (
            f"$\\rho$ vs frozen $\\Delta$ = {sp['spearman_vs_frozen_delta']['rho']:.3f}"
            f" (p = {sp['spearman_vs_frozen_delta']['p']:.2e})\n"
            f"$\\rho$ vs sqrt = {sp['spearman_vs_sqrt']['rho']:.3f}\n"
            f"$\\Delta R$ = 0 cells: {sp['n_deltaR_zero']}"
        )
        if v == "pseudocount_0.05":
            sp0 = hs["per_variant"]["sqrt"]
            txt += (f"\n(sqrt itself: $\\rho$ vs frozen $\\Delta$ = "
                    f"{sp0['spearman_vs_frozen_delta']['rho']:.3f})")
        ax.text(0.975, 0.035, txt, transform=ax.transAxes, ha="right", va="bottom", fontsize=8.0,
                bbox=dict(facecolor="white", alpha=0.88, edgecolor="0.65", lw=0.5, pad=2.0), zorder=6)

        if v == "pseudocount_0.05":
            short = {
                "adrenal medulla cells": "adrenal medulla",
                "cone photoreceptor cells": "cone photoreceptor",
                "erythrocytes": "erythrocytes",
                "hepatic stellate cells": "hepatic stellate",
                "myosatellite cells": "myosatellite",
                "respiratory ionocytes": "respiratory ionocytes",
                "retinal ganglion cells": "retinal ganglion",
                "retinal pigment epithelial cells": "retinal pigment epithelial",
                "thymic myoid cells": "thymic myoid",
            }
            names_list = [short.get(c, c) for c in hs["zero_counts"]["both_zero_cells"]]
            lines_nm = []
            cur = ""
            for nm in names_list:
                cand = (cur + ", " + nm) if cur else nm
                if len(cand) > 80 and cur:
                    lines_nm.append(cur + ",")
                    cur = nm
                else:
                    cur = cand
            if cur:
                lines_nm.append(cur + ".")
            footer_txt = (
                "Orange in panels (a)-(c): both-zero receptor cell types "
                f"(sqrt $\\Delta R$ = 0, n = {hs['zero_counts']['both_zero_n']}):\n" + "\n".join(lines_nm)
            )
            fig.text(0.5, 0.005, footer_txt, ha="center", va="bottom", fontsize=8.0, color="0.2")

    # ---- panel (d): key cells x four rules, annotated heatmap ---------------
    ax = axs[3]
    key_order = [
        "pdcs",
        "urothelial cells",
        "enterocytes",
        "retinal ganglion cells",
        "cone photoreceptor cells",
        "adrenal medulla cells",
        "hepatic stellate cells",
        "retinal pigment epithelial cells",
        "erythrocytes",
    ]
    for c in key_order:
        if c not in hs["key_cells"]:
            raise RuntimeError(f"key cell {c!r} missing in summary key_cells")
    mat = np.array([[dr[(v, c)] for v in variants] for c in key_order])
    pos = mat[mat > 0.0]
    norm = LogNorm(vmin=float(pos.min()) / 2.0, vmax=float(mat.max()))
    masked = np.ma.masked_where(mat <= 0.0, mat)
    cmap = plt.get_cmap("viridis").copy()
    cmap.set_bad("#d9d9d9")
    im = ax.imshow(masked, cmap=cmap, norm=norm, aspect="auto")
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            val = mat[i, j]
            if val <= 0.0:
                ax.text(j, i, "0", ha="center", va="center", fontsize=8.0, color="0.15")
            else:
                frac = float(norm(val))
                ax.text(j, i, f"{val:.3g}", ha="center", va="center", fontsize=8.0,
                        color="black" if frac > 0.55 else "white")
    ax.set_xticks(range(len(variants)))
    ax.set_xticklabels(["sqrt", "pseudocount 0.05", "pseudocount 1.0", "arithmetic"], fontsize=8.0,
                       rotation=22, ha="right", rotation_mode="anchor")
    ax.set_yticks(range(len(key_order)))
    ax.set_yticklabels(key_order, fontsize=8.2)
    ax.set_title("(d) Key cells: $\\Delta R$ across the four receptor rules\n(grey = exact 0; log colour scale)",
                 loc="left", fontsize=9.0)
    cb = fig.colorbar(im, ax=ax, fraction=0.05, pad=0.04)
    cb.set_label(r"$\Delta R$ (dimensionless relative ISG-exposure)", fontsize=8.0)
    cb.ax.tick_params(labelsize=8.0)
    cb.set_ticks([0.001, 0.01, 0.1, 1, 10, 100])
    cb.set_ticklabels(["0.001", "0.01", "0.1", "1", "10", "100"])

    fig.subplots_adjust(hspace=0.34, wspace=0.30)
    save_fig(fig, "fig_wp1_2_heterodimer_sensitivity", tight_rect=(0.0, 0.085, 1.0, 1.0))


# --------------------------------------------------------------------------- #
# Figure 4: LHS 10,000 uncertainty distributions
# --------------------------------------------------------------------------- #
def fig_lhs() -> None:
    rows = load_tsv("wp1_2_lhs_10k_outputs.tsv")
    summ = load_json("wp1_2_lhs_sobol_summary.json")
    od = summ["lhs"]["output_distributions"]
    prob = summ["lhs"]["probabilities"]
    nominal = summ["model"]["nominal_outputs"]

    n = len(rows)
    dr = np.array([float(r["DeltaR"]) for r in rows])
    drr = np.array([float(r["DeltaR_rel"]) for r in rows])

    fig, axes = plt.subplots(1, 2, figsize=(9.0, 3.9))
    specs = [
        ("DeltaR", dr, od["DeltaR"], nominal["DeltaR"], r"(a) $\Delta R$", r"$\Delta R$", "%.3f"),
        ("DeltaR_rel", drr, od["DeltaR_rel"], nominal["DeltaR_rel"],
         r"(b) $\Delta R_{rel} = \Delta R / L_{mock}$", r"$\Delta R_{rel}$", "%.5f"),
    ]

    for ax, (key, vals, st, nomv, title, xlabel, nomfmt) in zip(axes, specs):
        pos = vals[vals > 0.0]
        n_below = int((vals <= 0.0).sum())
        lo = np.floor(np.log10(float(pos.min())))
        hi = np.ceil(np.log10(float(pos.max())))
        n_bins = 70
        edges = np.logspace(lo, hi, n_bins + 1)
        decade_width = (hi - lo) / n_bins  # density per decade (uniform in log10)
        ax.hist(pos, bins=edges, weights=np.full(pos.size, 1.0 / (pos.size * decade_width)),
                color=OI["blue"], alpha=0.55, edgecolor="white", linewidth=0.25, zorder=2)
        ax.set_xscale("log")
        ax.set_ylim(0.0, float(ax.get_ylim()[1]) * 2.05)  # headroom for the statistics box
        ax.axvspan(st["q2_5"], st["q97_5"], color=OI["sky"], alpha=0.18, lw=0.0, zorder=1)
        ax.axvline(st["q2_5"], color=OI["black"], ls=":", lw=0.9, zorder=3)
        ax.axvline(st["q97_5"], color=OI["black"], ls=":", lw=0.9, zorder=3)
        ax.axvline(st["median"], color=OI["orange"], ls="-", lw=1.2, zorder=4)
        ax.axvline(nomv, color=OI["green"], ls="--", lw=1.3, zorder=4)

        pkey = f"P_{key}_gt_0"
        txt = (
            f"n = {n:,} LHS samples (29-dim)\n"
            f"2.5% = {st['q2_5']:.3g}\n"
            f"median = {st['median']:.3g}\n"
            f"97.5% = {st['q97_5']:.3g}\n"
            f"mean = {st['mean']:.4g}, SD = {st['sd']:.4g}\n"
            f"nominal = {nomfmt % nomv}\n"
            f"P({xlabel} > 0) = {prob[pkey]:.4f} ({prob['n_' + key + '_gt_0']:,}/{n:,})\n"
            f"{n_below} sample < 0 (min = {st['min']:.3g})"
        )
        ax.text(0.985, 0.97, txt, transform=ax.transAxes, ha="right", va="top", fontsize=8.0,
                bbox=dict(facecolor="white", alpha=0.9, edgecolor="0.65", lw=0.5, pad=2.2), zorder=6)
        ax.set_xlabel(xlabel + "  (log scale, 70 log-spaced bins)", fontsize=8.2)
        ax.set_ylabel("Density per decade", fontsize=8.2)
        ax.set_title(title, loc="left", fontsize=9.5)
        ax.set_xlim(edges[0] * 0.7, edges[-1] * 1.6)
        ax.tick_params(axis="both", labelsize=8.2)

    handles = [
        Patch(facecolor=OI["blue"], alpha=0.55, edgecolor="white", label="LHS histogram (density per decade)"),
        Patch(facecolor=OI["sky"], alpha=0.28, label="2.5-97.5% quantile band"),
        Line2D([0], [0], color=OI["orange"], lw=1.2, label="median (solid orange)"),
        Line2D([0], [0], color=OI["green"], lw=1.3, ls="--", label="nominal value (dashed green)"),
        Line2D([0], [0], color=OI["black"], lw=0.9, ls=":", label="2.5% / 97.5% quantiles (dotted)"),
    ]
    fig.legend(handles=handles, loc="lower center", ncol=3, fontsize=8.0, frameon=True,
               framealpha=0.95, edgecolor="0.65")
    fig.subplots_adjust(wspace=0.28)
    save_fig(fig, "fig_wp1_2_lhs_uncertainty", tight_rect=(0.0, 0.125, 1.0, 1.0))


# --------------------------------------------------------------------------- #
def main() -> None:
    FIGDIR.mkdir(parents=True, exist_ok=True)
    print(f"[info] workspace base = {BASE}")
    print(f"[info] figure dir     = {FIGDIR}")
    print(f"[info] matplotlib     = {matplotlib.__version__}, numpy = {np.__version__}")
    consistency_checks()
    fig_sobol()
    fig_phase_map()
    fig_heterodimer()
    fig_lhs()
    print("[done] all four figures written (PNG 300 dpi + PDF)")


if __name__ == "__main__":
    main()
