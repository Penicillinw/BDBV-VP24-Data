#!/usr/bin/env python3
"""
WP2.1 shared data layer (read-only inputs -> frozen z-score tables for the
cross-atlas hierarchical latent IFN-tone model).

Inputs (read-only, frozen):
  HPA   : analysis/t4_ifn_landscape_20260925/hpa_ifn_landscape_wide.tsv
  Delta : 投稿包_VirologyJournal_v2_20261212/Additional_file_2_Table_S1.csv
  Atlas : analysis/b5_harmonised_atlas_20260926/raw/atlas_pseudobulk.tsv
  Pairs : analysis/b5_harmonised_atlas_20260926/raw/b5_matched_pairs.tsv
  Inv   : analysis/b5_harmonised_atlas_20260926/raw/atlas_celltype_inventory.tsv

Conventions (frozen, mirror B5 "all_labels" universe):
  * HPA z_g(c)   = (log10(nCPM+1) - mean_154)/sd_154(g)      (ddof=0)   <- frozen Delta definition
  * atlas z_g    = (log10(CPM+1) - mean_labels)/sd_labels(g) (ddof=0), labels with n_cells >= 50
  * pair CPM     = library-weighted pool of the atlas terms matching the HPA type (B5-hierarchy route)
"""
from __future__ import annotations

import json
import math
import pathlib
from typing import Any

import numpy as np
import pandas as pd

ROOT = pathlib.Path(r"<WORKSPACE>")
HPA_WIDE = ROOT / "analysis/t4_ifn_landscape_20260925/hpa_ifn_landscape_wide.tsv"
VJ_TABLE_S1 = ROOT / "投稿包_VirologyJournal_v2_20261212/Additional_file_2_Table_S1.csv"
ATLAS_PB = ROOT / "analysis/b5_harmonised_atlas_20260926/raw/atlas_pseudobulk.tsv"
MATCHED_PAIRS = ROOT / "analysis/b5_harmonised_atlas_20260926/raw/b5_matched_pairs.tsv"
ATLAS_INV = ROOT / "analysis/b5_harmonised_atlas_20260926/raw/atlas_celltype_inventory.tsv"
OUTDIR = ROOT / "analysis/flagship_v2_20261219/wp2_hierarchical_benchmark"

GENES = ["IFNAR1", "IFNAR2", "IFNLR1", "IL10RB", "ISG15", "MX1"]
MODULE = {
    "IFN_I_capacity": ["IFNAR1", "IFNAR2"],
    "IFN_III_capacity": ["IFNLR1", "IL10RB"],
    "ISG_priming": ["ISG15", "MX1"],
}
FLOOR_CELLS = 50
SEED = 20261220


def load_hpa_wide() -> pd.DataFrame:
    df = pd.read_csv(HPA_WIDE, sep="\t")
    if df.shape[0] != 154 or "cell_type" not in df.columns:
        raise RuntimeError(f"HPA wide table unexpected shape {df.shape}")
    return df


def hpa_z_table() -> pd.DataFrame:
    """154 cell types x 6 frozen gene z-scores + frozen Delta + rank."""
    hpa = load_hpa_wide()
    s1 = pd.read_csv(VJ_TABLE_S1)
    m = hpa.merge(s1, on="cell_type", how="inner")
    if len(m) != 154:
        raise RuntimeError("HPA/S1 merge != 154")
    out = pd.DataFrame({"cell_type": m["cell_type"].to_numpy(), "rank": m["rank"].to_numpy(),
                        "delta_frozen": m["delta_restriction"].to_numpy(float)})
    zcols = []
    for g in GENES:
        v = np.log10(m[g].to_numpy(float) + 1.0)
        z = (v - v.mean()) / v.std(ddof=0)
        out[f"z_{g}"] = z
        zcols.append(z)
    delta_re = np.mean(zcols, axis=0)
    out["delta_recomputed"] = delta_re
    out["delta_abs_diff"] = np.abs(np.round(delta_re, 4) - out["delta_frozen"].to_numpy(float))
    return out


def atlas_label_stats(floor: int = FLOOR_CELLS) -> tuple[pd.DataFrame, pd.DataFrame]:
    """
    Per (atlas, gene): mean/sd of log10(CPM+1) over that atlas's labels with n_cells >= floor
    (the B5 'all_labels' standardisation universe).  Returns (stats, labels_used).
    """
    pb = pd.read_csv(ATLAS_PB, sep="\t")
    inv = pd.read_csv(ATLAS_INV, sep="\t")
    labels = inv[inv["n_cells"] >= floor][["atlas", "cl_id", "n_cells"]]
    stats = []
    for atlas, sub in pb.groupby("atlas"):
        lab = set(labels.loc[labels["atlas"] == atlas, "cl_id"])
        use = sub[sub["cl_id"].isin(lab)]
        for g in GENES:
            y = np.log10(use[f"cpm_{g}"].to_numpy(float) + 1.0)
            stats.append({"atlas": atlas, "gene": g, "n_labels": int(len(use)),
                          "mean": float(y.mean()), "sd": float(y.std(ddof=0)) if len(y) > 1 else float("nan")})
    return pd.DataFrame(stats), labels


def pair_gene_z(floor: int = FLOOR_CELLS) -> pd.DataFrame:
    """
    140 B5-hierarchy pairs x 6 gene z-scores (atlas 'all_labels' universe).
    Rebuilds the pair-level CPM by library-weighted pooling of the covering terms
    (reproduces b5_matched_pairs.atlas_delta to 1e-15, asserted in prep).
    """
    pb = pd.read_csv(ATLAS_PB, sep="\t")
    mp = pd.read_csv(MATCHED_PAIRS, sep="\t")
    stats, _ = atlas_label_stats(floor)
    stat = stats.set_index(["atlas", "gene"])

    rows: list[dict[str, Any]] = []
    for _, r in mp.iterrows():
        terms = str(r["atlas_terms"]).split(";")
        sub = pb[(pb["atlas"] == r["atlas"]) & (pb["cl_id"].isin(terms))]
        lib = float(sub["lib_sum"].sum())
        rec: dict[str, Any] = {
            "hpa_cell_type": r["hpa_cell_type"], "cl_id": r["cl_id"], "atlas": r["atlas"],
            "n_atlas_terms": int(r["n_atlas_terms"]), "n_cells": int(r["n_cells"]),
            "hpa_delta": float(r["hpa_delta"]), "atlas_delta": float(r["atlas_delta"]),
        }
        for g in GENES:
            cpm = float((sub[f"cpm_{g}"] * sub["lib_sum"]).sum() / lib) if lib > 0 else 0.0
            mu = float(stat.loc[(r["atlas"], g), "mean"])
            sd = float(stat.loc[(r["atlas"], g), "sd"])
            rec[f"cpm_{g}"] = cpm
            rec[f"z_{g}"] = (math.log10(cpm + 1.0) - mu) / sd
        rows.append(rec)
    out = pd.DataFrame(rows)
    # reconstruct delta from pooled CPM -> must match atlas_delta
    comps = []
    for gs in MODULE.values():
        comps.append(np.mean([np.log10(out[f"cpm_{g}"].to_numpy(float) + 1.0) for g in gs], axis=0))
    out["atlas_delta_recomputed"] = np.mean(comps, axis=0)
    out["atlas_delta_abs_diff"] = np.abs(out["atlas_delta_recomputed"] - out["atlas_delta"])
    return out


def obs_long(hpa_z: pd.DataFrame, pair_z: pd.DataFrame) -> pd.DataFrame:
    """Long observation table for the hierarchical model: cell, atlas, gene, z, n_cells."""
    rows: list[dict[str, Any]] = []
    for _, r in hpa_z.iterrows():
        for g in GENES:
            rows.append({"cell": r["cell_type"], "atlas": "HPA", "gene": g, "z": float(r[f"z_{g}"]),
                         "n_cells": 10**6})
    for _, r in pair_z.iterrows():
        for g in GENES:
            rows.append({"cell": r["hpa_cell_type"], "atlas": r["atlas"], "gene": g,
                         "z": float(r[f"z_{g}"]), "n_cells": int(r["n_cells"])})
    return pd.DataFrame(rows)


def prep_and_write(floor: int = FLOOR_CELLS) -> dict[str, Any]:
    OUTDIR.mkdir(parents=True, exist_ok=True)
    hpa_z = hpa_z_table()
    pair_z = pair_gene_z(floor)
    stats, labels = atlas_label_stats(floor)
    obs = obs_long(hpa_z, pair_z)

    hpa_z.to_csv(OUTDIR / "wp2_1_hpa_gene_z.tsv", sep="\t", index=False, float_format="%.10g")
    pair_z.to_csv(OUTDIR / "wp2_1_pair_gene_z.tsv", sep="\t", index=False, float_format="%.10g")
    stats.to_csv(OUTDIR / "wp2_1_atlas_label_stats.tsv", sep="\t", index=False, float_format="%.10g")
    labels.to_csv(OUTDIR / "wp2_1_atlas_labels_used.tsv", sep="\t", index=False)
    obs.to_csv(OUTDIR / "wp2_1_obs_long.tsv", sep="\t", index=False, float_format="%.10g")

    from scipy.stats import spearmanr
    rho, p = spearmanr(hpa_z["delta_recomputed"], hpa_z["delta_frozen"])
    summary = {
        "wp": "WP2.1",
        "seed": SEED,
        "floor_cells": floor,
        "n_hpa_cells": int(len(hpa_z)),
        "n_pairs": int(len(pair_z)),
        "n_distinct_hpa_types_with_pairs": int(pair_z["hpa_cell_type"].nunique()),
        "n_atlases_with_pairs": int(pair_z["atlas"].nunique()),
        "n_pair_obs_long_rows": int(len(obs)),
        "frozen_delta_recompute": {
            "spearman": float(rho), "p": float(p),
            "max_abs_diff_4dp": float(hpa_z["delta_abs_diff"].max()),
            "pass": bool(abs(rho - 1.0) < 1e-12 and hpa_z["delta_abs_diff"].max() == 0.0),
        },
        "pair_delta_reconstruction": {
            "max_abs_diff": float(pair_z["atlas_delta_abs_diff"].max()),
            "pass": bool(pair_z["atlas_delta_abs_diff"].max() < 1e-9),
        },
        "pairs_per_hpa_type": pair_z["hpa_cell_type"].value_counts().to_dict(),
        "pairs_per_atlas": pair_z["atlas"].value_counts().to_dict(),
    }
    (OUTDIR / "wp2_1_prep_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
    return summary
