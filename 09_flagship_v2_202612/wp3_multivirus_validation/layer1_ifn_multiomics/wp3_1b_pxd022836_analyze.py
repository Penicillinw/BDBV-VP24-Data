#!/usr/bin/env python3
"""WP3.1b: Analyze locally cached PXD022836 primary human GBM LFQ proteomics (*_proteins_full.tsv).

Maps SwissProt GN= gene symbols to HGNC, aggregates replicate LFQ(NSAF) and PSMs per (line, condition),
checks receptor/KPNA/ISG17 protein detection in primary human GBM, quantifies IFN-alpha (A) and
IFN-beta (B) vs Control (K) protein induction across 3821/5410/5222, and pairs line 3821 directly
with GSE163949 RNA-seq (explicitly flagging IFN-beta vs IFN-alpha2b ligand mismatch).
"""
from __future__ import annotations

import json
import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

HERE = Path("analysis/flagship_v2_20261219/wp3_multivirus_validation/layer1_ifn_multiomics")
DL_DIR = HERE / "downloads" / "pride" / "PXD022836"
DELTA6 = ["IFNAR1", "IFNAR2", "IFNLR1", "IL10RB", "ISG15", "MX1"]
KPNA3 = ["KPNA1", "KPNA5", "KPNA6"]
STAT_FB5 = ["STAT1", "STAT2", "IRF9", "SOCS1", "USP18"]
ISG17 = [
    "ISG15", "MX1", "MX2", "OAS1", "OAS2", "OAS3", "OASL", "IFIT1", "IFIT2", "IFIT3",
    "IFITM1", "IFITM3", "RSAD2", "IFI44", "IFI44L", "STAT1", "DDX58",
]
PANEL_ALL = set(DELTA6 + KPNA3 + STAT_FB5 + ISG17 + ["RIGI", "KPNA2", "KPNA3", "KPNA4", "IRF7", "IFIT5", "IFI6", "ISG20", "BST2", "TRIM25", "STAT3"])


def extract_gn(desc_or_db: str) -> str:
    m = re.search(r"\bGN=([A-Za-z0-9\-_]+)", str(desc_or_db))
    return m.group(1) if m else ""


def parse_sample(fname: str) -> tuple[str, str, str, str] | None:
    m = re.match(r"^(LUM2_\d+)_VG_(\d+)([KAB])_(\d+)_proteins_full\.tsv$", fname)
    if not m:
        return None
    return m.group(1), m.group(2), m.group(3), m.group(4)


def main() -> int:
    files = sorted(p for p in DL_DIR.glob("*_proteins_full.tsv") if p.stat().st_size > 10000)
    print(f"Found {len(files)} complete *_proteins_full.tsv files in {DL_DIR}")

    records = []
    meta_rows = []
    for fp in files:
        parsed = parse_sample(fp.name)
        if not parsed:
            continue
        run_id, line, cond, rep = parsed
        df = pd.read_csv(fp, sep="\t")
        # Extract gene symbol from dbname (SwissProt header) or description
        gns = df["dbname"].map(extract_gn)
        miss = gns == ""
        if miss.any():
            gns.loc[miss] = df.loc[miss, "description"].map(extract_gn)
        df["gene"] = gns
        df["gene"] = df["gene"].replace({"DDX58": "RIGI"})
        # Use LFQ(NSAF) numeric; keep PSMs as secondary
        for col in ("LFQ(NSAF)", "LFQ(SIn)", "LFQ(emPAI)", "PSMs"):
            df[col] = pd.to_numeric(df[col], errors="coerce").fillna(0.0)
        # Filter decoys if any
        df = df[~df["dbname"].astype(str).str.startswith(("DECOY_", "REV_", "CONT_"))]
        df_g = df[df["gene"] != ""].groupby("gene", as_index=False)[["LFQ(NSAF)", "PSMs"]].sum()
        n_pos_nsaf = int((df_g["LFQ(NSAF)"] > 0).sum())
        meta_rows.append({
            "file": fp.name, "run_id": run_id, "line": line, "cond": cond, "rep": int(rep),
            "n_genes": len(df_g), "n_nsaf_pos": n_pos_nsaf,
            "nsaf_cols_sample_nonzero": n_pos_nsaf > 0,
        })
        df_g["sample"] = f"{line}{cond}_{rep}"
        df_g["line"] = line
        df_g["cond"] = cond
        df_g["rep"] = int(rep)
        records.append(df_g)

    meta_df = pd.DataFrame(meta_rows).sort_values(["line", "cond", "rep"])
    print("\nSample inventory:")
    print(meta_df.groupby(["line", "cond"]).agg(n_runs=("rep", "count"), med_genes=("n_genes", "median"), med_nsaf_pos=("n_nsaf_pos", "median")).to_string())

    all_df = pd.concat(records, ignore_index=True)
    # Check whether LFQ(NSAF) is populated or all zero (fallback to PSM-normalized if zero)
    use_nsaf = (all_df["LFQ(NSAF)"] > 0).sum() > 1000
    metric = "LFQ(NSAF)" if use_nsaf else "PSMs_norm"
    print(f"\nPrimary quantitative metric: {metric} (nonzero LFQ(NSAF) rows={int((all_df['LFQ(NSAF)']>0).sum())})")

    if use_nsaf:
        all_df["val"] = all_df["LFQ(NSAF)"]
    else:
        tot = all_df.groupby("sample")["PSMs"].transform("sum")
        all_df["val"] = all_df["PSMs"] / tot.clip(lower=1.0)

    # Build wide gene x sample matrix (fill absent with 0.0 for presence/quantification)
    piv = all_df.pivot_table(index="gene", columns="sample", values="val", aggfunc="sum", fill_value=0.0)
    # Also PSM presence matrix
    piv_psm = all_df.pivot_table(index="gene", columns="sample", values="PSMs", aggfunc="sum", fill_value=0.0)

    # Scale to per-million (NSAF or PSMs_norm sums to ~1 per run) -> log2(val*1e6 + 1)
    col_sums = piv.sum(axis=0).clip(lower=1e-12)
    log2_pm = np.log2(piv.div(col_sums, axis=1) * 1e6 + 1.0)

    # 1. Detection audit for DELTA6, KPNA3, STAT_FB5, ISG17 across ALL 31 runs
    det_rows = []
    panel_check = sorted(set(DELTA6 + KPNA3 + STAT_FB5 + ISG17 + ["RIGI"]))
    for g in panel_check:
        g_key = "RIGI" if g == "DDX58" else g
        if g_key in piv_psm.index:
            psm_row = piv_psm.loc[g_key]
            n_det = int((psm_row > 0).sum())
            med_psm = float(psm_row[psm_row > 0].median()) if n_det > 0 else 0.0
            det_by_lc = {}
            for (ln, cd), grp in meta_df.groupby(["line", "cond"]):
                cols = [f"{ln}{cd}_{r}" for r in grp["rep"]]
                det_by_lc[f"{ln}{cd}"] = f"{int((psm_row[cols] > 0).sum())}/{len(cols)}"
        else:
            n_det = 0
            med_psm = 0.0
            det_by_lc = {}
        det_rows.append({
            "gene": g, "mapped_key": g_key,
            "runs_detected": n_det, "total_runs": piv_psm.shape[1],
            "median_psm_when_det": round(med_psm, 2),
            "in_DELTA6": g in DELTA6, "in_KPNA3": g in KPNA3, "in_ISG17": g in ISG17,
            "by_line_cond": json.dumps(det_by_lc),
        })
    det_df = pd.DataFrame(det_rows).drop_duplicates(subset=["mapped_key"])
    det_df.to_csv(HERE / "wp3_1b_pxd022836_panel_detection.tsv", sep="\t", index=False)

    receptors = ["IFNAR1", "IFNAR2", "IFNLR1", "IL10RB"]
    rec_det = {r: int(det_df.loc[det_df["mapped_key"] == r, "runs_detected"].iloc[0]) for r in receptors}
    kpna_det = {k: int(det_df.loc[det_df["mapped_key"] == k, "runs_detected"].iloc[0]) for k in KPNA3}
    print("\nReceptor detections (runs):", rec_det)
    print("KPNA1/5/6 detections (runs):", kpna_det)

    # 2. Within-line protein IFN induction (log2FC vs K) for pairs present in cache:
    #    3821: B vs K (IFN-beta vs Ctrl)
    #    5410: A vs K (note: no 5410K cached? check!), B vs A
    #    5222: A vs K (IFN-alpha vs Ctrl)
    pairs = []
    available = {(r["line"], r["cond"]): sorted(meta_df[(meta_df["line"] == r["line"]) & (meta_df["cond"] == r["cond"])]["rep"].tolist()) for _, r in meta_df[["line", "cond"]].drop_duplicates().iterrows()}
    print("\nAvailable (line, cond) -> reps:", available)

    prot_fc_tables = {}
    for ln in sorted(meta_df["line"].unique()):
        k_reps = available.get((ln, "K"), [])
        for trt, label in [("A", "IFNa"), ("B", "IFNb")]:
            t_reps = available.get((ln, trt), [])
            if k_reps and t_reps:
                k_cols = [f"{ln}K_{r}" for r in k_reps]
                t_cols = [f"{ln}{trt}_{r}" for r in t_reps]
                fc = log2_pm[t_cols].mean(axis=1) - log2_pm[k_cols].mean(axis=1)
                det_k = (piv_psm[k_cols] > 0).sum(axis=1)
                det_t = (piv_psm[t_cols] > 0).sum(axis=1)
                isg_genes = [g for g in ["ISG15", "MX1", "MX2", "OAS1", "OAS2", "OAS3", "OASL", "IFIT1", "IFIT2", "IFIT3", "IFITM1", "IFITM3", "RSAD2", "IFI44", "IFI44L", "STAT1", "RIGI"] if g in fc.index]
                isg_det = [g for g in isg_genes if (det_k[g] + det_t[g]) >= 1]
                isg_fc = fc.loc[isg_det]
                non_isg_fc = fc.loc[~fc.index.isin(isg_genes) & ((det_k + det_t) >= 2)]
                pairs.append({
                    "line": ln, "contrast": f"{trt}_vs_K ({label} vs Ctrl)",
                    "n_ctrl": len(k_reps), "n_trt": len(t_reps),
                    "n_isg17_detected": len(isg_det),
                    "isg17_median_log2fc": round(float(isg_fc.median()), 4) if len(isg_fc) else None,
                    "isg17_mean_log2fc": round(float(isg_fc.mean()), 4) if len(isg_fc) else None,
                    "isg17_pct_positive": round(float((isg_fc > 0).mean() * 100), 1) if len(isg_fc) else None,
                    "background_median_log2fc": round(float(non_isg_fc.median()), 4) if len(non_isg_fc) else None,
                    "top_isgs": {g: round(float(fc[g]), 3) for g in sorted(isg_det, key=lambda x: -fc[x])[:8]},
                })
                prot_fc_tables[f"{ln}_{trt}_vs_K"] = pd.DataFrame({
                    "gene": fc.index, "log2_fc_prot": fc.values,
                    "mean_ctrl": log2_pm[k_cols].mean(axis=1).values,
                    "mean_trt": log2_pm[t_cols].mean(axis=1).values,
                    "det_ctrl": det_k.values, "det_trt": det_t.values,
                })

    print("\nPrimary GBM protein IFN induction summaries:")
    for p in pairs:
        print(" ", p)

    # 3. Direct mRNA <-> Protein pairing for primary GBM line 3821 (GSE163949 IFN-a vs Mock vs PXD022836 IFN-b vs Ctrl!)
    rna_3821_res = None
    h3_map_path = HERE / "wp3_1_ensg_to_hgnc_map.tsv"
    gse163949_dir = HERE / "downloads" / "GSE163949"
    if "3821_B_vs_K" in prot_fc_tables and h3_map_path.exists() and gse163949_dir.exists():
        raw_files = sorted(gse163949_dir.glob("*3821*counts*.txt.gz"))
        if raw_files:
            emap = pd.read_csv(h3_map_path, sep="\t").set_index("ensg")["hgnc"].to_dict()
            rna_cols = {}
            for rf in raw_files:
                m = re.search(r"(3821[ak][123])", rf.name)
                if not m:
                    continue
                s = pd.read_csv(rf, sep="\t", header=None, names=["ensg", "cnt"])
                s = s[~s["ensg"].astype(str).str.startswith("__")]
                s["ensg_base"] = s["ensg"].astype(str).str.split(".").str[0]
                s["gene"] = s["ensg_base"].map(emap).replace({"DDX58": "RIGI"})
                s = s.dropna(subset=["gene"]).groupby("gene")["cnt"].sum()
                rna_cols[m.group(1)] = np.log2(s / s.sum().clip(lower=1.0) * 1e6 + 1.0)
            rdf = pd.DataFrame(rna_cols).fillna(0.0)
            a_cols = [c for c in rdf.columns if "3821a" in c]
            k_cols = [c for c in rdf.columns if "3821k" in c]
            if a_cols and k_cols:
                rdf["rna_log2fc"] = rdf[a_cols].mean(axis=1) - rdf[k_cols].mean(axis=1)
                rdf["rna_ctrl"] = rdf[k_cols].mean(axis=1)
                rdf["rna_trt"] = rdf[a_cols].mean(axis=1)
                pdf = prot_fc_tables["3821_B_vs_K"].set_index("gene")
                merged = rdf[["rna_log2fc", "rna_ctrl", "rna_trt"]].join(pdf, how="inner")
                # Filter to expressed & detected proteins (>= 2 runs in ctrl+trt)
                m_det = merged[(merged["det_ctrl"] + merged["det_trt"]) >= 2]
                m_ctrl = merged[merged["det_ctrl"] >= 2]
                rho_fc_all, p_fc_all = spearmanr(m_det["rna_log2fc"], m_det["log2_fc_prot"])
                rho_ctrl, p_ctrl = spearmanr(m_ctrl["rna_ctrl"], m_ctrl["mean_ctrl"])
                isg_set = {"ISG15", "MX1", "MX2", "OAS1", "OAS2", "OAS3", "OASL", "IFIT1", "IFIT2", "IFIT3", "IFITM1", "IFITM3", "RSAD2", "IFI44", "IFI44L", "STAT1", "RIGI"}
                m_isg = m_det[m_det.index.isin(isg_set)]
                rho_isg, p_isg = (spearmanr(m_isg["rna_log2fc"], m_isg["log2_fc_prot"]) if len(m_isg) >= 5 else (np.nan, np.nan))
                # Save paired table
                merged.reset_index().to_csv(HERE / "wp3_1b_pxd022836_3821_mrna_vs_protein.tsv", sep="\t", index=False)
                rna_3821_res = {
                    "note": "Primary GBM line 3821: GSE163949 RNA-seq (IFN-a2b vs Mock) paired to PXD022836 LFQ proteomics (IFN-b vs Ctrl); ligand mismatch explicitly disclosed.",
                    "n_det_ge2": int(len(m_det)),
                    "n_ctrl_ge2": int(len(m_ctrl)),
                    "n_isg17_det": int(len(m_isg)),
                    "spearman_baseline_ctrl": round(float(rho_ctrl), 4),
                    "p_baseline_ctrl": float(p_ctrl),
                    "spearman_log2fc_all": round(float(rho_fc_all), 4),
                    "p_log2fc_all": float(p_fc_all),
                    "spearman_log2fc_isg17": round(float(rho_isg), 4) if np.isfinite(rho_isg) else None,
                    "p_log2fc_isg17": float(p_isg) if np.isfinite(p_isg) else None,
                    "isg17_rows": m_isg[["rna_log2fc", "log2_fc_prot", "det_ctrl", "det_trt"]].round(3).to_dict(orient="index"),
                }
                print("\n3821 mRNA (IFNa) vs Protein (IFNb) pairing:", rna_3821_res)

    out = {
        "wp": "WP3.1b_PXD022836_PRIMARY_GBM_PROTEOMICS",
        "dataset": "PXD022836 (local cached *_proteins_full.tsv; 0-byte .part excluded)",
        "n_files_parsed": len(meta_df),
        "primary_metric": metric,
        "sample_inventory": meta_df.groupby(["line", "cond"]).size().to_dict(),
        "receptor_detection_runs_of_total": {"total_runs": int(piv_psm.shape[1]), **rec_det},
        "kpna156_detection_runs_of_total": {"total_runs": int(piv_psm.shape[1]), **kpna_det},
        "protein_ifn_contrasts": pairs,
        "line_3821_mrna_vs_protein": rna_3821_res,
        "caveats": [
            "Only locally cached PXD022836 runs (3821 K/B, 5410 A/B, 5222 K/A) were analyzed; PRIDE FTP HTTPS directory timed out before retrieving 4114/4466/5522.",
            "3821 pairing compares GSE163949 IFN-alpha2b RNA-seq against PXD022836 IFN-beta proteomics (both Type I IFN, same primary GBM line 3821, ligand mismatch explicitly disclosed).",
            "Exploratory extension outside the frozen m=9 confirmatory family.",
        ],
    }
    # Fix tuple keys for JSON serialization
    out["sample_inventory"] = {f"{k[0]}_{k[1]}": int(v) for k, v in meta_df.groupby(["line", "cond"]).size().items()}
    (HERE / "wp3_1b_pxd022836_results.json").write_text(json.dumps(out, indent=2, ensure_ascii=False), encoding="utf-8")
    print("\nSaved wp3_1b_pxd022836_results.json and panel detection TSV.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
