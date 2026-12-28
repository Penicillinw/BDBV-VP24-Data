#!/usr/bin/env python3
"""WP3.1b (v2 / FULL 120-run): PXD022836 primary human GBM LFQ proteomics — independent re-run.

Differences vs v1 (``wp3_1b_pxd022836_analyze.py``, 27 cached runs; that script and all of its
outputs are left untouched):
  * parses all 120 ``*_proteins_full.tsv`` runs (8 lines x 3 conditions, A=IFN-a, B=IFN-b, K=ctrl)
  * reports BOTH ISG17 definitions:
        - ISG17_frozen  : the frozen pre-registration set (WP3_PREREGISTRATION_FROZEN_v1_0.json,
                          identical to the WP3.1/WP3.3 primary scripts) -> PRIMARY in v2
        - ISG17_v1b_alt : the differently-named set used by the v1 WP3.1b scripts -> keeps v1 numbers
                          comparable. The two sets share the name "ISG17" but are NOT the same set.
  * parses PRIDE's own ``File_names_to_sample_names.csv`` (file name -> sample ID) and audits, for
    every one of the 120 runs, whether the condition letter inside the file name agrees with the
    condition letter inside the depositor's sample ID.
  * per-line label audit across all 8 lines (not only 3821).

No v1 artefact is read as numeric input: everything is recomputed from the raw TSV files.

Run:  python wp3_1b_pxd022836_analyze_full.py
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
MANIFEST = HERE / "wp3_1b_pxd022836_full_manifest.json"
META_CSV = DL_DIR / "File_names_to_sample_names.csv"
MIN_BYTES = 10_000

# ---------------------------------------------------------------- gene sets
# frozen pre-registration (WP3_PREREGISTRATION_FROZEN_v1_0.json -> frozen_gene_sets)
ISG17_FROZEN = [
    "ISG15", "MX1", "MX2", "OAS1", "OAS2", "IFIT1", "IFIT2", "IFIT3", "BST2",
    "RSAD2", "USP18", "STAT1", "IRF7", "IFI27", "IFI6", "DDX58", "IFIH1",
]
# the set hard-coded in the v1 WP3.1b scripts (same label, different membership)
ISG17_V1B_ALT = [
    "ISG15", "MX1", "MX2", "OAS1", "OAS2", "OAS3", "OASL", "IFIT1", "IFIT2", "IFIT3",
    "IFITM1", "IFITM3", "RSAD2", "IFI44", "IFI44L", "STAT1", "DDX58",
]
DELTA6 = ["IFNAR1", "IFNAR2", "IFNLR1", "IL10RB", "ISG15", "MX1"]
KPNA3 = ["KPNA1", "KPNA5", "KPNA6"]
STAT_FB5 = ["STAT1", "STAT2", "IRF9", "SOCS1", "USP18"]
PANEL = sorted(
    set(DELTA6 + KPNA3 + STAT_FB5 + ISG17_FROZEN + ISG17_V1B_ALT
        + ["RIGI", "KPNA2", "KPNA3", "KPNA4", "IRF7", "IFIT5", "IFI6", "ISG20", "BST2",
           "TRIM25", "STAT3", "ACTB", "GAPDH"])
)


def canon(g: str) -> str:
    """Canonical protein key: the panel/DELTA6/ISG17 sets name DDX58, v1 mapped the gene to RIGI."""
    return "RIGI" if g == "DDX58" else g


def extract_gn(text: str) -> str:
    m = re.search(r"\bGN=([A-Za-z0-9\-_]+)", str(text))
    return m.group(1) if m else ""


def parse_sample(fname: str):
    m = re.match(r"^(LUM2_\d+)_VG_(\d+)([KAB])_(\d+)_proteins_full\.tsv$", fname)
    if not m:
        return None
    return m.group(1), m.group(2), m.group(3), int(m.group(4))


# ---------------------------------------------------------------- parsing
def parse_run(fp: Path) -> pd.DataFrame:
    """One run -> gene-level table with summed LFQ(NSAF) and PSMs."""
    df = pd.read_csv(fp, sep="\t")
    gns = df["dbname"].map(extract_gn)
    miss = gns == ""
    if miss.any():
        gns.loc[miss] = df.loc[miss, "description"].map(extract_gn)
    df["gene"] = gns.map(canon)
    for col in ("LFQ(NSAF)", "LFQ(SIn)", "LFQ(emPAI)", "PSMs"):
        if col in df.columns:
            df[col] = pd.to_numeric(df[col], errors="coerce").fillna(0.0)
    decoy = df["dbname"].astype(str).str.startswith(("DECOY_", "REV_", "CONT_"))
    df = df[~decoy]
    df_g = df[df["gene"] != ""].groupby("gene", as_index=False)[["LFQ(NSAF)", "PSMs"]].sum()
    return df_g


def build_matrices(paths: list[Path] | None = None):
    """Parse runs -> (meta_df, log2 per-million matrix, PSM matrix)."""
    if paths is None:
        paths = sorted(p for p in DL_DIR.glob("*_proteins_full.tsv") if p.stat().st_size >= MIN_BYTES)
    meta_rows, records = [], []
    for fp in paths:
        parsed = parse_sample(fp.name)
        if not parsed:
            continue
        run_id, line, cond, rep = parsed
        df_g = parse_run(fp)
        meta_rows.append({
            "file": fp.name, "run_id": run_id, "line": line, "cond": cond, "rep": rep,
            "n_genes": int(len(df_g)),
            "n_nsaf_pos": int((df_g["LFQ(NSAF)"] > 0).sum()),
            "n_psm_pos": int((df_g["PSMs"] > 0).sum()),
            "bytes": int(fp.stat().st_size),
        })
        df_g["sample"] = f"{line}{cond}_{rep}"
        records.append(df_g)
    meta_df = pd.DataFrame(meta_rows).sort_values(["line", "cond", "rep"]).reset_index(drop=True)
    all_df = pd.concat(records, ignore_index=True)

    use_nsaf = (all_df["LFQ(NSAF)"] > 0).sum() > 1000
    metric = "LFQ(NSAF)" if use_nsaf else "PSMs_norm"
    if use_nsaf:
        all_df["val"] = all_df["LFQ(NSAF)"]
    else:
        tot = all_df.groupby("sample")["PSMs"].transform("sum")
        all_df["val"] = all_df["PSMs"] / tot.clip(lower=1.0)

    piv = all_df.pivot_table(index="gene", columns="sample", values="val", aggfunc="sum", fill_value=0.0)
    psm = all_df.pivot_table(index="gene", columns="sample", values="PSMs", aggfunc="sum", fill_value=0.0)
    col_sums = piv.sum(axis=0).clip(lower=1e-12)
    log2pm = np.log2(piv.div(col_sums, axis=1) * 1e6 + 1.0)
    meta_df.attrs["metric"] = metric
    meta_df.attrs["n_nonzero_rows"] = int((all_df["val"] > 0).sum())
    return meta_df, log2pm, psm, metric


# ---------------------------------------------------------------- stats helpers
def contrast_stats(log2pm: pd.DataFrame, psm: pd.DataFrame, trt_cols: list[str],
                   k_cols: list[str], isg_set: list[str]) -> dict:
    """ISG-level induction summary for one contrast (v1 rules, applied to any gene set)."""
    fc = log2pm[trt_cols].mean(axis=1) - log2pm[k_cols].mean(axis=1)
    det_t = (psm[trt_cols] > 0).sum(axis=1)
    det_k = (psm[k_cols] > 0).sum(axis=1)
    isg_keys = [canon(g) for g in isg_set]
    isg_present = [g for g in isg_keys if g in fc.index]
    isg_det = [g for g in isg_present if (det_k[g] + det_t[g]) >= 1]
    isg_fc = fc.loc[isg_det]
    bg = fc.loc[~fc.index.isin(isg_keys) & ((det_k + det_t) >= 2)]
    return {
        "n_isg_in_definition": len(isg_set),
        "n_isg_present_in_matrix": len(isg_present),
        "n_isg_detected": len(isg_det),
        "isg_median_log2fc": round(float(isg_fc.median()), 4) if len(isg_fc) else None,
        "isg_mean_log2fc": round(float(isg_fc.mean()), 4) if len(isg_fc) else None,
        "isg_pct_positive": round(float((isg_fc > 0).mean() * 100), 1) if len(isg_fc) else None,
        "isg_n_positive": int((isg_fc > 0).sum()) if len(isg_fc) else None,
        "background_n": int(len(bg)),
        "background_median_log2fc": round(float(bg.median()), 4) if len(bg) else None,
        "top_isgs": {g: round(float(fc[g]), 3)
                     for g in sorted(isg_det, key=lambda x: -fc[x])[:8]},
        "isg_gene_log2fc": {g: round(float(fc[g]), 4) for g in sorted(isg_det)},
    }


def cond_isg_level(log2pm: pd.DataFrame, psm: pd.DataFrame, cols: list[str], isg_set: list[str]) -> dict:
    """Median log2 per-million of the detected members of a set within one condition."""
    isg_keys = [canon(g) for g in isg_set if canon(g) in log2pm.index]
    det = [g for g in isg_keys if int((psm.loc[g, cols] > 0).sum()) >= 1]
    if not det:
        return {"n_detected": 0, "median_level": None}
    lvl = log2pm.loc[det, cols].mean(axis=1)
    return {"n_detected": len(det), "median_level": round(float(lvl.median()), 4)}


def main() -> int:
    meta_df, log2pm, psm, metric = build_matrices()
    n_runs = int(meta_df.shape[0])
    print(f"[parse] runs={n_runs}  metric={metric}  genes x samples={log2pm.shape}")

    by_lc = meta_df.groupby(["line", "cond"]).agg(
        n_runs=("rep", "count"),
        median_genes=("n_genes", "median"),
        median_nsaf_pos=("n_nsaf_pos", "median"),
        median_psm_pos=("n_psm_pos", "median"),
    ).reset_index()
    inv = {(r.line, r.cond): int(r.n_runs) for r in by_lc.itertuples()}
    print("\n[inventory] (line, cond) -> runs / median genes")
    print(by_lc.to_string(index=False))

    cols_of = {}
    for (ln, cd), grp in meta_df.groupby(["line", "cond"]):
        cols_of[(ln, cd)] = [f"{ln}{cd}_{r}" for r in sorted(grp["rep"].tolist())]

    # ---------------- 1. panel detection across all 120 runs
    det_rows = []
    for g in PANEL:
        k = canon(g)
        if k in psm.index:
            row_p = psm.loc[k]
            n_psm = int((row_p > 0).sum())
            n_nsaf = int((log2pm.loc[k] > 0).sum())
            med_psm = float(row_p[row_p > 0].median()) if n_psm else 0.0
            med_lvl = float(log2pm.loc[k][log2pm.loc[k] > 0].median()) if n_nsaf else 0.0
            by = {}
            for (ln, cd), cols in cols_of.items():
                by[f"{ln}{cd}"] = f"{int((row_p[cols] > 0).sum())}/{len(cols)}"
        else:
            n_psm = n_nsaf = 0
            med_psm = med_lvl = 0.0
            by = {}
        det_rows.append({
            "gene": g, "mapped_key": k, "runs_detected_psm": n_psm, "runs_detected_nsaf": n_nsaf,
            "total_runs": n_runs, "median_psm_when_det": round(med_psm, 2),
            "median_log2pm_when_det": round(med_lvl, 3),
            "in_DELTA6": g in DELTA6, "in_KPNA3": g in KPNA3, "in_STAT_FB5": g in STAT_FB5,
            "in_ISG17_frozen": g in ISG17_FROZEN, "in_ISG17_v1b_alt": g in ISG17_V1B_ALT,
            "by_line_cond": json.dumps(by),
        })
    det_df = pd.DataFrame(det_rows).drop_duplicates(subset=["mapped_key"])
    det_df.to_csv(HERE / "wp3_1b_pxd022836_full_panel_detection.tsv", sep="\t", index=False)

    rec = ["IFNAR1", "IFNAR2", "IFNLR1", "IL10RB"]
    rec_det = {r: int(det_df.loc[det_df["mapped_key"] == r, "runs_detected_psm"].iloc[0]) for r in rec}
    kpna_det = {k: int(det_df.loc[det_df["mapped_key"] == k, "runs_detected_psm"].iloc[0]) for k in KPNA3}
    print(f"\n[receptors] {rec_det} / {n_runs}")
    print(f"[KPNA1/5/6] {kpna_det} / {n_runs}")

    # ---------------- 2. per-line IFN contrasts (both ISG17 definitions)
    lines = sorted(meta_df["line"].unique())
    contrasts, contrast_rows, two_def_rows = [], [], []
    fc_tables = {}
    for ln in lines:
        for trt, lbl in [("A", "IFNa"), ("B", "IFNb")]:
            if (ln, "K") not in cols_of or (ln, trt) not in cols_of:
                continue
            k_cols, t_cols = cols_of[(ln, "K")], cols_of[(ln, trt)]
            per_set = {}
            for set_name, isg_set in [("ISG17_frozen", ISG17_FROZEN), ("ISG17_v1b_alt", ISG17_V1B_ALT)]:
                st = contrast_stats(log2pm, psm, t_cols, k_cols, isg_set)
                per_set[set_name] = st
                contrast_rows.append({
                    "line": ln, "contrast": f"{trt}_vs_K", "contrast_label": f"{lbl} vs Ctrl",
                    "isg_definition": set_name,
                    "n_ctrl": len(k_cols), "n_trt": len(t_cols),
                    "n_isg_in_definition": st["n_isg_in_definition"],
                    "n_isg_present_in_matrix": st["n_isg_present_in_matrix"],
                    "n_isg_detected": st["n_isg_detected"],
                    "isg_median_log2fc": st["isg_median_log2fc"],
                    "isg_mean_log2fc": st["isg_mean_log2fc"],
                    "isg_pct_positive": st["isg_pct_positive"],
                    "isg_n_positive": st["isg_n_positive"],
                    "background_n": st["background_n"],
                    "background_median_log2fc": st["background_median_log2fc"],
                    "top_isgs": json.dumps(st["top_isgs"]),
                })
                two_def_rows.append({
                    "line": ln, "contrast": f"{trt}_vs_K", "isg_definition": set_name,
                    "n_isg_detected": st["n_isg_detected"],
                    "isg_median_log2fc": st["isg_median_log2fc"],
                    "isg_mean_log2fc": st["isg_mean_log2fc"],
                    "isg_pct_positive": st["isg_pct_positive"],
                    "isg_n_positive": st["isg_n_positive"],
                    "background_median_log2fc": st["background_median_log2fc"],
                })
            # fold-change table (frozen set definition used for the per-gene table)
            fc = log2pm[t_cols].mean(axis=1) - log2pm[k_cols].mean(axis=1)
            fc_tables[f"{ln}_{trt}_vs_K"] = fc
            contrasts.append({
                "line": ln, "contrast": f"{trt}_vs_K", "contrast_label": f"{lbl} vs Ctrl (as deposited)",
                "n_ctrl": len(k_cols), "n_trt": len(t_cols),
                "isg17_frozen": per_set["ISG17_frozen"],
                "isg17_v1b_alt": per_set["ISG17_v1b_alt"],
            })

    # A vs B (within-line, as deposited) -- diagnostic only
    for ln in lines:
        if (ln, "A") in cols_of and (ln, "B") in cols_of:
            a_cols, b_cols = cols_of[(ln, "A")], cols_of[(ln, "B")]
            for set_name, isg_set in [("ISG17_frozen", ISG17_FROZEN), ("ISG17_v1b_alt", ISG17_V1B_ALT)]:
                st = contrast_stats(log2pm, psm, a_cols, b_cols, isg_set)
                contrast_rows.append({
                    "line": ln, "contrast": "A_vs_B", "contrast_label": "IFNa vs IFNb",
                    "isg_definition": set_name,
                    "n_ctrl": len(b_cols), "n_trt": len(a_cols),
                    "n_isg_in_definition": st["n_isg_in_definition"],
                    "n_isg_present_in_matrix": st["n_isg_present_in_matrix"],
                    "n_isg_detected": st["n_isg_detected"],
                    "isg_median_log2fc": st["isg_median_log2fc"],
                    "isg_mean_log2fc": st["isg_mean_log2fc"],
                    "isg_pct_positive": st["isg_pct_positive"],
                    "isg_n_positive": st["isg_n_positive"],
                    "background_n": st["background_n"],
                    "background_median_log2fc": st["background_median_log2fc"],
                    "top_isgs": json.dumps(st["top_isgs"]),
                })

    cdf = pd.DataFrame(contrast_rows)
    cdf.to_csv(HERE / "wp3_1b_pxd022836_full_contrasts.tsv", sep="\t", index=False)
    td = pd.DataFrame(two_def_rows)
    td.to_csv(HERE / "wp3_1b_pxd022836_full_isg17_two_definitions.tsv", sep="\t", index=False)

    print("\n[contrasts] ISG17_frozen / ISG17_v1b_alt median log2FC by line")
    piv_show = td.pivot_table(index=["line", "contrast"], columns="isg_definition",
                              values="isg_median_log2fc")
    print(piv_show.to_string())

    # ---------------- 3. per-line summary (KPNA abundance + detection by condition)
    per_line = []
    for ln in lines:
        row = {"line": ln, "n_runs_line": int((meta_df["line"] == ln).sum()),
               "n_runs_by_cond": {c: inv.get((ln, c), 0) for c in ("A", "B", "K")}}
        all_cols = [c for (l2, _), cc in cols_of.items() if l2 == ln for c in cc]
        for g in ["KPNA1", "KPNA5", "KPNA6", "IFNAR1", "IFNAR2", "IFNLR1", "IL10RB", "ACTB", "GAPDH"]:
            k = canon(g)
            if k in psm.index:
                row[f"{g}_runs_detected"] = int((psm.loc[k, all_cols] > 0).sum())
                levels = log2pm.loc[k, all_cols]
                row[f"{g}_median_log2pm"] = round(float(levels[levels > 0].median()), 3) if (levels > 0).any() else 0.0
            else:
                row[f"{g}_runs_detected"] = 0
                row[f"{g}_median_log2pm"] = 0.0
        for c in ("A", "B", "K"):
            if (ln, c) in cols_of:
                row[f"isg17_frozen_level_{c}"] = cond_isg_level(log2pm, psm, cols_of[(ln, c)], ISG17_FROZEN)
        per_line.append(row)
    per_line_df = pd.DataFrame([{k: (json.dumps(v) if isinstance(v, dict) else v) for k, v in r.items()}
                                for r in per_line])

    # ---------------- 4. label audit across all 8 lines
    meta_map = {}
    csv_cond_agree = {}
    csv_line_agree = {}
    csv_sample_id = {}
    if META_CSV.exists():
        for line in META_CSV.read_text(encoding="utf-8", errors="replace").splitlines()[1:]:
            if not line.strip():
                continue
            parts = line.split(",")
            if len(parts) < 2:
                continue
            fn, sid = parts[0].strip(), parts[1].strip()
            m = re.match(r"^LUM2_\d+_VG_(\d+)([KAB])_\d+$", fn)
            s = re.match(r"^(\d+)([a-z])([KAB])_(\d+)$", sid)
            if m and s:
                meta_map[fn] = sid
                csv_cond_agree[fn] = (m.group(2) == s.group(3))
                csv_line_agree[fn] = (m.group(1) == s.group(1))
                csv_sample_id[fn] = sid

    label_rule = {
        "M_A": "median log2FC of detected ISG17_frozen members, A(files) vs K(files)",
        "M_B": "median log2FC of detected ISG17_frozen members, B(files) vs K(files)",
        "L_A/L_B/L_K": "median log2 per-million of the detected ISG17_frozen members in that condition",
        "control_is_lowest_ISG": "L_K == min(L_A, L_B, L_K), i.e. the deposited control arm carries the lowest ISG17 level",
        "lowest_condition": "which of A/B/K has the lowest L",
        "normal_IFN_response": "control_is_lowest_ISG AND M_A > 1.0 AND M_B > 1.0",
        "K_B_swap_metadata_supported": "NOT control_is_lowest_ISG AND depositor sample-ID metadata disagrees with the file-name condition letter for that line",
        "control_not_lowest_metadata_agrees_anomaly": "NOT control_is_lowest_ISG AND depositor sample-ID metadata agrees with the file names (cause unresolved)",
        "both_treated_below_K": "M_A < -1.0 AND M_B < -1.0",
        "verdict_else": "indeterminate",
    }
    lab_rows = []
    for ln in lines:
        mA = mB = mAB = None
        for r in two_def_rows:
            if r["line"] == ln and r["isg_definition"] == "ISG17_frozen":
                if r["contrast"] == "A_vs_K":
                    mA = r["isg_median_log2fc"]
                elif r["contrast"] == "B_vs_K":
                    mB = r["isg_median_log2fc"]
        ab_vals = [r["isg_median_log2fc"] for r in contrast_rows
                   if r["line"] == ln and r["contrast"] == "A_vs_B" and r["isg_definition"] == "ISG17_frozen"]
        mAB = ab_vals[0] if ab_vals else None
        lv = {}
        for c in ("A", "B", "K"):
            if (ln, c) in cols_of:
                lv[c] = cond_isg_level(log2pm, psm, cols_of[(ln, c)], ISG17_FROZEN)["median_level"]
            else:
                lv[c] = None
        files_line = [f for f in meta_df.loc[meta_df["line"] == ln, "file"]]
        keys_line = [f[: -len("_proteins_full.tsv")] if f.endswith("_proteins_full.tsv") else f
                     for f in files_line]
        agree = [csv_cond_agree[k] for k in keys_line if k in csv_cond_agree]
        lagree = [csv_line_agree[k] for k in keys_line if k in csv_line_agree]
        lv_valid = all(lv[c] is not None for c in ("A", "B", "K"))
        lowest_cond = min(("A", "B", "K"), key=lambda c: lv[c]) if lv_valid else None
        control_is_lowest = bool(lv_valid and lv["K"] == min(lv["A"], lv["B"], lv["K"]))
        normal = (control_is_lowest and mA is not None and mB is not None
                  and mA > 1.0 and mB > 1.0)
        anomalous = (not control_is_lowest) and lv_valid
        meta_disagree = (len(agree) - sum(agree)) > 0
        bothlow = (mA is not None and mB is not None and mA < -1.0 and mB < -1.0)
        verdict = ("K_B_swap_metadata_supported" if (anomalous and meta_disagree) else
                   "control_not_lowest_metadata_agrees_anomaly" if anomalous else
                   "normal_IFN_response" if normal else
                   "both_treated_below_K" if bothlow else "indeterminate")
        sample_ids = sorted({csv_sample_id[f] for f in files_line if f in csv_sample_id})
        lab_rows.append({
            "line": ln,
            "n_runs_A": inv.get((ln, "A"), 0), "n_runs_B": inv.get((ln, "B"), 0),
            "n_runs_K": inv.get((ln, "K"), 0),
            "M_A_log2fc_A_vs_K": mA, "M_B_log2fc_B_vs_K": mB, "M_AB_log2fc_A_vs_B": mAB,
            "ISG17_level_A": lv["A"], "ISG17_level_B": lv["B"], "ISG17_level_K": lv["K"],
            "L_K_minus_L_B": (round(lv["K"] - lv["B"], 4)
                              if lv["K"] is not None and lv["B"] is not None else None),
            "lowest_ISG_condition": lowest_cond,
            "control_is_lowest_ISG": control_is_lowest,
            "phenotype_verdict": verdict,
            "flag_normal_IFN_response": bool(normal),
            "flag_control_not_lowest_ISG": bool(anomalous),
            "pride_metadata_n_files_mapped": len(agree),
            "pride_metadata_cond_agrees_n": int(sum(agree)),
            "pride_metadata_cond_disagrees_n": int(len(agree) - sum(agree)),
            "pride_metadata_line_disagrees_n": int(len(lagree) - sum(lagree)),
            "pride_sample_ids": ",".join(sample_ids),
        })
    lab_df = pd.DataFrame(lab_rows)
    lab_df.to_csv(HERE / "wp3_1b_pxd022836_full_label_audit.tsv", sep="\t", index=False)
    print("\n[label audit]")
    print(lab_df[["line", "n_runs_A", "n_runs_B", "n_runs_K", "M_A_log2fc_A_vs_K",
                  "M_B_log2fc_B_vs_K", "ISG17_level_A", "ISG17_level_B", "ISG17_level_K",
                  "phenotype_verdict", "pride_metadata_cond_disagrees_n"]].to_string(index=False))

    # ---------------- 5. per-run ISG17 level (forensic consistency check)
    isg_keys = [canon(g) for g in ISG17_FROZEN]
    per_run_rows = []
    for r in meta_df.itertuples():
        col = f"{r.line}{r.cond}_{r.rep}"
        det = [g for g in isg_keys if g in log2pm.index and float(psm.loc[g, col]) > 0]
        lvl = float(np.median([float(log2pm.loc[g, col]) for g in det])) if det else None
        per_run_rows.append({
            "file": r.file, "run_id": r.run_id, "line": r.line, "cond": r.cond, "rep": r.rep,
            "n_genes": r.n_genes, "n_isg17_frozen_detected": len(det),
            "per_run_isg17_median_log2pm": round(lvl, 4) if lvl is not None else None,
        })
    pr = pd.DataFrame(per_run_rows).sort_values(["line", "cond", "rep"])
    pr.to_csv(HERE / "wp3_1b_pxd022836_full_per_run_isg17.tsv", sep="\t", index=False)
    pr_summary = (pr.groupby(["line", "cond"])["per_run_isg17_median_log2pm"]
                  .agg(["count", "median", "min", "max"]).round(3).reset_index())
    print("\n[per-run ISG17_frozen median log2 per-million]")
    print(pr_summary.to_string(index=False))

    # ---------------- 6. write results JSON
    man = json.loads(MANIFEST.read_text(encoding="utf-8")) if MANIFEST.exists() else {}
    out = {
        "wp": "WP3.1b_PXD022836_PRIMARY_GBM_PROTEOMICS_FULL_120RUNS",
        "dataset": "PXD022836 full 120-run LFQ proteomics (*_proteins_full.tsv), PRIDE archive 2022/02",
        "n_files_parsed": n_runs,
        "n_files_expected": 120,
        "primary_metric": metric,
        "primary_metric_nonzero_rows": int(meta_df.attrs.get("n_nonzero_rows", 0)),
        "matrix_genes_x_runs": [int(log2pm.shape[0]), int(log2pm.shape[1])],
        "sample_inventory": {f"{k[0]}_{k[1]}": v for k, v in inv.items()},
        "lines": lines,
        "per_line_cond_inventory": by_lc.to_dict(orient="records"),
        "median_proteins_per_run_overall": float(meta_df["n_genes"].median()),
        "median_proteins_per_run_by_line_cond": {
            f"{r.line}_{r.cond}": float(r.median_genes) for r in by_lc.itertuples()},
        "receptor_detection_runs_of_total": {"total_runs": n_runs, **rec_det},
        "kpna156_detection_runs_of_total": {"total_runs": n_runs, **kpna_det},
        "protein_ifn_contrasts": contrasts,
        "per_line_summary": per_line,
        "isg17_two_definitions": {
            "ISG17_frozen": ISG17_FROZEN,
            "ISG17_v1b_alt": ISG17_V1B_ALT,
            "note": ("v1 WP3.1b scripts hard-coded an ISG17 set whose membership differs from the "
                     "frozen pre-registration frozen_gene_sets.ISG17; v2 reports both, frozen = primary."),
            "table": "wp3_1b_pxd022836_full_isg17_two_definitions.tsv",
        },
        "label_audit": {"rule": label_rule, "rows": lab_rows,
                        "table": "wp3_1b_pxd022836_full_label_audit.tsv"},
        "per_run_isg17": {
            "table": "wp3_1b_pxd022836_full_per_run_isg17.tsv",
            "summary_by_line_cond": pr_summary.to_dict(orient="records"),
            "note": "median over the ISG17_frozen members detected in that single run",
        },
        "pride_sample_name_mapping": {
            "file": "downloads/pride/PXD022836/File_names_to_sample_names.csv",
            "n_rows": len(meta_map),
            "n_cond_disagree": int(sum(1 for v in csv_cond_agree.values() if not v)),
            "n_line_disagree": int(sum(1 for v in csv_line_agree.values() if not v)),
            "cond_disagree_files": sorted([f for f, v in csv_cond_agree.items() if not v]),
            "line_disagree_files": sorted({f for f, v in csv_line_agree.items() if not v})[:40],
            "mapping": meta_map,
        },
        "download_manifest": {
            "path": "wp3_1b_pxd022836_full_manifest.json",
            "n_files_ok": man.get("n_files_ok_ge_min_bytes"),
            "total_bytes": man.get("total_bytes"),
        },
        "caveats": [
            "Exploratory extension, independent of the frozen m=9 confirmatory family.",
            "All contrasts use the condition letters embedded in the deposited FILE NAMES "
            "(as-deposited labels); no label was silently flipped.",
            "PRIDE's own File_names_to_sample_names.csv disagrees with the file names for the 8 "
            "line-3821 K/B runs (3821K*->3821iB_*, 3821B*->3821iK_*), which is direct depositor-"
            "metadata evidence for a K<->B file-name swap; the as-deposited numbers are still "
            "reported unchanged and the swap is reported as a flag, not as a correction.",
            "Line-number disagreement between file names and sample IDs for 4466->4446 and "
            "6062->6067 was also found (identity of the cell line, not the condition).",
            "LFQ(NSAF) is a relative, NSAF-style quantity; per-run sums were rescaled to 1e6 before "
            "log2 transformation, so all log2FC are relative within a run-normalised scale.",
            "Whole-cell LFQ; no receptor was detected in any run, so receptor protein abundance is "
            "undetermined rather than zero.",
        ],
    }
    (HERE / "wp3_1b_pxd022836_full_results.json").write_text(
        json.dumps(out, indent=2, ensure_ascii=False), encoding="utf-8")
    # per-line summary table for quick reference
    per_line_df.to_csv(HERE / "wp3_1b_pxd022836_full_per_line_summary.tsv", sep="\t", index=False)
    print("\n[saved] wp3_1b_pxd022836_full_results.json / _full_panel_detection.tsv / "
          "_full_contrasts.tsv / _full_label_audit.tsv / _full_isg17_two_definitions.tsv")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
