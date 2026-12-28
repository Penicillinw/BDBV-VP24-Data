#!/usr/bin/env python3
"""WP3.1d H2 closure — PMC9102229 (GSE166877) `ijms-23-05244-s001.zip` analysis.

Closes the previously PMC-gated supplementary archive containing:
  - Table S1.xlsx (`results_HOS_de`, 1,065 DEGs, FDR<0.05)  [NOTE: paper XML swaps S1/S2 labels!]
  - Table S2.xlsx (`results_DBTRG_de`, 7,121 DEGs, FDR<0.05; header typo 'DBRTG-05MG')
  - Table S3.xlsx (DBTRG-05MG Diffacto LFQ proteome; cross-check vs PRIDE PXD022868)
  - Table S4.xlsx (HOS Diffacto LFQ proteome; NEW — previously unavailable in WP3.1!)
  - Figures S1-S3.pdf (Figure S2 vector bar chart: VSV sensitivity lgTCID50/ml, n=3)
  - File_S1.pdf (HER2 transfection efficiency, Table S5)

Strict hygiene rules:
  - Uses ONLY the 12 true replicates (`^(HOS|DBTRG)_(IFN|K)_[123]$`) from GSE166877_CPMs_all.tsv.gz.
  - Reports BOTH `ISG17_FROZEN` (primary, preregistered) and `ISG17_V1B_ALT` (audit control).
  - Tags Figure S2 VSV values explicitly as `vector_digitized_from_PDF_not_raw_table`.
  - Does NOT modify frozen m=9 table (H2 remains n_cell=2 directional/magnitude check).
"""
from __future__ import annotations

import hashlib
import io
import json
import re
import zipfile
from datetime import datetime, timezone
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import openpyxl
import pandas as pd
import pymupdf
from scipy.stats import spearmanr, wilcoxon

ROOT = Path(r"<WORKSPACE>")
WP0_DL = ROOT / "analysis/flagship_v2_20261219/wp0_audit/downloads"
HERE = ROOT / "analysis/flagship_v2_20261219/wp3_multivirus_validation/layer1_ifn_multiomics"
DL = HERE / "downloads"
FIG_DIR = HERE / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

ZIP_PATH = DL / "PMC9102229_ijms-23-05244-s001.zip"
SEED = 20261220
N_BOOT = 10000

DELTA6 = ["IFNAR1", "IFNAR2", "IFNLR1", "IL10RB", "ISG15", "MX1"]
KPNA3 = ["KPNA1", "KPNA5", "KPNA6"]
STAT_FB5 = ["STAT1", "STAT2", "IRF9", "SOCS1", "USP18"]
ISG17_FROZEN = [
    "ISG15", "MX1", "MX2", "OAS1", "OAS2", "IFIT1", "IFIT2", "IFIT3",
    "BST2", "RSAD2", "USP18", "STAT1", "IRF7", "IFI27", "IFI6", "DDX58", "IFIH1",
]
ISG17_V1B_ALT = [
    "ISG15", "MX1", "MX2", "OAS1", "OAS2", "OAS3", "OASL", "IFIT1",
    "IFIT2", "IFIT3", "IFITM1", "IFITM3", "RSAD2", "IFI44", "IFI44L", "STAT1", "DDX58",
]


def sha256(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for ch in iter(lambda: f.read(1 << 20), b""):
            h.update(ch)
    return h.hexdigest()


def boot_spearman(x: np.ndarray, y: np.ndarray, rng: np.random.Generator, n_boot: int = N_BOOT) -> dict:
    ok = np.isfinite(x) & np.isfinite(y)
    x, y = np.asarray(x, float)[ok], np.asarray(y, float)[ok]
    n = len(x)
    if n < 4:
        return {"n": int(n), "rho": None, "p_two": None, "ci95": [None, None]}
    r_obs, p_obs = spearmanr(x, y)
    if n_boot <= 0 or n < 8:
        return {"n": int(n), "rho": float(r_obs), "p_two": float(p_obs), "ci95": [None, None]}
    rx = pd.Series(x).rank().to_numpy(float)
    ry = pd.Series(y).rank().to_numpy(float)
    rb = np.empty(n_boot, float)
    chunk = 500
    for s in range(0, n_boot, chunk):
        m = min(chunk, n_boot - s)
        idx = rng.integers(0, n, size=(m, n))
        a, b = rx[idx], ry[idx]
        a = a - a.mean(axis=1, keepdims=True)
        b = b - b.mean(axis=1, keepdims=True)
        den = np.sqrt((a * a).sum(axis=1) * (b * b).sum(axis=1))
        rb[s:s + m] = (a * b).sum(axis=1) / np.where(den > 0, den, np.nan)
    lo, hi = np.nanpercentile(rb, [2.5, 97.5])
    return {"n": int(n), "rho": float(r_obs), "p_two": float(p_obs), "ci95": [float(lo), float(hi)]}


def read_zip_xlsx(zf: zipfile.ZipFile, member: str, header_row_idx: int) -> tuple[str, pd.DataFrame]:
    wb = openpyxl.load_workbook(io.BytesIO(zf.read(member)), read_only=True, data_only=True)
    ws = wb.active
    rows = list(ws.iter_rows(values_only=True))
    wb.close()
    title = str(rows[0][0] or "").strip()
    hdr = [str(x).strip() if x is not None else f"col{i}" for i, x in enumerate(rows[header_row_idx])]
    df = pd.DataFrame(rows[header_row_idx + 1:], columns=hdr)
    # Drop all-empty trailing rows
    df = df.dropna(how="all").reset_index(drop=True)
    return title, df


def digitize_fig_s2_vsv(zf: zipfile.ZipFile) -> dict:
    """Extract exact bar heights and upper error-bar caps from pure-vector Figures S1-S3.pdf page 2."""
    doc = pymupdf.open(stream=zf.read("Figures S1-S3.pdf"), filetype="pdf")
    p = doc[1]
    assert len(p.get_images()) == 0, "Expected pure vector PDF on page 2!"
    # Calibrate linear y-axis from tick labels 0, 2, 4, 6, 8, 10 at x0 ~ 111-116
    ticks = {}
    for w in p.get_text("words"):
        if w[4] in ("0", "2", "4", "6", "8", "10") and 110.0 <= w[0] <= 118.0 and 170.0 <= w[1] <= 300.0:
            ticks[int(w[4])] = 0.5 * (w[1] + w[3])
    # Collect bar filled rects (exclude legend swatches at y < 140)
    bar_rects = []
    for d in p.get_drawings():
        r = d["rect"]
        fill = d["fill"]
        if fill is not None and 4.0 < r.width < 10.0 and r.y1 > 290.0 and r.y0 > 150.0:
            bar_rects.append((r.x0, r.y0, r.x1, r.y1, tuple(round(c, 3) for c in fill)))
    bar_rects.sort(key=lambda t: t[0])
    assert len(bar_rects) == 28, f"Expected 28 bars (4 lines x 7 conds), got {len(bar_rects)}"
    y_zero = float(np.median([t[3] for t in bar_rects]))
    # Linear fit on y-tick centers, then align intercept precisely to y_zero (bar bottom axis line)
    ty = np.array([ticks[k] for k in sorted(ticks)], float)
    tv = np.array(sorted(ticks), float)
    slope, intercept = np.polyfit(ty, tv, 1)  # units per pt (negative slope)
    # Also find exact y-axis tick segments (x0 ~ 122.52, x1 ~ 127.42, horizontal)
    tick_lines = []
    for d in p.get_drawings():
        if d["fill"] is None and len(d["items"]) == 1 and d["items"][0][0] == "l":
            p0, p1 = d["items"][0][1], d["items"][0][2]
            if abs(p0.y - p1.y) < 0.1 and 121.0 <= min(p0.x, p1.x) <= 124.0 and 126.0 <= max(p0.x, p1.x) <= 129.0 and 175.0 <= p0.y <= 295.0:
                tick_lines.append(0.5 * (p0.y + p1.y))
    if len(tick_lines) == 6:
        tick_lines.sort(reverse=True)  # 0 at bottom (largest y) -> 10 at top
        slope, intercept = np.polyfit(np.array(tick_lines), np.array([0, 2, 4, 6, 8, 10], float), 1)
        y_zero_cal = tick_lines[0]
        cal_method = "exact_axis_tick_segments"
        max_resid = float(np.max(np.abs(np.polyval([slope, intercept], tick_lines) - np.array([0, 2, 4, 6, 8, 10]))))
    else:
        intercept = -slope * y_zero
        y_zero_cal = y_zero
        cal_method = "y_bar_base_plus_label_center_slope"
        max_resid = float(np.max(np.abs(np.polyval([slope, intercept], ty) - tv)))

    # Extract 2-segment error bars: items[0] vertical stem, items[1] horizontal cap
    eb_caps = []
    for d in p.get_drawings():
        if d["fill"] is None and len(d["items"]) == 2 and all(it[0] == "l" for it in d["items"]):
            _, q0, q1 = d["items"][0]
            _, c0, c1 = d["items"][1]
            if abs(q0.x - q1.x) < 0.2 and abs(c0.y - c1.y) < 0.2 and 1.5 <= abs(c1.x - c0.x) <= 6.0:
                cap_x = 0.5 * (c0.x + c1.x)
                cap_y = 0.5 * (c0.y + c1.y)
                eb_caps.append((cap_x, cap_y, max(q0.y, q1.y)))

    # NOTE: Verify visual bar-group order from ijms_figS2.png!
    # Legend swatches: (0.0)=HOS, (0.574)=DBTRG-05 MG, (0.798,0.756,0.554)=U-251 MG, (0.863)=A172
    color_map = {
        (0.0, 0.0, 0.0): "HOS",
        (0.574, 0.574, 0.574): "DBTRG-05MG",
        (0.863, 0.863, 0.863): "A172",
        (0.798, 0.756, 0.554): "U-251MG",
    }
    conds = ["EGF_50ng", "EGF_25ng", "EGF_12ng", "Control", "Gefitinib_2uM", "Interferon", "IFN_plus_Gefitinib_2uM"]
    rows = []
    for gi in range(4):
        grp_bars = bar_rects[gi * 7:(gi + 1) * 7]
        fills = {b[4] for b in grp_bars}
        assert len(fills) == 1, f"Mixed fill in group {gi}: {fills}"
        fill = next(iter(fills))
        cl = color_map.get(fill, f"UNKNOWN_{fill}")
        for ci, b in enumerate(grp_bars):
            cx = 0.5 * (b[0] + b[2])
            mean_val = float(slope * b[1] + intercept)
            # Upper error bar cap sits centered on cx and strictly above b[1] (smaller y)
            caps = [s for s in eb_caps if abs(s[0] - cx) < 1.0 and (b[1] - 15.0) < s[1] < (b[1] - 0.3)]
            sd_val = float(slope * min(caps, key=lambda s: abs(s[2] - b[1]))[1] + intercept - mean_val) if caps else None
            rows.append({
                "bar_group_index": gi, "cell_line_by_legend_color": cl,
                "fill_rgb": list(fill), "condition": conds[ci],
                "lgTCID50_per_ml_mean": round(mean_val, 3),
                "lgTCID50_per_ml_sd": round(sd_val, 3) if sd_val is not None else None,
            })
    doc.close()
    # Note the color-order discrepancy in source Figure S2! (legend order vs bar order)
    # In Figure S2 plot left-to-right: HOS (black), DBTRG-05MG (dark grey), A172 (light grey), U-251MG (tan)
    # Whereas the legend lists HOS, DBTRG-05MG, U-251MG, A172.
    # Also compute delta(Control - IFN) for HOS and DBTRG-05MG
    by_cl = {}
    for r in rows:
        by_cl.setdefault(r["cell_line_by_legend_color"], {})[r["condition"]] = r["lgTCID50_per_ml_mean"]
    deltas = {}
    for cl, d in by_cl.items():
        deltas[cl] = {
            "Control": d["Control"], "Interferon": d["Interferon"],
            "IFN_plus_Gefitinib_2uM": d["IFN_plus_Gefitinib_2uM"],
            "drop_IFN_minus_Control": round(d["Interferon"] - d["Control"], 3),
            "drop_IFN_Gef_minus_Control": round(d["IFN_plus_Gefitinib_2uM"] - d["Control"], 3),
        }
    return {
        "provenance": "vector_digitized_from_Figures_S1-S3.pdf_page2_NOT_raw_source_table",
        "calibration_method": cal_method,
        "y_zero_pt": round(y_zero_cal, 3),
        "slope_units_per_pt": round(float(slope), 6),
        "max_tick_residual_units": round(max_resid, 5),
        "n_bars": len(rows),
        "note_legend_vs_plot_order": (
            "Legend lists HOS (black), DBTRG-05MG (gray 0.574), U-251MG (tan 0.798/0.756/0.554), A172 (light gray 0.863); "
            "bars appear left-to-right as HOS, DBTRG-05MG, A172, U-251MG (matched by exact RGB fill)."
        ),
        "caveat": "Source Figure S2 caption says 'U-251 MG and HOS cells'; visual/vector values are secondary check only, NOT in m=9.",
        "summary_by_line": deltas,
        "bars": rows,
    }


def main() -> int:
    rng = np.random.default_rng(SEED)
    zip_sha = sha256(ZIP_PATH)
    print(f"[ZIP] {ZIP_PATH.name} sha256={zip_sha[:16]}... ({ZIP_PATH.stat().st_size:,d} B)")

    # 1. Load GSE166877 mRNA (12 true replicates ONLY — exact WP3.1 rule)
    cpm = pd.read_csv(WP0_DL / "GSE166877/GSE166877_CPMs_all.tsv.gz", sep="\t")
    sample_cols = [c for c in cpm.columns if re.match(r"^(HOS|DBTRG)_(IFN|K)_[123]$", c)]
    assert len(sample_cols) == 12, sample_cols
    gmat = cpm.groupby("gene_name")[sample_cols].sum()
    log_df = np.log2(np.maximum(gmat, 0.0) + 1.0)
    hos_mrna_fc = (log_df[["HOS_IFN_1", "HOS_IFN_2", "HOS_IFN_3"]].mean(axis=1)
                   - log_df[["HOS_K_1", "HOS_K_2", "HOS_K_3"]].mean(axis=1)).rename("mrna_log2FC")
    dbt_mrna_fc = (log_df[["DBTRG_IFN_1", "DBTRG_IFN_2", "DBTRG_IFN_3"]].mean(axis=1)
                   - log_df[["DBTRG_K_1", "DBTRG_K_2", "DBTRG_K_3"]].mean(axis=1)).rename("mrna_log2FC")

    with zipfile.ZipFile(ZIP_PATH) as zf:
        t1_title, s1 = read_zip_xlsx(zf, "Table S1.xlsx", 2)
        t2_title, s2 = read_zip_xlsx(zf, "Table S2.xlsx", 2)
        t3_title, s3 = read_zip_xlsx(zf, "Table S3.xlsx", 1)
        t4_title, s4 = read_zip_xlsx(zf, "Table S4.xlsx", 1)
        fig_s2_vsv = digitize_fig_s2_vsv(zf)

    print(f"[S1] {len(s1)} rows | {t1_title[:75]}")
    print(f"[S2] {len(s2)} rows | {t2_title[:75]}")
    print(f"[S3] {len(s3)} rows | {t3_title[:75]}")
    print(f"[S4] {len(s4)} rows | {t4_title[:75]}")

    # 2. Audit Table S1 (HOS DEGs) & Table S2 (DBTRG DEGs) vs GSE166877 CPMs_all
    deg_audit_rows = []
    deg_summary = {}
    for label, df_deg, mrna_fc, title in [
        ("Table_S1_HOS", s1, hos_mrna_fc, t1_title),
        ("Table_S2_DBTRG", s2, dbt_mrna_fc, t2_title),
    ]:
        df_deg = df_deg.copy()
        df_deg["Gene"] = df_deg["Gene"].astype(str).str.strip()
        df_deg["LogFC"] = pd.to_numeric(df_deg["LogFC"], errors="coerce")
        df_deg["FDR"] = pd.to_numeric(df_deg["FDR"], errors="coerce")
        # Aggregate duplicate symbols if any (keep lowest FDR)
        dup_n = int(df_deg["Gene"].duplicated().sum())
        dsub = df_deg.sort_values("FDR").drop_duplicates(subset=["Gene"])
        mg = dsub[["Gene", "LogFC", "FDR"]].merge(
            mrna_fc.reset_index().rename(columns={"gene_name": "Gene"}), on="Gene", how="inner"
        ).dropna(subset=["LogFC", "mrna_log2FC"])
        r_sp, p_sp = spearmanr(mg["LogFC"], mg["mrna_log2FC"])
        sign_agree = float((np.sign(mg["LogFC"]) == np.sign(mg["mrna_log2FC"])).mean())
        deg_summary[label] = {
            "source_title": title,
            "n_rows": int(len(df_deg)), "n_dup_gene": dup_n,
            "n_overlap_gse166877": int(len(mg)),
            "spearman_rho_vs_gse166877_log2cpm_fc": float(r_sp),
            "spearman_p": float(p_sp),
            "sign_agreement_IFN_vs_K": round(sign_agree, 6),
            "note": "Confirms positive LogFC = IFN > Mock (NO sign flip like GSE267610).",
        }
        for g in DELTA6 + KPNA3 + [x for x in ISG17_FROZEN if x not in DELTA6]:
            hits = dsub[dsub["Gene"] == g]
            if len(hits):
                r = hits.iloc[0]
                deg_audit_rows.append({"table": label, "gene": g, "present": True, "LogFC": float(r["LogFC"]), "FDR": float(r["FDR"])})
            else:
                deg_audit_rows.append({"table": label, "gene": g, "present": False, "LogFC": np.nan, "FDR": np.nan})
        print(f"  [DEG Audit {label}] rows={len(df_deg)}, overlap={len(mg)}, rho={r_sp:.5f}, sign_agree={sign_agree:.5f}")
    pd.DataFrame(deg_audit_rows).to_csv(HERE / "wp3_1_h2_s001_table_s1_s2_audit.tsv", sep="\t", index=False)

    # 3. Clean Diffacto tables S3 (DBTRG) & S4 (HOS)
    def clean_diffacto(df: pd.DataFrame) -> pd.DataFrame:
        d = df.copy()
        d["gene"] = d["gene"].astype(str).str.strip()
        d = d[(d["gene"] != "") & (d["gene"].str.lower() != "nan") & (d["gene"].str.lower() != "none")].copy()
        d["prot_log2FC"] = pd.to_numeric(d["log2(fold_change)"], errors="coerce")
        d["prot_fdr"] = pd.to_numeric(d["Benjamini Hochberg FDR"], errors="coerce")
        d["prot_ifn"] = pd.to_numeric(d["INTERFERON"], errors="coerce")
        d["prot_ctrl"] = pd.to_numeric(d["CONTROL"], errors="coerce")
        d["N.Pept"] = pd.to_numeric(d["N.Pept"], errors="coerce")
        d["S/N"] = pd.to_numeric(d["S/N"], errors="coerce")
        return d

    s3c = clean_diffacto(s3)
    s4c = clean_diffacto(s4)
    s3_uniq = s3c.sort_values("N.Pept", ascending=False).drop_duplicates(subset=["gene"])
    s4_uniq = s4c.sort_values("N.Pept", ascending=False).drop_duplicates(subset=["gene"])

    # 4. Cross-check Table S3 vs PRIDE PXD022868 (`wp3_1_h2_pxd022868_mrna_vs_protein.tsv`)
    pxd = pd.read_csv(HERE / "wp3_1_h2_pxd022868_mrna_vs_protein.tsv", sep="\t")
    chk_s3 = s3_uniq[["gene", "Protein", "N.Pept", "prot_log2FC", "prot_fdr"]].merge(
        pxd[["gene", "Protein", "prot_log2FC", "prot_fdr", "mrna_log2FC"]],
        on="gene", suffixes=("_S3", "_PXD"), how="inner"
    )
    fc_diff = np.abs(chk_s3["prot_log2FC_S3"] - chk_s3["prot_log2FC_PXD"])
    r_s3_pxd, _ = spearmanr(chk_s3["prot_log2FC_S3"], chk_s3["prot_log2FC_PXD"])
    chk_s3.to_csv(HERE / "wp3_1_h2_s001_dbtrg_s3_vs_pxd022868.tsv", sep="\t", index=False, float_format="%.6g")
    missing_in_s3 = sorted(set(pxd["gene"]) - set(s3_uniq["gene"]))
    s3_pxd_summary = {
        "n_s3_raw": int(len(s3)), "n_s3_valid_gene_uniq": int(len(s3_uniq)),
        "n_pxd_table": int(len(pxd)), "n_overlap": int(len(chk_s3)),
        "spearman_rho": float(r_s3_pxd),
        "max_abs_log2FC_diff": float(fc_diff.max()),
        "median_abs_log2FC_diff": float(fc_diff.median()),
        "exact_match_within_1e4": int((fc_diff <= 1e-4).sum()),
        "pxd_genes_absent_in_s3_excel_date_corruption": missing_in_s3,
    }
    print(f"  [S3 vs PXD022868] overlap={len(chk_s3)}/{len(pxd)}, rho={r_s3_pxd:.8f}, max|diff|={fc_diff.max():.3e}")

    # 5. NEW: HOS mRNA -> protein Spearman (Table S4 vs GSE166877 HOS 6 replicates)
    hos_mp = s4_uniq[["gene", "Protein", "N.Pept", "prot_ifn", "prot_ctrl", "prot_log2FC", "prot_fdr"]].merge(
        hos_mrna_fc.reset_index().rename(columns={"gene_name": "gene"}), on="gene", how="inner"
    )
    hos_mp.to_csv(HERE / "wp3_1_h2_s001_hos_mrna_vs_protein.tsv", sep="\t", index=False, float_format="%.6g")

    dbt_mp = s3_uniq[["gene", "Protein", "N.Pept", "prot_ifn", "prot_ctrl", "prot_log2FC", "prot_fdr"]].merge(
        dbt_mrna_fc.reset_index().rename(columns={"gene_name": "gene"}), on="gene", how="inner"
    )

    def summarize_mp(mp: pd.DataFrame, label: str) -> dict:
        out = {}
        out["all_overlap"] = boot_spearman(mp["mrna_log2FC"].to_numpy(), mp["prot_log2FC"].to_numpy(), rng, N_BOOT)
        sub_fdr = mp[mp["prot_fdr"] < 0.05]
        out["prot_FDR_lt005"] = boot_spearman(sub_fdr["mrna_log2FC"].to_numpy(), sub_fdr["prot_log2FC"].to_numpy(), rng, N_BOOT)
        sub_fc1 = mp[mp["mrna_log2FC"].abs() > 1.0]
        out["abs_mrna_log2FC_gt1"] = boot_spearman(sub_fc1["mrna_log2FC"].to_numpy(), sub_fc1["prot_log2FC"].to_numpy(), rng, N_BOOT)
        sub_frz = mp[mp["gene"].isin(ISG17_FROZEN)]
        out["ISG17_FROZEN"] = boot_spearman(sub_frz["mrna_log2FC"].to_numpy(), sub_frz["prot_log2FC"].to_numpy(), rng, N_BOOT)
        sub_alt = mp[mp["gene"].isin(ISG17_V1B_ALT)]
        out["ISG17_V1B_ALT"] = boot_spearman(sub_alt["mrna_log2FC"].to_numpy(), sub_alt["prot_log2FC"].to_numpy(), rng, N_BOOT)
        both = mp[(mp["mrna_log2FC"].abs() > 0.5) & (mp["prot_log2FC"].abs() > 0.5)].dropna(subset=["mrna_log2FC", "prot_log2FC"])
        out["sign_concordance_abs_gt05"] = {
            "n": int(len(both)),
            "same_sign_pct": round(float((np.sign(both["mrna_log2FC"]) == np.sign(both["prot_log2FC"])).mean() * 100), 2) if len(both) else None,
        }
        print(f"  [{label}] all n={out['all_overlap']['n']} rho={out['all_overlap']['rho']:+.4f} p={out['all_overlap']['p_two']:.3e} | "
              f"FDR<0.05 n={out['prot_FDR_lt005']['n']} rho={out['prot_FDR_lt005']['rho']:+.4f} | "
              f"|mRNA|>1 n={out['abs_mrna_log2FC_gt1']['n']} rho={out['abs_mrna_log2FC_gt1']['rho']:+.4f} | "
              f"ISG17_FRZ n={out['ISG17_FROZEN']['n']} rho={out['ISG17_FROZEN']['rho']:+.4f} p={out['ISG17_FROZEN']['p_two']:.4e}")
        return out

    hos_corr = summarize_mp(hos_mp, "HOS Table S4")
    dbt_corr = summarize_mp(dbt_mp, "DBTRG Table S3")

    # 6. Dual-line protein panel comparison (DELTA6, KPNA3, STAT_FB5, ISG17_FROZEN, ISG17_V1B_ALT)
    panel_union = []
    for g in DELTA6 + KPNA3 + STAT_FB5 + ISG17_FROZEN + ISG17_V1B_ALT:
        if g not in panel_union:
            panel_union.append(g)

    s3_idx = s3_uniq.set_index("gene")
    s4_idx = s4_uniq.set_index("gene")
    prows = []
    for g in panel_union:
        in_d = g in s3_idx.index
        in_h = g in s4_idx.index
        row = {
            "gene": g,
            "in_DELTA6": g in DELTA6, "in_KPNA3": g in KPNA3,
            "in_STAT_FB5": g in STAT_FB5, "in_ISG17_FROZEN": g in ISG17_FROZEN,
            "in_ISG17_V1B_ALT": g in ISG17_V1B_ALT,
            "DBTRG_prot_detected": in_d, "HOS_prot_detected": in_h,
            "DBTRG_prot_log2FC": float(s3_idx.loc[g, "prot_log2FC"]) if in_d else np.nan,
            "DBTRG_prot_fdr": float(s3_idx.loc[g, "prot_fdr"]) if in_d else np.nan,
            "DBTRG_mrna_log2FC": float(dbt_mrna_fc.loc[g]) if g in dbt_mrna_fc.index else np.nan,
            "HOS_prot_log2FC": float(s4_idx.loc[g, "prot_log2FC"]) if in_h else np.nan,
            "HOS_prot_fdr": float(s4_idx.loc[g, "prot_fdr"]) if in_h else np.nan,
            "HOS_mrna_log2FC": float(hos_mrna_fc.loc[g]) if g in hos_mrna_fc.index else np.nan,
        }
        prows.append(row)
    pdf = pd.DataFrame(prows)
    pdf["prot_log2FC_DBTRG_minus_HOS"] = pdf["DBTRG_prot_log2FC"] - pdf["HOS_prot_log2FC"]
    pdf.to_csv(HERE / "wp3_1_h2_s001_panel_comparison.tsv", sep="\t", index=False, float_format="%.6g")

    # Paired ISG17 protein log2FC DBTRG vs HOS
    def paired_isg_prot(col_flag: str) -> dict:
        sub = pdf[pdf[col_flag] & pdf["DBTRG_prot_detected"] & pdf["HOS_prot_detected"]].dropna(
            subset=["DBTRG_prot_log2FC", "HOS_prot_log2FC"]
        )
        diffs = (sub["DBTRG_prot_log2FC"] - sub["HOS_prot_log2FC"]).to_numpy(float)
        stat, p_w = wilcoxon(diffs) if len(diffs) >= 5 else (np.nan, np.nan)
        return {
            "n_paired": int(len(sub)),
            "genes": list(sub["gene"]),
            "DBTRG_median_log2FC": float(sub["DBTRG_prot_log2FC"].median()),
            "HOS_median_log2FC": float(sub["HOS_prot_log2FC"].median()),
            "DBTRG_mean_log2FC": float(sub["DBTRG_prot_log2FC"].mean()),
            "HOS_mean_log2FC": float(sub["HOS_prot_log2FC"].mean()),
            "median_diff_DBTRG_minus_HOS": float(np.median(diffs)),
            "mean_diff_DBTRG_minus_HOS": float(np.mean(diffs)),
            "n_DBTRG_gt_HOS": int((diffs > 0).sum()),
            "wilcoxon_stat": float(stat) if np.isfinite(stat) else None,
            "wilcoxon_p_two": float(p_w) if np.isfinite(p_w) else None,
        }

    paired_frz = paired_isg_prot("in_ISG17_FROZEN")
    paired_alt = paired_isg_prot("in_ISG17_V1B_ALT")
    print(f"  [Paired ISG17_FROZEN prot log2FC] n={paired_frz['n_paired']}, DBTRG med={paired_frz['DBTRG_median_log2FC']:+.3f} "
          f"vs HOS med={paired_frz['HOS_median_log2FC']:+.3f} (diff={paired_frz['median_diff_DBTRG_minus_HOS']:+.3f}, "
          f"DBTRG>HOS: {paired_frz['n_DBTRG_gt_HOS']}/{paired_frz['n_paired']}, Wilcoxon p={paired_frz['wilcoxon_p_two']:.4f})")
    print(f"  [Paired ISG17_V1B_ALT prot log2FC] n={paired_alt['n_paired']}, DBTRG med={paired_alt['DBTRG_median_log2FC']:+.3f} "
          f"vs HOS med={paired_alt['HOS_median_log2FC']:+.3f} (diff={paired_alt['median_diff_DBTRG_minus_HOS']:+.3f}, "
          f"DBTRG>HOS: {paired_alt['n_DBTRG_gt_HOS']}/{paired_alt['n_paired']}, Wilcoxon p={paired_alt['wilcoxon_p_two']:.4f})")

    det_hos = {g: bool(g in s4_idx.index) for g in DELTA6 + KPNA3}
    det_dbt = {g: bool(g in s3_idx.index) for g in DELTA6 + KPNA3}
    print(f"  [HOS S4 detection]   {det_hos}")
    print(f"  [DBTRG S3 detection] {det_dbt}")

    # 7. Check global proteome-wide IFN log2FC comparison (DBTRG vs HOS shared proteins)
    shared = s3_uniq[["gene", "prot_log2FC", "prot_fdr"]].merge(
        s4_uniq[["gene", "prot_log2FC", "prot_fdr"]], on="gene", suffixes=("_DBTRG", "_HOS")
    ).dropna()
    r_sh, p_sh = spearmanr(shared["prot_log2FC_DBTRG"], shared["prot_log2FC_HOS"])
    sh_sig = shared[(shared["prot_fdr_DBTRG"] < 0.05) | (shared["prot_fdr_HOS"] < 0.05)]
    r_shs, p_shs = spearmanr(sh_sig["prot_log2FC_DBTRG"], sh_sig["prot_log2FC_HOS"])

    # 8. Save results JSON
    out = {
        "schema": "wp3_1_h2_s001_closure@1",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "source_zip": {"path": str(ZIP_PATH.relative_to(ROOT)), "sha256": zip_sha, "bytes": int(ZIP_PATH.stat().st_size)},
        "seed": SEED, "n_boot": N_BOOT,
        "source_discrepancy_S1_S2": (
            "PMC9102229 XML states Table S1=DBTRG-05MG and Table S2=HOS; inside the zip, "
            "Table S1.xlsx is actually HOS (1,065 DEGs) and Table S2.xlsx is DBTRG-05MG (7,121 DEGs, header typo 'DBRTG-05MG'). "
            "Table S3 (DBTRG) and Table S4 (HOS) match the paper text."
        ),
        "table_s1_s2_deg_audit": deg_summary,
        "table_s3_vs_pxd022868": s3_pxd_summary,
        "table_s4_hos_counts": {"n_raw_rows": int(len(s4)), "n_valid_gene_uniq": int(len(s4_uniq)), "n_matched_gse166877": int(len(hos_mp))},
        "table_s3_dbt_counts": {"n_raw_rows": int(len(s3)), "n_valid_gene_uniq": int(len(s3_uniq)), "n_matched_gse166877": int(len(dbt_mp))},
        "hos_mrna_vs_protein": hos_corr,
        "dbtrg_mrna_vs_protein_s3": dbt_corr,
        "shared_proteome_dbtrg_vs_hos": {
            "n_shared": int(len(shared)), "rho": float(r_sh), "p_two": float(p_sh),
            "n_either_fdr05": int(len(sh_sig)), "rho_either_fdr05": float(r_shs), "p_either_fdr05": float(p_shs),
        },
        "panel_detection": {"HOS_S4": det_hos, "DBTRG_S3": det_dbt},
        "paired_isg17_prot_log2FC_DBTRG_vs_HOS": {
            "ISG17_FROZEN": paired_frz,
            "ISG17_V1B_ALT": paired_alt,
        },
        "kpna_protein_log2FC": pdf[pdf["in_KPNA3"]][
            ["gene", "DBTRG_prot_detected", "DBTRG_prot_log2FC", "DBTRG_prot_fdr",
             "HOS_prot_detected", "HOS_prot_log2FC", "HOS_prot_fdr"]
        ].replace({np.nan: None}).to_dict(orient="records"),
        "delta6_protein_log2FC": pdf[pdf["in_DELTA6"]][
            ["gene", "DBTRG_prot_detected", "DBTRG_prot_log2FC", "DBTRG_prot_fdr",
             "HOS_prot_detected", "HOS_prot_log2FC", "HOS_prot_fdr"]
        ].replace({np.nan: None}).to_dict(orient="records"),
        "figure_s2_vsv_phenotype": fig_s2_vsv,
    }
    (HERE / "wp3_1_h2_s001_results.json").write_text(json.dumps(out, indent=2, ensure_ascii=False), encoding="utf-8")

    # 9. Publication 3-panel figure (300 dpi PNG + PDF)
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.spines.top": False, "axes.spines.right": False})
    fig, axes = plt.subplots(1, 3, figsize=(13.2, 4.3), constrained_layout=True)

    # Panel A: HOS mRNA vs Protein log2FC (Table S4)
    ax = axes[0]
    ax.scatter(hos_mp["mrna_log2FC"], hos_mp["prot_log2FC"], s=6, alpha=0.22, color="#6c7a89", rasterized=True, label=f"All (n={len(hos_mp):,})")
    sig_h = hos_mp[hos_mp["prot_fdr"] < 0.05]
    ax.scatter(sig_h["mrna_log2FC"], sig_h["prot_log2FC"], s=9, alpha=0.5, color="#3b82b6", rasterized=True, label=f"Prot FDR<0.05 (n={len(sig_h):,})")
    isg_h = hos_mp[hos_mp["gene"].isin(ISG17_FROZEN)]
    ax.scatter(isg_h["mrna_log2FC"], isg_h["prot_log2FC"], s=38, color="#d9534f", edgecolor="white", linewidth=0.5, zorder=5, label=f"ISG17_FROZEN (n={len(isg_h)})")
    offsets = {
        "ISG15": (4, 1), "MX1": (4, 2), "MX2": (4, 2),
        "IFIT1": (4, 2), "IFIT3": (4, -9), "STAT1": (-26, 4),
        "DDX58": (-14, -10), "OAS2": (-20, 5),
    }
    for _, rr in isg_h.iterrows():
        ox, oy = offsets.get(rr["gene"], (3, 2))
        ax.annotate(rr["gene"], (rr["mrna_log2FC"], rr["prot_log2FC"]), fontsize=6.7, xytext=(ox, oy), textcoords="offset points")
    ax.axhline(0, color="#999", lw=0.6, ls="--"); ax.axvline(0, color="#999", lw=0.6, ls="--")
    ax.set_xlabel("HOS mRNA log2FC (IFN-α2b vs Mock)")
    ax.set_ylabel("HOS protein log2FC (Table S4, Diffacto)")
    ax.set_title(f"A. HOS mRNA→protein\nAll ρ={hos_corr['all_overlap']['rho']:+.3f}, ISG17 ρ={hos_corr['ISG17_FROZEN']['rho']:+.3f} (p={hos_corr['ISG17_FROZEN']['p_two']:.3f})")
    ax.legend(frameon=False, fontsize=7.2, loc="upper left")

    # Panel B: Paired ISG17_FROZEN protein log2FC DBTRG vs HOS
    ax = axes[1]
    sub_p = pdf[pdf["in_ISG17_FROZEN"] & pdf["DBTRG_prot_detected"] & pdf["HOS_prot_detected"]].sort_values("DBTRG_prot_log2FC")
    y = np.arange(len(sub_p))
    ax.barh(y + 0.18, sub_p["DBTRG_prot_log2FC"], height=0.35, color="#2c5d8a", label="DBTRG-05MG (higher Δ6)")
    ax.barh(y - 0.18, sub_p["HOS_prot_log2FC"], height=0.35, color="#d98a3c", label="HOS (lower Δ6)")
    ax.set_yticks(y); ax.set_yticklabels(sub_p["gene"], fontsize=8)
    ax.axvline(0, color="#555", lw=0.7)
    ax.set_xlabel("Protein log2FC (IFN-α2b vs Control)")
    ax.set_title(f"B. Paired ISG17_FROZEN (n={len(sub_p)})\nMed diff={paired_frz['median_diff_DBTRG_minus_HOS']:+.2f} (Wilcoxon p={paired_frz['wilcoxon_p_two']:.3f})")
    ax.legend(frameon=False, fontsize=7.3, loc="lower right")

    # Panel C: Figure S2 vector-digitized VSV sensitivity (HOS vs DBTRG-05MG)
    ax = axes[2]
    sel_conds = ["Control", "Interferon", "IFN_plus_Gefitinib_2uM"]
    cl_labels = ["Control", "IFN-α2β", "IFN + Gef."]
    x = np.arange(len(sel_conds))
    bmap = {(r["cell_line_by_legend_color"], r["condition"]): r for r in fig_s2_vsv["bars"]}
    for off, cl, col, lab in [
        (-0.18, "DBTRG-05MG", "#2c5d8a", "DBTRG-05MG (high Δ6)"),
        (+0.18, "HOS", "#d98a3c", "HOS (low Δ6)"),
    ]:
        vals = [bmap[(cl, c)]["lgTCID50_per_ml_mean"] for c in sel_conds]
        sds = [bmap[(cl, c)]["lgTCID50_per_ml_sd"] or 0.0 for c in sel_conds]
        ax.bar(x + off, vals, width=0.34, yerr=sds, capsize=3, color=col, edgecolor="white", label=lab)
    ax.set_xticks(x); ax.set_xticklabels(cl_labels)
    ax.set_ylabel("VSV sensitivity (lgTCID50/ml, Fig. S2*)")
    ax.set_ylim(0, 9.2)
    d_d = fig_s2_vsv["summary_by_line"]["DBTRG-05MG"]["drop_IFN_minus_Control"]
    d_h = fig_s2_vsv["summary_by_line"]["HOS"]["drop_IFN_minus_Control"]
    ax.set_title(f"C. VSV drop under IFN (*PDF vector)\nDBTRG: {d_d:+.2f} vs HOS: {d_h:+.2f} log10")
    ax.legend(frameon=False, fontsize=7.3, loc="upper right")

    fig.suptitle("PMC9102229 (GSE166877) dual-line proteomics & VSV phenotype closure (H2, n_cell=2; exploratory)", fontsize=10.5, fontweight="bold")
    fig.savefig(FIG_DIR / "fig_wp3_1_h2_dual_line_proteomics.png", dpi=300)
    fig.savefig(FIG_DIR / "fig_wp3_1_h2_dual_line_proteomics.pdf")
    plt.close(fig)
    print(f"[SAVED] wp3_1_h2_s001_results.json + TSVs + figures/fig_wp3_1_h2_dual_line_proteomics.{{png,pdf}}")
    print("[VSV Fig S2 summary]", fig_s2_vsv["summary_by_line"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
