#!/usr/bin/env python3
"""WP3.1 H1 closure — user-provided PMC12136899 `mmc8.xlsx` (IFNa vs mock proteomics, 4h/20h)
unlocks the preregistered H1 mRNA->protein correlation for GSE267610 (HEK293 +IFNa).

Preregistered primary metric (WP3_PREREGISTRATION_FROZEN_v1_0.json, H1_L1_mRNA_prot_267610):
    Spearman rho(-logFC_raw_mRNA_20h, log2FC_protein_20h) over ISG17 & full proteome overlap
    (expected positive, two-sided).  `wp3_1_h1_gse267610_4h_20h.tsv` already stores
    logFC_20h = -logFC_raw = logFC(IFN vs Mock), so the sign is directly aligned with the
    protein table's logFC_IFNa.20h (positive = higher in IFNa).

Inputs (read-only):
  <LOCAL_USER_DIR>\\Downloads\\mmc8.xlsx   (3,792,014 B, sha256 ec026458...)
  wp3_1_h1_gse267610_4h_20h.tsv                   (mRNA edgeR table, 60,642 genes)
Outputs (this directory):
  downloads/PMC12136899_mmc8.xlsx                  (copy of the user file; replaces reCAPTCHA HTML stub)
  downloads/PMC12136899_mmc8.pre_closure_recaptcha.html (byte copy of the previous HTML stub, audit)
  wp3_1_h1_mmc8_protein_test.tsv                   (sheet 1, 9,131 proteins)
  wp3_1_h1_mmc8_proteingroups.tsv                  (sheet 2, 10,184 protein groups)
  wp3_1_h1_mmc8_mrna_vs_protein.tsv                (merged mRNA x protein table)
  wp3_1_h1_mmc8_gate_results.json                  (all statistics + provenance)
  wp3_1_results.json                               (H1 section patched in place; other keys untouched)
"""
from __future__ import annotations

import hashlib
import json
import shutil
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import openpyxl
import pandas as pd
from scipy.stats import spearmanr

ROOT = Path(r"<WORKSPACE>")
HERE = ROOT / "analysis/flagship_v2_20261219/wp3_multivirus_validation/layer1_ifn_multiomics"
DL = HERE / "downloads"
SRC = Path(r"<LOCAL_USER_DIR>")
DST = DL / "PMC12136899_mmc8.xlsx"
HTML_BAK = DL / "PMC12136899_mmc8.pre_closure_recaptcha.html"

SEED = 20261220
N_BOOT = 10000

DELTA6 = ["IFNAR1", "IFNAR2", "IFNLR1", "IL10RB", "ISG15", "MX1"]
KPNA3 = ["KPNA1", "KPNA5", "KPNA6"]
ISG17 = [
    "ISG15", "MX1", "MX2", "OAS1", "OAS2", "IFIT1", "IFIT2", "IFIT3",
    "BST2", "RSAD2", "USP18", "STAT1", "IRF7", "IFI27", "IFI6", "DDX58", "IFIH1",
]


def sha256(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def boot_spearman(x: np.ndarray, y: np.ndarray, rng: np.random.Generator, n_boot: int = N_BOOT) -> dict:
    """Spearman rho + percentile bootstrap CI via rank-vectorised Pearson (equivalent to Spearman)."""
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
    rx = (rx - rx.mean()) / (rx.std() or 1.0)
    ry = (ry - ry.mean()) / (ry.std() or 1.0)
    rb = np.empty(n_boot, float)
    chunk = 500
    for start in range(0, n_boot, chunk):
        m = min(chunk, n_boot - start)
        idx = rng.integers(0, n, size=(m, n))
        a = rx[idx]  # m x n
        b = ry[idx]
        a = a - a.mean(axis=1, keepdims=True)
        b = b - b.mean(axis=1, keepdims=True)
        num = (a * b).sum(axis=1)
        den = np.sqrt((a * a).sum(axis=1) * (b * b).sum(axis=1))
        rb[start:start + m] = num / np.where(den > 0, den, np.nan)
    lo, hi = np.nanpercentile(rb, [2.5, 97.5])
    return {"n": int(n), "rho": float(r_obs), "p_two": float(p_obs), "ci95": [float(lo), float(hi)]}


def sheet_to_df(wb, name: str) -> pd.DataFrame:
    ws = wb[name]
    rows = list(ws.iter_rows(values_only=True))
    hdr = [str(h) if h is not None else f"col{i}" for i, h in enumerate(rows[0])]
    return pd.DataFrame(rows[1:], columns=hdr)


def main() -> int:
    # ---- 0. provenance: hash + copy + backup of the reCAPTCHA stub ----
    src_hash = sha256(SRC)
    assert SRC.stat().st_size == 3792014, SRC.stat().st_size
    assert src_hash.startswith("ec026458"), src_hash
    if DST.exists() and sha256(DST) != src_hash:
        old = DST.read_bytes()
        HTML_BAK.write_bytes(old)
        print(f"[backup] previous {DST.name} -> {HTML_BAK.name} ({len(old)} B, sha256 {hashlib.sha256(old).hexdigest()[:16]}...)")
    if (not DST.exists()) or sha256(DST) != src_hash:
        shutil.copy2(SRC, DST)
    assert sha256(DST) == src_hash
    print(f"[ok] copy {DST.name} sha256={src_hash[:16]}... size={DST.stat().st_size}")

    wb = openpyxl.load_workbook(DST, read_only=True, data_only=True)
    sheet_names = list(wb.sheetnames)
    df = sheet_to_df(wb, "test result, IFNa vs mock")
    df2 = sheet_to_df(wb, "search result, proteinGroups")
    wb.close()
    print("[sheets]", sheet_names, "| sheet1", df.shape, "| sheet2", df2.shape)

    df.to_csv(HERE / "wp3_1_h1_mmc8_protein_test.tsv", sep="\t", index=False)
    df2.to_csv(HERE / "wp3_1_h1_mmc8_proteingroups.tsv", sep="\t", index=False)

    # ---- 1. numeric coercion ----
    num_cols = ["logFC_IFNa.4h", "AveExpr_IFNa.4h", "P.Value_IFNa.4h", "FDR_IFNa.4h",
                "logFC_IFNa.20h", "AveExpr_IFNa.20h", "P.Value_IFNa.20h", "FDR_IFNa.20h"]
    for c in num_cols:
        df[c] = pd.to_numeric(df[c], errors="coerce")
    df["GeneName"] = df["GeneName"].astype(str).str.strip()
    dup_genes = int(df["GeneName"].duplicated().sum())
    n_missing_20h = int(df["logFC_IFNa.20h"].isna().sum())
    n_missing_4h = int(df["logFC_IFNa.4h"].isna().sum())
    onoff = {
        "4h": {str(k): int(v) for k, v in df["ON.OFF_IFNa.4h"].fillna("NA").astype(str).value_counts().items()},
        "20h": {str(k): int(v) for k, v in df["ON.OFF_IFNa.20h"].fillna("NA").astype(str).value_counts().items()},
    }
    print(f"[prot] genes={len(df)} dup_gene_names={dup_genes} NA_logFC_4h={n_missing_4h} NA_logFC_20h={n_missing_20h}")
    print("[prot] ON.OFF:", onoff)

    mrna = pd.read_csv(HERE / "wp3_1_h1_gse267610_4h_20h.tsv", sep="\t")
    print(f"[mrna] rows={len(mrna)} cols={list(mrna.columns)}")

    # ---- 2. merge ----
    m = mrna.merge(df, left_on="gene", right_on="GeneName", how="inner")
    m = m.assign(
        prot_logFC_4h=m["logFC_IFNa.4h"], prot_logFC_20h=m["logFC_IFNa.20h"],
        prot_FDR_4h=m["FDR_IFNa.4h"], prot_FDR_20h=m["FDR_IFNa.20h"],
        prot_AveExpr_4h=m["AveExpr_IFNa.4h"], prot_AveExpr_20h=m["AveExpr_IFNa.20h"],
        prot_ONOFF_4h=m["ON.OFF_IFNa.4h"], prot_ONOFF_20h=m["ON.OFF_IFNa.20h"],
    )
    keep = ["gene", "Protein.ID", "logFC_4h", "FDR_4h", "logFC_20h", "FDR_20h",
            "CPM_4h", "CPM_20h", "cpm_mock_mean",
            "prot_logFC_4h", "prot_FDR_4h", "prot_AveExpr_4h", "prot_ONOFF_4h",
            "prot_logFC_20h", "prot_FDR_20h", "prot_AveExpr_20h", "prot_ONOFF_20h"]
    mt = m[keep].copy()
    mt.to_csv(HERE / "wp3_1_h1_mmc8_mrna_vs_protein.tsv", sep="\t", index=False, float_format="%.6g")
    print(f"[merge] overlapping genes={len(mt)}  (mrna={len(mrna)}, prot={len(df)})")

    genes_missing_prot = sorted(set(mrna["gene"]) - set(df["GeneName"]))
    print(f"[merge] mRNA genes absent from mmc8 proteome: {len(genes_missing_prot)}")

    rng = np.random.default_rng(SEED)
    res: dict = {}

    def corr(dfr: pd.DataFrame, rna: str, prot: str, tag: str, nboot: int = N_BOOT) -> dict:
        sub = dfr[[rna, prot]].dropna()
        r = boot_spearman(sub[rna].to_numpy(float), sub[prot].to_numpy(float), rng, nboot)
        rho_s = "NA" if r["rho"] is None else f"{r['rho']:+.4f}"
        p_s = "NA" if r["p_two"] is None else f"{r['p_two']:.3e}"
        print(f"  {tag:42s} n={r['n']:5d} rho={rho_s} p={p_s} ci95={r['ci95']}")
        return r

    # ---- 3. preregistered primary metric (20h) + secondaries ----
    print("\n[H1 mRNA vs protein Spearman]")
    res["primary_20h_all_overlap"] = corr(mt, "logFC_20h", "prot_logFC_20h", "20h all mRNA-protein overlap")
    res["primary_20h_mrna_expr_cpm_gt1"] = corr(
        mt[mt["CPM_20h"] > 1.0], "logFC_20h", "prot_logFC_20h", "20h mRNA CPM>1")
    res["primary_20h_prot_FDR_lt005"] = corr(
        mt[mt["prot_FDR_20h"] < 0.05], "logFC_20h", "prot_logFC_20h", "20h protein FDR<0.05")
    res["primary_20h_abs_mrna_fc_gt1"] = corr(
        mt[mt["logFC_20h"].abs() > 1.0], "logFC_20h", "prot_logFC_20h", "20h |mRNA logFC|>1")
    res["primary_20h_isg17"] = corr(
        mt[mt["gene"].isin(ISG17)], "logFC_20h", "prot_logFC_20h", "20h ISG17 (frozen, n<=17)", 0)
    res["secondary_4h_all_overlap"] = corr(mt, "logFC_4h", "prot_logFC_4h", "4h all mRNA-protein overlap")
    res["secondary_4h_prot_FDR_lt005"] = corr(
        mt[mt["prot_FDR_4h"] < 0.05], "logFC_4h", "prot_logFC_4h", "4h protein FDR<0.05")
    res["secondary_4h_isg17"] = corr(
        mt[mt["gene"].isin(ISG17)], "logFC_4h", "prot_logFC_4h", "4h ISG17 (frozen, n<=17)", 0)
    res["secondary_4h_abs_mrna_fc_gt1"] = corr(
        mt[mt["logFC_4h"].abs() > 1.0], "logFC_4h", "prot_logFC_4h", "4h |mRNA logFC|>1")

    # ---- 4. sign concordance ----
    def sign_stats(dfr: pd.DataFrame, rna: str, prot: str) -> dict:
        sub = dfr[[rna, prot]].dropna()
        both_dir = sub[(sub[rna].abs() > 0.5) & (sub[prot].abs() > 0.5)]
        if len(both_dir) == 0:
            return {"n": 0}
        agree = float((np.sign(both_dir[rna]) == np.sign(both_dir[prot])).mean() * 100)
        return {"n": int(len(both_dir)), "same_sign_pct": round(agree, 2),
                "both_sig_prot_n": int(((dfr["prot_FDR_20h"] < 0.05) & (dfr[rna].abs() > 0.5)).sum())}

    res["sign_concordance_20h"] = sign_stats(mt, "logFC_20h", "prot_logFC_20h")
    res["sign_concordance_4h"] = sign_stats(mt, "logFC_4h", "prot_logFC_4h")
    print("[sign]", res["sign_concordance_20h"], res["sign_concordance_4h"])

    # ---- 5. panel gene-level table ----
    panel_genes = []
    for g in DELTA6 + KPNA3 + ISG17:
        if g not in panel_genes:
            panel_genes.append(g)
    piv = mt.set_index("gene")
    prows = []
    for g in panel_genes:
        if g not in piv.index:
            prows.append({"gene": g, "in_proteome": False})
            continue
        r = piv.loc[g]
        prows.append({
            "gene": g, "in_proteome": True,
            "mrna_logFC_4h": float(r["logFC_4h"]), "mrna_FDR_4h": float(r["FDR_4h"]),
            "mrna_logFC_20h": float(r["logFC_20h"]), "mrna_FDR_20h": float(r["FDR_20h"]),
            "prot_logFC_4h": None if pd.isna(r["prot_logFC_4h"]) else float(r["prot_logFC_4h"]),
            "prot_FDR_4h": None if pd.isna(r["prot_FDR_4h"]) else float(r["prot_FDR_4h"]),
            "prot_logFC_20h": None if pd.isna(r["prot_logFC_20h"]) else float(r["prot_logFC_20h"]),
            "prot_FDR_20h": None if pd.isna(r["prot_FDR_20h"]) else float(r["prot_FDR_20h"]),
            "prot_ONOFF_20h": None if pd.isna(r["prot_ONOFF_20h"]) else str(r["prot_ONOFF_20h"]),
        })
    res["panel_gene_level"] = prows
    res["panel_coverage"] = {
        "DELTA6_in_proteome": [p["gene"] for p in prows if p["gene"] in DELTA6 and p.get("in_proteome")],
        "DELTA6_missing": [g for g in DELTA6 if g not in piv.index],
        "KPNA3_in_proteome": [g for g in KPNA3 if g in piv.index],
        "ISG17_in_proteome": [g for g in ISG17 if g in piv.index],
        "ISG17_missing": [g for g in ISG17 if g not in piv.index],
    }

    # ---- 6. top concordant / discordant proteins (20h) ----
    d = mt.dropna(subset=["logFC_20h", "prot_logFC_20h"]).copy()
    d["both_up"] = (d["logFC_20h"] > 1) & (d["prot_logFC_20h"] > 1)
    res["top_protein_20h_by_FDR"] = d.nsmallest(15, "prot_FDR_20h")[
        ["gene", "logFC_20h", "prot_logFC_20h", "prot_FDR_20h"]].round(4).to_dict("records")

    out = {
        "schema": "wp3_1_h1_mmc8_gate@1",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "source_file": {
            "user_original_path": str(SRC), "copied_to": str(DST),
            "sha256": src_hash, "bytes": int(DST.stat().st_size),
            "sheets": sheet_names,
            "sheet1_shape": list(df.shape), "sheet2_shape": list(df2.shape),
            "sheet1_columns": list(df.columns),
            "prev_html_stub_backup": str(HTML_BAK) if HTML_BAK.exists() else None,
            "prev_html_stub_sha256": sha256(HTML_BAK) if HTML_BAK.exists() else None,
        },
        "counts": {
            "proteins_total": int(len(df)),
            "dup_gene_names": dup_genes,
            "prot_NA_logFC_4h": n_missing_4h,
            "prot_NA_logFC_20h": n_missing_20h,
            "prot_onoff": onoff,
            "mrna_genes": int(len(mrna)),
            "overlap_genes": int(len(mt)),
            "mrna_genes_absent_from_proteome": len(genes_missing_prot),
        },
        "seed": SEED, "n_boot": N_BOOT,
        "statistics": res,
        "interpretation_note": (
            "H1 preregistered primary metric = Spearman rho between IFN-vs-Mock mRNA logFC (20h, sign-fixed as "
            "-logFC_raw) and IFNa-vs-mock protein logFC (20h). Positive rho supports mRNA-level ranking transfer to protein; "
            "magnitude is attenuated relative to mRNA-only concordance by protein level, measurement noise, and proteome coverage."
        ),
    }
    (HERE / "wp3_1_h1_mmc8_gate_results.json").write_text(
        json.dumps(out, indent=2, ensure_ascii=False, default=str), encoding="utf-8")
    print("\n[saved] wp3_1_h1_mmc8_gate_results.json")

    # ---- 7. patch wp3_1_results.json H1 block (other keys untouched) ----
    rp = HERE / "wp3_1_results.json"
    full = json.loads(rp.read_text(encoding="utf-8"))
    h1 = full.get("H1", {})
    h1["status"] = "PROTEOMICS_GATE_CLOSED_BY_USER_PROVIDED_MMC8"
    h1["proteomics_access_note"] = h1.get("proteomics_access_note", "")
    h1["proteomics_gate_closure"] = {
        "closed_utc": out["generated_utc"],
        "source": "user-provided PMC12136899 mmc8.xlsx (sha256 %s)" % src_hash[:16],
        "n_proteins_sheet1": int(len(df)),
        "primary_20h": res["primary_20h_all_overlap"],
        "primary_20h_prot_FDR_lt005": res["primary_20h_prot_FDR_lt005"],
        "primary_20h_isg17": res["primary_20h_isg17"],
        "secondary_4h": res["secondary_4h_all_overlap"],
        "sign_concordance_20h": res["sign_concordance_20h"],
        "panel_coverage": res["panel_coverage"],
        "results_file": "wp3_1_h1_mmc8_gate_results.json",
        "merged_table": "wp3_1_h1_mmc8_mrna_vs_protein.tsv",
    }
    full["H1"] = h1
    rp.write_text(json.dumps(full, indent=2, ensure_ascii=False), encoding="utf-8")
    print("[patched] wp3_1_results.json H1.status ->", h1["status"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
