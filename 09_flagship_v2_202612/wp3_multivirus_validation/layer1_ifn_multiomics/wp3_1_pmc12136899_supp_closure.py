#!/usr/bin/env python3
"""WP3.1e closure — PMC12136899 (GSE267610) remaining supplements mmc7, mmc9, mmc10, mmc11, mmc12, mmc13.

All outputs are SUPPLEMENTARY / EXPLORATORY and do NOT alter frozen `m = 9` or `H1` closure (`mmc8.xlsx`).
Key scientific checks:
  1. mmc9.xlsx (Table S3, RNA-seq 4h/20h): third-party verification of the WP0.2 GSE267610 sign-flip
     discovery (`-logFC_raw` in `wp3_1_h1_gse267610_4h_20h.tsv` vs publisher `mmc9.xlsx` `logFC`).
  2. mmc7.xlsx (Table S1, HEK293 vs HEK293T baseline proteome, 8,047 proteins): 5th proteome receptor
     dropout check + DELTA6 / KPNA3 / STAT_FB5 / ISG17 baseline differences between less-permissive HEK293
     and more-permissive HEK293T (HIV-1 / SINV context, Chen et al. 2025).
  3. mmc10.xlsx (Table S4, IFN-a phosphoproteome 10 min & 4h, 8,313 combined sites): check STAT1/STAT2/
     IRF9/IFNAR/JAK1/TYK2/KPNA/ISG17 phosphosite dynamics.
  4. mmc11.xlsx (Table S5, KSEA): significant kinases at 10 min & 4h (FDR < 0.05 / < 0.1).
  5. mmc12.xlsx (Table S6, candidate scoring table, 11,153 genes): rank & scores of panel genes.
  6. mmc13.docx: full supplementary table/figure directory verification.
"""
from __future__ import annotations

import hashlib
import json
import xml.etree.ElementTree as ET
import zipfile
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import openpyxl
import pandas as pd
from scipy.stats import spearmanr

ROOT = Path(r"<WORKSPACE>")
HERE = ROOT / "analysis/flagship_v2_20261219/wp3_multivirus_validation/layer1_ifn_multiomics"
DL = HERE / "downloads"

DELTA6 = ["IFNAR1", "IFNAR2", "IFNLR1", "IL10RB", "ISG15", "MX1"]
KPNA3 = ["KPNA1", "KPNA5", "KPNA6"]
STAT_FB5 = ["STAT1", "STAT2", "IRF9", "SOCS1", "USP18"]
JAK_TYK = ["JAK1", "JAK2", "TYK2", "IRF3", "TBK1", "MAVS"]
ISG17_FROZEN = [
    "ISG15", "MX1", "MX2", "OAS1", "OAS2", "IFIT1", "IFIT2", "IFIT3",
    "BST2", "RSAD2", "USP18", "STAT1", "IRF7", "IFI27", "IFI6", "DDX58", "IFIH1",
]
PANEL_ALL = []
for _g in DELTA6 + KPNA3 + STAT_FB5 + JAK_TYK + ISG17_FROZEN:
    if _g not in PANEL_ALL:
        PANEL_ALL.append(_g)


def sha256(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for ch in iter(lambda: f.read(1 << 20), b""):
            h.update(ch)
    return h.hexdigest()


def sheet_df(wb, name: str) -> pd.DataFrame:
    ws = wb[name]
    rows = list(ws.iter_rows(values_only=True))
    hdr = [str(x).strip() if x is not None else f"col{i}" for i, x in enumerate(rows[0])]
    return pd.DataFrame(rows[1:], columns=hdr)


def main() -> int:
    # 0. Catalog mmc13.docx
    m13 = DL / "PMC12136899_mmc13.docx"
    with zipfile.ZipFile(m13) as z:
        root_xml = ET.fromstring(z.read("word/document.xml"))
        ns = {"w": "http://schemas.openxmlformats.org/wordprocessingml/2006/main"}
        paras = ["".join(p.itertext()).strip() for p in root_xml.findall(".//w:p", ns)]
        paras = [p for p in paras if p]
    (HERE / "wp3_1_pmc12136899_mmc13_catalog.txt").write_text("\n".join(paras), encoding="utf-8")
    supp_listing = [p for p in paras if p.startswith("Supplementary Figure S") or p.startswith("Supplementary Table S")]
    print(f"[mmc13] {len(paras)} paras, {len(supp_listing)} S-entries")

    # 1. mmc9.xlsx (Table S3: IFN-a vs mock RNA-seq 4h & 20h) vs wp3_1_h1_gse267610_4h_20h.tsv
    m9 = DL / "PMC12136899_mmc9.xlsx"
    wb = openpyxl.load_workbook(m9, read_only=True, data_only=True)
    m9_4 = sheet_df(wb, "IFNA4h_vs_mock")
    m9_20 = sheet_df(wb, "IFNA20h_vs_mock")
    wb.close()

    h1_mrna = pd.read_csv(HERE / "wp3_1_h1_gse267610_4h_20h.tsv", sep="\t")
    # Load original GEO CSVs directly by Ensembl ID too for exact 60,676-row check!
    wp0_g = ROOT / "analysis/flagship_v2_20261219/wp0_audit/downloads/GSE267610"
    geo20 = pd.read_csv(wp0_g / "GSE267610_HEK293_20h-VS-HEK293_mock_allgenes_edgeR_-_HEK293_20h-VS-HEK293_mock_allgenes_edgeR.csv.gz")
    geo4 = pd.read_csv(wp0_g / "GSE267610_HEK293_4h-VS-HEK293_mock_allgenes_edgeR_-_HEK293_4h-VS-HEK293_mock_allgenes_edgeR.csv.gz")

    xchk = {}
    xchk_rows = []
    for tag, m9_df, geo_df, h1_col in [
        ("4h", m9_4, geo4, "logFC_4h"),
        ("20h", m9_20, geo20, "logFC_20h"),
    ]:
        a = m9_df[["ID", "GeneName", "logFC", "FDR"]].copy()
        a["logFC"] = pd.to_numeric(a["logFC"], errors="coerce")
        a["FDR"] = pd.to_numeric(a["FDR"], errors="coerce")
        # Check exact Ensembl ID join vs negated GEO CSV logFC
        g = geo_df[["ID", "NAME", "logFC", "FDR"]].copy()
        g["neg_geo_logFC"] = -pd.to_numeric(g["logFC"], errors="coerce")
        j = a.merge(g[["ID", "logFC", "neg_geo_logFC", "FDR"]], on="ID", suffixes=("_mmc9", "_geo"), how="inner").dropna(
            subset=["logFC_mmc9", "neg_geo_logFC"]
        )
        diff_neg = np.abs(j["logFC_mmc9"] - j["neg_geo_logFC"])
        diff_raw = np.abs(j["logFC_mmc9"] - j["logFC_geo"])
        r_neg, _ = spearmanr(j["logFC_mmc9"], j["neg_geo_logFC"])
        r_raw, _ = spearmanr(j["logFC_mmc9"], j["logFC_geo"])
        nz = j[j["logFC_mmc9"].abs() > 0.0]
        sa_neg = float((np.sign(nz["logFC_mmc9"]) == np.sign(nz["neg_geo_logFC"])).mean())
        sa_raw = float((np.sign(nz["logFC_mmc9"]) == np.sign(nz["logFC_geo"])).mean())

        # Also check gene-level join vs wp3_1_h1_gse267610_4h_20h.tsv (used in H1!)
        a_dedup = a.sort_values("FDR").drop_duplicates(subset=["GeneName"])
        jh = a_dedup.merge(h1_mrna[["gene", h1_col]], left_on="GeneName", right_on="gene", how="inner").dropna(subset=["logFC", h1_col])
        r_h1, _ = spearmanr(jh["logFC"], jh[h1_col])
        xchk[tag] = {
            "n_mmc9_rows": int(len(m9_df)), "n_geo_rows": int(len(geo_df)),
            "n_joined_by_ensg": int(len(j)),
            "spearman_vs_neg_geo_logFC": float(r_neg),
            "spearman_vs_raw_geo_logFC": float(r_raw),
            "max_abs_diff_vs_neg_geo": float(diff_neg.max()),
            "median_abs_diff_vs_neg_geo": float(diff_neg.median()),
            "exact_match_neg_within_1e6": int((diff_neg <= 1e-6).sum()),
            "sign_agreement_vs_neg_geo_nonzero": round(sa_neg, 6),
            "sign_agreement_vs_raw_geo_nonzero": round(sa_raw, 6),
            "n_joined_h1_tsv_by_gene": int(len(jh)),
            "spearman_vs_h1_tsv": float(r_h1),
        }
        print(f"  [mmc9 {tag}] joined={len(j)}/{len(m9_df)} rho_vs_neg={r_neg:.8f} max|diff|={diff_neg.max():.3e} "
              f"exact<=1e-6={int((diff_neg<=1e-6).sum())} sign_neg={sa_neg:.6f} sign_raw={sa_raw:.6f}")
        # Export panel genes crosscheck
        for gsym in DELTA6 + KPNA3 + [x for x in ISG17_FROZEN if x not in DELTA6]:
            hits = j[j["GeneName"] == gsym]
            if len(hits):
                rr = hits.iloc[0]
                xchk_rows.append({
                    "timepoint": tag, "gene": gsym, "ID": rr["ID"],
                    "mmc9_logFC": float(rr["logFC_mmc9"]),
                    "geo_raw_logFC": float(rr["logFC_geo"]),
                    "neg_geo_logFC": float(rr["neg_geo_logFC"]),
                    "abs_diff_neg": float(abs(rr["logFC_mmc9"] - rr["neg_geo_logFC"])),
                    "mmc9_FDR": float(rr["FDR_mmc9"]),
                })
    pd.DataFrame(xchk_rows).to_csv(HERE / "wp3_1_pmc12136899_mmc9_crosscheck.tsv", sep="\t", index=False)

    # 2. mmc7.xlsx (Table S1: HEK293 vs HEK293T baseline deep proteome)
    m7 = DL / "PMC12136899_mmc7.xlsx"
    wb = openpyxl.load_workbook(m7, read_only=True, data_only=True)
    m7_t = sheet_df(wb, "test result, HEK293vsHEK293T")
    m7_pg = sheet_df(wb, "search result, proteinGroups")
    wb.close()
    m7_t["GeneName"] = m7_t["GeneName"].astype(str).str.strip()
    for c in ["logFC", "AveExpr", "P.Value", "FDR"]:
        m7_t[c] = pd.to_numeric(m7_t[c], errors="coerce")
    m7_quant = m7_t.dropna(subset=["logFC"])
    m7_idx = m7_t.drop_duplicates(subset=["GeneName"]).set_index("GeneName")
    m7_rows = []
    for g in PANEL_ALL:
        if g in m7_idx.index:
            r = m7_idx.loc[g]
            raw_lfc = None if pd.isna(r["logFC"]) else float(r["logFC"])
            m7_rows.append({
                "gene": g, "in_table": True,
                "quantified_logFC": pd.notna(r["logFC"]),
                "logFC_raw_mmc7_293T_vs_293": raw_lfc,
                "logFC_HEK293_vs_HEK293T_negated": None if raw_lfc is None else -raw_lfc,
                "AveExpr": None if pd.isna(r["AveExpr"]) else float(r["AveExpr"]),
                "FDR": None if pd.isna(r["FDR"]) else float(r["FDR"]),
                "ON_OFF_HEK": None if pd.isna(r["ON.OFF_HEK"]) or str(r["ON.OFF_HEK"]).strip() == "" else str(r["ON.OFF_HEK"]).strip(),
            })
        else:
            m7_rows.append({"gene": g, "in_table": False, "quantified_logFC": False,
                            "logFC_raw_mmc7_293T_vs_293": None, "logFC_HEK293_vs_HEK293T_negated": None,
                            "AveExpr": None, "FDR": None, "ON_OFF_HEK": None})
    pd.DataFrame(m7_rows).to_csv(HERE / "wp3_1_pmc12136899_mmc7_panel.tsv", sep="\t", index=False)
    m7_det = {g: bool(g in m7_idx.index and pd.notna(m7_idx.loc[g, "logFC"])) for g in DELTA6 + KPNA3}
    m7_det_any = {g: bool(g in m7_idx.index) for g in DELTA6 + KPNA3}
    m7_isg_fc = [r["logFC_HEK293_vs_HEK293T_negated"] for r in m7_rows if r["gene"] in ISG17_FROZEN and r["logFC_HEK293_vs_HEK293T_negated"] is not None]
    m7_kpna = [r for r in m7_rows if r["gene"] in KPNA3]
    print(f"  [mmc7] rows={len(m7_t)} (quant={len(m7_quant)}, pg={len(m7_pg)}), det_quant={m7_det}, ISG17_med_logFC(293-293T)={np.median(m7_isg_fc) if m7_isg_fc else None}")

    # 3. mmc10.xlsx (Table S4: IFN-a phosphoproteome 10 min & 4h)
    m10 = DL / "PMC12136899_mmc10.xlsx"
    wb = openpyxl.load_workbook(m10, read_only=True, data_only=True)
    m10_sheets = list(wb.sheetnames)
    m10_comb = sheet_df(wb, "Combined test result")
    m10_ore = sheet_df(wb, "test result, OrbitrapElite")
    m10_qex = sheet_df(wb, "test result, Q-Exactive")
    wb.close()
    m10_comb["GeneName"] = m10_comb["GeneName"].astype(str).str.strip()
    m10_cols = list(m10_comb.columns)
    for c in m10_cols:
        if any(k in c for k in ("logFC", "P.Value", "FDR", "Z.score", "AveExpr")):
            m10_comb[c] = pd.to_numeric(m10_comb[c], errors="coerce")
    # Identify 10min & 4h FDR columns
    fdr_10 = "FDR_Phospho.10min"
    fdr_4h = "FDR_Phospho.4h"
    lfc_10 = "logFC_Phospho.10min"
    lfc_4h = "logFC_Phospho.4h"
    n_sig10 = int((m10_comb[fdr_10] < 0.05).sum()) if fdr_10 in m10_comb.columns else None
    n_sig4 = int((m10_comb[fdr_4h] < 0.05).sum()) if fdr_4h in m10_comb.columns else None
    n_sig10_01 = int((m10_comb[fdr_10] < 0.1).sum()) if fdr_10 in m10_comb.columns else None
    n_sig4_01 = int((m10_comb[fdr_4h] < 0.1).sum()) if fdr_4h in m10_comb.columns else None
    # Extract panel genes phosphosites
    p_comb = m10_comb[m10_comb["GeneName"].isin(PANEL_ALL)].copy()
    keep_c = [c for c in ["GeneName", "Phosphosite", "Positions.within.proteins_Phospho.10min",
                          "logFC_Phospho.10min", "FDR_Phospho.10min", "Z.score_Phospho.10min", "ON.OFF_Phospho.10min",
                          "logFC_Phospho.4h", "FDR_Phospho.4h", "Z.score_Phospho.4h", "ON.OFF_Phospho.4h"] if c in p_comb.columns]
    p_comb[keep_c].to_csv(HERE / "wp3_1_pmc12136899_mmc10_phospho_panel.tsv", sep="\t", index=False)
    sig_panel = p_comb[((p_comb[fdr_10] < 0.1) if fdr_10 in p_comb else False) | ((p_comb[fdr_4h] < 0.1) if fdr_4h in p_comb else False)]
    print(f"  [mmc10] comb={len(m10_comb)} (ORE={len(m10_ore)}, QEx={len(m10_qex)}), "
          f"sig@0.05: 10m={n_sig10}, 4h={n_sig4} | panel sites={len(p_comb)} (FDR<0.1: {len(sig_panel)})")

    # 4. mmc11.xlsx (Table S5: KSEA)
    m11 = DL / "PMC12136899_mmc11.xlsx"
    wb = openpyxl.load_workbook(m11, read_only=True, data_only=True)
    m11_cur = sheet_df(wb, "curated_kinases")
    m11_ct = sheet_df(wb, "curated+textmining_kinases")
    m11_ctp = sheet_df(wb, "curated+textmining+predict")
    wb.close()
    ksea_summary = {}
    top_ksea = []
    for kname, kdf in [("curated", m11_cur), ("curated_textmining", m11_ct), ("curated_textmining_predict", m11_ctp)]:
        for c in kdf.columns:
            if any(x in c for x in ("logFC", "Z.score", "P.Value", "FDR", "Substrate.number")):
                kdf[c] = pd.to_numeric(kdf[c], errors="coerce")
        s10 = int((kdf["KS.FDR_IFNA.10min.vs.mock"] < 0.05).sum())
        s4 = int((kdf["KS.FDR_IFNA.4h.vs.mock"] < 0.05).sum())
        s10_01 = int((kdf["KS.FDR_IFNA.10min.vs.mock"] < 0.1).sum())
        s4_01 = int((kdf["KS.FDR_IFNA.4h.vs.mock"] < 0.1).sum())
        ksea_summary[kname] = {"n_kinases": int(len(kdf)), "fdr05_10min": s10, "fdr05_4h": s4, "fdr10_10min": s10_01, "fdr10_4h": s4_01}
        sub_k = kdf[(kdf["KS.FDR_IFNA.10min.vs.mock"] < 0.1) | (kdf["KS.FDR_IFNA.4h.vs.mock"] < 0.1) |
                    (kdf["Kinase"].astype(str).str.upper().str.contains("JAK|TYK|STAT|TBK|IKB|PKR|EIF2AK"))].copy()
        sub_k["source_sheet"] = kname
        top_ksea.append(sub_k)
        print(f"  [mmc11 {kname}] n={len(kdf)}, FDR<0.05: 10m={s10}/4h={s4}, FDR<0.1: 10m={s10_01}/4h={s4_01}")
    pd.concat(top_ksea, ignore_index=True).to_csv(HERE / "wp3_1_pmc12136899_mmc11_ksea_top.tsv", sep="\t", index=False)

    # 5. mmc12.xlsx (Table S6: candidate scoring table, 11,153 genes)
    m12 = DL / "PMC12136899_mmc12.xlsx"
    wb = openpyxl.load_workbook(m12, read_only=True, data_only=True)
    m12_sc = sheet_df(wb, "scoring table")
    wb.close()
    m12_sc["Gene.names"] = m12_sc["Gene.names"].astype(str).str.strip()
    m12_sc["Score.all.data"] = pd.to_numeric(m12_sc["Score.all.data"], errors="coerce")
    m12_sc["Score.IFN.data"] = pd.to_numeric(m12_sc["Score.IFN.data"], errors="coerce")
    m12_sc["rank_all"] = m12_sc["Score.all.data"].rank(ascending=False, method="min")
    # Match any semicolon-delimited gene symbol
    def find_gene_rows(g: str) -> pd.DataFrame:
        return m12_sc[m12_sc["Gene.names"].apply(lambda s: g in [t.strip() for t in s.split(";")])]
    p12_rows = []
    for g in PANEL_ALL:
        hits = find_gene_rows(g)
        if len(hits):
            r = hits.iloc[0]
            p12_rows.append({
                "gene": g, "in_mmc12": True, "Gene_names": r["Gene.names"],
                "Score_HEK293T": r.get("Score.HEK293T.data"), "Score_IFN": r.get("Score.IFN.data"),
                "Score_exclude_HEK293T": r.get("Score.exclude.HEK293T"),
                "Score_all_data": r.get("Score.all.data"), "rank_all": r.get("rank_all"),
            })
        else:
            p12_rows.append({"gene": g, "in_mmc12": False})
    pd.DataFrame(p12_rows).to_csv(HERE / "wp3_1_pmc12136899_mmc12_panel.tsv", sep="\t", index=False)
    n_marked = int(pd.to_numeric(m12_sc.iloc[:, 11], errors="coerce").fillna(0).gt(0).sum())
    print(f"  [mmc12] rows={len(m12_sc)}, marked_interested={n_marked}, panel_hits={sum(1 for r in p12_rows if r['in_mmc12'])}/{len(PANEL_ALL)}")

    # 6. Save results JSON
    out = {
        "schema": "wp3_1_pmc12136899_supp_closure@1",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "role": "SUPPLEMENTARY_EXPLORATORY_DOES_NOT_ALTER_M9_OR_H1_MMC8",
        "files_sha256": {
            fn: {"bytes": (DL / fn).stat().st_size, "sha256": sha256(DL / fn)}
            for fn in ["PMC12136899_mmc7.xlsx", "PMC12136899_mmc8.xlsx", "PMC12136899_mmc9.xlsx",
                       "PMC12136899_mmc10.xlsx", "PMC12136899_mmc11.xlsx", "PMC12136899_mmc12.xlsx", "PMC12136899_mmc13.docx"]
        },
        "mmc13_directory": supp_listing,
        "mmc9_rna_seq_sign_flip_crosscheck": xchk,
        "mmc7_hek293_vs_293t_proteome": {
            "sign_convention_note": (
                "INVERTED relative to sheet name 'test result, HEK293vsHEK293T': PMC12136899_fullText.xml explicitly states "
                "RIG-I (DDX58) and MAVS are MORE abundant in HEK293 than HEK293T, yet raw mmc7 logFC is DDX58=-4.139 and "
                "MAVS=-1.556. Therefore raw logFC = HEK293T/HEK293; negated value = HEK293/HEK293T (less-permissive / more-permissive)."
            ),
            "n_test_rows": int(len(m7_t)), "n_quantified_logFC": int(len(m7_quant)), "n_proteinGroups": int(len(m7_pg)),
            "n_fdr_lt005": int((m7_t["FDR"] < 0.05).sum()),
            "panel_detection_quantified": m7_det, "panel_detection_any_row": m7_det_any,
            "ISG17_quant_n": len(m7_isg_fc),
            "ISG17_median_logFC_293_vs_293T_negated": float(np.median(m7_isg_fc)) if m7_isg_fc else None,
            "KPNA3_rows": m7_kpna,
            "DELTA6_rows": [r for r in m7_rows if r["gene"] in DELTA6],
            "innate_key_rows": [r for r in m7_rows if r["gene"] in ("DDX58", "MAVS", "JAK1", "TYK2", "STAT1", "STAT2", "IRF3", "TBK1")],
        },
        "mmc10_phosphoproteome": {
            "sheets": m10_sheets, "columns_combined": m10_cols,
            "n_combined": int(len(m10_comb)), "n_orbitrap_elite": int(len(m10_ore)), "n_qexactive": int(len(m10_qex)),
            "sig_fdr05_10min": n_sig10, "sig_fdr05_4h": n_sig4,
            "sig_fdr10_10min": n_sig10_01, "sig_fdr10_4h": n_sig4_01,
            "panel_sites_total": int(len(p_comb)),
            "panel_sites_fdr10": int(len(sig_panel)),
            "panel_sites_fdr10_records": sig_panel[keep_c].replace({np.nan: None}).to_dict(orient="records"),
        },
        "mmc11_ksea": ksea_summary,
        "mmc12_candidate_scoring": {
            "n_rows": int(len(m12_sc)), "n_marked_interested": n_marked,
            "panel_hits": sum(1 for r in p12_rows if r["in_mmc12"]),
            "top_panel_by_score_all": sorted(
                [r for r in p12_rows if r["in_mmc12"] and pd.notna(r.get("Score_all_data"))],
                key=lambda x: -float(x["Score_all_data"])
            )[:12],
        },
    }
    (HERE / "wp3_1_pmc12136899_supp_results.json").write_text(json.dumps(out, indent=2, ensure_ascii=False, default=str), encoding="utf-8")
    print("[SAVED] wp3_1_pmc12136899_supp_results.json + TSVs + mmc13 catalog")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
