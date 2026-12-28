#!/usr/bin/env python3
"""Forensic mRNA-vs-protein audit for PXD022836 primary GBM line 3821 and PMC8582528 metadata check."""
from __future__ import annotations

import json
import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

HERE = Path("analysis/flagship_v2_20261219/wp3_multivirus_validation/layer1_ifn_multiomics")
XML_PATH = Path("analysis/flagship_v2_20261219/wp0_audit/metadata_raw/PMC8582528_GSE163949_GBM.xml")
ISG17 = {
    "ISG15", "MX1", "MX2", "OAS1", "OAS2", "OAS3", "OASL", "IFIT1", "IFIT2", "IFIT3",
    "IFITM1", "IFITM3", "RSAD2", "IFI44", "IFI44L", "STAT1", "RIGI",
}


def main() -> int:
    xml = XML_PATH.read_text(encoding="utf-8", errors="replace")
    txt = re.sub(r"<[^>]+>", " ", xml)
    txt = re.sub(r"\s+", " ", txt)
    paper_hits = {}
    for kw in ["PXD022836", "PXD022906", "3821", "4114", "4446", "5522", "5222", "5410", "IFN-β", "IFN-α"]:
        hits = [m.start() for m in re.finditer(re.escape(kw), txt, re.I)]
        paper_hits[kw] = len(hits)
        print(f"KW {kw:10s}: {len(hits):3d} hits")
        if hits and kw in ("PXD022836", "5222", "5410", "3821"):
            print("  snippet:", txt[max(0, hits[0] - 80): hits[0] + 180])

    # Load GSE163949 RNA counts for 3821
    emap = pd.read_csv(HERE / "wp3_1_ensg_to_hgnc_map.tsv", sep="\t").set_index("ensg")["hgnc"].to_dict()
    cnt_dir = next(p for p in (HERE / "downloads").iterdir() if "163949" in p.name and p.is_dir())
    # If nested folder, search recursively
    rna_files = sorted(cnt_dir.rglob("*3821*"))
    print("RNA 3821 files:", [p.name for p in rna_files])

    rna_cols = {}
    for rf in rna_files:
        m = re.search(r"(3821[ak][123])", rf.name)
        if not m or not rf.is_file():
            continue
        s = pd.read_csv(rf, sep="\t", header=None, names=["ensg", "cnt"])
        s = s[~s["ensg"].astype(str).str.startswith("__")]
        s["gene"] = s["ensg"].astype(str).str.split(".").str[0].map(emap).replace({"DDX58": "RIGI"})
        s = s.dropna(subset=["gene"]).groupby("gene")["cnt"].sum()
        rna_cols[m.group(1)] = np.log2(s / max(float(s.sum()), 1.0) * 1e6 + 1.0)

    audit = {"paper_keyword_hits": paper_hits, "rna_cols": sorted(rna_cols.keys())}
    if rna_cols:
        rdf = pd.DataFrame(rna_cols).fillna(0.0)
        a_c = [c for c in rdf.columns if "3821a" in c]
        k_c = [c for c in rdf.columns if "3821k" in c]
        rdf["rna_fc"] = rdf[a_c].mean(axis=1) - rdf[k_c].mean(axis=1)
        rdf["rna_k"] = rdf[k_c].mean(axis=1)
        rdf["rna_a"] = rdf[a_c].mean(axis=1)

        dl = HERE / "downloads" / "pride" / "PXD022836"
        pcols = {}
        for fp in sorted(dl.glob("*3821*_proteins_full.tsv")):
            m = re.search(r"(3821[KB]_\d)", fp.name)
            df = pd.read_csv(fp, sep="\t")
            df["gene"] = df["dbname"].astype(str).str.extract(r"GN=([A-Za-z0-9\-_]+)")[0].replace({"DDX58": "RIGI"})
            df["nsaf"] = pd.to_numeric(df["LFQ(NSAF)"], errors="coerce").fillna(0.0)
            g = df.dropna(subset=["gene"]).groupby("gene")["nsaf"].sum()
            pcols[m.group(1)] = np.log2(g / max(float(g.sum()), 1e-12) * 1e6 + 1.0)

        pdf = pd.DataFrame(pcols).fillna(0.0)
        pk = [c for c in pdf.columns if "3821K" in c]
        pb = [c for c in pdf.columns if "3821B" in c]
        pdf["prot_k_dep"] = pdf[pk].mean(axis=1)
        pdf["prot_b_dep"] = pdf[pb].mean(axis=1)
        pdf["prot_fc_dep"] = pdf["prot_b_dep"] - pdf["prot_k_dep"]
        pdf["det_n"] = (pdf[pk + pb] > 0).sum(axis=1)

        mg = rdf[["rna_fc", "rna_k", "rna_a"]].join(pdf[["prot_k_dep", "prot_b_dep", "prot_fc_dep", "det_n"]], how="inner")
        md = mg[mg["det_n"] >= 2].copy()
        mi = md[md.index.isin(ISG17)]
        mf = md[md["rna_fc"].abs() > 1.0]
        ms = md[(md["rna_fc"].abs() > 1.0) & (md["prot_fc_dep"].abs() > 1.0)]

        r_all = spearmanr(md["rna_fc"], md["prot_fc_dep"])
        r_big = spearmanr(mf["rna_fc"], mf["prot_fc_dep"])
        r_isg = spearmanr(mi["rna_fc"], mi["prot_fc_dep"])
        same_sign = float((np.sign(ms["rna_fc"]) == np.sign(ms["prot_fc_dep"])).mean() * 100.0)
        r_bl_k = spearmanr(md["rna_k"], md["prot_k_dep"])
        r_bl_b = spearmanr(md["rna_k"], md["prot_b_dep"])

        audit["line_3821_as_deposited"] = {
            "n_all_det_ge2": int(len(md)),
            "n_rna_abs_fc_gt1": int(len(mf)),
            "n_isg17_det": int(len(mi)),
            "n_both_abs_fc_gt1": int(len(ms)),
            "spearman_all_det": round(float(r_all.statistic), 4),
            "p_all_det": float(r_all.pvalue),
            "spearman_rna_gt1": round(float(r_big.statistic), 4),
            "p_rna_gt1": float(r_big.pvalue),
            "spearman_isg17": round(float(r_isg.statistic), 4),
            "p_isg17": float(r_isg.pvalue),
            "same_sign_pct_both_gt1": round(same_sign, 2),
            "baseline_rna_k_vs_prot_k_dep": round(float(r_bl_k.statistic), 4),
            "baseline_rna_k_vs_prot_b_dep": round(float(r_bl_b.statistic), 4),
            "isg17_mean_dep_B_minus_K": round(float((mi["prot_b_dep"] - mi["prot_k_dep"]).mean()), 3),
            "isg17_mean_swapped_K_minus_B": round(float((mi["prot_k_dep"] - mi["prot_b_dep"]).mean()), 3),
        }
        print("\nFORENSIC AUDIT (3821 as-deposited B - K vs RNA a - k):")
        print(json.dumps(audit["line_3821_as_deposited"], indent=2))
        md.reset_index().rename(columns={"index": "gene"}).to_csv(HERE / "wp3_1b_pxd022836_3821_mrna_vs_protein.tsv", sep="\t", index=False)

    (HERE / "wp3_1b_pxd022836_forensic_audit.json").write_text(json.dumps(audit, indent=2, ensure_ascii=False), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
