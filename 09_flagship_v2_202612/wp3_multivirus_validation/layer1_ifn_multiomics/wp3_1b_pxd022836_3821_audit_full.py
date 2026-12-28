#!/usr/bin/env python3
"""WP3.1b (v2): mRNA<->protein forensic audit, full 120-run version.

Paired design: GSE163949 RNA-seq (IFN-alpha2b 'a' vs mock 'k', 3+3 replicates) vs PXD022836
LFQ proteomics (as-deposited file-name conditions A/B/K).  GSE163949 covers four of the eight
primary GBM lines: 3821, 4114, 4446 (=PXD022836 file prefix 4466), 5522.

For every line the audit reports, WITHOUT flipping any label:
  * Spearman rho between RNA(log2 per-million) and each protein condition (A/B/K) baseline,
    for the RNA mock arm 'k' and the RNA IFN arm 'a'  -> which deposited protein arm behaves
    like the RNA mock/IFN arm;
  * Spearman rho between RNA log2FC (a - k) and each candidate protein log2FC
    (A-K, B-K, K-A, K-B, A-B, B-A);
  * sign agreement on the |log2FC|>1 subset and the ISG17_frozen subset.

The renormalisation is the same as in ``wp3_1b_pxd022836_analyze_full.py`` (imported), so the
per-gene protein quantities are identical to the ones behind the contrast tables.  The v1
audit script ``wp3_1b_pxd022836_3821_audit.py`` is left untouched; note it can no longer be
re-run after the 120-run download because it globs the 3821A files it cannot label.

Run:  python wp3_1b_pxd022836_3821_audit_full.py
"""
from __future__ import annotations

import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

HERE = Path("analysis/flagship_v2_20261219/wp3_multivirus_validation/layer1_ifn_multiomics")
sys.path.insert(0, str(HERE))
from wp3_1b_pxd022836_analyze_full import (  # noqa: E402
    ISG17_FROZEN, ISG17_V1B_ALT, build_matrices, canon, contrast_stats,
)

RNA_DIR = HERE / "downloads" / "GSE163949_counts"
HGNC_MAP = HERE / "wp3_1_ensg_to_hgnc_map.tsv"
RNA_LINES = {"3821": "3821", "4114": "4114", "4466": "4446", "5522": "5522"}


def load_rna() -> pd.DataFrame:
    """GSE163949 counts -> log2 per-million matrix (genes x <line><a|k><rep>)."""
    emap = pd.read_csv(HGNC_MAP, sep="\t").set_index("ensg")["hgnc"].to_dict()
    cols = {}
    for rf in sorted(RNA_DIR.glob("*.counts.txt.gz")):
        m = re.search(r"_(\d{4})([ak])(\d)\.counts\.txt\.gz$", rf.name)
        if not m:
            continue
        s = pd.read_csv(rf, sep="\t", header=None, names=["ensg", "cnt"])
        s = s[~s["ensg"].astype(str).str.startswith("__")]
        s["gene"] = s["ensg"].astype(str).str.split(".").str[0].map(emap).map(
            lambda g: canon(g) if isinstance(g, str) else g)
        s = s.dropna(subset=["gene"]).groupby("gene")["cnt"].sum()
        cols[f"{m.group(1)}{m.group(2)}{m.group(3)}"] = np.log2(
            s / max(float(s.sum()), 1.0) * 1e6 + 1.0)
    return pd.DataFrame(cols).fillna(0.0)


def main() -> int:
    meta_df, log2pm, psm, metric = build_matrices()
    rna = load_rna()
    print(f"[rna] {rna.shape} columns={list(rna.columns)}")
    print(f"[prot] {log2pm.shape} metric={metric}")

    audits = {}
    paired_3821 = None
    rows = []
    for pline, rline in RNA_LINES.items():
        sub = meta_df[meta_df["line"] == pline]
        cond_cols = {c: [f"{pline}{c}_{r}" for r in
                         sorted(sub.loc[sub["cond"] == c, "rep"].tolist())]
                     for c in ("A", "B", "K")}
        if not all(cond_cols[c] for c in "ABK"):
            print(f"[skip] {pline}: missing condition")
            continue
        rcols_a = [c for c in rna.columns if c.startswith(f"{rline}a")]
        rcols_k = [c for c in rna.columns if c.startswith(f"{rline}k")]
        if not rcols_a or not rcols_k:
            print(f"[skip] {pline}: no RNA")
            continue
        rdf = pd.DataFrame({
            "rna_a": rna[rcols_a].mean(axis=1),
            "rna_k": rna[rcols_k].mean(axis=1),
        })
        rdf["rna_fc"] = rdf["rna_a"] - rdf["rna_k"]

        p = pd.DataFrame({c: log2pm[cond_cols[c]].mean(axis=1) for c in ("A", "B", "K")})
        det = pd.DataFrame({c: (psm[cond_cols[c]] > 0).sum(axis=1) for c in ("A", "B", "K")})
        p["det_n"] = det.sum(axis=1)

        mg = rdf.join(p, how="inner")
        md = mg[mg["det_n"] >= 2].copy()          # >=2 runs detected among the 3 conditions
        md["n_prot_runs"] = int(sub.shape[0])
        res = {
            "protein_line": pline, "rna_line": rline,
            "n_runs_A": len(cond_cols["A"]), "n_runs_B": len(cond_cols["B"]),
            "n_runs_K": len(cond_cols["K"]),
            "n_rna_cols_a": len(rcols_a), "n_rna_cols_k": len(rcols_k),
            "n_genes_det_ge2": int(len(md)),
        }
        # --- v1-comparable variant: detection filter restricted to the K+B runs only
        #     (v1 had no 3821A arm locally, so its det>=2 gate could only see K and B runs)
        kb_cols = cond_cols["K"] + cond_cols["B"]
        det_kb = (psm[kb_cols] > 0).sum(axis=1)
        mg_kb = mg.assign(det_n_kb=det_kb.reindex(mg.index).fillna(0).astype(int))
        md_kb = mg_kb[mg_kb["det_n_kb"] >= 2].copy()
        v1c = {"n_all_det_ge2_KBonly": int(len(md_kb))}
        for name, (t, k) in (("B_vs_K", ("B", "K")), ("A_vs_K", ("A", "K")), ("A_vs_B", ("A", "B"))):
            md_kb[f"fc_{name}"] = md_kb[t] - md_kb[k]
            big = md_kb[md_kb["rna_fc"].abs() > 1.0]
            both = md_kb[(md_kb["rna_fc"].abs() > 1.0) & (md_kb[f"fc_{name}"].abs() > 1.0)]
            r_all = spearmanr(md_kb["rna_fc"], md_kb[f"fc_{name}"])
            r_big = spearmanr(big["rna_fc"], big[f"fc_{name}"])
            same = (float((np.sign(both["rna_fc"]) == np.sign(both[f"fc_{name}"])).mean() * 100.0)
                    if len(both) else None)
            v1c[name] = {
                "n_rna_abs_fc_gt1": int(len(big)), "n_both_abs_fc_gt1": int(len(both)),
                "spearman_all": round(float(r_all.statistic), 4),
                "spearman_rna_gt1": round(float(r_big.statistic), 4),
                "p_rna_gt1": float(r_big.pvalue),
                "same_sign_pct_both_gt1": round(same, 2) if same is not None else None,
            }
        rk_kb = spearmanr(md_kb["rna_k"], md_kb["K"])
        rk_kb_b = spearmanr(md_kb["rna_k"], md_kb["B"])
        isg_kb = [g for g in (canon(x) for x in ISG17_FROZEN) if g in md_kb.index]
        v1c["baseline_rna_k_vs_prot_K"] = round(float(rk_kb.statistic), 4)
        v1c["baseline_rna_k_vs_prot_B"] = round(float(rk_kb_b.statistic), 4)
        v1c["isg17_frozen_n_in_table"] = len(isg_kb)
        v1c["isg17_mean_prot_fc_B_minus_K"] = round(float((md_kb.loc[isg_kb, "B"]
                                                          - md_kb.loc[isg_kb, "K"]).mean()), 3)
        res["v1_comparable_KBonly_detection_filter"] = v1c
        # baseline: which deposited protein arm correlates best with the RNA mock / IFN arm
        for arm, key in (("A", "A"), ("B", "B"), ("K", "K")):
            rk = spearmanr(md["rna_k"], md[arm])
            ra = spearmanr(md["rna_a"], md[arm])
            res[f"rho_rna_mock_vs_prot_{arm}"] = round(float(rk.statistic), 4)
            res[f"p_rna_mock_vs_prot_{arm}"] = float(rk.pvalue)
            res[f"rho_rna_ifna_vs_prot_{arm}"] = round(float(ra.statistic), 4)
        res["protein_arm_closest_to_rna_mock"] = max(
            ("A", "B", "K"), key=lambda c: res[f"rho_rna_mock_vs_prot_{c}"])
        res["isg17_level_by_arm"] = {
            c: round(float(md.loc[md.index.isin([canon(g) for g in ISG17_FROZEN]),
                                  c].median()), 4) for c in ("A", "B", "K")}

        # contrasts vs RNA a-k
        cand = {"A_vs_K": ("A", "K"), "B_vs_K": ("B", "K"), "K_vs_A": ("K", "A"),
                "K_vs_B": ("K", "B"), "A_vs_B": ("A", "B"), "B_vs_A": ("B", "A")}
        con = {}
        for name, (t, k) in cand.items():
            md[f"fc_{name}"] = md[t] - md[k]
            r_all = spearmanr(md["rna_fc"], md[f"fc_{name}"])
            big = md[md["rna_fc"].abs() > 1.0]
            r_big = spearmanr(big["rna_fc"], big[f"fc_{name}"])
            both = md[(md["rna_fc"].abs() > 1.0) & (md[f"fc_{name}"].abs() > 1.0)]
            same = (float((np.sign(both["rna_fc"]) == np.sign(both[f"fc_{name}"])).mean() * 100.0)
                    if len(both) else None)
            con[name] = {
                "n_all": int(len(md)), "n_rna_abs_fc_gt1": int(len(big)),
                "n_both_abs_fc_gt1": int(len(both)),
                "spearman_all": round(float(r_all.statistic), 4), "p_all": float(r_all.pvalue),
                "spearman_rna_gt1": round(float(r_big.statistic), 4), "p_rna_gt1": float(r_big.pvalue),
                "same_sign_pct_both_gt1": round(same, 2) if same is not None else None,
            }
        res["rna_vs_protein_contrasts"] = con
        # ISG17_frozen mean of the candidate protein contrast
        isg_idx = [g for g in (canon(x) for x in ISG17_FROZEN) if g in md.index]
        res["isg17_frozen_n_in_table"] = len(isg_idx)
        res["isg17_frozen_mean_prot_fc"] = {
            n: round(float(md.loc[isg_idx, f"fc_{n}"].mean()), 3) for n in cand}
        r_isg = spearmanr(md.loc[isg_idx, "rna_fc"], md.loc[isg_idx, "fc_A_vs_K"])
        res["isg17_rho_rna_fc_vs_prot_A_vs_K"] = (round(float(r_isg.statistic), 4)
                                                  if len(isg_idx) >= 5 else None)
        res["rna_fc_isg17_frozen_mean"] = round(float(md.loc[isg_idx, "rna_fc"].mean()), 3)

        audits[rline] = res
        rows.append({
            "protein_line": pline, "rna_line": rline,
            "n_genes_det_ge2": res["n_genes_det_ge2"],
            "protein_arm_closest_to_rna_mock": res["protein_arm_closest_to_rna_mock"],
            "rho_rna_mock_versus_prot_A": res["rho_rna_mock_vs_prot_A"],
            "rho_rna_mock_versus_prot_B": res["rho_rna_mock_vs_prot_B"],
            "rho_rna_mock_versus_prot_K": res["rho_rna_mock_vs_prot_K"],
            "rho_rna_fc_versus_A_vs_K": con["A_vs_K"]["spearman_all"],
            "rho_rna_fc_versus_B_vs_K": con["B_vs_K"]["spearman_all"],
            "rho_rna_fc_versus_K_vs_B": con["K_vs_B"]["spearman_all"],
            "rho_rna_fc_versus_A_vs_B": con["A_vs_B"]["spearman_all"],
            "spearman_rna_gt1_A_vs_K": con["A_vs_K"]["spearman_rna_gt1"],
            "spearman_rna_gt1_B_vs_K": con["B_vs_K"]["spearman_rna_gt1"],
            "same_sign_pct_both_gt1_A_vs_K": con["A_vs_K"]["same_sign_pct_both_gt1"],
            "same_sign_pct_both_gt1_B_vs_K": con["B_vs_K"]["same_sign_pct_both_gt1"],
            "isg17_frozen_mean_prot_fc_A_vs_K": res["isg17_frozen_mean_prot_fc"]["A_vs_K"],
            "isg17_frozen_mean_prot_fc_B_vs_K": res["isg17_frozen_mean_prot_fc"]["B_vs_K"],
            "isg17_frozen_mean_prot_fc_K_vs_B": res["isg17_frozen_mean_prot_fc"]["K_vs_B"],
            "isg17_frozen_mean_rna_fc": res["rna_fc_isg17_frozen_mean"],
        })

        if pline == "3821":
            out = md.reset_index().rename(columns={"index": "gene"})
            out["n_runs_A"] = len(cond_cols["A"])
            out["n_runs_B"] = len(cond_cols["B"])
            out["n_runs_K"] = len(cond_cols["K"])
            paired_3821 = out

    pd.DataFrame(rows).to_csv(HERE / "wp3_1b_pxd022836_full_rna_protein_4lines.tsv",
                              sep="\t", index=False)
    if paired_3821 is not None:
        paired_3821.to_csv(HERE / "wp3_1b_pxd022836_full_3821_mrna_vs_protein.tsv",
                           sep="\t", index=False)

    audit = {
        "wp": "WP3.1b_PXD022836_RNA_PROTEIN_AUDIT_FULL_120RUNS",
        "dataset_rna": "GSE163949 (IFN-alpha2b vs mock, primary GBM lines 3821/4114/4446/5522, 3+3 reps)",
        "dataset_protein": "PXD022836 (120 runs, 8 lines x A/B/K)",
        "note": ("RNA is IFN-alpha2b vs mock; PXD022836 file names carry A=IFN-alpha, B=IFN-beta, "
                 "K=control. The RNA arm therefore maps onto the protein 'A minus K' contrast, "
                 "which is the contrast used as the primary arbiter here."),
        "as_deposited_3821_headline": audits.get("3821", {}),
        "per_line": audits,
        "v1_reference_3821_as_deposited": {
            "source": "wp3_1b_pxd022836_forensic_audit.json -> line_3821_as_deposited (27-run v1)",
            "n_all_det_ge2": 4787, "n_rna_abs_fc_gt1": 77, "n_isg17_det": 13,
            "spearman_all_det": -0.0685, "spearman_rna_gt1": -0.5205,
            "same_sign_pct_both_gt1": 14.04, "baseline_rna_k_vs_prot_k_dep": 0.5191,
            "baseline_rna_k_vs_prot_b_dep": 0.4182,
        },
        "tables": ["wp3_1b_pxd022836_full_3821_mrna_vs_protein.tsv",
                   "wp3_1b_pxd022836_full_rna_protein_4lines.tsv"],
    }
    (HERE / "wp3_1b_pxd022836_full_3821_audit.json").write_text(
        json.dumps(audit, indent=2, ensure_ascii=False), encoding="utf-8")

    for r in rows:
        print("\n", json.dumps(r, ensure_ascii=False))
    print("\n[saved] wp3_1b_pxd022836_full_3821_audit.json / _full_3821_mrna_vs_protein.tsv / "
          "_full_rna_protein_4lines.tsv")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
