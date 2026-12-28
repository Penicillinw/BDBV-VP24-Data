#!/usr/bin/env python3
"""WP2.3 gene-overlap audit & strictly zero-overlap sensitivity test (HALLMARK_IFNG_NON_ALL)."""
from __future__ import annotations

import json
import pathlib

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

ROOT = pathlib.Path(r"<WORKSPACE>")
OUT = ROOT / "analysis/flagship_v2_20261219/wp2_hierarchical_benchmark"
CACHE = OUT / "full_pb_cache"


def main() -> int:
    gs = json.loads((OUT / "wp2_3_gene_sets.json").read_text(encoding="utf-8"))
    t_isg = set(gs["ISG15_NON_DELTA6"])
    t_hal = set(gs["HALLMARK_IFNA_NON_DELTA6"])
    msets = {
        "DELTA6": set(gs["DELTA6"]),
        "KPNA3": set(gs["KPNA3"]),
        "HALLMARK_IFNA_97": set(gs["HALLMARK_IFNA_97"]),
        "PROGENY_JAKSTAT_500": {r["target"] for r in gs["PROGENY_JAKSTAT_500"]},
        "CytoSig_IFNL1": {r["target"] for r in gs["CYTOSIG_IFN"]["Q8IU54"]},
        "CytoSig_IFNG": {r["target"] for r in gs["CYTOSIG_IFN"]["P01579"]},
    }
    overlap_rows = []
    for name, s in msets.items():
        # Count distinct canonical symbols (DDX58/RIGI deduped)
        s_canon = {("RIGI" if g == "DDX58" else g) for g in s}
        t_isg_c = {("RIGI" if g == "DDX58" else g) for g in t_isg}
        t_hal_c = {("RIGI" if g == "DDX58" else g) for g in t_hal}
        overlap_rows.append({
            "signature": name,
            "n_genes_canon": len(s_canon),
            "overlap_ISG15_nonD6_of15": len(s_canon & t_isg_c),
            "overlap_HALL_IFNA_nonD6_of95": len(s_canon & t_hal_c),
            "shared_ISG15_examples": ";".join(sorted(s_canon & t_isg_c)),
        })

    used = set()
    for s in msets.values():
        used |= s
    used |= {"DDX58", "RIGI"}
    ifng_only = sorted(g for g in gs["HALLMARK_IFNG_200"] if g not in used)

    ev = pd.read_csv(OUT / "wp2_3_benchmark_pairs.tsv", sep="\t")
    b5_pb = pd.read_csv(ROOT / "analysis/b5_harmonised_atlas_20260926/raw/atlas_pseudobulk.tsv", sep="\t")[["atlas", "cl_id", "lib_sum"]]
    w2_pb = pd.read_csv(OUT / "wp2_2_new_atlas_pseudobulk.tsv", sep="\t")[["atlas", "cl_id", "lib_sum"]]
    lib = pd.concat([b5_pb, w2_pb]).set_index(["atlas", "cl_id"])["lib_sum"].to_dict()

    t_map = {}
    cov_counts = []
    for atlas, grp in ev.groupby("atlas"):
        df = pd.read_parquet(CACHE / f"{atlas.replace('.h5ad', '')}_full_cpm.parquet")
        lm = pd.DataFrame(np.log2(np.maximum(df.to_numpy(float), 0.0) + 1.0), index=df.index, columns=df.columns)
        zlist = []
        for g in ifng_only:
            if g in lm.index:
                v = lm.loc[g].to_numpy(float)
                sd = v.std(ddof=0)
                if sd > 0:
                    zlist.append((v - v.mean()) / sd)
        cov_counts.append(len(zlist))
        sc = pd.Series(np.mean(zlist, axis=0), index=lm.columns)
        for _, r in grp.iterrows():
            terms = [t for t in str(r["atlas_terms"]).split(";") if t in sc.index]
            w = np.array([float(lib.get((atlas, t), 1.0)) for t in terms], float)
            w /= w.sum()
            t_map[(atlas, r["hpa_cell_type"])] = float(np.sum(w * sc.loc[terms].to_numpy(float)))

    y = np.array([t_map[(r.atlas, r.hpa_cell_type)] for r in ev.itertuples()])
    disjoint_rows = []
    for col in [
        "hpa_DELTA6_frozen", "hpa_theta_EB_LOAO", "hpa_DeltaR_ODE_sqrt",
        "hpa_ssGSEA_HallIFNA", "hpa_GSVA_HallIFNA", "hpa_AUCell_HallIFNA",
        "hpa_PROGENy_JAKSTAT", "hpa_CytoSig_IFNL1", "hpa_CytoSig_IFNG",
        "hpa_KPNA3_equal", "hpa_KPNA3_kappa_wt",
    ]:
        rho, p = spearmanr(ev[col].to_numpy(float), y)
        disjoint_rows.append({"method": col.replace("hpa_", ""), "rho_IFNG_nonAll": float(rho), "p_two": float(p), "n_pairs": len(y)})

    # Also unique pools dedup
    dedup_mask = ~ev.duplicated(subset=["atlas", "atlas_terms"])
    y_d = y[dedup_mask.to_numpy()]
    for r, col in zip(disjoint_rows, [
        "hpa_DELTA6_frozen", "hpa_theta_EB_LOAO", "hpa_DeltaR_ODE_sqrt",
        "hpa_ssGSEA_HallIFNA", "hpa_GSVA_HallIFNA", "hpa_AUCell_HallIFNA",
        "hpa_PROGENy_JAKSTAT", "hpa_CytoSig_IFNL1", "hpa_CytoSig_IFNG",
        "hpa_KPNA3_equal", "hpa_KPNA3_kappa_wt",
    ]):
        rho_d, p_d = spearmanr(ev.loc[dedup_mask, col].to_numpy(float), y_d)
        r["rho_dedup_188"] = float(rho_d)
        r["p_dedup_188"] = float(p_d)

    out = {
        "overlap_audit": overlap_rows,
        "strict_disjoint_target": "HALLMARK_IFNG_200 minus all genes in DELTA6/KPNA3/HALLMARK_IFNA_97/PROGENY_JAKSTAT_500/CytoSig_IFNL1/CytoSig_IFNG",
        "n_disjoint_genes_total": len(ifng_only),
        "n_disjoint_genes_expressed_range": [int(min(cov_counts)), int(max(cov_counts))],
        "disjoint_genes": ifng_only,
        "results": disjoint_rows,
    }
    (OUT / "wp2_3_overlap_and_disjoint.json").write_text(json.dumps(out, ensure_ascii=False, indent=2), encoding="utf-8")
    pd.DataFrame(overlap_rows).to_csv(OUT / "wp2_3_gene_overlap_audit.tsv", sep="\t", index=False)
    print("=== GENE OVERLAP AUDIT (canonical symbols) ===")
    print(pd.DataFrame(overlap_rows)[["signature", "n_genes_canon", "overlap_ISG15_nonD6_of15", "overlap_HALL_IFNA_nonD6_of95"]].to_string(index=False))
    print(f"\n=== STRICT ZERO-OVERLAP TARGET: HALLMARK_IFNG_NON_ALL (n_genes={len(ifng_only)}, expr range {min(cov_counts)}..{max(cov_counts)}) ===")
    print(pd.DataFrame(disjoint_rows).to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
