#!/usr/bin/env python3
"""Save reproducible atlas-clustered bootstrap 95% CIs (B=2,000, n_atlases=26, n_pairs=213)
for Fig. 4(c) strictly disjoint 67-gene HALLMARK_IFNG_NON_ALL target.
Writes strictly to polish_fix_20261227/staging_chg0058/fig4c_cluster_boot_20261227.json.
"""
from __future__ import annotations

import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

ROOT = Path(r"<WORKSPACE>")
W2 = ROOT / "analysis" / "flagship_v2_20261219" / "wp2_hierarchical_benchmark"
CACHE = W2 / "full_pb_cache"
OUT = ROOT / "_coord" / "round_SCIREP_20261220" / "polish_fix_20261227" / "staging_chg0058" / "fig4c_cluster_boot_20261227.json"

def main() -> int:
    ovj = json.loads((W2 / "wp2_3_overlap_and_disjoint.json").read_text(encoding="utf-8"))
    ifng_only = ovj["disjoint_genes"]
    ev = pd.read_csv(W2 / "wp2_3_benchmark_pairs.tsv", sep="\t")
    b5_pb = pd.read_csv(ROOT / "analysis/b5_harmonised_atlas_20260926/raw/atlas_pseudobulk.tsv", sep="\t")[["atlas", "cl_id", "lib_sum"]]
    w2_pb = pd.read_csv(W2 / "wp2_2_new_atlas_pseudobulk.tsv", sep="\t")[["atlas", "cl_id", "lib_sum"]]
    lib = pd.concat([b5_pb, w2_pb]).set_index(["atlas", "cl_id"])["lib_sum"].to_dict()

    t_map = {}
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
        sc = pd.Series(np.mean(zlist, axis=0), index=lm.columns)
        for _, r in grp.iterrows():
            terms = [t for t in str(r["atlas_terms"]).split(";") if t in sc.index]
            w = np.array([float(lib.get((atlas, t), 1.0)) for t in terms], float)
            w /= w.sum()
            t_map[(atlas, r["hpa_cell_type"])] = float(np.sum(w * sc.loc[terms].to_numpy(float)))
    ev["y_ifng"] = [t_map[(r.atlas, r.hpa_cell_type)] for r in ev.itertuples()]

    atlases = sorted(ev["atlas"].unique())
    groups = {a: ev[ev["atlas"] == a] for a in atlases}
    rng = np.random.default_rng(20261227)
    B = 2000
    cols = [
        "hpa_DELTA6_frozen", "hpa_theta_EB_LOAO", "hpa_DeltaR_ODE_sqrt",
        "hpa_ssGSEA_HallIFNA", "hpa_GSVA_HallIFNA", "hpa_AUCell_HallIFNA",
        "hpa_PROGENy_JAKSTAT", "hpa_CytoSig_IFNL1", "hpa_CytoSig_IFNG",
        "hpa_KPNA3_equal", "hpa_KPNA3_kappa_wt",
    ]
    rows = []
    for col in cols:
        m = col.replace("hpa_", "")
        rho0 = float(spearmanr(ev[col].to_numpy(float), ev["y_ifng"].to_numpy(float)).statistic)
        boots = np.empty(B)
        for b in range(B):
            idx = rng.integers(0, len(atlases), size=len(atlases))
            xs = np.concatenate([groups[atlases[i]][col].to_numpy(float) for i in idx])
            ys = np.concatenate([groups[atlases[i]]["y_ifng"].to_numpy(float) for i in idx])
            boots[b] = spearmanr(xs, ys).statistic
        lo, hi = [float(v) for v in np.quantile(boots, [0.025, 0.975])]
        p_boot = float(2.0 * min((np.sum(boots <= 0) + 1) / (B + 1), (np.sum(boots >= 0) + 1) / (B + 1)))
        rows.append({"method": m, "rho": rho0, "ci_lo": lo, "ci_hi": hi, "p_boot": p_boot})

    # BH across m = 11
    ps = np.array([r["p_boot"] for r in rows])
    ord_i = np.argsort(ps)
    qs = np.empty_like(ps)
    prev = 1.0
    for ri in range(len(ps) - 1, -1, -1):
        i = ord_i[ri]
        prev = min(prev, ps[i] * len(ps) / (ri + 1))
        qs[i] = prev
    for r, q in zip(rows, qs):
        r["q_boot_bh11"] = float(q)

    payload = {
        "B": B,
        "seed": 20261227,
        "n_atlases": len(atlases),
        "n_pairs": len(ev),
        "target": "HALLMARK_IFNG_NON_ALL (67 genes)",
        "results": rows,
    }
    OUT.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"[fig4c_boot] saved {OUT} ({len(rows)} methods)")
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
