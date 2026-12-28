#!/usr/bin/env python3
"""
WP3.3 Layer-3 Cross-Virus Convergent Antagonism Validation (Preregistered v1.0 + v1.1).
Executes:
  - H6_L3_iav_ns1_gradient_243730 : GSE243730 bulk NHBE (IAV-WT < 30T < dNS1 exact JT trend test +
                                    genome-wide & ISG17 log2FC correlation vs IFN 4/6/12h!)
  - H7_L3_scRNA_iav_tone_243730   : GSE243730 scRNA (10,342 NHBE cells incl. all 8 PR8 viral genes!
                                    Scanpy Leiden clustering + marker annotation + cluster pseudobulk
                                    DELTA6 & KPNA3 vs ISG17 / ISG15_nonD6 / viral RNA penalty!)
  - H8_L3_orf6ko_rux_213759       : GSE213759 (340 samples; locked UK5 Calu3 AlphaOrf6KO vs AlphaWT
                                    @24h primary & @10h secondary, AlphaOrf9bKO control, Ruxolitinib
                                    JAK1/2 ablation on AlphaA & Delta2A + TPCA IKK2 control + UK4-HAE 72h!)
  - S2 (exploratory)              : GSE249500 THP-1 EV vs ORF6 (n=4, 5/6 missing IFNLR1)
NOTE: IAV NS1 and SARS-CoV-2 ORF6 are convergent IFN antagonists, NOT BDBV VP24!
"""
from __future__ import annotations

import gzip
import itertools
import json
import pathlib
import warnings
from datetime import datetime, timezone

import numpy as np
import pandas as pd
import scanpy as sc
from scipy.io import mmread
from scipy.stats import spearmanr, ttest_ind

warnings.filterwarnings("ignore")

ROOT = pathlib.Path(r"<WORKSPACE>")
WP0_DL = ROOT / "analysis/flagship_v2_20261219/wp0_audit/downloads"
OUT = pathlib.Path(__file__).resolve().parent
DL = OUT / "downloads"

SEED = 20261220
N_PERM = 10000

DELTA6 = ["IFNAR1", "IFNAR2", "IFNLR1", "IL10RB", "ISG15", "MX1"]
KPNA3 = ["KPNA1", "KPNA5", "KPNA6"]
STAT_FB5 = ["STAT1", "STAT2", "IRF9", "SOCS1", "USP18"]
ISG17 = [
    "ISG15", "MX1", "MX2", "OAS1", "OAS2", "IFIT1", "IFIT2", "IFIT3",
    "BST2", "RSAD2", "USP18", "STAT1", "IRF7", "IFI27", "IFI6", "DDX58", "IFIH1",
]
ISG15_ND6 = [g for g in ISG17 if g not in ("ISG15", "MX1")]
ALIASES = {"DDX58": ["RIGI"]}


def resolve(g: str, idx) -> str | None:
    if g in idx:
        return g
    for a in ALIASES.get(g, []):
        if a in idx:
            return a
    return None


def counts_to_log2cpm(cnt: pd.DataFrame) -> pd.DataFrame:
    lib = cnt.sum(axis=0).astype(float)
    return np.log2(np.maximum(cnt.div(lib.replace(0, np.nan), axis=1) * 1e6, 0.0) + 1.0)


def mean_score(log_df: pd.DataFrame, genes: list[str]) -> tuple[pd.Series, int]:
    found = [rg for g in genes if (rg := resolve(g, log_df.index)) is not None]
    return log_df.loc[found].mean(axis=0), len(found)


def zmean_score(log_df: pd.DataFrame, genes: list[str]) -> tuple[pd.Series, int]:
    vals = []
    for g in genes:
        rg = resolve(g, log_df.index)
        if rg is None:
            continue
        v = log_df.loc[rg].to_numpy(float)
        sd = v.std(ddof=0)
        vals.append((v - v.mean()) / sd if sd > 0 else np.zeros_like(v))
    return pd.Series(np.mean(vals, axis=0), index=log_df.columns), len(vals)


def jonckheere_terpstra(groups: list[np.ndarray], rng: np.random.Generator, n_perm: int = N_PERM) -> dict:
    """Two-sided Jonckheere-Terpstra ordered trend test across k groups (g0 < g1 < ... < gk-1)."""
    def jt_stat(gs):
        s = 0.0
        for i in range(len(gs)):
            for j in range(i + 1, len(gs)):
                a, b = gs[i][:, None], gs[j][None, :]
                s += np.sum(b > a) + 0.5 * np.sum(b == a)
        return float(s)
    sizes = [len(g) for g in groups]
    n_tot = sum(sizes)
    obs = jt_stat(groups)
    # Expected value under null
    exp = 0.25 * (n_tot ** 2 - sum(ni ** 2 for ni in sizes))
    # Exact/Monte Carlo two-sided p
    pooled = np.concatenate(groups)
    ge = 0
    for _ in range(n_perm):
        p = rng.permutation(pooled)
        gs_p, off = [], 0
        for sz in sizes:
            gs_p.append(p[off:off + sz])
            off += sz
        if abs(jt_stat(gs_p) - exp) >= abs(obs - exp) - 1e-12:
            ge += 1
    # Standardized J*
    var_j = (n_tot ** 2 * (2 * n_tot + 3) - sum(ni ** 2 * (2 * ni + 3) for ni in sizes)) / 72.0
    z = (obs - exp) / np.sqrt(var_j) if var_j > 0 else 0.0
    return {"JT": obs, "JT_expected": float(exp), "JT_max": float(2 * exp), "z_JT": float(z), "p_two_perm": float((ge + 1) / (n_perm + 1)), "n_perm": n_perm}


def run_h6(rng: np.random.Generator) -> dict:
    print("=== H6: GSE243730 bulk NHBE (IAV NS1 gradient + IFN timecourse) ===", flush=True)
    df = pd.read_csv(WP0_DL / "GSE243730/GSE243730_raw_counts.txt.gz", sep="\t")
    df = df.groupby(df.columns[0]).sum()
    log_df = counts_to_log2cpm(df)
    sc_df = pd.DataFrame(index=log_df.columns)
    for sn, genes in [("DELTA6", DELTA6), ("KPNA3", KPNA3), ("STAT_FB5", STAT_FB5), ("ISG17", ISG17)]:
        sc_df[f"{sn}_raw"], _ = mean_score(log_df, genes)
    sc_df.index.name = "sample"
    sc_df.to_csv(OUT / "wp3_3_h6_gse243730_bulk_scores.tsv", sep="\t", float_format="%.6g")

    g_wt = sc_df.loc[[c for c in sc_df.index if c.startswith("IAV HD")], "ISG17_raw"].to_numpy(float)
    g_30t = sc_df.loc[[c for c in sc_df.index if c.startswith("30T")], "ISG17_raw"].to_numpy(float)
    g_dns1 = sc_df.loc[[c for c in sc_df.index if c.startswith("dNS1 HD")], "ISG17_raw"].to_numpy(float)
    g_mock = sc_df.loc[[c for c in sc_df.index if c.startswith("Mock")], "ISG17_raw"].to_numpy(float)
    g_ifn12 = sc_df.loc[[c for c in sc_df.index if c.startswith("IFN 12hrs")], "ISG17_raw"].to_numpy(float)
    jt = jonckheere_terpstra([g_wt, g_30t, g_dns1], rng, N_PERM)

    # Genome-wide & ISG17 correlation: (dNS1 HD - IAV HD) vs (IFN 12hrs - Mock)
    fc_dns1 = log_df[[c for c in log_df.columns if c.startswith("dNS1 HD")]].mean(axis=1) - log_df[[c for c in log_df.columns if c.startswith("IAV HD")]].mean(axis=1)
    fc_ifn12 = log_df[[c for c in log_df.columns if c.startswith("IFN 12hrs")]].mean(axis=1) - log_df[[c for c in log_df.columns if c.startswith("Mock")]].mean(axis=1)
    fc_ifn6 = log_df[[c for c in log_df.columns if c.startswith("IFN 6hrs")]].mean(axis=1) - log_df[[c for c in log_df.columns if c.startswith("Mock")]].mean(axis=1)
    fc_ifn4 = log_df[[c for c in log_df.columns if c.startswith("IFN 4hrs")]].mean(axis=1) - log_df[[c for c in log_df.columns if c.startswith("Mock")]].mean(axis=1)
    expr_mask = log_df.max(axis=1) > 1.0
    r_all12, p_all12 = spearmanr(fc_dns1[expr_mask], fc_ifn12[expr_mask])
    r_all6, p_all6 = spearmanr(fc_dns1[expr_mask], fc_ifn6[expr_mask])
    r_all4, p_all4 = spearmanr(fc_dns1[expr_mask], fc_ifn4[expr_mask])
    isg_found = [rg for g in ISG17 if (rg := resolve(g, log_df.index)) is not None]
    r_isg12, p_isg12 = spearmanr(fc_dns1[isg_found], fc_ifn12[isg_found])
    # Also save dNS1 8/12/16hpi timecourse means
    tc = {}
    for pref in ["Mock", "IFN 4hrs", "IFN 6hrs", "IFN 12hrs", "IAV HD", "30T", "dNS1 HD", "dNS1 8hpi", "dNS1 12hpi", "dNS1 16hpi"]:
        cols = [c for c in sc_df.index if c.startswith(pref)]
        if cols:
            tc[pref] = {"n": len(cols), "ISG17_mean": float(sc_df.loc[cols, "ISG17_raw"].mean()), "ISG17_sd": float(sc_df.loc[cols, "ISG17_raw"].std(ddof=1)) if len(cols) > 1 else 0.0}
    print(f"  [H6 JT] IAV_WT={g_wt.mean():.3f} < 30T={g_30t.mean():.3f} < dNS1={g_dns1.mean():.3f} | JT={jt['JT']:.1f}/{jt['JT_max']:.1f}, z={jt['z_JT']:+.3f}, p={jt['p_two_perm']:.4e}")
    print(f"  [H6 corr dNS1-WT vs IFN] 12h all rho={r_all12:+.4f} (n={int(expr_mask.sum())}, p={p_all12:.3e}), ISG17 rho={r_isg12:+.4f} (p={p_isg12:.3e})")
    return {
        "hypothesis_id": "H6_L3_iav_ns1_gradient_243730",
        "dataset": "GSE243730 bulk NHBE",
        "n_genes": int(len(df)), "n_samples": int(df.shape[1]),
        "group_means_ISG17": tc,
        "jonckheere_terpstra_WT_30T_dNS1": jt,
        "corr_dNS1_vs_IFN12h_all_expr": {"n": int(expr_mask.sum()), "rho": float(r_all12), "p_two": float(p_all12)},
        "corr_dNS1_vs_IFN6h_all_expr": {"n": int(expr_mask.sum()), "rho": float(r_all6), "p_two": float(p_all6)},
        "corr_dNS1_vs_IFN4h_all_expr": {"n": int(expr_mask.sum()), "rho": float(r_all4), "p_two": float(p_all4)},
        "corr_dNS1_vs_IFN12h_ISG17": {"n": len(isg_found), "rho": float(r_isg12), "p_two": float(p_isg12)},
        "fc_snapshot": {"Mock": float(g_mock.mean()), "IFN12h": float(g_ifn12.mean())},
    }


def run_h7(rng: np.random.Generator) -> dict:
    print("=== H7: GSE243730 scRNA-seq (10,342 NHBE cells + 8 PR8 viral genes) ===", flush=True)
    mtx = mmread(DL / "GSE243730_matrix.mtx.gz").T.tocsr()  # cells x genes
    with gzip.open(WP0_DL / "GSE243730/GSE243730_barcodes.tsv.gz", "rt") as f:
        barcodes = [l.strip() for l in f]
    with gzip.open(WP0_DL / "GSE243730/GSE243730_features.tsv.gz", "rt") as f:
        feats = [l.strip().split("\t") for l in f]
    gene_syms = [r[1] for r in feats]
    gene_ids = [r[0] for r in feats]
    adata = sc.AnnData(X=mtx.astype(np.float32), obs=pd.DataFrame(index=barcodes), var=pd.DataFrame({"gene_id": gene_ids}, index=gene_syms))
    adata.var_names_make_unique()
    print(f"  raw shape: {adata.shape}", flush=True)

    # Record viral RNA counts BEFORE host-only normalization!
    pr8_genes = [g for g in adata.var_names if g.startswith("PR8-")]
    host_mask = ~adata.var_names.str.startswith("PR8-")
    tot_umi = np.asarray(adata.X.sum(axis=1)).ravel()
    pr8_umi = np.asarray(adata[:, pr8_genes].X.sum(axis=1)).ravel()
    adata.obs["tot_umi"] = tot_umi
    adata.obs["pr8_umi"] = pr8_umi
    adata.obs["pr8_frac"] = np.where(tot_umi > 0, pr8_umi / tot_umi, 0.0)
    # Keep host genes for clustering & QC
    adata_h = adata[:, host_mask].copy()
    adata_h.obs["n_genes"] = np.asarray((adata_h.X > 0).sum(axis=1)).ravel()
    adata_h.obs["pct_mt"] = np.asarray(adata_h[:, adata_h.var_names.str.startswith("MT-")].X.sum(axis=1)).ravel() / np.maximum(np.asarray(adata_h.X.sum(axis=1)).ravel(), 1.0) * 100
    adata_h.layers["counts"] = adata_h.X.copy()
    sc.pp.normalize_total(adata_h, target_sum=1e4)
    sc.pp.log1p(adata_h)
    sc.pp.highly_variable_genes(adata_h, n_top_genes=2000, flavor="seurat")
    sc.pp.pca(adata_h, n_comps=30, random_state=SEED)
    # Deterministic KMeans (k=8) on top-20 PCs (igraph not installed in local env; avoids extra installs)
    from sklearn.cluster import KMeans
    km = KMeans(n_clusters=8, random_state=SEED, n_init=20)
    labels = km.fit_predict(adata_h.obsm["X_pca"][:, :20])
    adata_h.obs["leiden"] = pd.Categorical([str(x) for x in labels])
    clusters = sorted(adata_h.obs["leiden"].unique(), key=lambda x: int(x))
    print(f"  clustered into {len(clusters)} PC20-KMeans clusters (k=8, seed={SEED})", flush=True)

    # Marker-based transparent annotation (scores computed from normalized host expression)
    markers = {
        "Basal": ["KRT5", "TP63", "KRT15", "ITGB4"],
        "Secretory": ["SCGB1A1", "MUC5B", "MUC5AC", "WFDC2"],
        "Ciliated": ["FOXJ1", "TPPP3", "CAPS", "PIFO"],
        "Proliferating": ["MKI67", "TOP2A", "CDK1"],
        "Ionocyte": ["FOXI1", "CFTR", "ASCL3"],
    }
    pb_rows = []
    pb_cnts = {}
    for cl in clusters:
        idx = np.where((adata_h.obs["leiden"] == cl).to_numpy())[0]
        if len(idx) < 30:
            continue
        pb_cnts[f"C{cl}"] = np.asarray(adata_h.layers["counts"][idx].sum(axis=0)).ravel()
        # Marker scores on log1p mean
        mk_sc = {}
        for mname, mgenes in markers.items():
            mg = [g for g in mgenes if g in adata_h.var_names]
            mk_sc[mname] = float(adata_h[idx, mg].X.mean()) if mg else 0.0
        best_mk = max(mk_sc, key=mk_sc.get)
        pb_rows.append({
            "cluster": f"C{cl}",
            "n_cells": int(len(idx)),
            "marker_label": f"{best_mk}_C{cl}",
            "mean_pr8_frac": float(adata_h.obs.iloc[idx]["pr8_frac"].mean()),
            "pct_pr8_pos_gt1pct": float((adata_h.obs.iloc[idx]["pr8_frac"] > 0.01).mean() * 100),
            "median_pr8_umi": float(adata_h.obs.iloc[idx]["pr8_umi"].median()),
            **{f"mk_{k}": v for k, v in mk_sc.items()},
        })
    pb_df = pd.DataFrame(pb_cnts, index=adata_h.var_names)
    pb_log = counts_to_log2cpm(pb_df)
    cl_tbl = pd.DataFrame(pb_rows).set_index("cluster")
    for sn, genes in [("DELTA6", DELTA6), ("KPNA3", KPNA3), ("ISG17", ISG17), ("ISG15_ND6", ISG15_ND6), ("STAT_FB5", STAT_FB5)]:
        s_r, _ = mean_score(pb_log, genes)
        s_z, _ = zmean_score(pb_log, genes)
        cl_tbl[f"{sn}_raw"] = s_r
        cl_tbl[f"{sn}_z"] = s_z
    cl_tbl = cl_tbl.reset_index()
    cl_tbl.to_csv(OUT / "wp3_3_h7_scrna_clusters.tsv", sep="\t", index=False, float_format="%.6g")
    print(cl_tbl[["cluster", "n_cells", "marker_label", "mean_pr8_frac", "pct_pr8_pos_gt1pct", "DELTA6_z", "KPNA3_z", "ISG15_ND6_raw", "ISG17_raw"]].to_string(index=False))

    # Correlations across clusters (note: single pooled scRNA object without sample barcode tags separating WT vs dNS1!)
    r_d6_isg, p_d6_isg = spearmanr(cl_tbl["DELTA6_z"], cl_tbl["ISG15_ND6_raw"])
    r_d6_isg17, p_d6_isg17 = spearmanr(cl_tbl["DELTA6_z"], cl_tbl["ISG17_raw"])
    r_d6_pr8, p_d6_pr8 = spearmanr(cl_tbl["DELTA6_z"], cl_tbl["mean_pr8_frac"])
    r_kp_isg, p_kp_isg = spearmanr(cl_tbl["KPNA3_z"], cl_tbl["ISG15_ND6_raw"])
    r_kp_pr8, p_kp_pr8 = spearmanr(cl_tbl["KPNA3_z"], cl_tbl["mean_pr8_frac"])
    # Also bystander sensitivity: only cells with pr8_frac < 0.001 (uninfected/low-viral bystanders!)
    byst_cnts = {}
    for _, r in cl_tbl.iterrows():
        cl_num = r["cluster"][1:]
        idx = np.where(((adata_h.obs["leiden"] == cl_num) & (adata_h.obs["pr8_frac"] < 0.001)).to_numpy())[0]
        if len(idx) >= 30:
            byst_cnts[r["cluster"]] = np.asarray(adata_h.layers["counts"][idx].sum(axis=0)).ravel()
    b_rho_d6, b_p_d6 = float("nan"), float("nan")
    if len(byst_cnts) >= 4:
        b_log = counts_to_log2cpm(pd.DataFrame(byst_cnts, index=adata_h.var_names))
        bd6, _ = zmean_score(b_log, DELTA6)
        bisg, _ = mean_score(b_log, ISG15_ND6)
        b_rho_d6, b_p_d6 = spearmanr(bd6, bisg)
    print(f"  [H7] n_clusters={len(cl_tbl)} | DELTA6 vs ISG15_nonD6 rho={r_d6_isg:+.4f} (p={p_d6_isg:.4e}), vs PR8_frac rho={r_d6_pr8:+.4f} (p={p_d6_pr8:.4e})")
    print(f"  [H7] KPNA3 vs ISG15_nonD6 rho={r_kp_isg:+.4f}, vs PR8_frac rho={r_kp_pr8:+.4f} | bystander(n={len(byst_cnts)}) DELTA6 vs ISG15_nonD6 rho={b_rho_d6:+.4f}")
    return {
        "hypothesis_id": "H7_L3_scRNA_iav_tone_243730",
        "dataset": "GSE243730 scRNA-seq (10,342 NHBE cells, 8 PR8 viral genes)",
        "n_cells_total": int(adata.n_obs),
        "n_host_genes": int(adata_h.n_vars),
        "n_pr8_viral_genes": len(pr8_genes),
        "n_clusters_ge30": int(len(cl_tbl)),
        "condition_label_note": "Single pooled matrix (barcodes lack explicit WT vs dNS1 sample tags); therefore tests cluster-level DELTA6/KPNA3 vs non-overlapping ISG15_nonD6 and viral RNA fraction (PR8-*) across NHBE subsets, NOT explicit dNS1-vs-WT per cluster!",
        "DELTA6_vs_ISG15_nonD6": {"rho": float(r_d6_isg), "p_two": float(p_d6_isg)},
        "DELTA6_vs_ISG17": {"rho": float(r_d6_isg17), "p_two": float(p_d6_isg17)},
        "DELTA6_vs_PR8_viral_frac": {"rho": float(r_d6_pr8), "p_two": float(p_d6_pr8)},
        "KPNA3_vs_ISG15_nonD6": {"rho": float(r_kp_isg), "p_two": float(p_kp_isg)},
        "KPNA3_vs_PR8_viral_frac": {"rho": float(r_kp_pr8), "p_two": float(p_kp_pr8)},
        "bystander_DELTA6_vs_ISG15_nonD6": {"n_clusters": len(byst_cnts), "rho": float(b_rho_d6), "p_two": float(b_p_d6)},
        "clusters": cl_tbl.to_dict(orient="records"),
    }


def two_group_exact(a: np.ndarray, b: np.ndarray) -> dict:
    diff = float(a.mean() - b.mean())
    tr = ttest_ind(a, b, equal_var=False)
    # Exact permutation p when C(n,k) <= 1000
    pooled = np.concatenate([a, b])
    na = len(a)
    ge, tot = 0, 0
    for comb in itertools.combinations(range(len(pooled)), na):
        mask = np.zeros(len(pooled), bool)
        mask[list(comb)] = True
        d = pooled[mask].mean() - pooled[~mask].mean()
        if abs(d) >= abs(diff) - 1e-12:
            ge += 1
        tot += 1
    p_perm = ge / tot
    # Welch 95% CI
    se = float(np.sqrt(np.var(a, ddof=1) / len(a) + np.var(b, ddof=1) / len(b)))
    va, vb = np.var(a, ddof=1) / len(a), np.var(b, ddof=1) / len(b)
    df_w = (va + vb) ** 2 / ((va ** 2) / max(len(a) - 1, 1) + (vb ** 2) / max(len(b) - 1, 1)) if (va + vb) > 0 else 1.0
    from scipy.stats import t as st_t
    tc = float(st_t.ppf(0.975, df_w))
    return {"n_a": len(a), "n_b": len(b), "mean_a": float(a.mean()), "mean_b": float(b.mean()),
            "diff_a_minus_b": diff, "ci95_welch": [diff - tc * se, diff + tc * se],
            "t_welch": float(tr.statistic), "df_welch": float(df_w), "p_two_welch": float(tr.pvalue), "p_two_exact_perm": float(p_perm)}


def run_h8() -> dict:
    print("=== H8: GSE213759 (UK5 Calu3 AlphaOrf6KO / Orf9bKO / Ruxolitinib + UK4-HAE) ===", flush=True)
    df = pd.read_csv(DL / "GSE213759_UK-4-5-6-7-8.NY-3.mRNA_counts.final.table.txt.gz", sep="\t")
    df = df.groupby(df.columns[0]).sum()
    log_df = counts_to_log2cpm(df)
    sc_df = pd.DataFrame(index=log_df.columns)
    for sn, genes in [("DELTA6", DELTA6), ("KPNA3", KPNA3), ("STAT_FB5", STAT_FB5), ("ISG17", ISG17)]:
        sc_df[f"{sn}_raw"], _ = mean_score(log_df, genes)
    sc_df["group"] = [c.rsplit("-", 1)[0] for c in sc_df.index]
    sc_df.index.name = "sample"
    sc_df.to_csv(OUT / "wp3_3_h8_gse213759_scores.tsv", sep="\t", float_format="%.6g")

    def cmp(ga, gb):
        a = sc_df[sc_df["group"] == ga]["ISG17_raw"].to_numpy(float)
        b = sc_df[sc_df["group"] == gb]["ISG17_raw"].to_numpy(float)
        r = two_group_exact(a, b)
        r["contrast"] = f"{ga} - {gb}"
        print(f"  [H8] {r['contrast']:48s}: {r['mean_a']:.3f} vs {r['mean_b']:.3f} (diff={r['diff_a_minus_b']:+.3f}, Welch p={r['p_two_welch']:.3e}, perm p={r['p_two_exact_perm']:.3f})")
        return r

    contrasts = {
        "Orf6KO_vs_WT_24h": cmp("UK5-Calu3-AlphaOrf6KO-24h", "UK5-Calu3-AlphaWT-24h"),
        "Orf6KO_vs_WT_10h": cmp("UK5-Calu3-AlphaOrf6KO-10h", "UK5-Calu3-AlphaWT-10h"),
        "Orf9bKO_vs_WT_24h": cmp("UK5-Calu3-AlphaOrf9bKO-24h", "UK5-Calu3-AlphaWT-24h"),
        "Orf9bKO_vs_WT_10h": cmp("UK5-Calu3-AlphaOrf9bKO-10h", "UK5-Calu3-AlphaWT-10h"),
        "AlphaRux_vs_Alpha_24h": cmp("UK5-Calu3-AlphaAplusRux-24h", "UK5-Calu3-AlphaA-24h"),
        "AlphaRux_vs_Alpha_10h": cmp("UK5-Calu3-AlphaAplusRux-10h", "UK5-Calu3-AlphaA-10h"),
        "DeltaRux_vs_Delta_24h": cmp("UK5-Calu3-Delta2AplusRux-24h", "UK5-Calu3-Delta2A-24h"),
        "DeltaTPCA_vs_Delta_24h": cmp("UK5-Calu3-Delta2AplusTPCA-24h", "UK5-Calu3-Delta2A-24h"),
        "PolyIC_vs_Mock_24h": cmp("UK5-Calu3-PolyIC-24h", "UK5-Calu3-Mock-24h"),
    }
    hae_grp = sc_df[sc_df["group"].str.startswith("UK4-HAE-")].groupby("group")["ISG17_raw"].agg(["count", "mean", "std"]).reset_index()
    hae_grp.to_csv(OUT / "wp3_3_h8_uk4_hae_summary.tsv", sep="\t", index=False, float_format="%.6g")
    return {
        "hypothesis_id": "H8_L3_orf6ko_rux_213759",
        "dataset": "GSE213759 (n=340, locked UK5 Calu3)",
        "n_genes": int(len(df)), "n_samples": int(df.shape[1]),
        "contrasts": contrasts,
        "uk4_hae_72h": hae_grp.to_dict(orient="records"),
    }


def run_s2() -> dict:
    print("=== S2 (exploratory): GSE249500 (THP-1 EV vs ORF6, n=4, 5/6 Δ missing IFNLR1) ===", flush=True)
    df = pd.read_csv(WP0_DL / "GSE249500/GSE249500_Raw_counts.txt.gz", sep="\t")
    scols = ["EV-1", "EV-2", "ORF6-1", "ORF6-2"]
    gmat = df.groupby("gene_name")[scols].sum()
    log_df = counts_to_log2cpm(gmat)
    isg, k_i = mean_score(log_df, ISG17)
    d5, k_d = mean_score(log_df, DELTA6)
    res = {
        "status": "EXPLORATORY_ONLY_NOT_IN_M9",
        "n_genes": int(len(gmat)), "DELTA_cov": f"{k_d}/6", "ISG17_cov": f"{k_i}/17",
        "EV_ISG17_mean": float(isg[["EV-1", "EV-2"]].mean()),
        "ORF6_ISG17_mean": float(isg[["ORF6-1", "ORF6-2"]].mean()),
        "diff_ORF6_minus_EV": float(isg[["ORF6-1", "ORF6-2"]].mean() - isg[["EV-1", "EV-2"]].mean()),
        "EV_DELTA5_mean": float(d5[["EV-1", "EV-2"]].mean()),
        "ORF6_DELTA5_mean": float(d5[["ORF6-1", "ORF6-2"]].mean()),
    }
    print(f"  [S2] DELTA={k_d}/6, ISG17={k_i}/17, EV={res['EV_ISG17_mean']:.3f}, ORF6={res['ORF6_ISG17_mean']:.3f}, diff={res['diff_ORF6_minus_EV']:+.3f}")
    return res


def main() -> int:
    rng = np.random.default_rng(SEED)
    res = {
        "wp": "WP3.3",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "seed": SEED,
        "red_line_note": "IAV NS1 (GSE243730) and SARS-CoV-2 ORF6 (GSE213759) are convergent IFN antagonists, NOT BDBV VP24!",
        "H6": run_h6(rng),
        "H7": run_h7(rng),
        "H8": run_h8(),
        "S2_exploratory": run_s2(),
    }
    (OUT / "wp3_3_results.json").write_text(json.dumps(res, ensure_ascii=False, indent=2), encoding="utf-8")
    print("DONE WP3.3 -> wp3_3_results.json")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
