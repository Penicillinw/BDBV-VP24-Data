#!/usr/bin/env python3
"""
WP2.3 fair full-transcriptome benchmark across 26 informative CELLxGENE atlases
(213 B5+WP2.2 pairs, 188 unique pools) and 154 HPA human cell types.

Methods compared under IDENTICAL log2(CPM+1) full-genome input (zero per-dataset tuning):
  1. DELTA6_frozen      : frozen 6-gene equal-weight z-mean (VJ v2 Eq. 1)
  2. theta_EB_LOAO      : WP2.2 hierarchical EB latent score (strict out-of-fold from 26-fold LOAO!)
  3. DeltaR_ODE_sqrt    : WP1.2 mechanistic competition-ODE antagonism delta (HPA reference only; zero-shot predictor)
  4. ssGSEA_HallIFNA    : gseapy ssGSEA (MSigDB_Hallmark_2020 Interferon Alpha Response, 97 genes)
  5. GSVA_HallIFNA      : gseapy GSVA (MSigDB_Hallmark_2020 Interferon Alpha Response, 97 genes)
  6. AUCell_HallIFNA    : decoupler AUCell (MSigDB_Hallmark_2020 Interferon Alpha Response, 97 genes)
  7. PROGENy_JAKSTAT    : decoupler ULM (OmniPath PROGENy human top=500 JAK-STAT, 499 weighted genes)
  8. CytoSig_IFNL1      : decoupler ULM (OmniPath CytoSig Q8IU54 IFNL1, top 500 weighted genes)
  9. CytoSig_IFNG       : decoupler ULM (OmniPath CytoSig P01579 IFNG, top 500 weighted genes)
 10. KPNA3_equal        : KPNA1/KPNA5/KPNA6 equal-weight z-mean (D-025 competition axis)
 11. KPNA3_kappa_wt     : Schwarz 2017 kappa-weighted [5.24, 4.43, 9.19] KPNA z-mean

Evaluation tracks (two-sided, paired bootstrap B=4000, BH-FDR q<0.05):
  Track A (Self-consistency): HPA reference score vs same-method atlas score (z-scored within atlas)
  Track B (Non-circular held-out target #1): HPA reference score vs atlas ISG15_NON_DELTA6 (15 ISGs excluding ISG15 & MX1!)
  Track C (Non-circular held-out target #2): HPA reference score vs atlas HALLMARK_IFNA_NON_DELTA6 (95 genes excluding DELTA6!)
  Track D (Binary top-quartile ROC-AUC): predicting top-25% atlas ISG15_NON_DELTA6 from HPA score
"""
from __future__ import annotations

import json
import math
import pathlib
import time
import warnings
from datetime import datetime, timezone

import decoupler as dc
import gseapy as gp
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.metrics import roc_auc_score
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore")

ROOT = pathlib.Path(r"<WORKSPACE>")
OUT = ROOT / "analysis/flagship_v2_20261219/wp2_hierarchical_benchmark"
CACHE = OUT / "full_pb_cache"
HPA_FULL = ROOT / "data/hpa/rna_single_cell_type.tsv"
WP1_HET = ROOT / "analysis/flagship_v2_20261219/wp1_mechanistic_ode/wp1_2_heterodimer_cells.tsv"
B5_PAIRS = ROOT / "analysis/b5_harmonised_atlas_20260926/raw/b5_matched_pairs.tsv"
NEW_PAIRS = OUT / "wp2_2_new_pairs_armB.tsv"
LOAO_PAIRS = OUT / "wp2_2_expanded_loao_pairs.tsv"
GENE_SETS_JSON = OUT / "wp2_3_gene_sets.json"

SEED = 20261220
N_BOOT = 4000
KAPPA_WT = np.array([5.24, 4.43, 9.19], dtype=float)  # Schwarz 2017 KPNA1/5/6 (69.7/13.3, 43.3/9.77, 49.0/5.33)
KAPPA_WT = KAPPA_WT / KAPPA_WT.sum()


def zscore_cols(df: pd.DataFrame) -> pd.DataFrame:
    """Z-score each column (method) across samples/cell types (ddof=0)."""
    out = df.copy()
    for c in out.columns:
        v = out[c].to_numpy(float)
        sd = np.nanstd(v, ddof=0)
        mu = np.nanmean(v)
        out[c] = (v - mu) / sd if sd > 0 else 0.0
    return out


def score_expression_matrix(expr_gxs: pd.DataFrame, gs: dict, label: str) -> pd.DataFrame:
    """
    Score a full-transcriptome expression matrix (rows=HGNC genes, cols=samples/cell types)
    on log2(CPM+1) scale using identical preprocessing for every method.
    Returns DataFrame (samples x methods).
    """
    # Input expected as CPM/nCPM non-negative -> transform once to log2(x+1)
    log_mat = np.log2(np.maximum(expr_gxs.astype(float), 0.0) + 1.0)
    # Drop all-zero rows for GSVA/ULM stability (keeps full expressed genome)
    keep = log_mat.max(axis=1) > 0
    log_mat = log_mat.loc[keep].copy()
    samples = list(log_mat.columns)
    res = pd.DataFrame(index=samples)

    # 1. DELTA6 (log10(CPM+1) z-mean across samples, matching frozen VJ v2 Eq. 1)
    d6_genes = gs["DELTA6"]
    d6_vals = []
    for g in d6_genes:
        if g in expr_gxs.index:
            v = np.log10(np.maximum(expr_gxs.loc[g].to_numpy(float), 0.0) + 1.0)
            sd = v.std(ddof=0)
            d6_vals.append((v - v.mean()) / sd if sd > 0 else np.zeros_like(v))
    res["DELTA6_frozen"] = np.mean(d6_vals, axis=0)

    # 2. KPNA3 equal & kappa-weighted (log10(CPM+1) z-mean)
    kp_genes = gs["KPNA3"]
    kp_vals = []
    for g in kp_genes:
        if g in expr_gxs.index:
            v = np.log10(np.maximum(expr_gxs.loc[g].to_numpy(float), 0.0) + 1.0)
            sd = v.std(ddof=0)
            kp_vals.append((v - v.mean()) / sd if sd > 0 else np.zeros_like(v))
        else:
            kp_vals.append(np.zeros(len(samples)))
    kp_mat = np.vstack(kp_vals)
    res["KPNA3_equal"] = kp_mat.mean(axis=0)
    res["KPNA3_kappa_wt"] = (KAPPA_WT[:, None] * kp_mat).sum(axis=0)

    # 3. Non-circular targets: ISG15_NON_DELTA6 and HALLMARK_IFNA_NON_DELTA6 (log2(CPM+1) z-mean)
    # Canonical HGNC alias map (e.g., DDX58 renamed to RIGI in newer HPA/CELLxGENE releases)
    HGNC_ALIASES = {"DDX58": ["RIGI"]}
    def resolve_gene(g: str, idx) -> str | None:
        if g in idx:
            return g
        for alt in HGNC_ALIASES.get(g, []):
            if alt in idx:
                return alt
        return None

    for tname, tkey in [
        ("TARGET_ISG15_NON_D6", "ISG15_NON_DELTA6"),
        ("TARGET_HALL_IFNA_NON_D6", "HALLMARK_IFNA_NON_DELTA6"),
    ]:
        tvals = []
        for g in gs[tkey]:
            rg = resolve_gene(g, log_mat.index)
            if rg is not None:
                v = log_mat.loc[rg].to_numpy(float)
                sd = v.std(ddof=0)
                if sd > 0:
                    tvals.append((v - v.mean()) / sd)
        res[tname] = np.mean(tvals, axis=0) if tvals else 0.0

    # 4. ssGSEA (gseapy, full expressed genome, raw enrichment score = NES False)
    gene_sets_gp = {"HALL_IFNA": [rg for g in gs["HALLMARK_IFNA_97"] if (rg := resolve_gene(g, log_mat.index)) is not None]}
    ss = gp.ssgsea(
        data=log_mat,
        gene_sets=gene_sets_gp,
        outdir=None,
        sample_norm_method="rank",
        min_size=5,
        max_size=1000,
        seed=SEED,
        verbose=False,
    )
    ss_df = ss.res2d.pivot(index="Name", columns="Term", values="ES").reindex(samples)
    res["ssGSEA_HallIFNA"] = ss_df["HALL_IFNA"].astype(float).to_numpy()

    # 5. GSVA (gseapy, kcdf='Gaussian' on continuous log2(CPM+1))
    try:
        gv = gp.gsva(
            data=log_mat,
            gene_sets=gene_sets_gp,
            outdir=None,
            kcdf="Gaussian",
            min_size=5,
            max_size=1000,
            seed=SEED,
            verbose=False,
        )
        gv_df = gv.res2d.pivot(index="Name", columns="Term", values="ES").reindex(samples)
        res["GSVA_HallIFNA"] = gv_df["HALL_IFNA"].astype(float).to_numpy()
    except Exception as e:
        print(f"  [warn] GSVA failed on {label}: {e}", flush=True)
        res["GSVA_HallIFNA"] = np.nan

    # 6. AUCell (decoupler, samples x genes)
    X_sg = log_mat.T.copy()
    net_auc = pd.DataFrame({
        "source": ["HALL_IFNA"] * len(gene_sets_gp["HALL_IFNA"]),
        "target": gene_sets_gp["HALL_IFNA"],
    })
    auc_est, _ = dc.mt.aucell(data=X_sg, net=net_auc, tmin=5, raw=False)
    res["AUCell_HallIFNA"] = auc_est.reindex(samples)["HALL_IFNA"].to_numpy(float)

    # 7. PROGENy JAK-STAT (decoupler ULM on weighted network)
    prog_rows = [{"source": "JAK-STAT", "target": r["target"], "weight": float(r["weight"])}
                 for r in gs["PROGENY_JAKSTAT_500"] if r["target"] in X_sg.columns]
    if len(prog_rows) >= 10:
        p_est, _ = dc.mt.ulm(data=X_sg, net=pd.DataFrame(prog_rows), tmin=5, raw=False)
        res["PROGENy_JAKSTAT"] = p_est.reindex(samples)["JAK-STAT"].to_numpy(float)
    else:
        res["PROGENy_JAKSTAT"] = np.nan

    # 8. CytoSig IFNL1 (Q8IU54) & IFNG (P01579) (decoupler ULM)
    cs_map = {"Q8IU54": "CytoSig_IFNL1", "P01579": "CytoSig_IFNG"}
    cs_rows = []
    for uid, mname in cs_map.items():
        for r in gs["CYTOSIG_IFN"].get(uid, []):
            if r["target"] in X_sg.columns:
                cs_rows.append({"source": mname, "target": r["target"], "weight": float(r["weight"])})
    if cs_rows:
        c_est, _ = dc.mt.ulm(data=X_sg, net=pd.DataFrame(cs_rows), tmin=5, raw=False)
        for mname in cs_map.values():
            res[mname] = c_est.reindex(samples)[mname].to_numpy(float) if mname in c_est.columns else np.nan
    else:
        for mname in cs_map.values():
            res[mname] = np.nan

    # Standardize all method columns within matrix for apples-to-apples comparison
    return zscore_cols(res)


def load_hpa_full_matrix() -> pd.DataFrame:
    df = pd.read_csv(HPA_FULL, sep="\t", usecols=["Gene name", "Cell type", "nCPM"])
    piv = df.pivot_table(index="Gene name", columns="Cell type", values="nCPM", aggfunc="first")
    piv.columns = [str(c) for c in piv.columns]
    # Drop genes absent in any of the 154 cell types (10 brain / 8 kidney older-build subsets;
    # avoids imputing unmeasured genes as 0). Keeps 18,399 complete-case genes and 100% of
    # DELTA6, KPNA3, ISG15_NON_DELTA6 (DDX58->RIGI), HALLMARK_IFNA_97, and 496/496 CytoSig genes.
    piv_cc = piv.dropna(axis=0)
    assert np.isfinite(piv_cc.to_numpy(float)).all(), "Non-finite values remain in HPA complete-case matrix"
    return piv_cc


def paired_boot_diff_rho(x_m: np.ndarray, x_ref: np.ndarray, y: np.ndarray, rng: np.random.Generator, n_boot: int = N_BOOT) -> dict:
    """Paired bootstrap CI for rho(x_m, y), rho(x_ref, y), and diff = rho_m - rho_ref."""
    n = len(y)
    rm = float(spearmanr(x_m, y).statistic)
    rr = float(spearmanr(x_ref, y).statistic)
    d_obs = rm - rr
    idx = rng.integers(0, n, size=(n_boot, n))
    # Vectorized-ish loop (n=213, 4000 draws -> fast ~0.8s)
    r_m = np.empty(n_boot)
    r_d = np.empty(n_boot)
    for b in range(n_boot):
        ii = idx[b]
        a = spearmanr(x_m[ii], y[ii]).statistic
        c = spearmanr(x_ref[ii], y[ii]).statistic
        r_m[b] = a
        r_d[b] = a - c
    lo_m, hi_m = np.nanpercentile(r_m, [2.5, 97.5])
    lo_d, hi_d = np.nanpercentile(r_d, [2.5, 97.5])
    # Two-sided bootstrap p-value for H0: diff == 0
    valid = r_d[np.isfinite(r_d)]
    p_ge = np.mean(valid >= 0.0)
    p_le = np.mean(valid <= 0.0)
    p_two = float(min(1.0, 2.0 * min(p_ge, p_le)))
    return {
        "rho": rm,
        "rho_ci95": [float(lo_m), float(hi_m)],
        "delta_rho_vs_DELTA6": d_obs,
        "delta_ci95": [float(lo_d), float(hi_d)],
        "p_two_vs_DELTA6": p_two,
    }


def main() -> int:
    t0 = time.time()
    print("=== WP2.3 Full-Transcriptome Multi-Method Benchmark ===", flush=True)
    gs = json.loads(GENE_SETS_JSON.read_text(encoding="utf-8"))

    # 1. Load & score HPA 154-cell full transcriptome
    hpa_mat = load_hpa_full_matrix()
    print(f"[HPA] matrix shape: {hpa_mat.shape}", flush=True)
    hpa_scores = score_expression_matrix(hpa_mat, gs, "HPA_154")
    assert len(hpa_scores) == 154, f"expected 154 HPA cell types, got {len(hpa_scores)}"

    # Verify DELTA6 matches frozen VJ v2 Table S1 (Spearman == 1.0000!)
    s1 = pd.read_csv(ROOT / "投稿包_VirologyJournal_v2_20261212/Additional_file_2_Table_S1.csv")
    chk = s1.merge(hpa_scores[["DELTA6_frozen"]].reset_index().rename(columns={"index": "cell_type"}), on="cell_type")
    rho_hpa_d6 = float(spearmanr(chk["delta_restriction"], chk["DELTA6_frozen"]).statistic)
    print(f"[HPA gate] DELTA6 vs VJ v2 Table S1 Spearman = {rho_hpa_d6:.8f} (n={len(chk)})", flush=True)

    # Merge WP1.2 DeltaR (sqrt) & WP2.2 theta_EB (full fit for reference table; LOAO used in evaluation!)
    het = pd.read_csv(WP1_HET, sep="\t")
    het_sqrt = het[het["variant"] == "sqrt"].set_index("cell_type")
    for col, nm in [("DeltaR", "DeltaR_ODE_sqrt"), ("DeltaR_rel", "DeltaR_rel_ODE_sqrt")]:
        v = het_sqrt.reindex(hpa_scores.index)[col].to_numpy(float)
        hpa_scores[nm] = (v - np.nanmean(v)) / np.nanstd(v, ddof=0)
    th22 = pd.read_csv(OUT / "wp2_2_theta_posterior_154.tsv", sep="\t").set_index("cell_type")
    tv = th22.reindex(hpa_scores.index)["theta_mean"].to_numpy(float)
    hpa_scores["theta_EB_full_ref"] = (tv - tv.mean()) / tv.std(ddof=0)
    hpa_scores.index.name = "cell_type"
    hpa_scores.to_csv(OUT / "wp2_3_hpa_154_scores.tsv", sep="\t", float_format="%.8g")

    # 2. Score all 26 informative atlases on full-genome CPM Parquet caches (pool covering CL terms per pair!)
    b5_mp = pd.read_csv(B5_PAIRS, sep="\t")[["hpa_cell_type", "atlas", "atlas_terms", "n_cells"]]
    b5_mp["source_tag"] = "B5_18"
    w2_mp = pd.read_csv(NEW_PAIRS, sep="\t")
    w2_mp = w2_mp[w2_mp["atlas_status"] == "informative_included"][["hpa_cell_type", "atlas", "atlas_terms", "n_cells", "source_tag"]]
    pairs_all = pd.concat([b5_mp, w2_mp], ignore_index=True)
    print(f"[pairs] total pairs={len(pairs_all)} across {pairs_all['atlas'].nunique()} atlases", flush=True)

    # Also load frozen WP2.2 LOAO theta_pred (strict out-of-fold!)
    loao22 = pd.read_csv(OUT / "wp2_2_expanded_loao_pairs.tsv", sep="\t")
    loao_map = loao22.set_index(["fold_atlas", "hpa_cell_type"])["theta_pred"].to_dict()

    # Load library sums per (atlas, cl_id) for exact library-weighted term pooling
    b5_pb = pd.read_csv(ROOT / "analysis/b5_harmonised_atlas_20260926/raw/atlas_pseudobulk.tsv", sep="\t")[["atlas", "cl_id", "lib_sum"]]
    w2_pb = pd.read_csv(OUT / "wp2_2_new_atlas_pseudobulk.tsv", sep="\t")[["atlas", "cl_id", "lib_sum"]]
    lib_df = pd.concat([b5_pb, w2_pb], ignore_index=True).set_index(["atlas", "cl_id"])["lib_sum"].to_dict()

    score_cols = [
        "DELTA6_frozen", "ssGSEA_HallIFNA", "GSVA_HallIFNA", "AUCell_HallIFNA",
        "PROGENy_JAKSTAT", "CytoSig_IFNL1", "CytoSig_IFNG", "KPNA3_equal", "KPNA3_kappa_wt",
    ]
    eval_rows = []
    for atlas, grp in pairs_all.groupby("atlas"):
        pq_path = CACHE / f"{atlas.replace('.h5ad', '')}_full_cpm.parquet"
        df_cpm = pd.read_parquet(pq_path)
        # Score at the atlas CL-label universe (same universe used in WP2.1/WP2.2 standardization!)
        atlas_sc = score_expression_matrix(df_cpm, gs, atlas)
        print(f"  [scored] {atlas}: {df_cpm.shape[0]} genes x {df_cpm.shape[1]} CLs -> {len(grp)} pairs", flush=True)
        for _, r in grp.iterrows():
            hpa_ct = str(r["hpa_cell_type"])
            terms = [t for t in str(r["atlas_terms"]).split(";") if t in atlas_sc.index]
            if not terms:
                continue
            weights = np.array([float(lib_df.get((atlas, t), 1.0)) for t in terms], float)
            if weights.sum() <= 0:
                weights = np.ones(len(terms), float)
            weights = weights / weights.sum()
            rec = {
                "atlas": atlas,
                "source_tag": r["source_tag"],
                "hpa_cell_type": hpa_ct,
                "atlas_terms": ";".join(terms),
                "n_cells": int(r["n_cells"]),
                "hpa_theta_EB_LOAO": float(loao_map[(atlas, hpa_ct)]),
                "hpa_DeltaR_ODE_sqrt": float(hpa_scores.loc[hpa_ct, "DeltaR_ODE_sqrt"]),
                "hpa_DeltaR_rel_ODE_sqrt": float(hpa_scores.loc[hpa_ct, "DeltaR_rel_ODE_sqrt"]),
            }
            for c in score_cols:
                rec[f"hpa_{c}"] = float(hpa_scores.loc[hpa_ct, c])
                rec[f"atl_{c}"] = float(np.sum(weights * atlas_sc.loc[terms, c].to_numpy(float)))
            for tc in ["TARGET_ISG15_NON_D6", "TARGET_HALL_IFNA_NON_D6"]:
                rec[f"atl_{tc}"] = float(np.sum(weights * atlas_sc.loc[terms, tc].to_numpy(float)))
            eval_rows.append(rec)

    ev_df = pd.DataFrame(eval_rows)
    ev_df.to_csv(OUT / "wp2_3_benchmark_pairs.tsv", sep="\t", index=False, float_format="%.8g")
    print(f"[eval] built wp2_3_benchmark_pairs.tsv: {len(ev_df)} pairs", flush=True)

    # 3. Evaluate Track A (self-consistency), Track B (ISG15_NON_D6), Track C (HALL_IFNA_NON_D6), Track D (AUC)
    methods_eval = [
        ("DELTA6_frozen", "hpa_DELTA6_frozen", "atl_DELTA6_frozen"),
        ("theta_EB_LOAO", "hpa_theta_EB_LOAO", "atl_DELTA6_frozen"),
        ("DeltaR_ODE_sqrt", "hpa_DeltaR_ODE_sqrt", "atl_DELTA6_frozen"),
        ("ssGSEA_HallIFNA", "hpa_ssGSEA_HallIFNA", "atl_ssGSEA_HallIFNA"),
        ("GSVA_HallIFNA", "hpa_GSVA_HallIFNA", "atl_GSVA_HallIFNA"),
        ("AUCell_HallIFNA", "hpa_AUCell_HallIFNA", "atl_AUCell_HallIFNA"),
        ("PROGENy_JAKSTAT", "hpa_PROGENy_JAKSTAT", "atl_PROGENy_JAKSTAT"),
        ("CytoSig_IFNL1", "hpa_CytoSig_IFNL1", "atl_CytoSig_IFNL1"),
        ("CytoSig_IFNG", "hpa_CytoSig_IFNG", "atl_CytoSig_IFNG"),
        ("KPNA3_equal", "hpa_KPNA3_equal", "atl_KPNA3_equal"),
        ("KPNA3_kappa_wt", "hpa_KPNA3_kappa_wt", "atl_KPNA3_kappa_wt"),
    ]
    # Note: for theta_EB_LOAO and DeltaR_ODE_sqrt in Track A, compare against atl_DELTA6_frozen (documented explicitly)
    # while Track B/C use strictly non-circular independent targets!

    rng = np.random.default_rng(SEED)
    subsets = {
        "All_26_atlases": ev_df,
        "Unique_pools_dedup": ev_df.drop_duplicates(subset=["atlas", "atlas_terms"]),
        "B5_18_atlases": ev_df[ev_df["source_tag"] == "B5_18"],
        "New_8_atlases": ev_df[ev_df["source_tag"] != "B5_18"],
    }

    bench_rows = []
    for sub_name, sub_df in subsets.items():
        y_isg = sub_df["atl_TARGET_ISG15_NON_D6"].to_numpy(float)
        y_hal = sub_df["atl_TARGET_HALL_IFNA_NON_D6"].to_numpy(float)
        y_bin = (y_isg >= np.quantile(y_isg, 0.75)).astype(int)
        x_d6 = sub_df["hpa_DELTA6_frozen"].to_numpy(float)
        for mname, hcol, acol in methods_eval:
            xm = sub_df[hcol].to_numpy(float)
            # Track A: self-consistency
            ya = sub_df[acol].to_numpy(float)
            rho_a = float(spearmanr(xm, ya).statistic) if np.isfinite(xm).all() and np.isfinite(ya).all() else float("nan")
            # Track B: ISG15_NON_D6 (non-circular!)
            ok_m = np.isfinite(xm)
            b_res = paired_boot_diff_rho(xm[ok_m], x_d6[ok_m], y_isg[ok_m], rng, n_boot=N_BOOT)
            # Track C: HALLMARK_IFNA_NON_D6 (non-circular!)
            c_res = paired_boot_diff_rho(xm[ok_m], x_d6[ok_m], y_hal[ok_m], rng, n_boot=N_BOOT)
            # Track D: Binary top-quartile ROC-AUC on ISG15_NON_D6
            auc = float(roc_auc_score(y_bin[ok_m], xm[ok_m])) if len(np.unique(y_bin[ok_m])) == 2 else float("nan")
            bench_rows.append({
                "subset": sub_name,
                "n": int(ok_m.sum()),
                "method": mname,
                "self_consistency_rho": rho_a,
                "isg15_nond6_rho": b_res["rho"],
                "isg15_nond6_ci_lo": b_res["rho_ci95"][0],
                "isg15_nond6_ci_hi": b_res["rho_ci95"][1],
                "isg15_nond6_drho_vs_D6": b_res["delta_rho_vs_DELTA6"],
                "isg15_nond6_d_ci_lo": b_res["delta_ci95"][0],
                "isg15_nond6_d_ci_hi": b_res["delta_ci95"][1],
                "isg15_nond6_p_vs_D6": b_res["p_two_vs_DELTA6"],
                "hall_ifna_nond6_rho": c_res["rho"],
                "hall_ifna_nond6_ci_lo": c_res["rho_ci95"][0],
                "hall_ifna_nond6_ci_hi": c_res["rho_ci95"][1],
                "hall_ifna_nond6_drho_vs_D6": c_res["delta_rho_vs_DELTA6"],
                "hall_ifna_nond6_p_vs_D6": c_res["p_two_vs_DELTA6"],
                "topQ_isg15_auc": auc,
            })

    bdf = pd.DataFrame(bench_rows)
    # Apply BH-FDR within each subset across non-DELTA6 methods (m=10 per subset)
    bdf["isg15_nond6_q_vs_D6"] = np.nan
    bdf["hall_ifna_nond6_q_vs_D6"] = np.nan
    for sub_name in subsets:
        mask = (bdf["subset"] == sub_name) & (bdf["method"] != "DELTA6_frozen")
        _, q1, _, _ = multipletests(bdf.loc[mask, "isg15_nond6_p_vs_D6"].to_numpy(), method="fdr_bh")
        _, q2, _, _ = multipletests(bdf.loc[mask, "hall_ifna_nond6_p_vs_D6"].to_numpy(), method="fdr_bh")
        bdf.loc[mask, "isg15_nond6_q_vs_D6"] = q1
        bdf.loc[mask, "hall_ifna_nond6_q_vs_D6"] = q2

    bdf.to_csv(OUT / "wp2_3_benchmark_summary.tsv", sep="\t", index=False, float_format="%.6g")

    # Correlation matrix among HPA 154-cell scorers
    corr_cols = [
        "DELTA6_frozen", "theta_EB_full_ref", "DeltaR_ODE_sqrt",
        "ssGSEA_HallIFNA", "GSVA_HallIFNA", "AUCell_HallIFNA",
        "PROGENy_JAKSTAT", "CytoSig_IFNL1", "CytoSig_IFNG",
        "KPNA3_equal", "KPNA3_kappa_wt",
    ]
    hpa_corr = hpa_scores[corr_cols].corr(method="spearman")
    hpa_corr.to_csv(OUT / "wp2_3_hpa_method_corr.tsv", sep="\t", float_format="%.5f")

    summary = {
        "wp": "WP2.3",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "elapsed_s": round(time.time() - t0, 2),
        "seed": SEED,
        "n_boot": N_BOOT,
        "hpa_delta6_vs_vj_v2_spearman": rho_hpa_d6,
        "n_pairs": int(len(ev_df)),
        "n_unique_pools": int(len(subsets["Unique_pools_dedup"])),
        "n_atlases": int(ev_df["atlas"].nunique()),
        "methods": [m[0] for m in methods_eval],
        "cytosig_note": "OmniPath CytoSig 41-cytokine bundle contains Q8IU54 (IFNL1) and P01579 (IFNG); type-I IFN (IFNA/IFNB) is absent from this OmniPath subset.",
        "hpa_matrix_note": "HPA pivot restricted to 18,399 complete-case genes measured across all 154 cell types (drops 1,752 genes absent in 10 brain or 8 kidney subsets); no missing values imputed as zero.",
        "hgnc_alias_note": "DDX58 resolved to RIGI when DDX58 absent and RIGI present (HGNC official rename).",
        "all_26_table": bdf[bdf["subset"] == "All_26_atlases"].to_dict(orient="records"),
        "dedup_table": bdf[bdf["subset"] == "Unique_pools_dedup"].to_dict(orient="records"),
    }
    (OUT / "wp2_3_summary.json").write_text(json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
    print("\n=== ALL 26 ATLASES (n=213) BENCHMARK ===")
    show = bdf[bdf["subset"] == "All_26_atlases"][["method", "self_consistency_rho", "isg15_nond6_rho", "isg15_nond6_q_vs_D6", "hall_ifna_nond6_rho", "hall_ifna_nond6_q_vs_D6", "topQ_isg15_auc"]]
    print(show.to_string(index=False))
    print(f"\nDONE WP2.3 in {summary['elapsed_s']}s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
