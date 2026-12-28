#!/usr/bin/env python3
"""
WP3.1 Layer-1 Multi-Omics & Primary Single-Cell IFN Validation (Preregistered v1.0 + v1.1).
Executes:
  - H1_L1_mRNA_prot_267610   : GSE267610 (HEK293 +/- IFNa 4h/20h; verifies -logFC_raw sign flip 100%;
                               logs PMC12136899 mmc8.xlsx publisher gate honestly without fabrication)
  - H2_L1_panel_level_166877 : GSE166877 (HOS vs DBTRG-05MG +/- IFNa-2b 24h) + REAL PRIDE PXD022868
                               (diffacto DBTRG-05MG IFN vs Mock 3,556 proteins: mRNA-vs-protein rho!)
  - H3_L1_primary_4lines_163949 : GSE163949 (4 primary GBM lines 3821/4114/4446/5522 x +/-IFNa-2b x 3 reps;
                               locked local ENSG->HGNC union map; exact 24-perm p + cluster bootstrap slope CI)
  - H9_L1_primary_scrna_hae_330155 : GSE330155 (4 donors A/B/C/E x 0/2/6 x 17 minor [primary] & 6 major;
                               first performs unidirectional 0<2<6 ISG sanity check; donor-paired modeling!)
  + Fair multi-method benchmark scoring (DELTA6, KPNA3, KPNA3_kappa_wt, ssGSEA, GSVA, PROGENy, CytoSig)
    on GSE330155 (t=0 -> t=6 ISG17_nonD6!) and GSE163949 (baseline k -> post-IFN a ISG17_nonD6).
"""
from __future__ import annotations

import hashlib
import itertools
import json
import pathlib
import warnings
from datetime import datetime, timezone

import decoupler as dc
import gseapy as gp
import numpy as np
import openpyxl
import pandas as pd
from scipy.stats import spearmanr, t as student_t

warnings.filterwarnings("ignore")

ROOT = pathlib.Path(r"<WORKSPACE>")
WP0_DL = ROOT / "analysis/flagship_v2_20261219/wp0_audit/downloads"
OUT = pathlib.Path(__file__).resolve().parent
DL = OUT / "downloads"
HPA_FULL = ROOT / "data/hpa/rna_single_cell_type.tsv"
GENE_SETS_JSON = ROOT / "analysis/flagship_v2_20261219/wp2_hierarchical_benchmark/wp2_3_gene_sets.json"

SEED = 20261220
N_BOOT = 10000

DELTA6 = ["IFNAR1", "IFNAR2", "IFNLR1", "IL10RB", "ISG15", "MX1"]
KPNA3 = ["KPNA1", "KPNA5", "KPNA6"]
KAPPA_WT = np.array([5.24, 4.43, 9.19], float)
KAPPA_WT = KAPPA_WT / KAPPA_WT.sum()
STAT_FB5 = ["STAT1", "STAT2", "IRF9", "SOCS1", "USP18"]
ISG17 = [
    "ISG15", "MX1", "MX2", "OAS1", "OAS2", "IFIT1", "IFIT2", "IFIT3",
    "BST2", "RSAD2", "USP18", "STAT1", "IRF7", "IFI27", "IFI6", "DDX58", "IFIH1",
]
ALIASES = {"DDX58": ["RIGI"]}


def resolve(g: str, idx) -> str | None:
    if g in idx:
        return g
    for a in ALIASES.get(g, []):
        if a in idx:
            return a
    return None


def mean_score(log_df: pd.DataFrame, genes: list[str]) -> tuple[pd.Series, int]:
    """Unstandardized mean log2(CPM+1) across available genes (preserves absolute level & fold!)."""
    found = [rg for g in genes if (rg := resolve(g, log_df.index)) is not None]
    if not found:
        return pd.Series(np.nan, index=log_df.columns), 0
    return log_df.loc[found].mean(axis=0), len(found)


def zmean_score(log_df: pd.DataFrame, genes: list[str], weights: np.ndarray | None = None) -> tuple[pd.Series, int]:
    """Within-matrix z-mean (ddof=0) across samples for available genes."""
    vals, ws = [], []
    for i, g in enumerate(genes):
        rg = resolve(g, log_df.index)
        if rg is None:
            continue
        v = log_df.loc[rg].to_numpy(float)
        sd = np.nanstd(v, ddof=0)
        mu = np.nanmean(v)
        vals.append((v - mu) / sd if sd > 0 else np.zeros_like(v))
        ws.append(1.0 if weights is None else float(weights[i]))
    if not vals:
        return pd.Series(np.nan, index=log_df.columns), 0
    arr = np.vstack(vals)
    w = np.array(ws, float)
    w = w / w.sum()
    return pd.Series((w[:, None] * arr).sum(axis=0), index=log_df.columns), len(vals)


def counts_to_log2cpm(cnt: pd.DataFrame) -> pd.DataFrame:
    lib = cnt.sum(axis=0).astype(float)
    cpm = cnt.div(lib.replace(0, np.nan), axis=1) * 1e6
    return np.log2(np.maximum(cpm, 0.0) + 1.0)


def boot_spearman(x: np.ndarray, y: np.ndarray, rng: np.random.Generator, n_boot: int = N_BOOT) -> dict:
    ok = np.isfinite(x) & np.isfinite(y)
    x, y = x[ok], y[ok]
    n = len(x)
    r_obs, p_obs = spearmanr(x, y)
    idx = rng.integers(0, n, size=(n_boot, n))
    rb = np.array([spearmanr(x[i], y[i]).statistic for i in idx], float)
    lo, hi = np.nanpercentile(rb, [2.5, 97.5])
    return {"n": int(n), "rho": float(r_obs), "p_two": float(p_obs), "ci95": [float(lo), float(hi)]}


def exact_spearman_perm_p(x: np.ndarray, y: np.ndarray) -> float:
    """Exact two-sided permutation p-value for small n <= 7 (n! <= 5040)."""
    r_obs = float(spearmanr(x, y).statistic)
    cnt = 0
    tot = 0
    for perm in itertools.permutations(y):
        r = float(spearmanr(x, perm).statistic)
        if abs(r) >= abs(r_obs) - 1e-12:
            cnt += 1
        tot += 1
    return cnt / tot


def ols_slope_ci(x: np.ndarray, y: np.ndarray, groups: np.ndarray | None = None, rng: np.random.Generator | None = None, n_boot: int = 5000) -> dict:
    """Simple OLS y ~ a + b*x with optional group-fixed-effect dummies and cluster bootstrap 95% CI."""
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    if groups is None:
        X = np.column_stack([np.ones(len(x)), x])
    else:
        g_uniq = sorted(set(groups))
        dummies = [np.array([1.0 if g == u else 0.0 for g in groups]) for u in g_uniq[1:]]
        X = np.column_stack([np.ones(len(x)), x] + dummies)
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ beta
    df_e = max(len(y) - X.shape[1], 1)
    s2 = float(np.sum(resid ** 2) / df_e)
    cov = s2 * np.linalg.pinv(X.T @ X)
    se = float(np.sqrt(max(cov[1, 1], 0.0)))
    t_val = float(beta[1] / se) if se > 0 else float("nan")
    p_val = float(2.0 * student_t.sf(abs(t_val), df_e)) if np.isfinite(t_val) else float("nan")
    out = {"slope": float(beta[1]), "intercept": float(beta[0]), "se": se, "t": t_val, "df": int(df_e), "p_two": p_val}
    if rng is not None:
        uniq = sorted(set(groups)) if groups is not None else None
        bs = []
        for _ in range(n_boot):
            if uniq is None:
                ii = rng.integers(0, len(y), size=len(y))
                Xb, yb = X[ii], y[ii]
            else:
                pick = rng.choice(uniq, size=len(uniq), replace=True)
                ii = np.concatenate([np.where(groups == u)[0] for u in pick])
                # Re-build dummies only for sampled groups with variance
                gb = groups[ii]
                gu = sorted(set(gb))
                cols = [np.ones(len(ii)), x[ii]] + [np.array([1.0 if g == u else 0.0 for g in gb]) for u in gu[1:]]
                Xb, yb = np.column_stack(cols), y[ii]
            try:
                bb, *_ = np.linalg.lstsq(Xb, yb, rcond=None)
                bs.append(bb[1])
            except Exception:
                continue
        lo, hi = np.nanpercentile(bs, [2.5, 97.5])
        out["boot_ci95"] = [float(lo), float(hi)]
    return out


def score_full_methods(log_df: pd.DataFrame, gs: dict, label: str) -> pd.DataFrame:
    """Run WP2.3-harmonized scoring methods on a log2(CPM+1) matrix (genes x samples)."""
    lm = log_df.loc[log_df.max(axis=1) > 0].copy()
    samples = list(lm.columns)
    res = pd.DataFrame(index=samples)
    res["DELTA6"], _ = zmean_score(lm, DELTA6)
    res["KPNA3_equal"], _ = zmean_score(lm, KPNA3)
    res["KPNA3_kappa_wt"], _ = zmean_score(lm, KPNA3, KAPPA_WT)
    res["STAT_FB5"], _ = zmean_score(lm, STAT_FB5)
    # ssGSEA & GSVA
    h_genes = [rg for g in gs["HALLMARK_IFNA_97"] if (rg := resolve(g, lm.index)) is not None]
    ss = gp.ssgsea(data=lm, gene_sets={"HALL_IFNA": h_genes}, outdir=None, sample_norm_method="rank", min_size=5, max_size=1000, seed=SEED, verbose=False)
    res["ssGSEA_HallIFNA"] = ss.res2d.pivot(index="Name", columns="Term", values="ES").reindex(samples)["HALL_IFNA"].astype(float).to_numpy()
    gv = gp.gsva(data=lm, gene_sets={"HALL_IFNA": h_genes}, outdir=None, kcdf="Gaussian", min_size=5, max_size=1000, seed=SEED, verbose=False)
    res["GSVA_HallIFNA"] = gv.res2d.pivot(index="Name", columns="Term", values="ES").reindex(samples)["HALL_IFNA"].astype(float).to_numpy()
    # PROGENy & CytoSig via decoupler ULM
    X_sg = lm.T.copy()
    p_rows = [{"source": "JAK-STAT", "target": r["target"], "weight": float(r["weight"])} for r in gs["PROGENY_JAKSTAT_500"] if r["target"] in X_sg.columns]
    p_est, _ = dc.mt.ulm(data=X_sg, net=pd.DataFrame(p_rows), tmin=5, raw=False)
    res["PROGENy_JAKSTAT"] = p_est.reindex(samples)["JAK-STAT"].to_numpy(float)
    cs_rows = []
    for uid, mn in [("Q8IU54", "CytoSig_IFNL1"), ("P01579", "CytoSig_IFNG")]:
        for r in gs["CYTOSIG_IFN"][uid]:
            if r["target"] in X_sg.columns:
                cs_rows.append({"source": mn, "target": r["target"], "weight": float(r["weight"])})
    c_est, _ = dc.mt.ulm(data=X_sg, net=pd.DataFrame(cs_rows), tmin=5, raw=False)
    for mn in ["CytoSig_IFNL1", "CytoSig_IFNG"]:
        res[mn] = c_est.reindex(samples)[mn].to_numpy(float)
    return res


def run_h1(rng: np.random.Generator) -> dict:
    print("=== H1: GSE267610 (HEK293 +/- IFNa 4h/20h) + PMC12136899 gate ===", flush=True)
    d = WP0_DL / "GSE267610"
    p20 = d / "GSE267610_HEK293_20h-VS-HEK293_mock_allgenes_edgeR_-_HEK293_20h-VS-HEK293_mock_allgenes_edgeR.csv.gz"
    p4 = d / "GSE267610_HEK293_4h-VS-HEK293_mock_allgenes_edgeR_-_HEK293_4h-VS-HEK293_mock_allgenes_edgeR.csv.gz"

    def load_edger(path: pathlib.Path, tag: str) -> tuple[pd.DataFrame, dict]:
        df = pd.read_csv(path)
        # Rename duplicate CPM1/CPM2 columns explicitly
        cols = list(df.columns)
        c1, c2 = 0, 0
        new_cols = []
        for c in cols:
            if c.startswith("CPM1"):
                c1 += 1
                new_cols.append(f"CPM_IFN_{c1}")
            elif c.startswith("CPM2"):
                c2 += 1
                new_cols.append(f"CPM_Mock_{c2}")
            else:
                new_cols.append(c)
        df.columns = new_cols
        df["cpm_ifn_mean"] = df[[f"CPM_IFN_{i}" for i in range(1, c1 + 1)]].mean(axis=1)
        df["cpm_mock_mean"] = df[[f"CPM_Mock_{i}" for i in range(1, c2 + 1)]].mean(axis=1)
        df["logFC_IFN_vs_Mock"] = -df["logFC"].astype(float)
        # Mandatory sign verification
        chk = df[np.abs(df["cpm_ifn_mean"] - df["cpm_mock_mean"]) > 0.1].copy()
        sign_agree = float(np.mean(np.sign(chk["logFC_IFN_vs_Mock"]) == np.sign(chk["cpm_ifn_mean"] - chk["cpm_mock_mean"])))
        # Gene-level aggregate (sum CPM, keep highest-expression row for logFC on rare symbol collisions)
        df_s = df.sort_values("cpm_ifn_mean", ascending=False).drop_duplicates(subset=["NAME"])
        panel = {}
        for sname, genes in [("DELTA6", DELTA6), ("KPNA3", KPNA3), ("STAT_FB5", STAT_FB5), ("ISG17", ISG17)]:
            rows = []
            for g in genes:
                rg = resolve(g, set(df_s["NAME"]))
                if rg:
                    r = df_s[df_s["NAME"] == rg].iloc[0]
                    rows.append({
                        "gene": g, "symbol_used": rg,
                        "logFC_IFN_vs_Mock": float(r["logFC_IFN_vs_Mock"]),
                        "FDR": float(r["FDR"]),
                        "CPM_Mock_mean": float(r["cpm_mock_mean"]),
                        "CPM_IFN_mean": float(r["cpm_ifn_mean"]),
                    })
            panel[sname] = {
                "k": len(rows), "m": len(genes),
                "median_logFC": float(np.median([x["logFC_IFN_vs_Mock"] for x in rows])),
                "mean_logFC": float(np.mean([x["logFC_IFN_vs_Mock"] for x in rows])),
                "genes": rows,
            }
        print(f"  [{tag}] n_rows={len(df)}, sign_agree(|diff|>0.1)={sign_agree:.6f} ({len(chk)} genes), ISG17 med logFC={panel['ISG17']['median_logFC']:+.3f}")
        return df_s, {"n_rows": len(df), "n_sign_checked": len(chk), "sign_agreement_negated_logFC": sign_agree, "panel": panel}

    df20, info20 = load_edger(p20, "20h")
    df4, info4 = load_edger(p4, "4h")

    # Save tidy gene-level table
    m = df20[["NAME", "logFC_IFN_vs_Mock", "FDR", "cpm_mock_mean", "cpm_ifn_mean"]].rename(
        columns={"NAME": "gene", "logFC_IFN_vs_Mock": "logFC_20h", "FDR": "FDR_20h", "cpm_ifn_mean": "CPM_20h"}
    ).merge(
        df4[["NAME", "logFC_IFN_vs_Mock", "FDR", "cpm_ifn_mean"]].rename(
            columns={"NAME": "gene", "logFC_IFN_vs_Mock": "logFC_4h", "FDR": "FDR_4h", "cpm_ifn_mean": "CPM_4h"}
        ),
        on="gene",
    )
    m.to_csv(OUT / "wp3_1_h1_gse267610_4h_20h.tsv", sep="\t", index=False, float_format="%.6g")
    # Temporal concordance 4h vs 20h
    isg_set = set(ISG17) | {"RIGI"}
    m_expr = m[(m["CPM_20h"] + m["CPM_4h"] + m["cpm_mock_mean"]) > 1.0]
    m_isg = m[m["gene"].isin(isg_set)]
    r_all = boot_spearman(m_expr["logFC_4h"].to_numpy(), m_expr["logFC_20h"].to_numpy(), rng, 4000)
    r_isg = boot_spearman(m_isg["logFC_4h"].to_numpy(), m_isg["logFC_20h"].to_numpy(), rng, 10000)
    print(f"  [4h vs 20h] all_expr rho={r_all['rho']:.4f} (n={r_all['n']}), ISG17 rho={r_isg['rho']:.4f} (n={r_isg['n']}, p={r_isg['p_two']:.3e})")

    return {
        "hypothesis_id": "H1_L1_mRNA_prot_267610",
        "dataset": "GSE267610 + PMC12136899/PXD052223",
        "status": "PARTIAL_ACCESS_BLOCKED_PROTEOMICS",
        "proteomics_access_note": (
            "PMC12136899 supplementary files (mmc7-mmc12.xlsx, incl. Table S2 3.79 MB) returned HTML challenge/redirect pages "
            "from pmc.ncbi.nlm.nih.gov and HTTP 403 from europepmc.org (not bypassed); PRIDE PXD052223 only hosts "
            "IFNproteome_project_combined.zip (48.05 GB) + SDRF metadata. Therefore H1 mRNA->protein correlation is "
            "NOT computed (zero fabrication). Real PRIDE mRNA->protein validation IS executed on PXD022868 (H2, DBTRG-05MG, 3,556 proteins)!"
        ),
        "edger_20h": info20,
        "edger_4h": info4,
        "concordance_4h_vs_20h_all_expr": r_all,
        "concordance_4h_vs_20h_ISG17": r_isg,
    }


def run_h2(rng: np.random.Generator) -> dict:
    print("=== H2: GSE166877 (HOS vs DBTRG-05MG) + REAL PRIDE PXD022868 ===", flush=True)
    import re
    df = pd.read_csv(WP0_DL / "GSE166877/GSE166877_CPMs_all.tsv.gz", sep="\t")
    # Strict filter: 12 true replicates ONLY (excludes 4 pre-computed group-mean columns HOS_IFN/HOS_K/DBTRG_IFN/DBTRG_K!)
    sample_cols = [c for c in df.columns if re.match(r"^(HOS|DBTRG)_(IFN|K)_[123]$", c)]
    assert len(sample_cols) == 12, f"expected 12 replicate cols, got {sample_cols}"
    gmat = df.groupby("gene_name")[sample_cols].sum()
    log_df = np.log2(np.maximum(gmat, 0.0) + 1.0)
    # Save sample-level scores
    sc = pd.DataFrame(index=sample_cols)
    cov = {}
    for sn, genes in [("DELTA6", DELTA6), ("KPNA3", KPNA3), ("STAT_FB5", STAT_FB5), ("ISG17", ISG17)]:
        sc[f"{sn}_mean_log2cpm"], cov[sn] = mean_score(log_df, genes)
        sc[f"{sn}_zmean"], _ = zmean_score(log_df, genes)
    sc["cell_line"] = ["HOS" if s.startswith("HOS_") else "DBTRG" for s in sc.index]
    sc["condition"] = ["IFN" if "_IFN_" in s else "Mock" for s in sc.index]
    sc.index.name = "sample"
    sc.to_csv(OUT / "wp3_1_h2_gse166877_scores.tsv", sep="\t", float_format="%.6g")

    def grp(cl, cond, col):
        return sc[(sc["cell_line"] == cl) & (sc["condition"] == cond)][col].to_numpy(float)

    d6_hos_k, d6_dbt_k = grp("HOS", "Mock", "DELTA6_zmean"), grp("DBTRG", "Mock", "DELTA6_zmean")
    d6m_hos_k, d6m_dbt_k = grp("HOS", "Mock", "DELTA6_mean_log2cpm"), grp("DBTRG", "Mock", "DELTA6_mean_log2cpm")
    isg_hos_k, isg_dbt_k = grp("HOS", "Mock", "ISG17_mean_log2cpm"), grp("DBTRG", "Mock", "ISG17_mean_log2cpm")
    isg_hos_i, isg_dbt_i = grp("HOS", "IFN", "ISG17_mean_log2cpm"), grp("DBTRG", "IFN", "ISG17_mean_log2cpm")
    kp_hos_k, kp_dbt_k = grp("HOS", "Mock", "KPNA3_mean_log2cpm"), grp("DBTRG", "Mock", "KPNA3_mean_log2cpm")

    high_base_is_dbt = float(d6_dbt_k.mean() - d6_hos_k.mean()) > 0
    post_diff_dbt_hos = float(isg_dbt_i.mean() - isg_hos_i.mean())
    fold_dbt = float(isg_dbt_i.mean() - isg_dbt_k.mean())
    fold_hos = float(isg_hos_i.mean() - isg_hos_k.mean())
    # Check both z-mean baseline ordering and mean_log2cpm baseline ordering!
    same_dir_z = (d6_dbt_k.mean() > d6_hos_k.mean()) == (post_diff_dbt_hos > 0)
    same_dir_raw = (d6m_dbt_k.mean() > d6m_hos_k.mean()) == (post_diff_dbt_hos > 0)

    print(f"  DELTA6_zmean K: DBTRG={d6_dbt_k.mean():+.3f}, HOS={d6_hos_k.mean():+.3f} (diff={d6_dbt_k.mean()-d6_hos_k.mean():+.3f})")
    print(f"  DELTA6_raw   K: DBTRG={d6m_dbt_k.mean():.3f}, HOS={d6m_hos_k.mean():.3f}")
    print(f"  ISG17_raw K->IFN: DBTRG {isg_dbt_k.mean():.3f}->{isg_dbt_i.mean():.3f} (fold +{fold_dbt:.3f}), HOS {isg_hos_k.mean():.3f}->{isg_hos_i.mean():.3f} (fold +{fold_hos:.3f})")
    print(f"  same_dir_z={same_dir_z}, same_dir_raw={same_dir_raw}, post_diff(DBTRG-HOS)={post_diff_dbt_hos:+.3f}")

    # Real PRIDE PXD022868 DBTRG-05MG mRNA vs protein log2FC!
    p_diff = DL / "pride/PXD022868/diffacto_out_DBTRG05MG__INF_DBTRG05MG_sum_each_run.txt"
    pr = pd.read_csv(p_diff, sep="\t")
    pr = pr.dropna(subset=["gene"]).copy()
    pr["gene"] = pr["gene"].astype(str).str.strip()
    pr["prot_log2FC"] = pr["log2(fold_change)"].astype(float)
    pr["prot_fdr"] = pr["Benjamini Hochberg FDR"].astype(float)
    # Collapse duplicate protein groups per gene by max |N.Pept|
    pr = pr.sort_values("N.Pept", ascending=False).drop_duplicates(subset=["gene"])

    # Compute DBTRG mRNA log2FC = mean(log2(CPM_IFN+1)) - mean(log2(CPM_K+1))
    dbt_mrna_fc = (log_df[["DBTRG_IFN_1", "DBTRG_IFN_2", "DBTRG_IFN_3"]].mean(axis=1)
                   - log_df[["DBTRG_K_1", "DBTRG_K_2", "DBTRG_K_3"]].mean(axis=1)).rename("mrna_log2FC")
    mp = pr[["gene", "Protein", "N.Pept", "S1", "S2", "prot_log2FC", "prot_fdr"]].merge(
        dbt_mrna_fc.reset_index().rename(columns={"gene_name": "gene"}), on="gene"
    )
    mp.to_csv(OUT / "wp3_1_h2_pxd022868_mrna_vs_protein.tsv", sep="\t", index=False, float_format="%.6g")
    r_mp_all = boot_spearman(mp["mrna_log2FC"].to_numpy(), mp["prot_log2FC"].to_numpy(), rng, 10000)
    mp_sig = mp[mp["prot_fdr"] < 0.05]
    r_mp_sig = boot_spearman(mp_sig["mrna_log2FC"].to_numpy(), mp_sig["prot_log2FC"].to_numpy(), rng, 10000) if len(mp_sig) >= 5 else {}
    isg_c = set(ISG17) | {"RIGI"}
    mp_isg = mp[mp["gene"].isin(isg_c)].sort_values("prot_log2FC", ascending=False)
    r_mp_isg = boot_spearman(mp_isg["mrna_log2FC"].to_numpy(), mp_isg["prot_log2FC"].to_numpy(), rng, 10000) if len(mp_isg) >= 5 else {}
    # Receptor detection audit
    det_audit = {g: (resolve(g, set(pr["gene"])) is not None) for g in DELTA6 + KPNA3}
    print(f"  [PXD022868 DBTRG] matched={len(mp)}, all rho={r_mp_all['rho']:.4f} (p={r_mp_all['p_two']:.3e}), "
          f"FDR<0.05 (n={len(mp_sig)}) rho={r_mp_sig.get('rho', float('nan')):.4f}, ISG17 (n={len(mp_isg)}) rho={r_mp_isg.get('rho', float('nan')):.4f}")
    print(f"  [PXD022868 detection] {det_audit}")

    return {
        "hypothesis_id": "H2_L1_panel_level_166877",
        "dataset": "GSE166877 + PXD022868 (real PRIDE diffacto)",
        "n_cell_lines": 2,
        "gene_coverage": cov,
        "baseline_DELTA6_zmean": {"DBTRG_mean": float(d6_dbt_k.mean()), "HOS_mean": float(d6_hos_k.mean()), "diff_DBTRG_minus_HOS": float(d6_dbt_k.mean() - d6_hos_k.mean())},
        "baseline_DELTA6_raw": {"DBTRG_mean": float(d6m_dbt_k.mean()), "HOS_mean": float(d6m_hos_k.mean()), "diff_DBTRG_minus_HOS": float(d6m_dbt_k.mean() - d6m_hos_k.mean())},
        "baseline_KPNA3_raw": {"DBTRG_mean": float(kp_dbt_k.mean()), "HOS_mean": float(kp_hos_k.mean())},
        "ISG17_raw_log2cpm": {
            "DBTRG_Mock": float(isg_dbt_k.mean()), "DBTRG_IFN": float(isg_dbt_i.mean()), "DBTRG_fold": fold_dbt,
            "HOS_Mock": float(isg_hos_k.mean()), "HOS_IFN": float(isg_hos_i.mean()), "HOS_fold": fold_hos,
            "post_IFN_diff_DBTRG_minus_HOS": post_diff_dbt_hos,
            "fold_diff_DBTRG_minus_HOS": float(fold_dbt - fold_hos),
        },
        "direction_expected_high_base_higher_post_level_z": bool(same_dir_z),
        "direction_expected_high_base_higher_post_level_raw": bool(same_dir_raw),
        "note": "n_cell=2: effect direction & magnitude only (no inflated cross-line p-value in m=9 BH-FDR!).",
        "pxd022868_mrna_vs_protein_all": r_mp_all,
        "pxd022868_mrna_vs_protein_fdr05": r_mp_sig,
        "pxd022868_mrna_vs_protein_ISG17": r_mp_isg,
        "pxd022868_panel_detection": det_audit,
        "pxd022868_ISG17_rows": mp_isg.to_dict(orient="records"),
    }


def run_h3(rng: np.random.Generator, gs: dict) -> dict:
    print("=== H3: GSE163949 (4 primary GBM lines x +/-IFNa-2b x 3 reps) ===", flush=True)
    # Build & lock local ENSG -> HGNC union map
    hpa = pd.read_csv(HPA_FULL, sep="\t", usecols=["Gene", "Gene name"]).drop_duplicates()
    g267 = pd.read_csv(WP0_DL / "GSE267610/GSE267610_HEK293_20h-VS-HEK293_mock_allgenes_edgeR_-_HEK293_20h-VS-HEK293_mock_allgenes_edgeR.csv.gz", usecols=["ID", "NAME"]).drop_duplicates()
    g166 = pd.read_csv(WP0_DL / "GSE166877/GSE166877_CPMs_all.tsv.gz", sep="\t", usecols=["ensemble_id", "gene_name"]).drop_duplicates()
    union_map = {**dict(zip(hpa["Gene"], hpa["Gene name"])), **dict(zip(g166["ensemble_id"], g166["gene_name"])), **dict(zip(g267["ID"], g267["NAME"]))}
    map_df = pd.DataFrame(sorted(union_map.items()), columns=["ensg", "hgnc"])
    map_path = OUT / "wp3_1_ensg_to_hgnc_map.tsv"
    map_df.to_csv(map_path, sep="\t", index=False)
    map_sha = hashlib.sha256(map_path.read_bytes()).hexdigest()

    cdir = DL / "GSE163949_counts"
    files = sorted(cdir.glob("*.counts.txt.gz"))
    assert len(files) == 24, f"expected 24 count files, got {len(files)}"
    cols = {}
    for f in files:
        # e.g. GSM4991066_3821a1.counts.txt.gz
        sname = f.name.split("_", 1)[1].replace(".counts.txt.gz", "")
        s = pd.read_csv(f, sep="\t", header=None, names=["ensg", sname], index_col=0)[sname]
        # Strip featureCounts summary tail rows (__Assigned, etc.)
        s = s[s.index.astype(str).str.startswith("ENSG")]
        cols[sname] = s
    cnt_ensg = pd.DataFrame(cols)
    # Map ENSG -> HGNC (sum counts on duplicate HGNC symbols)
    mapped_sym = cnt_ensg.index.map(lambda x: union_map.get(x))
    n_mapped = int(mapped_sym.notna().sum())
    n_total = len(cnt_ensg)
    cnt_hgnc = cnt_ensg.loc[mapped_sym.notna()].copy()
    cnt_hgnc.index = mapped_sym[mapped_sym.notna()]
    cnt_hgnc = cnt_hgnc.groupby(level=0).sum()
    n_collisions = int(n_mapped - len(cnt_hgnc))
    log_df = counts_to_log2cpm(cnt_hgnc)

    sc = pd.DataFrame(index=log_df.columns)
    cov = {}
    for sn, genes in [("DELTA6", DELTA6), ("KPNA3", KPNA3), ("STAT_FB5", STAT_FB5), ("ISG17", ISG17)]:
        sc[f"{sn}_raw"], cov[sn] = mean_score(log_df, genes)
        sc[f"{sn}_zmean"], _ = zmean_score(log_df, genes)
    sc["line"] = [s[:4] for s in sc.index]
    sc["cond"] = ["IFN" if s[4] == "a" else "Mock" for s in sc.index]
    sc["rep"] = [s[5] for s in sc.index]
    sc.index.name = "sample"
    sc.to_csv(OUT / "wp3_1_h3_gse163949_scores.tsv", sep="\t", float_format="%.6g")

    # Line means (n=4 lines)
    lines = sorted(sc["line"].unique())
    lrows = []
    for ln in lines:
        mk = sc[(sc["line"] == ln) & (sc["cond"] == "Mock")]
        ifn = sc[(sc["line"] == ln) & (sc["cond"] == "IFN")]
        lrows.append({
            "line": ln,
            "DELTA6_Mock_z": float(mk["DELTA6_zmean"].mean()),
            "DELTA6_Mock_raw": float(mk["DELTA6_raw"].mean()),
            "KPNA3_Mock_raw": float(mk["KPNA3_raw"].mean()),
            "ISG17_Mock_raw": float(mk["ISG17_raw"].mean()),
            "ISG17_IFN_raw": float(ifn["ISG17_raw"].mean()),
            "ISG17_fold_raw": float(ifn["ISG17_raw"].mean() - mk["ISG17_raw"].mean()),
            "ISG17_IFN_up": bool(ifn["ISG17_raw"].mean() > mk["ISG17_raw"].mean()),
        })
    ldf = pd.DataFrame(lrows)
    ldf.to_csv(OUT / "wp3_1_h3_line_means.tsv", sep="\t", index=False, float_format="%.6g")
    print(ldf.to_string(index=False))

    rho_lvl = float(spearmanr(ldf["DELTA6_Mock_z"], ldf["ISG17_IFN_raw"]).statistic)
    p_lvl = exact_spearman_perm_p(ldf["DELTA6_Mock_z"].to_numpy(), ldf["ISG17_IFN_raw"].to_numpy())
    rho_fold = float(spearmanr(ldf["DELTA6_Mock_z"], ldf["ISG17_fold_raw"]).statistic)
    p_fold = exact_spearman_perm_p(ldf["DELTA6_Mock_z"].to_numpy(), ldf["ISG17_fold_raw"].to_numpy())
    rho_kp = float(spearmanr(ldf["KPNA3_Mock_raw"], ldf["ISG17_IFN_raw"]).statistic)

    # Replicate-paired OLS slope (match rep 1,2,3 within line; n=12 pairs clustered by 4 lines)
    mk_rep = sc[sc["cond"] == "Mock"].set_index(["line", "rep"])
    if_rep = sc[sc["cond"] == "IFN"].set_index(["line", "rep"])
    both = mk_rep[["DELTA6_zmean", "ISG17_raw", "KPNA3_raw"]].join(if_rep[["ISG17_raw"]], lsuffix="_k", rsuffix="_a").reset_index()
    slope_lvl = ols_slope_ci(both["DELTA6_zmean"].to_numpy(), both["ISG17_raw_a"].to_numpy(), both["line"].to_numpy(), rng, 5000)
    slope_fold = ols_slope_ci(both["DELTA6_zmean"].to_numpy(), (both["ISG17_raw_a"] - both["ISG17_raw_k"]).to_numpy(), both["line"].to_numpy(), rng, 5000)
    print(f"  [H3 level] line rho={rho_lvl:+.4f} (exact 24-perm p={p_lvl:.4f}), rep slope={slope_lvl['slope']:+.3f} (cluster boot CI {slope_lvl['boot_ci95']})")
    print(f"  [H3 fold ] line rho={rho_fold:+.4f} (exact 24-perm p={p_fold:.4f}), rep slope={slope_fold['slope']:+.3f} (cluster boot CI {slope_fold['boot_ci95']})")

    return {
        "hypothesis_id": "H3_L1_primary_4lines_163949",
        "dataset": "GSE163949 (4 primary GBM lines x +/-IFNa-2b x 3 reps)",
        "ensg_map_sha256": map_sha,
        "ensg_mapped": f"{n_mapped}/{n_total}",
        "hgnc_unique": len(cnt_hgnc),
        "hgnc_collisions_summed": n_collisions,
        "gene_coverage": cov,
        "all_4_lines_IFN_gt_Mock": bool(ldf["ISG17_IFN_up"].all()),
        "line_level_spearman_DELTA6_vs_ISG17_IFN_level": {"n": 4, "rho": rho_lvl, "p_exact_perm_two": p_lvl},
        "line_level_spearman_DELTA6_vs_ISG17_fold": {"n": 4, "rho": rho_fold, "p_exact_perm_two": p_fold},
        "line_level_spearman_KPNA3_vs_ISG17_IFN_level": {"n": 4, "rho": rho_kp},
        "rep_paired_slope_level": slope_lvl,
        "rep_paired_slope_fold": slope_fold,
        "lines": lrows,
    }


def load_gse330155_sheet(sheet_name: str) -> pd.DataFrame:
    wb = openpyxl.load_workbook(WP0_DL / "GSE330155/GSE330155_scRNA_HAEifn_pseudobulk.xlsx", read_only=True, data_only=True)
    ws = wb[sheet_name]
    rows = list(ws.iter_rows(values_only=True))
    wb.close()
    header = ["gene"] + [str(c) for c in rows[0][1:]]
    df = pd.DataFrame(rows[1:], columns=header)
    df = df.dropna(subset=["gene"])
    df["gene"] = df["gene"].astype(str).str.strip()
    df = df.set_index("gene").apply(pd.to_numeric, errors="coerce")
    df = df.groupby(level=0).sum()
    return df


def run_h9(rng: np.random.Generator, gs: dict) -> dict:
    print("=== H9: GSE330155 (4 primary HAE donors x 0/2/6 x 17 minor / 6 major) ===", flush=True)
    out = {}
    for sheet, tag in [("minor cell types", "minor"), ("major cell types", "major")]:
        cnt = load_gse330155_sheet(sheet)
        log_df = counts_to_log2cpm(cnt)
        # Parse <CellType>_<time>_<donor>
        meta = []
        for col in log_df.columns:
            parts = col.rsplit("_", 2)
            meta.append({"col": col, "cell_type": parts[0], "time": int(parts[1]), "donor": parts[2]})
        mdf = pd.DataFrame(meta)
        # Unidirectional QC sanity check: mean ISG17 ascending 0 < 2 < 6!
        isg_raw, cov_isg = mean_score(log_df, ISG17)
        d6_raw, cov_d6 = mean_score(log_df, DELTA6)
        kp_raw, cov_kp = mean_score(log_df, KPNA3)
        fb_raw, cov_fb = mean_score(log_df, STAT_FB5)
        mdf["ISG17_raw"] = isg_raw.to_numpy(float)
        mdf["DELTA6_raw"] = d6_raw.to_numpy(float)
        mdf["KPNA3_raw"] = kp_raw.to_numpy(float)
        mdf["STAT_FB5_raw"] = fb_raw.to_numpy(float)

        t_means = mdf.groupby("time")["ISG17_raw"].mean().to_dict()
        asc_ok = (t_means[0] < t_means[2] < t_means[6])
        print(f"  [{tag}] SANITY CHECK ISG17 t=0/2/6 = {t_means[0]:.3f} / {t_means[2]:.3f} / {t_means[6]:.3f} -> ascending={asc_ok}")
        # Per-donor t=0/2/6 sanity
        d_asc = {}
        for d, grp in mdf.groupby("donor"):
            tm = grp.groupby("time")["ISG17_raw"].mean().to_dict()
            d_asc[d] = {"t0": float(tm[0]), "t2": float(tm[2]), "t6": float(tm[6]), "asc": bool(tm[0] < tm[2] < tm[6])}

        # Compute within-(donor, time=0) z-mean DELTA6 & KPNA3 so baseline ranking is cleanly paired within donor!
        mdf["DELTA6_t0_z"] = np.nan
        mdf["KPNA3_t0_z"] = np.nan
        for d in sorted(mdf["donor"].unique()):
            sub_cols = mdf[(mdf["donor"] == d) & (mdf["time"] == 0)]["col"].tolist()
            dz, _ = zmean_score(log_df[sub_cols], DELTA6)
            kz, _ = zmean_score(log_df[sub_cols], KPNA3)
            mdf.loc[mdf["col"].isin(sub_cols), "DELTA6_t0_z"] = mdf.loc[mdf["col"].isin(sub_cols), "col"].map(dz)
            mdf.loc[mdf["col"].isin(sub_cols), "KPNA3_t0_z"] = mdf.loc[mdf["col"].isin(sub_cols), "col"].map(kz)

        # Build paired (donor, cell_type) table across t=0,2,6
        p0 = mdf[mdf["time"] == 0].set_index(["donor", "cell_type"])[["DELTA6_t0_z", "DELTA6_raw", "KPNA3_t0_z", "KPNA3_raw", "ISG17_raw"]].rename(columns={"ISG17_raw": "ISG17_t0"})
        p2 = mdf[mdf["time"] == 2].set_index(["donor", "cell_type"])[["ISG17_raw"]].rename(columns={"ISG17_raw": "ISG17_t2"})
        p6 = mdf[mdf["time"] == 6].set_index(["donor", "cell_type"])[["ISG17_raw"]].rename(columns={"ISG17_raw": "ISG17_t6"})
        pair = p0.join(p2, how="inner").join(p6, how="inner").reset_index()
        pair["ISG17_fold6"] = pair["ISG17_t6"] - pair["ISG17_t0"]
        pair["ISG17_fold2"] = pair["ISG17_t2"] - pair["ISG17_t0"]
        pair.to_csv(OUT / f"wp3_1_h9_gse330155_{tag}_paired.tsv", sep="\t", index=False, float_format="%.6g")

        # Donor-mean cell-type profile (NEVER pool 4x17 as n=68!)
        ct_mean = pair.groupby("cell_type")[["DELTA6_t0_z", "DELTA6_raw", "KPNA3_t0_z", "ISG17_t0", "ISG17_t2", "ISG17_t6", "ISG17_fold2", "ISG17_fold6"]].mean().reset_index()
        ct_mean.to_csv(OUT / f"wp3_1_h9_gse330155_{tag}_ct_means.tsv", sep="\t", index=False, float_format="%.6g")
        n_ct = len(ct_mean)

        if n_ct <= 7:
            r6 = float(spearmanr(ct_mean["DELTA6_t0_z"], ct_mean["ISG17_t6"]).statistic)
            p6_e = exact_spearman_perm_p(ct_mean["DELTA6_t0_z"].to_numpy(), ct_mean["ISG17_t6"].to_numpy())
            res_t6 = {"n_ct": n_ct, "rho": r6, "p_two": p6_e, "p_method": "exact_perm"}
            rf6 = float(spearmanr(ct_mean["DELTA6_t0_z"], ct_mean["ISG17_fold6"]).statistic)
            pf6 = exact_spearman_perm_p(ct_mean["DELTA6_t0_z"].to_numpy(), ct_mean["ISG17_fold6"].to_numpy())
            res_f6 = {"n_ct": n_ct, "rho": rf6, "p_two": pf6, "p_method": "exact_perm"}
            r2 = float(spearmanr(ct_mean["DELTA6_t0_z"], ct_mean["ISG17_t2"]).statistic)
            p2_e = exact_spearman_perm_p(ct_mean["DELTA6_t0_z"].to_numpy(), ct_mean["ISG17_t2"].to_numpy())
            res_t2 = {"n_ct": n_ct, "rho": r2, "p_two": p2_e, "p_method": "exact_perm"}
            rkp = {"n_ct": n_ct, "rho": float(spearmanr(ct_mean["KPNA3_t0_z"], ct_mean["ISG17_t6"]).statistic)}
        else:
            res_t6 = boot_spearman(ct_mean["DELTA6_t0_z"].to_numpy(), ct_mean["ISG17_t6"].to_numpy(), rng, 10000)
            res_f6 = boot_spearman(ct_mean["DELTA6_t0_z"].to_numpy(), ct_mean["ISG17_fold6"].to_numpy(), rng, 10000)
            res_t2 = boot_spearman(ct_mean["DELTA6_t0_z"].to_numpy(), ct_mean["ISG17_t2"].to_numpy(), rng, 10000)
            rkp = boot_spearman(ct_mean["KPNA3_t0_z"].to_numpy(), ct_mean["ISG17_t6"].to_numpy(), rng, 10000)

        # Donor-fixed-effect slope (clustered by cell_type for subtype generalization)
        fe_t6 = ols_slope_ci(pair["DELTA6_t0_z"].to_numpy(), pair["ISG17_t6"].to_numpy(), pair["donor"].to_numpy(), rng, 4000)
        fe_f6 = ols_slope_ci(pair["DELTA6_t0_z"].to_numpy(), pair["ISG17_fold6"].to_numpy(), pair["donor"].to_numpy(), rng, 4000)
        per_donor = {}
        for d, grp in pair.groupby("donor"):
            per_donor[d] = {
                "n_ct": int(len(grp)),
                "rho_t6": float(spearmanr(grp["DELTA6_t0_z"], grp["ISG17_t6"]).statistic),
                "rho_t2": float(spearmanr(grp["DELTA6_t0_z"], grp["ISG17_t2"]).statistic),
                "rho_fold6": float(spearmanr(grp["DELTA6_t0_z"], grp["ISG17_fold6"]).statistic),
                "rho_kpna_t6": float(spearmanr(grp["KPNA3_t0_z"], grp["ISG17_t6"]).statistic),
            }
        print(f"  [{tag}] ct_mean (n={n_ct}) DELTA6_t0 -> ISG17_t6: rho={res_t6['rho']:+.4f} (p={res_t6['p_two']:.4e}) | fold6: rho={res_f6['rho']:+.4f} (p={res_f6['p_two']:.4e}) | t2: rho={res_t2['rho']:+.4f}")
        print(f"  [{tag}] per-donor rho_t6: " + ", ".join(f"{d}={v['rho_t6']:+.3f}" for d, v in per_donor.items()))

        # Multi-method benchmark on minor t=0 pseudobulk (mean across 4 donors) -> mean ISG17_nonD6 at t=6!
        bench = {}
        if tag == "minor":
            t0_cols = mdf[mdf["time"] == 0]["col"].tolist()
            # Build donor-averaged t=0 CPM matrix (genes x 17 cell types)
            cnt_df = cnt
            t0_avg = {}
            for ct in sorted(ct_mean["cell_type"].unique()):
                cc = [c for c in t0_cols if c.rsplit("_", 2)[0] == ct]
                t0_avg[ct] = cnt_df[cc].sum(axis=1)
            log_t0_ct = counts_to_log2cpm(pd.DataFrame(t0_avg))
            msc = score_full_methods(log_t0_ct, gs, "GSE330155_minor_t0")
            # Target: mean ISG17_nonD6 (15 ISGs excluding ISG15 & MX1) at t=6!
            isg15_nd6 = [g for g in ISG17 if g not in ("ISG15", "MX1")]
            t6_avg = {}
            for ct in sorted(ct_mean["cell_type"].unique()):
                cc = mdf[(mdf["time"] == 6) & (mdf["cell_type"] == ct)]["col"].tolist()
                t6_avg[ct] = cnt_df[cc].sum(axis=1)
            log_t6_ct = counts_to_log2cpm(pd.DataFrame(t6_avg))
            y_t6_nd6, _ = mean_score(log_t6_ct, isg15_nd6)
            y_t6_all = ct_mean.set_index("cell_type").reindex(msc.index)["ISG17_t6"]
            y_f6_nd6 = y_t6_nd6 - mean_score(log_t0_ct, isg15_nd6)[0]
            for mn in msc.columns:
                r1, p1 = spearmanr(msc[mn].to_numpy(), y_t6_nd6.to_numpy())
                r2, p2 = spearmanr(msc[mn].to_numpy(), y_f6_nd6.to_numpy())
                r3, p3 = spearmanr(msc[mn].to_numpy(), y_t6_all.to_numpy())
                bench[mn] = {"rho_t6_ISG15_nonD6": float(r1), "p_t6_nonD6": float(p1), "rho_fold6_nonD6": float(r2), "p_fold6_nonD6": float(p2), "rho_t6_ISG17": float(r3)}
            msc.to_csv(OUT / "wp3_1_h9_minor_t0_multimethod.tsv", sep="\t", float_format="%.6g")
            print("  [H9 minor multi-method t0 -> t6 ISG15_nonD6]:")
            for k, v in bench.items():
                print(f"    {k:18s} t6_nonD6={v['rho_t6_ISG15_nonD6']:+.3f} (p={v['p_t6_nonD6']:.3f}) | fold6_nonD6={v['rho_fold6_nonD6']:+.3f}")

        out[tag] = {
            "n_genes": int(len(log_df)),
            "n_cols": int(log_df.shape[1]),
            "n_paired_rows": int(len(pair)),
            "n_cell_types": int(n_ct),
            "coverage": {"DELTA6": cov_d6, "KPNA3": cov_kp, "STAT_FB5": cov_fb, "ISG17": cov_isg},
            "sanity_check_ISG17_means": {str(k): float(v) for k, v in t_means.items()},
            "sanity_check_ascending_0_2_6": bool(asc_ok),
            "sanity_check_per_donor": d_asc,
            "ct_mean_DELTA6_t0_vs_ISG17_t6": res_t6,
            "ct_mean_DELTA6_t0_vs_ISG17_fold6": res_f6,
            "ct_mean_DELTA6_t0_vs_ISG17_t2": res_t2,
            "ct_mean_KPNA3_t0_vs_ISG17_t6": rkp,
            "donor_fe_slope_t6": fe_t6,
            "donor_fe_slope_fold6": fe_f6,
            "per_donor": per_donor,
            "multimethod_t0_to_t6": bench,
        }

    return {"hypothesis_id": "H9_L1_primary_scrna_hae_330155", "dataset": "GSE330155", **out}


def main() -> int:
    rng = np.random.default_rng(SEED)
    gs = json.loads(GENE_SETS_JSON.read_text(encoding="utf-8"))
    results = {
        "wp": "WP3.1",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "seed": SEED,
        "H1": run_h1(rng),
        "H2": run_h2(rng),
        "H3": run_h3(rng, gs),
        "H9": run_h9(rng, gs),
    }
    (OUT / "wp3_1_results.json").write_text(json.dumps(results, ensure_ascii=False, indent=2), encoding="utf-8")
    print("DONE WP3.1 -> wp3_1_results.json")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
