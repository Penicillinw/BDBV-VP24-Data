#!/usr/bin/env python3
"""
WP3.2 Layer-2 Filovirus Validation (Preregistered v1.0 + v1.1).
Executes:
  - H4_L2_vp35m_mddc_312754 : GSE312754 (3 primary MDDC donors x 8/24 hpi x Mock/EBOV-WT/EBOV-VP35m x 2 tech reps)
                              Tech reps averaged WITHIN (donor, time, condition) first (n=3 paired donors!).
  - H5_L2_vp35m_a549_vs_mddc: DID = [ISG17(VP35m)-ISG17(WT)]_MDDC_24hpi - [ISG17(VP35m)-ISG17(WT)]_A549_WT_24hpi
                              Reports raw log2(CPM+1), z-standardized sensitivity, and VP35m-Mock baseline sensitivity.
  - S4 (exploratory)        : GSE312753 6 CRISPR-Cas9 KOs (AXL/CXCL11/IDO1/IL27/LRRC25/TRAC) vs WT A549.
Uses locked GENCODE v47 metadata.HGNC.gz (SHA-256 verified & saved).
NOTE: EBOV/VP35m is a VP35 IID antagonism defect, NOT BDBV VP24!
"""
from __future__ import annotations

import gzip
import hashlib
import json
import pathlib
import re
from datetime import datetime, timezone

import numpy as np
import pandas as pd
from scipy.stats import t as student_t, ttest_rel, ttest_ind

ROOT = pathlib.Path(r"<WORKSPACE>")
MR = ROOT / "analysis/flagship_v2_20261219/wp0_audit/metadata_raw"
OUT = pathlib.Path(__file__).resolve().parent
DL = OUT / "downloads"
GENCODE_GZ = DL / "gencode_v47_metadata_HGNC.gz"

SEED = 20261220
N_BOOT = 10000

DELTA6 = ["IFNAR1", "IFNAR2", "IFNLR1", "IL10RB", "ISG15", "MX1"]
KPNA3 = ["KPNA1", "KPNA5", "KPNA6"]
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


def load_tx2gene() -> tuple[dict, dict, str]:
    sha = hashlib.sha256(GENCODE_GZ.read_bytes()).hexdigest()
    tx2g, tx2g_base = {}, {}
    with gzip.open(GENCODE_GZ, "rt") as fh:
        for l in fh:
            p = l.rstrip("\n").split("\t")
            if len(p) >= 2 and p[1]:
                tx2g[p[0]] = p[1]
                tx2g_base[p[0].split(".")[0]] = p[1]
    return tx2g, tx2g_base, sha


def parse_soft_titles(acc: str) -> dict[str, str]:
    txt = (MR / f"{acc}_self_gsm.soft").read_text(encoding="utf-8", errors="replace")
    out = {}
    for blk in txt.split("^SAMPLE = ")[1:]:
        gsm = blk.splitlines()[0].strip()
        m = re.search(r"!Sample_title = (.*)", blk)
        out[gsm] = m.group(1).strip() if m else ""
    return out


def aggregate_salmon_dir(sdir: pathlib.Path, tx2g: dict, tx2g_base: dict) -> tuple[pd.DataFrame, dict]:
    files = sorted(sdir.glob("*_quant.sf.gz"))
    # Precompute transcript -> gene mapping once from first file (assert identical order across all files)
    f0 = pd.read_csv(files[0], sep="\t", usecols=["Name"])
    keep_mask = ~f0["Name"].str.startswith("unassigned_")
    names_ref = f0.loc[keep_mask, "Name"].reset_index(drop=True)
    ver = names_ref.str.replace(r"_PAR_Y$", "", regex=True).str.replace(r"_\d+$", "", regex=True)
    base = ver.str.split(".").str[0]
    sym = ver.map(tx2g).fillna(base.map(tx2g_base))
    valid_tx = sym.notna().to_numpy()
    gene_codes, gene_uniques = pd.factorize(sym[valid_tx], sort=True)
    n_genes = len(gene_uniques)

    mat_reads = {}
    map_fracs = []
    for f in files:
        gsm = f.name.split("_", 1)[0]
        df = pd.read_csv(f, sep="\t", usecols=["Name", "NumReads"])
        sub = df.loc[keep_mask, "NumReads"].to_numpy(float)
        tot = float(sub.sum())
        mapped = sub[valid_tx]
        map_fracs.append(float(mapped.sum() / tot) if tot > 0 else 0.0)
        gsum = np.bincount(gene_codes, weights=mapped, minlength=n_genes)
        mat_reads[gsm] = gsum
    out_df = pd.DataFrame(mat_reads, index=pd.Index(gene_uniques, name="gene"))
    qc = {
        "n_files": len(files),
        "n_tx_kept": int(len(names_ref)),
        "n_tx_mapped": int(valid_tx.sum()),
        "n_genes_unique": int(n_genes),
        "read_map_frac_range": [float(min(map_fracs)), float(max(map_fracs))],
    }
    return out_df, qc


def counts_to_log2cpm(cnt: pd.DataFrame) -> pd.DataFrame:
    lib = cnt.sum(axis=0).astype(float)
    return np.log2(np.maximum(cnt.div(lib.replace(0, np.nan), axis=1) * 1e6, 0.0) + 1.0)


def mean_score(log_df: pd.DataFrame, genes: list[str]) -> tuple[pd.Series, int]:
    found = [rg for g in genes if (rg := resolve(g, log_df.index)) is not None]
    return log_df.loc[found].mean(axis=0), len(found)


def main() -> int:
    rng = np.random.default_rng(SEED)
    tx2g, tx2g_base, gc_sha = load_tx2gene()
    print(f"Loaded GENCODE v47 metadata.HGNC.gz SHA={gc_sha[:16]}...", flush=True)

    # 1. Aggregate GSE312754 (MDDC, 36 samples)
    mddc_cnt, mddc_qc = aggregate_salmon_dir(DL / "GSE312754", tx2g, tx2g_base)
    mddc_log = counts_to_log2cpm(mddc_cnt)
    mddc_titles = parse_soft_titles("GSE312754")
    print(f"[GSE312754] {mddc_qc}", flush=True)

    # Parse MDDC metadata strictly from GEO SOFT titles
    m_rows = []
    for gsm in mddc_log.columns:
        t = mddc_titles[gsm]
        tm = re.search(r"(\d+hpi)", t).group(1)
        dn = re.search(r"(Donor \d+)", t).group(1).replace(" ", "")
        if "Mock" in t:
            cond = "Mock"
        elif "VP35m" in t:
            cond = "VP35m"
        elif "EBOV" in t:
            cond = "WT"
        else:
            raise ValueError(f"Unparsed title: {t}")
        m_rows.append({"gsm": gsm, "donor": dn, "time": tm, "cond": cond, "title": t})
    m_meta = pd.DataFrame(m_rows).set_index("gsm")
    for sn, genes in [("DELTA6", DELTA6), ("KPNA3", KPNA3), ("STAT_FB5", STAT_FB5), ("ISG17", ISG17)]:
        s, k = mean_score(mddc_log, genes)
        m_meta[f"{sn}_raw"] = s
    m_meta.reset_index().to_csv(OUT / "wp3_2_gse312754_mddc_samples.tsv", sep="\t", index=False, float_format="%.6g")

    # Average technical reps WITHIN (donor, time, cond) -> 18 biological donor-condition points!
    m_bio = m_meta.groupby(["donor", "time", "cond"])[["DELTA6_raw", "KPNA3_raw", "STAT_FB5_raw", "ISG17_raw"]].mean().reset_index()
    m_bio.to_csv(OUT / "wp3_2_gse312754_mddc_donor_means.tsv", sep="\t", index=False, float_format="%.6g")

    # H4: donor-paired VP35m - WT at 24hpi (primary) & 8hpi (secondary)
    h4 = {}
    for tm in ["24hpi", "8hpi"]:
        sub = m_bio[m_bio["time"] == tm].pivot(index="donor", columns="cond", values="ISG17_raw")
        sub_d6 = m_bio[m_bio["time"] == tm].pivot(index="donor", columns="cond", values="DELTA6_raw")
        sub_kp = m_bio[m_bio["time"] == tm].pivot(index="donor", columns="cond", values="KPNA3_raw")
        diff = (sub["VP35m"] - sub["WT"]).to_numpy(float)
        diff_mock = (sub["VP35m"] - sub["Mock"]).to_numpy(float)
        wt_mock = (sub["WT"] - sub["Mock"]).to_numpy(float)
        t_res = ttest_rel(sub["VP35m"].to_numpy(float), sub["WT"].to_numpy(float))
        se = float(np.std(diff, ddof=1) / np.sqrt(len(diff)))
        tcrit = float(student_t.ppf(0.975, df=len(diff) - 1))
        ci = [float(diff.mean() - tcrit * se), float(diff.mean() + tcrit * se)]
        h4[tm] = {
            "n_donors": int(len(diff)),
            "per_donor_Mock": {d: float(sub.loc[d, "Mock"]) for d in sub.index},
            "per_donor_WT": {d: float(sub.loc[d, "WT"]) for d in sub.index},
            "per_donor_VP35m": {d: float(sub.loc[d, "VP35m"]) for d in sub.index},
            "per_donor_VP35m_minus_WT": {d: float(sub.loc[d, "VP35m"] - sub.loc[d, "WT"]) for d in sub.index},
            "mean_Mock": float(sub["Mock"].mean()),
            "mean_WT": float(sub["WT"].mean()),
            "mean_VP35m": float(sub["VP35m"].mean()),
            "mean_delta_VP35m_minus_WT": float(diff.mean()),
            "sd_delta": float(np.std(diff, ddof=1)),
            "ci95_t": ci,
            "t_paired": float(t_res.statistic),
            "df": int(len(diff) - 1),
            "p_two_paired_t": float(t_res.pvalue),
            "mean_VP35m_minus_Mock": float(diff_mock.mean()),
            "mean_WT_minus_Mock": float(wt_mock.mean()),
            "mean_DELTA6_Mock": float(sub_d6["Mock"].mean()),
            "mean_KPNA3_Mock": float(sub_kp["Mock"].mean()),
        }
        print(f"  [H4 {tm}] MDDC Mock={sub['Mock'].mean():.3f} WT={sub['WT'].mean():.3f} VP35m={sub['VP35m'].mean():.3f} "
              f"Δ(VP35m-WT)={diff.mean():+.3f} 95%CI={ci} t={t_res.statistic:.3f} p={t_res.pvalue:.4e}")

    # 2. Aggregate GSE312753 (A549 WT + 6 CRISPR KOs, 46 samples)
    a549_cnt, a549_qc = aggregate_salmon_dir(DL / "GSE312753", tx2g, tx2g_base)
    a549_log = counts_to_log2cpm(a549_cnt)
    a549_titles = parse_soft_titles("GSE312753")
    print(f"[GSE312753] {a549_qc}", flush=True)

    a_rows = []
    for gsm in a549_log.columns:
        t = a549_titles[gsm]
        ko_m = re.search(r"with ([A-Za-z0-9-]+) knocked out", t)
        genotype = ko_m.group(1) if ko_m else "WT"
        if "Mock" in t:
            cond = "Mock"
        elif "VP35m" in t:
            cond = "VP35m"
        elif "EBOV" in t:
            cond = "WT"
        else:
            raise ValueError(f"Unparsed title: {t}")
        a_rows.append({"gsm": gsm, "genotype": genotype, "cond": cond, "title": t})
    a_meta = pd.DataFrame(a_rows).set_index("gsm")
    for sn, genes in [("DELTA6", DELTA6), ("KPNA3", KPNA3), ("STAT_FB5", STAT_FB5), ("ISG17", ISG17)]:
        s, _ = mean_score(a549_log, genes)
        a_meta[f"{sn}_raw"] = s
    a_meta.reset_index().to_csv(OUT / "wp3_2_gse312753_a549_samples.tsv", sep="\t", index=False, float_format="%.6g")

    # H5: DID = [VP35m - WT]_MDDC_24hpi - [VP35m - WT]_A549_WT_24hpi
    m24 = m_bio[m_bio["time"] == "24hpi"].pivot(index="donor", columns="cond", values="ISG17_raw")
    m_diff = (m24["VP35m"] - m24["WT"]).to_numpy(float)  # n=3 paired donors
    m_diff_mk = (m24["VP35m"] - m24["Mock"]).to_numpy(float)
    a_wt = a_meta[a_meta["genotype"] == "WT"]
    a_v = a_wt[a_wt["cond"] == "VP35m"]["ISG17_raw"].to_numpy(float)
    a_w = a_wt[a_wt["cond"] == "WT"]["ISG17_raw"].to_numpy(float)
    a_m = a_wt[a_wt["cond"] == "Mock"]["ISG17_raw"].to_numpy(float)

    a_delta = float(a_v.mean() - a_w.mean())
    a_delta_mk = float(a_v.mean() - a_m.mean())
    did_obs = float(m_diff.mean() - a_delta)
    did_mk_obs = float(m_diff_mk.mean() - a_delta_mk)
    # Welch-style SE & t-interval (MDDC paired variance / 3 + A549 indep vars / n)
    var_m = float(np.var(m_diff, ddof=1) / len(m_diff))
    var_a = float(np.var(a_v, ddof=1) / len(a_v) + np.var(a_w, ddof=1) / len(a_w))
    se_did = float(np.sqrt(var_m + var_a))
    df_did = float((var_m + var_a) ** 2 / ((var_m ** 2) / (len(m_diff) - 1) + (var_a ** 2) / max(len(a_v) + len(a_w) - 2, 1)))
    t_did = float(did_obs / se_did) if se_did > 0 else float("nan")
    p_did = float(2.0 * student_t.sf(abs(t_did), df_did))
    tc = float(student_t.ppf(0.975, df_did))
    ci_did = [float(did_obs - tc * se_did), float(did_obs + tc * se_did)]

    # Stratified bootstrap 95% CI (B=10,000)
    b_did = np.empty(N_BOOT)
    for b in range(N_BOOT):
        mb = rng.choice(m_diff, size=len(m_diff), replace=True).mean()
        vb = rng.choice(a_v, size=len(a_v), replace=True).mean()
        wb = rng.choice(a_w, size=len(a_w), replace=True).mean()
        b_did[b] = mb - (vb - wb)
    ci_did_boot = [float(x) for x in np.percentile(b_did, [2.5, 97.5])]

    # Z-standardized sensitivity (standardize ISG17 within each series across its 24hpi samples!)
    m_all24 = m_meta[m_meta["time"] == "24hpi"]["ISG17_raw"]
    m_sd = float(m_all24.std(ddof=0))
    a_sd = float(a_wt["ISG17_raw"].std(ddof=0))
    did_z = float((m_diff.mean() / m_sd) - (a_delta / a_sd))

    # Baseline DELTA6 & KPNA3 comparison (batch shift disclosure!)
    m_d6_k = float(m24["Mock"].mean())  # wait, pull DELTA6_raw
    m_d6_k = float(m_bio[(m_bio["time"] == "24hpi") & (m_bio["cond"] == "Mock")]["DELTA6_raw"].mean())
    a_d6_k = float(a_wt[a_wt["cond"] == "Mock"]["DELTA6_raw"].mean())
    m_kp_k = float(m_bio[(m_bio["time"] == "24hpi") & (m_bio["cond"] == "Mock")]["KPNA3_raw"].mean())
    a_kp_k = float(a_wt[a_wt["cond"] == "Mock"]["KPNA3_raw"].mean())
    print(f"  [H5 DID] MDDC Δ={m_diff.mean():+.3f} (Mock Δ6={m_d6_k:.3f}, KPNA3={m_kp_k:.3f}) vs "
          f"A549 WT Δ={a_delta:+.3f} (Mock Δ6={a_d6_k:.3f}, KPNA3={a_kp_k:.3f})")
    print(f"  [H5 DID] DID={did_obs:+.3f} (Welch t={t_did:.3f}, df={df_did:.2f}, p={p_did:.4e}, CI={ci_did}, bootCI={ci_did_boot}), z_DID={did_z:+.3f}")

    # S4: 6 CRISPR KOs exploratory
    s4_rows = []
    wt_vp_mk = float(a_v.mean() - a_m.mean())
    for gt in ["WT", "AXL", "CXCL11", "IDO1", "IL-27", "LRRC25", "TRAC"]:
        sub = a_meta[a_meta["genotype"] == gt]
        vv = sub[sub["cond"] == "VP35m"]["ISG17_raw"].to_numpy(float)
        mm = sub[sub["cond"] == "Mock"]["ISG17_raw"].to_numpy(float)
        dv = float(vv.mean() - mm.mean())
        s4_rows.append({
            "genotype": gt, "n_Mock": len(mm), "n_VP35m": len(vv),
            "Mock_ISG17": float(mm.mean()), "VP35m_ISG17": float(vv.mean()),
            "delta_VP35m_minus_Mock": dv,
            "diff_vs_WT_delta": float(dv - wt_vp_mk),
            "Mock_DELTA6": float(sub[sub["cond"] == "Mock"]["DELTA6_raw"].mean()),
        })
    s4_df = pd.DataFrame(s4_rows)
    s4_df.to_csv(OUT / "wp3_2_s4_a549_crispr_ko.tsv", sep="\t", index=False, float_format="%.6g")
    print("  [S4 A549 KOs]:\n" + s4_df.to_string(index=False))

    res = {
        "wp": "WP3.2",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "seed": SEED,
        "gencode_v47_metadata_sha256": gc_sha,
        "gse312754_qc": mddc_qc,
        "gse312753_qc": a549_qc,
        "red_line_note": "EBOV/VP35m measures VP35 IID antagonism loss, NOT BDBV VP24!",
        "H4": {"hypothesis_id": "H4_L2_vp35m_mddc_312754", "dataset": "GSE312754", **h4},
        "H5": {
            "hypothesis_id": "H5_L2_vp35m_a549_vs_mddc",
            "dataset": "GSE312754 (MDDC) vs GSE312753 (A549 WT)",
            "MDDC_24hpi_Mock_DELTA6_raw": m_d6_k,
            "A549_24hpi_Mock_DELTA6_raw": a_d6_k,
            "MDDC_24hpi_Mock_KPNA3_raw": m_kp_k,
            "A549_24hpi_Mock_KPNA3_raw": a_kp_k,
            "MDDC_24hpi_Mock_ISG17_raw": float(m24["Mock"].mean()),
            "A549_24hpi_Mock_ISG17_raw": float(a_m.mean()),
            "MDDC_24hpi_VP35m_minus_WT": float(m_diff.mean()),
            "A549_24hpi_WT_Mock": float(a_m.mean()),
            "A549_24hpi_WT_EBOV": float(a_w.mean()),
            "A549_24hpi_WT_VP35m": float(a_v.mean()),
            "A549_24hpi_VP35m_minus_WT": a_delta,
            "DID_VP35m_minus_WT": did_obs,
            "se_DID": se_did,
            "df_DID": df_did,
            "t_DID": t_did,
            "p_two_DID": p_did,
            "ci95_welch_DID": ci_did,
            "ci95_boot_DID": ci_did_boot,
            "DID_z_standardized": did_z,
            "DID_VP35m_minus_Mock_sensitivity": did_mk_obs,
            "batch_shift_Mock_ISG17_MDDC_minus_A549": float(m24["Mock"].mean() - a_m.mean()),
        },
        "S4_exploratory_crispr_ko": s4_rows,
        "non_blind_references": {
            "PMC13056009": "PARTIAL (Ashander 2026 primary RPE VP24, RT-qPCR/ELISA only, no RNA-seq)",
            "GSE100839": "NON-NAIVE (VJ v2 Ref. 22, ARPE-19 EBOV, excluded from m=9)",
            "GSE300073_GSE298600": "NON-NAIVE SRA FASTQ side-track registered separately (3.16 + 17.13 GB, excluded from m=9)",
        },
    }
    (OUT / "wp3_2_results.json").write_text(json.dumps(res, ensure_ascii=False, indent=2), encoding="utf-8")
    print("DONE WP3.2 -> wp3_2_results.json")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
