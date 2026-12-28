#!/usr/bin/env python3
"""Dual-endpoint post-closure sensitivity view of the frozen m=9 family (v2, 2026-12-20).

Design (author decision 2026-12-20: conservative H1 primary sensitivity):
- Frozen table (`wp3_m9_confirmatory_master_table.tsv`) is NOT modified and stays authoritative.
- v1 closure table (`wp3_m9_confirmatory_master_table_closure_20261220.*`) is preserved untouched.
- This v2 sensitivity table reports BOTH H1 endpoints side by side inside the same m=9 family:
  1. Primary conservative sensitivity (`H1_ISG17`, n=14, rho=+0.5033, p=0.0665604):
     directly matches the preregistered ISG17 construct without large-n p-value inflation;
     gives q_BH(H1) = 0.09984 and keeps the m=9 pass count conservative at 5/9
     (H4-H8 q values unchanged relative to the frozen conservative table).
  2. Secondary full-proteome sensitivity (`H1_all_overlap`, n=7,860, rho=+0.0566, p=5.033e-07):
     gives q_BH(H1) = 4.53e-06 and 6/9 pass, co-reported transparently to show the weak
     proteome-wide rank transfer alongside strong FDR<0.05 (n=50, rho=+0.8782) concordance.

Outputs:
  wp3_m9_confirmatory_master_table_closure_v2_20261220.tsv
  wp3_m9_confirmatory_master_table_closure_v2_20261220.json
"""
from __future__ import annotations

import json
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests

ROOT = Path(r"<WORKSPACE>")
L3 = ROOT / "analysis/flagship_v2_20261219/wp3_multivirus_validation/layer3_crossvirus"
L1 = ROOT / "analysis/flagship_v2_20261219/wp3_multivirus_validation/layer1_ifn_multiomics"


def main() -> int:
    m9 = pd.read_csv(L3 / "wp3_m9_confirmatory_master_table.tsv", sep="\t")
    h1 = json.loads((L1 / "wp3_1_h1_mmc8_gate_results.json").read_text(encoding="utf-8"))
    st = h1["statistics"]

    p_isg = float(st["primary_20h_isg17"]["p_two"])
    rho_isg = float(st["primary_20h_isg17"]["rho"])
    n_isg = int(st["primary_20h_isg17"]["n"])

    p_full = float(st["primary_20h_all_overlap"]["p_two"])
    rho_full = float(st["primary_20h_all_overlap"]["rho"])
    ci_full = st["primary_20h_all_overlap"]["ci95"]
    n_full = int(st["primary_20h_all_overlap"]["n"])

    p_fdr05 = float(st["primary_20h_prot_FDR_lt005"]["p_two"])
    rho_fdr05 = float(st["primary_20h_prot_FDR_lt005"]["rho"])
    n_fdr05 = int(st["primary_20h_prot_FDR_lt005"]["n"])

    p_mfc1 = float(st["primary_20h_abs_mrna_fc_gt1"]["p_two"])
    rho_mfc1 = float(st["primary_20h_abs_mrna_fc_gt1"]["rho"])
    n_mfc1 = int(st["primary_20h_abs_mrna_fc_gt1"]["n"])

    m = m9.copy()
    h1mask = m["ID"] == "H1"
    assert int(h1mask.sum()) == 1

    m["p_two_sens_isg17"] = m["p_two"].astype(float)
    m.loc[h1mask, "p_two_sens_isg17"] = p_isg
    _, q_isg, _, _ = multipletests(m["p_two_sens_isg17"].fillna(1.0).to_numpy(float), method="fdr_bh")

    m["p_two_sens_all_overlap"] = m["p_two"].astype(float)
    m.loc[h1mask, "p_two_sens_all_overlap"] = p_full
    _, q_full, _, _ = multipletests(m["p_two_sens_all_overlap"].fillna(1.0).to_numpy(float), method="fdr_bh")

    m["q_BH_m9_sens_isg17_primary"] = q_isg
    m["delta_q_isg17_minus_frozen"] = m["q_BH_m9_sens_isg17_primary"] - m["q_BH_m9_conservative"]
    m["q_BH_m9_sens_all_overlap_secondary"] = q_full
    m["delta_q_all_overlap_minus_frozen"] = m["q_BH_m9_sens_all_overlap_secondary"] - m["q_BH_m9_conservative"]

    m["Outcome_frozen"] = m["Outcome"]
    m["Outcome_sens_isg17_primary"] = m["Outcome"]
    m["Outcome_sens_all_overlap_secondary"] = m["Outcome"]
    m.loc[h1mask, "Endpoint"] = "mRNA(20h) x protein(20h) logFC (mmc8): ISG17 (primary sens.) & full overlap (sec. sens.)"
    m.loc[h1mask, "Effect"] = (
        f"ISG17 rho={rho_isg:+.4f} n={n_isg} (p={p_isg:.6f}); "
        f"all_overlap rho={rho_full:+.4f} 95%CI[{ci_full[0]:+.4f},{ci_full[1]:+.4f}] n={n_full} (p={p_full:.3e}); "
        f"prot_FDR<0.05 rho={rho_fdr05:+.4f} n={n_fdr05}; |mRNA|>1 rho={rho_mfc1:+.4f} n={n_mfc1}"
    )
    m.loc[h1mask, "Outcome_sens_isg17_primary"] = "DIRECTION_POSITIVE_NS_UNDERPOWERED (prot gate closed, n=14)"
    m.loc[h1mask, "Outcome_sens_all_overlap_secondary"] = "CONFIRMED_DIRECTION_WEAK_MAGNITUDE (prot gate closed, n=7860)"

    m["pass_q_lt_005_frozen"] = m["q_BH_m9_conservative"] < 0.05
    m["pass_q_lt_005_sens_isg17_primary"] = m["q_BH_m9_sens_isg17_primary"] < 0.05
    m["pass_q_lt_005_sens_all_overlap_secondary"] = m["q_BH_m9_sens_all_overlap_secondary"] < 0.05

    cols = [
        "ID", "Layer", "Dataset", "Endpoint", "Effect", "Expected",
        "p_two", "p_two_sens_isg17", "p_two_sens_all_overlap",
        "Outcome_frozen", "Outcome_sens_isg17_primary", "Outcome_sens_all_overlap_secondary",
        "q_BH_m7", "q_BH_m9_conservative",
        "q_BH_m9_sens_isg17_primary", "delta_q_isg17_minus_frozen",
        "q_BH_m9_sens_all_overlap_secondary", "delta_q_all_overlap_minus_frozen",
        "pass_q_lt_005_frozen", "pass_q_lt_005_sens_isg17_primary", "pass_q_lt_005_sens_all_overlap_secondary",
    ]
    m = m[cols]
    out_tsv = L3 / "wp3_m9_confirmatory_master_table_closure_v2_20261220.tsv"
    out_json = L3 / "wp3_m9_confirmatory_master_table_closure_v2_20261220.json"
    m.to_csv(out_tsv, sep="\t", index=False)

    meta = {
        "schema": "wp3_m9_closure_dual@2",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "frozen_table": "wp3_m9_confirmatory_master_table.tsv (NOT modified; remains authoritative)",
        "v1_closure_table": "wp3_m9_confirmatory_master_table_closure_20261220.tsv (preserved untouched)",
        "primary_sensitivity_choice": "ISG17_n14_conservative (author decision 2026-12-20: avoid large-n inflation of tiny effect)",
        "h1_endpoints": {
            "primary_sens_isg17": {"n": n_isg, "rho": rho_isg, "p_two": p_isg, "q_BH_m9": float(q_isg[h1mask.to_numpy()][0])},
            "secondary_sens_all_overlap": {"n": n_full, "rho": rho_full, "ci95": ci_full, "p_two": p_full, "q_BH_m9": float(q_full[h1mask.to_numpy()][0])},
            "co_reported_prot_FDR_lt005": {"n": n_fdr05, "rho": rho_fdr05, "p_two": p_fdr05},
            "co_reported_abs_mrna_fc_gt1": {"n": n_mfc1, "rho": rho_mfc1, "p_two": p_mfc1},
        },
        "n_q_lt_005_frozen": int(m["pass_q_lt_005_frozen"].sum()),
        "n_q_lt_005_sens_isg17_primary": int(m["pass_q_lt_005_sens_isg17_primary"].sum()),
        "n_q_lt_005_sens_all_overlap_secondary": int(m["pass_q_lt_005_sens_all_overlap_secondary"].sum()),
        "note": (
            "Preregistration v1.0 required co-reporting ISG17 and full overlap for H1 without naming which p enters m=9 BH-FDR. "
            "Conservative primary sensitivity uses ISG17 (n=14, p=0.0665604, q=0.09984, 5/9 pass, H4-H8 q unchanged). "
            "Full proteome overlap (n=7,860, rho=+0.0566, p=5.033e-07, q=4.53e-06, 6/9 pass) is co-reported as secondary sensitivity."
        ),
        "rows": m.to_dict(orient="records"),
    }
    out_json.write_text(json.dumps(meta, indent=2, ensure_ascii=False), encoding="utf-8")

    print(m[["ID", "q_BH_m9_conservative", "q_BH_m9_sens_isg17_primary", "q_BH_m9_sens_all_overlap_secondary"]].to_string(index=False))
    print(
        f"\nn q<0.05: frozen={meta['n_q_lt_005_frozen']} | "
        f"ISG17_primary={meta['n_q_lt_005_sens_isg17_primary']} | "
        f"all_overlap_secondary={meta['n_q_lt_005_sens_all_overlap_secondary']}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
