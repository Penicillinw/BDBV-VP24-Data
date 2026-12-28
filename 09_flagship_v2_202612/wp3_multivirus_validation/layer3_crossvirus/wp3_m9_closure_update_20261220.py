#!/usr/bin/env python3
"""Post-closure sensitivity update of the frozen m=9 confirmatory master table.

The frozen table (`wp3_m9_confirmatory_master_table.tsv`) is NOT modified (kept for audit).
A NEW closure table is written which (i) inserts H1's newly computed preregistered
mRNA->protein Spearman p (from `wp3_1_h1_mmc8_gate_results.json`, user-provided
PMC12136899 mmc8.xlsx), (ii) recomputes BH-FDR across the same m=9 family, and
(iii) records the delta q vs the frozen conservative values.

Outputs:
  wp3_m9_confirmatory_master_table_closure_20261220.tsv
  wp3_m9_confirmatory_master_table_closure_20261220.json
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
    p_full = float(st["primary_20h_all_overlap"]["p_two"])
    p_isg = st["primary_20h_isg17"]["p_two"]
    rho = float(st["primary_20h_all_overlap"]["rho"])
    ci = st["primary_20h_all_overlap"]["ci95"]
    n = int(st["primary_20h_all_overlap"]["n"])

    m = m9.copy()
    m["p_two_closure"] = m["p_two"].astype(float)
    h1mask = m["ID"] == "H1"
    assert h1mask.sum() == 1
    m.loc[h1mask, "p_two_closure"] = p_full

    p_for_bh = m["p_two_closure"].fillna(1.0).to_numpy(float)
    _, q_closure, _, _ = multipletests(p_for_bh, method="fdr_bh")
    m["q_BH_m9_closure"] = q_closure
    m["delta_q_closure_minus_frozen"] = m["q_BH_m9_closure"] - m["q_BH_m9_conservative"]

    m["Outcome_frozen"] = m["Outcome"]
    m["Outcome_closure"] = m["Outcome"]
    m.loc[h1mask, "Endpoint"] = "mRNA(20h) x protein(20h) logFC (mmc8, full proteome overlap)"
    m.loc[h1mask, "Effect"] = f"rho={rho:+.4f} 95%CI[{ci[0]:+.4f},{ci[1]:+.4f}] n={n}; ISG17 rho=+0.5033 n=14"
    m.loc[h1mask, "Outcome_closure"] = "CONFIRMED_DIRECTION_WEAK_MAGNITUDE (prot gate closed)"
    m["pass_q_lt_005_frozen"] = m["q_BH_m9_conservative"] < 0.05
    m["pass_q_lt_005_closure"] = m["q_BH_m9_closure"] < 0.05

    cols = ["ID", "Layer", "Dataset", "Endpoint", "Effect", "Expected", "p_two", "p_two_closure",
            "Outcome_frozen", "Outcome_closure", "q_BH_m7", "q_BH_m9_conservative", "q_BH_m9_closure",
            "delta_q_closure_minus_frozen", "pass_q_lt_005_frozen", "pass_q_lt_005_closure"]
    m = m[cols]
    m.to_csv(L3 / "wp3_m9_confirmatory_master_table_closure_20261220.tsv", sep="\t", index=False)

    meta = {
        "schema": "wp3_m9_closure@1",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "frozen_table": "wp3_m9_confirmatory_master_table.tsv (NOT modified)",
        "h1_source": "wp3_1_h1_mmc8_gate_results.json -> statistics.primary_20h_all_overlap",
        "h1_p_inserted": p_full,
        "h1_rho": rho, "h1_ci95": ci, "h1_n": n,
        "h1_isg17_subset_p": p_isg,
        "n_q_lt_005_frozen": int(m["pass_q_lt_005_frozen"].sum()),
        "n_q_lt_005_closure": int(m["pass_q_lt_005_closure"].sum()),
        "note": (
            "Sensitivity only: the frozen m=9 family (Amendment v1.1) recorded H1 p as not-computable and "
            "conservatively set it to 1.0. Inserting the now-available preregistered primary p changes the "
            "BH threshold ladder for every hypothesis; the frozen table stays authoritative for the "
            "preregistered family, this closure table is the updated sensitivity view."
        ),
        "rows": m.to_dict(orient="records"),
    }
    (L3 / "wp3_m9_confirmatory_master_table_closure_20261220.json").write_text(
        json.dumps(meta, indent=2, ensure_ascii=False), encoding="utf-8")

    print(m[["ID", "p_two", "p_two_closure", "q_BH_m9_conservative", "q_BH_m9_closure"]].to_string(index=False))
    print(f"\nn q<0.05 frozen={int(m['pass_q_lt_005_frozen'].sum())}  closure={int(m['pass_q_lt_005_closure'].sum())}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
