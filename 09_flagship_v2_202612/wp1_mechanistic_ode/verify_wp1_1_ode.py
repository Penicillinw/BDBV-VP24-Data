#!/usr/bin/env python3
"""
WP1.1 Verification, Numerical Convergence, Limiting-Case Proof & 154-Cell Nominal Run.

Checks ALL WP1.1 acceptance gates:
  1. Mass conservation error <= 1e-10 across ALL 154 cell types x {mock, EBOV, BDBV}
  2. Solver convergence (Radau vs BDF; rtol=1e-10 vs 1e-12) <= 1e-8
  3. Five exact analytical limiting-case theorems (V=0, kappa=1, K_tot=0, fast-binding->QSS, non-negativity)
  4. Exact HPA 154-cell baseline alignment vs VirologyJournal v2 Table S1 (Spearman = 1.0000)
  5. Nominal 154-cell demonstration comparing enable_kpna_stabilization = True vs False
     and Type-I-only vs Type-III-only vs Dual IFN exposure (strictly labeled as nominal demo;
     full 10,000-LHS + Sobol phase map belongs to WP1.2!).
"""

from __future__ import annotations

import dataclasses
import json
import math
import pathlib
import sys
import time

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from wp1_1_ode_model import (  # noqa: E402
    ModelParams,
    analytical_max_escape_diff,
    load_hpa_cell_profiles,
    save_parameters_manifest,
    solve_full_ode,
    solve_qss_ode,
)


def main() -> int:
    t0 = time.time()
    params = ModelParams()
    save_parameters_manifest(params, HERE / "parameters_wp1_1.json")

    profiles, hpa_audit = load_hpa_cell_profiles(params)
    print(f"[HPA] Loaded {hpa_audit['n_cell_types']} cell types | Spearman vs VJ v2 Table S1 = {hpa_audit['delta6_recompute_spearman_vs_vj_v2']:.6f} | max_diff_4dp = {hpa_audit['delta6_recompute_max_abs_diff_4dp']:.6f}", flush=True)
    print(f"[HPA] Quadrants: {hpa_audit['quadrant_counts']}", flush=True)

    # Pick representative anchor cell types for detailed solver-convergence tests
    anchor_names = [
        "extravillous trophoblasts", "pdcs", "enterocytes", "macrophages",
        "hepatocytes", "retinal pigment epithelial cells", "urothelial cells",
        "rod photoreceptor cells", "sertoli cells", "leydig cells", "neurons",
    ]
    name_to_cell = {c.cell_type: c for c in profiles}
    anchors = [name_to_cell[n] for n in anchor_names if n in name_to_cell]
    if len(anchors) < 8:
        anchors = profiles[:5] + profiles[-5:]

    # --- GATE 2: Solver convergence (Radau vs BDF; rtol=1e-10 vs 1e-12) ---
    print("[Gate 2] Checking solver & tolerance convergence on anchor cell types ...", flush=True)
    max_radau_bdf_rel = 0.0
    max_tol_rel = 0.0
    for c in anchors:
        for v in ("mock", "ebov", "bdbv"):
            s_ref = solve_full_ode(c, v, params, rtol=1e-12, atol=1e-14, method="Radau")
            s_r10 = solve_full_ode(c, v, params, rtol=1e-10, atol=1e-12, method="Radau")
            s_bdf = solve_full_ode(c, v, params, rtol=1e-10, atol=1e-12, method="BDF")
            denom = max(abs(s_ref["L_isg"]), 1e-12)
            max_tol_rel = max(max_tol_rel, abs(s_r10["L_isg"] - s_ref["L_isg"]) / denom)
            max_radau_bdf_rel = max(max_radau_bdf_rel, abs(s_bdf["L_isg"] - s_ref["L_isg"]) / denom)
    print(f"  max_tol_rel (1e-10 vs 1e-12) = {max_tol_rel:.3e} | max_radau_bdf_rel = {max_radau_bdf_rel:.3e}", flush=True)

    # --- GATE 3: Analytical limiting-case theorems ---
    print("[Gate 3] Checking 5 exact analytical limiting cases ...", flush=True)
    c_test = name_to_cell.get("enterocytes", profiles[0])

    # 3a. V=0 (sigma_v_max=0) => DeltaR == 0 identically
    p_v0 = dataclasses.replace(params, sigma_v_max=0.0)
    r_v0_e = solve_full_ode(c_test, "ebov", p_v0)
    r_v0_b = solve_full_ode(c_test, "bdbv", p_v0)
    r_v0_m = solve_full_ode(c_test, "mock", p_v0)
    err_v0 = max(abs(r_v0_b["L_isg"] - r_v0_e["L_isg"]), abs(r_v0_e["L_isg"] - r_v0_m["L_isg"])) / max(r_v0_m["L_isg"], 1e-12)

    # 3b. Equal affinity (kappa = 1) => DeltaR == 0 identically
    p_eq = dataclasses.replace(params, kd_vp24_bdbv_nM=params.kd_vp24_ebov_nM)
    r_eq_e = solve_full_ode(c_test, "ebov", p_eq)
    r_eq_b = solve_full_ode(c_test, "bdbv", p_eq)
    err_eq = abs(r_eq_b["L_isg"] - r_eq_e["L_isg"]) / max(r_eq_e["L_isg"], 1e-12)

    # 3c. Zero KPNA (K_tot = (0,0,0)) => Sn == 0, G(t) == G_base, DeltaR == 0 (M3 limit)
    c_k0 = dataclasses.replace(c_test, kpna_tot_nM=(0.0, 0.0, 0.0))
    r_k0_e = solve_full_ode(c_k0, "ebov", params)
    r_k0_b = solve_full_ode(c_k0, "bdbv", params)
    expected_L_base = c_k0.g_base * params.t_end_h
    err_k0 = max(abs(r_k0_e["L_isg"] - expected_L_base), abs(r_k0_b["L_isg"] - expected_L_base)) / max(expected_L_base, 1e-12)
    max_sn_k0 = max(r_k0_e["Sn_peak"], r_k0_b["Sn_peak"])

    # 3d. Fast-binding limit (kon * 100) => Full 15-state ODE converges to exact 6-state QSS ODE
    p_fast1 = params
    p_fast100 = dataclasses.replace(params, kon_vp24=params.kon_vp24 * 100.0, kon_pstat1=params.kon_pstat1 * 100.0)
    qss_diffs = {}
    for lbl, pp in [("nominal_kon", p_fast1), ("fast_100x_kon", p_fast100)]:
        sf = solve_full_ode(c_test, "bdbv", pp, rtol=1e-10, atol=1e-12)
        sq = solve_qss_ode(c_test, "bdbv", pp, rtol=1e-10, atol=1e-12)
        qss_diffs[lbl] = float(abs(sf["L_isg"] - sq["L_isg"]) / max(sq["L_isg"], 1e-12))
    print(f"  V=0 err={err_v0:.2e} | kappa=1 err={err_eq:.2e} | K=0 err={err_k0:.2e} (Sn_peak={max_sn_k0:.2e}) | Full vs QSS: {qss_diffs}", flush=True)

    # --- GATE 1 & 4: Full 154-cell nominal sweep (stab=True & stab=False) ---
    print("[Gate 1 & 4] Running full 154 HPA cell types x {mock, EBOV, BDBV} (nominal & no-stab) ...", flush=True)
    p_nostab = dataclasses.replace(params, enable_kpna_stabilization=False)
    p_ifn1 = dataclasses.replace(params, u_ifn_i=1.0, u_ifn_iii=0.0)
    p_ifn3 = dataclasses.replace(params, u_ifn_i=0.0, u_ifn_iii=1.0)

    max_kpna_err = 0.0
    max_v_err = 0.0
    max_s_err = 0.0
    global_min_state = math.inf

    rows = []
    for c in profiles:
        sm = solve_full_ode(c, "mock", params)
        se = solve_full_ode(c, "ebov", params)
        sb = solve_full_ode(c, "bdbv", params)

        # No-stabilization ablation
        sen = solve_full_ode(c, "ebov", p_nostab)
        sbn = solve_full_ode(c, "bdbv", p_nostab)

        # IFN-I only vs IFN-III only
        se1, sb1 = solve_full_ode(c, "ebov", p_ifn1), solve_full_ode(c, "bdbv", p_ifn1)
        se3, sb3 = solve_full_ode(c, "ebov", p_ifn3), solve_full_ode(c, "bdbv", p_ifn3)

        for res in (sm, se, sb, sen, sbn, se1, sb1, se3, sb3):
            max_kpna_err = max(max_kpna_err, res["kpna_max_rel_err"])
            max_v_err = max(max_v_err, res["vp24_bal_max_rel_err"])
            max_s_err = max(max_s_err, res["stat1_bound_max_rel_err"])
            global_min_state = min(global_min_state, res["min_state"])

        dr = sb["L_isg"] - se["L_isg"]
        dr_nostab = sbn["L_isg"] - sen["L_isg"]
        dr_ifn1 = sb1["L_isg"] - se1["L_isg"]
        dr_ifn3 = sb3["L_isg"] - se3["L_isg"]
        rows.append({
            "rank_delta": c.delta_rank,
            "cell_type": c.cell_type,
            "quadrant": c.quadrant,
            "delta_frozen": c.delta_frozen,
            "kpna_axis_z": c.kpna_axis_z,
            "R_I": c.r_i,
            "R_III": c.r_iii,
            "G_base": c.g_base,
            "KPNA1_nM": c.kpna_tot_nM[0],
            "KPNA5_nM": c.kpna_tot_nM[1],
            "KPNA6_nM": c.kpna_tot_nM[2],
            "KPNA_sum_nM": sum(c.kpna_tot_nM),
            "STAT1_nM": c.stat1_tot_nM,
            "L_mock": sm["L_isg"],
            "L_ebov": se["L_isg"],
            "L_bdbv": sb["L_isg"],
            "DeltaR": dr,
            "DeltaR_rel_mock": dr / max(sm["L_isg"], 1e-12),
            "escape_ratio_ebov": se["L_sn"] / max(sm["L_sn"], 1e-12) if sm["L_sn"] > 1e-12 else 0.0,
            "escape_ratio_bdbv": sb["L_sn"] / max(sm["L_sn"], 1e-12) if sm["L_sn"] > 1e-12 else 0.0,
            "Vtot_end_ebov": se["Vtot_end"],
            "Vtot_end_bdbv": sb["Vtot_end"],
            "DeltaR_no_stab": dr_nostab,
            "DeltaR_IFNI_only": dr_ifn1,
            "DeltaR_IFNIII_only": dr_ifn3,
        })

    df = pd.DataFrame(rows).sort_values("DeltaR", ascending=False).reset_index(drop=True)
    df["rank_DeltaR_nominal"] = np.arange(1, len(df) + 1)
    tsv_path = HERE / "wp1_1_nominal_154cells.tsv"
    df.to_csv(tsv_path, sep="\t", index=False)

    # Diagnostic correlations (nominal demo only — NOT a claim of fitted prediction!)
    rho_dr_delta, p_dr_delta = spearmanr(df["DeltaR"], df["delta_frozen"])
    rho_dr_kpna, p_dr_kpna = spearmanr(df["DeltaR"], df["KPNA_sum_nM"])
    rho_dr_nostab_delta, _ = spearmanr(df["DeltaR_no_stab"], df["delta_frozen"])
    q_med = df.groupby("quadrant")[["DeltaR", "DeltaR_no_stab", "DeltaR_IFNI_only", "DeltaR_IFNIII_only"]].median().to_dict(orient="index")

    # Save exact verification summary JSON
    gates = {
        "gate1_kpna_conservation_le_1e10": max_kpna_err <= 1e-10,
        "gate1_vp24_balance_le_1e10": max_v_err <= 1e-10,
        "gate1_stat1_bounds_le_1e10": max_s_err <= 1e-10,
        "gate2_tol_convergence_le_1e8": max_tol_rel <= 1e-8,
        "gate2_radau_vs_bdf_le_1e8": max_radau_bdf_rel <= 1e-8,
        "gate3_zero_vp24_le_1e10": err_v0 <= 1e-10,
        "gate3_equal_affinity_le_1e10": err_eq <= 1e-10,
        "gate3_zero_kpna_m3_limit_le_1e10": err_k0 <= 1e-10 and max_sn_k0 <= 1e-12,
        "gate3_fast_binding_converges_to_qss": qss_diffs["fast_100x_kon"] < qss_diffs["nominal_kon"] and qss_diffs["fast_100x_kon"] < 1e-2,
        "gate3_non_negative_states": global_min_state >= -1e-12,
        "gate4_delta6_spearman_eq_1": abs(hpa_audit["delta6_recompute_spearman_vs_vj_v2"] - 1.0) < 1e-9,
    }
    all_pass = all(gates.values())

    report = {
        "model": "WP1.1 Full 15-state mass-action ODE + 6-state QSS reduction",
        "elapsed_s": round(time.time() - t0, 2),
        "all_gates_pass": all_pass,
        "gates": gates,
        "metrics": {
            "max_kpna_conservation_rel_err": max_kpna_err,
            "max_vp24_balance_rel_err": max_v_err,
            "max_stat1_bound_rel_err": max_s_err,
            "global_min_state_value": global_min_state,
            "max_tol_rel_diff_1e10_vs_1e12": max_tol_rel,
            "max_radau_vs_bdf_rel_diff": max_radau_bdf_rel,
            "limit_v0_rel_err": err_v0,
            "limit_equal_affinity_rel_err": err_eq,
            "limit_zero_kpna_rel_err": err_k0,
            "limit_zero_kpna_sn_peak": max_sn_k0,
            "full_vs_qss_L_isg_rel_diff": qss_diffs,
        },
        "hpa_alignment": hpa_audit,
        "analytical_max_escape_diff": analytical_max_escape_diff(params),
        "nominal_demo_summary": {
            "warning": "NOMINAL uncalibrated single-point parameter demo only; full 10,000-LHS + Sobol + M1/M2/M3 phase map is WP1.2.",
            "spearman_DeltaR_vs_frozen_delta": {"rho": float(rho_dr_delta), "p": float(p_dr_delta)},
            "spearman_DeltaR_vs_KPNA_sum": {"rho": float(rho_dr_kpna), "p": float(p_dr_kpna)},
            "spearman_DeltaR_nostab_vs_frozen_delta": {"rho": float(rho_dr_nostab_delta)},
            "DeltaR_min_median_max": [float(df["DeltaR"].min()), float(df["DeltaR"].median()), float(df["DeltaR"].max())],
            "n_negative_DeltaR_nominal": int((df["DeltaR"] < 0).sum()),
            "quadrant_medians": q_med,
            "top10_nominal": df[["rank_DeltaR_nominal", "rank_delta", "cell_type", "quadrant", "DeltaR", "DeltaR_no_stab", "KPNA_sum_nM"]].head(10).to_dict(orient="records"),
            "bottom10_nominal": df[["rank_DeltaR_nominal", "rank_delta", "cell_type", "quadrant", "DeltaR", "DeltaR_no_stab", "KPNA_sum_nM"]].tail(10).to_dict(orient="records"),
        },
    }
    rep_path = HERE / "wp1_1_verification_report.json"
    rep_path.write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")

    print("\n=== WP1.1 GATE SUMMARY ===", flush=True)
    for k, ok in gates.items():
        print(f"  [{'PASS' if ok else 'FAIL'}] {k}", flush=True)
    print(f"max_kpna_err={max_kpna_err:.3e} | max_v_err={max_v_err:.3e} | max_s_err={max_s_err:.3e} | min_state={global_min_state:.3e}", flush=True)
    print(f"Nominal Spearman(DeltaR, delta_frozen) = {rho_dr_delta:.4f} (p={p_dr_delta:.3e}) | vs KPNA_sum = {rho_dr_kpna:.4f} | no_stab = {rho_dr_nostab_delta:.4f}", flush=True)
    print(f"DeltaR range = [{df['DeltaR'].min():.4f}, {df['DeltaR'].median():.4f}, {df['DeltaR'].max():.4f}] | n_neg={int((df['DeltaR']<0).sum())}", flush=True)
    print(f"DONE in {time.time()-t0:.2f}s -> {rep_path}", flush=True)
    return 0 if all_pass else 1


if __name__ == "__main__":
    sys.exit(main())
