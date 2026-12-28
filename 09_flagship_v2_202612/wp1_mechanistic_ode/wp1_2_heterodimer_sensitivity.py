#!/usr/bin/env python3
"""
WP1.2 SPEC section 3.4 -- HPA zero-count heterodimer receptor sensitivity.

Four receptor-sensitivity variants (wp1_2_model.RECEPTOR_VARIANTS):
  sqrt                 sqrt(IFNAR1*IFNAR2) / median(nonzero)            [WP1.1 nominal]
  pseudocount_0.05     sqrt((x+0.05)*(y+0.05)) / median(nonzero)
  pseudocount_1.0      sqrt((x+1.0)*(y+1.0)) / median(nonzero)
  arithmetic           0.5*(x+y) / median(nonzero)

For every variant x 154 HPA cell types the nominal ModelParams() DeltaR is solved with the
production tolerance (rtol=1e-9, atol=1e-11, n_eval=145, LSODA; 3 solves / cell: mock,
ebov, bdbv; 154*4*3 = 1848 solves, run sequentially).

Inputs (read-only): wp1_2_model.py, wp1_2_workers.py, wp1_1_ode_model.py,
wp1_1_nominal_154cells.tsv, wp1_1_verification_report.json.
Outputs (new files, written next to this script):
  wp1_2_heterodimer_cells.tsv
  wp1_2_heterodimer_summary.json

DeltaR is a dimensionless relative antiviral-ISG exposure metric, NOT a viral titer and
NOT human virulence (D-026).
"""
from __future__ import annotations

import hashlib
import json
import pathlib
import sys
import time
from datetime import datetime, timezone

import numpy as np
import pandas as pd
import scipy
from scipy.stats import spearmanr

HERE = pathlib.Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import wp1_1_ode_model as w1  # noqa: E402
import wp1_2_model as M  # noqa: E402

VARIANTS = ("sqrt", "pseudocount_0.05", "pseudocount_1.0", "arithmetic")
KEY_CELLS = (
    "pdcs",
    "enterocytes",
    "retinal pigment epithelial cells",
    "urothelial cells",
    "retinal ganglion cells",
    "cone photoreceptor cells",
    "adrenal medulla cells",
    "erythrocytes",
    "hepatic stellate cells",
)
RTOL, ATOL, N_EVAL = 1e-9, 1e-11, 145
QSS_REF_RTOL, QSS_REF_ATOL = 1e-10, 1e-12
OUT_TSV = HERE / "wp1_2_heterodimer_cells.tsv"
OUT_JSON = HERE / "wp1_2_heterodimer_summary.json"
WP11_TSV = HERE / "wp1_1_nominal_154cells.tsv"
WP11_REPORT = HERE / "wp1_1_verification_report.json"

TSV_COLS = [
    "variant", "cell_type", "quadrant", "delta_frozen", "R_I", "R_III", "G_base",
    "kpna_sum_nM", "L_mock", "L_ebov", "L_bdbv", "DeltaR", "DeltaR_rel", "rank_DeltaR",
    "KPNA1_nM", "KPNA5_nM", "KPNA6_nM", "STAT1_nM", "kpna_axis_z", "delta_rank_frozen",
]


def sha256_of(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def json_safe(obj):
    if isinstance(obj, dict):
        return {str(k): json_safe(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [json_safe(v) for v in obj]
    if isinstance(obj, (np.bool_, bool)):
        return bool(obj)
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.floating,)):
        return float(obj)
    return obj


def spearman(x, y) -> dict:
    res = spearmanr(np.asarray(x, dtype=float), np.asarray(y, dtype=float))
    return {"rho": float(res.statistic), "p": float(res.pvalue)}


def top_bottom(rows: list[dict], n: int = 20) -> tuple[list[str], list[str]]:
    """Deterministic ranking: DeltaR descending / ascending, ties broken by cell_type ascending."""
    top = sorted(rows, key=lambda r: (-r["DeltaR"], r["cell_type"]))[:n]
    bot = sorted(rows, key=lambda r: (r["DeltaR"], r["cell_type"]))[:n]
    return [r["cell_type"] for r in top], [r["cell_type"] for r in bot]


def jaccard(a: list[str], b: list[str]) -> dict:
    A, B = set(a), set(b)
    inter = len(A & B)
    union = len(A | B)
    return {"jaccard": float(inter / union) if union else 1.0, "intersection": int(inter), "union": int(union)}


def rel_diff(a: float, b: float) -> float:
    return abs(a - b) / max(abs(b), 1e-12)


def main() -> int:
    t_start = time.time()
    print("[wp1_2_heterodimer_sensitivity] start", flush=True)
    params = w1.ModelParams()

    variant_rows: dict[str, list[dict]] = {}
    variant_profiles: dict[str, list] = {}
    variant_audits: dict[str, dict] = {}
    for v in VARIANTS:
        t0 = time.time()
        profiles, audit = M.load_hpa_cell_profiles_variant(None, v)
        if len(profiles) != 154:
            raise RuntimeError(f"variant {v}: expected 154 cell profiles, got {len(profiles)}")
        rows: list[dict] = []
        for c in profiles:
            r = M.delta_r_of(c, params, rtol=RTOL, atol=ATOL, n_eval=N_EVAL)
            rows.append(
                {
                    "variant": v,
                    "cell_type": c.cell_type,
                    "quadrant": c.quadrant,
                    "delta_frozen": float(c.delta_frozen),
                    "R_I": float(c.r_i),
                    "R_III": float(c.r_iii),
                    "G_base": float(c.g_base),
                    "KPNA1_nM": float(c.kpna_tot_nM[0]),
                    "KPNA5_nM": float(c.kpna_tot_nM[1]),
                    "KPNA6_nM": float(c.kpna_tot_nM[2]),
                    "kpna_sum_nM": float(sum(c.kpna_tot_nM)),
                    "STAT1_nM": float(c.stat1_tot_nM),
                    "kpna_axis_z": float(c.kpna_axis_z),
                    "delta_rank_frozen": int(c.delta_rank),
                    "L_mock": float(r["L_mock"]),
                    "L_ebov": float(r["L_ebov"]),
                    "L_bdbv": float(r["L_bdbv"]),
                    "DeltaR": float(r["DeltaR"]),
                    "DeltaR_rel": float(r["DeltaR_rel"]),
                }
            )
        # deterministic rank: 1 = highest DeltaR (ties broken by cell_type ascending)
        order = sorted(range(len(rows)), key=lambda i: (-rows[i]["DeltaR"], rows[i]["cell_type"]))
        for rank, i in enumerate(order, start=1):
            rows[i]["rank_DeltaR"] = int(rank)
        for r in rows:
            for key in ("L_mock", "L_ebov", "L_bdbv", "DeltaR", "DeltaR_rel"):
                if not np.isfinite(r[key]):
                    raise RuntimeError(f"variant {v}: non-finite {key} for {r['cell_type']}")
        variant_rows[v] = rows
        variant_profiles[v] = profiles
        variant_audits[v] = audit
        drs = np.array([r["DeltaR"] for r in rows], dtype=float)
        print(
            f"  variant {v:<18s} n=154 n_pos={int((drs > 0).sum())} n_zero={int((drs == 0).sum())} "
            f"n_neg={int((drs < 0).sum())} min={drs.min():.4f} median={np.median(drs):.4f} max={drs.max():.4f} "
            f"({time.time()-t0:.1f}s)",
            flush=True,
        )

    # maps cell_type -> row
    maps = {v: {r["cell_type"]: r for r in variant_rows[v]} for v in VARIANTS}
    cells = [c.cell_type for c in variant_profiles["sqrt"]]
    for v in VARIANTS[1:]:
        if set(maps[v]) != set(cells):
            raise RuntimeError(f"cell_type set differs between sqrt and {v}")

    # ---------------------------------------------------------------- zero-count cells
    prof_sqrt = variant_profiles["sqrt"]
    ri_zero = [c.cell_type for c in prof_sqrt if c.r_i <= 0.0]
    riii_zero = [c.cell_type for c in prof_sqrt if c.r_iii <= 0.0]
    both_zero = [c for c in ri_zero if c in set(riii_zero)]
    ri_only_zero = [c for c in ri_zero if c not in set(both_zero)]
    riii_only_zero = [c for c in riii_zero if c not in set(both_zero)]
    zero_counts = {
        "raw_hpa_zero_counts_from_audit": {
            k: int(variant_audits["sqrt"][k])
            for k in ("n_ifnar1_zero", "n_ifnar2_zero", "n_ifnlr1_zero", "n_il10rb_zero")
        },
        "R_I_zero_n": len(ri_zero),
        "R_III_zero_n": len(riii_zero),
        "both_zero_n": len(both_zero),
        "R_I_zero_cells": ri_zero,
        "R_III_zero_cells": riii_zero,
        "both_zero_cells": both_zero,
        "R_I_only_zero_cells": ri_only_zero,
        "R_III_only_zero_cells": riii_only_zero,
        "per_variant_r_i_zero_n": {v: int(sum(1 for c in variant_profiles[v] if c.r_i <= 0.0)) for v in VARIANTS},
        "per_variant_r_iii_zero_n": {v: int(sum(1 for c in variant_profiles[v] if c.r_iii <= 0.0)) for v in VARIANTS},
        "note": "R_I/R_III zero lists are the raw HPA zero counts (variant-independent). The sqrt variant keeps them at 0 (DeltaR=0 whenever both are 0); pseudocount and arithmetic variants assign nonzero receptor sensitivities by construction.",
    }
    print(
        f"  zero counts: R_I=0 n={len(ri_zero)}, R_III=0 n={len(riii_zero)}, both=0 n={len(both_zero)}, "
        f"R_I-only n={len(ri_only_zero)}, R_III-only n={len(riii_only_zero)}",
        flush=True,
    )

    # ---------------------------------------------------------------- per-variant summary
    d_sqrt = np.array([maps["sqrt"][c]["DeltaR"] for c in cells], dtype=float)
    f_sqrt = np.array([maps["sqrt"][c]["delta_frozen"] for c in cells], dtype=float)
    top_sqrt, bot_sqrt = top_bottom(variant_rows["sqrt"], 20)
    per_variant: dict[str, dict] = {}
    for v in VARIANTS:
        rows = variant_rows[v]
        dr = np.array([r["DeltaR"] for r in rows], dtype=float)
        fr = np.array([r["delta_frozen"] for r in rows], dtype=float)
        lm = np.array([r["L_mock"] for r in rows], dtype=float)
        top_v, bot_v = top_bottom(rows, 20)
        sp_frozen = spearman(dr, fr)
        if v == "sqrt":
            sp_sqrt = {"rho": 1.0, "p": 0.0, "self_reference": True}
        else:
            sp_sqrt = spearman([maps[v][c]["DeltaR"] for c in cells], d_sqrt)
            sp_sqrt["self_reference"] = False
        per_variant[v] = {
            "n_cells": int(len(rows)),
            "n_deltaR_pos": int((dr > 0.0).sum()),
            "n_deltaR_zero": int((dr == 0.0).sum()),
            "n_deltaR_neg": int((dr < 0.0).sum()),
            "deltaR_min": float(dr.min()),
            "deltaR_median": float(np.median(dr)),
            "deltaR_max": float(dr.max()),
            "deltaR_mean": float(dr.mean()),
            "n_L_mock_zero": int((lm <= 0.0).sum()),
            "n_R_I_zero": int(sum(1 for r in rows if r["R_I"] <= 0.0)),
            "n_R_III_zero": int(sum(1 for r in rows if r["R_III"] <= 0.0)),
            "spearman_vs_frozen_delta": sp_frozen,
            "spearman_vs_sqrt": sp_sqrt,
            "top20_jaccard_vs_sqrt": jaccard(top_v, top_sqrt),
            "bottom20_jaccard_vs_sqrt": jaccard(bot_v, bot_sqrt),
            "top20_cells": top_v,
            "bottom20_cells": bot_v,
            "audit": variant_audits[v],
        }
        print(
            f"  summary {v:<18s} rho_vs_frozen={sp_frozen['rho']:.4f} rho_vs_sqrt={sp_sqrt['rho']:.6f} "
            f"top20J={per_variant[v]['top20_jaccard_vs_sqrt']['jaccard']:.3f} "
            f"bot20J={per_variant[v]['bottom20_jaccard_vs_sqrt']['jaccard']:.3f}",
            flush=True,
        )

    # ---------------------------------------------------------------- key cells table
    key_cells: dict[str, dict] = {}
    for name in KEY_CELLS:
        if name not in maps["sqrt"]:
            continue
        key_cells[name] = {
            v: {
                "DeltaR": maps[v][name]["DeltaR"],
                "DeltaR_rel": maps[v][name]["DeltaR_rel"],
                "L_mock": maps[v][name]["L_mock"],
                "rank_DeltaR": maps[v][name]["rank_DeltaR"],
            }
            for v in VARIANTS
        }
    print("  key cells DeltaR (sqrt / pc0.05 / pc1.0 / arithmetic):", flush=True)
    for name, d in key_cells.items():
        print("    {:<34s} ".format(name) + " ".join(f"{d[v]['DeltaR']:8.3f}" for v in VARIANTS), flush=True)

    # ---------------------------------------------------------------- rank changes sqrt -> pseudocount_0.05
    rank_changes = []
    for c in cells:
        r1 = maps["sqrt"][c]["rank_DeltaR"]
        r2 = maps["pseudocount_0.05"][c]["rank_DeltaR"]
        rank_changes.append(
            {
                "cell_type": c,
                "delta_frozen": maps["sqrt"][c]["delta_frozen"],
                "rank_sqrt": int(r1),
                "rank_pseudocount_0.05": int(r2),
                "rank_change": int(r2 - r1),
                "abs_rank_change": int(abs(r2 - r1)),
                "DeltaR_sqrt": maps["sqrt"][c]["DeltaR"],
                "DeltaR_pseudocount_0.05": maps["pseudocount_0.05"][c]["DeltaR"],
                "R_I_sqrt": maps["sqrt"][c]["R_I"],
                "R_III_sqrt": maps["sqrt"][c]["R_III"],
            }
        )
    rank_changes.sort(key=lambda d: (-d["abs_rank_change"], d["cell_type"]))
    top_rank_changes = rank_changes[:10]

    # ---------------------------------------------------------------- validation
    # (a) sqrt variant profile components vs frozen WP1.1 loader (core gate)
    prof_wp11, audit_wp11 = w1.load_hpa_cell_profiles(params)
    max_profile_diff = 0.0
    max_profile_field = ""
    for a, b in zip(prof_wp11, prof_sqrt):
        if a.cell_type != b.cell_type or a.quadrant != b.quadrant or a.delta_rank != b.delta_rank:
            raise RuntimeError(f"profile identity mismatch: {a.cell_type} vs {b.cell_type}")
        for f in ("r_i", "r_iii", "g_base", "stat1_tot_nM", "kpna_axis_z", "delta_frozen"):
            d = abs(float(getattr(a, f)) - float(getattr(b, f)))
            if d > max_profile_diff:
                max_profile_diff, max_profile_field = d, f
        for j in range(3):
            d = abs(float(a.kpna_tot_nM[j]) - float(b.kpna_tot_nM[j]))
            if d > max_profile_diff:
                max_profile_diff, max_profile_field = d, f"kpna_tot_nM[{j}]"
    profile_check = {
        "n_cells": len(prof_sqrt),
        "fields_checked": ["cell_type", "quadrant", "delta_rank", "r_i", "r_iii", "g_base", "stat1_tot_nM", "kpna_axis_z", "delta_frozen", "kpna_tot_nM[0..2]"],
        "max_abs_diff": float(max_profile_diff),
        "max_abs_diff_field": max_profile_field,
        "le_1e-12": bool(max_profile_diff <= 1e-12),
        "wp1_1_audit_quadrant_counts": audit_wp11.get("quadrant_counts"),
    }
    print(f"  sqrt profile components vs WP1.1 load_hpa_cell_profiles: max_abs_diff={max_profile_diff:.3e} ({max_profile_field})", flush=True)

    # (b) sqrt variant DeltaR vs WP1.1 nominal TSV (full-ODE reference; documented difference)
    nom_tsv = pd.read_csv(WP11_TSV, sep="\t")
    nom_map = {str(r.cell_type): r for r in nom_tsv.itertuples()}
    joined = [c for c in cells if c in nom_map]
    d_dr, abs_dr, rel_dr, d_mock, d_eb, d_bb = [], [], [], [], [], []
    for c in joined:
        r = maps["sqrt"][c]
        n = nom_map[c]
        d = r["DeltaR"] - float(n.DeltaR)
        d_dr.append(d)
        abs_dr.append(abs(d))
        rel_dr.append(abs(d) / max(abs(float(n.DeltaR)), 1e-12))
        d_mock.append(r["L_mock"] - float(n.L_mock))
        d_eb.append(r["L_ebov"] - float(n.L_ebov))
        d_bb.append(r["L_bdbv"] - float(n.L_bdbv))
    sp_tsv = spearman([maps["sqrt"][c]["DeltaR"] for c in joined], [float(nom_map[c].DeltaR) for c in joined])
    report_wp11 = json.loads(WP11_REPORT.read_text(encoding="utf-8"))
    full_vs_qss_nominal = float(report_wp11["metrics"]["full_vs_qss_L_isg_rel_diff"]["nominal_kon"])
    tsv_comparison = {
        "path": str(WP11_TSV),
        "sha256": sha256_of(WP11_TSV),
        "n_cells_joined": len(joined),
        "max_abs_diff_DeltaR": float(np.max(abs_dr)),
        "median_abs_diff_DeltaR": float(np.median(abs_dr)),
        "max_rel_diff_DeltaR": float(np.max(rel_dr)),
        "spearman_rho_DeltaR": sp_tsv["rho"],
        "spearman_p_DeltaR": sp_tsv["p"],
        "max_abs_diff_L_mock": float(np.max(np.abs(d_mock))),
        "max_abs_diff_L_ebov": float(np.max(np.abs(d_eb))),
        "max_abs_diff_L_bdbv": float(np.max(np.abs(d_bb))),
        "le_1e-6": bool(np.max(abs_dr) <= 1e-6),
        "note": (
            "WP1.1 nominal TSV DeltaR was produced by the full 15-state mass-action ODE "
            "(verify_wp1_1_ode.py -> solve_full_ode; Radau rtol=1e-10, atol=1e-12), NOT by the "
            "6-state QSS reduction. The frozen WP1.1 verification report records "
            f"full_vs_qss_L_isg_rel_diff.nominal_kon = {full_vs_qss_nominal:.6f}, i.e. the QSS "
            "reduction itself differs from the full ODE by ~0.5% on L_isg at nominal kon; this "
            "propagates to O(1-3%) differences in DeltaR. A <=1e-6 comparison against that TSV is "
            "therefore not a same-solver check. Same-solver equivalents reported here: (i) sqrt "
            "profile components vs w1.load_hpa_cell_profiles exact to "
            f"{max_profile_diff:.3e}; (ii) fast QSS vs frozen WP1.1 solve_qss_ode in "
            "qss_reference_check; (iii) full-ODE diagnostic reproducing the TSV DeltaR on pdcs in "
            "full_ode_diagnostic."
        ),
    }
    print(
        f"  sqrt vs WP1.1 nominal TSV: max|dDeltaR|={tsv_comparison['max_abs_diff_DeltaR']:.4f} "
        f"max rel={tsv_comparison['max_rel_diff_DeltaR']:.4f} rho={sp_tsv['rho']:.6f} "
        f"(full-ODE vs QSS; documented)",
        flush=True,
    )

    # (c) same-solver check: fast QSS (production tol) vs frozen WP1.1 solve_qss_ode reference solver
    subset = ["pdcs", "enterocytes", "retinal pigment epithelial cells", "urothelial cells", "erythrocytes"]
    if ri_only_zero:
        subset.append(ri_only_zero[0])
    if riii_only_zero:
        subset.append(riii_only_zero[0])
    by_name_sqrt = {c.cell_type: c for c in prof_sqrt}
    qss_ref_rows = []
    max_rel_qss = 0.0
    t0 = time.time()
    for name in subset:
        cell = by_name_sqrt[name]
        fast = M.delta_r_of(cell, params, rtol=RTOL, atol=ATOL, n_eval=N_EVAL)
        ref = {}
        for virus, key in (("ebov", "L_ebov"), ("bdbv", "L_bdbv"), ("mock", "L_mock")):
            rr = w1.solve_qss_ode(cell, virus, params, rtol=QSS_REF_RTOL, atol=QSS_REF_ATOL, n_eval=N_EVAL)
            ref[key] = float(rr["L_isg"])
            max_rel_qss = max(max_rel_qss, rel_diff(fast[key], ref[key]))
        qss_ref_rows.append(
            {
                "cell_type": name,
                "L_mock_fast": float(fast["L_mock"]),
                "L_ebov_fast": float(fast["L_ebov"]),
                "L_bdbv_fast": float(fast["L_bdbv"]),
                "L_mock_qss_ref": ref["L_mock"],
                "L_ebov_qss_ref": ref["L_ebov"],
                "L_bdbv_qss_ref": ref["L_bdbv"],
                "DeltaR_fast": float(fast["DeltaR"]),
                "DeltaR_qss_ref": float(ref["L_bdbv"] - ref["L_ebov"]),
            }
        )
    qss_reference_check = {
        "description": "fast QSS (wp1_2_model.delta_r_of, rtol=1e-9, atol=1e-11, n_eval=145, LSODA) vs frozen WP1.1 reference QSS solver (wp1_1_ode_model.solve_qss_ode, rtol=1e-10, atol=1e-12, n_eval=145, Radau)",
        "cells": subset,
        "per_cell": qss_ref_rows,
        "max_rel_diff_L_isg": float(max_rel_qss),
        "pass_le_1e-8": bool(max_rel_qss <= 1e-8),
        "elapsed_s": round(time.time() - t0, 2),
    }
    print(f"  fast QSS vs WP1.1 solve_qss_ode on {len(subset)} cells: max rel diff L_isg = {max_rel_qss:.3e}", flush=True)

    # (d) full-ODE diagnostic: reproduce WP1.1 nominal TSV DeltaR on pdcs with solve_full_ode
    t0 = time.time()
    cell_pdcs = by_name_sqrt["pdcs"]
    fe = w1.solve_full_ode(cell_pdcs, "ebov", params)
    fb = w1.solve_full_ode(cell_pdcs, "bdbv", params)
    fm = w1.solve_full_ode(cell_pdcs, "mock", params)
    dr_full = float(fb["L_isg"] - fe["L_isg"])
    full_ode_diagnostic = {
        "cell_type": "pdcs",
        "L_mock_full_ode": float(fm["L_isg"]),
        "L_ebov_full_ode": float(fe["L_isg"]),
        "L_bdbv_full_ode": float(fb["L_isg"]),
        "DeltaR_full_ode": dr_full,
        "DeltaR_full_ode_minus_wp1_1_tsv": float(dr_full - float(nom_map["pdcs"].DeltaR)),
        "DeltaR_sqrt_qss_production": float(maps["sqrt"]["pdcs"]["DeltaR"]),
        "DeltaR_full_ode_minus_qss_production": float(dr_full - maps["sqrt"]["pdcs"]["DeltaR"]),
        "L_isg_rel_diff_full_vs_qss_nominal_kon_from_wp1_1_report": full_vs_qss_nominal,
        "note": "Reproduces the WP1.1 nominal TSV DeltaR for pdcs from the full 15-state ODE, confirming the TSV provenance is the full ODE (not the QSS reduction).",
    }
    print(
        f"  full-ODE diagnostic (pdcs): DeltaR_full={dr_full:.6f} vs TSV={float(nom_map['pdcs'].DeltaR):.6f} "
        f"(diff={full_ode_diagnostic['DeltaR_full_ode_minus_wp1_1_tsv']:.3e}), vs QSS prod={maps['sqrt']['pdcs']['DeltaR']:.6f} "
        f"({time.time()-t0:.1f}s)",
        flush=True,
    )

    # ---------------------------------------------------------------- gates
    no_nan = True
    for v in VARIANTS:
        for r in variant_rows[v]:
            for k in ("L_mock", "L_ebov", "L_bdbv", "DeltaR", "DeltaR_rel"):
                if not np.isfinite(r[k]):
                    no_nan = False
    gates = {
        "four_variants_each_154_cells": bool(all(len(variant_rows[v]) == 154 for v in VARIANTS)),
        "sqrt_profile_components_match_wp1_1_le_1e-12": bool(max_profile_diff <= 1e-12),
        "sqrt_fast_qss_matches_wp1_1_qss_reference_le_1e-8": bool(max_rel_qss <= 1e-8),
        "no_nan": bool(no_nan),
        "deltaR_zero_cells_are_both_receptor_zero_in_sqrt": bool(
            sorted(maps["sqrt"][c]["cell_type"] for c in both_zero) == sorted(r["cell_type"] for r in variant_rows["sqrt"] if r["DeltaR"] == 0.0)
        ),
    }
    all_gates = bool(all(gates.values()))

    # ---------------------------------------------------------------- write long TSV
    with OUT_TSV.open("w", encoding="utf-8", newline="\n") as fh:
        fh.write("\t".join(TSV_COLS) + "\n")
        for v in VARIANTS:
            for r in variant_rows[v]:
                fh.write("\t".join(repr(r[c]) if isinstance(r[c], float) else str(r[c]) for c in TSV_COLS) + "\n")

    summary = {
        "meta": {
            "wp": "WP1.2",
            "section": "3.4 HPA zero-count heterodimer sensitivity",
            "script": "wp1_2_heterodimer_sensitivity.py",
            "created_utc": datetime.now(timezone.utc).isoformat(),
            "python": sys.version.split()[0],
            "platform": sys.platform,
            "numpy": np.__version__,
            "scipy": scipy.__version__,
            "variants": list(VARIANTS),
            "variant_rules": M.RECEPTOR_VARIANTS,
            "receptor_variant_note": "pseudocount variants add eps to raw nCPM before the geometric mean and re-normalize by their own median of nonzero values; arithmetic uses 0.5*(x+y) normalized by its own median of nonzero values.",
            "production_tol": {"rtol": RTOL, "atol": ATOL, "n_eval": N_EVAL, "method": "LSODA"},
            "n_solves_total": int(154 * len(VARIANTS) * 3),
            "rank_method": "DeltaR descending, ties broken by cell_type ascending (rank 1 = highest DeltaR); top20/bottom20 use the same deterministic order",
            "metric_note": "DeltaR / DeltaR_rel are dimensionless relative antiviral-ISG exposure metrics, NOT viral titers and NOT human virulence (D-026).",
            "input_files": {
                "wp1_2_model.py": {"sha256": sha256_of(HERE / "wp1_2_model.py")},
                "wp1_2_workers.py": {"sha256": sha256_of(HERE / "wp1_2_workers.py")},
                "wp1_1_ode_model.py": {"sha256": sha256_of(HERE / "wp1_1_ode_model.py")},
                "wp1_1_nominal_154cells.tsv": {"sha256": sha256_of(WP11_TSV)},
                "wp1_1_verification_report.json": {"sha256": sha256_of(WP11_REPORT)},
            },
            "output_files": {"cells_tsv": str(OUT_TSV), "summary_json": str(OUT_JSON)},
            "elapsed_s": None,
        },
        "per_variant": per_variant,
        "zero_counts": zero_counts,
        "key_cells": key_cells,
        "rank_changes_sqrt_vs_pseudocount_0.05_top10": top_rank_changes,
        "validation": {
            "sqrt_profile_components": profile_check,
            "wp1_1_nominal_tsv_comparison": tsv_comparison,
            "qss_reference_check": qss_reference_check,
            "full_ode_diagnostic": full_ode_diagnostic,
        },
        "gates": gates,
        "all_gates_pass": all_gates,
        "interpretation_limits": [
            "DeltaR is a relative antiviral-ISG exposure metric in an uncalibrated ODE model, not a viral titer (D-026).",
            "Zero-count HPA cells are measurement-dropout candidates; the four variants bracket plausible receptor-combination rules and are a sensitivity check only, not an imputation recommendation.",
            "Spearman rho vs frozen delta_frozen is a nominal single-point descriptive readout, not a fitted prediction.",
        ],
    }
    summary["meta"]["elapsed_s"] = round(time.time() - t_start, 2)
    OUT_JSON.write_text(json.dumps(json_safe(summary), ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"  wrote {OUT_TSV.name} ({OUT_TSV.stat().st_size} B, {len(VARIANTS)*154} data rows) and {OUT_JSON.name} ({OUT_JSON.stat().st_size} B)", flush=True)
    print(f"  gates: {json.dumps(gates)}", flush=True)
    print(f"  ALL_GATES_PASS={all_gates}  elapsed={time.time()-t_start:.1f}s", flush=True)
    print("[wp1_2_heterodimer_sensitivity] done", flush=True)
    return 0 if all_gates else 1


if __name__ == "__main__":
    raise SystemExit(main())
