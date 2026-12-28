#!/usr/bin/env python3
"""
WP1.2 SPEC section 3.1 -- Literature affinity calibration and Kd-uncertainty propagation.

Inputs (all read-only):
  parameters_wp1_1.json   Schwarz et al. 2017 (PMID 27974555) six VP24/importin-alpha Kd +- SD,
                          Xu et al. 2014 (PMID 25121748) Kd_pstat1 nominal 5000 nM
  wp1_2_model.py, wp1_2_workers.py, wp1_1_ode_model.py  (shared model layer, read-only)

Outputs (new files, written next to this script):
  wp1_2_affinity_calibration.json
  wp1_2_affinity_calibration_cells.tsv

Units / semantics: DeltaR = L_isg(bdbv) - L_isg(ebov) is a dimensionless relative
antiviral-ISG exposure metric, NOT a viral titer and NOT human virulence (D-026).

Deterministic: seeds 20261220 (Kd Monte-Carlo) and 20261221 (per-cell Kd draws).
"""
from __future__ import annotations

import concurrent.futures as cf
import dataclasses
import hashlib
import itertools
import json
import math
import pathlib
import re
import sys
import time
from datetime import datetime, timezone

import numpy as np
import scipy
from scipy.stats import truncnorm

HERE = pathlib.Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import wp1_1_ode_model as w1  # noqa: E402
import wp1_2_model as M  # noqa: E402
import wp1_2_workers as W  # noqa: E402

SEED = 20261220
CELL_SEED = 20261221
N_MC = 10_000
N_KD_DRAWS = 1_000
SUBTYPES = ("KPNA1", "KPNA5", "KPNA6")
ANCHOR_CELLS = ("pdcs", "enterocytes", "retinal pigment epithelial cells", "urothelial cells")
MEDIAN_CELL = "median_cell_154"
RTOL, ATOL, N_EVAL = 1e-9, 1e-11, 145
MAX_WORKERS = 4
CHUNK = 250
KD_PSTAT1_SCAN_NM = (1000.0, 2500.0, 5000.0, 10000.0)
OUT_JSON = HERE / "wp1_2_affinity_calibration.json"
OUT_TSV = HERE / "wp1_2_affinity_calibration_cells.tsv"
PARAMS_JSON = HERE / "parameters_wp1_1.json"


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


def stats(a) -> dict:
    a = np.asarray(a, dtype=float)
    if a.size == 0:
        raise RuntimeError("empty stats array")
    return {
        "n": int(a.size),
        "mean": float(np.mean(a)),
        "sd": float(np.std(a, ddof=1)) if a.size > 1 else 0.0,
        "median": float(np.median(a)),
        "q025": float(np.quantile(a, 0.025)),
        "q975": float(np.quantile(a, 0.975)),
        "min": float(np.min(a)),
        "max": float(np.max(a)),
    }


def parse_kd_mean_sd(source: str) -> dict[str, tuple[float, float]]:
    """Parse 'KPNA1=13.3+-3.9' style provenance strings from parameters_wp1_1.json."""
    out: dict[str, tuple[float, float]] = {}
    for m in re.finditer(r"(KPNA[156])=([0-9]+(?:\.[0-9]+)?)\+-([0-9]+(?:\.[0-9]+)?)", source):
        out[m.group(1)] = (float(m.group(2)), float(m.group(3)))
    return out


def truncnorm_positive_draws(rng: np.random.Generator, mean: list[float], sd: list[float], n: int) -> np.ndarray:
    """Independent normal(mu_j, sd_j) draws truncated to > 0, shape (n, 3), subtype order KPNA1/5/6."""
    out = np.empty((n, 3), dtype=float)
    for j in range(3):
        mu, sg = float(mean[j]), float(sd[j])
        out[:, j] = truncnorm.rvs(
            a=(0.0 - mu) / sg, b=np.inf, loc=mu, scale=sg, size=n, random_state=rng
        )
    return out


def ordering_stats(kappa: np.ndarray) -> dict:
    k1, k5, k6 = kappa[:, 0], kappa[:, 1], kappa[:, 2]
    out = {
        "P_kappa6_gt_kappa1_gt_kappa5": float(np.mean((k6 > k1) & (k1 > k5))),
        "P_kappa6_is_max": float(np.mean((k6 > k1) & (k6 > k5))),
        "P_kappa5_is_min": float(np.mean((k5 < k1) & (k5 < k6))),
        "P_kappa6_gt_kappa1": float(np.mean(k6 > k1)),
        "P_kappa1_gt_kappa5": float(np.mean(k1 > k5)),
        "P_kappa6_gt_kappa5": float(np.mean(k6 > k5)),
    }
    perms: dict[str, float] = {}
    for perm in itertools.permutations(SUBTYPES):
        ia = [SUBTYPES.index(p) for p in perm]
        a, b, c = kappa[:, ia[0]], kappa[:, ia[1]], kappa[:, ia[2]]
        perms[">".join(perm)] = float(np.mean((a > b) & (b > c)))
    out["all_strict_permutations"] = perms
    out["sum_of_strict_permutation_probs"] = float(sum(perms.values()))
    return out


def main() -> int:
    t_start = time.time()
    print("[wp1_2_affinity_calibration] start", flush=True)

    pj = json.loads(PARAMS_JSON.read_text(encoding="utf-8"))
    kd_e_mean = [float(x) for x in pj["kd_vp24_ebov_nM"]["value"]]
    kd_b_mean = [float(x) for x in pj["kd_vp24_bdbv_nM"]["value"]]
    e_parsed = parse_kd_mean_sd(pj["kd_vp24_ebov_nM"]["source"])
    b_parsed = parse_kd_mean_sd(pj["kd_vp24_bdbv_nM"]["source"])
    kd_e_sd: list[float] = []
    kd_b_sd: list[float] = []
    for j, st in enumerate(SUBTYPES):
        if st not in e_parsed or st not in b_parsed:
            raise RuntimeError(f"could not parse SD for {st} from parameters_wp1_1.json source strings")
        if abs(e_parsed[st][0] - kd_e_mean[j]) > 1e-9 or abs(b_parsed[st][0] - kd_b_mean[j]) > 1e-9:
            raise RuntimeError(f"parsed mean != value for {st}: {e_parsed[st]} / {b_parsed[st]}")
        kd_e_sd.append(float(e_parsed[st][1]))
        kd_b_sd.append(float(b_parsed[st][1]))
    kd_pstat1_nominal = float(pj["kd_pstat1_nM"]["value"])
    print(f"  Kd(ebov) mean={kd_e_mean} sd={kd_e_sd}", flush=True)
    print(f"  Kd(bdbv) mean={kd_b_mean} sd={kd_b_sd}", flush=True)
    print(f"  Kd_pstat1 nominal={kd_pstat1_nominal} nM", flush=True)

    # ------------------------------------------------------------------ analytic nominal
    kappa_nom = np.array([kd_b_mean[j] / kd_e_mean[j] for j in range(3)], dtype=float)
    mdp_nom = (np.sqrt(kappa_nom) - 1.0) / (np.sqrt(kappa_nom) + 1.0)
    analytic = {
        "kappa": {st: float(kappa_nom[j]) for j, st in enumerate(SUBTYPES)},
        "max_delta_phi": {st: float(mdp_nom[j]) for j, st in enumerate(SUBTYPES)},
        "formula": "kappa_i = Kd_bdbv_i / Kd_ebov_i ; max_delta_phi_i = (sqrt(kappa_i)-1)/(sqrt(kappa_i)+1)",
        "ordering_descending": [SUBTYPES[i] for i in np.argsort(-kappa_nom)],
    }
    # consistency with the frozen WP1.1 parameters file (rounded to 4 dp there)
    pj_analytic = pj["analytical_max_escape_diff"]
    cmp_kappa = {st: abs(analytic["kappa"][st] - float(pj_analytic[st]["kappa_ratio"])) for st in SUBTYPES}
    cmp_mdp = {st: abs(analytic["max_delta_phi"][st] - float(pj_analytic[st]["max_delta_phi"])) for st in SUBTYPES}
    analytic["params_json_comparison"] = {
        "kappa_abs_diff_vs_json_4dp": cmp_kappa,
        "max_delta_phi_abs_diff_vs_json_4dp": cmp_mdp,
        "max_kappa_abs_diff": float(max(cmp_kappa.values())),
        "max_max_delta_phi_abs_diff": float(max(cmp_mdp.values())),
        "rounded_4dp_equal": bool(
            all(abs(round(analytic["kappa"][st], 4) - float(pj_analytic[st]["kappa_ratio"])) < 1e-12 for st in SUBTYPES)
            and all(abs(round(analytic["max_delta_phi"][st], 4) - float(pj_analytic[st]["max_delta_phi"])) < 1e-12 for st in SUBTYPES)
        ),
    }
    print(f"  analytic kappa={analytic['kappa']} max_delta_phi={analytic['max_delta_phi']}", flush=True)

    # ------------------------------------------------------------------ Kd Monte-Carlo (n=10,000)
    rng = np.random.default_rng(SEED)
    draws_e = truncnorm_positive_draws(rng, kd_e_mean, kd_e_sd, N_MC)
    draws_b = truncnorm_positive_draws(rng, kd_b_mean, kd_b_sd, N_MC)
    if not (np.all(draws_e > 0.0) and np.all(draws_b > 0.0)):
        raise RuntimeError("truncated-normal draws unexpectedly contain non-positive values")
    kappa = draws_b / draws_e
    mdp = (np.sqrt(kappa) - 1.0) / (np.sqrt(kappa) + 1.0)
    mdp_check = np.abs(mdp - ((np.sqrt(kappa) - 1.0) / (np.sqrt(kappa) + 1.0)))
    print(f"  MC n={N_MC} draws done ({time.time()-t_start:.1f}s)", flush=True)

    kappa_stats = {}
    mdp_stats = {}
    for j, st in enumerate(SUBTYPES):
        s = stats(kappa[:, j])
        s["nominal"] = float(kappa_nom[j])
        s["q025_over_nominal"] = s["q025"] / s["nominal"]
        s["q975_over_nominal"] = s["q975"] / s["nominal"]
        kappa_stats[st] = s
        s2 = stats(mdp[:, j])
        s2["nominal"] = float(mdp_nom[j])
        mdp_stats[st] = s2

    ord_kappa = ordering_stats(kappa)
    ord_mdp = ordering_stats(mdp)
    # the ordering of max_delta_phi must equal the ordering of kappa in every draw (monotone transform)
    order_ident = bool(
        np.array_equal(np.argsort(kappa, axis=1), np.argsort(mdp, axis=1))
    )
    print(
        "  ordering: P(6>1>5)={:.4f} P(6 max)={:.4f} P(5 min)={:.4f}".format(
            ord_kappa["P_kappa6_gt_kappa1_gt_kappa5"],
            ord_kappa["P_kappa6_is_max"],
            ord_kappa["P_kappa5_is_min"],
        ),
        flush=True,
    )
    print(f"  ordering identical between kappa and max_delta_phi: {order_ident}", flush=True)

    # ------------------------------------------------------------------ Kd error -> model propagation
    profiles, audit_sqrt = M.load_hpa_cell_profiles_variant(None, "sqrt")
    by_name = {c.cell_type: c for c in profiles}
    median_cell = M.make_median_cell(profiles)
    cells: dict[str, object] = {MEDIAN_CELL: median_cell}
    for name in ANCHOR_CELLS:
        if name not in by_name:
            raise RuntimeError(f"anchor cell not found in HPA 154: {name}")
        cells[name] = by_name[name]
    cell_order = [MEDIAN_CELL] + list(ANCHOR_CELLS)
    params_nom = w1.ModelParams()

    nominal: dict[str, dict] = {}
    for name in cell_order:
        r = M.delta_r_of(cells[name], params_nom, rtol=RTOL, atol=ATOL, n_eval=N_EVAL)
        nominal[name] = {
            "L_mock": float(r["L_mock"]),
            "L_ebov": float(r["L_ebov"]),
            "L_bdbv": float(r["L_bdbv"]),
            "DeltaR": float(r["DeltaR"]),
            "DeltaR_rel": float(r["DeltaR_rel"]),
        }
    print(f"  nominal DeltaR: " + ", ".join(f"{n}={nominal[n]['DeltaR']:.3f}" for n in cell_order), flush=True)

    rng2 = np.random.default_rng(CELL_SEED)
    kd_draw_e = truncnorm_positive_draws(rng2, kd_e_mean, kd_e_sd, N_KD_DRAWS)
    kd_draw_b = truncnorm_positive_draws(rng2, kd_b_mean, kd_b_sd, N_KD_DRAWS)
    if not (np.all(kd_draw_e > 0.0) and np.all(kd_draw_b > 0.0)):
        raise RuntimeError("cell-layer Kd draws unexpectedly non-positive")

    tasks = []
    for name in cell_order:
        for d in range(N_KD_DRAWS):
            tasks.append(
                {
                    "cell": name,
                    "kd_ebov": [float(x) for x in kd_draw_e[d]],
                    "kd_bdbv": [float(x) for x in kd_draw_b[d]],
                }
            )
    chunks = [tasks[i : i + CHUNK] for i in range(0, len(tasks), CHUNK)]
    print(f"  dispatching {len(tasks)} Kd-draw tasks in {len(chunks)} chunks on {MAX_WORKERS} workers", flush=True)

    results: list[dict] = []
    t_prop = time.time()
    with cf.ProcessPoolExecutor(max_workers=MAX_WORKERS) as ex:
        for part in ex.map(W.worker_kd_draws, chunks):
            results.extend(part)
    print(f"  Kd propagation done: {len(results)} results in {time.time()-t_prop:.1f}s", flush=True)

    by_cell: dict[str, list[float]] = {name: [] for name in cell_order}
    for rec in results:
        by_cell[rec["cell"]].append(float(rec["DeltaR"]))
    for name in cell_order:
        if len(by_cell[name]) != N_KD_DRAWS:
            raise RuntimeError(f"expected {N_KD_DRAWS} draws for {name}, got {len(by_cell[name])}")
        if not np.all(np.isfinite(np.asarray(by_cell[name], float))):
            raise RuntimeError(f"non-finite DeltaR in Kd propagation for {name}")

    per_cell: dict[str, dict] = {}
    tsv_rows: list[dict] = []
    for name in cell_order:
        arr = np.asarray(by_cell[name], dtype=float)
        l_mock = nominal[name]["L_mock"]
        dr_nom = nominal[name]["DeltaR"]
        dr_rel = arr / max(l_mock, 1e-12)
        s = stats(arr)
        s_rel = stats(dr_rel)
        if dr_nom != 0.0:
            rel_dev = (arr - dr_nom) / dr_nom
            rel_dev_stats = stats(rel_dev)
        else:
            # degenerate anchor cell (both receptor sensitivities are 0 -> DeltaR === 0 for all draws):
            # relative deviation is undefined (0/0) and reported as null, not NaN.
            rel_dev_stats = {"n": int(arr.size), "median": None, "q025": None, "q975": None, "min": None, "max": None}
        entry = {
            "cell": name,
            "n_draws": int(arr.size),
            "L_mock_nominal": float(l_mock),
            "DeltaR_nominal": float(dr_nom),
            "DeltaR_rel_nominal": float(nominal[name]["DeltaR_rel"]),
            "DeltaR_median": s["median"],
            "DeltaR_q025": s["q025"],
            "DeltaR_q975": s["q975"],
            "DeltaR_mean": s["mean"],
            "DeltaR_sd": s["sd"],
            "DeltaR_min": s["min"],
            "DeltaR_max": s["max"],
            "DeltaR_rel_median": s_rel["median"],
            "DeltaR_rel_q025": s_rel["q025"],
            "DeltaR_rel_q975": s_rel["q975"],
            "P_DeltaR_gt_0": float(np.mean(arr > 0.0)),
            "P_DeltaR_eq_0": float(np.mean(arr == 0.0)),
            "P_DeltaR_lt_0": float(np.mean(arr < 0.0)),
            "rel_dev_median": rel_dev_stats["median"],
            "rel_dev_q025": rel_dev_stats["q025"],
            "rel_dev_q975": rel_dev_stats["q975"],
            "rel_dev_min": rel_dev_stats["min"],
            "rel_dev_max": rel_dev_stats["max"],
        }
        per_cell[name] = entry
        tsv_rows.append(entry)

    print("  per-cell Kd propagation summary (DeltaR: median [q025, q975], P(>0)):", flush=True)
    for name in cell_order:
        e = per_cell[name]
        rel_txt = "n/a (nominal DeltaR=0)" if e["rel_dev_median"] is None else f"{e['rel_dev_median']:+.4f}"
        print(
            f"    {name:<34s} nom={e['DeltaR_nominal']:8.3f} med={e['DeltaR_median']:8.3f} "
            f"[{e['DeltaR_q025']:8.3f}, {e['DeltaR_q975']:8.3f}] P>0={e['P_DeltaR_gt_0']:.4f} "
            f"rel_dev_med={rel_txt}",
            flush=True,
        )

    # ------------------------------------------------------------------ Kd_pstat1 ordinal scan
    pst_scan_per_cell: dict[str, list[dict]] = {name: [] for name in cell_order}
    pst_nominal_diff = 0.0
    pst_max_abs_frac = 0.0
    for v in KD_PSTAT1_SCAN_NM:
        p2 = dataclasses.replace(w1.ModelParams(), kd_pstat1_nM=float(v))
        for name in cell_order:
            r = M.delta_r_of(cells[name], p2, rtol=RTOL, atol=ATOL, n_eval=N_EVAL)
            dr = float(r["DeltaR"])
            dr_nom = nominal[name]["DeltaR"]
            if dr_nom != 0.0:
                frac = (dr - dr_nom) / dr_nom
                pct = 100.0 * frac
                pst_max_abs_frac = max(pst_max_abs_frac, abs(frac))
            else:
                # degenerate anchor (DeltaR === 0 at every Kd_pstat1): relative change undefined -> null
                frac = None
                pct = None
            if abs(v - kd_pstat1_nominal) < 1e-12:
                pst_nominal_diff = max(pst_nominal_diff, abs(dr - dr_nom))
            pst_scan_per_cell[name].append(
                {
                    "kd_pstat1_nM": float(v),
                    "L_mock": float(r["L_mock"]),
                    "L_ebov": float(r["L_ebov"]),
                    "L_bdbv": float(r["L_bdbv"]),
                    "DeltaR": dr,
                    "DeltaR_rel": float(r["DeltaR_rel"]),
                    "DeltaR_frac_change_vs_nominal": frac,
                    "DeltaR_pct_change_vs_nominal": pct,
                }
            )
    print(
        f"  Kd_pstat1 scan done: max |frac change| vs nominal = {pst_max_abs_frac:.6f}, "
        f"nominal-point consistency max abs diff = {pst_nominal_diff:.3e}",
        flush=True,
    )
    for name in cell_order:
        parts = []
        for e in pst_scan_per_cell[name]:
            if e["DeltaR_pct_change_vs_nominal"] is None:
                parts.append(f"{e['kd_pstat1_nM']:.0f}nM:n/a")
            else:
                parts.append(f"{e['kd_pstat1_nM']:.0f}nM:{e['DeltaR_pct_change_vs_nominal']:+.3f}%")
        print(f"    {name:<34s} " + " ".join(parts), flush=True)

    # ------------------------------------------------------------------ gates
    def _all_finite_or_none(obj) -> bool:
        if isinstance(obj, dict):
            return all(_all_finite_or_none(v) for v in obj.values())
        if isinstance(obj, (list, tuple)):
            return all(_all_finite_or_none(v) for v in obj)
        if isinstance(obj, float):
            return bool(np.isfinite(obj))
        return True

    gates = {
        "n_mc_eq_10000": bool(N_MC == 10_000 and kappa.shape[0] == 10_000),
        "n_kd_draws_eq_1000_per_cell": bool(all(per_cell[n]["n_draws"] == 1_000 for n in cell_order)),
        "all_kd_draws_positive": bool(np.all(draws_e > 0) and np.all(draws_b > 0) and np.all(kd_draw_e > 0) and np.all(kd_draw_b > 0)),
        "no_nan_in_cell_layer": bool(_all_finite_or_none(per_cell) and _all_finite_or_none(pst_scan_per_cell)),
        "analytic_formula_consistent": bool(
            float(np.max(mdp_check)) < 1e-15
            and analytic["params_json_comparison"]["rounded_4dp_equal"]
            and order_ident
        ),
        "ordering_matches_analytic_ordering": bool(
            analytic["ordering_descending"] == ["KPNA6", "KPNA1", "KPNA5"]
            and abs(ord_kappa["sum_of_strict_permutation_probs"] - 1.0) < 1e-9
            and abs(ord_mdp["sum_of_strict_permutation_probs"] - 1.0) < 1e-9
        ),
        "kd_pstat1_nominal_point_reproduces_nominal": bool(pst_nominal_diff <= 1e-9),
    }
    all_gates = bool(all(gates.values()))

    # ------------------------------------------------------------------ write outputs
    out = {
        "meta": {
            "wp": "WP1.2",
            "section": "3.1 affinity calibration",
            "script": "wp1_2_affinity_calibration.py",
            "created_utc": datetime.now(timezone.utc).isoformat(),
            "python": sys.version.split()[0],
            "platform": sys.platform,
            "numpy": np.__version__,
            "scipy": scipy.__version__,
            "seed": SEED,
            "cell_seed": CELL_SEED,
            "n_mc": N_MC,
            "n_kd_draws_per_cell": N_KD_DRAWS,
            "quantile_method": "numpy.quantile linear (default)",
            "production_tol": {"rtol": RTOL, "atol": ATOL, "n_eval": N_EVAL, "method": "LSODA"},
            "metric_note": "DeltaR / DeltaR_rel are dimensionless relative antiviral-ISG exposure metrics, NOT viral titers and NOT human virulence (D-026).",
            "input_files": {
                "parameters_wp1_1.json": {"path": str(PARAMS_JSON), "sha256": sha256_of(PARAMS_JSON)},
            },
            "elapsed_s": None,
        },
        "kd_inputs": {
            "subtypes": list(SUBTYPES),
            "kd_vp24_ebov_nM": {
                "mean": kd_e_mean, "sd": kd_e_sd,
                "source": pj["kd_vp24_ebov_nM"]["source"],
            },
            "kd_vp24_bdbv_nM": {
                "mean": kd_b_mean, "sd": kd_b_sd,
                "source": pj["kd_vp24_bdbv_nM"]["source"],
            },
            "kd_pstat1_nM": {
                "nominal": kd_pstat1_nominal,
                "scan": list(KD_PSTAT1_SCAN_NM),
                "source": pj["kd_pstat1_nM"]["source"],
            },
            "sampling": "independent normal(mean, sd) truncated to > 0 (scipy.stats.truncnorm a=-mu/sd, b=+inf)",
            "draw_order": "ebov KPNA1,KPNA5,KPNA6 then bdbv KPNA1,KPNA5,KPNA6 (single Generator seeded with `seed`); cell-layer draws use a second Generator seeded with `cell_seed`, shared across all five cells (common random numbers)",
        },
        "analytic_nominal": analytic,
        "kappa_mc": kappa_stats,
        "max_delta_phi_mc": mdp_stats,
        "ordering_probability": {
            "kappa": ord_kappa,
            "max_delta_phi": ord_mdp,
            "max_delta_phi_ordering_identical_to_kappa_every_draw": order_ident,
            "analytic_nominal_ordering_descending": analytic["ordering_descending"],
            "analytic_nominal_order_is_k6_gt_k1_gt_k5": bool(analytic["ordering_descending"] == ["KPNA6", "KPNA1", "KPNA5"]),
        },
        "cell_kd_propagation": {
            "cells": cell_order,
            "kd_draws_shared_across_cells": True,
            "note": "L_mock is Kd-independent and was NOT recomputed per draw; DeltaR_rel = DeltaR_draw / L_mock_nominal. rel_dev = (DeltaR_draw - DeltaR_nominal) / DeltaR_nominal.",
            "per_cell": per_cell,
            "ranking_by_median_DeltaR": [n for n in sorted(cell_order, key=lambda x: -per_cell[x]["DeltaR_median"])],
        },
        "kd_pstat1_scan": {
            "values_nM": list(KD_PSTAT1_SCAN_NM),
            "nominal_nM": kd_pstat1_nominal,
            "use_celltype_stat1": True,
            "note": "nominal ModelParams with kd_pstat1_nM replaced; production tolerances; DeltaR_frac_change_vs_nominal = DeltaR(v)/DeltaR(5000 nM) - 1.",
            "per_cell": pst_scan_per_cell,
            "max_abs_DeltaR_frac_change_vs_nominal": float(pst_max_abs_frac),
            "nominal_point_reproduces_nominal_max_abs_diff": float(pst_nominal_diff),
        },
        "gates": gates,
        "all_gates_pass": all_gates,
        "interpretation_limits": [
            "Kd values are in vitro binding measurements (Schwarz 2017) at nominal face value; the truncated-normal error model is an approximation of the reported +- SD.",
            "DeltaR is a relative antiviral-ISG exposure metric in an uncalibrated ODE model; it is not a viral titer or a virulence readout (D-026).",
            "Cell-layer Kd draws share common random numbers across cells, so per-cell intervals are paired by construction.",
        ],
    }

    tsv_cols = [
        "cell", "n_draws", "L_mock_nominal", "DeltaR_nominal", "DeltaR_rel_nominal",
        "DeltaR_median", "DeltaR_q025", "DeltaR_q975", "DeltaR_mean", "DeltaR_sd",
        "DeltaR_min", "DeltaR_max", "DeltaR_rel_median", "DeltaR_rel_q025", "DeltaR_rel_q975",
        "P_DeltaR_gt_0", "P_DeltaR_eq_0", "P_DeltaR_lt_0",
        "rel_dev_median", "rel_dev_q025", "rel_dev_q975", "rel_dev_min", "rel_dev_max",
    ]
    def _tsv_cell(v) -> str:
        if v is None:
            return ""
        return repr(v) if isinstance(v, float) else str(v)

    with OUT_TSV.open("w", encoding="utf-8", newline="\n") as fh:
        fh.write("\t".join(tsv_cols) + "\n")
        for row in tsv_rows:
            fh.write("\t".join(_tsv_cell(row[c]) for c in tsv_cols) + "\n")

    out["meta"]["elapsed_s"] = round(time.time() - t_start, 2)
    OUT_JSON.write_text(json.dumps(json_safe(out), ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"  wrote {OUT_JSON.name} ({OUT_JSON.stat().st_size} B) and {OUT_TSV.name} ({OUT_TSV.stat().st_size} B)", flush=True)
    print(f"  gates: {json.dumps(gates)}", flush=True)
    print(f"  ALL_GATES_PASS={all_gates}  elapsed={time.time()-t_start:.1f}s", flush=True)
    print("[wp1_2_affinity_calibration] done", flush=True)
    return 0 if all_gates else 1


if __name__ == "__main__":
    raise SystemExit(main())
