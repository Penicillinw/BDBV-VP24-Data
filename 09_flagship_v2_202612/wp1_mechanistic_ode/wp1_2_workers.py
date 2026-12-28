#!/usr/bin/env python3
"""
WP1.2 module-level workers (importable by concurrent.futures.ProcessPoolExecutor
under spawn on Windows). Never defines __main__ logic.
"""
from __future__ import annotations

import dataclasses
import numpy as np

import wp1_2_model as M
import wp1_1_ode_model as w1

_CACHE: dict[str, object] = {}


def get_profiles():
    if "profiles" not in _CACHE:
        prof, _ = M.load_hpa_cell_profiles_variant(None, "sqrt")
        _CACHE["profiles"] = prof
    return _CACHE["profiles"]


def get_cell(name: str):
    cache = _CACHE
    if name == "median_cell_154":
        key = "cell::median_cell_154"
        if key not in cache:
            cache[key] = M.make_median_cell(get_profiles())
        return cache[key]
    key = "cell::" + name
    if key not in cache:
        for c in get_profiles():
            if c.cell_type == name:
                cache[key] = c
                break
        else:
            raise KeyError(f"cell not found: {name}")
    return cache[key]


def worker_unit_vectors(args):
    """
    args = (ids, u_rows, names, cell_name)
      ids: list[int] sample ids
      u_rows: list[list[float]] unit-hypercube vectors (same length as names)
    Returns list of [id, L_mock, L_ebov, L_bdbv, DeltaR, DeltaR_rel].
    """
    ids, u_rows, names, cell_name = args
    cell = get_cell(cell_name)
    out = []
    for sid, u in zip(ids, u_rows):
        cell2, params = M.apply_vector_full(np.asarray(u, dtype=float), names, cell)
        r = M.delta_r_of(cell2, params, rtol=1e-9, atol=1e-11, n_eval=145, need_mock=True)
        out.append([int(sid), r["L_mock"], r["L_ebov"], r["L_bdbv"], r["DeltaR"], r["DeltaR_rel"]])
    return out


def worker_phase_points(tasks):
    """
    tasks: list of dicts with keys
      cell, kappa_scale, kpna_scale, tone_scale, feedback_scale, need_mock
    Returns list of dicts with keys: cell, kappa_scale, kpna_scale, tone_scale, feedback_scale,
      L_mock, L_ebov, L_bdbv, DeltaR, DeltaR_rel
    """
    base_params = w1.ModelParams()
    out = []
    for t in tasks:
        cell = get_cell(t["cell"])
        cell2, params2 = M.apply_phase_axes(
            cell,
            base_params,
            kappa_scale=float(t.get("kappa_scale", 1.0)),
            kpna_scale=float(t.get("kpna_scale", 1.0)),
            tone_scale=float(t.get("tone_scale", 1.0)),
            feedback_scale=float(t.get("feedback_scale", 1.0)),
        )
        r = M.delta_r_of(cell2, params2, rtol=1e-9, atol=1e-11, n_eval=145, need_mock=bool(t.get("need_mock", False)))
        out.append(
            {
                "cell": t["cell"],
                "kappa_scale": float(t.get("kappa_scale", 1.0)),
                "kpna_scale": float(t.get("kpna_scale", 1.0)),
                "tone_scale": float(t.get("tone_scale", 1.0)),
                "feedback_scale": float(t.get("feedback_scale", 1.0)),
                "L_mock": r.get("L_mock", float("nan")),
                "L_ebov": r["L_ebov"],
                "L_bdbv": r["L_bdbv"],
                "DeltaR": r["DeltaR"],
                "DeltaR_rel": r.get("DeltaR_rel", float("nan")),
            }
        )
    return out


def worker_kd_draws(tasks):
    """
    tasks: list of dicts {cell, kd_ebov: [3], kd_bdbv: [3]}
    Returns list of dicts {cell, DeltaR, L_ebov, L_bdbv}
    (mock is Kd-independent and is NOT recomputed here).
    """
    base = w1.ModelParams()
    out = []
    for t in tasks:
        cell = get_cell(t["cell"])
        p2 = dataclasses.replace(
            base,
            kd_vp24_ebov_nM=tuple(float(x) for x in t["kd_ebov"]),
            kd_vp24_bdbv_nM=tuple(float(x) for x in t["kd_bdbv"]),
        )
        se = M.solve_qss_fast(cell, "ebov", p2, rtol=1e-9, atol=1e-11, n_eval=145)
        sb = M.solve_qss_fast(cell, "bdbv", p2, rtol=1e-9, atol=1e-11, n_eval=145)
        out.append({"cell": t["cell"], "L_ebov": se["L_isg"], "L_bdbv": sb["L_isg"], "DeltaR": sb["L_isg"] - se["L_isg"]})
    return out
