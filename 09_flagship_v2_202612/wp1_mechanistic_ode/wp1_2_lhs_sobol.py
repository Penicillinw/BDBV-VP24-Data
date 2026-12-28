#!/usr/bin/env python3
"""
WP1.2-A: 10,000-sample 29-dim Latin hypercube global sensitivity + Spearman PRCC
+ Saltelli/Sobol first-order/total-order indices + Ishigami estimator self-check.

Frozen contract: analysis/flagship_v2_20261219/wp1_mechanistic_ode/WP1_2_SPEC.md
  section 3.2 (this subtask) and section 4 gates 3, 4, 5.
Read-only dependencies: wp1_1_ode_model.py, wp1_2_model.py, wp1_2_workers.py.
(worker_unit_vectors now uses M.apply_vector_full so the three host pool / priming
scales also propagate into the per-sample cell profile; see summary["structural_zero"].)

Outputs (new files, written next to this script):
  wp1_2_lhs_10k_samples.tsv     sample_id + 29 physical parameter values (M.phi_of)
  wp1_2_lhs_10k_outputs.tsv     sample_id, L_mock, L_ebov, L_bdbv, DeltaR, DeltaR_rel
  wp1_2_lhs_prcc.tsv            29-parameter Spearman PRCC (other 28 controlled) per
                                output + two-sided p (t approximation) + rank
  wp1_2_sobol_indices.tsv       10-parameter S1/ST + bootstrap 95% CI for DeltaR, DeltaR_rel
  wp1_2_sobol_validator.json    Ishigami (N=4096) estimator self-check
  wp1_2_lhs_sobol_summary.json  design, LHS distribution summary, P(DeltaR>0),
                                failure counts, runtimes, seeds

Scientific boundary (D-026): every number produced here is a dimensionless relative
antiviral-ISG exposure metric, not an absolute viral measurement and not a clinical
endpoint.

Run:
  python analysis/flagship_v2_20261219/wp1_mechanistic_ode/wp1_2_lhs_sobol.py
  python analysis/flagship_v2_20261219/wp1_mechanistic_ode/wp1_2_lhs_sobol.py --smoke
"""
from __future__ import annotations

import argparse
import concurrent.futures as cf
import dataclasses
import hashlib
import json
import math
import pathlib
import platform
import sys
import time
from datetime import datetime, timezone
from typing import Any

import numpy as np
from scipy.stats import kstest, rankdata, spearmanr
from scipy.stats import t as student_t

HERE = pathlib.Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import wp1_1_ode_model as w1  # noqa: E402
import wp1_2_model as M  # noqa: E402
import wp1_2_workers as W  # noqa: E402

# ---------------------------------------------------------------------------
# Frozen design constants (all seeds fixed; no unseeded randomness anywhere)
# ---------------------------------------------------------------------------
CELL_NAME = "median_cell_154"
LHS_N = 10_000
LHS_SEED = 20261220
N_WORKERS = 4
CHUNK_SIZE = 50
SOLVER = {"rtol": 1e-9, "atol": 1e-11, "n_eval": 145, "method": "LSODA"}

# Pre-declared 10-parameter Sobol set, fixed order (WP1_2_SPEC.md section 3.2).
SOBOL_PARAM_NAMES = [
    "kd_bdbv_scale",
    "kpna_pool_scale",
    "sigma_v_scale",
    "kd_pstat1_scale",
    "rho_stab",
    "k_phos_scale",
    "eta_socs1",
    "eta_usp18",
    "delta_v_free_scale",
    "stat1_pool_scale",
]
SOBOL_N = 1024
SOBOL_D = len(SOBOL_PARAM_NAMES)
SOBOL_SEED_A = 20261221
SOBOL_SEED_B = 20261222
SOBOL_BOOT_N = 1000
SOBOL_BOOT_SEED = 20261223  # + output index (DeltaR -> 20261223, DeltaR_rel -> 20261224)

# Ishigami estimator self-check: N = 4096 (SPEC section 3.2 / gate 3), same estimators.
ISHIGAMI_N = 4096
ISHIGAMI_SEED_A = 20261303
ISHIGAMI_SEED_B = 20261304
ISHIGAMI_BOOT_N = 1000
ISHIGAMI_BOOT_SEED = 20261305
ISHIGAMI_TRUE_S1 = [0.3139, 0.4424, 0.0]
ISHIGAMI_TRUE_ST = [0.5576, 0.4424, 0.2439]
SOBOL_GATE_TOL = 0.05

LHS_OUTPUT_COLUMNS = ["L_mock", "L_ebov", "L_bdbv", "DeltaR", "DeltaR_rel"]
SOBOL_OUTPUTS = [("DeltaR", 3), ("DeltaR_rel", 4)]


# ---------------------------------------------------------------------------
# Small helpers
# ---------------------------------------------------------------------------
def fmt_num(x: float) -> str:
    """Compact, high-precision TSV number formatting (12 significant digits)."""
    return f"{float(x):.12g}"


def sha256_of(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def describe(x: np.ndarray) -> dict[str, float]:
    """Distribution summary (median, 2.5/97.5 percentiles, min/max, mean, sd)."""
    x = np.asarray(x, dtype=float)
    q = np.percentile(x, [2.5, 25.0, 50.0, 75.0, 97.5])
    return {
        "n": int(x.size),
        "mean": float(np.mean(x)),
        "sd": float(np.std(x, ddof=1)) if x.size > 1 else 0.0,
        "min": float(np.min(x)),
        "q2_5": float(q[0]),
        "q25": float(q[1]),
        "median": float(q[2]),
        "q75": float(q[3]),
        "q97_5": float(q[4]),
        "max": float(np.max(x)),
    }


def jsonable(obj: Any) -> Any:
    """Recursively convert numpy scalars / arrays to JSON-safe Python objects."""
    if isinstance(obj, dict):
        return {str(k): jsonable(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [jsonable(v) for v in obj]
    if isinstance(obj, np.ndarray):
        return jsonable(obj.tolist())
    if isinstance(obj, (np.bool_, bool)):
        return bool(obj)
    if isinstance(obj, (np.integer, int)):
        return int(obj)
    if isinstance(obj, (np.floating, float)):
        v = float(obj)
        return v if math.isfinite(v) else None
    return obj


def write_json(path: pathlib.Path, payload: Any) -> None:
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(jsonable(payload), fh, indent=2, ensure_ascii=False, allow_nan=False)
        fh.write("\n")


# ---------------------------------------------------------------------------
# Batch evaluation (module-level worker wrapper -> picklable under Windows spawn)
# ---------------------------------------------------------------------------
def worker_chunk(args):
    """
    Picklable module-level wrapper around wp1_2_workers.worker_unit_vectors.

    args = (ids, u_rows, names, cell_name)  (exactly the frozen worker contract)
    Returns (rows, failed_ids) where each row is
      [sample_id, L_mock, L_ebov, L_bdbv, DeltaR, DeltaR_rel].

    A chunk-level exception degrades to per-sample retries so that one hard failure
    never destroys a whole 50-sample chunk.
    """
    ids, u_rows, names, cell_name = args
    try:
        return W.worker_unit_vectors((ids, u_rows, names, cell_name)), []
    except Exception:
        rows: list[list[float]] = []
        failed: list[int] = []
        for sid, u in zip(ids, u_rows):
            try:
                rows.extend(W.worker_unit_vectors(([sid], [u], names, cell_name)))
            except Exception:
                failed.append(int(sid))
                rows.append([int(sid), float("nan"), float("nan"), float("nan"), float("nan"), float("nan")])
        return rows, failed


def run_batch(executor: cf.ProcessPoolExecutor, u: np.ndarray, names: list[str],
              cell_name: str, label: str, log) -> dict[str, Any]:
    """Evaluate u (n x d unit-hypercube rows) in chunks of CHUNK_SIZE over the pool."""
    n = int(u.shape[0])
    ids = list(range(1, n + 1))
    tasks = []
    for start in range(0, n, CHUNK_SIZE):
        stop = min(start + CHUNK_SIZE, n)
        tasks.append((ids[start:stop], u[start:stop].tolist(), names, cell_name))
    rows: list[list[float]] = []
    failed_ids: list[int] = []
    t0 = time.perf_counter()
    futures = {executor.submit(worker_chunk, t): k for k, t in enumerate(tasks)}
    done = 0
    next_mark = 2000
    for fut in cf.as_completed(futures):
        ti = futures[fut]
        try:
            chunk_rows, chunk_failed = fut.result()
        except Exception as exc:  # pragma: no cover - safety net
            chunk_failed = [int(x) for x in tasks[ti][0]]
            chunk_rows = [
                [sid, float("nan"), float("nan"), float("nan"), float("nan"), float("nan")]
                for sid in chunk_failed
            ]
            log(f"[{label}] chunk {ti} raised: {exc!r}")
        rows.extend(chunk_rows)
        failed_ids.extend(int(x) for x in chunk_failed)
        done += len(chunk_rows)
        if done >= next_mark:
            log(f"[{label}] {done}/{n} samples finished ({time.perf_counter() - t0:.1f}s)")
            next_mark = (done // 2000 + 1) * 2000
    elapsed = time.perf_counter() - t0

    rows.sort(key=lambda r: int(r[0]))
    got_ids = [int(r[0]) for r in rows]
    ids_ok = got_ids == ids
    arr = np.asarray([[float(x) for x in r[1:]] for r in rows], dtype=float) if rows else np.empty((0, 5))
    shape_ok = arr.shape == (n, 5)
    n_nonfinite = int((~np.isfinite(arr)).sum()) if arr.size else 0
    log(f"[{label}] done: n={len(rows)} failed={len(failed_ids)} "
        f"nonfinite={n_nonfinite} elapsed={elapsed:.1f}s")
    return {
        "n": n,
        "rows": rows,
        "arr": arr,
        "failed_ids": sorted(set(failed_ids)),
        "n_failed": int(len(failed_ids)),
        "n_nonfinite": n_nonfinite,
        "ids_ok": bool(ids_ok),
        "shape_ok": bool(shape_ok),
        "runtime_s": float(elapsed),
        "n_workers": N_WORKERS,
        "chunk_size": CHUNK_SIZE,
    }


# ---------------------------------------------------------------------------
# PRCC: Spearman rank partial correlation (other 28 parameters controlled)
# ---------------------------------------------------------------------------
def prcc_stats(rank_X: np.ndarray, rank_y: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, int]:
    """
    Spearman rank partial correlation coefficient (PRCC), one parameter at a time.

    Ranks (average ties): r_{i,j} = rankdata(X[:, j])[i],  r_{y,i} = rankdata(y)[i].
    For parameter j, let Z_j = [1, r_{.,k}]_{k != j} be the design matrix of the
    remaining k-1 = 28 ranked parameters, and define OLS residuals
        e_{x,j} = r_{.,j} - Z_j b_j,     b_j = argmin_b ||r_{.,j} - Z_j b||^2   (lstsq)
        e_{y,j} = r_y     - Z_j c_j,     c_j = argmin_c ||r_y     - Z_j c||^2   (lstsq)
    Then
        PRCC_j = sum_i e_{x,j,i} e_{y,j,i} / sqrt( sum_i e_{x,j,i}^2 * sum_i e_{y,j,i}^2 )
    i.e. the Pearson correlation of the two residual vectors.

    Two-sided p-value via the Student-t approximation with df = n - 2 - k_controls
    (k_controls = 28, so df = n - 30):
        t_j = PRCC_j * sqrt( df / (1 - PRCC_j^2) ),    p_j = 2 * sf(|t_j|, df).
    """
    n, k = rank_X.shape
    k_controls = k - 1
    df = n - 2 - k_controls
    ones = np.ones((n, 1), dtype=float)
    prcc = np.empty(k, dtype=float)
    tstat = np.empty(k, dtype=float)
    pval = np.empty(k, dtype=float)
    for j in range(k):
        others = np.delete(rank_X, j, axis=1)
        Z = np.hstack([ones, others])  # n x (1 + k - 1)
        bx, *_ = np.linalg.lstsq(Z, rank_X[:, j], rcond=None)
        ex = rank_X[:, j] - Z @ bx
        by, *_ = np.linalg.lstsq(Z, rank_y, rcond=None)
        ey = rank_y - Z @ by
        denom = math.sqrt(float(np.dot(ex, ex)) * float(np.dot(ey, ey)))
        r = float(np.dot(ex, ey) / denom) if denom > 0.0 else 0.0
        r = min(max(r, -1.0), 1.0)
        prcc[j] = r
        tt = r * math.sqrt(df / max(1.0 - r * r, 1e-300))
        tstat[j] = tt
        pval[j] = float(2.0 * student_t.sf(abs(tt), df))
    return prcc, tstat, pval, int(df)


def compute_prcc_rows(phys: np.ndarray, arr: np.ndarray, names: list[str]) -> list[dict[str, Any]]:
    n, k = phys.shape
    rank_X = np.column_stack([rankdata(phys[:, j], method="average") for j in range(k)])
    rows: list[dict[str, Any]] = []
    for oname, col in SOBOL_OUTPUTS:  # DeltaR -> col 3, DeltaR_rel -> col 4
        rank_y = rankdata(arr[:, col], method="average")
        prcc, tstat, pval, df = prcc_stats(rank_X, rank_y)
        order = np.argsort(-np.abs(prcc), kind="stable")
        ranks = np.empty(k, dtype=int)
        for ri, idx in enumerate(order):
            ranks[idx] = ri + 1
        for j, nm in enumerate(names):
            rows.append({
                "output": oname,
                "parameter": nm,
                "param_index": j,
                "n": int(n),
                "prcc": float(prcc[j]),
                "p_value": float(pval[j]),
                "t_stat": float(tstat[j]),
                "df": int(df),
                "abs_prcc": float(abs(prcc[j])),
                "rank": int(ranks[j]),
            })
    return rows


# ---------------------------------------------------------------------------
# Saltelli / Sobol estimators + bootstrap
# ---------------------------------------------------------------------------
def sobol_estimate(y_blocks: list[np.ndarray], n: int, d: int) -> dict[str, Any]:
    """
    Saltelli (2010) first-order / total-order Sobol estimators.

    y_blocks = [f(A), f(B), f(AB_0), ..., f(AB_{d-1})], each of length n = N.
      S_i  = mean( f(B) * (f(AB_i) - f(A)) ) / V
      ST_i = mean( (f(A) - f(AB_i))^2 ) / (2 V)
      V    = np.var(np.r_[f(A), f(B)])     (population variance, ddof = 0)
    """
    fA = np.asarray(y_blocks[0], dtype=float)
    fB = np.asarray(y_blocks[1], dtype=float)
    V = float(np.var(np.r_[fA, fB]))
    S1 = np.empty(d, dtype=float)
    ST = np.empty(d, dtype=float)
    for i in range(d):
        fAB = np.asarray(y_blocks[2 + i], dtype=float)
        S1[i] = float(np.mean(fB * (fAB - fA)) / V)
        ST[i] = float(np.mean((fA - fAB) ** 2) / (2.0 * V))
    return {"V": V, "S1": S1, "ST": ST}


def sobol_bootstrap(y_blocks: list[np.ndarray], n: int, d: int, n_boot: int, seed: int) -> dict[str, Any]:
    """Nonparametric bootstrap over the N design rows (shared resample indices per replicate)."""
    fA = np.asarray(y_blocks[0], dtype=float)
    fB = np.asarray(y_blocks[1], dtype=float)
    fAB = np.stack([np.asarray(y_blocks[2 + i], dtype=float) for i in range(d)], axis=0)  # (d, n)
    rng = np.random.default_rng(seed)
    S1_b = np.empty((n_boot, d), dtype=float)
    ST_b = np.empty((n_boot, d), dtype=float)
    for b in range(n_boot):
        idx = rng.integers(0, n, size=n)
        a = fA[idx]
        bb = fB[idx]
        diff = fAB[:, idx] - a[None, :]
        Vb = float(np.var(np.r_[a, bb]))
        S1_b[b] = (bb[None, :] * diff).mean(axis=1) / Vb
        ST_b[b] = (diff ** 2).mean(axis=1) / (2.0 * Vb)
    return {
        "n_boot": int(n_boot),
        "seed": int(seed),
        "S1_lo": np.percentile(S1_b, 2.5, axis=0),
        "S1_hi": np.percentile(S1_b, 97.5, axis=0),
        "ST_lo": np.percentile(ST_b, 2.5, axis=0),
        "ST_hi": np.percentile(ST_b, 97.5, axis=0),
        "S1_boot_mean": S1_b.mean(axis=0),
        "ST_boot_mean": ST_b.mean(axis=0),
    }


# ---------------------------------------------------------------------------
# Ishigami estimator self-check (N = 4096, same estimator implementation)
# ---------------------------------------------------------------------------
def ishigami_fn(x: np.ndarray) -> np.ndarray:
    x1, x2, x3 = x[:, 0], x[:, 1], x[:, 2]
    return np.sin(x1) + 7.0 * np.sin(x2) ** 2 + 0.1 * (x3 ** 4) * np.sin(x1)


def ishigami_validator() -> dict[str, Any]:
    n = ISHIGAMI_N
    d = 3
    pi = math.pi
    A = np.random.default_rng(ISHIGAMI_SEED_A).random((n, d)) * (2.0 * pi) - pi
    B = np.random.default_rng(ISHIGAMI_SEED_B).random((n, d)) * (2.0 * pi) - pi
    blocks = [A, B]
    for i in range(d):
        ab = A.copy()
        ab[:, i] = B[:, i]
        blocks.append(ab)
    y_blocks = [ishigami_fn(blk) for blk in blocks]
    est = sobol_estimate(y_blocks, n, d)
    boot = sobol_bootstrap(y_blocks, n, d, ISHIGAMI_BOOT_N, ISHIGAMI_BOOT_SEED)
    truth_s1 = np.asarray(ISHIGAMI_TRUE_S1, dtype=float)
    truth_st = np.asarray(ISHIGAMI_TRUE_ST, dtype=float)
    dev_s1 = est["S1"] - truth_s1
    dev_st = est["ST"] - truth_st
    abs_dev_s1 = np.abs(dev_s1)
    abs_dev_st = np.abs(dev_st)
    pass_s1 = bool(np.max(abs_dev_s1) <= SOBOL_GATE_TOL)
    pass_st = bool(np.max(abs_dev_st) <= SOBOL_GATE_TOL)
    return {
        "function": "Ishigami: f(x1,x2,x3) = sin(x1) + 7*sin(x2)^2 + 0.1*x3^4*sin(x1), x_i in [-pi, pi]",
        "estimator_implementation": "same sobol_estimate() and sobol_bootstrap() as the 29-dim model Sobol in this script",
        "N": int(n),
        "D": int(d),
        "n_total_evals": int(n * (d + 2)),
        "seeds": {"A": ISHIGAMI_SEED_A, "B": ISHIGAMI_SEED_B, "bootstrap": ISHIGAMI_BOOT_SEED},
        "design": (
            "A, B independent numpy default_rng(seed).random((N,3)) scaled to [-pi, pi]; "
            "AB_i = A with column i replaced by B[:,i]; blocks [A, B, AB_0, AB_1, AB_2]"
        ),
        "estimators": {
            "V": "np.var(np.r_[f(A), f(B)]) (ddof=0)",
            "S1": "mean(f(B)*(f(AB_i)-f(A)))/V",
            "ST": "mean((f(A)-f(AB_i))**2)/(2*V)",
        },
        "bootstrap": {
            "n_boot": int(boot["n_boot"]),
            "seed": int(boot["seed"]),
            "ci": "2.5/97.5 percentile over N-row resamples",
            "S1_lo": boot["S1_lo"].tolist(),
            "S1_hi": boot["S1_hi"].tolist(),
            "ST_lo": boot["ST_lo"].tolist(),
            "ST_hi": boot["ST_hi"].tolist(),
        },
        "truth": {"S1": truth_s1.tolist(), "ST": truth_st.tolist()},
        "measured": {
            "V": float(est["V"]),
            "S1": est["S1"].tolist(),
            "ST": est["ST"].tolist(),
        },
        "deviation_signed": {"S1": dev_s1.tolist(), "ST": dev_st.tolist()},
        "abs_deviation": {"S1": abs_dev_s1.tolist(), "ST": abs_dev_st.tolist()},
        "max_abs_deviation": {"S1": float(np.max(abs_dev_s1)), "ST": float(np.max(abs_dev_st))},
        "gate_tolerance": SOBOL_GATE_TOL,
        "pass": {"S1_within_tol": pass_s1, "ST_within_tol": pass_st, "all": bool(pass_s1 and pass_st)},
    }


# ---------------------------------------------------------------------------
# Nominal round-trip check + structural-zero probe
# ---------------------------------------------------------------------------
def nominal_roundtrip_check(p_ref: Any, p_got: Any) -> dict[str, Any]:
    ref = dataclasses.asdict(p_ref)
    got = dataclasses.asdict(p_got)
    max_abs = 0.0
    max_rel = 0.0
    mismatches: list[str] = []
    for key, v in ref.items():
        g = got[key]
        if isinstance(v, (tuple, list)):
            for a, b in zip(v, g):
                da = abs(float(a) - float(b))
                max_abs = max(max_abs, da)
                max_rel = max(max_rel, da / max(abs(float(a)), 1e-12))
        elif isinstance(v, bool):
            if bool(v) != bool(g):
                mismatches.append(key)
        elif isinstance(v, (int, float)):
            da = abs(float(v) - float(g))
            max_abs = max(max_abs, da)
            max_rel = max(max_rel, da / max(abs(float(v)), 1e-12))
        else:
            if v != g:
                mismatches.append(key)
    return {
        "max_abs_diff": float(max_abs),
        "max_rel_diff": float(max_rel),
        "mismatches": mismatches,
        "pass": bool(max_rel <= 1e-12 and not mismatches),
    }


def evaluate_unit_vector(u: np.ndarray, names: list[str], cell) -> dict[str, float]:
    """Single-sample evaluation through the same patched path as the worker."""
    cell2, params = M.apply_vector_full(np.asarray(u, dtype=float), names, cell)
    r = M.delta_r_of(cell2, params, rtol=SOLVER["rtol"], atol=SOLVER["atol"],
                     n_eval=SOLVER["n_eval"], need_mock=True)
    return {k: float(r[k]) for k in LHS_OUTPUT_COLUMNS}


def structural_zero_probe(names: list[str], u_nom: np.ndarray, cell, nominal_out: dict[str, float]) -> dict[str, Any]:
    """End-point probe (u = 0.0 and 1.0) for the pool / priming parameters.

    Documents which sampled parameters still have a structurally (analytically)
    invariant influence on each output under the frozen model contract.
    """
    probe: dict[str, Any] = {}
    for nm in ["kpna_pool_scale", "stat1_pool_scale", "baseline_priming_scale"]:
        j = names.index(nm)
        rec: dict[str, Any] = {"param_index": int(j), "unit_nominal": float(u_nom[j])}
        for tag, uval in (("u_1.0", 1.0), ("u_0.0", 0.0)):
            u = u_nom.copy()
            u[j] = uval
            out = evaluate_unit_vector(u, names, cell)
            rec[tag] = out
            rec[f"abs_diff_DeltaR_{tag}"] = abs(out["DeltaR"] - nominal_out["DeltaR"])
            rec[f"abs_diff_DeltaR_rel_{tag}"] = abs(out["DeltaR_rel"] - nominal_out["DeltaR_rel"])
        probe[nm] = rec
    return probe


def structural_zero_note(probe: dict[str, Any]) -> dict[str, Any]:
    bp = probe["baseline_priming_scale"]
    kp = probe["kpna_pool_scale"]
    sp = probe["stat1_pool_scale"]
    return {
        "kon_vp24": {
            "in_29dim_space": False,
            "reason": (
                "Exact QSS reduction: kon_vp24 enters the model only through Kd_V, which is "
                "already parameterised by the Kd vectors; kon_vp24 is therefore not part of the "
                "29-dim LHS/Sobol space (WP1_2_SPEC.md section 2 note). Analytic structural zero "
                "by construction."
            ),
        },
        "kpna_pool_scale": {
            "active_after_apply_vector_full_patch": True,
            "DeltaR_at_u1.0": kp["u_1.0"]["DeltaR"],
            "DeltaR_at_u0.0": kp["u_0.0"]["DeltaR"],
            "nominal_DeltaR": None,  # filled by caller in summary
            "note": (
                "Propagates to cell.kpna_tot_nM (x kpna_pool_scale) via M.apply_vector_full; "
                "clearly active on both DeltaR and DeltaR_rel."
            ),
        },
        "stat1_pool_scale": {
            "active_after_apply_vector_full_patch": True,
            "DeltaR_at_u1.0": sp["u_1.0"]["DeltaR"],
            "DeltaR_at_u0.0": sp["u_0.0"]["DeltaR"],
            "note": (
                "Propagates to cell.stat1_tot_nM (x stat1_pool_scale) via M.apply_vector_full; "
                "clearly active on both DeltaR and DeltaR_rel."
            ),
        },
        "baseline_priming_scale": {
            "structural_zero_for": "DeltaR",
            "active_for": "DeltaR_rel",
            "DeltaR_at_u1.0": bp["u_1.0"]["DeltaR"],
            "DeltaR_at_u0.0": bp["u_0.0"]["DeltaR"],
            "abs_DeltaR_diff_at_u1.0": bp["abs_diff_DeltaR_u_1.0"],
            "abs_DeltaR_diff_at_u0.0": bp["abs_diff_DeltaR_u_0.0"],
            "DeltaR_rel_at_u1.0": bp["u_1.0"]["DeltaR_rel"],
            "DeltaR_rel_at_u0.0": bp["u_0.0"]["DeltaR_rel"],
            "L_mock_at_u1.0": bp["u_1.0"]["L_mock"],
            "L_mock_at_u0.0": bp["u_0.0"]["L_mock"],
            "note": (
                "g_base enters G(t) as an additive constant in every arm (G(0)=g_base and "
                "beta_g0 = delta_g * g_base), so it cancels exactly in the difference "
                "DeltaR = L_bdbv - L_ebov: the observed |Delta DeltaR| is at solver-tolerance "
                "level (exact plateau in the probe). Its PRCC on DeltaR (~0) is therefore "
                "STRUCTURAL, not sampling noise; do not interpret it as evidence of no effect. "
                "baseline_priming_scale IS active on DeltaR_rel through L_mock in the denominator."
            ),
        },
        "all_other_26_parameters": "active in _qss_rhs_scalar after the apply_vector_full patch (no other structural zero identified by code reading).",
    }


# ---------------------------------------------------------------------------
# Smoke self-test (writes nothing)
# ---------------------------------------------------------------------------
def run_smoke() -> None:
    names = list(M.ALL_PARAM_NAMES)
    u_nom = M.nominal_unit_vector(names)
    p_ref = w1.ModelParams()
    p_nom = M.apply_vector(u_nom, names)
    cell = W.get_cell(CELL_NAME)

    rt = nominal_roundtrip_check(p_ref, p_nom)
    print("[smoke] d=%d names[0]=%s names[-1]=%s" % (len(names), names[0], names[-1]))
    print("[smoke] nominal roundtrip:", rt)
    nom = evaluate_unit_vector(u_nom, names, cell)
    print("[smoke] nominal outputs:", {k: round(v, 8) for k, v in nom.items()})

    # timing: 4 random LHS samples, sequential
    u4 = M.lhs_unit(4, len(names), LHS_SEED + 1)
    t0 = time.perf_counter()
    for i in range(4):
        evaluate_unit_vector(u4[i], names, cell)
    dt = time.perf_counter() - t0
    print("[smoke] sequential 4 samples: %.3fs -> %.4f s/sample (3 ODEs each)" % (dt, dt / 4))

    # design shape checks
    u_lhs = M.lhs_unit(LHS_N, len(names), LHS_SEED)
    print("[smoke] LHS shape:", u_lhs.shape, "range:", float(u_lhs.min()), float(u_lhs.max()))
    probes = structural_zero_probe(names, u_nom, cell, nom)
    print("[smoke] probe baseline_priming_scale:",
          {k: probes["baseline_priming_scale"][k] for k in
           ("abs_diff_DeltaR_u_1.0", "abs_diff_DeltaR_u_0.0", "abs_diff_DeltaR_rel_u_1.0")})
    print("[smoke] probe kpna u=1 DeltaR:", probes["kpna_pool_scale"]["u_1.0"]["DeltaR"])
    print("[smoke] probe stat1 u=1 DeltaR:", probes["stat1_pool_scale"]["u_1.0"]["DeltaR"])

    # PRCC sanity on a synthetic linear-with-noise problem
    rng = np.random.default_rng(12345)
    n_s = 4000
    xraw = rng.standard_normal((n_s, 5))
    yv = 1.0 * xraw[:, 0] + 0.6 * xraw[:, 1] + 0.3 * rng.standard_normal(n_s)
    rX = np.column_stack([rankdata(xraw[:, j]) for j in range(5)])
    pr, tt, pv, df = prcc_stats(rX, rankdata(yv))
    print("[smoke] PRCC synthetic (expect j0>j1>0, j2..4 ~ 0):",
          [round(float(v), 3) for v in pr], "df=", df)

    # Ishigami validator (full N=4096; fast - no ODE)
    t0 = time.perf_counter()
    val = ishigami_validator()
    print("[smoke] Ishigami measured S1:", [round(v, 5) for v in val["measured"]["S1"]],
          "ST:", [round(v, 5) for v in val["measured"]["ST"]])
    print("[smoke] Ishigami max|dev|:", val["max_abs_deviation"], "pass:", val["pass"],
          "(%.2fs)" % (time.perf_counter() - t0))

    # Sobol design shape (no evaluation)
    D = SOBOL_D
    rng_a = np.random.default_rng(SOBOL_SEED_A)
    rng_b = np.random.default_rng(SOBOL_SEED_B)
    A = rng_a.random((SOBOL_N, D))
    B = rng_b.random((SOBOL_N, D))
    print("[smoke] Sobol design rows:", SOBOL_N * (D + 2), "D:", D,
          "A mean=%.4f B mean=%.4f" % (A.mean(), B.mean()))
    print("[smoke] SMOKE OK (no files written)")


# ---------------------------------------------------------------------------
# Main production run
# ---------------------------------------------------------------------------
def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="WP1.2-A LHS + PRCC + Sobol")
    parser.add_argument("--smoke", action="store_true", help="run tiny self-test and write nothing")
    args = parser.parse_args(argv)
    if args.smoke:
        run_smoke()
        return 0

    def log(*a, **k):
        print(*a, **k, flush=True)

    wall0 = time.perf_counter()
    names = list(M.ALL_PARAM_NAMES)
    d = len(names)
    assert d == 29, d
    log(f"[wp1_2] python={sys.version.split()[0]} numpy={np.__version__} scipy={__import__('scipy').__version__}")
    log(f"[wp1_2] cell={CELL_NAME} solver={SOLVER}")

    # ---- nominal reference + round-trip check --------------------------------
    t0 = time.perf_counter()
    u_nom = M.nominal_unit_vector(names)
    p_ref = w1.ModelParams()
    p_nom = M.apply_vector(u_nom, names)
    nominal_roundtrip = nominal_roundtrip_check(p_ref, p_nom)
    cell = W.get_cell(CELL_NAME)
    nominal_out = evaluate_unit_vector(u_nom, names, cell)
    nominal_check_s = time.perf_counter() - t0
    log(f"[wp1_2] nominal roundtrip pass={nominal_roundtrip['pass']} "
        f"max_rel_diff={nominal_roundtrip['max_rel_diff']:.3e}; "
        f"nominal DeltaR={nominal_out['DeltaR']:.6f} DeltaR_rel={nominal_out['DeltaR_rel']:.8f}")

    # ---- LHS design + physical parameter table -------------------------------
    log(f"[wp1_2] LHS design: n={LHS_N} d={d} seed={LHS_SEED}")
    t0 = time.perf_counter()
    u_lhs = M.lhs_unit(LHS_N, d, LHS_SEED)
    lhs_design_s = time.perf_counter() - t0

    t0 = time.perf_counter()
    phi_rows = [M.phi_of(u_lhs[i], names) for i in range(LHS_N)]
    phys = np.asarray([[phi_rows[i][nm] for nm in names] for i in range(LHS_N)], dtype=float)
    lhs_phi_s = time.perf_counter() - t0
    # sampled parameter bounds guard (gate_lhs_n part: all within [lo, hi])
    bounds_ok = True
    bounds_violations: list[dict[str, Any]] = []
    for j, nm in enumerate(names):
        spec = M.SPEC_BY_NAME[nm]
        lo, hi = float(spec["lo"]), float(spec["hi"])
        col = phys[:, j]
        if np.min(col) < lo or np.max(col) > hi:
            bounds_ok = False
            bounds_violations.append({"parameter": nm, "lo": lo, "hi": hi,
                                      "min": float(np.min(col)), "max": float(np.max(col))})
    log(f"[wp1_2] LHS physical table built in {lhs_phi_s:.1f}s; bounds_ok={bounds_ok}")

    # ---- Sobol design (independent uniform A/B, 19 fixed at nominal) ---------
    sobol_param_idx = [names.index(nm) for nm in SOBOL_PARAM_NAMES]
    assert len(set(sobol_param_idx)) == SOBOL_D
    t0 = time.perf_counter()
    rng_a = np.random.default_rng(SOBOL_SEED_A)
    rng_b = np.random.default_rng(SOBOL_SEED_B)
    A = rng_a.random((SOBOL_N, SOBOL_D))
    B = rng_b.random((SOBOL_N, SOBOL_D))
    design_blocks = [A, B]
    for i in range(SOBOL_D):
        ab = A.copy()
        ab[:, i] = B[:, i]
        design_blocks.append(ab)
    design = np.vstack(design_blocks)  # (N*(D+2), D)
    sobol_total = int(design.shape[0])
    assert sobol_total == SOBOL_N * (SOBOL_D + 2) == 12288, sobol_total
    u_sobol = np.tile(u_nom, (sobol_total, 1))
    u_sobol[:, sobol_param_idx] = design
    sobol_design_s = time.perf_counter() - t0
    log(f"[wp1_2] Sobol design: N={SOBOL_N} D={SOBOL_D} total_evals={sobol_total} "
        f"seeds A={SOBOL_SEED_A} B={SOBOL_SEED_B}")

    # ---- batch evaluation: LHS then Sobol on the same 4-worker pool ----------
    lhs_res = None
    sob_res = None
    with cf.ProcessPoolExecutor(max_workers=N_WORKERS) as executor:
        log(f"[wp1_2] LHS evaluation: {LHS_N} samples x 3 ODEs, workers={N_WORKERS}, chunk={CHUNK_SIZE}")
        lhs_res = run_batch(executor, u_lhs, names, CELL_NAME, "lhs", log)
        log(f"[wp1_2] Sobol evaluation: {sobol_total} samples x 3 ODEs, workers={N_WORKERS}, chunk={CHUNK_SIZE}")
        sob_res = run_batch(executor, u_sobol, names, CELL_NAME, "sobol", log)
    assert lhs_res is not None and sob_res is not None

    arr_lhs = lhs_res["arr"]  # columns: L_mock, L_ebov, L_bdbv, DeltaR, DeltaR_rel
    arr_sob = sob_res["arr"]

    # ---- write LHS sample + output tables ------------------------------------
    t0 = time.perf_counter()
    samples_path = HERE / "wp1_2_lhs_10k_samples.tsv"
    with open(samples_path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\t".join(["sample_id"] + names) + "\n")
        for i in range(LHS_N):
            fh.write(str(i + 1) + "\t" + "\t".join(fmt_num(v) for v in phys[i]) + "\n")

    outputs_path = HERE / "wp1_2_lhs_10k_outputs.tsv"
    with open(outputs_path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\t".join(["sample_id"] + LHS_OUTPUT_COLUMNS) + "\n")
        for row in lhs_res["rows"]:
            fh.write(str(int(row[0])) + "\t" + "\t".join(fmt_num(x) for x in row[1:]) + "\n")

    # ---- LHS distribution summary --------------------------------------------
    parameter_distributions: list[dict[str, Any]] = []
    ks_stat: list[float] = []
    ks_p: list[float] = []
    for j, nm in enumerate(names):
        spec = M.SPEC_BY_NAME[nm]
        ks = kstest(u_lhs[:, j], "uniform")
        ks_stat.append(float(ks.statistic))
        ks_p.append(float(ks.pvalue))
        dsc = describe(phys[:, j])
        parameter_distributions.append({
            "parameter": nm,
            "group": spec["group"],
            "kind": spec["kind"],
            "lo": float(spec["lo"]),
            "hi": float(spec["hi"]),
            "nominal": float(spec["nominal"]),
            "sampled_min": dsc["min"],
            "sampled_max": dsc["max"],
            "sampled_mean": dsc["mean"],
            "sampled_sd": dsc["sd"],
            "sampled_median": dsc["median"],
            "sampled_q2_5": dsc["q2_5"],
            "sampled_q97_5": dsc["q97_5"],
            "unit_ks_uniform_D": float(ks.statistic),
            "unit_ks_uniform_p": float(ks.pvalue),
        })

    rho_res = spearmanr(u_lhs, axis=0)
    rho = np.asarray(rho_res.statistic, dtype=float)
    mask = ~np.eye(d, dtype=bool)
    abs_off = np.where(mask, np.abs(rho), -1.0)
    i_max, j_max = np.unravel_index(int(np.argmax(abs_off)), abs_off.shape)
    max_abs_spearman = float(abs_off[i_max, j_max])

    out_stats = {
        nm: describe(arr_lhs[:, ci]) for ci, nm in enumerate(LHS_OUTPUT_COLUMNS)
    }
    dr = arr_lhs[:, 3]
    drr = arr_lhs[:, 4]
    probabilities = {
        "P_DeltaR_gt_0": float(np.mean(dr > 0.0)),
        "n_DeltaR_gt_0": int(np.sum(dr > 0.0)),
        "n_DeltaR_eq_0": int(np.sum(dr == 0.0)),
        "P_DeltaR_lt_0": float(np.mean(dr < 0.0)),
        "n_DeltaR_lt_0": int(np.sum(dr < 0.0)),
        "P_DeltaR_rel_gt_0": float(np.mean(drr > 0.0)),
        "n_DeltaR_rel_gt_0": int(np.sum(drr > 0.0)),
        "mean_DeltaR": float(np.mean(dr)),
        "mean_DeltaR_rel": float(np.mean(drr)),
    }

    # ---- PRCC table -----------------------------------------------------------
    prcc_rows = compute_prcc_rows(phys, arr_lhs, names)
    prcc_path = HERE / "wp1_2_lhs_prcc.tsv"
    prcc_header = ["output", "parameter", "param_index", "n", "prcc", "p_value",
                   "t_stat", "df", "abs_prcc", "rank"]
    with open(prcc_path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\t".join(prcc_header) + "\n")
        for oname, _ in SOBOL_OUTPUTS:
            sel = sorted([r for r in prcc_rows if r["output"] == oname], key=lambda r: r["rank"])
            for r in sel:
                fh.write("\t".join([
                    r["output"], r["parameter"], str(r["param_index"]), str(r["n"]),
                    fmt_num(r["prcc"]), f"{r['p_value']:.10g}", fmt_num(r["t_stat"]),
                    str(r["df"]), fmt_num(r["abs_prcc"]), str(r["rank"]),
                ]) + "\n")
    prcc_top: dict[str, list[dict[str, Any]]] = {}
    for oname, _ in SOBOL_OUTPUTS:
        sel = sorted([r for r in prcc_rows if r["output"] == oname], key=lambda r: r["rank"])[:8]
        prcc_top[oname] = [
            {"rank": r["rank"], "parameter": r["parameter"], "prcc": r["prcc"], "p_value": r["p_value"]}
            for r in sel
        ]
    lhs_post_s = time.perf_counter() - t0
    log(f"[wp1_2] wrote {samples_path.name}, {outputs_path.name}, {prcc_path.name} ({lhs_post_s:.1f}s)")

    # ---- Sobol indices + bootstrap ---------------------------------------------
    t0 = time.perf_counter()
    block_ranges: list[tuple[int, int]] = [(0, SOBOL_N), (SOBOL_N, 2 * SOBOL_N)]
    for i in range(SOBOL_D):
        block_ranges.append((2 * SOBOL_N + i * SOBOL_N, 2 * SOBOL_N + (i + 1) * SOBOL_N))
    assert block_ranges[-1][1] == sobol_total

    sobol_rows: list[dict[str, Any]] = []
    sobol_out: dict[str, Any] = {}
    for oi, (oname, col) in enumerate(SOBOL_OUTPUTS):
        y_blocks = [arr_sob[s:e, col] for (s, e) in block_ranges]
        est = sobol_estimate(y_blocks, SOBOL_N, SOBOL_D)
        boot = sobol_bootstrap(y_blocks, SOBOL_N, SOBOL_D, SOBOL_BOOT_N, SOBOL_BOOT_SEED + oi)
        order_s1 = np.argsort(-est["S1"], kind="stable")
        order_st = np.argsort(-est["ST"], kind="stable")
        rank_s1 = np.empty(SOBOL_D, dtype=int)
        rank_st = np.empty(SOBOL_D, dtype=int)
        for ri, idx in enumerate(order_s1):
            rank_s1[idx] = ri + 1
        for ri, idx in enumerate(order_st):
            rank_st[idx] = ri + 1
        sobol_out[oname] = {
            "V": float(est["V"]),
            "bootstrap": {
                "n_boot": int(boot["n_boot"]),
                "seed": int(boot["seed"]),
            },
            "rows": [],
        }
        for i, nm in enumerate(SOBOL_PARAM_NAMES):
            row = {
                "output": oname,
                "parameter": nm,
                "sobol_param_index": int(i),
                "S1": float(est["S1"][i]),
                "S1_lo": float(boot["S1_lo"][i]),
                "S1_hi": float(boot["S1_hi"][i]),
                "ST": float(est["ST"][i]),
                "ST_lo": float(boot["ST_lo"][i]),
                "ST_hi": float(boot["ST_hi"][i]),
                "V": float(est["V"]),
                "rank_S1": int(rank_s1[i]),
                "rank_ST": int(rank_st[i]),
            }
            sobol_rows.append(row)
            sobol_out[oname]["rows"].append(row)
    sobol_post_s = time.perf_counter() - t0

    sobol_path = HERE / "wp1_2_sobol_indices.tsv"
    sobol_header = ["output", "parameter", "sobol_param_index", "S1", "S1_lo", "S1_hi",
                    "ST", "ST_lo", "ST_hi", "V", "rank_S1", "rank_ST"]
    with open(sobol_path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\t".join(sobol_header) + "\n")
        for oname, _ in SOBOL_OUTPUTS:
            sel = sorted(sobol_out[oname]["rows"], key=lambda r: r["rank_S1"])
            for r in sel:
                fh.write("\t".join([
                    r["output"], r["parameter"], str(r["sobol_param_index"]),
                    fmt_num(r["S1"]), fmt_num(r["S1_lo"]), fmt_num(r["S1_hi"]),
                    fmt_num(r["ST"]), fmt_num(r["ST_lo"]), fmt_num(r["ST_hi"]),
                    fmt_num(r["V"]), str(r["rank_S1"]), str(r["rank_ST"]),
                ]) + "\n")
    log(f"[wp1_2] wrote {sobol_path.name} ({sobol_post_s:.1f}s)")

    # ---- Ishigami validator ------------------------------------------------------
    t0 = time.perf_counter()
    validator = ishigami_validator()
    validator_path = HERE / "wp1_2_sobol_validator.json"
    write_json(validator_path, validator)
    validator_s = time.perf_counter() - t0
    log(f"[wp1_2] Ishigami N={ISHIGAMI_N}: max|dev S1|={validator['max_abs_deviation']['S1']:.5f} "
        f"max|dev ST|={validator['max_abs_deviation']['ST']:.5f} pass={validator['pass']['all']} "
        f"({validator_s:.2f}s)")

    # ---- structural-zero probe (end-point, records analytic invariants) ---------
    t0 = time.perf_counter()
    probe = structural_zero_probe(names, u_nom, cell, nominal_out)
    probe_s = time.perf_counter() - t0
    sz_note = structural_zero_note(probe)
    for nm in ("kpna_pool_scale", "stat1_pool_scale", "baseline_priming_scale"):
        sz_note[nm]["nominal_DeltaR"] = nominal_out["DeltaR"]
    sz_note["kpna_pool_scale"]["nominal_DeltaR_rel"] = nominal_out["DeltaR_rel"]
    sz_note["stat1_pool_scale"]["nominal_DeltaR_rel"] = nominal_out["DeltaR_rel"]
    sz_note["baseline_priming_scale"]["nominal_DeltaR_rel"] = nominal_out["DeltaR_rel"]
    log(f"[wp1_2] structural-zero probe done ({probe_s:.2f}s): "
        f"dDeltaR(baseline_priming,u=1)={probe['baseline_priming_scale']['abs_diff_DeltaR_u_1.0']:.3e}, "
        f"dDeltaR_rel(baseline_priming,u=1)={probe['baseline_priming_scale']['abs_diff_DeltaR_rel_u_1.0']:.3e}")

    # ---- self-check gates ----------------------------------------------------------
    sobol_all_s1 = []
    sobol_all_st = []
    for oname, _ in SOBOL_OUTPUTS:
        for r in sobol_out[oname]["rows"]:
            sobol_all_s1.append(r["S1"])
            sobol_all_st.append(r["ST"])
    s1_arr = np.asarray(sobol_all_s1, dtype=float)
    st_arr = np.asarray(sobol_all_st, dtype=float)
    gates = {
        "gate_lhs_n": bool(lhs_res["n"] == LHS_N and lhs_res["shape_ok"] and lhs_res["ids_ok"]
                           and lhs_res["n_failed"] == 0 and lhs_res["n_nonfinite"] == 0
                           and bounds_ok),
        "gate_sobol_n": bool(sob_res["n"] == 12288 and sob_res["shape_ok"] and sob_res["ids_ok"]
                             and sob_res["n_failed"] == 0 and sob_res["n_nonfinite"] == 0),
        "gate_sobol_estimator": bool(validator["pass"]["all"]),
        "sobol_S1_ST_in_bounds": bool(np.all(s1_arr >= -0.1) and np.all(s1_arr <= 1.1)
                                      and np.all(st_arr >= -0.1) and np.all(st_arr <= 1.1)),
        "sobol_ST_ge_S1_minus_0.05": bool(np.all(st_arr >= s1_arr - 0.05)),
        "lhs_parameters_within_bounds": bool(bounds_ok),
        "nominal_roundtrip_pass": bool(nominal_roundtrip["pass"]),
    }
    log(f"[wp1_2] gates self-check: {gates}")

    # ---- artifact hashes -------------------------------------------------------------
    def file_info(p: pathlib.Path) -> dict[str, Any]:
        return {"path": str(p), "bytes": int(p.stat().st_size), "sha256": sha256_of(p)}

    artifacts = {
        "samples": file_info(samples_path),
        "outputs": file_info(outputs_path),
        "prcc": file_info(prcc_path),
        "sobol_indices": file_info(sobol_path),
        "sobol_validator": file_info(validator_path),
    }

    input_modules = {}
    for fn in ("wp1_1_ode_model.py", "wp1_2_model.py", "wp1_2_workers.py"):
        p = HERE / fn
        input_modules[fn] = {"sha256": sha256_of(p), "bytes": int(p.stat().st_size)}

    # ---- summary JSON ----------------------------------------------------------------
    total_wall = time.perf_counter() - wall0
    summary = {
        "wp": "WP1.2-A",
        "title": ("10,000-sample 29-dim LHS + Spearman PRCC + Saltelli/Sobol first-order/total-order "
                  "(N=1024, D=10) + Ishigami estimator self-check (N=4096)"),
        "spec": "analysis/flagship_v2_20261219/wp1_mechanistic_ode/WP1_2_SPEC.md sections 3.2, 4 (gates 3-5)",
        "script": str(pathlib.Path(__file__).resolve()),
        "scientific_boundary": ("dimensionless relative antiviral-ISG exposure metrics (D-026 boundary "
                                "preserved); not an absolute viral measurement and not a clinical endpoint"),
        "run": {
            "timestamp_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
            "python": sys.version.split()[0],
            "executable": sys.executable,
            "platform": platform.platform(),
            "numpy": np.__version__,
            "scipy": __import__("scipy").__version__,
            "total_wall_s": float(total_wall),
            "n_workers": N_WORKERS,
            "chunk_size": CHUNK_SIZE,
            "stage_runtimes_s": {
                "nominal_check": float(nominal_check_s),
                "lhs_design": float(lhs_design_s),
                "lhs_phi_table": float(lhs_phi_s),
                "lhs_eval": float(lhs_res["runtime_s"]),
                "lhs_postprocess_write": float(lhs_post_s),
                "sobol_design": float(sobol_design_s),
                "sobol_eval": float(sob_res["runtime_s"]),
                "sobol_indices_bootstrap_write": float(sobol_post_s),
                "ishigami_validator": float(validator_s),
                "structural_zero_probe": float(probe_s),
            },
        },
        "input_modules_sha256": input_modules,
        "model": {
            "cell": CELL_NAME,
            "cell_profile_nominal": {
                "cell_type": cell.cell_type,
                "r_i": float(cell.r_i),
                "r_iii": float(cell.r_iii),
                "g_base": float(cell.g_base),
                "kpna_tot_nM": [float(v) for v in cell.kpna_tot_nM],
                "stat1_tot_nM": float(cell.stat1_tot_nM),
                "quadrant": cell.quadrant,
            },
            "solver": dict(SOLVER),
            "t_end_h": float(w1.ModelParams().t_end_h),
            "nominal_unit_vector": u_nom.tolist(),
            "nominal_roundtrip": nominal_roundtrip,
            "nominal_outputs": nominal_out,
        },
        "design": {
            "parameter_space": {
                "d": d,
                "names": names,
                "specs": [
                    {"name": s["name"], "kind": s["kind"], "lo": float(s["lo"]),
                     "hi": float(s["hi"]), "nominal": float(s["nominal"]),
                     "group": s["group"]}
                    for s in M.PARAM_SPECS
                ],
            },
            "lhs": {
                "n": LHS_N,
                "d": d,
                "seed": LHS_SEED,
                "method": ("M.lhs_unit(n, d, seed): per-dimension random permutation of the n strata "
                           "with independent uniform jitter inside each stratum; seed=20261220"),
                "mapping": ("M.apply_vector_full(u_i, names, cell) (via wp1_2_workers.worker_unit_vectors) "
                            "maps unit-hypercube row i to (cell_i, params_i); physical parameter table "
                            "reported via M.phi_of(u_i, names)"),
                "sample_id_convention": "sample_id = row index (1-based) in the design matrix returned by M.lhs_unit",
            },
            "sobol": {
                "params": SOBOL_PARAM_NAMES,
                "D": SOBOL_D,
                "N": SOBOL_N,
                "total_evals": sobol_total,
                "seeds": {"A": SOBOL_SEED_A, "B": SOBOL_SEED_B, "bootstrap_base": SOBOL_BOOT_SEED},
                "design": (
                    "A and B are independent U(0,1)^{N x D} draws from numpy.random.default_rng with "
                    "seeds 20261221/20261222 (NOT LHS: replacing column i of an LHS A with column i of "
                    "B would break stratification of AB_i; independent uniform A/B satisfies the "
                    "Saltelli estimator independence assumption). AB_i = A.copy() with column i "
                    "replaced by B[:, i]; evaluation order = [A rows, B rows, AB_0 rows, ..., AB_9 rows]."
                ),
                "param_column_indices_in_29dim": sobol_param_idx,
                "fixed_params": {
                    "n": d - SOBOL_D,
                    "rule": "remaining 19 parameters fixed at their nominal unit-cube values (u_nom = M.nominal_unit_vector(names))",
                    "names": [nm for nm in names if nm not in SOBOL_PARAM_NAMES],
                    "unit_values": {nm: float(u_nom[names.index(nm)]) for nm in names if nm not in SOBOL_PARAM_NAMES},
                },
                "estimators": {
                    "V": "V = np.var(np.r_[f(A), f(B)]) (population variance, ddof=0)",
                    "S1": "S_i = mean(f(B) * (f(AB_i) - f(A))) / V",
                    "ST": "ST_i = mean((f(A) - f(AB_i))**2) / (2*V)",
                },
                "bootstrap": {
                    "n_boot": SOBOL_BOOT_N,
                    "seeds": {"DeltaR": SOBOL_BOOT_SEED, "DeltaR_rel": SOBOL_BOOT_SEED + 1},
                    "resampling": "N design rows resampled with replacement (numpy default_rng.integers); same resample indices used for f(A), f(B), f(AB_i) within one replicate; CI = 2.5/97.5 percentiles",
                },
                "row_layout": {
                    "A": [1, SOBOL_N],
                    "B": [SOBOL_N + 1, 2 * SOBOL_N],
                    **{
                        f"AB_{i}": [2 * SOBOL_N + i * SOBOL_N + 1,
                                    2 * SOBOL_N + (i + 1) * SOBOL_N]
                        for i in range(SOBOL_D)
                    },
                },
            },
        },
        "lhs": {
            "n_samples": int(lhs_res["n"]),
            "n_failed": int(lhs_res["n_failed"]),
            "n_nonfinite": int(lhs_res["n_nonfinite"]),
            "failed_ids": lhs_res["failed_ids"],
            "ids_ok": bool(lhs_res["ids_ok"]),
            "shape_ok": bool(lhs_res["shape_ok"]),
            "runtime_s": float(lhs_res["runtime_s"]),
            "bounds_ok": bool(bounds_ok),
            "bounds_violations": bounds_violations,
            "uniformity_diagnostics": {
                "ks_uniform_max_D": float(np.max(ks_stat)),
                "ks_uniform_min_p": float(np.min(ks_p)),
                "max_abs_spearman_between_design_columns": float(max_abs_spearman),
                "max_abs_spearman_pair": [names[int(i_max)], names[int(j_max)]],
            },
            "parameter_distributions": parameter_distributions,
            "output_distributions": out_stats,
            "probabilities": probabilities,
        },
        "prcc": {
            "method": (
                "Spearman rank partial correlation (PRCC): average ranks of each parameter and of the "
                "output; for parameter j, OLS residual of its rank on the ranks of the other 28 "
                "parameters (with intercept) and OLS residual of the output rank on the same 28 ranks; "
                "PRCC_j = Pearson correlation of the two residuals; "
                "t_j = PRCC_j * sqrt(df / (1 - PRCC_j^2)), two-sided p = 2 * sf(|t_j|, df), "
                "df = n - 2 - k with k = 28 controlled parameters (df = 9970)"
            ),
            "n": LHS_N,
            "k_controls": 28,
            "df": int(LHS_N - 2 - 28),
            "outputs": [oname for oname, _ in SOBOL_OUTPUTS],
            "top8_by_abs_prcc": prcc_top,
            "structural_zero_caveat": (
                "baseline_priming_scale has a structurally invariant DeltaR (see structural_zero); "
                "its PRCC on DeltaR is expected ~0 and must not be read as sampling noise. "
                "All 29 PRCC values are reported in wp1_2_lhs_prcc.tsv (per output, with two-sided p and rank)."
            ),
            "file": str(prcc_path),
        },
        "sobol": {
            "N": SOBOL_N,
            "D": SOBOL_D,
            "total_evals": sobol_total,
            "n_failed": int(sob_res["n_failed"]),
            "n_nonfinite": int(sob_res["n_nonfinite"]),
            "failed_ids": sob_res["failed_ids"],
            "ids_ok": bool(sob_res["ids_ok"]),
            "shape_ok": bool(sob_res["shape_ok"]),
            "runtime_s": float(sob_res["runtime_s"]),
            "outputs": {
                oname: {
                    "V": sobol_out[oname]["V"],
                    "bootstrap": sobol_out[oname]["bootstrap"],
                    "ranking_by_ST": [
                        {"rank_ST": r["rank_ST"], "parameter": r["parameter"], "ST": r["ST"],
                         "ST_lo": r["ST_lo"], "ST_hi": r["ST_hi"],
                         "S1": r["S1"], "S1_lo": r["S1_lo"], "S1_hi": r["S1_hi"]}
                        for r in sorted(sobol_out[oname]["rows"], key=lambda r: r["rank_ST"])
                    ],
                }
                for oname, _ in SOBOL_OUTPUTS
            },
            "file": str(sobol_path),
        },
        "ishigami_validator": {
            "file": str(validator_path),
            "N": validator["N"],
            "D": validator["D"],
            "seeds": validator["seeds"],
            "measured_S1": validator["measured"]["S1"],
            "measured_ST": validator["measured"]["ST"],
            "truth_S1": validator["truth"]["S1"],
            "truth_ST": validator["truth"]["ST"],
            "abs_deviation_S1": validator["abs_deviation"]["S1"],
            "abs_deviation_ST": validator["abs_deviation"]["ST"],
            "max_abs_deviation": validator["max_abs_deviation"],
            "gate_tolerance": validator["gate_tolerance"],
            "pass": validator["pass"],
        },
        "structural_zero": {
            **sz_note,
            "probe_endpoints": probe,
            "probe_note": (
                "End-point probe (u=0.0 / u=1.0 for the parameter, all other 28 coordinates at u_nom), "
                "evaluated with M.apply_vector_full + M.delta_r_of (rtol=1e-9, atol=1e-11, n_eval=145)."
            ),
        },
        "gates_selfcheck": gates,
        "artifacts": artifacts,
    }
    summary_path = HERE / "wp1_2_lhs_sobol_summary.json"
    write_json(summary_path, summary)
    log(f"[wp1_2] wrote {summary_path.name}; total wall {time.perf_counter() - wall0:.1f}s")
    log("[wp1_2] DONE")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
