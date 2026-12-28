#!/usr/bin/env python3
"""
WP1.2-B : M1/M2/M3 mechanistic phase map + 154-cell (47 Q2) phase localisation.

Implements WP1_2_SPEC.md v1.0 (2026-12-20) section 3.3 only. Read-only import of
wp1_2_model.py / wp1_2_workers.py / wp1_1_ode_model.py (never modified here).

Outputs (written next to this script):
  wp1_2_phase_grid_G1.tsv   kappa_scale x kpna_scale, 25 x 25, tone=1, feedback=1
  wp1_2_phase_grid_G2.tsv   tone_scale x feedback_scale, 25 x 25, kappa=1, kpna=1
  wp1_2_phase_cells_154.tsv 154-cell per-cell phase localisation
  wp1_2_phase_summary.json  counts, lists, Fisher exact tests, flip boundary stats

Frozen phase rules (WP1_2_SPEC.md s3.3; thresholds NOT tuned after seeing results):
  tone_lo = tone / 1.25 ; tone_hi = tone * 1.25
  slope   = DeltaR(tone_hi) - DeltaR(tone_lo)
  slope_sign > 0 -> M1 ; < 0 -> M2 ; == 0 -> flat
  M3      : max(DeltaR_rel(tone_lo), DeltaR_rel(tone_hi)) < 0.02  (priority over M1/M2)
  cell layer: slope_rel = slope / (0.5*(DeltaR_hi + DeltaR_lo) + 1e-12)
  phase_critical = feedback_flip OR |slope_rel| < median_154(|slope_rel|)
  feedback_flip  : slope sign sequence over feedback_scale in {0, 0.5, 1, 1.5, 2}
                   contains BOTH a positive and a negative sign.

All quantities are dimensionless relative antiviral-ISG exposure metrics
(L(c,v), DeltaR(c)); NOT viral titers and NOT human virulence (D-026).

Production solver settings (spec s1.7): rtol=1e-9, atol=1e-11, n_eval=145, LSODA,
executed through wp1_2_workers.worker_phase_points (4-core ProcessPoolExecutor).

Run (system python):
  python analysis\\flagship_v2_20261219\\wp1_mechanistic_ode\\wp1_2_phase_map.py
Optional smoke test (tiny grid, outputs to system temp dir, NOT the workspace):
  python ...\\wp1_2_phase_map.py --smoke
"""
from __future__ import annotations

import argparse
import concurrent.futures as cf
import csv
import json
import math
import os
import pathlib
import pickle
import sys
import tempfile
import time
from typing import Any

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import wp1_1_ode_model as w1  # noqa: E402
import wp1_2_model as M  # noqa: E402
import wp1_2_workers as W  # noqa: E402

# ---------------------------------------------------------------------------
# Frozen constants (WP1_2_SPEC.md s3.3)
# ---------------------------------------------------------------------------
RTOL = 1e-9
ATOL = 1e-11
N_EVAL = 145
TONE_BAND = 1.25                      # tone_lo = tone/1.25, tone_hi = tone*1.25
M3_REL_THRESHOLD = 0.02               # frozen in spec; never adjusted after viewing data
N_GRID = 25
G1_KAPPA_RANGE = (0.3, 3.0)           # log grid, kappa_scale (x axis of G1)
G1_KPNA_RANGE = (0.1, 10.0)           # log grid, kpna_scale  (y axis of G1)
G2_TONE_RANGE = (0.1, 10.0)           # log grid, tone_scale (x axis of G2)
G2_FEEDBACK_RANGE = (0.0, 2.0)        # linear grid, feedback_scale (y axis of G2)
FEEDBACK_LEVELS = (0.0, 0.5, 1.0, 1.5, 2.0)
GRID_CELL = "median_cell_154"         # primary output cell (spec s1.6)
MAX_WORKERS = 3   # 4-core box shared with other WP1.2 analysis workers; 3 avoids thrash


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------
def log_grid(lo: float, hi: float, n: int) -> list[float]:
    return [float(lo * (hi / lo) ** (i / (n - 1))) for i in range(n)]


def lin_grid(lo: float, hi: float, n: int) -> list[float]:
    return [float(lo + (hi - lo) * i / (n - 1)) for i in range(n)]


def sign_of(x: float) -> int:
    if x > 0.0:
        return 1
    if x < 0.0:
        return -1
    return 0


def sign_label(s: int) -> str:
    return {1: "M1", -1: "M2", 0: "flat"}[s]


def fmt(v: Any) -> str:
    if isinstance(v, bool):
        return "True" if v else "False"
    if isinstance(v, (int, np.integer)):
        return str(int(v))
    if isinstance(v, (float, np.floating)):
        fv = float(v)
        if not math.isfinite(fv):
            raise ValueError(f"non-finite value in output table: {fv!r}")
        return f"{fv:.12g}"
    return str(v)


def write_tsv(path: pathlib.Path, columns: list[str], rows: list[dict[str, Any]]) -> None:
    with open(path, "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(columns)
        for r in rows:
            w.writerow([fmt(r[c]) for c in columns])


def finite_or_raise(value: float, what: str) -> float:
    if not math.isfinite(value):
        raise RuntimeError(f"non-finite result for {what}: {value!r}")
    return float(value)


CKPT_DIR = pathlib.Path(tempfile.gettempdir()) / "wp1_2_phase_ckpt"
RUN_STATS: list[dict[str, Any]] = []   # per-chunk-group accounting for the summary JSON


def _ckpt_save(path: pathlib.Path, payload: dict[str, Any]) -> None:
    import pickle

    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    with open(tmp, "wb") as fh:
        pickle.dump(payload, fh, protocol=pickle.HIGHEST_PROTOCOL)
    os.replace(tmp, path)


def run_worker_chunks(tasks: list[dict[str, Any]], chunk_size: int, label: str) -> list[dict[str, Any]]:
    """Run wp1_2_workers.worker_phase_points over task chunks with a process pool.

    Robust to a worker process dying (BrokenProcessPool under shared-machine memory
    pressure): unfinished chunks are retried in a fresh pool. Completed chunks are
    checkpointed (pickle, system temp dir) so an interrupted run resumes.
    Order of returned results == order of `tasks`.
    """
    import pickle

    if not tasks:
        return []
    chunks = [tasks[i:i + chunk_size] for i in range(0, len(tasks), chunk_size)]
    n_chunks = len(chunks)
    ckpt_path = CKPT_DIR / f"phase_{label}_{len(tasks)}_c{chunk_size}.pkl"
    saved: dict[str, list[dict[str, Any]]] = {}
    if ckpt_path.exists():
        try:
            with open(ckpt_path, "rb") as fh:
                cand = pickle.load(fh)
            if isinstance(cand, dict) and cand.get("n_tasks") == len(tasks) and cand.get("chunk_size") == chunk_size:
                saved = dict(cand.get("chunks", {}))
        except Exception as exc:  # corrupt checkpoint -> start clean
            print(f"[{label}] checkpoint unreadable ({exc}); starting clean", flush=True)
            saved = {}

    results: list[dict[str, Any] | None] = [None] * len(tasks)
    pending: set[int] = set()
    for idx, ch in enumerate(chunks):
        s = saved.get(str(idx))
        if isinstance(s, list) and len(s) == len(ch):
            start = idx * chunk_size
            results[start:start + len(s)] = s
        else:
            pending.add(idx)
    print(f"[{label}] chunks={n_chunks} resumed={n_chunks - len(pending)} remaining={len(pending)}", flush=True)

    stat = {
        "label": label, "n_tasks": len(tasks), "chunk_size": chunk_size, "n_chunks": n_chunks,
        "resumed_chunks": n_chunks - len(pending), "computed_chunks": 0,
        "pool_attempts": 0, "worker_elapsed_s": 0.0,
    }
    RUN_STATS.append(stat)

    t0 = time.time()
    attempts = 0
    while pending:
        attempts += 1
        if attempts > 25:
            raise RuntimeError(f"[{label}] too many pool failures; {len(pending)} chunks unresolved")
        queue = sorted(pending)
        inflight: dict[Any, int] = {}
        broken = False
        ex = cf.ProcessPoolExecutor(max_workers=MAX_WORKERS)
        try:
            while queue or inflight:
                while queue and len(inflight) < MAX_WORKERS:
                    idx = queue.pop(0)
                    inflight[ex.submit(W.worker_phase_points, chunks[idx])] = idx
                if not inflight:
                    break
                done_futs, _ = cf.wait(list(inflight), return_when=cf.FIRST_COMPLETED)
                for fut in done_futs:
                    idx = inflight.pop(fut)
                    try:
                        res = fut.result()
                    except Exception as exc:
                        print(f"[{label}] chunk {idx} failed ({type(exc).__name__}); will retry", flush=True)
                        broken = True
                        queue.append(idx)
                        continue
                    start = idx * chunk_size
                    results[start:start + len(res)] = res
                    pending.discard(idx)
                    saved[str(idx)] = res
                    stat["computed_chunks"] += 1
                    if len(saved) % 5 == 0 or not pending:
                        _ckpt_save(ckpt_path, {"n_tasks": len(tasks), "chunk_size": chunk_size, "chunks": saved})
                        print(f"[{label}] chunks ok {n_chunks - len(pending)}/{n_chunks}  "
                              f"elapsed {time.time() - t0:.1f}s  (attempt {attempts})", flush=True)
                if broken:
                    for _f2, i2 in list(inflight.items()):
                        queue.append(i2)
                    inflight.clear()
                    break
        finally:
            try:
                ex.shutdown(wait=False, cancel_futures=True)
            except Exception:
                pass
        pending = set(queue)

    stat["pool_attempts"] = attempts
    stat["worker_elapsed_s"] = round(time.time() - t0, 1)
    _ckpt_save(ckpt_path, {"n_tasks": len(tasks), "chunk_size": chunk_size, "chunks": saved})
    out: list[dict[str, Any]] = []
    for r in results:
        if r is None:
            raise RuntimeError(f"[{label}] missing result after retries")
        out.append(r)
    if len(out) != len(tasks):
        raise RuntimeError(f"[{label}] result count mismatch: {len(out)} != {len(tasks)}")
    for t, r in zip(tasks, out):
        for f in ("kappa_scale", "kpna_scale", "tone_scale", "feedback_scale"):
            if float(r[f]) != float(t[f]):
                raise RuntimeError(f"[{label}] worker result order mismatch on field {f}")
    return out


# ---------------------------------------------------------------------------
# Grid task construction / assembly
# ---------------------------------------------------------------------------
def build_grid_tasks(
    x_axis: str,
    y_axis: str,
    xs: list[float],
    ys: list[float],
    fixed: dict[str, float],
) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    metas: list[dict[str, Any]] = []
    tasks: list[dict[str, Any]] = []
    for i, xv in enumerate(xs):
        for j, yv in enumerate(ys):
            g = {"kappa_scale": 1.0, "kpna_scale": 1.0, "tone_scale": 1.0, "feedback_scale": 1.0}
            g[x_axis] = float(xv)
            g[y_axis] = float(yv)
            for k, v in fixed.items():
                g[k] = float(v)
            for tag, mult in (("lo", 1.0 / TONE_BAND), ("hi", TONE_BAND)):
                tone = g["tone_scale"] * mult
                metas.append({
                    "row_i": i, "col_j": j, "x_value": float(xv), "y_value": float(yv),
                    "tone_tag": tag, "tone_value": float(tone),
                    "kappa_scale": float(g["kappa_scale"]), "kpna_scale": float(g["kpna_scale"]),
                    "tone_scale": float(g["tone_scale"]), "feedback_scale": float(g["feedback_scale"]),
                })
                tasks.append({
                    "cell": GRID_CELL,
                    "kappa_scale": float(g["kappa_scale"]),
                    "kpna_scale": float(g["kpna_scale"]),
                    "tone_scale": float(tone),
                    "feedback_scale": float(g["feedback_scale"]),
                    "need_mock": True,
                })
    return metas, tasks


def assemble_grid(
    metas: list[dict[str, Any]],
    results: list[dict[str, Any]],
    nx: int,
    ny: int,
    x_axis: str,
    y_axis: str,
    fixed: dict[str, float],
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    lut: dict[tuple[int, int, str], dict[str, Any]] = {}
    meta_lut: dict[tuple[int, int], dict[str, Any]] = {}
    for m, r in zip(metas, results):
        lut[(m["row_i"], m["col_j"], m["tone_tag"])] = r
        if m["tone_tag"] == "lo":
            meta_lut[(m["row_i"], m["col_j"])] = m

    rows: list[dict[str, Any]] = []
    for i in range(nx):
        for j in range(ny):
            rlo = lut[(i, j, "lo")]
            rhi = lut[(i, j, "hi")]
            m0 = meta_lut[(i, j)]
            dr_lo = finite_or_raise(rlo["DeltaR"], f"grid({x_axis},{y_axis}) i={i} j={j} lo DeltaR")
            dr_hi = finite_or_raise(rhi["DeltaR"], f"grid({x_axis},{y_axis}) i={i} j={j} hi DeltaR")
            rel_lo = finite_or_raise(rlo["DeltaR_rel"], f"grid({x_axis},{y_axis}) i={i} j={j} lo DeltaR_rel")
            rel_hi = finite_or_raise(rhi["DeltaR_rel"], f"grid({x_axis},{y_axis}) i={i} j={j} hi DeltaR_rel")
            slope = dr_hi - dr_lo
            s = sign_of(slope)
            max_rel = max(rel_lo, rel_hi)
            is_m3 = bool(max_rel < M3_REL_THRESHOLD)
            m1m2 = sign_label(s)
            phase = "M3" if is_m3 else m1m2
            rows.append({
                "row_i": i, "col_j": j,
                "x_axis": x_axis, "y_axis": y_axis,
                "x_value": m0["x_value"], "y_value": m0["y_value"],
                "kappa_scale": m0["kappa_scale"], "kpna_scale": m0["kpna_scale"],
                "tone_scale": m0["tone_scale"], "feedback_scale": m0["feedback_scale"],
                "tone_lo": m0["tone_scale"] / TONE_BAND,
                "tone_hi": m0["tone_scale"] * TONE_BAND,
                "DeltaR_lo": dr_lo, "DeltaR_hi": dr_hi,
                "DeltaR_rel_lo": rel_lo, "DeltaR_rel_hi": rel_hi,
                "max_DeltaR_rel": max_rel,
                "slope": slope, "slope_sign": s,
                "m1m2_label": m1m2, "is_M3": is_m3, "phase_label": phase,
            })

    phase_counts = {"M1": 0, "M2": 0, "M3": 0, "flat": 0}
    m1m2_counts = {"M1": 0, "M2": 0, "flat": 0}
    m3_slope_breakdown = {"M1": 0, "M2": 0, "flat": 0}
    for r in rows:
        phase_counts[r["phase_label"]] += 1
        m1m2_counts[r["m1m2_label"]] += 1
        if r["is_M3"]:
            m3_slope_breakdown[r["m1m2_label"]] += 1

    def rng(key: str) -> list[float]:
        vals = [r[key] for r in rows]
        return [float(min(vals)), float(max(vals))]

    # Descriptive M1/M2 boundary statistics (raw slope sign, before M3 swallow).
    def neighbour_transitions(axis: str) -> int:
        n = 0
        if axis == "x":
            for j in range(ny):
                seq = [lut_sign(i, j) for i in range(nx)]
                n += sum(1 for a, b in zip(seq[:-1], seq[1:]) if a != 0 and b != 0 and a != b)
        else:
            for i in range(nx):
                seq = [lut_sign(i, j) for j in range(ny)]
                n += sum(1 for a, b in zip(seq[:-1], seq[1:]) if a != 0 and b != 0 and a != b)
        return n

    sign_lut = {(r["row_i"], r["col_j"]): r["slope_sign"] for r in rows}

    def lut_sign(i: int, j: int) -> int:
        return int(sign_lut[(i, j)])

    row_transitions: list[dict[str, Any]] = []
    if y_axis == "feedback_scale":
        # "flip boundary": slope sign changes along the feedback axis for a fixed tone row.
        for i in range(nx):
            seq = [lut_sign(i, j) for j in range(ny)]
            trans = []
            trans_non_m3 = []
            for j in range(1, ny):
                a, b = seq[j - 1], seq[j]
                if a != 0 and b != 0 and a != b:
                    rec = {"col_j": j, "feedback_scale": float(rows[i * ny + j]["feedback_scale"]),
                           "sign_prev": a, "sign_curr": b}
                    trans.append(rec)
                    if not (rows[i * ny + (j - 1)]["is_M3"] or rows[i * ny + j]["is_M3"]):
                        trans_non_m3.append(rec)
            n_pos = sum(1 for s in seq if s > 0)
            n_neg = sum(1 for s in seq if s < 0)
            n_zero = sum(1 for s in seq if s == 0)
            n_m3 = sum(1 for j in range(ny) if rows[i * ny + j]["is_M3"])
            row_transitions.append({
                "row_i": i,
                "tone_scale": float(rows[i * ny]["tone_scale"]),
                "n_pos": n_pos, "n_neg": n_neg, "n_zero": n_zero, "n_m3": n_m3,
                "has_both_signs": bool(n_pos > 0 and n_neg > 0),
                "n_adjacent_sign_transitions": len(trans),
                "transitions": trans,
                "n_adjacent_sign_transitions_non_M3": len(trans_non_m3),
                "transitions_non_M3": trans_non_m3,
            })
        n_adj = sum(r["n_adjacent_sign_transitions"] for r in row_transitions)
        n_adj_non_m3 = sum(r["n_adjacent_sign_transitions_non_M3"] for r in row_transitions)
        n_rows_both = sum(1 for r in row_transitions if r["has_both_signs"])
        boundary_stats = {
            "definition": "adjacent grid points along the feedback_scale axis (fixed tone row) whose raw slope_sign is non-zero and changes sign (M1<->M2); computed on raw pre-M3 slope sign, plus a non-M3 subset",
            "n_rows_total": nx,
            "n_rows_with_both_signs": n_rows_both,
            "n_adjacent_sign_transitions": n_adj,
            "n_adjacent_sign_transitions_non_M3": n_adj_non_m3,
            "rows": row_transitions,
        }
    else:
        boundary_stats = {
            "definition": "adjacent grid points along the kappa_scale (x) / kpna_scale (y) axes whose raw slope_sign is non-zero and changes sign (M1<->M2); pre-M3 raw sign",
            "n_adjacent_sign_transitions_along_x": neighbour_transitions("x"),
            "n_adjacent_sign_transitions_along_y": neighbour_transitions("y"),
            "n_rows_with_both_signs": sum(
                1 for j in range(ny)
                if any(lut_sign(i, j) > 0 for i in range(nx)) and any(lut_sign(i, j) < 0 for i in range(nx))
            ),
        }

    stats = {
        "x_axis": x_axis,
        "y_axis": y_axis,
        "x_values": [float(rows[i * ny]["x_value"]) for i in range(nx)],
        "y_values": [float(rows[j]["y_value"]) for j in range(ny)],
        "fixed_axes": fixed,
        "n_points": len(rows),
        "grid_shape": [nx, ny],
        "phase_counts": phase_counts,
        "m1m2_counts_before_m3": m1m2_counts,
        "m3_slope_sign_breakdown": m3_slope_breakdown,
        "ranges": {
            "DeltaR_lo": rng("DeltaR_lo"), "DeltaR_hi": rng("DeltaR_hi"),
            "DeltaR_rel_lo": rng("DeltaR_rel_lo"), "DeltaR_rel_hi": rng("DeltaR_rel_hi"),
            "max_DeltaR_rel": rng("max_DeltaR_rel"), "slope": rng("slope"),
        },
        "boundary": boundary_stats,
    }
    return rows, stats


# ---------------------------------------------------------------------------
# Cell layer
# ---------------------------------------------------------------------------
def build_cell_tasks(profiles_sorted: list[Any]) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    metas: list[dict[str, Any]] = []
    tasks: list[dict[str, Any]] = []
    for p in profiles_sorted:
        metas.append({"cell_type": p.cell_type, "kind": "nominal", "feedback_scale": 1.0,
                      "tone_tag": "nominal", "tone_value": 1.0})
        tasks.append({"cell": p.cell_type, "kappa_scale": 1.0, "kpna_scale": 1.0,
                      "tone_scale": 1.0, "feedback_scale": 1.0, "need_mock": True})
        for fb in FEEDBACK_LEVELS:
            for tag, mult in (("lo", 1.0 / TONE_BAND), ("hi", TONE_BAND)):
                tone = 1.0 * mult
                metas.append({"cell_type": p.cell_type, "kind": "band", "feedback_scale": float(fb),
                              "tone_tag": tag, "tone_value": float(tone)})
                tasks.append({"cell": p.cell_type, "kappa_scale": 1.0, "kpna_scale": 1.0,
                              "tone_scale": float(tone), "feedback_scale": float(fb),
                              "need_mock": bool(fb == 1.0)})
    return metas, tasks


def load_wp1_1_nominal() -> dict[str, dict[str, float]]:
    path = HERE / "wp1_1_nominal_154cells.tsv"
    out: dict[str, dict[str, float]] = {}
    with open(path, "r", encoding="utf-8", newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            out[r["cell_type"]] = {
                "rank_delta": int(r["rank_delta"]),
                "DeltaR": float(r["DeltaR"]),
                "DeltaR_rel": float(r["DeltaR_rel_mock"]),
                "L_mock": float(r["L_mock"]),
                "L_ebov": float(r["L_ebov"]),
                "L_bdbv": float(r["L_bdbv"]),
            }
    return out


def sanitize_json(obj: Any) -> Any:
    if isinstance(obj, dict):
        return {str(k): sanitize_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [sanitize_json(v) for v in obj]
    if isinstance(obj, (bool, np.bool_)):
        return bool(obj)
    if isinstance(obj, (int, np.integer)):
        return int(obj)
    if isinstance(obj, (float, np.floating)):
        fv = float(obj)
        if math.isfinite(fv):
            return fv
        return None
    return obj


def fisher_pair(q2_pos: list[bool], rest_pos: list[bool]) -> dict[str, Any]:
    from scipy.stats import fisher_exact

    a = int(sum(1 for x in q2_pos if x))
    b = int(len(q2_pos) - a)
    c = int(sum(1 for x in rest_pos if x))
    d = int(len(rest_pos) - c)
    table = [[a, b], [c, d]]
    odds_ratio, p_two_sided = fisher_exact(table, alternative="two-sided")
    or_f = float(odds_ratio)
    finite = math.isfinite(or_f)
    return {
        "test": "scipy.stats.fisher_exact(table, alternative='two-sided')",
        "table_layout": "[[Q2_positive, Q2_negative], [other107_positive, other107_negative]]",
        "table": table,
        "n_Q2": len(q2_pos), "n_other107": len(rest_pos),
        "odds_ratio": or_f if finite else None,
        "odds_ratio_nonfinite": (not finite),
        "odds_ratio_raw": str(or_f) if not finite else None,
        "p_two_sided": float(p_two_sided),
    }


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--smoke", action="store_true", help="tiny dry-run; outputs go to system temp dir")
    args = ap.parse_args()

    t_start = time.time()
    n_grid = 3 if args.smoke else N_GRID
    out_dir = (pathlib.Path(tempfile.gettempdir()) / "wp1_2_phase_smoke") if args.smoke else HERE
    out_dir.mkdir(parents=True, exist_ok=True)
    print(f"[setup] smoke={args.smoke} n_grid={n_grid} out_dir={out_dir}", flush=True)

    # --- profiles / cells -------------------------------------------------
    profiles = W.get_profiles()
    if len(profiles) != 154:
        raise RuntimeError(f"expected 154 HPA cell profiles, got {len(profiles)}")
    profiles_sorted = sorted(profiles, key=lambda c: (int(c.delta_rank), c.cell_type))
    if len({int(c.delta_rank) for c in profiles}) != 154:
        raise RuntimeError("delta_rank is not a unique 1..154 key")
    n_q2 = sum(1 for c in profiles if c.quadrant == "Q2_highD_lowK")
    if n_q2 != 47:
        raise RuntimeError(f"expected 47 Q2_highD_lowK cells, got {n_q2}")
    print(f"[profiles] loaded {len(profiles)} cells, Q2_highD_lowK={n_q2}", flush=True)

    if args.smoke:
        profiles_sorted = profiles_sorted[:6]
        # make sure at least one Q2 cell is in the smoke subset
        q2_first = next(c for c in profiles if c.quadrant == "Q2_highD_lowK")
        if q2_first.cell_type not in {c.cell_type for c in profiles_sorted}:
            profiles_sorted = profiles_sorted + [q2_first]

    # --- grid axes --------------------------------------------------------
    g1_kappa = log_grid(G1_KAPPA_RANGE[0], G1_KAPPA_RANGE[1], n_grid)
    g1_kpna = log_grid(G1_KPNA_RANGE[0], G1_KPNA_RANGE[1], n_grid)
    g2_tone = log_grid(G2_TONE_RANGE[0], G2_TONE_RANGE[1], n_grid)
    g2_fb = lin_grid(G2_FEEDBACK_RANGE[0], G2_FEEDBACK_RANGE[1], n_grid)

    print("[grid G1] building tasks ...", flush=True)
    meta_g1, tasks_g1 = build_grid_tasks(
        "kappa_scale", "kpna_scale", g1_kappa, g1_kpna,
        {"tone_scale": 1.0, "feedback_scale": 1.0},
    )
    res_g1 = run_worker_chunks(tasks_g1, chunk_size=10, label="grid G1")

    print("[grid G2] building tasks ...", flush=True)
    meta_g2, tasks_g2 = build_grid_tasks(
        "tone_scale", "feedback_scale", g2_tone, g2_fb,
        {"kappa_scale": 1.0, "kpna_scale": 1.0},
    )
    res_g2 = run_worker_chunks(tasks_g2, chunk_size=10, label="grid G2")

    print("[grid] assembling ...", flush=True)
    rows_g1, stats_g1 = assemble_grid(
        meta_g1, res_g1, n_grid, n_grid, "kappa_scale", "kpna_scale",
        {"tone_scale": 1.0, "feedback_scale": 1.0},
    )
    rows_g2, stats_g2 = assemble_grid(
        meta_g2, res_g2, n_grid, n_grid, "tone_scale", "feedback_scale",
        {"kappa_scale": 1.0, "kpna_scale": 1.0},
    )

    grid_columns = [
        "row_i", "col_j", "x_axis", "y_axis", "x_value", "y_value",
        "kappa_scale", "kpna_scale", "tone_scale", "feedback_scale",
        "tone_lo", "tone_hi",
        "DeltaR_lo", "DeltaR_hi", "DeltaR_rel_lo", "DeltaR_rel_hi", "max_DeltaR_rel",
        "slope", "slope_sign", "m1m2_label", "is_M3", "phase_label",
    ]
    write_tsv(out_dir / "wp1_2_phase_grid_G1.tsv", grid_columns, rows_g1)
    write_tsv(out_dir / "wp1_2_phase_grid_G2.tsv", grid_columns, rows_g2)
    print(f"[grid] wrote G1 ({len(rows_g1)} rows) / G2 ({len(rows_g2)} rows)", flush=True)

    # --- 154-cell phase localisation --------------------------------------
    print("[cells] building tasks ...", flush=True)
    meta_c, tasks_c = build_cell_tasks(profiles_sorted)
    res_c = run_worker_chunks(tasks_c, chunk_size=11, label="cells")

    recs: dict[str, dict[str, Any]] = {}
    for m, r in zip(meta_c, res_c):
        d = recs.setdefault(m["cell_type"], {"nominal": None, "bands": {}})
        if m["kind"] == "nominal":
            d["nominal"] = r
        else:
            d["bands"][(float(m["feedback_scale"]), m["tone_tag"])] = r

    wp11 = load_wp1_1_nominal()
    cell_rows: list[dict[str, Any]] = []
    max_abs_dr = 0.0
    max_abs_rel = 0.0
    max_abs_lmock = 0.0
    max_rel_dr = 0.0
    max_rel_rel = 0.0
    max_rel_lmock = 0.0
    n_compared = 0

    for p in profiles_sorted:
        d = recs[p.cell_type]
        nom = d["nominal"]
        bands = d["bands"]
        dr_nom = finite_or_raise(nom["DeltaR"], f"cell {p.cell_type} nominal DeltaR")
        rel_nom = finite_or_raise(nom["DeltaR_rel"], f"cell {p.cell_type} nominal DeltaR_rel")
        lmock_nom = finite_or_raise(nom["L_mock"], f"cell {p.cell_type} nominal L_mock")

        slopes: dict[float, float] = {}
        signs: dict[float, int] = {}
        band_vals: dict[float, dict[str, float]] = {}
        for fb in FEEDBACK_LEVELS:
            lo = bands[(fb, "lo")]
            hi = bands[(fb, "hi")]
            dr_lo = finite_or_raise(lo["DeltaR"], f"cell {p.cell_type} fb={fb} lo DeltaR")
            dr_hi = finite_or_raise(hi["DeltaR"], f"cell {p.cell_type} fb={fb} hi DeltaR")
            sl = dr_hi - dr_lo
            slopes[float(fb)] = sl
            signs[float(fb)] = sign_of(sl)
            band_vals[float(fb)] = {"DeltaR_lo": dr_lo, "DeltaR_hi": dr_hi}

        slope_nom = slopes[1.0]
        rel_lo = finite_or_raise(bands[(1.0, "lo")]["DeltaR_rel"], f"cell {p.cell_type} fb=1 lo DeltaR_rel")
        rel_hi = finite_or_raise(bands[(1.0, "hi")]["DeltaR_rel"], f"cell {p.cell_type} fb=1 hi DeltaR_rel")
        max_rel = max(rel_lo, rel_hi)
        slope_rel = slope_nom / (0.5 * (band_vals[1.0]["DeltaR_hi"] + band_vals[1.0]["DeltaR_lo"]) + 1e-12)
        phase_m1m2 = sign_label(signs[1.0])
        is_m3 = bool(max_rel < M3_REL_THRESHOLD)
        phase_label = "M3" if is_m3 else phase_m1m2
        flip = bool(any(s > 0 for s in signs.values()) and any(s < 0 for s in signs.values()))

        # reconciliation against the frozen WP1.1 nominal TSV
        w = wp11.get(p.cell_type)
        abs_dr = abs_rel = abs_lm = float("nan")
        rdr = rrel = rlm = float("nan")
        if w is not None:
            abs_dr = abs(dr_nom - w["DeltaR"])
            abs_rel = abs(rel_nom - w["DeltaR_rel"])
            abs_lm = abs(lmock_nom - w["L_mock"])
            rdr = abs_dr / max(abs(w["DeltaR"]), 1e-12)
            rrel = abs_rel / max(abs(w["DeltaR_rel"]), 1e-12)
            rlm = abs_lm / max(abs(w["L_mock"]), 1e-12)
            max_abs_dr = max(max_abs_dr, abs_dr)
            max_abs_rel = max(max_abs_rel, abs_rel)
            max_abs_lmock = max(max_abs_lmock, abs_lm)
            max_rel_dr = max(max_rel_dr, rdr)
            max_rel_rel = max(max_rel_rel, rrel)
            max_rel_lmock = max(max_rel_lmock, rlm)
            n_compared += 1

        cell_rows.append({
            "rank_delta": int(p.delta_rank),
            "cell_type": p.cell_type,
            "quadrant": p.quadrant,
            "delta_frozen": float(p.delta_frozen),
            "kpna_sum_nM": float(sum(p.kpna_tot_nM)),
            "R_I": float(p.r_i),
            "R_III": float(p.r_iii),
            "G_base": float(p.g_base),
            "L_mock": lmock_nom,
            "L_ebov": finite_or_raise(nom["L_ebov"], f"cell {p.cell_type} L_ebov"),
            "L_bdbv": finite_or_raise(nom["L_bdbv"], f"cell {p.cell_type} L_bdbv"),
            "DeltaR": dr_nom,
            "DeltaR_rel": rel_nom,
            "DeltaR_lo_fb1": band_vals[1.0]["DeltaR_lo"],
            "DeltaR_hi_fb1": band_vals[1.0]["DeltaR_hi"],
            "DeltaR_rel_lo_fb1": rel_lo,
            "DeltaR_rel_hi_fb1": rel_hi,
            "max_DeltaR_rel_fb1": max_rel,
            "is_M3": is_m3,
            "slope_nominal": slope_nom,
            "slope_rel": slope_rel,
            "phase_M1M2_nominal": phase_m1m2,
            "phase_label": phase_label,
            "slope_fb0": slopes[0.0], "slope_fb05": slopes[0.5], "slope_fb1": slopes[1.0],
            "slope_fb15": slopes[1.5], "slope_fb2": slopes[2.0],
            "slope_sign_fb0": signs[0.0], "slope_sign_fb05": signs[0.5], "slope_sign_fb1": signs[1.0],
            "slope_sign_fb15": signs[1.5], "slope_sign_fb2": signs[2.0],
            "feedback_flip": flip,
            "phase_critical": False,  # filled after the median threshold is known
            "DeltaR_wp1_1": w["DeltaR"] if w else float("nan"),
            "DeltaR_rel_wp1_1": w["DeltaR_rel"] if w else float("nan"),
            "abs_diff_DeltaR_vs_wp1_1": abs_dr,
            "abs_diff_DeltaR_rel_vs_wp1_1": abs_rel,
            "rank_delta_wp1_1": w["rank_delta"] if w else -1,
        })

    # phase_critical: |slope_rel| < median_154(|slope_rel|), threshold frozen pre-data
    abs_slope_rel = np.array([abs(r["slope_rel"]) for r in cell_rows], dtype=float)
    if not np.all(np.isfinite(abs_slope_rel)):
        raise RuntimeError("non-finite slope_rel in cell layer")
    crit_threshold = float(np.median(abs_slope_rel))
    for r in cell_rows:
        r["phase_critical"] = bool(r["feedback_flip"] or (abs(r["slope_rel"]) < crit_threshold))

    cell_columns = [
        "rank_delta", "cell_type", "quadrant", "delta_frozen", "kpna_sum_nM",
        "R_I", "R_III", "G_base",
        "L_mock", "L_ebov", "L_bdbv", "DeltaR", "DeltaR_rel",
        "DeltaR_lo_fb1", "DeltaR_hi_fb1", "DeltaR_rel_lo_fb1", "DeltaR_rel_hi_fb1",
        "max_DeltaR_rel_fb1", "is_M3",
        "slope_nominal", "slope_rel", "phase_M1M2_nominal", "phase_label",
        "slope_fb0", "slope_fb05", "slope_fb1", "slope_fb15", "slope_fb2",
        "slope_sign_fb0", "slope_sign_fb05", "slope_sign_fb1", "slope_sign_fb15", "slope_sign_fb2",
        "feedback_flip", "phase_critical",
        "DeltaR_wp1_1", "DeltaR_rel_wp1_1",
        "abs_diff_DeltaR_vs_wp1_1", "abs_diff_DeltaR_rel_vs_wp1_1", "rank_delta_wp1_1",
    ]
    write_tsv(out_dir / "wp1_2_phase_cells_154.tsv", cell_columns, cell_rows)
    print(f"[cells] wrote {len(cell_rows)} rows; median|slope_rel| threshold = {crit_threshold:.12g}", flush=True)

    # ------------------------------------------------------------------
    # Direct check: fast QSS (production tolerance) vs WP1.1 reference QSS
    # (solve_qss_ode). The frozen WP1.1 nominal TSV was produced by the
    # 15-state full ODE (solve_full_ode), so it is NOT the QSS reference and
    # carries the documented full-ODE -> QSS reduction gap.
    # ------------------------------------------------------------------
    print("[reconcile] fast QSS vs WP1.1 reference QSS (solve_qss_ode) ...", flush=True)
    ref_check_names = [
        "median_cell_154", "pdcs", "urothelial cells", "ocular epithelial cells", "plasma cells",
        "enterocytes", "retinal pigment epithelial cells", "epididymal basal cells",
        "podocytes", "monocyte progenitors", "retinal horizontal cells", "erythrocyte progenitors",
    ]
    prof_by_name = {p.cell_type: p for p in profiles}
    median_cell_obj = M.make_median_cell(profiles)
    ref_check_rows: list[dict[str, Any]] = []
    ref_max_rel = {"L_mock": 0.0, "L_ebov": 0.0, "L_bdbv": 0.0, "DeltaR": 0.0}
    pf_nom = w1.ModelParams()
    ref_ckpt_path = CKPT_DIR / f"phase_refcheck_{len(ref_check_names)}.pkl"
    ref_cached = None
    if ref_ckpt_path.exists():
        try:
            with open(ref_ckpt_path, "rb") as fh:
                cand = pickle.load(fh)
            if isinstance(cand, dict) and cand.get("names") == ref_check_names:
                ref_cached = cand
        except Exception as exc:
            print(f"[reconcile] ref-check checkpoint unreadable ({exc}); recomputing", flush=True)
            ref_cached = None
    ref_from_cache = ref_cached is not None
    if ref_cached is not None:
        ref_check_rows = ref_cached["rows"]
        ref_max_rel = ref_cached["max_rel"]
        print(f"[reconcile] loaded reference-QSS check from checkpoint (n_cells={len(ref_check_rows)})", flush=True)
    else:
        for nm in ref_check_names:
            cobj = median_cell_obj if nm == "median_cell_154" else prof_by_name.get(nm)
            if cobj is None:
                continue
            fast = M.delta_r_of(cobj, pf_nom, rtol=RTOL, atol=ATOL, n_eval=N_EVAL, need_mock=True)
            rl: dict[str, float] = {}
            for v in ("mock", "ebov", "bdbv"):
                r = w1.solve_qss_ode(cobj, v, pf_nom, rtol=1e-10, atol=1e-12, n_eval=N_EVAL)
                rl[v] = float(r["L_isg"])
            d_ref = rl["bdbv"] - rl["ebov"]
            rels = {
                "L_mock": abs(fast["L_mock"] - rl["mock"]) / max(abs(rl["mock"]), 1e-12),
                "L_ebov": abs(fast["L_ebov"] - rl["ebov"]) / max(abs(rl["ebov"]), 1e-12),
                "L_bdbv": abs(fast["L_bdbv"] - rl["bdbv"]) / max(abs(rl["bdbv"]), 1e-12),
                "DeltaR": abs(fast["DeltaR"] - d_ref) / max(abs(d_ref), 1e-12),
            }
            for k, v in rels.items():
                ref_max_rel[k] = max(ref_max_rel[k], float(v))
            ref_check_rows.append({
                "cell_type": nm,
                "fast_L_mock": fast["L_mock"], "fast_L_ebov": fast["L_ebov"],
                "fast_L_bdbv": fast["L_bdbv"], "fast_DeltaR": fast["DeltaR"],
                "fast_DeltaR_rel": fast["DeltaR_rel"],
                "ref_qss_L_mock": rl["mock"], "ref_qss_L_ebov": rl["ebov"],
                "ref_qss_L_bdbv": rl["bdbv"], "ref_qss_DeltaR": d_ref,
                "rel_diff_L_mock": rels["L_mock"], "rel_diff_L_ebov": rels["L_ebov"],
                "rel_diff_L_bdbv": rels["L_bdbv"], "rel_diff_DeltaR": rels["DeltaR"],
            })
            print(f"[reconcile] {nm}: rel_diff_DeltaR={rels['DeltaR']:.3e}", flush=True)
        _ckpt_save(ref_ckpt_path, {"names": ref_check_names, "rows": ref_check_rows, "max_rel": ref_max_rel})
    print(f"[reconcile] fast vs reference QSS max rel diff: {ref_max_rel} (n_cells={len(ref_check_rows)})", flush=True)

    # ------------------------------------------------------------------
    # Summary JSON
    # ------------------------------------------------------------------
    def count_phase(rows: list[dict[str, Any]], key: str = "phase_label") -> dict[str, int]:
        c = {"M1": 0, "M2": 0, "M3": 0, "flat": 0}
        for r in rows:
            c[r[key]] += 1
        return c

    def names_where(rows: list[dict[str, Any]], fn) -> list[str]:
        return sorted(r["cell_type"] for r in rows if fn(r))

    q2_rows = [r for r in cell_rows if r["quadrant"] == "Q2_highD_lowK"]
    other_rows = [r for r in cell_rows if r["quadrant"] != "Q2_highD_lowK"]
    if not args.smoke:
        if len(cell_rows) != 154:
            raise RuntimeError(f"cell rows in table = {len(cell_rows)} (expected 154)")
        if len(q2_rows) != 47:
            raise RuntimeError(f"Q2 rows in table = {len(q2_rows)} (expected 47)")
        if len(other_rows) != 107:
            raise RuntimeError(f"non-Q2 rows in table = {len(other_rows)} (expected 107)")

    flip_names = names_where(cell_rows, lambda r: r["feedback_flip"])
    crit_names = names_where(cell_rows, lambda r: r["phase_critical"])
    m3_names = names_where(cell_rows, lambda r: r["is_M3"])

    def block(rows: list[dict[str, Any]]) -> dict[str, Any]:
        return {
            "n": len(rows),
            "phase_counts": count_phase(rows),
            "m1m2_counts_nominal": {
                "M1": sum(1 for r in rows if r["phase_M1M2_nominal"] == "M1"),
                "M2": sum(1 for r in rows if r["phase_M1M2_nominal"] == "M2"),
                "flat": sum(1 for r in rows if r["phase_M1M2_nominal"] == "flat"),
            },
            "M3_count": sum(1 for r in rows if r["is_M3"]),
            "M1_names": names_where(rows, lambda r: r["phase_label"] == "M1"),
            "M2_names": names_where(rows, lambda r: r["phase_label"] == "M2"),
            "M3_names": names_where(rows, lambda r: r["phase_label"] == "M3"),
            "flat_names": names_where(rows, lambda r: r["phase_label"] == "flat"),
            "feedback_flip_count": sum(1 for r in rows if r["feedback_flip"]),
            "feedback_flip_names": names_where(rows, lambda r: r["feedback_flip"]),
            "phase_critical_count": sum(1 for r in rows if r["phase_critical"]),
            "phase_critical_names": names_where(rows, lambda r: r["phase_critical"]),
            "slope_rel_min": float(min(r["slope_rel"] for r in rows)),
            "slope_rel_max": float(max(r["slope_rel"] for r in rows)),
            "slope_rel_median_abs": float(np.median([abs(r["slope_rel"]) for r in rows])),
        }

    # Flip cells listed one by one, with the full 5-level sign sequence.
    flip_records = []
    for r in sorted(cell_rows, key=lambda x: x["cell_type"]):
        if not r["feedback_flip"]:
            continue
        seq = [r["slope_sign_fb0"], r["slope_sign_fb05"], r["slope_sign_fb1"],
               r["slope_sign_fb15"], r["slope_sign_fb2"]]
        seq_lbl = [sign_label(s) for s in seq]
        first_nonzero = next((s for s in seq if s != 0), 0)
        last_nonzero = next((s for s in reversed(seq) if s != 0), 0)
        direction = ("M1->M2" if (first_nonzero > 0 and last_nonzero < 0)
                     else "M2->M1" if (first_nonzero < 0 and last_nonzero > 0)
                     else "non-monotonic")
        flip_records.append({
            "cell_type": r["cell_type"],
            "quadrant": r["quadrant"],
            "phase_M1M2_nominal": r["phase_M1M2_nominal"],
            "phase_label": r["phase_label"],
            "is_M3": r["is_M3"],
            "slope_rel": r["slope_rel"],
            "feedback_levels": list(FEEDBACK_LEVELS),
            "slope_sign_sequence": seq,
            "phase_sequence": seq_lbl,
            "slope_sequence": [r["slope_fb0"], r["slope_fb05"], r["slope_fb1"],
                               r["slope_fb15"], r["slope_fb2"]],
            "flip_direction": direction,
        })

    fisher_flip = fisher_pair([r["feedback_flip"] for r in q2_rows],
                              [r["feedback_flip"] for r in other_rows])
    fisher_crit = fisher_pair([r["phase_critical"] for r in q2_rows],
                              [r["phase_critical"] for r in other_rows])
    # secondary (descriptive, not the pre-registered primary tests)
    fisher_m3 = fisher_pair([r["is_M3"] for r in q2_rows], [r["is_M3"] for r in other_rows])
    non_m3 = [r for r in cell_rows if not r["is_M3"]]
    fisher_m1 = fisher_pair([r["phase_M1M2_nominal"] == "M1" for r in non_m3 if r["quadrant"] == "Q2_highD_lowK"],
                            [r["phase_M1M2_nominal"] == "M1" for r in non_m3 if r["quadrant"] != "Q2_highD_lowK"])

    grid_total_phase = {
        k: int(stats_g1["phase_counts"][k] + stats_g2["phase_counts"][k])
        for k in ("M1", "M2", "M3", "flat")
    }
    # SPEC gate 7 wording: "M1, M2, M3 at least once each" across the phase maps
    # (evaluated on the union of G1 and G2; per-grid counts are reported as-is).
    all_phase_present = all(grid_total_phase[k] > 0 for k in ("M1", "M2", "M3"))

    gate_checks = {
        "grid_G1_complete_25x25": bool(len(rows_g1) == n_grid * n_grid),
        "grid_G2_complete_25x25": bool(len(rows_g2) == n_grid * n_grid),
        "grid_M1_M2_M3_all_present": bool(all_phase_present if n_grid == N_GRID else True),
        "cells_table_154_rows": None if args.smoke else bool(len(cell_rows) == 154),
        "Q2_47_of_47_in_table": None if args.smoke else bool(len(q2_rows) == 47),
        "other_107_in_table": None if args.smoke else bool(len(other_rows) == 107),
        "feedback_flip_names_listed": bool(len(flip_names) == sum(1 for r in cell_rows if r["feedback_flip"])),
        "flip_records_listed_one_by_one": bool(len(flip_records) == len(flip_names)),
        "nominal_vs_wp1_1_reference_qss_max_rel_diff": max(ref_max_rel.values()),
        "nominal_vs_wp1_1_reference_qss_within_1e-8_rel": bool(max(ref_max_rel.values()) <= 1e-8),
        "informational_vs_fullODE_nominal_tsv_max_rel_diff_DeltaR": max_rel_dr,
        "informational_vs_fullODE_nominal_tsv_max_abs_diff_DeltaR": max_abs_dr,
        "informational_vs_fullODE_nominal_tsv_max_rel_diff_L_mock": max_rel_lmock,
    }

    summary = {
        "wp": "WP1.2-B",
        "spec": "WP1_2_SPEC.md v1.0 (2026-12-20) section 3.3",
        "script": "wp1_2_phase_map.py",
        "run_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "smoke": bool(args.smoke),
        "grid_cell": GRID_CELL,
        "solver": {
            "entry": "wp1_2_workers.worker_phase_points -> wp1_2_model.apply_phase_axes -> wp1_2_model.delta_r_of",
            "rtol": RTOL, "atol": ATOL, "n_eval": N_EVAL, "method": "LSODA",
            "need_mock": "True for both tone band points on grids; True for the cell nominal point and for feedback=1 tone band points",
            "n_workers": MAX_WORKERS,
            "n_solves_estimate": {
                "grid": 2 * n_grid * n_grid * 2 * 3,
                "cells": len(profiles_sorted) * 25,
            },
        },
        "phase_rules": {
            "tone_band_factor": TONE_BAND,
            "tone_lo_formula": "tone_scale / 1.25",
            "tone_hi_formula": "tone_scale * 1.25",
            "slope_formula": "DeltaR(tone_hi) - DeltaR(tone_lo)",
            "M1": "slope_sign > 0",
            "M2": "slope_sign < 0",
            "flat": "slope_sign == 0",
            "M3": "max(DeltaR_rel(tone_lo), DeltaR_rel(tone_hi)) < 0.02 (frozen in spec, never tuned)",
            "priority": "M3 first, then M1/M2/flat",
            "feedback_levels": list(FEEDBACK_LEVELS),
            "feedback_flip": "slope sign sequence over the 5 feedback levels contains BOTH a positive and a negative sign",
            "slope_rel_formula": "(DeltaR_hi - DeltaR_lo) / (0.5*(DeltaR_hi + DeltaR_lo) + 1e-12) at feedback_scale=1",
            "phase_critical": "feedback_flip OR |slope_rel| < median_154(|slope_rel|)",
            "median_abs_slope_rel_threshold": crit_threshold,
        },
        "grids": {
            "G1": {
                "description": "kappa_scale x kpna_scale, 25x25 log grid, tone_scale=1, feedback_scale=1",
                **stats_g1,
            },
            "G2": {
                "description": "tone_scale x feedback_scale, 25x25 grid (tone log 0.1-10, feedback linear 0-2), kappa_scale=1, kpna_scale=1",
                **stats_g2,
            },
        },
        "grid_total": {
            "n_points": int(len(rows_g1) + len(rows_g2)),
            "phase_counts": grid_total_phase,
        },
        "cells_154": {
            "n_cells": len(cell_rows),
            "n_Q2_highD_lowK": len(q2_rows),
            "n_other": len(other_rows),
            "phase_counts": count_phase(cell_rows),
            "m1m2_counts_nominal": {
                "M1": sum(1 for r in cell_rows if r["phase_M1M2_nominal"] == "M1"),
                "M2": sum(1 for r in cell_rows if r["phase_M1M2_nominal"] == "M2"),
                "flat": sum(1 for r in cell_rows if r["phase_M1M2_nominal"] == "flat"),
            },
            "M3_count": sum(1 for r in cell_rows if r["is_M3"]),
            "M3_names": m3_names,
            "feedback_flip_total": len(flip_names),
            "feedback_flip_names": flip_names,
            "phase_critical_total": len(crit_names),
            "phase_critical_names": crit_names,
            "median_abs_slope_rel_threshold": crit_threshold,
            "DeltaR_range": [float(min(r["DeltaR"] for r in cell_rows)),
                             float(max(r["DeltaR"] for r in cell_rows))],
            "DeltaR_rel_range": [float(min(r["DeltaR_rel"] for r in cell_rows)),
                                 float(max(r["DeltaR_rel"] for r in cell_rows))],
            "slope_rel_range": [float(min(r["slope_rel"] for r in cell_rows)),
                                float(max(r["slope_rel"] for r in cell_rows))],
            "Q2_highD_lowK": block(q2_rows),
            "other_107": block(other_rows),
            "fisher_primary": {
                "feedback_flip_Q2_vs_other107": fisher_flip,
                "phase_critical_Q2_vs_other107": fisher_crit,
            },
            "fisher_secondary_descriptive": {
                "M3_Q2_vs_other107": fisher_m3,
                "M1_vs_M2_among_non_M3_Q2_vs_other107": fisher_m1,
                "note": "secondary tests are descriptive only; the two primary tests are feedback flip and phase_critical (as requested)",
            },
            "m1_to_m2_flip_records": flip_records,
            "nominal_reconciliation": {
                "vs_wp1_1_reference_qss": {
                    "source": "wp1_1_ode_model.solve_qss_ode (6-state QSS reference, Radau, rtol=1e-10, atol=1e-12, n_eval=145)",
                    "n_cells": len(ref_check_rows),
                    "cells": [r["cell_type"] for r in ref_check_rows],
                    "max_rel_diff": ref_max_rel,
                    "within_1e-8_rel": bool(max(ref_max_rel.values()) <= 1e-8),
                    "per_cell": ref_check_rows,
                    "note": "fast QSS at production tolerance (rtol=1e-9, atol=1e-11, n_eval=145) vs the WP1.1 reference QSS solver on identical nominal parameters",
                },
                "vs_wp1_1_nominal_tsv": {
                    "source": "wp1_1_nominal_154cells.tsv",
                    "generated_by": "wp1_1_ode_model.solve_full_ode (15-state full mass-action ODE; verify_wp1_1_ode.py lines 123-125) — NOT the 6-state QSS",
                    "n_cells_compared": n_compared,
                    "max_abs_diff_DeltaR": max_abs_dr,
                    "max_abs_diff_DeltaR_rel": max_abs_rel,
                    "max_abs_diff_L_mock": max_abs_lmock,
                    "max_rel_diff_DeltaR": max_rel_dr,
                    "max_rel_diff_DeltaR_rel": max_rel_rel,
                    "max_rel_diff_L_mock": max_rel_lmock,
                    "known_structural_gap": "wp1_1_verification_report.json metrics.full_vs_qss_L_isg_rel_diff.nominal_kon = 0.0050659759136640345 (full 15-state ODE vs 6-state QSS reduction at nominal kon)",
                    "interpretation": "differences against this TSV are the documented full-ODE -> QSS reduction gap (amplified in DeltaR = L_bdbv - L_ebov), not solver-tolerance error; the fast QSS vs WP1.1 reference QSS agreement is reported under vs_wp1_1_reference_qss",
                },
            },
        },
        "gate_checks": gate_checks,
        "resumed_from_checkpoint": bool(any(s["resumed_chunks"] > 0 for s in RUN_STATS) or ref_from_cache),
        "ref_check_from_cache": ref_from_cache,
        "worker_chunk_stats": RUN_STATS,
        "checkpoint_dir": str(CKPT_DIR),
        "notes": {
            "grid_M1_M2_M3_gate": "SPEC gate 7 requires M1/M2/M3 to each appear at least once across the phase maps (evaluated on the union of G1+G2). Per-grid counts are reported as-is: G1 contains M1/M2/M3, G2 is uniformly M1 (zero M2/M3/flat) and its feedback-axis slope-sign transition count is 0.",
            "cell_M3_interpretation": "phase_label = M3 (swallowed: max DeltaR_rel < 0.02) takes priority over the nominal M1/M2 label; phase_M1M2_nominal keeps the raw slope-sign label.",
            "full_ODE_vs_QSS": "Cells-table columns DeltaR_wp1_1 / DeltaR_rel_wp1_1 / abs_diff_* compare against the frozen WP1.1 nominal TSV, which was generated with the 15-state full ODE (solve_full_ode). WP1.2 production uses the 6-state QSS reduction, so these columns include the documented QSS reduction gap (see cells_154.nominal_reconciliation).",
            "determinism": "fixed grids, fixed seeds (none), deterministic Fisher exact; no random numbers are used in this script.",
            "checkpoint_resume": "worker result chunks and the reference-QSS check are cached as pickle files under checkpoint_dir (system temp). resumed_from_checkpoint=true means numeric results were loaded from that cache, written by an earlier compute pass of this same script (see _phase_run.log); elapsed_s then only measures final assembly. A clean run (empty checkpoint_dir) recomputes all 11,350 production solves plus 36 reference-QSS solves.",
        },
        "outputs": {
            "grid_G1": str(out_dir / "wp1_2_phase_grid_G1.tsv"),
            "grid_G2": str(out_dir / "wp1_2_phase_grid_G2.tsv"),
            "cells_154": str(out_dir / "wp1_2_phase_cells_154.tsv"),
            "summary": str(out_dir / "wp1_2_phase_summary.json"),
        },
        "elapsed_s": round(time.time() - t_start, 1),
    }

    with open(out_dir / "wp1_2_phase_summary.json", "w", encoding="utf-8") as fh:
        json.dump(sanitize_json(summary), fh, indent=2, ensure_ascii=False, allow_nan=False)
        fh.write("\n")

    # ---- console digest (log file) ---------------------------------------
    print("=" * 78, flush=True)
    print(f"G1 phase counts : {stats_g1['phase_counts']}  (M1/M2 labels before M3: {stats_g1['m1m2_counts_before_m3']})", flush=True)
    print(f"G2 phase counts : {stats_g2['phase_counts']}  (M1/M2 labels before M3: {stats_g2['m1m2_counts_before_m3']})", flush=True)
    print(f"G2 flip boundary: rows with both signs={stats_g2['boundary']['n_rows_with_both_signs']}/{n_grid}, "
          f"adjacent sign transitions={stats_g2['boundary']['n_adjacent_sign_transitions']}, "
          f"non-M3 transitions={stats_g2['boundary']['n_adjacent_sign_transitions_non_M3']}", flush=True)
    print(f"cells phase counts: {count_phase(cell_rows)}", flush=True)
    print(f"feedback_flip total: {len(flip_names)}  names={flip_names}", flush=True)
    print(f"phase_critical total: {len(crit_names)}  threshold(median|slope_rel|)={crit_threshold:.12g}", flush=True)
    q2b = summary["cells_154"]["Q2_highD_lowK"]
    print(f"Q2(47) phase counts: {q2b['phase_counts']}  flip={q2b['feedback_flip_count']}  critical={q2b['phase_critical_count']}", flush=True)
    ob = summary["cells_154"]["other_107"]
    print(f"other(107) phase counts: {ob['phase_counts']}  flip={ob['feedback_flip_count']}  critical={ob['phase_critical_count']}", flush=True)
    print(f"Fisher flip    : OR={fisher_flip['odds_ratio']} p={fisher_flip['p_two_sided']:.6g} table={fisher_flip['table']}", flush=True)
    print(f"Fisher critical: OR={fisher_crit['odds_ratio']} p={fisher_crit['p_two_sided']:.6g} table={fisher_crit['table']}", flush=True)
    print(f"nominal vs WP1.1 reference QSS: max_rel_diff={ref_max_rel} (n={len(ref_check_rows)})", flush=True)
    print(f"nominal vs WP1.1 full-ODE nominal TSV (informational; QSS reduction gap): "
          f"max_abs_DeltaR={max_abs_dr:.3e} max_abs_DeltaR_rel={max_abs_rel:.3e} "
          f"max_rel_DeltaR={max_rel_dr:.3e} max_rel_DeltaR_rel={max_rel_rel:.3e} max_rel_L_mock={max_rel_lmock:.3e} (n={n_compared})", flush=True)
    print(f"gate_checks: {json.dumps(sanitize_json(gate_checks), ensure_ascii=False)}", flush=True)
    print(f"elapsed: {time.time() - t_start:.1f}s", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
