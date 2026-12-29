"""Portable exact-permutation helper for Fig. S5 (derived summaries only; no raw GEO matrix).

Reads precomputed 7-probe-rule per-cell values from ../figure_inputs/figS5_gse46599_per_cell_by_rule.json
and runs the exact combinatorial permutation test matching analysis/fig4_check_gap_20260926/.
"""
from __future__ import annotations

import itertools
import json
from pathlib import Path

import numpy as np

_CACHE_PATH = Path(__file__).resolve().parents[1] / "figure_inputs" / "figS5_gse46599_per_cell_by_rule.json"
_CACHE: dict | None = None


def per_cell_values(rule: str) -> dict:
    global _CACHE
    if _CACHE is None:
        _CACHE = json.loads(_CACHE_PATH.read_text(encoding="utf-8"))
    return _CACHE[rule]


def auc(pos, neg) -> float:
    """P(x_pos > x_neg) + 0.5 * ties; pos = restricted group."""
    pos = np.asarray(pos, dtype=float)
    neg = np.asarray(neg, dtype=float)
    gt = (pos[:, None] > neg[None, :]).sum()
    eq = (pos[:, None] == neg[None, :]).sum()
    return float((gt + 0.5 * eq) / (len(pos) * len(neg)))


def exact_perm(values: dict[str, list[float]], labels: list[float], mode: str = "A"):
    """Exact permutation test of each quantity and of paired AUC differences."""
    pos_all = [i for i, x in enumerate(labels) if x >= 0.75]
    neg_core = [i for i, x in enumerate(labels) if x == 0.0]
    partial = [i for i, x in enumerate(labels) if 0.0 < x < 0.75]
    neg_all = neg_core + (partial if mode == "B" else [])
    idx_pos0, idx_neg0 = pos_all, neg_all
    n_pos, n_neg = len(idx_pos0), len(idx_neg0)
    n = n_pos + n_neg
    universe = idx_pos0 + idx_neg0

    quantities = list(values.keys())
    obs = {q: auc([values[q][i] for i in idx_pos0], [values[q][i] for i in idx_neg0]) for q in quantities}
    null = {q: [] for q in quantities}
    for combo in itertools.combinations(universe, n_pos):
        cset = set(combo)
        pos = list(combo)
        neg = [i for i in universe if i not in cset]
        for q in quantities:
            null[q].append(auc([values[q][i] for i in pos], [values[q][i] for i in neg]))

    res = {
        "mode": mode,
        "n_units_in_contrast": n,
        "n_pos": n_pos,
        "n_neg": n_neg,
        "units_pos": [int(i) for i in pos_all],
        "units_neg": [int(i) for i in neg_all],
        "n_assignments": len(null[quantities[0]]),
        "min_achievable_p": 1.0 / len(null[quantities[0]]),
        "auc": obs,
    }
    for q in quantities:
        arr = np.asarray(null[q])
        res[f"p_{q}"] = float((arr >= obs[q] - 1e-12).mean())
    for hi, lo in (("level", "baseline"), ("level", "fold"), ("baseline", "fold")):
        if hi not in null or lo not in null:
            continue
        diff_null = np.asarray(null[hi]) - np.asarray(null[lo])
        obs_diff = obs[hi] - obs[lo]
        res[f"auc_diff_{hi}_minus_{lo}"] = float(obs_diff)
        res[f"p_diff_{hi}_minus_{lo}"] = float((diff_null >= obs_diff - 1e-12).mean())
        res[f"diff_null_ci95_{hi}_minus_{lo}"] = [
            float(np.quantile(diff_null, 0.025)),
            float(np.quantile(diff_null, 0.975)),
        ]
    return res, null
