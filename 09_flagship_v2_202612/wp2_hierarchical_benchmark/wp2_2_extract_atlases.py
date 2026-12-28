#!/usr/bin/env python3
"""
WP2.2 step 1: extract (atlas, cl_id) and (atlas, donor, cl_id) pseudobulk tables
for the 7 local H2 low-end atlases + newly downloaded healthy multi-label HBCA
choroid plexus (CL:0000706) atlas(es) via h5py CSR scan (no anndata).

Reconciles the 7 H2 atlases against frozen h2 new_atlas_pseudobulk.tsv (read-only).
Writes strictly wp2_2_new_atlas_pseudobulk.tsv, wp2_2_new_donor_pseudobulk.tsv,
and wp2_2_new_atlas_qc.json inside wp2_hierarchical_benchmark/.
"""
from __future__ import annotations

import hashlib
import json
import pathlib
import sys
import time
from datetime import datetime, timezone

import h5py
import numpy as np
import pandas as pd

ROOT = pathlib.Path(r"<WORKSPACE>")
H2_DIR = ROOT / "analysis/h2_lowend_atlas_hunt_20260926/raw/atlas_h5ad"
H2_PB = ROOT / "analysis/h2_lowend_atlas_hunt_20260926/raw/new_atlas_pseudobulk.tsv"
OUT = ROOT / "analysis/flagship_v2_20261219/wp2_hierarchical_benchmark"
DL_DIR = OUT / "downloads"

GENES = ["IFNAR1", "IFNAR2", "IFNLR1", "IL10RB", "ISG15", "MX1"]
BLOCK_NNZ = 8_000_000


def decode_cat(node) -> np.ndarray:
    if isinstance(node, h5py.Group):
        cats = node["categories"][()]
        codes = np.asarray(node["codes"][()], dtype=np.int64)
        cats = [c.decode("utf-8") if isinstance(c, (bytes, np.bytes_)) else str(c) for c in cats]
        out = np.full(codes.shape, "", dtype=object)
        ok = (codes >= 0) & (codes < len(cats))
        arr = np.empty(len(cats), dtype=object)
        arr[:] = cats
        out[ok] = arr[codes[ok]]
        return out
    data = node[()]
    if isinstance(data, (bytes, str)):
        data = [data]
    return np.array(
        [d.decode("utf-8") if isinstance(d, (bytes, np.bytes_)) else str(d) for d in data], dtype=object
    )


def var_names(var_group) -> list[str]:
    for key in ("feature_name", "_index"):
        if key in var_group:
            return [str(x) for x in decode_cat(var_group[key])]
    raise KeyError(f"var has neither feature_name nor _index: {list(var_group.keys())}")


def first_positions(names: list[str], panel: list[str]) -> tuple[dict[int, int], dict[str, int], list[str]]:
    pos: dict[int, int] = {}
    counts: dict[str, int] = {}
    dups: list[str] = []
    for k, g in enumerate(panel):
        hits = [i for i, nm in enumerate(names) if nm == g]
        counts[g] = len(hits)
        if hits:
            pos[hits[0]] = k
            if len(hits) > 1:
                dups.append(g)
    return pos, counts, dups


def scan_atlas(path: pathlib.Path, source_tag: str) -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    t0 = time.time()
    atlas = path.name
    with h5py.File(path, "r") as f:
        obs = f["obs"]
        donor = decode_cat(obs["donor_id"]) if "donor_id" in obs else np.full(len(obs["cell_type_ontology_term_id"]["codes"]), "unknown", dtype=object)
        cl = decode_cat(obs["cell_type_ontology_term_id"])
        has_raw = "raw" in f and "X" in f["raw"]
        count_source = "raw/X" if has_raw else "X"
        X = f["raw/X"] if has_raw else f["X"]
        vgrp = f["raw/var"] if (has_raw and "var" in f["raw"]) else f["var"]
        names = var_names(vgrp)
        n_obs, n_var = [int(x) for x in X.attrs["shape"]]
        if len(cl) != n_obs or len(donor) != n_obs:
            raise RuntimeError(f"{atlas}: obs length mismatch cl={len(cl)} donor={len(donor)} X={n_obs}")
        pos, gcounts, dups = first_positions(names, GENES)
        missing = [g for g, c in gcounts.items() if c == 0]
        if missing:
            raise RuntimeError(f"{atlas}: missing panel genes {missing}")
        col_map = np.full(n_var, -1, dtype=np.int16)
        for col_idx, k in pos.items():
            col_map[col_idx] = k

        # Build group IDs for (donor, cl)
        pair_keys = pd.DataFrame({"donor": donor, "cl_id": cl})
        uniq_dcl, g_id = np.unique(
            np.array([f"{d}\x1f{c}" for d, c in zip(donor, cl)], dtype=object),
            return_inverse=True,
        )
        n_groups = len(uniq_dcl)
        n_cells_grp = np.bincount(g_id, minlength=n_groups).astype(np.int64)
        lib_grp = np.zeros(n_groups, dtype=np.float64)
        gsum_grp = np.zeros((n_groups, len(GENES)), dtype=np.float64)

        indptr = X["indptr"][:]
        data_ds = X["data"]
        idx_ds = X["indices"]
        nnz_total = int(indptr[-1])

        # Integral sample check on first <=50k nnz
        samp_n = min(50000, nnz_total)
        samp = np.asarray(data_ds[:samp_n], dtype=np.float64)
        int_frac = float(np.mean(np.isclose(samp, np.round(samp)))) if samp_n else 0.0

        # Stream CSR rows in blocks bounded by BLOCK_NNZ
        row_start = 0
        while row_start < n_obs:
            ptr0 = int(indptr[row_start])
            target = ptr0 + BLOCK_NNZ
            row_end = int(np.searchsorted(indptr, target, side="right")) - 1
            if row_end <= row_start:
                row_end = min(row_start + 1, n_obs)
            row_end = min(row_end, n_obs)
            ptr1 = int(indptr[row_end])
            if ptr1 > ptr0:
                d_blk = np.asarray(data_ds[ptr0:ptr1], dtype=np.float64)
                c_blk = np.asarray(idx_ds[ptr0:ptr1], dtype=np.int64)
                row_lens = np.diff(indptr[row_start : row_end + 1])
                row_g = np.repeat(g_id[row_start:row_end], row_lens)
                lib_grp += np.bincount(row_g, weights=d_blk, minlength=n_groups)
                pk = col_map[c_blk]
                pmask = pk >= 0
                if pmask.any():
                    pg = row_g[pmask]
                    ppk = pk[pmask]
                    pw = d_blk[pmask]
                    for k in range(len(GENES)):
                        km = ppk == k
                        if km.any():
                            gsum_grp[:, k] += np.bincount(pg[km], weights=pw[km], minlength=n_groups)
            row_start = row_end

    # Build donor-level dataframe
    d_rows = []
    for i, key in enumerate(uniq_dcl):
        d_str, c_str = key.split("\x1f", 1)
        lib = float(lib_grp[i])
        rec = {
            "atlas": atlas,
            "source_tag": source_tag,
            "donor": d_str,
            "cl_id": c_str,
            "n_cells": int(n_cells_grp[i]),
            "lib_sum": lib,
            "count_source": count_source,
        }
        for k, g in enumerate(GENES):
            rec[f"count_{g}"] = float(gsum_grp[i, k])
            rec[f"cpm_{g}"] = float(1e6 * gsum_grp[i, k] / lib) if lib > 0 else 0.0
        d_rows.append(rec)
    donor_df = pd.DataFrame(d_rows)

    # Collapse to (atlas, cl_id)
    agg_cols = {"n_cells": "sum", "lib_sum": "sum"}
    for g in GENES:
        agg_cols[f"count_{g}"] = "sum"
    cl_df = donor_df.groupby(["atlas", "source_tag", "cl_id", "count_source"], as_index=False).agg(agg_cols)
    for g in GENES:
        cl_df[f"cpm_{g}"] = np.where(cl_df["lib_sum"] > 0, 1e6 * cl_df[f"count_{g}"] / cl_df["lib_sum"], 0.0)
    # Count donors per cl_id
    nd_cl = donor_df.groupby("cl_id")["donor"].nunique().to_dict()
    cl_df["n_donors"] = cl_df["cl_id"].map(nd_cl).astype(int)

    qc = {
        "atlas": atlas,
        "source_tag": source_tag,
        "path": str(path),
        "bytes": int(path.stat().st_size),
        "n_obs": n_obs,
        "n_var": n_var,
        "nnz": nnz_total,
        "count_source": count_source,
        "integral_fraction_sample": int_frac,
        "duplicated_panel_symbols": dups,
        "n_donors": int(donor_df["donor"].nunique()),
        "n_cl_labels": int(len(cl_df)),
        "n_cl_ge50": int((cl_df["n_cells"] >= 50).sum()),
        "n_donor_cl_groups": int(len(donor_df)),
        "lib_sum_total": float(cl_df["lib_sum"].sum()),
        "n_cells_sum": int(cl_df["n_cells"].sum()),
        "elapsed_s": round(time.time() - t0, 2),
    }
    print(f"[scan] {atlas}: n={n_obs}, donors={qc['n_donors']}, cl={qc['n_cl_labels']} (ge50={qc['n_cl_ge50']}), "
          f"src={count_source}, int={int_frac:.4f}, {qc['elapsed_s']}s", flush=True)
    return cl_df, donor_df, qc


def main() -> int:
    t0 = time.time()
    files: list[tuple[pathlib.Path, str]] = []
    for p in sorted(H2_DIR.glob("*.h5ad")):
        if p.stat().st_size > 0:
            files.append((p, "H2_local"))
    if DL_DIR.exists():
        for p in sorted(DL_DIR.glob("*.h5ad")):
            if p.stat().st_size > 0:
                files.append((p, "WP2_2_HBCA_choroid"))

    all_cl, all_don, qcs = [], [], []
    for p, tag in files:
        cl_df, don_df, qc = scan_atlas(p, tag)
        all_cl.append(cl_df)
        all_don.append(don_df)
        qcs.append(qc)

    pb_cl = pd.concat(all_cl, ignore_index=True)
    pb_don = pd.concat(all_don, ignore_index=True)

    # Reconcile H2 atlases against frozen h2 new_atlas_pseudobulk.tsv
    h2_ref = pd.read_csv(H2_PB, sep="\t")
    h2_mine = pb_cl[pb_cl["source_tag"] == "H2_local"].copy()
    m = h2_ref.merge(h2_mine, on=["atlas", "cl_id"], suffixes=("_ref", "_mine"), how="outer")
    only_ref = int(m["n_cells_mine"].isna().sum())
    only_mine = int(m["n_cells_ref"].isna().sum())
    both = m.dropna(subset=["n_cells_ref", "n_cells_mine"])
    ncell_diff = int(np.max(np.abs(both["n_cells_ref"] - both["n_cells_mine"])))
    lib_diff = float(np.max(np.abs(both["lib_sum_ref"] - both["lib_sum_mine"])))
    cpm_diff = max(float(np.max(np.abs(both[f"cpm_{g}_ref"] - both[f"cpm_{g}_mine"]))) for g in GENES)
    reconcile = {
        "n_rows_ref": int(len(h2_ref)),
        "n_rows_mine": int(len(h2_mine)),
        "only_in_ref": only_ref,
        "only_in_mine": only_mine,
        "n_cells_max_abs_diff": ncell_diff,
        "lib_sum_max_abs_diff": lib_diff,
        "cpm_max_abs_diff": cpm_diff,
        "exact_ok": bool(only_ref == 0 and only_mine == 0 and ncell_diff == 0 and lib_diff == 0.0 and cpm_diff <= 1e-4),
    }

    pb_cl.to_csv(OUT / "wp2_2_new_atlas_pseudobulk.tsv", sep="\t", index=False, float_format="%.10g")
    pb_don.to_csv(OUT / "wp2_2_new_donor_pseudobulk.tsv", sep="\t", index=False, float_format="%.10g")
    out_qc = {
        "wp": "WP2.2",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "n_atlases": len(qcs),
        "n_h2_local": sum(1 for x in qcs if x["source_tag"] == "H2_local"),
        "n_wp2_2_downloaded": sum(1 for x in qcs if x["source_tag"] == "WP2_2_HBCA_choroid"),
        "elapsed_s": round(time.time() - t0, 2),
        "h2_reconcile": reconcile,
        "atlases": qcs,
    }
    (OUT / "wp2_2_new_atlas_qc.json").write_text(json.dumps(out_qc, ensure_ascii=False, indent=2), encoding="utf-8")
    print("H2 reconcile:", json.dumps(reconcile))
    print(f"Done in {out_qc['elapsed_s']}s -> wp2_2_new_atlas_pseudobulk.tsv ({len(pb_cl)} rows), "
          f"wp2_2_new_donor_pseudobulk.tsv ({len(pb_don)} rows)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
