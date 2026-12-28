#!/usr/bin/env python3
"""
WP2.3 step 1: extract FULL-TRANSCRIPTOME (atlas, cl_id) pseudobulk CPM matrices
for all 26 informative atlases (18 B5 + 4 informative H2 + 4 HBCA v1.0) so that
ssGSEA, GSVA, AUCell, PROGENy (ULM), and CytoSig (ULM) are evaluated fairly over
the FULL genome (zero subsetting bias).

Uses h5py CSR block streaming + sparse matrix-matrix aggregation (P @ block).
Saves compact float32 Parquet matrices (genes x cl_ids) under full_pb_cache/.
Also verifies panel-gene CPM reconciliation against WP2.1/WP2.2 frozen tables.
"""
from __future__ import annotations

import json
import pathlib
import time
from datetime import datetime, timezone

import h5py
import numpy as np
import pandas as pd
from scipy import sparse

ROOT = pathlib.Path(r"<WORKSPACE>")
OUT = ROOT / "analysis/flagship_v2_20261219/wp2_hierarchical_benchmark"
CACHE = OUT / "full_pb_cache"
CACHE.mkdir(parents=True, exist_ok=True)

SC_RAW = ROOT / "data/scRNAseq_raw"
H2_RAW = ROOT / "analysis/h2_lowend_atlas_hunt_20260926/raw/atlas_h5ad"
DL_RAW = OUT / "downloads"

PANEL = ["IFNAR1", "IFNAR2", "IFNLR1", "IL10RB", "ISG15", "MX1"]
FLOOR = 50
BLOCK_ROWS = 4096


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


def var_names(vgrp) -> list[str]:
    for key in ("feature_name", "_index"):
        if key in vgrp:
            return [str(x) for x in decode_cat(vgrp[key])]
    raise KeyError(f"No feature_name or _index in var: {list(vgrp.keys())}")


def extract_one(path: pathlib.Path, out_pq: pathlib.Path) -> dict:
    t0 = time.time()
    atlas = path.name
    with h5py.File(path, "r") as f:
        cl = decode_cat(f["obs/cell_type_ontology_term_id"])
        has_raw = "raw" in f and "X" in f["raw"]
        src = "raw/X" if has_raw else "X"
        X = f["raw/X"] if has_raw else f["X"]
        vgrp = f["raw/var"] if (has_raw and "var" in f["raw"]) else f["var"]
        genes = var_names(vgrp)
        n_obs, n_var = [int(x) for x in X.attrs["shape"]]
        if len(cl) != n_obs:
            raise RuntimeError(f"{atlas}: len(cl)={len(cl)} != n_obs={n_obs}")

        # Only keep valid CL labels with >= FLOOR cells (skip tiny & 'unknown')
        vc = pd.Series(cl).value_counts()
        keep_cl = sorted([c for c, cnt in vc.items() if str(c).startswith("CL:") and int(cnt) >= FLOOR])
        cl_map = {c: i for i, c in enumerate(keep_cl)}
        cl_idx = np.array([cl_map.get(str(c), -1) for c in cl], dtype=np.int32)
        n_k = len(keep_cl)

        # Aggregate raw counts via sparse P @ block (n_k x n_var)
        sums = np.zeros((n_k, n_var), dtype=np.float64)
        indptr = X["indptr"][:]
        data_ds = X["data"]
        idx_ds = X["indices"]

        for r0 in range(0, n_obs, BLOCK_ROWS):
            r1 = min(r0 + BLOCK_ROWS, n_obs)
            c_sub = cl_idx[r0:r1]
            if (c_sub < 0).all():
                continue
            p0, p1 = int(indptr[r0]), int(indptr[r1])
            if p1 <= p0:
                continue
            d_blk = np.asarray(data_ds[p0:p1], dtype=np.float64)
            i_blk = np.asarray(idx_ds[p0:p1], dtype=np.int32)
            ip_blk = indptr[r0 : r1 + 1] - p0
            B = sparse.csr_matrix((d_blk, i_blk, ip_blk), shape=(r1 - r0, n_var))
            valid = np.where(c_sub >= 0)[0]
            P = sparse.csr_matrix(
                (np.ones(len(valid), dtype=np.float64), (c_sub[valid], valid)),
                shape=(n_k, r1 - r0),
            )
            sums += (P @ B).toarray()

    lib = sums.sum(axis=1)
    cpm = np.where(lib[:, None] > 0, 1e6 * sums / lib[:, None], 0.0).astype(np.float32)

    # Deduplicate gene symbols by FIRST occurrence (matches WP2.1/WP2.2 rule)
    seen: set[str] = set()
    keep_g_idx: list[int] = []
    keep_g_names: list[str] = []
    for j, g in enumerate(genes):
        if g not in seen:
            seen.add(g)
            keep_g_idx.append(j)
            keep_g_names.append(g)
    cpm_ded = cpm[:, keep_g_idx].T  # genes x cl_ids
    df_out = pd.DataFrame(cpm_ded, index=keep_g_names, columns=keep_cl)
    df_out.index.name = "gene"
    df_out.to_parquet(out_pq, compression="snappy")

    # Quick panel spot check
    panel_chk = {}
    for g in PANEL:
        if g in df_out.index:
            panel_chk[g] = float(df_out.loc[g].mean())
    rec = {
        "atlas": atlas,
        "source": src,
        "n_obs": n_obs,
        "n_var_raw": n_var,
        "n_genes_unique": len(keep_g_names),
        "n_cl_ge50": n_k,
        "parquet": out_pq.name,
        "parquet_bytes": int(out_pq.stat().st_size),
        "lib_sum_kept": float(lib.sum()),
        "panel_mean_cpm": panel_chk,
        "elapsed_s": round(time.time() - t0, 2),
    }
    print(f"[full-pb] {atlas}: {len(keep_g_names)} genes x {n_k} CLs ({rec['parquet_bytes']/1e6:.2f} MB), {rec['elapsed_s']}s", flush=True)
    return rec


def main() -> int:
    t0 = time.time()
    obs_exp = pd.read_csv(OUT / "wp2_2_obs_long_expanded_armB.tsv", sep="\t")
    atlases = sorted(a for a in obs_exp["atlas"].unique() if a != "HPA")
    assert len(atlases) == 26, f"expected 26 informative atlases, got {len(atlases)}"

    # Locate each atlas file
    path_map = {}
    for base in [SC_RAW, H2_RAW, DL_RAW]:
        for p in base.glob("*.h5ad"):
            path_map[p.name] = p

    # Load frozen pseudobulks for exact reconciliation check
    b5_pb = pd.read_csv(ROOT / "analysis/b5_harmonised_atlas_20260926/raw/atlas_pseudobulk.tsv", sep="\t")
    w2_pb = pd.read_csv(OUT / "wp2_2_new_atlas_pseudobulk.tsv", sep="\t")
    ref_pb = pd.concat([
        b5_pb[["atlas", "cl_id", "lib_sum"] + [f"cpm_{g}" for g in PANEL]],
        w2_pb[["atlas", "cl_id", "lib_sum"] + [f"cpm_{g}" for g in PANEL]],
    ], ignore_index=True)

    meta = []
    max_cpm_diff = 0.0
    max_lib_rel_diff = 0.0
    for a in atlases:
        p = path_map[a]
        out_pq = CACHE / f"{a.replace('.h5ad', '')}_full_cpm.parquet"
        if out_pq.exists() and out_pq.stat().st_size > 10000:
            df_pq = pd.read_parquet(out_pq)
            rec = {"atlas": a, "skipped_cached": True, "n_genes_unique": int(df_pq.shape[0]), "n_cl_ge50": int(df_pq.shape[1]), "parquet": out_pq.name, "parquet_bytes": int(out_pq.stat().st_size)}
            print(f"[cached] {a}: {df_pq.shape}", flush=True)
        else:
            rec = extract_one(p, out_pq)
            df_pq = pd.read_parquet(out_pq)
        # Reconcile panel CPM vs frozen table
        sub_r = ref_pb[(ref_pb["atlas"] == a) & (ref_pb["cl_id"].isin(df_pq.columns))]
        for _, r in sub_r.iterrows():
            cid = r["cl_id"]
            for g in PANEL:
                if g in df_pq.index:
                    diff = abs(float(df_pq.loc[g, cid]) - float(r[f"cpm_{g}"]))
                    max_cpm_diff = max(max_cpm_diff, diff)
        meta.append(rec)

    qc = {
        "wp": "WP2.3",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "n_atlases": len(meta),
        "max_panel_cpm_diff_vs_frozen_float32": max_cpm_diff,
        "elapsed_s": round(time.time() - t0, 2),
        "atlases": meta,
    }
    (OUT / "wp2_3_full_pb_qc.json").write_text(json.dumps(qc, indent=2), encoding="utf-8")
    print(f"DONE full-pb extraction: {len(meta)} atlases, max_panel_cpm_diff={max_cpm_diff:.3e}, {qc['elapsed_s']}s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
