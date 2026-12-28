#!/usr/bin/env python3
"""
WP2.1 §3.1-A -- donor-level pseudobulk of the six IFN-tone genes from the 19
CELLxGENE h5ad atlases (h5py direct CSR scan, no anndata).

For every (atlas, donor, cl_id) group:
    n_cells  = number of cells (row-aligned with obs order)
    lib_sum  = sum of total raw counts per cell over ALL genes
    cpm_g    = 1e6 * sum(counts of gene g) / lib_sum     (g in 6-gene panel)

Count source: `raw/X` when present, else `X` (h5ad CSR group: data/indices/indptr
+ attrs['shape']).  Gene names: var['feature_name'] else var['_index']
(first occurrence of a duplicated symbol wins, duplicates recorded).

Outputs (next to this script, frozen main WP2.1 products are only read):
    wp2_1_donor_pseudobulk.tsv
    wp2_1_donor_qc.json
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
import scipy

HERE = pathlib.Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import wp2_1_common as C  # noqa: E402

OUT = C.OUTDIR
SC_RAW = C.ROOT / "data" / "scRNAseq_raw"
GENES = list(C.GENES)
OUT_TSV = OUT / "wp2_1_donor_pseudobulk.tsv"
OUT_QC = OUT / "wp2_1_donor_qc.json"
BLOCK_NNZ = 8_000_000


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


def decode_cat(node) -> np.ndarray:
    """Decode an h5ad categorical group (categories + codes) or plain dataset to str array."""
    if isinstance(node, h5py.Group):
        cats = node["categories"][()]
        codes = np.asarray(node["codes"][()], dtype=np.int64)
        cats = [c.decode("utf-8") if isinstance(c, (bytes, np.bytes_)) else str(c) for c in cats]
        out = np.full(codes.shape, "", dtype=object)
        ok = (codes >= 0) & (codes < len(cats))
        cat_arr = np.empty(len(cats), dtype=object)
        cat_arr[:] = cats
        out[ok] = cat_arr[codes[ok]]
        return out
    data = node[()]
    if isinstance(data, (bytes, str)):
        data = [data]
    return np.array(
        [d.decode("utf-8") if isinstance(d, (bytes, np.bytes_)) else str(d) for d in data], dtype=object
    )


def node_strings(node) -> list[str]:
    """Decode a dataset or a categorical group into a list of str (file order preserved)."""
    if isinstance(node, h5py.Group):
        return [str(x) for x in decode_cat(node)]
    data = node[()]
    if isinstance(data, (bytes, str)):
        data = [data]
    return [x.decode("utf-8") if isinstance(x, (bytes, np.bytes_)) else str(x) for x in data]


def var_names(var_group) -> list[str]:
    if isinstance(var_group, h5py.Group):
        for key in ("feature_name", "_index"):
            if key in var_group:
                return node_strings(var_group[key])
        raise KeyError(f"var has neither feature_name nor _index (keys={list(var_group.keys())})")
    # dense var table (rare): assume one column of names is not identifiable -> fail loudly
    raise TypeError("var is not an h5ad group; cannot resolve gene names")


def first_positions(names: list[str], panel: list[str]) -> tuple[dict[int, int], dict[str, int], list[str]]:
    pos: dict[int, int] = {}
    counts: dict[str, int] = {}
    duplicated: list[str] = []
    for k, g in enumerate(panel):
        hits = [i for i, nm in enumerate(names) if nm == g]
        counts[g] = len(hits)
        if hits:
            pos[hits[0]] = k
            if len(hits) > 1:
                duplicated.append(g)
    return pos, counts, duplicated


def scan_atlas(path: pathlib.Path):
    atlas = path.name
    with h5py.File(path, "r") as f:
        obs = f["obs"]
        donor = decode_cat(obs["donor_id"])
        cl = decode_cat(obs["cell_type_ontology_term_id"])
        n_obs = int(len(donor))
        if len(cl) != n_obs:
            raise RuntimeError(f"{atlas}: donor/cl length mismatch")
        has_raw = ("raw" in f) and ("X" in f["raw"])
        node = f["raw"]["X"] if has_raw else f["X"]
        var = f["raw"]["var"] if has_raw else f["var"]
        source = "raw/X" if has_raw else "X"
        gene_names = var_names(var)
        if isinstance(node, h5py.Group):
            shape = tuple(int(x) for x in node.attrs["shape"])
        else:
            shape = tuple(int(x) for x in node.shape)
        if shape[0] != n_obs:
            raise RuntimeError(f"{atlas}: matrix rows {shape[0]} != obs rows {n_obs}")
        pos, sym_counts, duplicated = first_positions(gene_names, GENES)
        missing = [g for g in GENES if sym_counts.get(g, 0) == 0]

        # integer group ids for (donor, cl_id), sorted unique keys
        comb = pd.Series([f"{d}\x1f{c}" for d, c in zip(donor.tolist(), cl.tolist())])
        codes, uniques = pd.factorize(comb, sort=True)
        gid = codes.astype(np.int64)
        ng = len(uniques)
        key_list = [str(u).split("\x1f") for u in uniques]

        ncell = np.zeros(ng, dtype=np.int64)
        lib_sum = np.zeros(ng, dtype=np.float64)
        gene_sum = np.zeros((ng, len(GENES)), dtype=np.float64)

        n_genes = int(shape[1])
        lut = np.full(n_genes, -1, dtype=np.int8)
        for gidx, col in pos.items():
            lut[gidx] = col

        n_nnz_block_target = BLOCK_NNZ
        if isinstance(node, h5py.Group):
            indptr = np.asarray(node["indptr"][()], dtype=np.int64)
            if indptr.shape[0] != n_obs + 1:
                raise RuntimeError(f"{atlas}: indptr len {indptr.shape[0]} != n_obs+1 {n_obs+1}")
            nnz_total = int(indptr[-1])
            avg_nnz = max(nnz_total / max(n_obs, 1), 1.0)
            block = int(max(200, min(20000, n_nnz_block_target / avg_nnz)))
            n_int = 0
            n_nnz_seen = 0
            for i0 in range(0, n_obs, block):
                i1 = min(n_obs, i0 + block)
                nb = i1 - i0
                gl = gid[i0:i1]
                ncell += np.bincount(gl, minlength=ng)
                p0, p1 = int(indptr[i0]), int(indptr[i1])
                if p1 <= p0:
                    continue
                d = np.asarray(node["data"][p0:p1], dtype=np.float64)
                ix = np.asarray(node["indices"][p0:p1], dtype=np.int64)
                diff = np.diff(indptr[i0 : i1 + 1])
                if int(diff.sum()) != d.size:
                    raise RuntimeError(f"{atlas}: indptr/data length mismatch in block {i0}:{i1}")
                row_ids = np.repeat(np.arange(nb, dtype=np.int64), diff)
                if n_nnz_seen < 500_000:
                    take = min(d.size, 500_000 - n_nnz_seen)
                    n_int += int(np.count_nonzero(np.abs(d[:take] - np.round(d[:take])) < 1e-9))
                    n_nnz_seen += take
                rowsum = np.bincount(row_ids, weights=d, minlength=nb)
                lib_sum += np.bincount(gl, weights=rowsum, minlength=ng)
                col = lut[ix]
                m = col >= 0
                if m.any():
                    rm = row_ids[m]
                    vm = d[m]
                    cm = col[m]
                    for k in range(len(GENES)):
                        sel = cm == k
                        if sel.any():
                            gv = np.bincount(rm[sel], weights=vm[sel], minlength=nb)
                            gene_sum[:, k] += np.bincount(gl, weights=gv, minlength=ng)
            integral_fraction = float(n_int / n_nnz_seen) if n_nnz_seen else float("nan")
        else:  # dense matrix fallback
            mat = np.asarray(node[:], dtype=np.float64)
            lib_sum += np.bincount(gid, weights=mat.sum(axis=1), minlength=ng)
            for k, gidx in ((v, i) for i, v in pos.items()):
                gene_sum[:, k] += np.bincount(gid, weights=mat[:, gidx], minlength=ng)
            ncell += np.bincount(gid, minlength=ng)
            integral_fraction = float(np.mean(np.abs(mat - np.round(mat)) < 1e-9))

    rows = []
    for gi, (donor_id, cl_id) in enumerate(key_list):
        lib = float(lib_sum[gi])
        if lib > 0:
            cpm = [1e6 * float(gene_sum[gi, k]) / lib for k in range(len(GENES))]
        else:
            cpm = [0.0] * len(GENES)
        rows.append(
            {
                "atlas": atlas,
                "donor": donor_id,
                "cl_id": cl_id,
                "n_cells": int(ncell[gi]),
                "lib_sum": lib,
                **{f"cpm_{g}": float(cpm[k]) for k, g in enumerate(GENES)},
            }
        )
    qc = {
        "atlas": atlas,
        "n_cells_obs": n_obs,
        "n_genes": int(shape[1]),
        "count_source": source,
        "gene_symbols_found": {g: int(sym_counts.get(g, 0)) for g in GENES},
        "duplicated_panel_symbols": duplicated,
        "missing_genes": missing,
        "integral_fraction_sample": integral_fraction,
        "n_groups": int(len(rows)),
        "n_donors": int(len(set(key_list[i][0] for i in range(len(key_list))))),
        "n_cl_ids": int(len(set(key_list[i][1] for i in range(len(key_list))))),
        "n_empty_donor_cells": int(np.sum(donor == "")),
        "n_empty_cl_cells": int(np.sum(cl == "")),
    }
    # per-donor and per-label cell counts for the QC record
    dcount: dict[str, int] = {}
    for i, r in enumerate(rows):
        dcount[r["donor"]] = dcount.get(r["donor"], 0) + r["n_cells"]
    ccount: dict[str, int] = {}
    for i, r in enumerate(rows):
        ccount[r["cl_id"]] = ccount.get(r["cl_id"], 0) + r["n_cells"]
    qc["donor_cells"] = dict(sorted(dcount.items()))
    qc["label_cells"] = dict(sorted(ccount.items()))
    qc["n_donors_ge2"] = int(sum(1 for v in dcount.values() if v >= 2))
    qc["min_donor_cells"] = int(min(dcount.values())) if dcount else 0
    qc["median_donor_cells"] = float(np.median(list(dcount.values()))) if dcount else 0.0
    qc["max_donor_cells"] = int(max(dcount.values())) if dcount else 0
    qc["n_cells_total_rows"] = int(sum(r["n_cells"] for r in rows))
    qc["lib_sum_total"] = float(sum(r["lib_sum"] for r in rows))
    return rows, qc, n_obs


def main() -> int:
    t0 = time.time()
    print("[wp2_1_donor_pseudobulk] start", flush=True)
    files = sorted(SC_RAW.glob("*.h5ad"))
    print(f"  found {len(files)} h5ad files in {SC_RAW}", flush=True)

    all_rows: list[dict] = []
    atlas_qc: dict[str, dict] = {}
    file_info: dict[str, dict] = {}
    for path in files:
        ta = time.time()
        rows, qc, n_obs = scan_atlas(path)
        st = path.stat()
        qc["file_size_bytes"] = int(st.st_size)
        qc["file_mtime_utc"] = datetime.fromtimestamp(st.st_mtime, timezone.utc).isoformat()
        qc["scan_elapsed_s"] = round(time.time() - ta, 2)
        atlas_qc[path.name] = qc
        all_rows.extend(rows)
        file_info[path.name] = {"size_bytes": int(st.st_size), "mtime_utc": qc["file_mtime_utc"]}
        print(
            f"  {path.name:<44s} cells={n_obs:7d} groups={qc['n_groups']:5d} donors={qc['n_donors']:4d} "
            f"cl={qc['n_cl_ids']:3d} src={qc['count_source']:<6s} integral={qc['integral_fraction_sample']:.3f} "
            f"missing={qc['missing_genes']} ({time.time()-ta:.1f}s)",
            flush=True,
        )

    df = pd.DataFrame(all_rows)
    if df.empty:
        raise RuntimeError("no donor pseudobulk rows produced")
    # deterministic column order & sorting
    cols = ["atlas", "donor", "cl_id", "n_cells", "lib_sum"] + [f"cpm_{g}" for g in GENES]
    df = df[cols].sort_values(["atlas", "cl_id", "donor"], kind="mergesort").reset_index(drop=True)
    for g in GENES:
        if df[f"cpm_{g}"].isna().any():
            raise RuntimeError(f"NaN in cpm_{g}")
    df.to_csv(OUT_TSV, sep="\t", index=False, float_format="%.12g")
    print(f"  wrote {OUT_TSV.name}: {len(df)} rows, {df['atlas'].nunique()} atlases (root rows {len(all_rows)})", flush=True)

    # ---------------------------------------------------------------- reconciliation vs B5 atlas pseudobulk
    b5 = pd.read_csv(C.ATLAS_PB, sep="\t")
    b5 = b5[["atlas", "cl_id", "n_cells", "count_source", "lib_sum"] + [f"cpm_{g}" for g in GENES]].copy()
    pool = (
        df.groupby(["atlas", "cl_id"], as_index=False)
        .agg(n_cells=("n_cells", "sum"), lib_sum=("lib_sum", "sum"))
        .copy()
    )
    gene_sums = (
        df.assign(**{f"c_{g}": df[f"cpm_{g}"] * df["lib_sum"] for g in GENES})
        .groupby(["atlas", "cl_id"], as_index=False)[[f"c_{g}" for g in GENES]]
        .sum()
    )
    pool = pool.merge(gene_sums, on=["atlas", "cl_id"], how="left")
    for g in GENES:
        # c_{g} = sum_donor(cpm_d * lib_sum_d) = 1e6 * sum(gene counts); pooled cpm = c_{g} / lib_sum
        pool[f"cpm_{g}"] = np.where(pool["lib_sum"] > 0, pool[f"c_{g}"] / pool["lib_sum"], 0.0)
    mg = b5.merge(pool, on=["atlas", "cl_id"], how="outer", suffixes=("_b5", "_donor"), indicator=True)
    both = mg[mg["_merge"] == "both"]
    only_b5 = mg[mg["_merge"] == "left_only"]
    only_donor = mg[mg["_merge"] == "right_only"]
    n_cells_diff = int(np.max(np.abs(both["n_cells_b5"].astype(np.int64) - both["n_cells_donor"].astype(np.int64)))) if len(both) else -1
    lib_diff = float(np.max(np.abs(both["lib_sum_b5"].astype(float) - both["lib_sum_donor"].astype(float)))) if len(both) else float("nan")
    cpm_diff = float(
        max(float(np.max(np.abs(both[f"cpm_{g}_b5"].astype(float) - both[f"cpm_{g}_donor"].astype(float)))) for g in GENES)
    ) if len(both) else float("nan")

    # ---------------------------------------------------------------- reconciliation vs wp2_1_pair_gene_z n_cells
    pairs = pd.read_csv(OUT / "wp2_1_pair_gene_z.tsv", sep="\t")
    mp = pd.read_csv(C.MATCHED_PAIRS, sep="\t")
    mp = mp[mp["route"] == "B5-hierarchy"] if "route" in mp.columns else mp
    mp_sub = mp[["hpa_cell_type", "cl_id", "atlas", "atlas_terms", "n_atlas_terms"]].copy()
    pj = pairs.merge(mp_sub, on=["hpa_cell_type", "cl_id", "atlas"], how="left", suffixes=("", "_mp"))
    if len(pj) != 140:
        raise RuntimeError(f"pair/terms join != 140 rows: {len(pj)}")
    if pj["atlas_terms"].isna().any():
        raise RuntimeError("missing atlas_terms for some pairs")
    # our per (atlas, cl_id) summed cell counts
    pcell = df.groupby(["atlas", "cl_id"])["n_cells"].sum().to_dict()
    pair_diffs = []
    for r in pj.itertuples():
        terms = str(r.atlas_terms).split(";")
        ours = int(sum(int(pcell.get((r.atlas, t), 0)) for t in terms))
        pair_diffs.append(ours - int(r.n_cells))
    pair_max_abs = int(np.max(np.abs(np.array(pair_diffs, dtype=np.int64))))
    total_pair_cells = int(pj["n_cells"].sum())
    total_ours_over_pairs = int(sum(
        sum(int(pcell.get((r.atlas, t), 0)) for t in str(r.atlas_terms).split(";")) for r in pj.itertuples()
    ))

    reconciliation = {
        "vs_b5_atlas_pseudobulk": {
            "path": str(C.ATLAS_PB),
            "n_terms_b5": int(len(b5)),
            "n_terms_compared_both": int(len(both)),
            "n_terms_only_b5": int(len(only_b5)),
            "n_terms_only_donor": int(len(only_donor)),
            "n_cells_max_abs_diff": n_cells_diff,
            "lib_sum_max_abs_diff": lib_diff,
            "cpm_max_abs_diff": cpm_diff,
            "note": "B5 atlas_pseudobulk row = library-weighted pool over all cells of that (atlas, cl_id); our donor rows summed over donors must reproduce it (B5 cpm/lib_sum are rounded in the TSV).",
        },
        "vs_wp2_1_pair_gene_z_n_cells": {
            "n_pairs_compared": int(len(pj)),
            "n_cells_max_abs_diff_per_pair": pair_max_abs,
            "total_pair_n_cells": total_pair_cells,
            "total_donor_pseudobulk_n_cells_over_pairs": total_ours_over_pairs,
            "total_diff": int(total_ours_over_pairs - total_pair_cells),
            "n_pairs_with_diff": int(sum(1 for d in pair_diffs if d != 0)),
        },
    }
    all_match_b5 = bool(n_cells_diff == 0 and len(only_b5) == 0 and len(only_donor) == 0)
    all_match_pairs = bool(pair_max_abs == 0)
    print(
        f"  reconcile vs B5 atlas_pseudobulk: both={len(both)} only_b5={len(only_b5)} only_donor={len(only_donor)} "
        f"n_cells_maxdiff={n_cells_diff} lib_maxdiff={lib_diff:.3e} cpm_maxdiff={cpm_diff:.3e}",
        flush=True,
    )
    print(
        f"  reconcile vs pair n_cells: n_pairs={len(pj)} max|diff|={pair_max_abs} "
        f"ours_total={total_ours_over_pairs} pairs_total={total_pair_cells}",
        flush=True,
    )

    n_donors_per_atlas = {a: int(q["n_donors"]) for a, q in atlas_qc.items()}
    single_donor_atlases = [a for a, q in atlas_qc.items() if q["n_donors"] == 1]
    gates = {
        "n_atlases_eq_19": bool(len(atlas_qc) == 19),
        "all_genes_found_all_atlases": bool(all(len(q["missing_genes"]) == 0 for q in atlas_qc.values())),
        "no_empty_donor_or_cl": bool(all(q["n_empty_donor_cells"] == 0 and q["n_empty_cl_cells"] == 0 for q in atlas_qc.values())),
        "n_cells_rows_eq_obs_rows": bool(all(q["n_cells_total_rows"] == q["n_cells_obs"] for q in atlas_qc.values())),
        "all_donor_pseudobulk_n_cells_match_atlas_pseudobulk": all_match_b5,
        "all_donor_pseudobulk_n_cells_match_pairs": all_match_pairs,
        "no_nan": bool(not df.isna().any().any()),
        "integral_counts_all_atlases": bool(all(abs(q["integral_fraction_sample"] - 1.0) < 1e-9 for q in atlas_qc.values())),
    }
    all_gates = bool(all(gates.values()))
    qc = {
        "meta": {
            "wp": "WP2.1",
            "section": "3.1-A donor pseudobulk",
            "script": "wp2_1_donor_pseudobulk.py",
            "created_utc": datetime.now(timezone.utc).isoformat(),
            "python": sys.version.split()[0],
            "platform": sys.platform,
            "numpy": np.__version__,
            "pandas": pd.__version__,
            "scipy": scipy.__version__,
            "h5py": h5py.__version__,
            "genes": GENES,
            "count_source_rule": "raw/X if present else X (CSR group data/indices/indptr + attrs['shape'])",
            "gene_name_rule": "var['feature_name'] else var['_index']; first occurrence wins if duplicated",
            "cpm_definition": "1e6 * sum_gene_counts / sum_all_counts_per_cell (library-weighted at cell level)",
            "n_files": len(files),
            "elapsed_s": None,
        },
        "raw_files": file_info,
        "atlases": atlas_qc,
        "summary": {
            "n_atlases": len(atlas_qc),
            "n_atlases_with_single_donor": single_donor_atlases,
            "n_donors_per_atlas": n_donors_per_atlas,
            "n_atlas_donor_pairs": int(sum(n_donors_per_atlas.values())),
            "total_cells": int(sum(q["n_cells_obs"] for q in atlas_qc.values())),
            "total_groups": int(len(df)),
            "total_lib_sum": float(df["lib_sum"].sum()),
            "donors_per_atlas_min": int(min(n_donors_per_atlas.values())),
            "donors_per_atlas_max": int(max(n_donors_per_atlas.values())),
            "n_atlases_donors_ge2": int(sum(1 for v in n_donors_per_atlas.values() if v >= 2)),
            "n_atlases_donors_ge5": int(sum(1 for v in n_donors_per_atlas.values() if v >= 5)),
        },
        "reconciliation": reconciliation,
        "gates": gates,
        "all_gates_pass": all_gates,
        "interpretation_limits": [
            "Donor-level pseudobulk CPM is a relative expression readout of the six IFN-tone genes; it is NOT an IFN activity measurement and NOT a viral phenotype.",
            "Atlases with a single donor (TS_kidney, TS_testis) provide no within-atlas donor replication; cell-level pseudobulk still exists for them.",
            "Donor ids are atlas-scoped labels; the same donor label in two atlases is not assumed to be the same individual.",
        ],
    }
    qc["meta"]["elapsed_s"] = round(time.time() - t0, 2)
    OUT_QC.write_text(json.dumps(json_safe(qc), ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"  wrote {OUT_QC.name} ({OUT_QC.stat().st_size} B)", flush=True)
    print(f"  gates: {json.dumps(gates)}", flush=True)
    print(f"  ALL_GATES_PASS={all_gates}  elapsed={time.time()-t0:.1f}s", flush=True)
    print("[wp2_1_donor_pseudobulk] done", flush=True)
    return 0 if all_gates else 1


if __name__ == "__main__":
    sys.exit(main())
