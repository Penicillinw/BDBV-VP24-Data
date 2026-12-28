#!/usr/bin/env python3
"""
WP2.2 helper: polite TLS-verified Range-resumable downloader for multi-label
healthy (disease == 'normal') Human Brain Cell Atlas v1.0 choroid plexus
(CL:0000706) candidate dataset(s) listed in cached cellxgene_dataset_details.tsv.

Does NOT bypass TLS verification (verify=True always).
"""
from __future__ import annotations

import hashlib
import json
import pathlib
import sys
import time

import h5py
import numpy as np
import pandas as pd
import requests

ROOT = pathlib.Path(r"<WORKSPACE>")
CACHE_TSV = ROOT / "analysis/h2_lowend_atlas_hunt_20260926/cellxgene_dataset_details.tsv"
OUTDIR = ROOT / "analysis/flagship_v2_20261219/wp2_hierarchical_benchmark/downloads"
META_OUT = OUTDIR / "wp2_2_choroid_candidates_qc.json"
PANEL = ["IFNAR1", "IFNAR2", "IFNLR1", "IL10RB", "ISG15", "MX1"]
CHUNK = 2 * 1024 * 1024  # 2 MiB Range chunks for flaky proxy TLS resets


def sha256(p: pathlib.Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def download_resumable(url: str, dest: pathlib.Path, expected_bytes: int, max_retries: int = 8) -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)
    pos = dest.stat().st_size if dest.exists() else 0
    if pos == expected_bytes:
        print(f"[skip] {dest.name} already complete ({pos} B)")
        return
    if pos > expected_bytes:
        dest.unlink()
        pos = 0
    sess = requests.Session()
    while pos < expected_bytes:
        end = min(expected_bytes - 1, pos + CHUNK - 1)
        headers = {"Range": f"bytes={pos}-{end}", "Connection": "close"}
        ok = False
        for attempt in range(1, max_retries + 1):
            try:
                r = sess.get(url, headers=headers, timeout=30, verify=True)
                if r.status_code not in (200, 206):
                    raise RuntimeError(f"HTTP {r.status_code}")
                data = r.content
                if r.status_code == 200 and pos > 0:
                    raise RuntimeError("Server ignored Range header")
                expected_len = end - pos + 1
                if len(data) != expected_len:
                    raise RuntimeError(f"short read {len(data)} != {expected_len}")
                mode = "ab" if pos > 0 else "wb"
                with dest.open(mode) as fh:
                    fh.write(data)
                pos += len(data)
                if pos % (10 * 1024 * 1024) < CHUNK or pos == expected_bytes:
                    print(f"  {dest.name}: {pos/1e6:.1f}/{expected_bytes/1e6:.1f} MB", flush=True)
                ok = True
                break
            except Exception as e:
                print(f"  [retry {attempt}/{max_retries}] {dest.name} @{pos}: {type(e).__name__}: {e}", flush=True)
                time.sleep(min(10, 1.5 * attempt))
                sess.close()
                sess = requests.Session()
        if not ok:
            raise RuntimeError(f"Failed downloading {dest.name} at byte {pos}")
    sess.close()


def inspect_h5ad(p: pathlib.Path) -> dict:
    with h5py.File(p, "r") as f:
        has_raw = "raw" in f and "X" in f["raw"]
        X = f["raw/X"] if has_raw else f["X"]
        n_obs, n_var = [int(x) for x in X.attrs["shape"]]
        cl = f["obs/cell_type_ontology_term_id"]
        cats = [c.decode() if isinstance(c, bytes) else str(c) for c in cl["categories"][:]]
        codes = cl["codes"][:]
        u, cnt = np.unique(codes, return_counts=True)
        counts = {cats[i]: int(c) for i, c in zip(u, cnt) if i >= 0}
        has_donor = "donor_id" in f["obs"]
        n_donors = 0
        if has_donor:
            d = f["obs/donor_id"]
            if "categories" in d:
                dc = d["codes"][:]
                n_donors = int(len(np.unique(dc[dc >= 0])))
            else:
                n_donors = int(len(np.unique(d[:])))
        vg_grp = f["raw/var"] if (has_raw and "var" in f["raw"]) else f["var"]
        vg = vg_grp["feature_name"] if "feature_name" in vg_grp else vg_grp["_index"]
        if "categories" in vg:
            gn = [x.decode() if isinstance(x, bytes) else str(x) for x in vg["categories"][:]]
        else:
            gn = [x.decode() if isinstance(x, bytes) else str(x) for x in vg[:]]
        gn_set = set(gn)
        missing = [g for g in PANEL if g not in gn_set]
        # sample integral check
        sample_data = X["data"][: min(20000, X["data"].shape[0])]
        int_frac = float(np.mean(np.isclose(sample_data, np.round(sample_data)))) if len(sample_data) else 0.0
    return {
        "file": p.name,
        "bytes": int(p.stat().st_size),
        "sha256": sha256(p),
        "count_source": "raw/X" if has_raw else "X",
        "n_obs": n_obs,
        "n_var": n_var,
        "integral_fraction_sample": int_frac,
        "has_donor_id": has_donor,
        "n_donors": n_donors,
        "n_cl_labels": len(counts),
        "n_cl_ge50": sum(1 for v in counts.values() if v >= 50),
        "CL_0000706_n": counts.get("CL:0000706", 0),
        "CL_0000065_n": counts.get("CL:0000065", 0),
        "panel_missing": missing,
    }


def main() -> int:
    df = pd.read_csv(CACHE_TSV, sep="\t")
    cands = (
        df[
            (df["cell_type_labels"].astype(str).str.contains("choroid", case=False, na=False))
            & (df["disease"] == "normal")
            & (df["n_cell_types"] >= 20)
        ]
        .copy()
    )
    cands = cands.sort_values("h5ad_size")
    # Take explicit shortlist of up to 4 smallest healthy multi-label HBCA dissections
    # Stop once we have at least 2 datasets with CL:0000706 >= 50 (or exhaust shortlist).
    target_ids = list(sys.argv[1:]) if len(sys.argv) > 1 else list(cands["dataset_id"].iloc[:4])
    results = []
    n_pass = 0
    for did in target_ids:
        row = df[df["dataset_id"] == did].iloc[0]
        short = did[:8]
        dest = OUTDIR / f"{short}_HBCA_choroid.h5ad"
        print(f"\n=== {short} | {row['dataset_title'][:70]} | {row['h5ad_size']/1e6:.2f} MB ===", flush=True)
        download_resumable(row["h5ad_url"], dest, int(row["h5ad_size"]))
        qc = inspect_h5ad(dest)
        qc["dataset_id"] = did
        qc["dataset_title"] = str(row["dataset_title"])
        qc["collection_doi"] = str(row["collection_doi"])
        qc["h5ad_url"] = str(row["h5ad_url"])
        qc["disease"] = str(row["disease"])
        results.append(qc)
        print(f"  QC: n_obs={qc['n_obs']}, n_donors={qc['n_donors']}, n_cl_ge50={qc['n_cl_ge50']}, "
              f"CL:0000706={qc['CL_0000706_n']}, int_frac={qc['integral_fraction_sample']:.4f}, missing={qc['panel_missing']}", flush=True)
        if qc["CL_0000706_n"] >= 50 and qc["n_cl_ge50"] >= 3 and not qc["panel_missing"]:
            n_pass += 1
        if n_pass >= 2 and len(sys.argv) == 1:
            print(f"[stop] obtained {n_pass} multi-label healthy CL:0000706>=50 atlases")
            break
    META_OUT.write_text(json.dumps({"results": results, "n_pass": n_pass}, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"\nWrote {META_OUT} (n_pass={n_pass}/{len(results)})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
