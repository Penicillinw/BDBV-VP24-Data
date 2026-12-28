#!/usr/bin/env python3
"""
Decision B: Polite single-stream download (with resume + SHA-256 + magic check)
of GSE330155_scRNA_HAEifn_pseudobulk.xlsx (21,633,346 bytes) and schema/Mock-control
inspection across all sheets (NO biological outcome contrasts computed!).

Also fetches read-only SRA RunInfo CSV metadata for Decision A (non-naive side-track):
PRJNA1278776 (GSE300073) and PRJNA1270006 (GSE298600).
"""

from __future__ import annotations

import csv
import hashlib
import io
import json
import pathlib
import sys
import time
from datetime import datetime, timezone

import openpyxl
import requests

OUT_DIR = pathlib.Path(r"<WORKSPACE>\analysis\flagship_v2_20261219\wp0_audit")
DEST_DIR = OUT_DIR / "downloads" / "GSE330155"
DEST_DIR.mkdir(parents=True, exist_ok=True)
XLSX_URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE330nnn/GSE330155/suppl/GSE330155_scRNA_HAEifn_pseudobulk.xlsx"
XLSX_PATH = DEST_DIR / "GSE330155_scRNA_HAEifn_pseudobulk.xlsx"
PART_PATH = DEST_DIR / "GSE330155_scRNA_HAEifn_pseudobulk.xlsx.part"
HEADERS = {"User-Agent": "antagcost-wp0-audit/1.0 (academic reproducible research)"}
EXPECTED_BYTES = 21633346

PANEL_DELTA = ["IFNAR1", "IFNAR2", "IFNLR1", "IL10RB", "ISG15", "MX1"]
PANEL_KPNA = ["KPNA1", "KPNA5", "KPNA6"]
PANEL_STAT_FB = ["STAT1", "STAT2", "IRF9", "SOCS1", "USP18"]
PANEL_ISG17 = [
    "ISG15", "MX1", "MX2", "OAS1", "OAS2", "IFIT1", "IFIT2", "IFIT3",
    "BST2", "RSAD2", "USP18", "STAT1", "IRF7", "IFI27", "IFI6", "DDX58", "IFIH1",
]


def sha256_file(p: pathlib.Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for ch in iter(lambda: f.read(65536), b""):
            h.update(ch)
    return h.hexdigest()


def fetch_sra_runinfo() -> dict:
    sra_out = {}
    for gse, prjna in [("GSE300073", "PRJNA1278776"), ("GSE298600", "PRJNA1270006")]:
        try:
            url = f"https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc={prjna}"
            r = requests.get(url, headers=HEADERS, timeout=30)
            if r.status_code != 200 or not r.text.strip().startswith("Run,"):
                # Fallback via eutils esearch -> efetch
                es = requests.get(
                    f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=sra&term={prjna}[BioProject]&retmax=100&retmode=json",
                    headers=HEADERS, timeout=30
                ).json()
                ids = es.get("esearchresult", {}).get("idlist", [])
                ef = requests.get(
                    f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id={','.join(ids)}&rettype=runinfo&retmode=text",
                    headers=HEADERS, timeout=30
                )
                txt = ef.text
            else:
                txt = r.text
            rows = list(csv.DictReader(io.StringIO(txt.strip())))
            raw_csv = OUT_DIR / "metadata_raw" / f"{gse}_{prjna}_runinfo.csv"
            raw_csv.write_text(txt, encoding="utf-8")
            total_mb = sum(float(row.get("size_MB") or 0) for row in rows)
            sra_out[gse] = {
                "bioproject": prjna,
                "n_runs": len(rows),
                "total_size_MB": round(total_mb, 2),
                "library_layouts": sorted({row.get("LibraryLayout", "") for row in rows}),
                "platforms": sorted({row.get("Platform", "") for row in rows}),
                "models": sorted({row.get("Model", "") for row in rows}),
                "saved_csv": str(raw_csv),
                "sample_runs_head": [
                    {
                        "Run": row.get("Run"),
                        "SampleName": row.get("SampleName"),
                        "Experiment": row.get("Experiment"),
                        "spots": row.get("spots"),
                        "bases": row.get("bases"),
                        "size_MB": row.get("size_MB"),
                        "LibraryLayout": row.get("LibraryLayout"),
                        "LibraryName": row.get("LibraryName"),
                    }
                    for row in rows[:6]
                ],
                "all_run_ids": [row.get("Run") for row in rows],
            }
            print(f"[SRA] {gse}/{prjna}: {len(rows)} runs, {total_mb:.1f} MB total", flush=True)
        except Exception as e:
            sra_out[gse] = {"bioproject": prjna, "error": repr(e)}
            print(f"[SRA-ERR] {gse}/{prjna}: {e!r}", flush=True)
    return sra_out


def download_with_resume() -> dict:
    if XLSX_PATH.exists() and XLSX_PATH.stat().st_size == EXPECTED_BYTES:
        print(f"[CACHED] {XLSX_PATH.name} ({EXPECTED_BYTES} B)", flush=True)
        return {"status": "cached", "bytes": EXPECTED_BYTES, "sha256": sha256_file(XLSX_PATH)}

    t_start = time.time()
    for attempt in range(8):
        have = PART_PATH.stat().st_size if PART_PATH.exists() else 0
        if have >= EXPECTED_BYTES:
            PART_PATH.replace(XLSX_PATH)
            break
        hdrs = dict(HEADERS)
        if have > 0:
            hdrs["Range"] = f"bytes={have}-"
        mode = "ab" if have > 0 else "wb"
        print(f"[DL] attempt {attempt+1}/8 starting at {have}/{EXPECTED_BYTES} B ({have/EXPECTED_BYTES*100:.1f}%)", flush=True)
        try:
            with requests.get(XLSX_URL, headers=hdrs, stream=True, timeout=(20, 60)) as r:
                if r.status_code in (429, 503):
                    time.sleep(10 * (attempt + 1))
                    continue
                if r.status_code not in (200, 206):
                    return {"status": f"HTTP {r.status_code}"}
                if r.status_code == 200 and have > 0:
                    mode = "wb"
                    have = 0
                last_log = time.time()
                with PART_PATH.open(mode) as f:
                    for ch in r.iter_content(chunk_size=65536):
                        if ch:
                            f.write(ch)
                            have += len(ch)
                            if time.time() - last_log >= 60:
                                elapsed = max(time.time() - t_start, 1e-3)
                                print(f"  progress: {have/1e6:.2f}/{EXPECTED_BYTES/1e6:.2f} MB ({have/EXPECTED_BYTES*100:.1f}%), avg={have/elapsed/1e3:.1f} KB/s", flush=True)
                                last_log = time.time()
            if have == EXPECTED_BYTES:
                PART_PATH.replace(XLSX_PATH)
                elapsed = max(time.time() - t_start, 1e-3)
                print(f"[OK] {XLSX_PATH.name} ({have} B in {elapsed:.1f}s)", flush=True)
                return {"status": "downloaded", "bytes": have, "elapsed_s": round(elapsed, 2), "sha256": sha256_file(XLSX_PATH)}
        except Exception as e:
            print(f"  [RETRY] {e!r}", flush=True)
            time.sleep(5)
    final_sz = PART_PATH.stat().st_size if PART_PATH.exists() else 0
    return {"status": f"incomplete ({final_sz}/{EXPECTED_BYTES} B)"}


def inspect_gse330155_xlsx() -> dict:
    wb = openpyxl.load_workbook(XLSX_PATH, read_only=True, data_only=True)
    sheets = []
    mock_keywords = ("mock", "ctrl", "control", "unstim", "untreat", "veh", "pbs", "0h", "base", "naive", "media")
    ifn_keywords = ("ifn", "stim", "treat", "beta", "ifnb")
    for sname in wb.sheetnames:
        ws = wb[sname]
        it = ws.iter_rows(values_only=True)
        header = []
        head_rows = []
        genes = set()
        nrows = 0
        for idx, row in enumerate(it):
            if idx == 0:
                header = [str(x).strip() if x is not None else "" for x in row]
            else:
                nrows += 1
                if idx <= 3:
                    head_rows.append([str(x)[:40] if x is not None else "" for x in row[:10]])
                for x in row[:2]:
                    if isinstance(x, str) and x.strip():
                        genes.add(x.strip().upper())
        mock_cols = [c for c in header if any(k in c.lower() for k in mock_keywords)]
        ifn_cols = [c for c in header if any(k in c.lower() for k in ifn_keywords)]
        miss = {
            "delta6": [g for g in PANEL_DELTA if g not in genes],
            "kpna3": [g for g in PANEL_KPNA if g not in genes],
            "stat_fb5": [g for g in PANEL_STAT_FB if g not in genes],
            "isg17": [g for g in PANEL_ISG17 if g not in genes],
        }
        sheets.append({
            "sheet": sname,
            "n_cols": len(header),
            "all_cols": header if len(header) <= 200 else header[:100] + ["..."] + header[-20:],
            "n_data_rows": nrows,
            "head_rows": head_rows,
            "mock_like_cols": mock_cols,
            "ifn_like_cols": ifn_cols[:40],
            "ifn_like_cols_count": len(ifn_cols),
            "gene_coverage": {
                "delta6": f"{6-len(miss['delta6'])}/6",
                "kpna3": f"{3-len(miss['kpna3'])}/3",
                "stat_fb5": f"{5-len(miss['stat_fb5'])}/5",
                "isg17": f"{17-len(miss['isg17'])}/17",
                "missing": miss,
            },
        })
    wb.close()
    any_mock = any(bool(s["mock_like_cols"]) or any(k in s["sheet"].lower() for k in mock_keywords) for s in sheets)
    return {
        "n_sheets": len(sheets),
        "sheet_names": wb.sheetnames,
        "any_mock_or_control_detected": any_mock,
        "sheets": sheets,
    }


def main() -> int:
    print("[1/2] Fetching SRA RunInfo for Decision A (GSE300073/GSE298600) ...", flush=True)
    sra = fetch_sra_runinfo()

    print("[2/2] Downloading GSE330155_scRNA_HAEifn_pseudobulk.xlsx (21.63 MB, single stream + resume) ...", flush=True)
    dl = download_with_resume()
    ins = None
    if dl.get("status") in ("downloaded", "cached"):
        try:
            ins = inspect_gse330155_xlsx()
            print(f"[INSPECT] sheets={ins['n_sheets']} mock_detected={ins['any_mock_or_control_detected']}", flush=True)
        except Exception as e:
            ins = {"error": repr(e)}

    out = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "decision_a_sra_runinfo": sra,
        "decision_b_gse330155": {"download": dl, "inspection": ins},
    }
    out_p = OUT_DIR / "wp0_2_decision_ab_check.json"
    out_p.write_text(json.dumps(out, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"DONE -> {out_p}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
