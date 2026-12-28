#!/usr/bin/env python3
"""
WP0.2 Stage 2b: Polite sequential fetcher (avoids NCBI HTTP 503 throttling)
for remaining tiny metadata/matrix files + PMC12698023 XML + Schoggins PMC suppl metadata.
NO biological outcome contrasts computed — schema/header/gene-presence ONLY.
"""

from __future__ import annotations

import csv
import gzip
import hashlib
import json
import pathlib
import re
import sys
import tarfile
import time
from datetime import datetime, timezone
from typing import Any

import requests

OUT_DIR = pathlib.Path(r"<WORKSPACE>\analysis\flagship_v2_20261219\wp0_audit")
DL_DIR = OUT_DIR / "downloads"
META_DIR = OUT_DIR / "metadata_raw"
HEADERS = {"User-Agent": "antagcost-wp0-audit/1.0 (academic reproducible research)"}

PANEL_DELTA = ["IFNAR1", "IFNAR2", "IFNLR1", "IL10RB", "ISG15", "MX1"]
PANEL_KPNA = ["KPNA1", "KPNA5", "KPNA6"]
PANEL_STAT_FB = ["STAT1", "STAT2", "IRF9", "SOCS1", "USP18"]
PANEL_ISG17 = [
    "ISG15", "MX1", "MX2", "OAS1", "OAS2", "IFIT1", "IFIT2", "IFIT3",
    "BST2", "RSAD2", "USP18", "STAT1", "IRF7", "IFI27", "IFI6", "DDX58", "IFIH1",
]

# Strictly ordered smallest -> larger (skip 20.6 MB GSE330155 xlsx if single stream is slow; check with HEAD first)
SEQ_TARGETS = [
    ("GSE312754", "filelist.txt"),
    ("GSE312753", "filelist.txt"),
    ("GSE215433", "filelist.txt"),
    ("GSE215433", "GSE215433_RAW.tar"),
    ("GSE243730", "GSE243730_barcodes.tsv.gz"),
    ("GSE243730", "GSE243730_features.tsv.gz"),
    ("GSE249500", "GSE249500_Raw_counts.txt.gz"),
    ("GSE243730", "GSE243730_raw_counts.txt.gz"),
]


def geo_bucket(gse: str) -> str:
    n = int(gse[3:])
    return "GSEnnn" if n < 1000 else f"GSE{n // 1000}nnn"


def sha256_file(p: pathlib.Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def gene_presence(genes: set[str]) -> dict[str, Any]:
    g_upper = {str(g).strip().upper() for g in genes if g is not None and str(g).strip()}
    missing = {
        "delta6": [g for g in PANEL_DELTA if g not in g_upper],
        "kpna3": [g for g in PANEL_KPNA if g not in g_upper],
        "stat_fb5": [g for g in PANEL_STAT_FB if g not in g_upper],
        "isg17": [g for g in PANEL_ISG17 if g not in g_upper],
    }
    return {
        "n_unique_tokens": len(g_upper),
        "delta6_present": f"{len(PANEL_DELTA)-len(missing['delta6'])}/{len(PANEL_DELTA)}",
        "kpna3_present": f"{len(PANEL_KPNA)-len(missing['kpna3'])}/{len(PANEL_KPNA)}",
        "stat_fb5_present": f"{len(PANEL_STAT_FB)-len(missing['stat_fb5'])}/{len(PANEL_STAT_FB)}",
        "isg17_present": f"{len(PANEL_ISG17)-len(missing['isg17'])}/{len(PANEL_ISG17)}",
        "missing": missing,
    }


def download_seq(url: str, dest: pathlib.Path, wall_cap_s: int = 180) -> dict[str, Any]:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 0:
        return {"path": str(dest), "bytes": dest.stat().st_size, "sha256": sha256_file(dest), "status": "cached"}
    tmp = dest.with_suffix(dest.suffix + ".part")
    for attempt in range(3):
        t0 = time.time()
        try:
            with requests.get(url, headers=HEADERS, stream=True, timeout=(20, 60)) as r:
                if r.status_code == 503 or r.status_code == 429:
                    wait = 6 * (attempt + 1)
                    print(f"    [HTTP {r.status_code}] {dest.name}, sleeping {wait}s", flush=True)
                    time.sleep(wait)
                    continue
                if r.status_code != 200:
                    return {"url": url, "status": f"HTTP {r.status_code}"}
                nb = 0
                with tmp.open("wb") as f:
                    for ch in r.iter_content(chunk_size=65536):
                        if ch:
                            f.write(ch)
                            nb += len(ch)
                            if time.time() - t0 > wall_cap_s:
                                raise TimeoutError(f"wall cap {wall_cap_s}s at {nb}B")
            tmp.replace(dest)
            dt = max(time.time() - t0, 1e-3)
            print(f"  [OK] {dest.parent.name}/{dest.name} ({nb/1e3:.1f} KB in {dt:.1f}s, {nb/dt/1e3:.1f} KB/s)", flush=True)
            return {"path": str(dest), "bytes": nb, "sha256": sha256_file(dest), "status": "downloaded", "elapsed_s": round(dt, 2)}
        except Exception as e:
            if tmp.exists():
                tmp.unlink()
            print(f"    [RETRY {attempt+1}] {dest.name}: {e!r}", flush=True)
            time.sleep(4 * (attempt + 1))
    return {"url": url, "status": "failed_after_retries"}


def inspect_file(p: pathlib.Path, fn: str) -> dict[str, Any]:
    if fn == "filelist.txt":
        lines = p.read_text(encoding="utf-8", errors="replace").splitlines()
        return {"format": "filelist", "n_lines": len(lines), "lines": lines[:60], "tail": lines[-5:] if len(lines) > 60 else []}
    if fn.endswith(".tar"):
        with tarfile.open(p, "r:*") as tf:
            all_m = tf.getmembers()
            members = [{"name": m.name, "size": m.size} for m in all_m]
            preview = {}
            for m in all_m:
                if m.isfile() and m.size > 0 and m.name.endswith((".txt", ".tsv", ".csv", ".gz")):
                    raw = tf.extractfile(m).read()
                    txt = gzip.decompress(raw).decode("utf-8", errors="replace") if m.name.endswith(".gz") else raw.decode("utf-8", errors="replace")
                    lines = txt.splitlines()
                    genes = {re.split(r"[\t,]", ln, maxsplit=2)[0].strip().strip('"') for ln in lines[1:]}
                    preview = {"member": m.name, "n_lines": len(lines), "head_lines": [ln[:200] for ln in lines[:5]], "gene_check": gene_presence(genes)}
                    break
        return {"format": "tar", "n_members": len(members), "members": members[:30], "preview": preview}
    if fn.endswith("barcodes.tsv.gz"):
        with gzip.open(p, "rt", encoding="utf-8", errors="replace") as f:
            bcs = [ln.strip() for ln in f if ln.strip()]
        sufs = sorted({b.split("-")[-1] for b in bcs if "-" in b})
        return {"format": "barcodes", "n_barcodes": len(bcs), "head": bcs[:5], "tail": bcs[-5:], "suffixes": sufs[:50]}
    if fn.endswith("features.tsv.gz"):
        with gzip.open(p, "rt", encoding="utf-8", errors="replace") as f:
            rows = [ln.strip().split("\t") for ln in f if ln.strip()]
        genes = {tok for r in rows for tok in r[:2]}
        return {"format": "features", "n_features": len(rows), "head": rows[:5], "gene_check": gene_presence(genes)}
    if fn.endswith((".tsv.gz", ".csv.gz", ".txt.gz")):
        with gzip.open(p, "rt", encoding="utf-8", errors="replace") as f:
            hln = f.readline().rstrip("\r\n")
            sep = "\t" if hln.count("\t") >= hln.count(",") else ","
            hdr = [c.strip().strip('"') for c in next(csv.reader([hln], delimiter=sep))]
            genes = set()
            head = []
            nrows = 0
            for ln in f:
                if not ln.strip():
                    continue
                nrows += 1
                parts = ln.rstrip("\r\n").split(sep, 3)
                if nrows <= 3:
                    head.append([x.strip().strip('"')[:40] for x in parts])
                for tok in parts[:3]:
                    t = tok.strip().strip('"')
                    if t and not re.match(r"^-?\d+(\.\d+)?([eE][+-]?\d+)?$", t):
                        genes.add(t)
        return {"format": f"delimited({repr(sep)})", "n_cols": len(hdr), "cols": hdr if len(hdr) <= 50 else hdr[:20] + ["..."] + hdr[-10:], "n_rows": nrows, "head": head, "gene_check": gene_presence(genes)}
    return {"format": "other"}


def fetch_pmc_checked(pmcid: str, label: str) -> dict[str, Any]:
    url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id={pmcid}&retmode=xml"
    for attempt in range(3):
        r = requests.get(url, headers=HEADERS, timeout=(20, 60))
        if r.status_code == 200:
            txt = r.text
            p = META_DIR / f"{label}.xml"
            p.write_text(txt, encoding="utf-8")
            suppl = []
            for m in re.finditer(r"<supplementary-material[^>]*>.*?</supplementary-material>", txt, flags=re.S):
                blk = m.group(0)
                suppl.append({"hrefs": re.findall(r'xlink:href="([^"]+)"', blk), "caption": re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", blk)).strip()[:300]})
            well_hits = [txt[max(0, m.start()-40):m.end()+60] for m in re.finditer(r"MG-MA|\bS1\b.{0,30}\bS9\b|metadata|GSE300073|GSE298600", txt)][:15]
            return {"status": "ok", "bytes": len(txt.encode("utf-8")), "saved": str(p), "suppl": suppl[:20], "well_id_hits": [re.sub(r"\s+", " ", w) for w in well_hits]}
        time.sleep(5 * (attempt + 1))
    return {"status": f"HTTP {r.status_code}"}


def main() -> int:
    res: dict[str, Any] = {"generated_utc": datetime.now(timezone.utc).isoformat(), "files": {}, "pmc": {}}
    print("[1/3] Sequential polite download of tiny GEO files (< 2 MB total) ...", flush=True)
    for gse, fn in SEQ_TARGETS:
        url = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{geo_bucket(gse)}/{gse}/suppl/{fn}"
        dl = download_seq(url, DL_DIR / gse / fn)
        entry: dict[str, Any] = {"download": dl}
        if dl.get("path"):
            try:
                entry["inspection"] = inspect_file(pathlib.Path(dl["path"]), fn)
            except Exception as e:
                entry["inspection_error"] = repr(e)
        res["files"][f"{gse}/{fn}"] = entry
        time.sleep(0.8)

    # Also test reading ONLY the header line + first 300KB of GSE213759? Better: try polite single-stream if fast, else Range head check
    print("[2/3] Checking GSE213759, GSE163949_RAW.tar, GSE330155_pseudobulk.xlsx headers & PMC XMLs ...", flush=True)
    for gse, fn in [
        ("GSE213759", "GSE213759_UK-4-5-6-7-8.NY-3.mRNA_counts.final.table.txt.gz"),
        ("GSE163949", "GSE163949_RAW.tar"),
        ("GSE330155", "GSE330155_scRNA_HAEifn_pseudobulk.xlsx"),
    ]:
        url = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{geo_bucket(gse)}/{gse}/suppl/{fn}"
        # Test tiny Range request (first 64 KB) to verify real file accessibility & gzip/zip/tar magic bytes!
        try:
            hr = requests.get(url, headers={**HEADERS, "Range": "bytes=0-65535"}, timeout=(20, 30))
            magic = hr.content[:8].hex() if hr.status_code in (200, 206) else ""
            cr = hr.headers.get("Content-Range", "")
            extra_info = {"http": hr.status_code, "content_range": cr, "magic_hex": magic}
            if fn.endswith(".gz") and hr.status_code == 206:
                import zlib
                dec = zlib.decompressobj(16 + zlib.MAX_WBITS)
                txt = dec.decompress(hr.content).decode("utf-8", errors="replace")
                lines = txt.splitlines()
                extra_info["first_line_cols_count"] = len(lines[0].split("\t")) if lines else 0
                extra_info["first_line_preview"] = lines[0][:500] if lines else ""
                extra_info["row2_preview"] = lines[1][:180] if len(lines) > 1 else ""
            res["files"][f"{gse}/{fn}__RANGE_CHECK"] = extra_info
            print(f"  [RANGE] {gse}/{fn}: HTTP {hr.status_code} {cr} magic={magic}", flush=True)
        except Exception as e:
            res["files"][f"{gse}/{fn}__RANGE_CHECK"] = {"error": repr(e)}
        time.sleep(0.8)

    # Also test reading ONLY ONE individual count file from GSE163949's GEO suppl/GSM? Usually GSM has its own file on FTP!
    print("[2b] Testing direct GSM4991066 sample file on GEO FTP ...", flush=True)
    gsm_url = "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM4991nnn/GSM4991066/suppl/GSM4991066_3821a1.counts.txt.gz"
    res["files"]["GSE163949/GSM4991066_3821a1.counts.txt.gz"] = {}
    dl_gsm = download_seq(gsm_url, DL_DIR / "GSE163949" / "GSM4991066_3821a1.counts.txt.gz")
    res["files"]["GSE163949/GSM4991066_3821a1.counts.txt.gz"]["download"] = dl_gsm
    if dl_gsm.get("path"):
        res["files"]["GSE163949/GSM4991066_3821a1.counts.txt.gz"]["inspection"] = inspect_file(pathlib.Path(dl_gsm["path"]), "GSM4991066_3821a1.counts.txt.gz")

    print("[3/3] Fetching PMC12698023 (GutOrganoid), Schoggins 2011 (PMC3409588), Schoggins 2014 (PMC4077721) XMLs ...", flush=True)
    for pmcid, lbl in [
        ("PMC12698023", "PMC12698023_GSE300073_298600_GutOrg"),
        ("PMC3409588", "PMC3409588_Schoggins2011_ISG"),
        ("PMC4077721", "PMC4077721_Schoggins2014_PanViral"),
    ]:
        res["pmc"][lbl] = fetch_pmc_checked(pmcid, lbl)
        print(f"  [PMC] {lbl}: {res['pmc'][lbl].get('status')} suppl={len(res['pmc'][lbl].get('suppl',[]))}", flush=True)
        time.sleep(1.0)

    out_p = OUT_DIR / "wp0_2_stage2b_inspection.json"
    out_p.write_text(json.dumps(res, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"DONE -> {out_p}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
