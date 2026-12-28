#!/usr/bin/env python3
"""
WP0.2 Stage 2 (fast parallel version):
- Reuses existing read-only cached files in analysis/gapd_enteric_organoid_20260926/raw/
  (verifying byte size vs NCBI FTP HEAD Content-Length).
- Uses parallel connections + HTTP byte-range chunking for larger matrices (Accept-Ranges: bytes).
- Fetches PMC XMLs via NCBI E-utilities & queries Schoggins 2011/2014 + pan-viral ISG screens.
- Performs schema/header/gene-presence inspection ONLY (no biological test statistics!).
"""

from __future__ import annotations

import concurrent.futures as cf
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

import openpyxl
import requests

OUT_DIR = pathlib.Path(r"<WORKSPACE>\analysis\flagship_v2_20261219\wp0_audit")
DL_DIR = OUT_DIR / "downloads"
META_DIR = OUT_DIR / "metadata_raw"
PRIOR_GAPD_RAW = pathlib.Path(r"<WORKSPACE>\analysis\gapd_enteric_organoid_20260926\raw")
DL_DIR.mkdir(parents=True, exist_ok=True)
META_DIR.mkdir(parents=True, exist_ok=True)

HEADERS = {"User-Agent": "antagcost-wp0-audit/1.0 (academic reproducible research)"}

PANEL_DELTA = ["IFNAR1", "IFNAR2", "IFNLR1", "IL10RB", "ISG15", "MX1"]
PANEL_KPNA = ["KPNA1", "KPNA5", "KPNA6"]
PANEL_STAT_FB = ["STAT1", "STAT2", "IRF9", "SOCS1", "USP18"]
PANEL_ISG17 = [
    "ISG15", "MX1", "MX2", "OAS1", "OAS2", "IFIT1", "IFIT2", "IFIT3",
    "BST2", "RSAD2", "USP18", "STAT1", "IRF7", "IFI27", "IFI6", "DDX58", "IFIH1",
]

# Reuse read-only prior downloads (never copied or modified)
READONLY_LOCAL_MAP: dict[tuple[str, str], pathlib.Path] = {
    ("GSE300073", "GSE300073_counts.csv.gz"): PRIOR_GAPD_RAW / "GSE300073_counts.csv.gz",
    ("GSE298600", "GSE298600_counts.csv.gz"): PRIOR_GAPD_RAW / "GSE298600_counts.csv.gz",
    ("GSE100839", "GSE100839_Read_Counts_Non_Normalized.txt.xlsx"): PRIOR_GAPD_RAW / "GSE100839_Read_Counts.xlsx",
}

TARGETS: list[tuple[str, str, int]] = [
    # (gse, filename, n_range_chunks)
    ("GSE267610", "GSE267610_All-TPM.tsv.gz", 1),
    ("GSE267610", "GSE267610_HEK293_4h-VS-HEK293_mock_allgenes_edgeR_-_HEK293_4h-VS-HEK293_mock_allgenes_edgeR.csv.gz", 1),
    ("GSE267610", "GSE267610_HEK293_20h-VS-HEK293_mock_allgenes_edgeR_-_HEK293_20h-VS-HEK293_mock_allgenes_edgeR.csv.gz", 1),
    ("GSE166877", "filelist.txt", 1),
    ("GSE166877", "GSE166877_CPMs_all.tsv.gz", 1),
    ("GSE163949", "filelist.txt", 1),
    ("GSE163949", "GSE163949_RAW.tar", 6),
    ("GSE330155", "filelist.txt", 1),
    ("GSE330155", "GSE330155_scRNA_HAEifn_pseudobulk.xlsx", 10),
    ("GSE300073", "GSE300073_counts.csv.gz", 1),
    ("GSE298600", "GSE298600_counts.csv.gz", 1),
    ("GSE100839", "GSE100839_Read_Counts_Non_Normalized.txt.xlsx", 1),
    ("GSE312754", "filelist.txt", 1),
    ("GSE312753", "filelist.txt", 1),
    ("GSE243730", "GSE243730_raw_counts.txt.gz", 1),
    ("GSE243730", "GSE243730_barcodes.tsv.gz", 1),
    ("GSE243730", "GSE243730_features.tsv.gz", 1),
    ("GSE215433", "filelist.txt", 1),
    ("GSE215433", "GSE215433_RAW.tar", 1),
    ("GSE249500", "GSE249500_Raw_counts.txt.gz", 1),
    ("GSE213759", "GSE213759_UK-4-5-6-7-8.NY-3.mRNA_counts.final.table.txt.gz", 8),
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


def fetch_range_chunk(url: str, start: int, end: int) -> tuple[int, bytes]:
    hdrs = dict(HEADERS)
    hdrs["Range"] = f"bytes={start}-{end}"
    for attempt in range(4):
        try:
            r = requests.get(url, headers=hdrs, timeout=(15, 60))
            if r.status_code in (200, 206):
                data = r.content
                expected = end - start + 1
                if r.status_code == 206 and len(data) == expected:
                    return start, data
                if r.status_code == 200 and start == 0:
                    return start, data
                raise IOError(f"short range read {len(data)} != {expected}")
            raise IOError(f"HTTP {r.status_code}")
        except Exception as e:
            if attempt == 3:
                raise RuntimeError(f"chunk {start}-{end} failed: {e!r}")
            time.sleep(2 * (attempt + 1))
    raise RuntimeError("unreachable")


def fetch_one_target(item: tuple[str, str, int]) -> tuple[str, str, dict[str, Any]]:
    gse, fn, n_chunks = item
    bucket = geo_bucket(gse)
    url = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{bucket}/{gse}/suppl/{fn}"

    # Check read-only prior cache
    if (gse, fn) in READONLY_LOCAL_MAP:
        lp = READONLY_LOCAL_MAP[(gse, fn)]
        if lp.exists():
            remote_len = None
            try:
                hr = requests.head(url, headers=HEADERS, timeout=15)
                cl = hr.headers.get("Content-Length")
                if cl and cl.isdigit():
                    remote_len = int(cl)
            except Exception:
                pass
            local_len = lp.stat().st_size
            print(f"  [LOCAL-RO] {gse}/{fn} ({local_len/1e6:.2f} MB vs remote {remote_len})", flush=True)
            return gse, fn, {
                "path": str(lp),
                "bytes": local_len,
                "remote_bytes": remote_len,
                "size_match_remote": (remote_len is None or local_len == remote_len),
                "sha256": sha256_file(lp),
                "status": "reused_readonly_local",
            }

    dest = DL_DIR / gse / fn
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 0:
        print(f"  [CACHED] {gse}/{fn} ({dest.stat().st_size/1e6:.2f} MB)", flush=True)
        return gse, fn, {
            "path": str(dest),
            "bytes": dest.stat().st_size,
            "sha256": sha256_file(dest),
            "status": "cached",
        }

    t0 = time.time()
    try:
        if n_chunks > 1:
            hr = requests.head(url, headers=HEADERS, timeout=20)
            cl = hr.headers.get("Content-Length")
            ar = hr.headers.get("Accept-Ranges", "")
            if cl and cl.isdigit() and "bytes" in ar.lower():
                total = int(cl)
                chunk_size = (total + n_chunks - 1) // n_chunks
                ranges = [(i * chunk_size, min(total - 1, (i + 1) * chunk_size - 1)) for i in range(n_chunks) if i * chunk_size < total]
                parts: dict[int, bytes] = {}
                with cf.ThreadPoolExecutor(max_workers=len(ranges)) as ex:
                    futs = [ex.submit(fetch_range_chunk, url, s, e) for s, e in ranges]
                    for fut in cf.as_completed(futs):
                        s, data = fut.result()
                        parts[s] = data
                tmp = dest.with_suffix(dest.suffix + ".part")
                with tmp.open("wb") as f:
                    for s, _ in ranges:
                        f.write(parts[s])
                if tmp.stat().st_size != total:
                    raise IOError(f"assembled size {tmp.stat().st_size} != {total}")
                tmp.replace(dest)
                dt = max(time.time() - t0, 1e-3)
                print(f"  [OK-RANGE x{len(ranges)}] {gse}/{fn} ({total/1e6:.2f} MB in {dt:.1f}s, {total/dt/1e3:.0f} KB/s)", flush=True)
                return gse, fn, {
                    "path": str(dest),
                    "bytes": total,
                    "sha256": sha256_file(dest),
                    "status": f"downloaded_range_x{len(ranges)}",
                    "elapsed_s": round(dt, 2),
                }

        # Single-stream download with retries
        for attempt in range(3):
            try:
                tmp = dest.with_suffix(dest.suffix + ".part")
                with requests.get(url, headers=HEADERS, stream=True, timeout=(15, 45)) as r:
                    if r.status_code != 200:
                        return gse, fn, {"url": url, "status": f"HTTP {r.status_code}"}
                    nb = 0
                    with tmp.open("wb") as f:
                        for chunk in r.iter_content(chunk_size=65536):
                            if chunk:
                                f.write(chunk)
                                nb += len(chunk)
                tmp.replace(dest)
                dt = max(time.time() - t0, 1e-3)
                print(f"  [OK] {gse}/{fn} ({nb/1e6:.2f} MB in {dt:.1f}s, {nb/dt/1e3:.0f} KB/s)", flush=True)
                return gse, fn, {
                    "path": str(dest),
                    "bytes": nb,
                    "sha256": sha256_file(dest),
                    "status": "downloaded",
                    "elapsed_s": round(dt, 2),
                }
            except Exception as e:
                if attempt == 2:
                    raise
                time.sleep(2 * (attempt + 1))
    except Exception as e:
        print(f"  [FAIL] {gse}/{fn}: {e!r}", flush=True)
        return gse, fn, {"url": url, "status": f"ERR: {e!r}"}
    return gse, fn, {"url": url, "status": "unreachable"}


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


def inspect_file(p: pathlib.Path, fn: str) -> dict[str, Any]:
    if fn == "filelist.txt":
        lines = p.read_text(encoding="utf-8", errors="replace").splitlines()
        return {"format": "filelist", "n_lines": len(lines), "lines": lines[:45], "tail": lines[-5:] if len(lines) > 45 else []}
    if fn.endswith(".xlsx"):
        wb = openpyxl.load_workbook(p, read_only=True, data_only=True)
        sheets = []
        for name in wb.sheetnames:
            ws = wb[name]
            it = ws.iter_rows(values_only=True)
            header = []
            head = []
            genes: set[str] = set()
            nrows = 0
            for idx, row in enumerate(it):
                if idx == 0:
                    header = [str(x).strip() if x is not None else "" for x in row]
                else:
                    nrows += 1
                    if idx <= 3:
                        head.append([str(x)[:35] if x is not None else "" for x in row[:8]])
                    for x in row[:3]:
                        if isinstance(x, str):
                            genes.add(x.strip())
            sheets.append({
                "sheet": name,
                "n_cols": len(header),
                "cols_head": header[:40],
                "n_cols_total": len(header),
                "cols_tail": header[-10:] if len(header) > 40 else [],
                "n_data_rows": nrows,
                "head": head,
                "gene_check": gene_presence(genes),
            })
        wb.close()
        return {"format": "xlsx", "n_sheets": len(sheets), "sheets": sheets}
    if fn.endswith(".tar"):
        members = []
        preview = {}
        with tarfile.open(p, "r:*") as tf:
            all_m = tf.getmembers()
            for m in all_m[:60]:
                members.append({"name": m.name, "size": m.size})
            for m in all_m:
                if m.isfile() and m.size > 0 and m.name.endswith((".txt", ".tsv", ".csv", ".gz", ".counts", ".tab")):
                    fobj = tf.extractfile(m)
                    if fobj is None:
                        continue
                    raw = fobj.read()
                    txt = gzip.decompress(raw).decode("utf-8", errors="replace") if m.name.endswith(".gz") else raw.decode("utf-8", errors="replace")
                    lines = txt.splitlines()
                    genes = set()
                    for ln in lines[1:]:
                        toks = re.split(r"[\t,]", ln, maxsplit=2)
                        for t in toks[:2]:
                            t2 = t.strip().strip('"')
                            if t2 and not re.match(r"^-?\d+(\.\d+)?$", t2):
                                genes.add(t2)
                    preview = {
                        "member": m.name,
                        "n_lines": len(lines),
                        "head_lines": [ln[:200] for ln in lines[:5]],
                        "gene_check": gene_presence(genes),
                    }
                    break
        return {"format": "tar", "n_members": len(all_m), "members_head": members[:35], "first_member_preview": preview}
    if fn.endswith(("barcodes.tsv.gz", "features.tsv.gz")):
        with gzip.open(p, "rt", encoding="utf-8", errors="replace") as f:
            lines = [ln.strip() for ln in f if ln.strip()]
        if "barcodes" in fn:
            sufs = sorted({bc.split("-")[-1] for bc in lines if "-" in bc})
            return {"format": "barcodes", "n_barcodes": len(lines), "head": lines[:5], "tail": lines[-5:], "suffixes": sufs[:40]}
        genes = {t for ln in lines for t in ln.split("\t")[:2]}
        return {"format": "features", "n_features": len(lines), "head": [ln.split("\t") for ln in lines[:5]], "gene_check": gene_presence(genes)}
    if fn.endswith((".tsv.gz", ".csv.gz", ".txt.gz")):
        with gzip.open(p, "rt", encoding="utf-8", errors="replace") as f:
            header_line = f.readline().rstrip("\r\n")
            sep = "\t" if header_line.count("\t") >= header_line.count(",") else ","
            header = [c.strip().strip('"') for c in next(csv.reader([header_line], delimiter=sep))]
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
        return {
            "format": f"delimited({repr(sep)})",
            "n_cols": len(header),
            "cols": header if len(header) <= 60 else header[:20] + ["..."] + header[-15:],
            "n_rows": nrows,
            "head_rows": head,
            "gene_check": gene_presence(genes),
        }
    return {"format": "unknown"}


def fetch_pmc_xml_ncbi(label: str, pmcid: str) -> tuple[str, dict[str, Any]]:
    url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id={pmcid}&retmode=xml"
    try:
        r = requests.get(url, headers=HEADERS, timeout=(15, 60))
        if r.status_code != 200:
            return label, {"status": f"HTTP {r.status_code}"}
        txt = r.text
        p = META_DIR / f"{label}.xml"
        p.write_text(txt, encoding="utf-8")
        accs = sorted(set(re.findall(r"\b(?:GSE\d{4,7}|GSM\d{6,8}|PRJNA\d{5,9}|PRJEB\d{4,9}|PXD\d{6}|MSV\d{9}|E-MTAB-\d{3,6}|SRP\d{5,9}|SRR\d{6,9}|10\.5281/zenodo\.\d+|10\.6084/m9\.figshare\.\d+|10\.17632/\w+\.\d+|osf\.io/\w+)\b", txt)))
        suppl_blocks = []
        for m in re.finditer(r"<supplementary-material[^>]*>.*?</supplementary-material>", txt, flags=re.S):
            blk = m.group(0)
            hrefs = re.findall(r'xlink:href="([^"]+)"', blk)
            plain = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", blk)).strip()
            suppl_blocks.append({"hrefs": hrefs, "caption": plain[:320]})
        da_hits = []
        for m in re.finditer(r"(<(?:sec|notes|fn)[^>]*>(?:(?!</(?:sec|notes|fn)>).){0,3000}?(?:Data [Aa]vailability|Availability of [Dd]ata|Data [Dd]eposition|accession|GSE\d+|PXD\d+|PRJNA|supplementary table|source data)(?:(?!</(?:sec|notes|fn)>).){0,3000}?</(?:sec|notes|fn)>)", txt, flags=re.S | re.I):
            plain = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", m.group(1))).strip()
            if len(plain) > 60 and any(k in plain.lower() for k in ["availab", "deposit", "accession", "repository", "gse", "pxd", "srr", "upon request", "source data"]):
                da_hits.append(plain[:1200])
        print(f"  [PMC] {label}: {len(txt.encode('utf-8'))/1e3:.0f} KB, accs={len(accs)}, suppl={len(suppl_blocks)}", flush=True)
        return label, {
            "status": "ok",
            "bytes": len(txt.encode("utf-8")),
            "saved": str(p),
            "accessions": accs[:60],
            "suppl_count": len(suppl_blocks),
            "suppl_blocks": suppl_blocks[:25],
            "da_excerpts": list(dict.fromkeys(da_hits))[:6],
        }
    except Exception as e:
        print(f"  [PMC-ERR] {label}: {e!r}", flush=True)
        return label, {"status": f"ERR: {e!r}"}


def main() -> int:
    t_start = time.time()
    print("[1/3] Downloading / verifying candidate files in parallel ...", flush=True)
    dl_results: dict[str, dict[str, Any]] = {}
    with cf.ThreadPoolExecutor(max_workers=6) as ex:
        futs = [ex.submit(fetch_one_target, item) for item in TARGETS]
        for fut in cf.as_completed(futs):
            gse, fn, res = fut.result()
            dl_results.setdefault(gse, {"files": {}})["files"][fn] = {"download": res}

    print("[2/3] Inspecting schemas/headers/gene presence (local only) ...", flush=True)
    for gse, rec in dl_results.items():
        for fn, finfo in rec["files"].items():
            dl = finfo["download"]
            if dl.get("path"):
                try:
                    finfo["inspection"] = inspect_file(pathlib.Path(dl["path"]), fn)
                except Exception as e:
                    finfo["inspection_error"] = repr(e)

    print("[3/3] Fetching PMC XMLs, GSE312819 parent, and Schoggins/ISG screen refs ...", flush=True)
    pmc_targets = [
        ("PMC13056009_Ashander2026_RPE_VP24", "PMC13056009"),
        ("PMC12136899_GSE267610_MultiProt", "PMC12136899"),
        ("PMC9102229_GSE166877_HOS_DBTRG", "PMC9102229"),
        ("PMC8582528_GSE163949_GBM", "PMC8582528"),
        ("PMC12698023_GSE300073_298600_GutOrg", "PMC12698023"),
        ("PMC10590924_GSE243730_IAV_NS1", "PMC10590924"),
    ]
    pmc_results: dict[str, Any] = {}
    with cf.ThreadPoolExecutor(max_workers=3) as ex:
        for lbl, res in ex.map(lambda x: fetch_pmc_xml_ncbi(*x), pmc_targets):
            pmc_results[lbl] = res

    extra: dict[str, Any] = {}
    try:
        r312 = requests.get("https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE312819&targ=self&form=text&view=brief", headers=HEADERS, timeout=25)
        extra["GSE312819_self_head"] = r312.text[:2500] if r312.status_code == 200 else f"HTTP {r312.status_code}"
    except Exception as e:
        extra["GSE312819_self_head"] = f"ERR: {e!r}"

    isg_queries = {
        "schoggins_2011_2014": 'Schoggins JW[Author] AND (2011[DP] OR 2014[DP]) AND Nature[Journal]',
        "panviral_isg_screens": '("interferon-stimulated gene"[TI] OR "ISG"[TI]) AND (screen[TI] OR screens[TI]) AND (antiviral[TI] OR viral[TI] OR virus[TI] OR pan-viral[TI]) AND (CRISPR[TIAB] OR overexpression[TIAB] OR cDNA[TIAB])',
    }
    for qname, qterm in isg_queries.items():
        try:
            rs = requests.get(f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=pubmed&term={requests.utils.quote(qterm)}&retmax=15&retmode=json&sort=relevance", headers=HEADERS, timeout=25)
            ids = rs.json().get("esearchresult", {}).get("idlist", []) if rs.status_code == 200 else []
            hits = []
            if ids:
                rm = requests.get(f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=pubmed&id={','.join(ids)}&retmode=json", headers=HEADERS, timeout=25)
                res = rm.json().get("result", {}) if rm.status_code == 200 else {}
                for pid in ids:
                    rec = res.get(pid, {})
                    hits.append({
                        "pmid": pid,
                        "pubdate": rec.get("pubdate"),
                        "source": rec.get("source"),
                        "title": rec.get("title"),
                        "articleids": rec.get("articleids"),
                    })
            extra[qname] = hits
        except Exception as e:
            extra[qname] = f"ERR: {e!r}"

    out = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "elapsed_s": round(time.time() - t_start, 2),
        "datasets": dl_results,
        "pmc_xml_ncbi": pmc_results,
        "extra_checks": extra,
    }
    out_p = OUT_DIR / "wp0_2_matrix_inspection.json"
    out_p.write_text(json.dumps(out, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"DONE in {time.time()-t_start:.1f}s -> {out_p}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
