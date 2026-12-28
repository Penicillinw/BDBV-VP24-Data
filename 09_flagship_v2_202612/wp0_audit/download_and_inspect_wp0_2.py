#!/usr/bin/env python3
"""
WP0.2 Stage 2: Matrix download, SHA-256 recording, schema/header/GSM-mapping audit,
and canonical gene-presence check (NO biological outcome or group-contrast stats computed!).

Also checks filelist.txt of multi-GB archives (GSE312754, GSE312753, GSE330155),
reads PMC full-text XML via NCBI E-utilities where Europe PMC returned 500,
inspects supplementary-material descriptions for GSE267610/166877/163949/300073/298600,
and queries PubMed/Europe PMC for Schoggins 2011/2014 & pan-viral ISG screen tables.
"""

from __future__ import annotations

import csv
import gzip
import hashlib
import io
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
DL_DIR.mkdir(parents=True, exist_ok=True)
HEADERS = {"User-Agent": "antagcost-wp0-audit/1.0 (academic reproducible research)"}

# Canonical panel genes (presence/absence check ONLY, no value computation!)
PANEL_DELTA = ["IFNAR1", "IFNAR2", "IFNLR1", "IL10RB", "ISG15", "MX1"]
PANEL_KPNA = ["KPNA1", "KPNA5", "KPNA6"]
PANEL_STAT_FB = ["STAT1", "STAT2", "IRF9", "SOCS1", "USP18"]
PANEL_ISG17 = [
    "ISG15", "MX1", "MX2", "OAS1", "OAS2", "IFIT1", "IFIT2", "IFIT3",
    "BST2", "RSAD2", "USP18", "STAT1", "IRF7", "IFI27", "IFI6", "DDX58", "IFIH1",
]
ALL_CHECK_GENES = sorted(set(PANEL_DELTA + PANEL_KPNA + PANEL_STAT_FB + PANEL_ISG17))

DOWNLOAD_PLAN: dict[str, list[str]] = {
    "GSE267610": [
        "GSE267610_All-TPM.tsv.gz",
        "GSE267610_HEK293_4h-VS-HEK293_mock_allgenes_edgeR_-_HEK293_4h-VS-HEK293_mock_allgenes_edgeR.csv.gz",
        "GSE267610_HEK293_20h-VS-HEK293_mock_allgenes_edgeR_-_HEK293_20h-VS-HEK293_mock_allgenes_edgeR.csv.gz",
    ],
    "GSE166877": [
        "filelist.txt",
        "GSE166877_CPMs_all.tsv.gz",
        "GSE166877_RAW.tar",
    ],
    "GSE163949": [
        "filelist.txt",
        "GSE163949_RAW.tar",
    ],
    "GSE330155": [
        "filelist.txt",
        "GSE330155_scRNA_HAEifn_pseudobulk.xlsx",
    ],
    "GSE300073": [
        "GSE300073_counts.csv.gz",
    ],
    "GSE298600": [
        "GSE298600_counts.csv.gz",
    ],
    "GSE100839": [
        "GSE100839_Read_Counts_Non_Normalized.txt.xlsx",
    ],
    "GSE312754": [
        "filelist.txt",
    ],
    "GSE312753": [
        "filelist.txt",
    ],
    "GSE243730": [
        "GSE243730_raw_counts.txt.gz",
        "GSE243730_barcodes.tsv.gz",
        "GSE243730_features.tsv.gz",
    ],
    # Note: GSE243730_matrix.mtx.gz (94.9 MB) is HEAD-verified in metadata audit and deferred to WP3 download.
    "GSE215433": [
        "filelist.txt",
        "GSE215433_RAW.tar",
    ],
    "GSE249500": [
        "GSE249500_Raw_counts.txt.gz",
    ],
    "GSE213759": [
        "GSE213759_UK-4-5-6-7-8.NY-3.mRNA_counts.final.table.txt.gz",
    ],
}


def geo_bucket(gse: str) -> str:
    n = int(gse[3:])
    return "GSEnnn" if n < 1000 else f"GSE{n // 1000}nnn"


def sha256_file(p: pathlib.Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def download_file(url: str, dest: pathlib.Path) -> dict[str, Any]:
    if dest.exists() and dest.stat().st_size > 0:
        print(f"    [CACHED] {dest.name} ({dest.stat().st_size/1e6:.2f} MB)", flush=True)
        return {
            "path": str(dest),
            "bytes": dest.stat().st_size,
            "sha256": sha256_file(dest),
            "status": "cached",
        }
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_suffix(dest.suffix + ".part")
    if tmp.exists():
        tmp.unlink()
    for attempt in range(3):
        t0 = time.time()
        try:
            with requests.get(url, headers=HEADERS, stream=True, timeout=(15, 30)) as r:
                if r.status_code != 200:
                    print(f"    [HTTP {r.status_code}] {dest.name}", flush=True)
                    return {"url": url, "status": f"HTTP {r.status_code}"}
                nbytes = 0
                with tmp.open("wb") as f:
                    for chunk in r.iter_content(chunk_size=65536):
                        if chunk:
                            f.write(chunk)
                            nbytes += len(chunk)
                            if time.time() - t0 > 180:
                                raise TimeoutError(f"per-file wall cap 180s exceeded at {nbytes} bytes")
            tmp.replace(dest)
            dt = max(time.time() - t0, 1e-3)
            print(f"    [OK] {dest.name} ({nbytes/1e6:.2f} MB in {dt:.1f}s, {nbytes/dt/1e3:.0f} KB/s)", flush=True)
            return {
                "path": str(dest),
                "bytes": dest.stat().st_size,
                "sha256": sha256_file(dest),
                "status": "downloaded",
            }
        except Exception as e:
            print(f"    [RETRY {attempt+1}/3] {dest.name}: {e!r}", flush=True)
            if tmp.exists():
                tmp.unlink()
            if attempt == 2:
                return {"url": url, "status": f"ERR: {e!r}"}
            time.sleep(2 * (attempt + 1))
    return {"url": url, "status": "unreachable"}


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


def inspect_delimited_gz_or_txt(p: pathlib.Path) -> dict[str, Any]:
    opener = (lambda: gzip.open(p, "rt", encoding="utf-8", errors="replace")) if p.suffix == ".gz" else (lambda: p.open("rt", encoding="utf-8", errors="replace"))
    with opener() as f:
        header_line = f.readline().rstrip("\r\n")
        sample_lines = [f.readline().rstrip("\r\n") for _ in range(3)]
        sep = "\t" if header_line.count("\t") >= header_line.count(",") else ","
        header = [c.strip().strip('"') for c in next(csv.reader([header_line], delimiter=sep))]
        genes: set[str] = set()
        row_count = 0
        # Collect first 2 columns tokens for gene-presence check (covers ENSG + symbol columns!)
        gene_candidates: set[str] = set()
        sample_first_vals: list[list[str]] = []
        for sl in sample_lines:
            if sl:
                parts = [c.strip().strip('"') for c in next(csv.reader([sl], delimiter=sep))]
                sample_first_vals.append(parts[:4])
                for tok in parts[:3]:
                    gene_candidates.add(tok)
                row_count += 1
        for line in f:
            if not line.strip():
                continue
            row_count += 1
            parts = line.split(sep, 3)
            for tok in parts[:3]:
                t = tok.strip().strip('"')
                if t and not re.match(r"^-?\d+(\.\d+)?([eE][+-]?\d+)?$", t):
                    gene_candidates.add(t)
    # Remove obvious header/version artifacts? gene_presence handles exact symbol matching
    return {
        "format": f"delimited({repr(sep)})",
        "n_cols": len(header),
        "cols": header[:40] if len(header) <= 40 else header[:20] + ["..."] + header[-10:],
        "all_cols": header if len(header) <= 60 else None,
        "n_rows": row_count,
        "sample_rows_head": sample_first_vals,
        "gene_check": gene_presence(gene_candidates),
    }


def inspect_xlsx(p: pathlib.Path) -> dict[str, Any]:
    wb = openpyxl.load_workbook(p, read_only=True, data_only=True)
    sheets = []
    for name in wb.sheetnames:
        ws = wb[name]
        it = ws.iter_rows(values_only=True)
        header = []
        sample_rows = []
        genes: set[str] = set()
        nrows = 0
        for idx, row in enumerate(it):
            if idx == 0:
                header = [str(x).strip() if x is not None else "" for x in row]
            else:
                nrows += 1
                if idx <= 3:
                    sample_rows.append([str(x)[:30] if x is not None else "" for x in row[:6]])
                for x in row[:3]:
                    if x is not None and isinstance(x, str):
                        genes.add(x.strip())
        sheets.append({
            "sheet": name,
            "n_cols": len(header),
            "cols": header[:40],
            "n_data_rows": nrows,
            "head": sample_rows,
            "gene_check": gene_presence(genes),
        })
    wb.close()
    return {"format": "xlsx", "n_sheets": len(sheets), "sheets": sheets}


def inspect_tar(p: pathlib.Path) -> dict[str, Any]:
    members = []
    sample_preview: dict[str, Any] = {}
    with tarfile.open(p, "r:*") as tf:
        all_m = tf.getmembers()
        for m in all_m[:60]:
            members.append({"name": m.name, "size": m.size})
        # Inspect first non-tiny member inside tar
        for m in all_m:
            if m.isfile() and m.size > 0 and (m.name.endswith((".txt", ".tsv", ".csv", ".gz", ".counts", ".tab"))):
                fobj = tf.extractfile(m)
                if fobj is None:
                    continue
                raw = fobj.read()
                if m.name.endswith(".gz"):
                    txt = gzip.decompress(raw).decode("utf-8", errors="replace")
                else:
                    txt = raw.decode("utf-8", errors="replace")
                lines = txt.splitlines()
                genes = set()
                for ln in lines[1:]:
                    toks = re.split(r"[\t,]", ln, maxsplit=2)
                    for t in toks[:2]:
                        t2 = t.strip().strip('"')
                        if t2 and not re.match(r"^-?\d+(\.\d+)?$", t2):
                            genes.add(t2)
                sample_preview = {
                    "member_inspected": m.name,
                    "n_lines": len(lines),
                    "head_lines": [ln[:180] for ln in lines[:5]],
                    "gene_check": gene_presence(genes),
                }
                break
    return {
        "format": "tar",
        "n_members": len(members) if len(members) < 60 else f">={len(members)}",
        "members_head": members[:30],
        "first_member_preview": sample_preview,
    }


def inspect_mtx_features_barcodes(d: pathlib.Path, gse: str) -> dict[str, Any]:
    bc_p = d / f"{gse}_barcodes.tsv.gz"
    ft_p = d / f"{gse}_features.tsv.gz"
    mx_p = d / f"{gse}_matrix.mtx.gz"
    info: dict[str, Any] = {}
    if bc_p.exists():
        with gzip.open(bc_p, "rt", encoding="utf-8", errors="replace") as f:
            bcs = [ln.strip() for ln in f if ln.strip()]
        info["n_barcodes"] = len(bcs)
        info["barcodes_head"] = bcs[:5]
        info["barcodes_tail"] = bcs[-5:]
        suffixes = sorted({bc.split("-")[-1] for bc in bcs if "-" in bc})
        info["barcode_suffixes"] = suffixes[:40]
    if ft_p.exists():
        genes = set()
        head = []
        n = 0
        with gzip.open(ft_p, "rt", encoding="utf-8", errors="replace") as f:
            for ln in f:
                ln = ln.strip()
                if not ln:
                    continue
                n += 1
                parts = ln.split("\t")
                if n <= 5:
                    head.append(parts)
                for tok in parts[:2]:
                    genes.add(tok)
        info["n_features"] = n
        info["features_head"] = head
        info["gene_check"] = gene_presence(genes)
    if mx_p.exists():
        with gzip.open(mx_p, "rt", encoding="utf-8", errors="replace") as f:
            hdr = []
            for _ in range(5):
                hdr.append(f.readline().strip())
        info["mtx_header"] = hdr
    return info


def fetch_pmc_xml_ncbi(pmcid: str, dest_name: str) -> dict[str, Any]:
    url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id={pmcid}&retmode=xml"
    try:
        r = requests.get(url, headers=HEADERS, timeout=60)
        if r.status_code != 200:
            return {"status": f"HTTP {r.status_code}"}
        txt = r.text
        p = META_DIR / f"{dest_name}.xml"
        p.write_text(txt, encoding="utf-8")
        accs = sorted(set(re.findall(r"\b(?:GSE\d{4,7}|GSM\d{6,8}|PRJNA\d{5,9}|PRJEB\d{4,9}|PXD\d{6}|MSV\d{9}|E-MTAB-\d{3,6}|SRP\d{5,9}|SRR\d{6,9}|10\.5281/zenodo\.\d+|10\.6084/m9\.figshare\.\d+|10\.17632/\w+\.\d+|osf\.io/\w+)\b", txt)))
        # Extract supplementary-material tags with labels/captions/hrefs
        suppl_blocks = []
        for m in re.finditer(r"<supplementary-material[^>]*>.*?</supplementary-material>", txt, flags=re.S):
            blk = m.group(0)
            hrefs = re.findall(r'xlink:href="([^"]+)"', blk)
            plain = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", blk)).strip()
            suppl_blocks.append({"hrefs": hrefs, "caption": plain[:300]})
        # Extract data availability paragraphs
        da_hits = []
        for m in re.finditer(r"(<(?:sec|notes|fn)[^>]*>(?:(?!</(?:sec|notes|fn)>).){0,2500}?(?:Data [Aa]vailability|Availability of [Dd]ata|Data [Dd]eposition|Accession|GEO|PRIDE|MassIVE|zenodo|figshare)(?:(?!</(?:sec|notes|fn)>).){0,2500}?</(?:sec|notes|fn)>)", txt, flags=re.S):
            plain = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", m.group(1))).strip()
            if len(plain) > 60 and any(k in plain.lower() for k in ["availab", "deposit", "accession", "repository", "gse", "pxd", "srr", "upon request", "supplementary"]):
                da_hits.append(plain[:1200])
        return {
            "status": "ok",
            "bytes": len(txt.encode("utf-8")),
            "saved": str(p),
            "accessions": accs[:60],
            "suppl_count": len(suppl_blocks),
            "suppl_blocks": suppl_blocks[:20],
            "da_excerpts": list(dict.fromkeys(da_hits))[:5],
        }
    except Exception as e:
        return {"status": f"ERR: {e!r}"}


def main() -> int:
    report: dict[str, Any] = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "datasets": {},
        "pmc_xml_ncbi": {},
        "extra_checks": {},
    }

    # 1. Download & inspect each GEO dataset's files
    for gse, files in DOWNLOAD_PLAN.items():
        print(f"[DL] {gse}: {len(files)} file(s)", flush=True)
        bucket = geo_bucket(gse)
        gdir = DL_DIR / gse
        gdir.mkdir(parents=True, exist_ok=True)
        rec: dict[str, Any] = {"files": {}}
        for fn in files:
            url = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{bucket}/{gse}/suppl/{fn}"
            dl = download_file(url, gdir / fn)
            info: dict[str, Any] = {"download": dl}
            p = gdir / fn
            if p.exists() and dl.get("status") in ("downloaded", "cached"):
                try:
                    if fn == "filelist.txt":
                        lines = p.read_text(encoding="utf-8", errors="replace").splitlines()
                        info["inspection"] = {"n_lines": len(lines), "lines": lines[:40], "tail": lines[-5:] if len(lines) > 40 else []}
                    elif fn.endswith(".xlsx"):
                        info["inspection"] = inspect_xlsx(p)
                    elif fn.endswith(".tar"):
                        info["inspection"] = inspect_tar(p)
                    elif fn.endswith((".tsv.gz", ".csv.gz", ".txt.gz")) and "barcodes" not in fn and "features" not in fn:
                        info["inspection"] = inspect_delimited_gz_or_txt(p)
                except Exception as e:
                    info["inspection_error"] = repr(e)
            rec["files"][fn] = info
        if gse == "GSE243730":
            rec["mtx_bundle"] = inspect_mtx_features_barcodes(gdir, gse)
        report["datasets"][gse] = rec

    # 2. Check PMC XMLs via NCBI E-utilities for key papers
    pmc_targets = {
        "PMC13056009_Ashander2026_RPE_VP24": "PMC13056009",
        "PMC12136899_GSE267610_MultiProt": "PMC12136899",
        "PMC9102229_GSE166877_HOS_DBTRG": "PMC9102229",
        "PMC8582528_GSE163949_GBM": "PMC8582528",
        "PMC12698023_GSE300073_298600_GutOrg": "PMC12698023",
        "PMC10590924_GSE243730_IAV_NS1": "PMC10590924",
    }
    for label, pmcid in pmc_targets.items():
        print(f"[PMC-NCBI] {label} ({pmcid})", flush=True)
        report["pmc_xml_ncbi"][label] = fetch_pmc_xml_ncbi(pmcid, label)
        time.sleep(0.5)

    # 3. Extra check: GSE312819 parent series + GSE213759 sample breakdown + Schoggins 2011/2014 + pan-viral ISG screens
    print("[EXTRA] GSE312819 parent + Schoggins/ISG PubMed search", flush=True)
    r_312 = requests.get(
        "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE312819&targ=self&form=text&view=brief",
        headers=HEADERS, timeout=30
    )
    report["extra_checks"]["GSE312819_self_head"] = r_312.text[:2500] if r_312.status_code == 200 else f"HTTP {r_312.status_code}"

    # Check Schoggins 2011 / 2014 / pan-viral ISG screens via NCBI PubMed esearch+esummary
    isg_queries = {
        "schoggins_2011_2014": 'Schoggins JW[Author] AND (2011[DP] OR 2014[DP] OR 2019[DP]) AND Nature[Journal]',
        "panviral_isg_screens": '("interferon-stimulated gene"[TI] OR "ISG"[TI]) AND (screen[TI] OR screens[TI]) AND (antiviral[TI] OR viral[TI] OR virus[TI] OR pan-viral[TI]) AND (CRISPR[TIAB] OR overexpression[TIAB] OR cDNA[TIAB])',
    }
    for qname, qterm in isg_queries.items():
        rs = requests.get(
            f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=pubmed&term={requests.utils.quote(qterm)}&retmax=15&retmode=json&sort=relevance",
            headers=HEADERS, timeout=30
        )
        ids = rs.json().get("esearchresult", {}).get("idlist", []) if rs.status_code == 200 else []
        hits = []
        if ids:
            rm = requests.get(
                f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=pubmed&id={','.join(ids)}&retmode=json",
                headers=HEADERS, timeout=30
            )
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
        report["extra_checks"][qname] = hits
        time.sleep(0.4)

    out_p = OUT_DIR / "wp0_2_matrix_inspection.json"
    out_p.write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"DONE. Wrote {out_p}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
