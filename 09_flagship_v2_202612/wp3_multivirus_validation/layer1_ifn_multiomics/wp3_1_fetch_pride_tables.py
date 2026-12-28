#!/usr/bin/env python3
"""Fetch processed proteomics summary tables (non-raw) from PRIDE via ProteomeXchange official XML."""
from __future__ import annotations

import hashlib
import json
import pathlib
import re
import ssl
import time
import urllib.request
from datetime import datetime, timezone

OUT = pathlib.Path(__file__).resolve().parent / "downloads" / "pride"
OUT.mkdir(parents=True, exist_ok=True)
MANIFEST = pathlib.Path(__file__).resolve().parent / "wp3_1_pride_manifest.json"
CTX = ssl.create_default_context()
HDR = {"User-Agent": "AntigravityResearch/1.0"}
PXDS = ["PXD052223", "PXD022868", "PXD022836", "PXD022906"]
RAW_EXTS = (".raw", ".raw.zip", ".wiff", ".wiff.scan", ".d.zip", ".mzml", ".mzxml", ".mgf", ".raw.gz", ".mzml.gz", ".msf")


def fetch_bytes(url: str, timeout: int = 30, retries: int = 3) -> bytes:
    last_err = None
    for i in range(retries):
        try:
            req = urllib.request.Request(url, headers=HDR)
            with urllib.request.urlopen(req, timeout=timeout, context=CTX) as r:
                return r.read()
        except Exception as e:
            last_err = e
            time.sleep(2 * (i + 1))
    raise last_err


def download_file(url: str, dest: pathlib.Path, max_bytes: int = 50 * 1024 * 1024) -> dict:
    https_url = url.replace("ftp://ftp.pride.ebi.ac.uk/", "https://ftp.pride.ebi.ac.uk/")
    try:
        req = urllib.request.Request(https_url, headers=HDR, method="HEAD")
        with urllib.request.urlopen(req, timeout=20, context=CTX) as r:
            cl = int(r.headers.get("Content-Length", "0") or 0)
    except Exception:
        cl = 0
    if cl > max_bytes:
        return {"url": https_url, "status": "skipped_too_large", "content_length": cl}
    for i in range(3):
        try:
            req = urllib.request.Request(https_url, headers=HDR)
            with urllib.request.urlopen(req, timeout=60, context=CTX) as r:
                total = 0
                h = hashlib.sha256()
                tmp = dest.with_suffix(dest.suffix + ".part")
                with tmp.open("wb") as f:
                    while True:
                        chunk = r.read(256 * 1024)
                        if not chunk:
                            break
                        total += len(chunk)
                        if total > max_bytes:
                            raise RuntimeError(f"exceeded max_bytes={max_bytes}")
                        f.write(chunk)
                        h.update(chunk)
                tmp.replace(dest)
                return {"url": https_url, "path": str(dest), "bytes": total, "sha256": h.hexdigest(), "status": "downloaded"}
        except Exception as e:
            err = str(e)
            time.sleep(2 * (i + 1))
    return {"url": https_url, "status": "failed", "error": err}


def main() -> int:
    manifest = {"generated_utc": datetime.now(timezone.utc).isoformat(), "projects": {}}
    for pxd in PXDS:
        print(f"=== {pxd} ===", flush=True)
        px_url = f"https://proteomecentral.proteomexchange.org/cgi/GetDataset?ID={pxd}&outputMode=XML"
        try:
            xml = fetch_bytes(px_url, timeout=30).decode("utf-8", "replace")
        except Exception as e:
            print(f"  XML fetch ERR: {e}", flush=True)
            manifest["projects"][pxd] = {"status": "xml_failed", "error": str(e)}
            continue
        (OUT / f"{pxd}.xml").write_text(xml, encoding="utf-8")
        links = sorted(set(re.findall(r"ftp://ftp\.pride\.ebi\.ac\.uk/[^\s\"<>]+", xml)))
        non_raw = []
        for l in links:
            ll = l.lower()
            if ll.endswith("/") or ll.endswith(f"/{pxd.lower()}"):
                continue
            if ll.endswith(RAW_EXTS):
                continue
            non_raw.append(l)
        print(f"  total_links={len(links)}, non_raw={len(non_raw)}", flush=True)
        for l in non_raw:
            print(f"    {l.rsplit('/', 1)[-1]}", flush=True)
        pdir = OUT / pxd
        pdir.mkdir(exist_ok=True)
        dl_res = []
        for l in non_raw:
            fn = l.rsplit("/", 1)[-1]
            # Download summary/result tables (skip huge zips > 50MB and redundant per-run brute-force PSM/identipy files)
            if any(fn.lower().endswith(ext) for ext in (".txt", ".tsv", ".csv", ".xlsx", ".xls", ".zip", ".gz", ".pdf", ".xml")):
                is_per_run_identipy = ("_identipy_" in fn.lower()) or fn.lower().endswith(("_psms.tsv", "_psms_full.tsv", "_peptides.tsv", ".features.tsv"))
                if (not is_per_run_identipy) and (fn.lower() == "checksum.txt" or any(k in fn.lower() for k in ("diffacto", "protein", "summary", "description", "report", "table", "result", "quant", "output", "mqpar", "ifn", "hos", "dbtrg", "gbm", "hek", "sdrf"))):
                    dest = pdir / fn
                    if dest.exists() and dest.stat().st_size > 0:
                        h = hashlib.sha256(dest.read_bytes()).hexdigest()
                        dl_res.append({"url": l.replace("ftp://", "https://"), "path": str(dest), "bytes": dest.stat().st_size, "sha256": h, "status": "cached"})
                    else:
                        r = download_file(l, dest)
                        print(f"    -> {fn}: {r['status']} {r.get('bytes', r.get('content_length', ''))}", flush=True)
                        dl_res.append(r)
        manifest["projects"][pxd] = {
            "total_links": len(links),
            "non_raw_files": [l.rsplit("/", 1)[-1] for l in non_raw],
            "downloads": dl_res,
        }
    MANIFEST.write_text(json.dumps(manifest, ensure_ascii=False, indent=2), encoding="utf-8")
    print("SAVED", MANIFEST, flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
