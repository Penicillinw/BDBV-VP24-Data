#!/usr/bin/env python3
"""Download GSE243730_matrix.mtx.gz (95 MB) and GSE213759 mRNA_counts.final.table.txt.gz (9.8 MB) from NCBI GEO FTP."""
from __future__ import annotations

import hashlib
import json
import pathlib
import ssl
import time
import urllib.request
from datetime import datetime, timezone

OUT = pathlib.Path(__file__).resolve().parent / "downloads"
OUT.mkdir(parents=True, exist_ok=True)
MANIFEST = pathlib.Path(__file__).resolve().parent / "wp3_3_download_manifest.json"
CTX = ssl.create_default_context()
HDR = {"User-Agent": "AntigravityResearch/1.0"}

FILES = [
    ("GSE243730_matrix.mtx.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE243nnn/GSE243730/suppl/GSE243730_matrix.mtx.gz"),
    ("GSE213759_UK-4-5-6-7-8.NY-3.mRNA_counts.final.table.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE213nnn/GSE213759/suppl/GSE213759_UK-4-5-6-7-8.NY-3.mRNA_counts.final.table.txt.gz"),
]


def download_resumable(url: str, dest: pathlib.Path) -> dict:
    # HEAD for expected size
    exp = 0
    try:
        req = urllib.request.Request(url, headers=HDR, method="HEAD")
        with urllib.request.urlopen(req, timeout=20, context=CTX) as r:
            exp = int(r.headers.get("Content-Length", "0") or 0)
    except Exception:
        pass
    if dest.exists() and dest.stat().st_size > 0 and (exp == 0 or dest.stat().st_size == exp):
        h = hashlib.sha256(dest.read_bytes()).hexdigest()
        return {"url": url, "path": str(dest), "bytes": dest.stat().st_size, "sha256": h, "status": "cached"}
    last_err = ""
    for attempt in range(5):
        try:
            tmp = dest.with_suffix(dest.suffix + ".part")
            have = tmp.stat().st_size if tmp.exists() else 0
            headers = dict(HDR)
            if have > 0 and (exp == 0 or have < exp):
                headers["Range"] = f"bytes={have}-"
            req = urllib.request.Request(url, headers=headers)
            with urllib.request.urlopen(req, timeout=90, context=CTX) as r:
                mode = "ab" if (have > 0 and r.status == 206) else "wb"
                if mode == "wb":
                    have = 0
                with tmp.open(mode) as f:
                    while True:
                        chunk = r.read(1024 * 1024)
                        if not chunk:
                            break
                        f.write(chunk)
                        have += len(chunk)
            if exp == 0 or tmp.stat().st_size == exp:
                tmp.replace(dest)
                h = hashlib.sha256(dest.read_bytes()).hexdigest()
                return {"url": url, "path": str(dest), "bytes": dest.stat().st_size, "sha256": h, "status": "downloaded", "attempts": attempt + 1}
            last_err = f"size mismatch {tmp.stat().st_size} != {exp}"
        except Exception as e:
            last_err = str(e)
            time.sleep(3 * (attempt + 1))
    return {"url": url, "status": "failed", "expected_size": exp, "error": last_err}


def main() -> int:
    res = {}
    for fn, url in FILES:
        print(f"Downloading {fn}...", flush=True)
        r = download_resumable(url, OUT / fn)
        print(f"  -> {r['status']} {r.get('bytes', '')} {r.get('error', '')}", flush=True)
        res[fn] = r
    MANIFEST.write_text(json.dumps({"generated_utc": datetime.now(timezone.utc).isoformat(), "files": res}, ensure_ascii=False, indent=2), encoding="utf-8")
    print("SAVED", MANIFEST, flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
