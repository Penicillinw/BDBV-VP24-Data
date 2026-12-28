#!/usr/bin/env python3
"""Download 36 GSE312754 + 46 GSE312753 individual Salmon quant.sf.gz files from NCBI GEO FTP (skipping 17.3 GB RAW.tar)."""
from __future__ import annotations

import hashlib
import json
import pathlib
import ssl
import time
import urllib.request
from datetime import datetime, timezone

ROOT = pathlib.Path(r"<WORKSPACE>")
WP0_DL = ROOT / "analysis/flagship_v2_20261219/wp0_audit/downloads"
OUT = pathlib.Path(__file__).resolve().parent / "downloads"
MANIFEST = pathlib.Path(__file__).resolve().parent / "wp3_2_download_manifest.json"
CTX = ssl.create_default_context()
HDR = {"User-Agent": "AntigravityResearch/1.0"}


def gsm_suppl_url(gsm: str, filename: str) -> str:
    prefix = gsm[:-3] + "nnn"
    return f"https://ftp.ncbi.nlm.nih.gov/geo/samples/{prefix}/{gsm}/suppl/{filename}"


def download_one(url: str, dest: pathlib.Path, expected_size: int) -> dict:
    if dest.exists() and dest.stat().st_size == expected_size:
        h = hashlib.sha256(dest.read_bytes()).hexdigest()
        return {"url": url, "path": str(dest), "bytes": expected_size, "sha256": h, "status": "cached"}
    last_err = ""
    for attempt in range(4):
        try:
            tmp = dest.with_suffix(dest.suffix + ".part")
            have = tmp.stat().st_size if tmp.exists() else 0
            headers = dict(HDR)
            if have > 0 and have < expected_size:
                headers["Range"] = f"bytes={have}-"
            req = urllib.request.Request(url, headers=headers)
            with urllib.request.urlopen(req, timeout=60, context=CTX) as r:
                mode = "ab" if (have > 0 and r.status == 206) else "wb"
                if mode == "wb":
                    have = 0
                with tmp.open(mode) as f:
                    while True:
                        chunk = r.read(256 * 1024)
                        if not chunk:
                            break
                        f.write(chunk)
                        have += len(chunk)
            if tmp.stat().st_size == expected_size:
                tmp.replace(dest)
                h = hashlib.sha256(dest.read_bytes()).hexdigest()
                return {"url": url, "path": str(dest), "bytes": expected_size, "sha256": h, "status": "downloaded", "attempts": attempt + 1}
            last_err = f"size mismatch {tmp.stat().st_size} != {expected_size}"
        except Exception as e:
            last_err = str(e)
            time.sleep(2 * (attempt + 1))
    return {"url": url, "status": "failed", "expected_size": expected_size, "error": last_err}


def main() -> int:
    manifest = {"generated_utc": datetime.now(timezone.utc).isoformat(), "series": {}}
    for acc in ["GSE312754", "GSE312753"]:
        fl = (WP0_DL / acc / "filelist.txt").read_text(encoding="utf-8")
        sdir = OUT / acc
        sdir.mkdir(parents=True, exist_ok=True)
        items = []
        for line in fl.splitlines():
            parts = line.split("\t")
            if len(parts) >= 4 and parts[0] == "File" and parts[1].endswith("_quant.sf.gz"):
                fn = parts[1]
                sz = int(parts[3])
                gsm = fn.split("_", 1)[0]
                url = gsm_suppl_url(gsm, fn)
                items.append((gsm, fn, sz, url))
        print(f"=== {acc}: {len(items)} quant.sf.gz files ({sum(x[2] for x in items)/1e6:.2f} MB) ===", flush=True)
        rows = []
        n_ok = 0
        for idx, (gsm, fn, sz, url) in enumerate(items, 1):
            r = download_one(url, sdir / fn, sz)
            r["gsm"] = gsm
            r["filename"] = fn
            rows.append(r)
            if r["status"] in ("downloaded", "cached"):
                n_ok += 1
            if idx % 10 == 0 or idx == len(items) or r["status"] == "failed":
                print(f"  [{idx}/{len(items)}] {fn}: {r['status']} (ok={n_ok})", flush=True)
        manifest["series"][acc] = {"n_expected": len(items), "n_ok": n_ok, "files": rows}
    MANIFEST.write_text(json.dumps(manifest, ensure_ascii=False, indent=2), encoding="utf-8")
    print("SAVED", MANIFEST, flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
