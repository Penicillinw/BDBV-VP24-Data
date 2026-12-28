#!/usr/bin/env python3
"""
WP3.1 step 1: polite TLS-verified downloader for remaining L1 assets:
  - GSE163949_RAW.tar (~5.98 MB, 24 GSM count files)
  - PMC12136899 (GSE267610 / PXD052223) supplementary Excel files (mmc7-mmc12)
  - PMC9102229 (GSE166877 / PXD022868) supplementary zip (s001.zip)
Also checks if wp0_audit/metadata_raw has exact PMC XML links (zero guessing!).
"""
from __future__ import annotations

import hashlib
import json
import pathlib
import re
import tarfile
import time
import xml.etree.ElementTree as ET
from datetime import datetime, timezone

import requests

ROOT = pathlib.Path(r"<WORKSPACE>")
WP0_DL = ROOT / "analysis/flagship_v2_20261219/wp0_audit/downloads"
WP0_META = ROOT / "analysis/flagship_v2_20261219/wp0_audit/metadata_raw"
OUT = ROOT / "analysis/flagship_v2_20261219/wp3_multivirus_validation/layer1_ifn_multiomics"
DL = OUT / "downloads"
DL.mkdir(parents=True, exist_ok=True)


def sha256(p: pathlib.Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def fetch_url(url: str, dest: pathlib.Path, max_retries: int = 6) -> dict:
    if dest.exists() and dest.stat().st_size > 0:
        return {"url": url, "path": str(dest), "bytes": int(dest.stat().st_size), "sha256": sha256(dest), "status": "cached"}
    sess = requests.Session()
    for att in range(1, max_retries + 1):
        try:
            r = sess.get(url, timeout=45, verify=True, headers={"User-Agent": "antagcost-research/1.0"})
            if r.status_code == 200 and len(r.content) > 0:
                dest.write_bytes(r.content)
                return {"url": url, "path": str(dest), "bytes": len(r.content), "sha256": sha256(dest), "status": "downloaded", "attempts": att}
            raise RuntimeError(f"HTTP {r.status_code} ({len(r.content)} B)")
        except Exception as e:
            print(f"  [retry {att}/{max_retries}] {dest.name}: {type(e).__name__}: {e}", flush=True)
            time.sleep(2 * att)
    return {"url": url, "path": str(dest), "status": "failed"}


def find_pmc_suppl_links(pmc_id: str) -> list[str]:
    # Check local cached PMC XML first
    hits = []
    for p in list(WP0_META.rglob(f"*{pmc_id}*")) + list((ROOT / "analysis/flagship_v2_20261219/wp0_audit").rglob(f"*{pmc_id}*")):
        if p.is_file() and p.suffix.lower() in (".xml", ".txt", ".json"):
            txt = p.read_text(encoding="utf-8", errors="ignore")
            for m in re.findall(r'xlink:href="([^"]+\.(?:xlsx|xls|csv|tsv|zip))"', txt, re.I):
                if m not in hits:
                    hits.append(m)
    # Fallback: query Europe PMC / NCBI PMC oai/xml API for exact hrefs
    if not hits:
        try:
            r = requests.get(f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id={pmc_id}&retmode=xml", timeout=30, verify=True)
            if r.status_code == 200:
                (DL / f"{pmc_id}.xml").write_bytes(r.content)
                for m in re.findall(r'xlink:href="([^"]+\.(?:xlsx|xls|csv|tsv|zip))"', r.text, re.I):
                    if m not in hits:
                        hits.append(m)
        except Exception as e:
            print(f"  [warn] PMC fetch {pmc_id}: {e}", flush=True)
    return hits


def main() -> int:
    manifest = {"generated_utc": datetime.now(timezone.utc).isoformat(), "items": {}}

    # 1. GSE163949_RAW.tar
    print("=== 1. GSE163949_RAW.tar ===", flush=True)
    tar_dest = DL / "GSE163949_RAW.tar"
    tar_url = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE163nnn/GSE163949/suppl/GSE163949_RAW.tar"
    res = fetch_url(tar_url, tar_dest)
    manifest["items"]["GSE163949_RAW.tar"] = res
    if tar_dest.exists() and tar_dest.stat().st_size > 100000:
        ex_dir = DL / "GSE163949_counts"
        ex_dir.mkdir(exist_ok=True)
        with tarfile.open(tar_dest, "r") as tf:
            tf.extractall(ex_dir)
        n_gz = len(list(ex_dir.glob("*.counts.txt.gz")))
        print(f"  Extracted {n_gz} count files", flush=True)
        manifest["items"]["GSE163949_extracted_count_files"] = n_gz

    # 2. PMC12136899 (GSE267610 / PXD052223 proteomics supplements)
    print("=== 2. PMC12136899 supplements ===", flush=True)
    suppl_267 = find_pmc_suppl_links("PMC12136899")
    print("  Found hrefs:", suppl_267, flush=True)
    manifest["items"]["PMC12136899_hrefs"] = suppl_267
    manifest["items"]["PMC12136899_files"] = []
    for href in suppl_267:
        # Try Europe PMC / PMC OA bin URL
        fn = href.split("/")[-1]
        if any(fn.lower().endswith(ext) for ext in (".xlsx", ".xls", ".csv", ".tsv")):
            u = href if href.startswith("http") else f"https://pmc.ncbi.nlm.nih.gov/articles/instance/12136899/bin/{fn}"
            r = fetch_url(u, DL / f"PMC12136899_{fn}", max_retries=3)
            if r["status"] == "failed":
                u2 = f"https://europepmc.org/articles/PMC12136899/bin/{fn}"
                r = fetch_url(u2, DL / f"PMC12136899_{fn}", max_retries=2)
            manifest["items"]["PMC12136899_files"].append(r)
            print(f"  {fn}: {r['status']} ({r.get('bytes', 0)} B)", flush=True)

    # 3. PMC9102229 (GSE166877 / PXD022868)
    print("=== 3. PMC9102229 supplements ===", flush=True)
    suppl_166 = find_pmc_suppl_links("PMC9102229")
    print("  Found hrefs:", suppl_166, flush=True)
    manifest["items"]["PMC9102229_hrefs"] = suppl_166
    manifest["items"]["PMC9102229_files"] = []
    for href in suppl_166[:4]:
        fn = href.split("/")[-1]
        u = href if href.startswith("http") else f"https://pmc.ncbi.nlm.nih.gov/articles/instance/9102229/bin/{fn}"
        r = fetch_url(u, DL / f"PMC9102229_{fn}", max_retries=3)
        if r["status"] == "failed":
            u2 = f"https://europepmc.org/articles/PMC9102229/bin/{fn}"
            r = fetch_url(u2, DL / f"PMC9102229_{fn}", max_retries=2)
        manifest["items"]["PMC9102229_files"].append(r)
        print(f"  {fn}: {r['status']} ({r.get('bytes', 0)} B)", flush=True)

    (OUT / "wp3_1_download_manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    print("Saved wp3_1_download_manifest.json", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
