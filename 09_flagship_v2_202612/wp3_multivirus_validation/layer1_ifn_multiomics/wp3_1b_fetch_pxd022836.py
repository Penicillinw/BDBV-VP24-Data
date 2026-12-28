#!/usr/bin/env python3
"""Fetch PXD022836 protein TSV file list from PRIDE FTP/HTTPS directory and download missing H3-matched files."""
from __future__ import annotations

import json
import re
import urllib.request
from pathlib import Path

HERE = Path("analysis/flagship_v2_20261219/wp3_multivirus_validation/layer1_ifn_multiomics")
DL_DIR = HERE / "downloads" / "pride" / "PXD022836"
DL_DIR.mkdir(parents=True, exist_ok=True)


def main() -> int:
    # Find FTP base URL from first file record
    f1 = json.loads(
        urllib.request.urlopen(
            "https://www.ebi.ac.uk/pride/ws/archive/v2/projects/PXD022836/files?pageSize=1",
            timeout=25,
        ).read().decode()
    )
    locs = [x.get("value", "") for x in f1[0].get("publicFileLocations", [])]
    base = None
    for l in locs:
        if "PXD022836" in l and ("ftp://" in l or "https://" in l):
            b = l.rsplit("/", 1)[0] + "/"
            base = "https://" + b[6:] if b.startswith("ftp://") else b
            break
    print("FTP HTTPS base:", base, flush=True)
    if not base:
        return 1

    html = urllib.request.urlopen(base, timeout=30).read().decode("utf-8", errors="replace")
    fns = sorted(set(re.findall(r'href="([^"]+_proteins\.tsv)"', html)))
    print(f"Found {len(fns)} *_proteins.tsv files in directory", flush=True)
    (HERE / "pxd022836_ftp_proteins_list.txt").write_text("\n".join(fns) + "\n", encoding="utf-8")

    # Download any missing H3-matched lines (3821, 4114, 4446/4466, 5522) and also note 5410/5222/6062/6138
    targets = [fn for fn in fns if any(k in fn for k in ("_3821", "_4114", "_4446", "_4466", "_5522"))]
    print(f"H3-matched target *_proteins.tsv files: {len(targets)}", flush=True)
    dl_ok = 0
    for fn in targets:
        dest = DL_DIR / fn
        if dest.exists() and dest.stat().st_size > 10000:
            dl_ok += 1
            continue
        url = base + fn
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "Antagcost/2.0"}), timeout=45) as r:
                data = r.read()
            if data[:1] == b"<":
                print(f"  BLOCKED HTML {fn}", flush=True)
                continue
            dest.write_bytes(data)
            dl_ok += 1
            print(f"  DL {fn} ({len(data)/1024:.0f} KB)", flush=True)
        except Exception as e:
            print(f"  ERR {fn}: {e}", flush=True)
    print(f"Done: {dl_ok}/{len(targets)} H3-matched *_proteins.tsv ready locally.", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
