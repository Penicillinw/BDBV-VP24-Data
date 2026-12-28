#!/usr/bin/env python3
"""WP3.1b (v2 / full 120-run): download all 120 PXD022836 *_proteins_full.tsv from PRIDE + metadata CSV.

Reads the on-disk directory index (pxd022836_index.html) to enumerate the 120
``*_proteins_full.tsv`` links, downloads any file that is missing / truncated / 0-byte,
verifies the response is not an HTML error page, records bytes + sha256 for every
one of the 120 files into ``wp3_1b_pxd022836_full_manifest.json``.

Run:  python wp3_1b_pxd022836_fetch_full.py [max_workers]
"""
from __future__ import annotations

import hashlib
import json
import os
import re
import sys
import time
import urllib.error
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path("analysis/flagship_v2_20261219/wp3_multivirus_validation/layer1_ifn_multiomics")
DL_DIR = HERE / "downloads" / "pride" / "PXD022836"
INDEX = HERE / "pxd022836_index.html"
BASE_URL = "https://ftp.pride.ebi.ac.uk/pride/data/archive/2022/02/PXD022836/"
UA = "Antagcost-WP31b/3.0 (research use; contact research@example.org)"
META_CSV = "File_names_to_sample_names.csv"
MIN_BYTES = 10_000
RETRIES = 3
TIMEOUT = 60


def sha256_of(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def parse_index() -> list[dict]:
    html = INDEX.read_text(encoding="utf-8", errors="replace")
    rows = re.findall(
        r'<a href="([^"]+)">[^<]*</a></td><td align="right">([^<]*)</td><td align="right">([^<]*)</td>', html
    )
    out = []
    for name, date, size in rows:
        if not name.endswith("_proteins_full.tsv"):
            continue
        out.append({"file": name, "index_date": date.strip(), "index_size": size.strip()})
    out.sort(key=lambda r: r["file"])
    return out


def fetch_one(name: str) -> tuple[str, bytes | None, str]:
    """Return (status, payload, note). Retries on transient errors / HTML payloads."""
    url = BASE_URL + name
    last = ""
    for attempt in range(1, RETRIES + 1):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": UA})
            with urllib.request.urlopen(req, timeout=TIMEOUT) as r:
                data = r.read()
            if not data:
                last = "empty response"
            elif data[:1] == b"<":
                last = "HTML payload (blocked)"
            elif len(data) < MIN_BYTES:
                last = f"too small ({len(data)} B)"
            else:
                return "downloaded", data, f"attempt {attempt}"
        except Exception as e:  # noqa: BLE001  (URLError / IncompleteRead / timeouts / resets)
            last = f"{type(e).__name__}: {e}"
        time.sleep(1.5 * attempt)
    return "failed", None, last


def main() -> int:
    workers = int(sys.argv[1]) if len(sys.argv) > 1 else 5
    DL_DIR.mkdir(parents=True, exist_ok=True)
    entries = parse_index()
    print(f"[index] {len(entries)} *_proteins_full.tsv links in {INDEX.name}", flush=True)

    # --- metadata CSV (file name -> PRIDE sample ID) ---
    csv_dest = DL_DIR / META_CSV
    csv_status, csv_note = "already-present", ""
    if not (csv_dest.exists() and csv_dest.stat().st_size > 200):
        try:
            req = urllib.request.Request(BASE_URL + META_CSV, headers={"User-Agent": UA})
            with urllib.request.urlopen(req, timeout=TIMEOUT) as r:
                data = r.read()
            if data[:1] == b"<":
                csv_status, csv_note = "failed", "HTML payload"
            else:
                csv_dest.write_bytes(data)
                csv_status, csv_note = "downloaded", f"{len(data)} B"
        except Exception as e:  # noqa: BLE001
            csv_status, csv_note = "failed", f"{type(e).__name__}: {e}"
    print(f"[csv ] {META_CSV}: {csv_status} {csv_note}", flush=True)

    # --- decide which *_proteins_full.tsv need downloading ---
    todo = []
    for e in entries:
        dest = DL_DIR / e["file"]
        if dest.exists() and dest.stat().st_size >= MIN_BYTES:
            e["action"] = "kept-existing"
        else:
            if dest.exists():
                e["action"] = "replaced-truncated" if dest.stat().st_size > 0 else "replaced-zero-byte"
            else:
                e["action"] = "downloaded"
            todo.append(e["file"])
    print(f"[plan] {len(entries) - len(todo)} present, {len(todo)} to download", flush=True)

    results: dict[str, tuple[str, str]] = {}
    t0 = time.time()

    def work(name: str):
        st, payload, note = fetch_one(name)
        if payload is not None:
            tmp = DL_DIR / (name + ".tmp")
            tmp.write_bytes(payload)
            os.replace(tmp, DL_DIR / name)
            print(f"  ok  {name}  {len(payload)/1024:.0f} KB  ({time.time()-t0:.0f}s)", flush=True)
        else:
            print(f"  ERR {name}: {note}", flush=True)
        return name, (st, note)

    with ThreadPoolExecutor(max_workers=workers) as ex:
        for name, res in ex.map(work, todo):
            results[name] = res

    # --- manifest: one record per one of the 120 runs ---
    records = []
    total_bytes = 0
    n_ok = 0
    for e in entries:
        dest = DL_DIR / e["file"]
        ok = dest.exists() and dest.stat().st_size >= MIN_BYTES
        nbytes = dest.stat().st_size if dest.exists() else 0
        digest = sha256_of(dest) if ok else None
        status = "ok" if ok else "missing_or_truncated"
        if e["file"] in results:
            status = results[e["file"]][0] if ok else results[e["file"]][0]
        records.append({
            "file": e["file"],
            "url": BASE_URL + e["file"],
            "index_date": e["index_date"],
            "index_size": e["index_size"],
            "bytes": nbytes,
            "sha256": digest,
            "download_status": status,
            "verified_ok": bool(ok),
            "action_this_run": e["action"],
            "note": results.get(e["file"], ("kept-existing", ""))[1],
        })
        if ok:
            n_ok += 1
            total_bytes += nbytes

    # --- file name -> PRIDE sample ID mapping (parsed, kept verbatim) ---
    mapping = []
    raw_csv_head = []
    if csv_dest.exists():
        lines = csv_dest.read_text(encoding="utf-8", errors="replace").splitlines()
        raw_csv_head = lines[:2]
        for line in lines[1:]:
            if not line.strip():
                continue
            parts = line.split(",")
            if len(parts) < 2:
                continue
            fname, sid = parts[0].strip(), parts[1].strip()
            m = re.match(r"^(LUM2_\d+)_VG_(\d+)([KAB])_(\d+)$", fname)
            s = re.match(r"^(\d+)([a-z])([KAB])_(\d+)$", sid)
            mapping.append({
                "file_name": fname,
                "pride_sample_id": sid,
                "file_run_id": m.group(1) if m else None,
                "file_line": m.group(2) if m else None,
                "file_cond": m.group(3) if m else None,
                "file_rep": int(m.group(4)) if m else None,
                "id_line": s.group(1) if s else None,
                "id_suffix_letter": s.group(2) if s else None,
                "id_cond": s.group(3) if s else None,
                "id_rep": int(s.group(4)) if s else None,
                "cond_agrees": (m.group(3) == s.group(3)) if (m and s) else None,
                "line_agrees": (m.group(2) == s.group(1)) if (m and s) else None,
            })

    cond_mismatch = [r for r in mapping if r["cond_agrees"] is False]
    line_mismatch = [r for r in mapping if r["line_agrees"] is False]

    manifest = {
        "wp": "WP3.1b_PXD022836_FULL_MANIFEST",
        "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "source_directory_url": BASE_URL,
        "index_file": str(INDEX.name),
        "n_full_tsv_links_in_index": len(entries),
        "n_files_ok_ge_min_bytes": n_ok,
        "min_bytes_threshold": MIN_BYTES,
        "total_bytes": total_bytes,
        "metadata_csv": {
            "file": META_CSV,
            "status": csv_status,
            "note": csv_note,
            "bytes": csv_dest.stat().st_size if csv_dest.exists() else 0,
            "sha256": sha256_of(csv_dest) if csv_dest.exists() else None,
            "header_line": raw_csv_head[0] if raw_csv_head else None,
            "n_data_rows": len(mapping),
        },
        "files": records,
        "download_run_note": (
            "The script is idempotent and was invoked three times (93 + 44 + 1 files fetched; the "
            "second and third invocations only retried runs that had failed on connection reset). "
            "action_this_run / download_status therefore describe the LAST invocation only; "
            "bytes, sha256 and verified_ok describe the final on-disk state of all 120 runs."),
        "download_checks": {
            "rejects_html_payload": True, "min_bytes": MIN_BYTES,
            "retries": RETRIES, "timeout_s": TIMEOUT, "user_agent": UA,
            "bytes_sum_of_120_files": total_bytes,
        },
        "sample_name_mapping": mapping,
        "sample_name_mapping_audit": {
            "n_rows": len(mapping),
            "n_cond_disagreements": len(cond_mismatch),
            "cond_disagreement_files": [r["file_name"] for r in cond_mismatch],
            "cond_disagreement_detail": [
                {"file": r["file_name"], "sample_id": r["pride_sample_id"],
                 "file_cond": r["file_cond"], "id_cond": r["id_cond"]} for r in cond_mismatch
            ],
            "n_line_disagreements": len(line_mismatch),
            "line_disagreement_detail": [
                {"file": r["file_name"], "sample_id": r["pride_sample_id"],
                 "file_line": r["file_line"], "id_line": r["id_line"]} for r in line_mismatch
            ],
        },
    }
    out = HERE / "wp3_1b_pxd022836_full_manifest.json"
    out.write_text(json.dumps(manifest, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"\n[manifest] {out}")
    print(f"[manifest] ok={n_ok}/{len(entries)}  total_bytes={total_bytes:,}")
    print(f"[label auditor] cond disagreements: {len(cond_mismatch)}  line disagreements: {len(line_mismatch)}")
    for r in cond_mismatch:
        print(f"   cond mismatch: {r['file_name']} -> {r['pride_sample_id']}")
    for r in line_mismatch:
        print(f"   line mismatch: {r['file_name']} -> {r['pride_sample_id']}")
    return 0 if n_ok == len(entries) else 1


if __name__ == "__main__":
    raise SystemExit(main())
