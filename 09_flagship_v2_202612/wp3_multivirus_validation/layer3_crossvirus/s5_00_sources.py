
import pymupdf, json, hashlib, os, shutil, datetime
BASE = r"<WORKSPACE>\analysis\flagship_v2_20261219\wp3_multivirus_validation\layer3_crossvirus"
DL = os.path.join(BASE, "downloads", "schoggins")
os.makedirs(DL, exist_ok=True)
srcs = [
  ("schoggins2011", r"<LOCAL_USER_DIR>", "schoggins2011_SI_MOESM229.pdf",
   "10.1038/nature09907", "PMID 21478870", "41586_2011_BFnature09907_MOESM229_ESM.pdf"),
  ("schoggins2014", r"<LOCAL_USER_DIR>", "schoggins2014_SI_MOESM15.pdf",
   "10.1038/nature12862", "PMID 24284630", "41586_2014_BFnature12862_MOESM15_ESM.pdf"),
]
def sha(p):
    h=hashlib.sha256()
    with open(p,'rb') as f:
        for b in iter(lambda: f.read(1<<20), b''): h.update(b)
    return h.hexdigest()
out = {"generated_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
       "note": "Publisher SI PDF copies; programmatic text-layer extraction only (no OCR, no transcription). Not publisher xlsx.",
       "sources": []}
for key, src, dstname, doi, pmid, orig in srcs:
    dst = os.path.join(DL, dstname)
    if not os.path.exists(dst):
        shutil.copy2(src, dst)
    d = pymupdf.open(dst)
    rec = {"paper": key, "doi": doi, "pmid": pmid, "original_filename": orig,
           "source_path": src, "copy_path": dst,
           "bytes": os.path.getsize(dst), "sha256": sha(dst),
           "source_sha256": sha(src), "sha256_match_source": sha(dst)==sha(src),
           "page_count": d.page_count, "pdf_metadata": d.metadata}
    # per-page char counts to prove text layer presence
    rec["page_text_chars"] = [len(d[i].get_text()) for i in range(d.page_count)]
    out["sources"].append(rec)
    d.close()
with open(os.path.join(BASE, "s5_sources.json"), "w", encoding="utf-8") as f:
    json.dump(out, f, ensure_ascii=False, indent=2)
for r in out["sources"]:
    print(r["paper"], r["bytes"], r["sha256"], "match:", r["sha256_match_source"], "pages:", r["page_count"])
    print("  min/max page chars:", min(r["page_text_chars"]), max(r["page_text_chars"]))
