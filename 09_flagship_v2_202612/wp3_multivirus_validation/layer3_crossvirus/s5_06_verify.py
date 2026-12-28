# -*- coding: utf-8 -*-
import pymupdf, json, os, re
BASE = r"<WORKSPACE>\analysis\flagship_v2_20261219\wp3_multivirus_validation\layer3_crossvirus"
d = json.load(open(os.path.join(BASE,"s5_tmp_rows.json"), encoding="utf-8"))
rows = d["rows11"] + d["rows14"]
docs = {}
for paper, fn in [("Schoggins2011","schoggins2011_SI_MOESM229.pdf"), ("Schoggins2014","schoggins2014_SI_MOESM15.pdf")]:
    doc = pymupdf.open(os.path.join(BASE,"downloads","schoggins",fn))
    docs[paper] = {i+1: doc[i].get_text("text").split() for i in range(doc.page_count)}
    doc.close()
ok=0; bad=0; badlist=[]
for r in rows:
    if not r["gene"] or r["replication_pct_or_value"] is None or r["z_score"] is None:
        continue
    toks = docs[r["paper"]][r["page"]]
    triple = [r["gene"], r["replication_pct_or_value"], r["z_score"]]
    found=False
    for i in range(len(toks)-2):
        if toks[i]==triple[0] and toks[i+1]==triple[1] and toks[i+2]==triple[2]:
            found=True; break
    if found: ok+=1
    else:
        bad+=1; badlist.append(r)
print("independent plain-text triple verification: ok=%d bad=%d total=%d  rate=%.4f" % (ok,bad,ok+bad, ok/(ok+bad)))
for r in badlist[:15]:
    print("  BAD:", r["screen_key"], r["rank"], r["gene"], r["replication_pct_or_value"], r["z_score"], "p", r["page"])
