# -*- coding: utf-8 -*-
import json, os, re, collections
import pymupdf
BASE = r"<WORKSPACE>\analysis\flagship_v2_20261219\wp3_multivirus_validation\layer3_crossvirus"
d = json.load(open(os.path.join(BASE,"s5_tmp_rows.json"), encoding="utf-8"))
rows = d["rows11"] + d["rows14"]
by = collections.defaultdict(list)
for r in rows: by[r["screen_key"]].append(r)
print("%-28s %5s %5s %5s %5s %5s %5s %6s %6s %7s" % ("screen","n","uniq","noGene","noRep","noZ","dupG","minRep","maxRep","multigene"))
allmiss = []
for k in sorted(by):
    rr = by[k]
    genes=[r["gene"] for r in rr]
    cnt = collections.Counter(genes)
    dups = [g for g,c in cnt.items() if c>1 and g]
    norep = sum(1 for r in rr if r["replication_pct_or_value"] is None)
    noz = sum(1 for r in rr if r["z_score"] is None)
    nog = sum(1 for r in rr if not r["gene"])
    mg = sum(1 for r in rr if r["n_genes_in_row"]!=1)
    reps=[float(r["replication_pct_or_value"]) for r in rr if r["replication_pct_or_value"] is not None]
    print("%-28s %5d %5d %5d %5d %5d %5d %6.1f %6.1f %7d %s" % (k,len(rr),len(set(genes)),nog,norep,noz,len(dups),min(reps),max(reps),mg,("dups:"+",".join(dups)) if dups else ""))
    # monotonicity
    viol=[]
    for i in range(1,len(rr)):
        a=rr[i-1]["replication_pct_or_value"]; b=rr[i]["replication_pct_or_value"]
        if a is None or b is None: continue
        if float(b) < float(a) - 1e-9: viol.append((rr[i-1]["rank"],a,rr[i]["rank"],b))
    if viol: print("     monotonicity violations:", len(viol), viol[:6])
    for r in rr:
        if not r["gene"] or r["replication_pct_or_value"] is None or r["z_score"] is None or r["n_genes_in_row"]!=1:
            allmiss.append(r)
print("total flagged rows:", len(allmiss))
for r in allmiss[:25]: print("   ", r)
# suspicious gene tokens
bad = sorted({r["gene"] for r in rows if r["gene"] and (len(r["gene"])<=2 or not re.match(r"^[A-Za-z][A-Za-z0-9\.\-]*$", r["gene"]))})
print("suspicious gene tokens:", bad[:40])
# check RIK2 raw
doc = pymupdf.open(os.path.join(BASE,"downloads","schoggins","schoggins2014_SI_MOESM15.pdf"))
pg = doc[1]
for sp in pg.get_text("rawdict")["blocks"]:
    for ln in sp.get("lines", []):
        for span in ln.get("spans", []):
            txt = "".join(c["c"] for c in span["chars"])
            if "RIK" in txt:
                print("RAW span text:", repr(txt), "bbox", [round(v,1) for v in span["bbox"]])
                print("   chars:", [c["c"] for c in span["chars"]])
doc.close()
