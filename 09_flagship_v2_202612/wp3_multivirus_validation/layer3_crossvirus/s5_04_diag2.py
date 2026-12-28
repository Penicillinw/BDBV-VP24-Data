# -*- coding: utf-8 -*-
import json, os, re, collections, pymupdf
BASE = r"<WORKSPACE>\analysis\flagship_v2_20261219\wp3_multivirus_validation\layer3_crossvirus"
NUM = re.compile(r"^-?\d+(\.\d+)?$")
d = json.load(open(os.path.join(BASE,"s5_tmp_rows.json"), encoding="utf-8"))
rows = d["rows11"] + d["rows14"]

# --- completeness: numeric tokens in body region per page vs 2*n_records ---
def yc(w): return (w[1]+w[3])/2.0
recs_per_page_num = collections.Counter()
for r in rows:
    recs_per_page_num[(r["paper"], r["page"])] += 2 + (0 if r["gene"] else 0)
for paper, fn in [("Schoggins2011","schoggins2011_SI_MOESM229.pdf"), ("Schoggins2014","schoggins2014_SI_MOESM15.pdf")]:
    doc = pymupdf.open(os.path.join(BASE,"downloads","schoggins",fn))
    for pi in range(doc.page_count):
        words=[w for w in doc[pi].get_text("words") if w[1] < 750.0]
        # body = below the 'Gene' header row
        rowsy = sorted({round(yc(w),1) for w in words})
        nums = [w for w in words if NUM.match(w[4].strip())]
        # crude: count numeric tokens below y of header
        hdr_y = None
        for w in words:
            if w[4]=="Gene": hdr_y = min(hdr_y, yc(w)) if hdr_y is not None else yc(w)
        if hdr_y is None: continue
        n_body = sum(1 for w in nums if yc(w) > hdr_y + 1.5)
        got = recs_per_page_num[(paper, pi+1)]
        if n_body != got:
            print("MISMATCH %s p%d: body_numeric=%d got=%d" % (paper, pi+1, n_body, got))
    doc.close()
print("completeness scan done")

# --- inspect the two gene=None rows ---
doc = pymupdf.open(os.path.join(BASE,"downloads","schoggins","schoggins2011_SI_MOESM229.pdf"))
pg = doc[32]
for w in pg.get_text("words"):
    if 160 < w[1] < 200 and w[0] < 130:
        print("2011 p33 x<130:", round(w[0],1), round(w[1],1), round(w[2],1), repr(w[4]))
doc.close()
doc = pymupdf.open(os.path.join(BASE,"downloads","schoggins","schoggins2014_SI_MOESM15.pdf"))
pg = doc[6]
for w in pg.get_text("words"):
    if 78 < w[1] < 95 and 380 < w[0] < 470:
        print("2014 p7 MV region:", round(w[0],1), round(w[1],1), round(w[2],1), repr(w[4]))
doc.close()

# --- duplicate rows detail ---
by = collections.defaultdict(list)
for r in rows: by[r["screen_key"]].append(r)
for k in ["S2011_T2_HCV_Huh-7.5_cells"]:
    rr = by[k]
    for g in ["IFITM3","MX1","IFI6","PPM1K"]:
        print(k, g, [(x["rank"], x["replication_pct_or_value"], x["z_score"], x["page"], x["col_group"]) for x in rr if x["gene"]==g])
for k in ["S2014_T2_BUNV"]:
    rr=by[k]
    for g in ["IRF1","PFKFB3"]:
        print(k, g, [(x["rank"], x["replication_pct_or_value"], x["z_score"]) for x in rr if x["gene"]==g])
print("screens containing Fluc:", sorted({r["screen_key"] for r in rows if r["gene"]=="Fluc"}))
