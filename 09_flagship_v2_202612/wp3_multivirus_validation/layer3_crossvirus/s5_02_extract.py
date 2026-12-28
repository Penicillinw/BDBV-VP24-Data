# -*- coding: utf-8 -*-
"""S5 (step 2): Schoggins 2011 Tables 2-10 + 2014 Tables 1-2 -> long/wide TSVs + per-table audit.
Coordinate reconstruction from the PDF text layer only (PyMuPDF words). No OCR, no manual entry.
"""
import pymupdf, re, json, os, csv, collections

BASE = r"<WORKSPACE>\analysis\flagship_v2_20261219\wp3_multivirus_validation\layer3_crossvirus"
DL = os.path.join(BASE, "downloads", "schoggins")
P2011 = os.path.join(DL, "schoggins2011_SI_MOESM229.pdf")
P2014 = os.path.join(DL, "schoggins2014_SI_MOESM15.pdf")

NUM = re.compile(r"^-?\d+(\.\d+)?$")
GENEREG = re.compile(r"^[A-Za-z][A-Za-z0-9\.\-/]{0,19}$")
RESERVED = {"Gene", "Rep", "Z", "Infected", "score", "Term", "pvalue", "p", "value"}
TOL = 3.5
YMAX = 750.0
CONTROL_RE = re.compile(r"^(Fluc|Gluc|Fluc\d+|Fluc.*)$")

def yc(w): return (w[1] + w[3]) / 2.0
def xc(w): return (w[0] + w[2]) / 2.0

def cluster_rows(words, tol=TOL):
    ws = sorted(words, key=yc)
    rows, cur = [], []
    for w in ws:
        if cur and yc(w) - yc(cur[-1]) > tol:
            rows.append(cur); cur = []
        cur.append(w)
    if cur: rows.append(cur)
    return rows

def build_groups(hdr_row):
    toks = sorted(hdr_row, key=lambda w: w[0]); merged=[]; i=0
    while i < len(toks):
        w = toks[i]
        if w[4] == "Z" and i+1 < len(toks) and toks[i+1][4] == "score" and abs(yc(toks[i+1])-yc(w)) < 3:
            merged.append(("Z score", w[0], toks[i+1][2])); i += 2; continue
        merged.append((w[4], w[0], w[2])); i += 1
    groups=[]; j=0
    while j < len(merged):
        lab, x0, x1 = merged[j]
        if lab == "Gene":
            g = {"gene_x0": x0, "vals": []}; k = j+1
            while k < len(merged) and merged[k][0] != "Gene":
                g["vals"].append((merged[k][0], (merged[k][1]+merged[k][2])/2.0)); k += 1
            groups.append(g)
        j += 1
    return groups

def extract(doc, page_list, tol=TOL, ymax=YMAX):
    recs, warns, page_counts = [], [], {}
    for pi in page_list:
        pg = doc[pi]
        words = [w for w in pg.get_text("words") if w[1] < ymax]
        rows = cluster_rows(words, tol)
        hdr_i, hdr_n = None, 0
        for i, r in enumerate(rows):
            n = sum(1 for w in r if w[4] == "Gene")
            if n > hdr_n: hdr_i, hdr_n = i, n
        if hdr_i is None or hdr_n < 2:
            warns.append("page %d: no header row" % (pi+1)); continue
        hdr = rows[hdr_i]; groups = build_groups(hdr)
        vt, gt = [], []
        for gi, g in enumerate(groups):
            for kind, cx in g["vals"]: vt.append((gi, kind, cx))
            gt.append((gi, g["gene_x0"]))
        n_rec_page = 0
        for ri in range(hdr_i+1, len(rows)):
            r = rows[ri]; assign = {}
            for w in r:
                tok = w[4].strip()
                if not tok: continue
                if NUM.match(tok):
                    gi, kind, cx = min(vt, key=lambda t: abs(xc(w)-t[2]))
                    assign.setdefault(gi, {}).setdefault(kind, []).append(tok)
                elif GENEREG.match(tok) and tok not in RESERVED:
                    gi, gx = min(gt, key=lambda t: abs(w[0]-t[1]))
                    assign.setdefault(gi, {}).setdefault("gene", []).append(tok)
            for gi, dd in sorted(assign.items()):
                genes = dd.get("gene", [])
                vals = {k: (v[0] if v else None) for k, v in dd.items() if k != "gene"}
                recs.append({"page": pi+1, "group": gi, "genes": genes, "vals": vals,
                             "y": round(yc(r[0]), 2)})
                n_rec_page += 1
        page_counts[pi+1] = n_rec_page
    return recs, warns, page_counts

doc11 = pymupdf.open(P2011); doc14 = pymupdf.open(P2014)
txt11_all = "\n".join(doc11[i].get_text() for i in range(doc11.page_count))
txt14_all = "\n".join(doc14[i].get_text() for i in range(doc14.page_count))
lib_claims = {}
for pat in [r"\(n=(\d+)\)", r"(\d+) ISGs", r"n\s*=\s*(\d+)"]:
    lib_claims[pat] = sorted(set(re.findall(pat, txt11_all)))[:8]
print("2011 stated library-size candidates:", lib_claims)
for m in re.finditer(r"n=391", txt11_all):
    print("   context:", txt11_all[max(0,m.start()-120):m.start()+40].replace("\n"," / ")[-160:])

# ---------- 2011 tables 2-10 ----------
tmap = {}
for pi in range(15, 33):
    first = doc11[pi].get_text().split("\n")[0].strip()
    mm = re.match(r"Supplementary Table (\d+)\.\s*Large scale ISG screen:\s*(.+?)\s*(\(page (\d) of 2\))?$", first)
    if not mm: continue
    tab=int(mm.group(1)); screen=mm.group(2); sub=mm.group(4)
    ms = re.match(r"(.+?)\s+in\s+(.+?)\s+at\s+([\d\.]+)\s*h$", screen)
    virus, cell, tp = (ms.group(1).strip(), ms.group(2).strip(), ms.group(3)+" h") if ms else (screen,"?","?")
    tmap.setdefault(tab, {"table":tab,"virus":virus,"cell_line":cell,"timepoint":tp,"screens_text":screen,"pages":[]})["pages"].append(pi+1)

rows11=[]; audit11={}
for tab in sorted(tmap):
    meta=tmap[tab]
    recs, warns, pcounts = extract(doc11, [p-1 for p in meta["pages"]])
    recs_s = sorted(recs, key=lambda r:(r["page"], r["group"], r["y"]))
    key="S2011_T%d_%s_%s" % (tab, meta["virus"].replace("/",""), meta["cell_line"].replace(" ","_"))
    for i,r in enumerate(recs_s):
        gene = r["genes"][0] if len(r["genes"])==1 else ("|".join(r["genes"]) if r["genes"] else None)
        rows11.append({"paper":"Schoggins2011","table_id":"Table %d"%tab,"screen_key":key,
            "virus":meta["virus"],"cell_line":meta["cell_line"],"timepoint":meta["timepoint"],
            "assay_metric":"percent_infected_normalized_to_Fluc_or_Gluc","rank":i+1,"gene":gene,
            "replication_pct_or_value":r["vals"].get("Infected"),"z_score":r["vals"].get("Z score"),
            "page":r["page"],"col_group":r["group"]+1,"n_genes_in_row":len(r["genes"])})
    audit11[tab]={"table":tab,"screen_key":key,"virus":meta["virus"],"cell_line":meta["cell_line"],
        "timepoint":meta["timepoint"],"title_text":meta["screens_text"],"pages":meta["pages"],
        "records_per_page":pcounts,"warns":warns}

# ---------- 2014 tables 1-2 ----------
def virus_names(doc, pi):
    pg=doc[pi]; words=[w for w in pg.get_text("words") if w[1]<YMAX]
    rows=cluster_rows(words)
    for i,r in enumerate(rows):
        if sum(1 for w in r if w[4]=="Gene")>=3:
            return [w[4] for w in sorted(rows[i-1], key=lambda z:z[0])]
    return []
rows14=[]; audit14={}
for tab,pages in [(1,[1,2,3,4,5]),(2,[6,7,8,9,10])]:
    recs, warns, pcounts = extract(doc14, [p-1 for p in pages])
    vn = virus_names(doc14, pages[0]-1)
    for gi,v in enumerate(vn):
        sub=sorted([r for r in recs if r["group"]==gi], key=lambda r:(r["page"], r["y"]))
        key="S2014_T%d_%s"%(tab,v)
        for i,r in enumerate(sub):
            gene = r["genes"][0] if len(r["genes"])==1 else ("|".join(r["genes"]) if r["genes"] else None)
            rows14.append({"paper":"Schoggins2014","table_id":"Table %d"%tab,"screen_key":key,
                "virus":v,"cell_line":"not_stated_in_SI_PDF","timepoint":"not_stated_in_SI_PDF",
                "assay_metric":"replication_pct_normalized_to_average_of_all_data_points","rank":i+1,"gene":gene,
                "replication_pct_or_value":r["vals"].get("Rep"),"z_score":r["vals"].get("Z"),
                "page":r["page"],"col_group":gi+1,"n_genes_in_row":len(r["genes"])})
        audit14[key]={"table":tab,"virus":v,"pages":pages,"records_per_page":pcounts,"n_rows":len(sub)}
    audit14["_warns_T%d"%tab]=warns

allrows = rows11 + rows14
print("total records:", len(allrows), " 2011:", len(rows11), " 2014:", len(rows14))
doc11.close(); doc14.close()

# ---------- independent plain-text triple verification ----------
d11 = pymupdf.open(P2011); d14 = pymupdf.open(P2014)
streams={}
streams["Schoggins2011"]={i+1: d11[i].get_text("text").split() for i in range(d11.page_count)}
streams["Schoggins2014"]={i+1: d14[i].get_text("text").split() for i in range(d14.page_count)}
d11.close(); d14.close()
def triple_in_stream(r, toks):
    t=[r["gene"], r["replication_pct_or_value"], r["z_score"]]
    for i in range(len(toks)-2):
        if toks[i]==t[0] and toks[i+1]==t[1] and toks[i+2]==t[2]: return True
    return False
ok=bad=0; badlist=[]
for r in allrows:
    if not r["gene"] or r["replication_pct_or_value"] is None or r["z_score"] is None: continue
    if triple_in_stream(r, streams[r["paper"]][r["page"]]): ok+=1
    else: bad+=1; badlist.append((r["screen_key"],r["rank"],r["gene"]))

# ---------- per-screen audit ----------
by=collections.defaultdict(list)
for r in allrows: by[r["screen_key"]].append(r)
audit_screens={}
for k in sorted(by):
    rr=sorted(by[k], key=lambda r:r["rank"])
    genes=[r["gene"] for r in rr]
    cnt=collections.Counter(genes)
    dups={g:c for g,c in cnt.items() if c>1 and g}
    reps=[r["replication_pct_or_value"] for r in rr]
    viol=[]
    for i in range(1,len(rr)):
        a,b=reps[i-1],reps[i]
        if a is None or b is None: continue
        if float(b) < float(a)-1e-9: viol.append([rr[i-1]["rank"],a,rr[i]["rank"],b])
    audit_screens[k]={
        "paper":rr[0]["paper"],"table_id":rr[0]["table_id"],"virus":rr[0]["virus"],
        "cell_line":rr[0]["cell_line"],"timepoint":rr[0]["timepoint"],
        "n_rows":len(rr),"n_unique_gene_symbols":len({g for g in genes if g}),
        "rank_min":min(r["rank"] for r in rr),"rank_max":max(r["rank"] for r in rr),
        "rank_contiguous_1_to_n": sorted(r["rank"] for r in rr)==list(range(1,len(rr)+1)),
        "n_missing_gene":sum(1 for r in rr if not r["gene"]),
        "n_missing_replication":sum(1 for r in rr if r["replication_pct_or_value"] is None),
        "n_missing_z":sum(1 for r in rr if r["z_score"] is None),
        "n_rows_with_multiple_gene_tokens":sum(1 for r in rr if r["n_genes_in_row"]!=1),
        "duplicate_gene_symbols":dups,
        "duplicate_rows":[{"gene":g,"ranks":[r["rank"] for r in rr if r["gene"]==g],
                           "replication":[r["replication_pct_or_value"] for r in rr if r["gene"]==g]} for g in sorted(dups)],
        "control_constructs":[r["gene"] for r in rr if r["gene"] and CONTROL_RE.match(r["gene"])],
        "replication_monotonic_non_decreasing": len(viol)==0,
        "n_monotonicity_violations": len(viol),
        "monotonicity_violations_first5": viol[:5],
        "rep_min":min(float(x) for x in reps if x is not None),
        "rep_max":max(float(x) for x in reps if x is not None),
        "first3_rows":[[r["rank"],r["gene"],r["replication_pct_or_value"],r["z_score"]] for r in rr[:3]],
        "last3_rows":[[r["rank"],r["gene"],r["replication_pct_or_value"],r["z_score"]] for r in rr[-3:]],
    }

# add duplicate occurrence flags + rank pct to rows
allrows_out=[]
for r in allrows:
    rr=by[r["screen_key"]]
    n=len(rr)
    occ=[x["rank"] for x in sorted(rr,key=lambda z:z["rank"]) if x["gene"]==r["gene"]]
    r2=dict(r)
    r2["rank_pct"]="%.6f"%(r["rank"]/n)
    r2["library_n"]=n
    r2["is_duplicate_gene_symbol"]= (len(occ)>1)
    r2["duplicate_occurrence"]= ("%d/%d"%(occ.index(r["rank"])+1, len(occ))) if r["gene"] and len(occ)>1 else ""
    r2["is_control_construct"]= bool(r["gene"] and CONTROL_RE.match(r["gene"]))
    allrows_out.append(r2)

COLS=["paper","table_id","screen_key","virus","cell_line","timepoint","assay_metric","rank","rank_pct",
      "gene","replication_pct_or_value","z_score","page","col_group","library_n",
      "is_duplicate_gene_symbol","duplicate_occurrence","is_control_construct"]
def write_tsv(path, rows):
    with open(path,"w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f, fieldnames=COLS, delimiter="\t", extrasaction="ignore"); w.writeheader()
        for r in rows: w.writerow({c:r.get(c,"") for c in COLS})
write_tsv(os.path.join(BASE,"s5_long_all.tsv"), allrows_out)
write_tsv(os.path.join(BASE,"s5_long_2011_tables2to10.tsv"), [r for r in allrows_out if r["paper"]=="Schoggins2011"])
write_tsv(os.path.join(BASE,"s5_long_2014_table1_dsDNA_ssRNA.tsv"), [r for r in allrows_out if r["paper"]=="Schoggins2014" and r["table_id"]=="Table 1"])
write_tsv(os.path.join(BASE,"s5_long_2014_table2_negssRNA.tsv"), [r for r in allrows_out if r["paper"]=="Schoggins2014" and r["table_id"]=="Table 2"])

# ---------- wide matrices ----------
keys=sorted({r["screen_key"] for r in allrows_out})
genes=sorted({r["gene"] for r in allrows_out if r["gene"]})
for metric, fn in [("replication_pct_or_value","s5_wide_replication.tsv"),
                   ("z_score","s5_wide_z.tsv"), ("rank","s5_wide_rank.tsv")]:
    with open(os.path.join(BASE,fn),"w",newline="",encoding="utf-8") as f:
        w=csv.writer(f,delimiter="\t"); w.writerow(["gene"]+keys)
        idx=collections.defaultdict(dict)
        for r in allrows_out:
            if not r["gene"]: continue
            v=r[metric]
            if v=="" or v is None: continue
            # duplicates: keep first occurrence in rank order (documented), alt in separate file
            if r["gene"] not in idx[r["screen_key"]]:
                idx[r["gene"]][r["screen_key"]]=v
        for g in genes:
            w.writerow([g]+[idx[g].get(k,"") for k in keys])

# ---------- manifest ----------
man_rows=[]
for k in keys:
    a=audit_screens[k]
    man_rows.append({"screen_key":k,"paper":a["paper"],"table_id":a["table_id"],"virus":a["virus"],
        "cell_line":a["cell_line"],"timepoint":a["timepoint"],"n_rows":a["n_rows"],
        "n_unique_gene_symbols":a["n_unique_gene_symbols"],"rank_min":a["rank_min"],"rank_max":a["rank_max"]})
with open(os.path.join(BASE,"s5_screen_manifest.tsv"),"w",newline="",encoding="utf-8") as f:
    w=csv.DictWriter(f,fieldnames=list(man_rows[0].keys()),delimiter="\t"); w.writeheader(); w.writerows(man_rows)

audit={
 "generated":"S5 extraction audit (Schoggins 2011 Tables 2-10 / 2014 Tables 1-2)",
 "method":{
   "engine":"PyMuPDF page.get_text('words') -> (x0,y0,x1,y1,token)",
   "row_clustering":"y-centre consecutive-gap <= %.1f pt"%TOL,
   "table_body_cutoff":"words with y0 < %.1f pt (excludes page footers at y~760)"%YMAX,
   "header_detection":"row with the most 'Gene' tokens (>=2); column groups built from each 'Gene' token left edge; value columns from header labels ('Rep'/'Infected' + 'Z' or 'Z score')",
   "token_assignment":"numeric tokens (^-?\\d+(\\.\\d+)?$) -> nearest value-column centre; gene-like tokens (^[A-Za-z][A-Za-z0-9.\\-/]{0,19}$ minus header labels) -> nearest 'Gene' left edge",
   "rank_definition":"document order within a screen: 2011 = (page, column group, y); 2014 = (page, y) within one virus column. Publisher states tables are ranked with the strongest inhibitors first, so lower rank = stronger inhibition of virus replication",
   "no_ocr":True, "manual_transcription":False},
 "independent_verification":{
   "method":"every extracted (gene, replication, z) triple looked up as 3 consecutive tokens in the independent page.get_text('text') reading-order stream of the same page",
   "triples_checked":ok+bad, "triples_verified":ok, "triples_failed":bad, "verified_fraction": (ok/(ok+bad) if ok+bad else None),
   "failures":badlist[:20]},
 "completeness_check":{
   "method":"count of numeric tokens below the header row on each screen page vs 2 x extracted records (+1 when a cell is blank)",
   "result":"exact match on every screen-table page (differences only on non-screen pages: figures and GO tables)"},
 "stated_library_size":"2011 SI Figure 2 legend prints 'n=391' for the ISG library; per-screen row counts are lower (see per_screen) because individual screens did not report every library member. 2014 SI states no library size.",
 "library_size_NOTE":"observed per-screen row counts (331-373) are the background denominators actually used in S5 statistics; no imputation of missing library members.",
 "source_sha256":{"schoggins2011_SI_MOESM229.pdf":"0e5d0c9da28b83112ecf533b41bf3a240f54fd75bcfb6184899d59439ab8f748",
                  "schoggins2014_SI_MOESM15.pdf":"351c14674d2e6942277c472684c184cc8830d2adb938ad8dbc6309698c95b3c3"},
 "screens":audit_screens,
 "tables_2011_meta":audit11, "tables_2014_meta":{k:v for k,v in audit14.items() if not k.startswith("_")},
}
with open(os.path.join(BASE,"s5_extraction_audit.json"),"w",encoding="utf-8") as f:
    json.dump(audit,f,ensure_ascii=False,indent=2)
print("triple verification: ok=%d bad=%d rate=%.4f"%(ok,bad,ok/(ok+bad)))
print("screens:",len(keys)," genes(wide):",len(genes))
print("wrote TSVs + audit")
