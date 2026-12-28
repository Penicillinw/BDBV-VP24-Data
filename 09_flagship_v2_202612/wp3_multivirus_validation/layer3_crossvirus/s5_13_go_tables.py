# -*- coding: utf-8 -*-
"""S5 step 4: best-effort programmatic extraction of the two GO tables
 (2011 Supplementary Table 11 = PANTHER annotation of validated antiviral ISGs, transposed layout;
  2014 Supplementary Table 3 = GO enrichment per virus).
"""
import pymupdf, os, re, csv, json, collections
BASE = r"<WORKSPACE>\analysis\flagship_v2_20261219\wp3_multivirus_validation\layer3_crossvirus"
DL = os.path.join(BASE,"downloads","schoggins")
def yc(w): return (w[1]+w[3])/2.0
def xc(w): return (w[0]+w[2])/2.0

# ---------- 2011 Table 11 (page 34) ----------
d11 = pymupdf.open(os.path.join(DL,"schoggins2011_SI_MOESM229.pdf"))
pg = d11[33]; ws = pg.get_text("words")
cols = [w for w in ws if abs(yc(w)-99.5) < 1.5 and w[0] > 118]
colx = sorted(w[0] for w in cols)
genes = []
for cx in colx:
    band = [w for w in ws if abs(w[0]-cx) < 3.2]
    def bandtxt(lo, hi):
        toks = sorted([w for w in band if lo <= w[1] < hi], key=lambda z: -z[1])
        return " ".join(w[4] for w in toks).strip()
    rec = {"gene_id": bandtxt(685, 720), "gene_symbol": bandtxt(650, 685),
           "gene_name": bandtxt(505, 650), "panther_molecular_function": bandtxt(440, 505),
           "panther_biological_process": bandtxt(110, 440), "chromosome": bandtxt(0, 110)}
    genes.append(rec)
d11.close()
# validation: gene symbols alphabetical in x order; ids numeric
alpha_ok = all(genes[i]["gene_symbol"].upper() <= genes[i+1]["gene_symbol"].upper() for i in range(len(genes)-1))
ids_ok = all(re.fullmatch(r"\d+", g["gene_id"] or "") for g in genes)
with open(os.path.join(BASE,"s5_go_2011_table11.tsv"),"w",newline="",encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=list(genes[0].keys()), delimiter="\t"); w.writeheader(); w.writerows(genes)
print("2011 Table 11: n_genes=%d  alphabetical_by_x=%s  all_ids_numeric=%s" % (len(genes), alpha_ok, ids_ok))
print("   first 3:", [g["gene_symbol"] for g in genes[:3]], " last 3:", [g["gene_symbol"] for g in genes[-3:]])

# ---------- 2014 Table 3 (page 11) ----------
d14 = pymupdf.open(os.path.join(DL,"schoggins2014_SI_MOESM15.pdf"))
pg = d14[10]; ws = pg.get_text("words")
hdr_v = sorted([w for w in ws if abs(yc(w)-130.5) < 2.0], key=lambda z: z[0])
viruses = [w[4] for w in hdr_v if w[0] > 160]
hdr_cols = [w for w in ws if abs(yc(w)-137.0) < 2.5 and w[0] > 168]
# group header tokens into blocks of 4 ('#','genes','p','value')
blocks = []
i = 0
hc = sorted(hdr_cols, key=lambda z: z[0])
while i + 3 < len(hc) + 1:
    grp = hc[i:i+4]
    if len(grp) < 4: break
    c_genes = (grp[0][0] + grp[1][2]) / 2.0
    c_p = (grp[2][0] + grp[3][2]) / 2.0
    blocks.append((c_genes, c_p)); i += 4
print("2014 Table 3: viruses(%d)=%s  n_blocks=%d" % (len(viruses), viruses, len(blocks)))
# data rows: y > 141 ; GO id tokens at x<80
rows = collections.defaultdict(list)
for w in ws:
    if yc(w) > 141 and w[1] < 745: rows[round(yc(w)/1.0)].append(w)
go_rows = []
seen = set()
for y in sorted(rows):
    line = sorted(rows[y], key=lambda z: z[0])
    idt = [w for w in line if w[4].startswith("GO:")]
    if not idt: continue
    goid = idt[0][4]
    if goid in seen: continue
    seen.add(goid)
    term = " ".join(w[4] for w in line if w[0] < 170 and w[4] != goid)
    rec = {"go_id": goid, "term": term}
    centers = []
    for bi, (cg, cp) in enumerate(blocks):
        v = viruses[bi] if bi < len(viruses) else "col%d" % bi
        centers.append((v, "n_genes", cg)); centers.append((v, "p_value", cp))
    nums = [w for w in line if w[0] >= 170 and re.fullmatch(r"\d+|\d+(\.\d+)?E[-+]\d+|\d+(\.\d+)?e[-+]?\d+", w[4])]
    conflicts = 0
    for w in nums:
        v, kind, c = min(centers, key=lambda z: abs(xc(w) - z[2]))
        key = "%s__%s" % (v, kind)
        if key in rec:
            conflicts += 1
            continue
        rec[key] = w[4]
    go_rows.append((y, rec))
go_rows.sort()
long_rows = []
for y, rec in go_rows:
    for v in viruses:
        n = rec.get("%s__n_genes" % v, ""); p = rec.get("%s__p_value" % v, "")
        if n == "" and p == "": continue
        long_rows.append({"go_id": rec["go_id"], "term": rec["term"], "virus": v,
                          "n_genes": n, "p_value": p, "row_y": y})
with open(os.path.join(BASE,"s5_go_2014_table3.tsv"),"w",newline="",encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=["go_id","term","virus","n_genes","p_value","row_y"], delimiter="\t")
    w.writeheader(); w.writerows(long_rows)
print("   2014 Table 3: go_terms=%d long_cells=%d" % (len(go_rows), len(long_rows)))
print("   first terms:", [r[1]["go_id"]+" "+r[1]["term"][:40] for r in go_rows[:3]])
d14.close()

audit = json.load(open(os.path.join(BASE,"s5_extraction_audit.json"), encoding="utf-8"))
audit["go_tables"] = {
  "schoggins2011_Table11": {
     "status": "extracted_programmatic",
     "layout": "TRANSPOSED table: one column per gene (x pitch ~7 pt), one attribute band per row, rotated text read bottom-up",
     "bands_y0": {"chromosome": "<110", "panther_biological_process": "110-440", "panther_molecular_function": "440-505",
                  "gene_name": "505-650", "gene_symbol": "650-685", "gene_id": ">=685"},
     "n_genes": len(genes), "gene_symbols_alphabetical_in_x_order": alpha_ok, "all_gene_ids_numeric": ids_ok,
     "output": "s5_go_2011_table11.tsv",
     "note": "annotation table (PANTHER MF/BP + chromosome) of the validated antiviral ISGs; not a screening data set"},
  "schoggins2014_Table3": {
     "status": "extracted_programmatic",
     "layout": "GO id + Term at x<170, then 11 virus blocks of ('# genes','p value') at 32 pt pitch",
     "viruses": viruses, "n_go_terms": len(go_rows), "n_long_cells": len(long_rows),
     "output": "s5_go_2014_table3.tsv",
     "cell_assignment": "nearest of the two column centres inside each virus block; empty cells left empty (no imputation)",
     "note": "caption says 'top 30 inhibitory genes from 12 screens' while the table prints 11 virus columns; reported as printed"},
}
json.dump(audit, open(os.path.join(BASE,"s5_extraction_audit.json"),"w",encoding="utf-8"), ensure_ascii=False, indent=2)
print("audit updated with go_tables")
