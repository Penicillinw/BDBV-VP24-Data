# -*- coding: utf-8 -*-
"""S5: programmatic coordinate-based reconstruction of Schoggins 2011/2014 SI ISG screen tables.
Text-layer only (PyMuPDF words), no OCR, no manual transcription.
"""
import pymupdf, re, json, os, unicodedata

BASE = r"<WORKSPACE>\analysis\flagship_v2_20261219\wp3_multivirus_validation\layer3_crossvirus"
DL = os.path.join(BASE, "downloads", "schoggins")
P2011 = os.path.join(DL, "schoggins2011_SI_MOESM229.pdf")
P2014 = os.path.join(DL, "schoggins2014_SI_MOESM15.pdf")

NUM = re.compile(r"^-?\d+(\.\d+)?$")
GENEREG = re.compile(r"^[A-Za-z][A-Za-z0-9\.\-]{0,14}$")

def yc(w): return (w[1] + w[3]) / 2.0
def xc(w): return (w[0] + w[2]) / 2.0

def cluster_rows(words, tol=3.5):
    ws = sorted(words, key=yc)
    rows, cur = [], []
    for w in ws:
        if cur and yc(w) - yc(cur[-1]) > tol:
            rows.append(cur); cur = []
        cur.append(w)
    if cur: rows.append(cur)
    return rows

def build_targets(row_words):
    """From a header row containing 'Gene' words -> column groups.
    Returns list of dicts: {gene_x0, gene_cx, vals:[(kind, center)]}"""
    toks = sorted(row_words, key=lambda w: w[0])
    # merge 'Z' + 'score' into 'Z score'
    merged = []
    i = 0
    while i < len(toks):
        w = toks[i]
        if w[4] == "Z" and i + 1 < len(toks) and toks[i+1][4] == "score" and abs(yc(toks[i+1]) - yc(w)) < 3:
            nxt = toks[i+1]
            merged.append(("Z score", w[0], w[2], yc(w), min(yc(w), yc(nxt))))
            i += 2
            continue
        merged.append((w[4], w[0], w[2], yc(w), yc(w)))
        i += 1
    groups = []
    for j, (lab, x0, x1, y0, y1) in enumerate(merged):
        if lab == "Gene":
            g = {"gene_x0": x0, "gene_cx": xc_type(x0, x1), "vals": []}
            # collect following non-Gene labels until next Gene
            k = j + 1
            while k < len(merged) and merged[k][0] != "Gene":
                lb, bx0, bx1, by0, by1 = merged[k]
                g["vals"].append((lb, (bx0 + bx1) / 2.0, bx0, bx1))
                k += 1
            groups.append(g)
    return groups

def xc_type(x0, x1): return (x0 + x1) / 2.0

def parse_pages(doc, page_idx_list, tol=3.5, ymax=750.0, expected_kinds=None):
    """Extract rows from the given pages of one table. Returns list of dicts
    {page, group, gene, vals{kind:value}, raw_row_y}"""
    recs = []
    group_meta = None
    for pi in page_idx_list:
        pg = doc[pi]
        words = [w for w in pg.get_text("words") if w[1] < ymax]
        rows = cluster_rows(words, tol)
        # locate header row = row with most 'Gene' tokens
        hdr_i, hdr_n = None, 0
        for i, r in enumerate(rows):
            n = sum(1 for w in r if w[4] == "Gene")
            if n > hdr_n:
                hdr_i, hdr_n = i, n
        if hdr_i is None or hdr_n < 2:
            recs.append({"_warn": "no header row on page %d" % (pi + 1)})
            continue
        hdr = rows[hdr_i]
        groups = build_targets(hdr)
        hdr_y = yc(hdr[0])
        # value targets flat list
        vt = []
        for gi, g in enumerate(groups):
            for kind, cx, bx0, bx1 in g["vals"]:
                vt.append((gi, kind, cx))
        gt = [(gi, g["gene_x0"]) for gi, g in enumerate(groups)]
        for ri in range(hdr_i + 1, len(rows)):
            r = rows[ri]
            assign = {}
            junk = []
            for w in r:
                tok = w[4]
                if NUM.match(tok):
                    gi, kind, cx = min(vt, key=lambda t: abs(xc(w) - t[2]))
                    assign.setdefault(gi, {}).setdefault(kind, []).append(tok)
                elif GENEREG.match(tok):
                    gi, gx = min(gt, key=lambda t: abs(w[0] - t[1]))
                    assign.setdefault(gi, {}).setdefault("gene", []).append(tok)
                else:
                    junk.append(tok)
            for gi, d in assign.items():
                genes = d.get("gene", [])
                vals = {k: v for k, v in d.items() if k != "gene"}
                recs.append({"page": pi + 1, "group": gi, "genes": genes,
                             "vals": {k: (v[0] if v else None) for k, v in vals.items()},
                             "n_genes": len(genes), "y": round(yc(r[0]), 2), "junk": junk})
    return recs

# ---------------- manifest of pages ----------------
ymax = 750.0
doc11 = pymupdf.open(P2011)
doc14 = pymupdf.open(P2014)

t11_titles = {}
for pi in range(15, 33):
    txt = doc11[pi].get_text()
    m = re.search(r"Supplementary Table (\d+)\.\s*(.*?)\s*(\(page (\d) of 2\))?$", txt.split("\n")[0])
    first = txt.split("\n")[0].strip()
    mm = re.match(r"Supplementary Table (\d+)\.\s*Large scale ISG screen:\s*(.+?)\s*(\(page (\d) of 2\))?$", first)
    t11_titles[pi] = {"page": pi + 1, "first_line": first,
                      "table": int(mm.group(1)) if mm else None,
                      "screen": mm.group(2) if mm else None,
                      "subpage": int(mm.group(4)) if (mm and mm.group(4)) else None}
print("2011 page->table mapping:")
for pi, v in t11_titles.items():
    print("  ", v["page"], v["table"], "|", v["screen"], "| sub", v["subpage"])
print("2013 p14 title:", doc11[13].get_text().split("\n")[0][:120])

# 2014: header virus rows per page
print("\n2014 virus header rows:")
for pi in range(1, 10):
    pg = doc14[pi]
    words = [w for w in pg.get_text("words") if w[1] < ymax]
    rows = cluster_rows(words, 3.5)
    for i, r in enumerate(rows):
        genes = [w for w in r if w[4] == "Gene"]
        if len(genes) >= 3:
            prev = rows[i-1]
            vnames = [w[4] for w in sorted(prev, key=lambda z: z[0])]
            print("   p%d header_y=%.1f viruses=%s" % (pi+1, yc(genes[0]), vnames))
            break
doc11.close(); doc14.close()
