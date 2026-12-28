
import pymupdf
P14 = r"<WORKSPACE>\analysis\flagship_v2_20261219\wp3_multivirus_validation\layer3_crossvirus\downloads\schoggins\schoggins2014_SI_MOESM15.pdf"
d = pymupdf.open(P14)
for i in range(d.page_count):
    pg = d[i]
    w = pg.get_text("words")
    # find header 'Gene' row
    gens = [t for t in w if t[4]=="Gene"]
    hdr = [t for t in w if t[4]=="Z"]
    lines = {}
    for x0,y0,x1,y1,tok,b,l,n in w:
        lines.setdefault(round(y0,0), []).append(tok)
    ys = sorted(lines)
    print("=== page", i+1, "n_words", len(w), "n_Gene_hdr", len(gens), "y_headers", sorted(set(round(t[1],1) for t in gens))[:5])
    # print first 3 and last 3 text lines
    for y in ys[:4]:
        print("   top y=%.0f: %s" % (y, " ".join(lines[y])[:160]))
    for y in ys[-4:]:
        print("   bot y=%.0f: %s" % (y, " ".join(lines[y])[:160]))
d.close()
