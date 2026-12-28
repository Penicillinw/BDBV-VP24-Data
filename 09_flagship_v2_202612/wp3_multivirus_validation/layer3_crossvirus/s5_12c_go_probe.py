# -*- coding: utf-8 -*-
import pymupdf, os, collections
BASE = r"<WORKSPACE>\analysis\flagship_v2_20261219\wp3_multivirus_validation\layer3_crossvirus"
d=pymupdf.open(os.path.join(BASE,"downloads","schoggins","schoggins2011_SI_MOESM229.pdf"))
pg=d[33]
ws=pg.get_text("words")
for tok in ["115004","C6orf150","DDX58","64135","IFIH1","Chromosome","Gene"]:
    print(tok, [(round(w[0],1),round((w[1]+w[3])/2,1),round(w[1],1),round(w[3],1)) for w in ws if w[4]==tok][:4])
# distinct x positions of the chromosome row (y~99.5)
ch=[w for w in ws if abs((w[1]+w[3])/2-99.5)<1.2]
print("chromosome row n=",len(ch))
xs=sorted(w[0] for w in ch)
print("x positions:", [round(x,1) for x in xs])
print("diffs:", [round(xs[i+1]-xs[i],2) for i in range(len(xs)-1)])
# y bands: words in x band 216-222 (gene column index?)
band=[w for w in ws if 215<=w[0]<=223]
for w in sorted(band, key=lambda z:(z[1])):
    print("  band x=%.1f y0=%.1f y1=%.1f %r" % (w[0], w[1], w[3], w[4][:60]))
d.close()
