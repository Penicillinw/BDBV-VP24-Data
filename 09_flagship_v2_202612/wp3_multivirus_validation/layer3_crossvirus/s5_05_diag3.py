# -*- coding: utf-8 -*-
import pymupdf, re, os
BASE = r"<WORKSPACE>\analysis\flagship_v2_20261219\wp3_multivirus_validation\layer3_crossvirus"
def dump(fn, pi, ylo, yhi, xlo=0, xhi=999):
    doc = pymupdf.open(os.path.join(BASE,"downloads","schoggins",fn))
    pg = doc[pi]
    ws = [w for w in pg.get_text("words") if ylo <= (w[1]+w[3])/2 <= yhi and xlo <= w[0] <= xhi]
    ws.sort(key=lambda w: (round((w[1]+w[3])/2,0), w[0]))
    for w in ws:
        print("   y=%.1f x=%.1f-%.1f %r" % ((w[1]+w[3])/2, w[0], w[2], w[4]))
    doc.close()
print("=== 2011 p33 rows containing 100.2 / 0.19")
doc = pymupdf.open(os.path.join(BASE,"downloads","schoggins","schoggins2011_SI_MOESM229.pdf"))
pg = doc[32]
hit_y=[]
for w in pg.get_text("words"):
    if w[4] in ("100.2","0.19"): hit_y.append((round((w[1]+w[3])/2,1), w[0], w[4]))
print(hit_y[:20])
doc.close()
ys = sorted(set(h[0] for h in hit_y))
for y in ys[:6]:
    dump("schoggins2011_SI_MOESM229.pdf", 32, y-2.5, y+2.5, 0, 300)
print("=== 2014 p7 rows containing 93.4 / -0.52 (MV col x 393-470)")
doc = pymupdf.open(os.path.join(BASE,"downloads","schoggins","schoggins2014_SI_MOESM15.pdf"))
pg = doc[6]
for w in pg.get_text("words"):
    if w[4] in ("93.4",) and 380 < w[0] < 470:
        print("hit", round((w[1]+w[3])/2,1), w[0], w[4]); y=round((w[1]+w[3])/2,1)
doc.close()
dump("schoggins2014_SI_MOESM15.pdf", 6, y-2.5, y+2.5, 330, 520)
