# -*- coding: utf-8 -*-
import pymupdf, os
BASE = r"<WORKSPACE>\analysis\flagship_v2_20261219\wp3_multivirus_validation\layer3_crossvirus"
d=pymupdf.open(os.path.join(BASE,"downloads","schoggins","schoggins2011_SI_MOESM229.pdf"))
pg=d[33]
print("rotation", pg.rotation, "rect", pg.rect)
ws=pg.get_text("words")
print("n", len(ws))
for w in sorted(ws, key=lambda z:(round((z[1]+z[3])/2/3)*3, z[0]))[:80]:
    print("y=%6.1f x=%6.1f-%6.1f %r" % ((w[1]+w[3])/2, w[0], w[2], w[4]))
d.close()
