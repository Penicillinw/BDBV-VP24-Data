# -*- coding: utf-8 -*-
import pymupdf, os
BASE = r"<WORKSPACE>\analysis\flagship_v2_20261219\wp3_multivirus_validation\layer3_crossvirus"
doc = pymupdf.open(os.path.join(BASE,"downloads","schoggins","schoggins2014_SI_MOESM15.pdf"))
pg = doc[6]
ws=[w for w in pg.get_text("words") if abs((w[1]+w[3])/2 - 194.8) < 4]
for w in sorted(ws, key=lambda z: z[0]):
    print("  y=%.1f x=%.1f-%.1f %r" % ((w[1]+w[3])/2, w[0], w[2], w[4]))
doc.close()
