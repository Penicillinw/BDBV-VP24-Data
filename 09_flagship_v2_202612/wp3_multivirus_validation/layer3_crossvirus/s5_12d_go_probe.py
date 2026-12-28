# -*- coding: utf-8 -*-
import pymupdf, os
BASE = r"<WORKSPACE>\analysis\flagship_v2_20261219\wp3_multivirus_validation\layer3_crossvirus"
d=pymupdf.open(os.path.join(BASE,"downloads","schoggins","schoggins2011_SI_MOESM229.pdf"))
pg=d[33]; ws=pg.get_text("words")
print("=== header column x 108-118 ===")
for w in sorted([w for w in ws if 106<=w[0]<=118], key=lambda z:z[1]):
    print("   y0=%.1f y1=%.1f %r" % (w[1], w[3], w[4]))
print("=== gene column x=140.2 (DDX58?) ===")
for w in sorted([w for w in ws if 138<=w[0]<=145], key=lambda z:-z[1]):
    print("   y0=%.1f y1=%.1f %r" % (w[1], w[3], w[4][:70]))
d.close()
