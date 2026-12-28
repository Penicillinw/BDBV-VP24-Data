# -*- coding: utf-8 -*-
import pymupdf, os
BASE = r"<WORKSPACE>\analysis\flagship_v2_20261219\wp3_multivirus_validation\layer3_crossvirus"
def yc(w): return (w[1]+w[3])/2.0
d14=pymupdf.open(os.path.join(BASE,"downloads","schoggins","schoggins2014_SI_MOESM15.pdf"))
pg=d14[10]
ws=pg.get_text("words")
print("### 2014 p11 total words", len(ws))
rows={}
for w in ws: rows.setdefault(round(yc(w)/2)*2, []).append(w)
for y in sorted(rows)[:14]:
    line=sorted(rows[y], key=lambda z:z[0])
    print("y=%6.1f | %s" % (y, " ".join("%s@%.0f"%(w[4],w[0]) for w in line)[:200]))
d14.close()
d11=pymupdf.open(os.path.join(BASE,"downloads","schoggins","schoggins2011_SI_MOESM229.pdf"))
pg=d11[33]
ws=pg.get_text("words")
print("### 2011 p34 total words", len(ws))
rows={}
for w in ws: rows.setdefault(round(yc(w)/2)*2, []).append(w)
for y in sorted(rows)[:12]:
    line=sorted(rows[y], key=lambda z:z[0])
    print("y=%6.1f | %s" % (y, " ".join("%s@%.0f"%(w[4],w[0]) for w in line)[:220]))
d11.close()
