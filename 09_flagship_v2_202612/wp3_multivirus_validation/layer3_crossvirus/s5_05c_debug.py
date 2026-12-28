# -*- coding: utf-8 -*-
import pymupdf, re, os
BASE = r"<WORKSPACE>\analysis\flagship_v2_20261219\wp3_multivirus_validation\layer3_crossvirus"
NUM = re.compile(r"^-?\d+(\.\d+)?$")
GENEREG = re.compile(r"^[A-Za-z][A-Za-z0-9\.\-]{0,14}$")
RESERVED = {"Gene","Rep","Z","Infected","score"}
def yc(w): return (w[1]+w[3])/2.0
def xc(w): return (w[0]+w[2])/2.0
doc = pymupdf.open(os.path.join(BASE,"downloads","schoggins","schoggins2014_SI_MOESM15.pdf"))
pg = doc[6]
words=[w for w in pg.get_text("words") if w[1] < 750.0]
# header row: y ~78.4
hdr = [w for w in words if abs(yc(w)-78.4)<2]
print("header tokens:", [(round(w[0],1), w[4]) for w in sorted(hdr, key=lambda z:z[0])])
print("GBP5 tokens:", [(round(w[0],1),round(yc(w),1),w[4], bool(GENEREG.match(w[4]))) for w in words if w[4]=="GBP5"])
# find 'Gene' x0s
gx=[w[0] for w in sorted(hdr, key=lambda z:z[0]) if w[4]=="Gene"]
print("gene_x0s:", [round(v,1) for v in gx])
for w in words:
    if w[4]=="GBP5":
        print("  nearest gene x0:", min(gx, key=lambda v: abs(w[0]-v)))
