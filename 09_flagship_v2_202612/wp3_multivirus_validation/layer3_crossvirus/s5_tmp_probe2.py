
import pymupdf, sys
P14 = r"<WORKSPACE>\analysis\flagship_v2_20261219\wp3_multivirus_validation\layer3_crossvirus\downloads\schoggins\schoggins2014_SI_MOESM15.pdf"
P11 = r"<WORKSPACE>\analysis\flagship_v2_20261219\wp3_multivirus_validation\layer3_crossvirus\downloads\schoggins\schoggins2011_SI_MOESM229.pdf"
d14 = pymupdf.open(P14)
w = d14[1].get_text("words")
print("#### 2014 p2 n_words:", len(w))
for x0,y0,x1,y1,tok,b,l,n in w[:70]:
    print(round(x0,1), round(y0,1), round(x1,1), round(y1,1), repr(tok))
print("y-range:", min(t[1] for t in w), max(t[3] for t in w), "x-range:", min(t[0] for t in w), max(t[2] for t in w))
d14.close()
d11 = pymupdf.open(P11)
print("#### 2011 per-page first 110 chars")
for i in range(d11.page_count):
    t = d11[i].get_text().strip().replace("\n"," / ")
    print("p%02d:" % (i+1), t[:110])
d11.close()
