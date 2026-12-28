
import pymupdf
P11 = r"<WORKSPACE>\analysis\flagship_v2_20261219\wp3_multivirus_validation\layer3_crossvirus\downloads\schoggins\schoggins2011_SI_MOESM229.pdf"
d = pymupdf.open(P11)
pg = d[15]
print("page size:", pg.rect)
w = pg.get_text("words")
print("n_words:", len(w))
for x0,y0,x1,y1,tok,b,l,n in w[:120]:
    print(round(x0,1), round(y0,1), round(x1,1), round(y1,1), repr(tok), "blk",b,"ln",l,"wd",n)
print("--- plain text first 1500 chars ---")
print(pg.get_text()[:1500])
