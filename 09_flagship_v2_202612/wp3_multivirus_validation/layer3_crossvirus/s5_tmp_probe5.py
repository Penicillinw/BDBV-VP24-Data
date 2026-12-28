
import pymupdf
P14 = r"<WORKSPACE>\analysis\flagship_v2_20261219\wp3_multivirus_validation\layer3_crossvirus\downloads\schoggins\schoggins2014_SI_MOESM15.pdf"
P11 = r"<WORKSPACE>\analysis\flagship_v2_20261219\wp3_multivirus_validation\layer3_crossvirus\downloads\schoggins\schoggins2011_SI_MOESM229.pdf"
d = pymupdf.open(P14)
print("### 2014 p1 text (caption region y<160)")
print(d[0].get_text(clip=pymupdf.Rect(0,0,613,165)))
print("### 2014 p5 text after table (y>410)")
print(d[4].get_text(clip=pymupdf.Rect(0,410,613,792)))
print("### 2014 p10 text after table (y>390)")
print(d[9].get_text(clip=pymupdf.Rect(0,390,613,792)))
print("### 2014 p11 first 2000 chars")
print(d[10].get_text()[:2200])
d.close()
d2 = pymupdf.open(P11)
print("### 2011 p34 first 1500 chars")
print(d2[33].get_text()[:1500])
print("### 2011 p15 text")
print(d2[14].get_text()[:1500])
print("### 2011 p33 tail (y>700)")
print(d2[32].get_text(clip=pymupdf.Rect(0,700,613,792))[:800])
d2.close()
