
import pymupdf, json, hashlib, os
paths = {
 "schoggins2011": r"<LOCAL_USER_DIR>",
 "schoggins2014": r"<LOCAL_USER_DIR>",
}
for k,p in paths.items():
    d = pymupdf.open(p)
    print("="*20, k, "pages:", d.page_count)
    print("metadata:", d.metadata)
    for i in range(min(3, d.page_count)):
        t = d[i].get_text().strip().replace("\n"," | ")[:400]
        print(f"  p{i+1}: {t}")
    d.close()
