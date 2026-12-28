# -*- coding: utf-8 -*-
import json, os, re
BASE = r"<WORKSPACE>\analysis\flagship_v2_20261219\wp3_multivirus_validation\layer3_crossvirus"
d = json.load(open(os.path.join(BASE,"s5_tmp_rows.json"), encoding="utf-8"))
r14 = d["rows14"]
print("records page7 y 200-205:")
for r in r14:
    if r["page"]==7 and 199 <= r["y"] <= 206:
        print("  ", r)
