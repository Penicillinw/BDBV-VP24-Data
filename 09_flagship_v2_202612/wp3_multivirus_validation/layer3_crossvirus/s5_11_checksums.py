# -*- coding: utf-8 -*-
import csv, json, os, collections, hashlib
BASE = r"<WORKSPACE>\analysis\flagship_v2_20261219\wp3_multivirus_validation\layer3_crossvirus"
SETS = {"ISG17_FROZEN":["ISG15","MX1","MX2","OAS1","OAS2","IFIT1","IFIT2","IFIT3","BST2","RSAD2","USP18","STAT1","IRF7","IFI27","IFI6","DDX58","IFIH1"],
        "ISG17_ALT":["ISG15","MX1","MX2","OAS1","OAS2","OAS3","OASL","IFIT1","IFIT2","IFIT3","IFITM1","IFITM3","RSAD2","IFI44","IFI44L","STAT1","DDX58"],
        "DELTA6":["IFNAR1","IFNAR2","IFNLR1","IL10RB","ISG15","MX1"]}
rows=list(csv.DictReader(open(os.path.join(BASE,"s5_long_all.tsv"),encoding="utf-8"),delimiter="\t"))
for r in rows: r["rank"]=int(r["rank"]); r["rep"]=float(r["replication_pct_or_value"])
by=collections.defaultdict(list)
for r in rows: by[r["screen_key"]].append(r)
out=[]
for sk in sorted(by):
    gl={}
    for r in sorted(by[sk], key=lambda x:x["rank"]):
        if r["gene"] and r["is_control_construct"]!="True" and r["gene"] not in gl: gl[r["gene"]]=r
    uni=sorted(gl, key=lambda g: gl[g]["rank"])
    for i,g in enumerate(uni[:30]):
        out.append({"screen_key":sk,"table_rank_within_top30":i+1,"gene":g,
                    "replication_pct_or_value":gl[g]["replication_pct_or_value"],
                    "z_score":gl[g]["z_score"],"library_n":gl[g]["library_n"],
                    "in_ISG17_FROZEN": g in SETS["ISG17_FROZEN"], "in_ISG17_ALT": g in SETS["ISG17_ALT"],
                    "in_DELTA6": g in SETS["DELTA6"]})
with open(os.path.join(BASE,"s5_top30_hits.tsv"),"w",newline="",encoding="utf-8") as f:
    w=csv.DictWriter(f,fieldnames=list(out[0].keys()),delimiter="\t"); w.writeheader(); w.writerows(out)
print("top30 rows:", len(out))

files=["s5_sources.json","s5_extraction_audit.json","s5_results.json","s5_long_all.tsv",
   "s5_long_2011_tables2to10.tsv","s5_long_2014_table1_dsDNA_ssRNA.tsv","s5_long_2014_table2_negssRNA.tsv",
   "s5_wide_replication.tsv","s5_wide_z.tsv","s5_wide_rank.tsv","s5_screen_manifest.tsv",
   "s5_screen_level_stats.tsv","s5_panel_member_ranks.tsv","s5_member_summary.tsv","s5_summary.tsv",
   "s5_top30_hits.tsv","s5_00_sources.py","s5_01_structure.py","s5_02_extract.py","s5_07_stats.py",
   "s5_09_member_summary.py","s5_10_robustness.py",
   "downloads/schoggins/schoggins2011_SI_MOESM229.pdf","downloads/schoggins/schoggins2014_SI_MOESM15.pdf"]
def sha(p):
    h=hashlib.sha256()
    with open(p,'rb') as f:
        for b in iter(lambda: f.read(1<<20), b''): h.update(b)
    return h.hexdigest()
lines=[]
for fn in files:
    p=os.path.join(BASE,fn)
    if not os.path.exists(p): print("MISSING", fn); continue
    lines.append("%s  %s  (%d B)" % (sha(p), fn, os.path.getsize(p)))
open(os.path.join(BASE,"s5_SHA256SUMS.txt"),"w",encoding="utf-8").write("\n".join(lines)+"\n")
print("\n".join(lines))
