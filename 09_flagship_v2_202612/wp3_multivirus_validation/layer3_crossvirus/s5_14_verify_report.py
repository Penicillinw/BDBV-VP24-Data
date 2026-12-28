# -*- coding: utf-8 -*-
import csv, json, os, hashlib, collections
BASE = r"<WORKSPACE>\analysis\flagship_v2_20261219\wp3_multivirus_validation\layer3_crossvirus"
rows=list(csv.DictReader(open(os.path.join(BASE,"s5_long_all.tsv"),encoding="utf-8"),delimiter="\t"))
r11=[r for r in rows if r["paper"]=="Schoggins2011"]; r14=[r for r in rows if r["paper"]=="Schoggins2014"]
print("rows total/2011/2014:", len(rows), len(r11), len(r14), "distinct genes:", len({r["gene"] for r in rows if r["gene"]}))
aud=json.load(open(os.path.join(BASE,"s5_extraction_audit.json"),encoding="utf-8"))
print("triples:", aud["independent_verification"]["triples_verified"], aud["independent_verification"]["triples_checked"])
print("screens:", len(aud["screens"]), "all mono:", all(s["replication_monotonic_non_decreasing"] for s in aud["screens"].values()))
st=list(csv.DictReader(open(os.path.join(BASE,"s5_screen_level_stats.tsv"),encoding="utf-8"),delimiter="\t"))
for s in ["ISG17_FROZEN","ISG17_ALT","DELTA6"]:
    e=[x for x in st if x["gene_set"]==s and x["status"]=="TESTED"]
    q2=[float(x["q_bh_mwu_two_sided"]) for x in e]; q30=[float(x["q_bh_top30"]) for x in e]
    print("%-13s n_screens=%d min_q2=%.4g min_q_top30=%.4g n_q2<0.05=%d n_q30<0.05=%d top30=%d" % (
        s, len(e), min(q2), min(q30), sum(1 for q in q2 if q<0.05), sum(1 for q in q30 if q<0.05),
        sum(int(x["n_set_in_top30"]) for x in e)))
res=json.load(open(os.path.join(BASE,"s5_results.json"),encoding="utf-8"))
print("mean AUCs:", {k: v["mean_auc"] for k,v in res["summary_overall"].items()})
print("MIN AUC VV:", [ (x["screen_key"],x["auc"]) for x in st if x["gene_set"]=="ISG17_FROZEN" and x["screen_key"]=="S2014_T1_VV"])
print("RSAD2 absent count:", [m for m in res["member_coverage"]["ISG17_FROZEN"]["per_member"].items() if m[0]=="RSAD2"])
print("DELTA6 coverage:", {k:v["n_screens_present"] for k,v in res["member_coverage"]["DELTA6"]["per_member"].items()})
go11=list(csv.DictReader(open(os.path.join(BASE,"s5_go_2011_table11.tsv"),encoding="utf-8"),delimiter="\t"))
go14=list(csv.DictReader(open(os.path.join(BASE,"s5_go_2014_table3.tsv"),encoding="utf-8"),delimiter="\t"))
print("GO11 n=",len(go11), " GO14 terms=", len({r["go_id"] for r in go14}), " cells=", len(go14))
# checksum refresh including GO + report
files=["s5_sources.json","s5_extraction_audit.json","s5_results.json","s5_long_all.tsv",
   "s5_long_2011_tables2to10.tsv","s5_long_2014_table1_dsDNA_ssRNA.tsv","s5_long_2014_table2_negssRNA.tsv",
   "s5_wide_replication.tsv","s5_wide_z.tsv","s5_wide_rank.tsv","s5_screen_manifest.tsv",
   "s5_screen_level_stats.tsv","s5_panel_member_ranks.tsv","s5_member_summary.tsv","s5_summary.tsv",
   "s5_top30_hits.tsv","s5_go_2011_table11.tsv","s5_go_2014_table3.tsv",
   "WP3_3_S5_ADDENDUM.md",
   "s5_00_sources.py","s5_01_structure.py","s5_02_extract.py","s5_07_stats.py","s5_09_member_summary.py",
   "s5_10_robustness.py","s5_11_checksums.py","s5_13_go_tables.py",
   "downloads/schoggins/schoggins2011_SI_MOESM229.pdf","downloads/schoggins/schoggins2014_SI_MOESM15.pdf"]
def sha(p):
    h=hashlib.sha256()
    with open(p,'rb') as f:
        for b in iter(lambda: f.read(1<<20), b''): h.update(b)
    return h.hexdigest()
lines=[]
for fn in files:
    p=os.path.join(BASE,fn)
    if not os.path.exists(p): print("MISSING",fn); continue
    lines.append("%s  %s  (%d B)" % (sha(p), fn, os.path.getsize(p)))
open(os.path.join(BASE,"s5_SHA256SUMS.txt"),"w",encoding="utf-8").write("\n".join(lines)+"\n")
print("checksums written:", len(lines), "files")
