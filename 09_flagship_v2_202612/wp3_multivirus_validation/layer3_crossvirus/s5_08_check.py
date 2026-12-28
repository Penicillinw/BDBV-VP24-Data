# -*- coding: utf-8 -*-
import csv, os, collections, numpy as np
from scipy import stats
BASE = r"<WORKSPACE>\analysis\flagship_v2_20261219\wp3_multivirus_validation\layer3_crossvirus"
rows=list(csv.DictReader(open(os.path.join(BASE,"s5_long_all.tsv"),encoding="utf-8"),delimiter="\t"))
ISG17_FR=["ISG15","MX1","MX2","OAS1","OAS2","IFIT1","IFIT2","IFIT3","BST2","RSAD2","USP18","STAT1","IRF7","IFI27","IFI6","DDX58","IFIH1"]
by=collections.defaultdict(list)
for r in rows: by[r["screen_key"]].append(r)
sk="S2011_T2_HCV_Huh-7.5_cells"
rr=by[sk]
gl={}
for r in sorted(rr, key=lambda x:int(x["rank"])):
    if r["gene"] and r["gene"] not in gl: gl[r["gene"]]=r
uni=[g for g in gl if gl[g]["is_control_construct"]!="True"]
vals=np.array([float(gl[g]["replication_pct_or_value"]) for g in uni])
mask=np.array([g in ISG17_FR for g in uni])
n1=int(mask.sum()); N=len(uni)
u2=stats.mannwhitneyu(vals[mask], vals[~mask], alternative="two-sided", method="asymptotic")
u1=stats.mannwhitneyu(vals[mask], vals[~mask], alternative="less", method="asymptotic")
ug=stats.mannwhitneyu(vals[mask], vals[~mask], alternative="greater", method="asymptotic")
print("n1",n1,"N",N)
print("mean set %.2f  mean bg %.2f" % (vals[mask].mean(), vals[~mask].mean()))
print("U2 stat %.1f  p2 %.4g" % (u2.statistic, u2.pvalue))
print("U1 less stat %.1f p %.4g" % (u1.statistic, u1.pvalue))
print("U1 greater stat %.1f p %.4g" % (ug.statistic, ug.pvalue))
print("AUC = U/(n1*n0) = %.4f" % (u2.statistic/(n1*(N-n1))))
# manual AUC via pairwise
sub=vals[mask][:,None]; bg=vals[~mask][None,:]
auc_manual=((sub<bg).sum()+0.5*(sub==bg).sum())/(n1*(N-n1))
print("manual AUC(P(set<bg)) = %.4f" % auc_manual)
print("from screen stats tsv:")
st=list(csv.DictReader(open(os.path.join(BASE,"s5_screen_level_stats.tsv"),encoding="utf-8"),delimiter="\t"))
for e in st:
    if e["screen_key"]==sk and e["gene_set"]=="ISG17_FROZEN":
        print({k:e[k] for k in ["auc","mean_rep_set","mean_rep_background","p_mwu_two_sided","p_mwu_one_sided_enrich","q_bh_mwu_one_sided","n_set_in_top30","expected_in_top30","top30_hypergeom_p_enrich","q_bh_top30","members_present"]})
