#!/usr/bin/env python3
"""Exploratory: candidate somatic sites (<prefix>.candidates.tsv of b_mca205_vaf.py) by presence in three groups:
Osaka (PRJDB15767), standard MCA205 (8 studies) and the MC38-B reference samples.
Group state: 'present' = >=80% of the evaluable samples (depth>=15) with alt>=3 and VAF>=0.05; 'absent' = all
evaluable samples with 0 alternate reads; 'low_cov' = fewer than half of the samples (minimum 2) evaluable;
'partial' = anything else.

Usage: three_group_sharing.py <candidates.tsv>
Output on stdout: one row per combination of states, with the number of sites.
Only the positions of the columns are used (5 leading columns, then one depth,alt column per sample named in the
header), so files written with the earlier column names are read as well."""
import sys, collections
L=[l.rstrip("\n").split("\t") for l in open(sys.argv[1])]; H=L[0][5:]; ix={s:i for i,s in enumerate(H)}
G={"Osaka":["DRR464103","DRR464104"],
   "MCA205standard":["SRR14878095","SRR14878096","SRR22135544","SRR22135545","SRR8618113","SRR8618114","SRR18268260","SRR18268273","SRR14421589","SRR14421590","SRR15738869","SRR15738870","SRR30315326","SRR30315327","SRR18268268","SRR30315322"],
   "MC38-B":["DRR1118908","SRR11171671","SRR25114066","SRR27286602"]}
def dv(r,s): d,v=map(int,r[5+ix[s]].split(",")); return d,v
def st(r,g):
    ev=[s for s in g if dv(r,s)[0]>=15]
    if len(ev)<max(2,len(g)//2): return "low_cov"
    car=[s for s in ev if dv(r,s)[1]>=3 and dv(r,s)[1]/dv(r,s)[0]>=0.05]
    if len(car)>=0.8*len(ev): return "present"
    if all(dv(r,s)[1]==0 for s in ev): return "absent"
    return "partial"
c=collections.Counter(tuple(st(r,G[k]) for k in G) for r in L[1:])
print("\t".join(G)+"\tn_sites")
for k,v in sorted(c.items(), key=lambda x:-x[1]): print(*k,v,sep="\t")
