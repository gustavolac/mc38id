#!/usr/bin/env python3
"""Exploratory: pairwise sharing of candidate somatic mutations WITHOUT any filter between lineages.
Input: <prefix>.candidates.tsv of b_mca205_vaf.py (sites outside MGP with >=1 mutated sample [depth>=15, alt>=5,
VAF>=0.20] and >=3 clean samples).
For each pair of groups (X, Y): of the mutations called in samples of X and covered (depth>=15) in samples of Y,
how many are present in Y (alt>=3 and VAF>=0.05). Summed over pairs of samples; within a group, over pairs of
different samples.

Usage: pairwise_sharing.py <candidates.tsv> [output.tsv]
Output (stdout, and the file if given): one row per group, present/covered (fraction) for each group.
Only the positions of the columns are used (5 leading columns, then one depth,alt column per sample named in the
header), so files written with the earlier column names are read as well."""
import sys, collections
L = {"A": ["ERR10322283", "ERR10322284", "ERR10322285", "ERR10322286", "ERR1422175"], "B": ["DRR1118908", "SRR11171671", "SRR25114066", "SRR27286602"],
     "C": ["SRR16611300", "SRR16611305"], "D": ["SRR13594949", "SRR13594947"], "CT26": ["DRR1000054", "SRR11602092"],
     "normal": ["ERR10321488", "ERR10322287", "ERR1422168"]}
rows = [l.rstrip("\n").split("\t") for l in open(sys.argv[1])]; H = rows[0][5:]; ix = {s: i for i, s in enumerate(H)}
n = collections.Counter(); k = collections.Counter(); nmut = collections.defaultdict(set)
for r in rows[1:]:
    dv = {}
    for g, ss in L.items():
        for s in ss:
            d, v = map(int, r[5 + ix[s]].split(",")); dv[s] = (d, v)
    for ga, sa in L.items():
        for a in sa:
            d, v = dv[a]
            if not (d >= 15 and v >= 5 and v / d >= 0.20): continue
            nmut[ga].add(r[0])
            for gb, sb in L.items():
                for b in sb:
                    if b == a: continue
                    d2, v2 = dv[b]
                    if d2 < 15: continue
                    n[(ga, gb)] += 1
                    if v2 >= 3 and v2 / d2 >= 0.05: k[(ga, gb)] += 1
ks = list(L); out = ["called_in\tn_sites_called\t" + "\t".join(ks)]
for a in ks:
    if a == "normal": continue
    out.append(f"{a}\t{len(nmut[a])}\t" + "\t".join(f"{k[(a,b)]}/{n[(a,b)]} ({(k[(a,b)]/n[(a,b)] if n[(a,b)] else 0):.1%})" for b in ks))
print("\n".join(out))
if len(sys.argv) > 2: open(sys.argv[2], "w").write("\n".join(out) + "\n")
