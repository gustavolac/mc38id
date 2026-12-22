#!/usr/bin/env python3
"""Exploratory, discovery round 3: splits the mutations of lineage B and of MCA205 into the common trunk (BM),
the B branch (Bp) and the MCA205 branch (Mp), and keeps the CT26 mutations common to two CT26 samples.
Present = depth>=15, alt>=3, fraction>=0.10; absent = depth>=15 and alt==0; anything else is not evaluable.
A site is dropped when it is present in any sample outside the B, MCA205 and CT26 reference samples.

Usage: b_mca205_sets.py <dir>
  <dir> must hold matrix.tsv, columns.txt (pileup_matrix.sh) and sample_<sample>.tsv for the eight reference
  samples listed below (private_mutations.py).
Output: <dir>/class_BM.tsv, class_Bp.tsv, class_Mp.tsv, class_CT26.tsv (chrom pos ref alt name) and, on stdout,
the size of each set with its C>A and C>T percentages."""
import sys, glob, collections
d = sys.argv[1]
cols = [l.strip() for l in open(d + "/columns.txt")]; ix = {c: i for i, c in enumerate(cols)}
B = ["DRR1118908", "SRR11171671", "SRR25114066", "SRR27286602"]; Mc = ["SRR18268268", "SRR30315322"]; CT = ["DRR1000054", "SRR11602092"]
cand = set()
for s in B + Mc + CT:
    for l in open("%s/sample_%s.tsv" % (d, s)):
        c = l.split(); cand.add((c[0], c[1], c[2], c[3]))
pos = set((c[0], c[1]) for c in cand)
out = collections.defaultdict(list); K = {"C>A": "C>A", "G>T": "C>A", "C>T": "C>T", "G>A": "C>T"}
for l in open(d + "/matrix.tsv"):
    c = l.rstrip("\n").split("\t")
    if (c[0], c[1]) not in pos: continue
    alts = c[3].split(",")
    ads = [[0 if x in (".", "") else int(x) for x in a.split(",")] for a in c[4:]]
    tot = [sum(a) for a in ads]
    for j, al in enumerate(alts):
        if (c[0], c[1], c[2], al) not in cand: continue
        def st(s):
            i = ix[s]; a = ads[i][1 + j] if len(ads[i]) > 1 + j else 0
            if tot[i] < 15: return "N"
            return "P" if a >= 3 and a / tot[i] >= 0.10 else "A" if a == 0 else "N"
        b = [st(s) for s in B]; m = [st(s) for s in Mc]; t = [st(s) for s in CT]
        others = [st(s) for s in cols if s not in B + Mc + CT]
        site = (c[0], c[1], c[2], al)
        if "P" in others: continue
        if b.count("P") >= 3 and "A" not in b and m.count("P") == 2 and "P" not in t: out["BM"].append(site)
        elif b.count("P") >= 3 and "A" not in b and m.count("A") == 2 and "P" not in t: out["Bp"].append(site)
        elif m.count("P") == 2 and b.count("A") >= 3 and "P" not in b and "P" not in t: out["Mp"].append(site)
        elif t.count("P") == 2 and "P" not in b + m: out["CT26"].append(site)
for k, L in out.items():
    sp = collections.Counter(K.get(x[2] + ">" + x[3], "other") for x in L)
    print(k, len(L), "C>A %.0f%%" % (100 * sp["C>A"] / len(L)), "C>T %.0f%%" % (100 * sp["C>T"] / len(L)))
    with open("%s/class_%s.tsv" % (d, k), "w") as f:
        for x in L: f.write("%s %s %s %s %s:%s:%s:%s>%s\n" % (x[0], x[1], x[2], x[3], k, x[0], x[1], x[2], x[3]))
