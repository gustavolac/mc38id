#!/usr/bin/env python3
"""Exploratory: mutations per sample and pairwise sharing, from the pileup matrix.
A mutation of a sample: depth>=15, alt>=5, VAF>=vmin in that sample; alt count 0 in each of the 3 normal samples,
all three with depth>=15; not a Mouse Genomes Project site; single-base substitution.
For each pair (i, j): how many of the mutations of i are present in j (alt>=3, fraction>=0.10) among those
evaluable in j (depth>=15).

Usage: private_mutations.py <dir> [vmin]      (vmin defaults to 0.20)
  <dir> must hold matrix.tsv, columns.txt and mgp.pos (written by pileup_matrix.sh).
Output: the pairwise table on stdout (header: sample, n, percentage of C>A / C>T / T>C, then one column per
sample with present/evaluable) and one file <dir>/sample_<sample>.tsv per sample (chrom pos ref alt name).
The three normal C57BL/6 samples (NORM) are fixed accessions and must be among the columns."""
import sys
from collections import defaultdict
d = sys.argv[1]; vmin = float(sys.argv[2]) if len(sys.argv) > 2 else 0.20
cols = [l.strip() for l in open(d + "/columns.txt")]
mgp = set(tuple(l.split()) for l in open(d + "/mgp.pos"))
NORM = ["ERR10321488", "ERR10322287", "ERR1422168"]; ix = {c: i for i, c in enumerate(cols)}
S = [c for c in cols if c not in NORM]
own = defaultdict(list)
K = {"C>A": "C>A", "G>T": "C>A", "C>T": "C>T", "G>A": "C>T", "C>G": "C>G", "G>C": "C>G", "T>A": "T>A", "A>T": "T>A", "T>C": "T>C", "A>G": "T>C", "T>G": "T>G", "A>C": "T>G"}
for l in open(d + "/matrix.tsv"):
    c = l.rstrip("\n").split("\t")
    if len(c[2]) != 1 or (c[0], c[1]) in mgp: continue
    alts = c[3].split(",")
    ads = [[0 if x in (".", "") else int(x) for x in a.split(",")] for a in c[4:]]
    tot = [sum(a) for a in ads]
    if not all(tot[ix[n]] >= 15 for n in NORM): continue
    for j, al in enumerate(alts):
        if len(al) != 1: continue
        a = [(x[1 + j] if len(x) > 1 + j else 0) for x in ads]
        if any(a[ix[n]] for n in NORM): continue
        for s in S:
            i = ix[s]
            if tot[i] >= 15 and a[i] >= 5 and a[i] / tot[i] >= vmin:
                own[s].append((c[0], c[1], c[2], al, a, tot))
print("sample\tn\tC>A\tC>T\tT>C\t" + "\t".join(S))
for s in S:
    L = own[s]; sp = defaultdict(int)
    for x in L: sp[K[x[2] + ">" + x[3]]] += 1
    row = []
    for t in S:
        i = ix[t]; av = [x for x in L if x[5][i] >= 15]
        row.append("%d/%d" % (sum(1 for x in av if x[4][i] >= 3 and x[4][i] / x[5][i] >= 0.10), len(av)))
    n = max(1, len(L))
    print("%s\t%d\t%.0f%%\t%.0f%%\t%.0f%%\t%s" % (s, len(L), 100 * sp["C>A"] / n, 100 * sp["C>T"] / n, 100 * sp["T>C"] / n, "\t".join(row)))
    with open("%s/sample_%s.tsv" % (d, s), "w") as f:
        for x in L: f.write("%s %s %s %s S%s:%s:%s:%s>%s\n" % (x[0], x[1], x[2], x[3], s, x[0], x[1], x[2], x[3]))
