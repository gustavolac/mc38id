#!/usr/bin/env python3
"""Exploratory: relationship between MC38 lineage B and MCA205 from alignments (pileup matrix).

Usage: b_mca205_vaf.py <matrix.tsv> <columns.txt> <mgp.pos> <class_dir> <output_prefix>
  <matrix.tsv>, <columns.txt>, <mgp.pos>   written by pileup_matrix.sh
  <class_dir>                              holds class_BM.tsv, class_Bp.tsv, class_Mp.tsv, class_CT26.tsv
                                           (written by b_mca205_sets.py)
Outputs (<p> = output prefix):
  <p>.classes.tsv     sample x class: evaluable sites (depth>=15), detected sites (alt>=3 and VAF>=0.05), VAF
  <p>.sites.tsv       per class site: depth,alt in each sample
  <p>.sharing.tsv     pairs: of the sites mutated in A and evaluable in B, how many B carries (alt>=2)
  <p>.candidates.tsv  candidate somatic sites (not in MGP; >=1 sample with depth>=15, alt>=5, VAF>=0.20; >=3 samples
                      with depth>=10 and no alternate read), with the samples that carry them and depth,alt per sample
This script reads the whole matrix (several GB for about 50 samples); it is slow but uses little memory."""
import sys, statistics as st
mat, cols, mgpf, cdir, pre = sys.argv[1:6]
S = [l.strip() for l in open(cols) if l.strip()]; n = len(S)
mgp = set(tuple(l.split()[:2]) for l in open(mgpf))
cls = {}
for c in ("BM", "Bp", "Mp", "CT26"):
    for l in open(f"{cdir}/class_{c}.tsv"):
        f = l.split()
        if len(f) >= 4: cls[(f[0], f[1], f[2], f[3])] = c
DP, DPN = 15, 10
ev = {}; det = {}; vafs = {}
share_n = [[0]*n for _ in range(n)]; share_k = [[0]*n for _ in range(n)]
fs = open(pre + ".sites.tsv", "w"); fs.write("class\tsite\t" + "\t".join(S) + "\n")
fn = open(pre + ".candidates.tsv", "w"); fn.write("site\tn_mut\tn_eval\tn_zero\tsamples_mut\t" + "\t".join(S) + "\n")
for l in open(mat):
    f = l.rstrip("\n").split("\t")
    ch, pos, ref, alts = f[0], f[1], f[2], f[3].split(",")
    ads = [x.split(",") for x in f[4:4+n]]
    for ai, alt in enumerate(alts):
        if alt == "<*>" or len(alt) != 1 or len(ref) != 1: continue
        ra = []
        for a in ads:
            try: r = int(a[0]); v = int(a[ai+1]); d = sum(int(x) for x in a if x != ".")
            except (ValueError, IndexError): r = v = d = 0
            ra.append((d, v))
        key = (ch, pos, ref, alt); c = cls.get(key)
        if c:
            fs.write(f"{c}\t{ch}:{pos}:{ref}>{alt}\t" + "\t".join(f"{d},{v}" for d, v in ra) + "\n")
            for i, (d, v) in enumerate(ra):
                if d >= DP:
                    ev[(i, c)] = ev.get((i, c), 0) + 1; vafs.setdefault((i, c), []).append(v / d)
                    if v >= 3 and v / d >= 0.05: det[(i, c)] = det.get((i, c), 0) + 1
        if (ch, pos) in mgp: continue
        mut = [i for i, (d, v) in enumerate(ra) if d >= DP and v >= 5 and v / d >= 0.20]
        if not mut: continue
        zero = sum(1 for d, v in ra if d >= DPN and v == 0)
        if zero < 3: continue  # requires at least 3 clean samples (removes germline variants and recurrent artefacts)
        aval = [i for i, (d, v) in enumerate(ra) if d >= DP]
        fn.write(f"{ch}:{pos}:{ref}>{alt}\t{len(mut)}\t{len(aval)}\t{zero}\t" + ",".join(S[i] for i in mut) + "\t" + "\t".join(f"{d},{v}" for d, v in ra) + "\n")
        for a in mut:
            for b in aval:
                share_n[a][b] += 1
                if ra[b][1] >= 2: share_k[a][b] += 1
fs.close(); fn.close()
with open(pre + ".classes.tsv", "w") as o:
    o.write("sample\tclass\tevaluable\tdetected\tfraction\tvaf_median_all\tvaf_q1_det\tvaf_median_det\tvaf_q3_det\n")
    for i, s in enumerate(S):
        for c in ("BM", "Bp", "Mp", "CT26"):
            e = ev.get((i, c), 0); k = det.get((i, c), 0); v = sorted(vafs.get((i, c), [])); vd = [x for x in v if x >= 0.05]
            q = (lambda p: f"{vd[int(p*(len(vd)-1))]:.3f}") if vd else (lambda p: "NA")
            o.write(f"{s}\t{c}\t{e}\t{k}\t{(k/e if e else 0):.3f}\t{(st.median(v) if v else 0):.3f}\t{q(.25)}\t{q(.5)}\t{q(.75)}\n")
with open(pre + ".sharing.tsv", "w") as o:
    o.write("A_mutated\tB\tA_sites_evaluable_in_B\tB_with_alt\tfraction\n")
    for a in range(n):
        for b in range(n):
            if share_n[a][b]: o.write(f"{S[a]}\t{S[b]}\t{share_n[a][b]}\t{share_k[a][b]}\t{share_k[a][b]/share_n[a][b]:.3f}\n")
