#!/usr/bin/env python3
"""Study-by-study table from the output of mc38id.py.

Usage: study_table.py <mc38id.tsv> <manifest.tsv> <provenance.tsv> <output_prefix>
  <mc38id.tsv>      one line per run (mc38id.py without --long)
  <manifest.tsv>    run manifest of the archive search, tab-separated: run accession in column 1, study accession in
                    column 2, library strategy in column 3, sample title in column 8
  <provenance.tsv>  one line per study, with header: study, source_label, pmid, year, institution, country, title
Outputs: <prefix>.runs.tsv (one line per run of the manifest) and <prefix>.studies.tsv (one line per study; the
study verdict is the single non-negative run verdict, or several:<...> when runs disagree)."""
import sys, csv, collections
mid, man, prov, pref = sys.argv[1:5]
meta = {}
for l in open(man):
    c = l.rstrip("\n").split("\t"); meta[c[0]] = (c[1], c[2], c[7] if len(c) > 7 else "")
P = {r["study"]: r for r in csv.DictReader(open(prov), delimiter="\t")}
R = list(csv.DictReader(open(mid), delimiter="\t"))
E = collections.defaultdict(list); outside = []
with open(pref + ".runs.tsv", "w") as f:
    f.write("run\tstudy\tstrategy\tsample_title\t" + "\t".join(k for k in R[0] if k != "sample") + "\n")
    for r in R:
        m = meta.get(r["sample"])
        if m is None: outside.append((r["sample"], r["verdict"])); continue
        E[m[0]].append((r, m)); f.write("\t".join([r["sample"], m[0], m[1], m[2]] + [r[k] for k in r if k != "sample"]) + "\n")
NEG = ("insufficient_coverage", "none_detected")
def drv(L):
    d = set()
    for r, m in L:
        for k in ("Ptpn11_G503V", "Kras_G13R", "Kras_G12C", "Kras_G12D+V8M"):
            a, n = map(int, r[k].split("/"))
            if a >= 3 and a / n >= 0.1: d.add(k)
    return ";".join(sorted(d))
cv = collections.Counter()
with open(pref + ".studies.tsv", "w") as f:
    f.write("study\tn_runs_sampled\tverdict\trun_verdicts\tA_branch\tdrivers_seen\tstrain\tdeclared_source\tpmid\tyear\tinstitution\tcountry\ttitle\n")
    for e, L in sorted(E.items()):
        cg = collections.Counter(r["verdict"] for r, m in L); pos = sorted(g for g in cg if g not in NEG)
        v = pos[0] if len(pos) == 1 else "several:" + ",".join(pos) if pos else "none_detected" if "none_detected" in cg else "insufficient_coverage"
        cv[v] += 1; p = P.get(e, {})
        st = collections.Counter(r["strain"] for r, m in L if r["strain"] != "-").most_common(1)
        f.write("\t".join([e, str(len(L)), v, ";".join("%s:%d" % x for x in cg.most_common()),
                           ";".join("%s:%d" % x for x in collections.Counter(r["A_branch"] for r, m in L if r["A_branch"]).most_common()),
                           drv(L), st[0][0] if st else "-", p.get("source_label", ""), p.get("pmid", ""), p.get("year", ""), p.get("institution", ""), p.get("country", ""), p.get("title", "")]) + "\n")
print("studies:", len(E)); [print("%4d %s" % (n, k)) for k, n in cv.most_common()]
print("outside the manifest (controls/local samples):", len(outside), collections.Counter(v for _, v in outside).most_common())
