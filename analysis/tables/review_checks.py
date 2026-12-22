#!/usr/bin/env python3
"""Exploratory: calculations requested by the reviewers.

Usage: review_checks.py <b_mca205.sharing.tsv> <final.runs.tsv> <final.studies.tsv>
  1 <prefix>.sharing.tsv of b_mca205_vaf.py (current or earlier column names)
  2, 3 final.runs.tsv and final.studies.tsv written by paper_numbers.py
Output on stdout, sections A to F: pairwise sharing before any filter between lineages; per-run fraction of the
own set and of the other sets; sensitivity of the study counts to the detection threshold; country by lineage;
expression medians; counts checked."""
import sys, csv, collections, statistics as st
SHF, RUNF, STUF = sys.argv[1:4]; rd = lambda f: list(csv.DictReader(open(f), delimiter="\t"))
# column names written by the first version of b_mca205_vaf.py (existing result files) -> current names
OLD_SHARING = {"A_mutada": "A_mutated", "sitios_A_avaliaveis_em_B": "A_sites_evaluable_in_B", "B_com_alt": "B_with_alt", "fracao": "fraction"}
rd_sharing = lambda f: [{OLD_SHARING.get(k, k): v for k, v in r.items()} for r in rd(f)]
print("== A. PAIRWISE SHARING BEFORE ANY FILTER BETWEEN LINEAGES (sharing table of b_mca205_vaf.py)")
L = {"A": ["ERR10322283", "ERR10322284", "ERR10322285", "ERR10322286", "ERR1422175"], "B": ["DRR1118908", "SRR11171671", "SRR25114066", "SRR27286602"],
     "C": ["SRR16611300", "SRR16611305"], "D": ["SRR13594949", "SRR13594947"], "CT26": ["DRR1000054", "SRR11602092"],
     "MCA205": ["SRR18268268", "SRR30315322", "SRR8618113", "SRR14878095", "SRR22135544"], "normal": ["ERR10321488", "ERR10322287", "ERR1422168"]}
who = {s: k for k, v in L.items() for s in v}
agg = collections.defaultdict(lambda: [0, 0]); per = collections.defaultdict(list)
for r in rd_sharing(SHF):
    a, b = r["A_mutated"], r["B"]
    if a == b or a not in who or b not in who: continue
    k = (who[a], who[b]); agg[k][0] += int(r["A_sites_evaluable_in_B"]); agg[k][1] += int(r["B_with_alt"]); per[k].append(float(r["fraction"]))
ks = ["A", "B", "C", "D", "CT26", "MCA205", "normal"]
print("mutations called in (row) present in (column): with_alt/evaluable (fraction)")
for a in ks:
    if a == "normal": continue
    print(a, *[f"{b}: {agg[(a,b)][1]}/{agg[(a,b)][0]} ({(agg[(a,b)][1]/agg[(a,b)][0] if agg[(a,b)][0] else 0):.1%})" for b in ks], sep="\t")
R = rd(RUNF); E = rd(STUF)
fr = lambda x: (int(x.split("/")[0]), int(x.split("/")[1]))
own = {"MC38-A": "A_T", "MC38-B": "Bp", "MC38-C": "C", "MC38-D": "Q", "CT26": "CT26"}
print("\n== B. PER RUN: fraction of the own set and largest fraction of another set (>=10 evaluable sites)")
for v, c in own.items():
    rr = [r for r in R if r["verdict"] == v]; o = [fr(r[c])[0] / fr(r[c])[1] for r in rr if fr(r[c])[1] >= 10]
    f = []
    for r in rr:
        x = [fr(r[k])[0] / fr(r[k])[1] for k in own.values() if k != c and fr(r[k])[1] >= 10]
        if x: f.append((max(x), r["run"], r["study"]))
    f.sort(reverse=True)
    print(f"{v}: n={len(rr)}; own min {min(o):.1%} median {st.median(o):.1%} max {max(o):.1%}; <50%: {sum(1 for x in o if x<0.5)}; other median {st.median(x[0] for x in f):.1%} max {f[0][0]:.1%} ({f[0][1]}, {f[0][2]}); other>=10%: {sum(1 for x in f if x[0]>=0.10)} {[ (x[1],round(x[0],2)) for x in f if x[0]>=0.10][:8]}")
print("\n== C. SENSITIVITY TO THE THRESHOLD (studies with exactly one of the four lineages in >=1 run; >=10 sites)")
for t in (0.2, 0.3, 0.4, 0.5):
    S = collections.defaultdict(set)
    for r in R:
        for v, c in list(own.items())[:4]:
            d, n = fr(r[c])
            if n >= 10 and d / n >= t: S[r["study"]].add(v)
    c = collections.Counter(next(iter(s)) for s in S.values() if len(s) == 1)
    print(f"threshold {t:.0%}: " + ", ".join(f"{k} {c[k]}" for k in list(own)[:4]) + f"; with two or more: {sum(1 for s in S.values() if len(s)>1)}")
print("below threshold: studies without a lineage with any of the four between 15% and 30% in some run:")
neg = {e["study"] for e in E if e["verdict"] in ("none_detected", "insufficient_coverage")}
for r in R:
    if r["study"] in neg:
        for v, c in list(own.items())[:4]:
            d, n = fr(r[c])
            if n >= 10 and 0.15 <= d / n < 0.30: print("  ", r["study"], r["run"], v, r[c], f"{d/n:.1%}", r["mean_alt_fraction_x2"])
print("\n== D. COUNTRY x LINEAGE (studies)")
cc = collections.Counter((e["country"] or "?", e["verdict"].replace("(low_fraction)", "")) for e in E)
for co in sorted({k[0] for k in cc}, key=lambda x: -sum(v for k, v in cc.items() if k[0] == x))[:8]:
    print(f"  {co}: A {cc[(co,'MC38-A')]}, B {cc[(co,'MC38-B')]}, C {cc[(co,'MC38-C')]}, D {cc[(co,'MC38-D')]}")
print("\n== E. EXPRESSION: medians per verdict (RNA-Seq, housekeeping>=1000) and Krt8 in C per study")
G = ["Epcam", "Krt8", "Krt18", "Krt19", "Cdh1", "Vim", "Ptprc"]
ok = lambda r: r["strategy"] == "RNA-Seq" and r["housekeeping_depth"].replace(".", "").isdigit() and float(r["housekeeping_depth"]) >= 1000
for v in ("MC38-A", "MC38-B", "MC38-C", "MC38-D", "CT26", "4T1", "B16F10"):
    rr = [r for r in R if r["verdict"] == v and ok(r)]
    if rr: print(f"  {v}: n={len(rr)} studies={len(set(r['study'] for r in rr))} " + " ".join(f"{g}={st.median(float(r[g]) for r in rr):.3f}" for g in G) + f" | runs Krt8>0.01: {sum(1 for r in rr if float(r['Krt8'])>0.01)}; Epcam>0.01: {sum(1 for r in rr if float(r['Epcam'])>0.01)}")
bs = collections.defaultdict(list)
for r in R:
    if r["verdict"] == "MC38-C" and ok(r): bs[r["study"]].append(float(r["Krt8"]))
print("  Krt8 in C per study: " + "; ".join(f"{s} n={len(v)} med={st.median(v):.3f} max={max(v):.3f}" for s, v in bs.items()))
print("  D: " + "; ".join(f"{r['run']} Ptprc={r['Ptprc']} x2={r['mean_alt_fraction_x2']}" for r in R if r["verdict"] == "MC38-D"))
print("\n== F. COUNTS CHECKED")
print("  B16F10 runs:", sum(1 for r in R if r["verdict"] == "B16F10"), "| Kerafast/ATCC source by category:")
for e in E:
    if "Kerafast" in e["declared_source"] or "ATCC" in e["declared_source"]: print("    ", e["declared_source"], "|", e["verdict"], "|", e["study"])
print("  branches of A:", collections.Counter((e["A_branch"] or "-") for e in E if e["verdict"].replace("(low_fraction)","") in ("MC38-A","several:MC38-A,MC38-A")).most_common())
print("  studies with non-MC38 signal:", [(e["study"], e["verdict"]) for e in E if any(x in e["verdict"] for x in ("CT26", "4T1", "B16F10"))])
