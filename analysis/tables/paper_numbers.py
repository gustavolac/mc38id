#!/usr/bin/env python3
"""Produces every number quoted in the paper from the final tables (exploratory; nothing is typed by hand).

Usage: paper_numbers.py <mc38id.third_pass.tsv> <mc38id.recount.tsv> <recount_runs_dir> <manifest.tsv>
                        <provenance.tsv> <controls.tsv> <study_release_dates.tsv> <b_mca205.classes.tsv> <out_dir>
  1 mc38id.py output (one line per run) for the third counting pass
  2 mc38id.py output for the recount (counting pipeline that checks the number of bases read)
  3 directory of the recount holding <run>.bases (the "kcount: N sequences, M bases" line of each run)
  4 run manifest with header (run_accession, study_accession, base_count, read_count, ...); see study_table.py for
    the columns used by position
  5 provenance table, one line per study (see study_table.py)
  6 control runs, with header: line, study, run, ...
  7 study <TAB> release date (YYYY-MM-DD)
  8 <prefix>.classes.tsv of b_mca205_vaf.py
  9 output directory: mc38id.final.tsv, final.runs.tsv, final.studies.tsv (via study_table.py, which must sit next to
    this script), final.reciprocal.tsv, study_table.log and numbers.txt (also printed)
Merge rule: a run recounted in the recount pass replaces its third-pass result, provided the bases read match the
base_count of the manifest (tolerance 1%, or the exact number of spots when there are technical reads); only runs
of the manifest (title containing MC38) enter the census."""
import sys, csv, os, re, collections, subprocess
v3f, fef, rdir, manf, provf, ctrlf, datf, bmcaf, out = sys.argv[1:10]
os.makedirs(out, exist_ok=True)
rd = lambda f: list(csv.DictReader(open(f), delimiter="\t"))
# column names written by the first version of b_mca205_vaf.py (existing result files) -> current names
OLD_VAF = {"amostra": "sample", "classe": "class", "avaliaveis": "evaluable", "detectados": "detected", "fracao": "fraction",
           "vaf_mediana_todos": "vaf_median_all", "vaf_mediana_det": "vaf_median_det"}
rd_vaf = lambda f: [{OLD_VAF.get(k, k): v for k, v in r.items()} for r in rd(f)]
man = {r["run_accession"]: r for r in rd(manf)}
V3 = {r["sample"]: r for r in rd(v3f)}; FE = {r["sample"]: r for r in rd(fef)}
L = []; P = L.append
def bases(run):
    try:
        m = re.search(r"(\d+) sequences, (\d+) bases", open(f"{rdir}/{run}.bases").read()); return int(m.group(2)), int(m.group(1))
    except Exception: return None, None
merged = {}; src = collections.Counter(); bad = []; tec = []
for run in sorted(set(V3) | set(FE)):
    if run not in man: continue
    if run in FE:
        b, nseq = bases(run); e = int(man[run]["base_count"] or 0); ns = int(man[run]["read_count"] or 0)
        # complete if the bases match (1%), or if the number of spots is exact and there are extra bases (technical reads, e.g. 10x index + cell barcode, which the base_count of the archive does not include)
        if b is not None and e and abs(b - e) / e <= 0.01: merged[run] = FE[run]; src["recount"] += 1; continue
        if b is not None and e and ns and nseq == ns and b > e: merged[run] = FE[run]; src["recount"] += 1; tec.append((run, nseq, b, e)); continue
        bad.append((run, b, e))
    if run in V3: merged[run] = V3[run]; src["third_pass"] += 1
P(f"census runs classified: {len(merged)} (source: {dict(src)})")
P(f"recounted runs whose bases differ from the manifest (>1%) or with no record: {len(bad)} {bad[:12]}")
P(f"recounted runs accepted on the exact number of spots, with extra technical bases: {len(tec)} {tec}")
mud = [(r, V3[r]['verdict'], merged[r]['verdict']) for r in merged if r in V3 and V3[r]['verdict'] != merged[r]['verdict']]
P(f"verdicts that changed between the third pass and the recount: {len(mud)} {mud}")
cols = list(next(iter(merged.values())).keys())
with open(f"{out}/mc38id.final.tsv", "w") as f:
    f.write("\t".join(cols) + "\n")
    for r in sorted(merged): f.write("\t".join(merged[r].get(c, "") for c in cols) + "\n")
here = os.path.dirname(os.path.abspath(__file__))
subprocess.run([sys.executable, f"{here}/study_table.py", f"{out}/mc38id.final.tsv", manf, provf, f"{out}/final"], check=True, stdout=open(f"{out}/study_table.log", "w"))
E = rd(f"{out}/final.studies.tsv"); R = rd(f"{out}/final.runs.tsv")
base = lambda v: v.replace("(low_fraction)", "")
P(f"\n== STUDIES: {len(E)} of {len(set(r['study_accession'] for r in man.values()))} in the manifest; runs: {len(R)}")
cv = collections.Counter(e["verdict"] for e in E)
for k, n in cv.most_common(): P(f"  {n:4d}  {k}")
cb = collections.Counter(base(e["verdict"]) for e in E)
P("  collapsed (low_fraction merged in): " + "; ".join(f"{k}={n}" for k, n in cb.most_common()))
four = ["MC38-A", "MC38-B", "MC38-C", "MC38-D"]; tot4 = sum(cb[k] for k in four)
P(f"  four lineages: " + ", ".join(f"{k} {cb[k]}" for k in four) + f"; sum {tot4}; fraction of B {cb['MC38-B']}/{tot4} = {cb['MC38-B']/tot4:.1%}; A+B = {(cb['MC38-A']+cb['MC38-B'])/tot4:.1%}")
P("\n== DISTINCT INSTITUTIONS PER LINEAGE (institution field of the provenance table; check repeated groups by hand)")
for k in four + ["unconfirmed-E", "4T1", "CT26", "B16F10"]:
    ins = collections.Counter((e["institution"] or "?") for e in E if base(e["verdict"]) == k)
    P(f"  {k}: {sum(ins.values())} studies, {len(ins)} institutions" + ("" if len(ins) > 12 else ": " + "; ".join(f"{i} ({n})" for i, n in ins.most_common())))
P("\n== BY RELEASE YEAR (study release dates)")
dat = {}
for l in open(datf):
    c = l.rstrip("\n").split("\t")
    m = re.search(r"(20\d\d)-\d\d-\d\d", l)
    if m: dat[c[0]] = int(m.group(1))
for lab, fn in (("up to 2023", lambda y: y <= 2023), ("2024-2026", lambda y: y >= 2024)):
    c = collections.Counter(base(e["verdict"]) for e in E if e["study"] in dat and fn(dat[e["study"]]))
    t = sum(c[k] for k in four)
    P(f"  {lab}: " + ", ".join(f"{k} {c[k]}" for k in four) + (f"; B = {c['MC38-B']/t:.0%} of the four" if t else ""))
P(f"  studies without a date: {sum(1 for e in E if e['study'] not in dat)}")
P("\n== RECIPROCAL TABLE (sites detected/evaluable summed over the runs of each pure verdict)")
CL = ["A_T", "Bp", "BM", "Mp", "C", "Q", "X650", "X910", "CT26"]
own = {"MC38-A": "A_T", "MC38-B": "Bp", "MC38-C": "C", "MC38-D": "Q", "unconfirmed-E": "X650", "4T1": "X910", "CT26": "CT26"}
with open(f"{out}/final.reciprocal.tsv", "w") as f:
    f.write("verdict\tn_runs\tn_studies\t" + "\t".join(CL) + "\n")
    for v in own:
        rr = [r for r in R if r["verdict"] == v]
        if not rr: continue
        fr = {}
        for c in CL:
            d = sum(int(r[c].split("/")[0]) for r in rr); n = sum(int(r[c].split("/")[1]) for r in rr); fr[c] = (d, n)
        f.write(f"{v}\t{len(rr)}\t{len(set(r['study'] for r in rr))}\t" + "\t".join(f"{fr[c][0]}/{fr[c][1]}" for c in CL) + "\n")
        oth = [fr[c][0] / fr[c][1] for c in CL if c != own[v] and not (v == "MC38-B" and c in ("BM",)) and fr[c][1]]
        P(f"  {v}: {len(rr)} runs, {len(set(r['study'] for r in rr))} studies; own {own[v]} {fr[own[v]][0]/fr[own[v]][1]:.1%}; others {min(oth):.1%} to {max(oth):.1%}" + (f"; BM {fr['BM'][0]/fr['BM'][1]:.1%}; Mp {fr['Mp'][0]/fr['Mp'][1]:.1%}" if v == "MC38-B" else ""))
P("\n== MARKERS (runs with >=8 reads at the site; carrier = alt>=3 and fraction>=0.10)")
for v, k in (("MC38-A", "Ptpn11_G503V"), ("MC38-B", "Kras_G12C"), ("MC38-C", "Kras_G13R"), ("CT26", "Kras_G12D+V8M")):
    for v2 in four + ["CT26"]:
        rr = [r for r in R if r["verdict"] == v2]; cov = [r for r in rr if int(r[k].split("/")[1]) >= 8]
        car = [r for r in cov if int(r[k].split("/")[0]) >= 3 and int(r[k].split("/")[0]) / int(r[k].split("/")[1]) >= 0.10]
        if v2 == v or car: P(f"  {k} in {v2} runs: {len(car)} of {len(cov)}")
P("\n== BRANCHES OF A (per study)")
ab = collections.Counter()
for e in E:
    if base(e["verdict"]) == "MC38-A": ab[e["A_branch"].split(":")[0] if e["A_branch"] else "undetermined"] += 1
P("  " + "; ".join(f"{k} {n}" for k, n in ab.most_common()))
P("\n== DECLARED SOURCE x LINEAGE (studies)")
fs = collections.Counter((e["declared_source"], base(e["verdict"])) for e in E if e["declared_source"])
for (s, v), n in sorted(fs.items()): P(f"  {s}\t{v}\t{n}")
P("\n== CONTROLS (labelled line -> verdict; runs and studies)")
cc = collections.defaultdict(lambda: collections.defaultdict(set))
for c in rd(ctrlf):
    if c["run"] in FE: cc[c["line"]][FE[c["run"]]["verdict"]].add((c["study"], c["run"]))
for line in sorted(cc):
    for v, s in sorted(cc[line].items()): P(f"  {line}\t{v}\t{len(s)} runs\t{len(set(x[0] for x in s))} studies")
P("\n== B x MCA205 BY ALIGNMENT (classes table of b_mca205_vaf.py; detected/evaluable, median VAF of the detected sites)")
G = {"MC38-B (references)": ["DRR1118908", "SRR11171671", "SRR25114066", "SRR27286602"],
     "MCA205 outside the definition, full coverage (16 runs, 8 studies)": ["SRR14878095", "SRR14878096", "SRR22135544", "SRR22135545", "SRR8618113", "SRR8618114", "SRR18268260", "SRR18268273", "SRR14421589", "SRR14421590", "SRR15738869", "SRR15738870", "SRR30315326", "SRR30315327", "SRR22062697", "SRR22062703"],
     "MCA205 used in the definition": ["SRR18268268", "SRR30315322"], "MCA205 CRCHUM (low coverage)": ["SRR17148685", "SRR17148686"]}
B = collections.defaultdict(dict)
for r in rd_vaf(bmcaf): B[r["sample"]][r["class"]] = r
for g, ss in G.items():
    for c in ("BM", "Bp", "Mp"):
        fr = [int(B[s][c]["detected"]) / int(B[s][c]["evaluable"]) for s in ss if s in B and int(B[s][c]["evaluable"])]
        vf = [float(B[s][c]["vaf_median_det"]) for s in ss if s in B and B[s][c]["vaf_median_det"] != "NA" and int(B[s][c]["detected"]) >= 50]
        P(f"  {g}\t{c}\t{min(fr):.1%} to {max(fr):.1%}" + (f"\tVAF {min(vf):.2f} to {max(vf):.2f}" if vf else ""))
open(f"{out}/numbers.txt", "w").write("\n".join(L) + "\n"); print("\n".join(L))
