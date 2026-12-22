#!/usr/bin/env python3
"""Supplementary tables and the data behind the figures.

Usage: supplementary_tables.py <final_dir> <panel_sites.tsv> <annotated_panel.tsv> <study_release_dates.tsv>
                               <b_mca205.classes.tsv> <out_dir> <controls.tsv> <PRJNA1378553_runs.tsv>
  1 output directory of paper_numbers.py: final.studies.tsv and final.runs.tsv are read from it, together with
    the mc38id.py output of the recount, expected there as mc38id.recount.tsv
    (the earlier names final.estudos.tsv, final.corridas.tsv and mc38id.fecho.tsv are accepted as well)
  2 sites.tsv of the panel (build_panel.py)
  3 output of annotate_panel.py
  4 study <TAB> release date (YYYY-MM-DD)
  5 <prefix>.classes.tsv of b_mca205_vaf.py (current or earlier column names)
  6 output directory (it is listed at the end, so it should hold only these tables)
  7 control runs, with header: line, study, run, material, ...
  8 list of the runs of study PRJNA1378553 (run accession in column 1)
Outputs: supplementary_table_1_studies.tsv, _2_runs.tsv, _3_mutation_sets.tsv, _4_B_MCA205_alignment.tsv,
_6_runs_outside_census.tsv, supp_figure1_mutation_types.tsv, supp_figure3_expression.tsv, supp_figure2_studies_by_year.tsv.
Supplementary table 5 is written by pairwise_sharing.py."""
import sys, csv, os, re, collections, statistics as st
fin, sitf, anof, datf, bmcaf, out, ctrlf, d2f = sys.argv[1:9]; os.makedirs(out, exist_ok=True)
rd = lambda f: list(csv.DictReader(open(f), delimiter="\t"))
def pick(*names):
    """first existing file of <final_dir> among the given names (current name first, then the earlier name)"""
    for x in names:
        if os.path.exists(f"{fin}/{x}"): return f"{fin}/{x}"
    sys.exit("supplementary_tables.py: none of %s found in %s" % (", ".join(names), fin))
# column names written by the first version of b_mca205_vaf.py (existing result files) -> current names
OLD_VAF = {"amostra": "sample", "classe": "class", "avaliaveis": "evaluable", "detectados": "detected", "fracao": "fraction",
           "vaf_mediana_todos": "vaf_median_all", "vaf_mediana_det": "vaf_median_det"}
rd_vaf = lambda f: [{OLD_VAF.get(k, k): v for k, v in r.items()} for r in rd(f)]
E = rd(pick("final.studies.tsv", "final.estudos.tsv")); R = rd(pick("final.runs.tsv", "final.corridas.tsv"))
dat = {l.split("\t")[0]: l.split("\t")[1].strip()[:4] for l in open(datf) if "\t" in l}
base = lambda v: v.replace("(low_fraction)", "")
def cat(v):
    b = base(v)
    if b in ("MC38-A", "MC38-B", "MC38-C", "MC38-D"): return "lineage " + b[-1]
    if b == "several:MC38-A,MC38-A": return "lineage A"
    if b in ("none_detected", "insufficient_coverage"): return "no lineage: " + b
    if b == "unconfirmed-E": return "single-study mutation set"
    if b.startswith("several") or b.startswith("mixture"): return "more than one signal"
    return "other cell line: " + b
with open(f"{out}/supplementary_table_1_studies.tsv", "w") as f:
    cols = ["study", "category", "verdict", "n_runs_analysed", "run_verdicts", "A_branch", "marker_mutations_seen", "nearest_catalogue_strain", "source_declared_in_publication_unverified", "release_year", "pmid", "publication_year", "institution", "country", "title"]
    f.write("\t".join(cols) + "\n")
    for e in E:
        src = e["declared_source"]
        src = "gift from another laboratory" if src.startswith("Gift") else "Kerafast (via another laboratory)" if src.startswith("Kerafast (via") else src
        f.write("\t".join([e["study"], cat(e["verdict"]), e["verdict"], e["n_runs_sampled"], e["run_verdicts"], e["A_branch"], e["drivers_seen"], e["strain"], src, dat.get(e["study"], ""), e["pmid"], e["year"], e["institution"], e["country"], e["title"]]) + "\n")
with open(f"{out}/supplementary_table_2_runs.tsv", "w") as f:
    cols = [c for c in R[0] if c != "sex"]
    f.write("\t".join(c.replace("linha_", "line_") for c in cols) + "\n")
    for r in R: f.write("\t".join(r[c] for c in cols) + "\n")
keep = {"A": "A", "BM": "shared_B_MCA205", "Bp": "B_only", "Mp": "MCA205_only", "C": "C", "Q": "D", "CT26": "CT26", "X650": "single_study_set_E", "X910": "4T1"}
with open(f"{out}/supplementary_table_3_mutation_sets.tsv", "w") as f:
    A = rd(anof); cols = list(A[0].keys())
    f.write("set\t" + "\t".join(c for c in cols if c not in ("panel_class", "site_name")) + "\n")
    for r in A:
        k = keep.get(r["panel_class"])
        if k is None: continue
        if r["panel_class"] == "A":
            nm = r["site_name"]
            k = "A_trunk" if nm.startswith("T:") else "A_stock_specific" if nm.startswith("x:") else "marker_site"
        f.write(k + "\t" + "\t".join(r[c] for c in cols if c not in ("panel_class", "site_name")) + "\n")
with open(f"{out}/supplementary_table_4_B_MCA205_alignment.tsv", "w") as f:
    f.write("run\tstudy\tlabel_in_archive\trole\tset\tsites_covered\tsites_with_mutation\tfraction\tmedian_variant_fraction_of_detected\n")
    CT = {c["run"]: c for c in rd(ctrlf)}
    REF = {"DRR1118908": "MC38 (lineage B reference)", "SRR11171671": "MC38 (lineage B reference)", "SRR25114066": "MC38 (lineage B reference)", "SRR27286602": "MC38 (lineage B reference)",
           "SRR18268268": "MCA205 (used to define the sets)", "SRR30315322": "MCA205 (used to define the sets)",
           "ERR10322283": "MC38 (lineage A reference)", "ERR10322284": "MC38 (lineage A reference)", "ERR10322285": "MC38 (lineage A reference)", "ERR10322286": "MC38 (lineage A reference)", "ERR1422175": "MC38 (lineage A reference)",
           "SRR16611300": "MC38 (lineage C reference)", "SRR16611305": "MC38 (lineage C reference)", "SRR13594949": "MC38 (lineage D reference)", "SRR13594947": "MC38 (lineage D reference)",
           "DRR1000054": "CT26 reference", "SRR11602092": "CT26 reference", "ERR10321488": "normal C57BL/6 tissue", "ERR10322287": "normal C57BL/6 tissue", "ERR1422168": "normal C57BL/6 tissue"}
    def lab(run):
        if run in REF: return ("", REF[run].split(" (")[0] if "(" in REF[run] else REF[run], REF[run])
        c = CT.get(run); return (c["study"], c["line"], "MCA205 test run, not used to define the sets") if c else ("", "", "")
    nm = {"BM": "shared_B_MCA205", "Bp": "B_only", "Mp": "MCA205_only"}
    for r in rd_vaf(bmcaf):
        if r["class"] in nm: f.write("\t".join([r["sample"], *lab(r["sample"]), nm[r["class"]], r["evaluable"], r["detected"], r["fraction"], r["vaf_median_det"]]) + "\n")
# figure 2: mutation spectrum per set (6 classes, pyrimidine reference)
comp = {"A": "T", "C": "G", "G": "C", "T": "A"}; SP = ["C>A", "C>G", "C>T", "T>A", "T>C", "T>G"]
sp = collections.defaultdict(collections.Counter)
for l in open(sitf):
    c = l.rstrip("\n").split("\t")
    if len(c) < 6 or c[0] == "chrom" or len(c[2]) != 1 or len(c[3]) != 1: continue
    ref, alt = (c[2], c[3]) if c[2] in "CT" else (comp[c[2]], comp[c[3]])
    g = {"A": "A", "BM": "B", "Bp": "B", "C": "C", "Q": "D"}.get(c[5])
    if g == "A" and not c[4].startswith("T:"): g = None   # only the trunk of A (370 sites common to the two stocks)
    if g: sp[g][f"{ref}>{alt}"] += 1
with open(f"{out}/supp_figure1_mutation_types.tsv", "w") as f:
    f.write("lineage\tn_mutations\t" + "\t".join(SP) + "\n")
    for g in "ABCD":
        n = sum(sp[g].values()); f.write(f"{g}\t{n}\t" + "\t".join(f"{100*sp[g][s]/n:.1f}" for s in SP) + "\n")
# figure 3: expression per lineage (RNA-seq, housekeeping_depth >= 1000)
G = ["Epcam", "Krt8", "Krt18", "Krt19", "Cdh1", "Vim", "Col1a1", "Col3a1"]
with open(f"{out}/supp_figure3_expression.tsv", "w") as f:
    f.write("lineage\tn_runs\tn_studies\t" + "\t".join(G) + "\n")
    for v in ("MC38-A", "MC38-B", "MC38-C", "MC38-D", "CT26"):
        rr = [r for r in R if r["verdict"] == v and r["strategy"] == "RNA-Seq" and r["housekeeping_depth"].replace(".", "").isdigit() and float(r["housekeeping_depth"]) >= 1000]
        f.write(f"{v[-1] if v.startswith('MC38') else v}\t{len(rr)}\t{len(set(r['study'] for r in rr))}\t" + "\t".join(f"{st.median(float(r[g]) for r in rr):.3f}" for g in G) + "\n")
# figure 4: studies per lineage and release year
by = collections.defaultdict(collections.Counter)
for e in E:
    c = cat(e["verdict"])
    if c.startswith("lineage") and e["study"] in dat: by[dat[e["study"]]][c[-1]] += 1
with open(f"{out}/supp_figure2_studies_by_year.tsv", "w") as f:
    f.write("release_year\tA\tB\tC\tD\n")
    for y in sorted(by): f.write(f"{y}\t" + "\t".join(str(by[y][k]) for k in "ABCD") + "\n")
FE = {r["sample"]: r for r in rd(pick("mc38id.recount.tsv", "mc38id.fecho.tsv"))}
with open(f"{out}/supplementary_table_6_runs_outside_census.tsv", "w") as f:
    cols = [c for c in next(iter(FE.values())) if c not in ("sample", "sex")]
    f.write("run\tstudy\tlabel_in_archive\tmaterial\trole\t" + "\t".join(c.replace("linha_", "line_") for c in cols) + "\n")
    for c in rd(ctrlf):
        if c["run"] in FE: f.write("\t".join([c["run"], c["study"], c["line"], c["material"], "control cell line"] + [FE[c["run"]][k] for k in cols]) + "\n")
    for l in open(d2f):
        run = l.split("\t")[0]
        if run in FE: f.write("\t".join([run, "PRJNA1378553", "MC38", "tumor in mouse", "second study of lineage D (outside the title-based census)"] + [FE[run][k] for k in cols]) + "\n")
for x in sorted(os.listdir(out)): print(x, sum(1 for _ in open(f"{out}/{x}")))
