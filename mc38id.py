#!/usr/bin/env python3
"""mc38id - which tumor is this "MC38" sample?

Assigns a sequencing library labelled MC38 to one of the unrelated tumor lineages found among public
MC38 data, or to another mouse cell line, from alignment-free counts of lineage-specific 31-mers.

  kcount -t 8 panel/kmers.txt reads_1.fq reads_2.fq > sample.counts.tsv
  mc38id.py --panel panel sample.counts.tsv [more.counts.tsv ...] > report.tsv

Input: one k-mer count file per sample (kmer <TAB> count), as written by kcount (or any counter).
       With --sites, input files are per-site tables instead (name <TAB> ref_count <TAB> alt_count).
Output: one line per sample (TSV); --long prints a readable report per sample instead.

Decision rule (per lineage, over its private somatic sites):
  evaluable site : ref + alt k-mer count >= 8
  detected site  : alt k-mer count >= 2
  PRESENT        : >= 10 evaluable sites and >= 30% of them detected
  trace          : >= 8 detected sites and >= 8% of evaluable sites detected (reported, not called)
In pure cultures of one lineage, sites of the other lineages are detected at about 1-2% (sequencing
noise), so 30% leaves a wide margin and still calls tumors diluted by host tissue.
  low_fraction   : a call whose mean alternate-allele fraction (x2) is below 10% is flagged: the lineage
                   is a small part of the sample (host tissue, contamination, or index hopping)
  none_detected  : stated only when lineages A, B, C and D all had >= 10 evaluable sites; otherwise the
                   verdict is insufficient_coverage and the lineages that could not be evaluated are listed

Optional low-depth mode (--low-depth), for libraries in which few sites reach 8 reads, such as 10x 3' single-cell
RNA-seq (suggested by L. F. Rodrigues, issue 1). It is used only when the rule above ends in insufficient_coverage or
none_detected, and its calls are marked "(low_depth)":
  covered site   : ref + alt k-mer count >= 1;  detected site : alt k-mer count >= 1
  called         : >= 5 detected sites, a detected fraction >= 5 times that of the sets of the other lineages, and
                   one-sided Fisher exact test of the lineage's set against those sets with p < 1e-6
  B or MCA205    : both carry the shared set; the call is MC38-B or MCA205 only when one private set has >= 3 detected
                   sites and at least twice the detected fraction of the other, otherwise B/MCA205-shared
"""
import sys, os, argparse, collections, math

LINEAGES = [  # (panel class, label, description)
    ("A_T",  "MC38-A",  "MC38 lineage A (Ptpn11 G503V)"),
    ("Bp",   "MC38-B",  "MC38 lineage B (Kras G12C; shares several hundred mutations with MCA205 cultures)"),
    ("C",    "MC38-C",  "MC38 lineage C (Kras G13R)"),
    ("Q",    "MC38-D",  "MC38 lineage D (epithelial; C>T spectrum)"),
    ("X650", "unconfirmed-E", "mutation set seen in a single study (PRJNA1226250); not counted as a lineage"),
    ("X910", "4T1", "4T1 mammary carcinoma (BALB/c); set carried by 4T1 data of six studies"),
    ("Mp",   "MCA205",  "MCA205 cultures (set absent from MC38-B)"),
    ("CT26", "CT26",    "CT26 (BALB/c; Kras G12D + V8M)"),
]
EXPR = ["Epcam", "Krt8", "Krt18", "Krt19", "Cdh1", "Elf3", "Vim", "Col1a1", "Col3a1", "Ptprc", "Xist", "Ddx3y", "Eif2s3y"]
HOUSEKEEPING = ["Actb", "Gapdh", "Rpl13a", "Ppia"]
DRIVERS = [("Ptpn11_G503V", ("chr5", "121268529", None)), ("Kras_G13R", ("chr6", "145192495", "G")),
           ("Kras_G12C", ("chr6", "145192498", "A")), ("Kras_G12D", ("chr6", "145192497", "T"))]
LINE_PREFIXES = ("line_",)   # catalogue classes of other mouse cell lines
def line_label(k): return k.split("_", 1)[1]
MIN_DEPTH, MIN_ALT, MIN_SITES, MIN_FRAC, TRACE_FRAC, TRACE_SITES = 8, 2, 10, 0.30, 0.08, 8
MAIN = ("A_T", "Bp", "C", "Q")      # lineages that must be evaluable before "none_detected" is stated
LOW_FRACTION = 0.10                 # calls whose mean alternate-allele fraction x 2 is below this are flagged


# low-depth mode: sets tested, and the sets left out of the background of each test
LD_SETS = ("A_T", "Bp", "BM", "C", "Q", "CT26", "Mp")
LD_TESTS = [("MC38-A", ("A_T",)), ("B/MCA205", ("Bp", "BM", "Mp")), ("MC38-C", ("C",)), ("MC38-D", ("Q",)), ("CT26", ("CT26",))]
LD_P, LD_SITES, LD_FOLD, LD_PRIVATE, LD_RATIO = 1e-6, 5, 5.0, 3, 2.0


class Panel:
    def __init__(self, d):
        self.cls = {}; self.pos = {}
        for l in open(os.path.join(d, "sites.tsv")):
            c = l.rstrip("\n").split("\t"); name, k = c[4], c[5]
            if k == "A":
                k = "A_T" if name.startswith("T:") else "A_K" if name.startswith("x:K1L0M0") else "A_L" if name.startswith("x:K0L1M0") else "A_other"
            self.cls[name] = k; self.pos.setdefault((c[0], c[1], c[3]), name)
        self.kmer = collections.defaultdict(list)
        for l in open(os.path.join(d, "kmers.tsv")):
            k, name, allele = l.rstrip("\n").split("\t"); self.kmer[k].append((name, allele))
        self.strains = []; self.geno = {}
        p = os.path.join(d, "strains.tsv")
        if os.path.exists(p):
            L = open(p).read().splitlines(); self.strains = L[0].split("\t")[1:]
            for l in L[1:]:
                c = l.split("\t"); self.geno[c[0]] = c[1:]
        self.driver = {}
        for label, (ch, po, alt) in DRIVERS:
            if label == "Ptpn11_G503V": self.driver[label] = "MARC:Ptpn11_G503V"
            else: self.driver[label] = self.pos.get((ch, po, alt))
        self.lines = sorted(k for k in set(self.cls.values()) if k.startswith(LINE_PREFIXES) and line_label(k) != "MCA205")

    def sites_from_counts(self, path):
        n = collections.defaultdict(lambda: [0, 0])
        for l in open(path):
            c = l.split()
            if len(c) < 2: continue
            for name, allele in self.kmer.get(c[0], ()): n[name][allele == "alt"] += int(c[1])
        return n


def read_sites(path):
    n = {}
    for l in open(path):
        c = l.rstrip("\n").split("\t")
        if len(c) >= 3: n[c[0]] = [int(c[1]), int(c[2])]
    return n


def classify(P, n):
    st = collections.defaultdict(lambda: [0, 0, 0.0]); expr = collections.defaultdict(int); g = {}
    for name, (ref, alt) in n.items():
        if name.startswith("e:"): expr[name.split(":")[1]] += ref; continue
        t = ref + alt
        if name.startswith("g:"):
            if t >= 10: g[name] = alt / t
            continue
        k = P.cls.get(name)
        if k is None or t < MIN_DEPTH: continue
        s = st[k]; s[0] += 1; s[1] += alt >= MIN_ALT; s[2] += alt / t
    def frac(k): return st[k][1] / st[k][0] if st[k][0] else 0.0
    def present(k): return st[k][0] >= MIN_SITES and frac(k) >= MIN_FRAC
    def trace(k): return not present(k) and st[k][1] >= TRACE_SITES and frac(k) >= TRACE_FRAC
    calls = [(k, lab) for k, lab, _ in LINEAGES if present(k)] + [(k, line_label(k)) for k in P.lines if present(k)]
    labs = [lab for k, lab in calls]
    if "CT26" in labs and "4T1" in labs: calls = [c for c in calls if c[1] != "4T1"]   # the 4T1 list holds some BALB/c germline not in MGP
    if not calls and present("BM"): calls = [("BM", "B/MCA205-shared")]
    traces = ["%s:%d/%d" % (lab, st[k][1], st[k][0]) for k, lab, _ in LINEAGES if trace(k)] + ["%s:%d/%d" % (line_label(k), st[k][1], st[k][0]) for k in P.lines if trace(k)]
    # "none_detected" is only stated when every main MC38 lineage could have been seen
    not_eval = [lab for k, lab, _ in LINEAGES if k in MAIN and st[k][0] < MIN_SITES]
    purity = {lab: 2 * st[k][2] / st[k][0] for k, lab in calls if st[k][0]}
    def tag(k, lab): return lab + ("(low_fraction)" if purity.get(lab, 1.0) < LOW_FRACTION else "")
    if len(calls) == 1: verdict = tag(*calls[0])
    elif len(calls) > 1: verdict = "mixture:" + "+".join(tag(k, lab) for k, lab in calls)
    elif not_eval: verdict = "insufficient_coverage"
    else: verdict = "none_detected"
    branch = ""
    if verdict == "MC38-A" and st["A_K"][0] >= 5 and st["A_L"][0] >= 10:
        fk, fl = frac("A_K"), frac("A_L")
        branch = "Kerafast-like" if fk >= 0.5 and fl < 0.2 else "Leiden-like" if fl >= 0.5 and fk < 0.2 else "both" if fk >= 0.5 and fl >= 0.5 else "neither" if fk < 0.2 and fl < 0.2 else "partial"
    drv = {}
    for label, name in P.driver.items():
        ref, alt = n.get(name, (0, 0)) if name else (0, 0); drv[label] = (alt, ref + alt)
    ref, alt = n.get("f:Kras_G12D_V8M:CT26", (0, 0)); drv["Kras_G12D+V8M"] = (alt, ref + alt)
    strain, conc = "-", 0.0
    if len(g) >= 100 and P.strains:
        sc = [(sum(1 for k, x in g.items() if (x >= 0.9) == (P.geno[k][i] == "1") and (x >= 0.9 or x <= 0.1)) / len(g), s) for i, s in enumerate(P.strains)]
        conc, strain = max(sc)
        if strain == "C57BL_6NJ": strain = "C57BL/6"
    hk = sum(expr[x] for x in HOUSEKEEPING) / 120.0
    ex = {x: ((expr[x] / 30.0) / hk if hk > 0 else None) for x in EXPR}
    sex = "-"
    if hk >= 20:
        y = max(ex["Ddx3y"], ex["Eif2s3y"]); sex = "male" if y >= 0.01 else "female" if ex["Xist"] >= 0.01 else "undetermined"
    return dict(verdict=verdict, not_eval=not_eval, branch=branch, traces=traces, st=st, drv=drv, strain=strain, conc=conc, hk=hk, ex=ex, sex=sex, purity=purity)


def _lchoose(n, k): return math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)


def fisher_greater(a, b, c, d):
    """One-sided Fisher exact test: P(X >= a) for the 2x2 table [[a, b], [c, d]] (hypergeometric upper tail)."""
    n1, n2, k = a + b, c + d, a + c
    if n1 == 0 or k == 0: return 1.0
    den = _lchoose(n1 + n2, k)
    return min(1.0, sum(math.exp(_lchoose(n1, x) + _lchoose(n2, k - x) - den) for x in range(a, min(n1, k) + 1) if k - x <= n2))


def low_depth(P, n):
    """Low-depth rule on the same per-site counts. Returns (verdict or None, text with detected/covered and p per test)."""
    cov = collections.Counter(); det = collections.Counter()
    for name, (ref, alt) in n.items():
        k = P.cls.get(name)
        if k in LD_SETS and ref + alt >= 1: cov[k] += 1; det[k] += alt >= 1
    calls, info = [], []
    for lab, fg in LD_TESTS:
        a = sum(det[k] for k in fg); n1 = sum(cov[k] for k in fg)
        c = sum(det[k] for k in LD_SETS if k not in fg); n2 = sum(cov[k] for k in LD_SETS if k not in fg)
        p = fisher_greater(a, n1 - a, c, n2 - c)
        info.append("%s:%d/%d:p=%.1e" % (lab, a, n1, p))
        if a >= LD_SITES and p < LD_P and a / n1 >= LD_FOLD * (c + 1.0) / (n2 + 2.0):
            if lab == "B/MCA205":
                fb = det["Bp"] / cov["Bp"] if cov["Bp"] else 0.0; fm = det["Mp"] / cov["Mp"] if cov["Mp"] else 0.0
                if det["Bp"] >= LD_PRIVATE and fb >= LD_RATIO * fm: lab = "MC38-B"
                elif det["Mp"] >= LD_PRIVATE and fm >= LD_RATIO * fb: lab = "MCA205"
                else: lab = "B/MCA205-shared"
            calls.append(lab + "(low_depth)")
    info.append("Bp:%d/%d" % (det["Bp"], cov["Bp"])); info.append("Mp:%d/%d" % (det["Mp"], cov["Mp"]))
    verdict = None if not calls else calls[0] if len(calls) == 1 else "mixture:" + "+".join(calls)
    return verdict, ";".join(info)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--panel", required=True, help="panel directory (sites.tsv, kmers.tsv, strains.tsv)")
    ap.add_argument("--sites", action="store_true", help="inputs are per-site tables (name, ref, alt) instead of k-mer counts")
    ap.add_argument("--long", action="store_true", help="readable report per sample instead of one TSV line")
    ap.add_argument("--low-depth", action="store_true", help="when the standard rule ends in insufficient_coverage or none_detected, "
                    "apply the low-depth rule (for 10x 3' scRNA-seq and other shallow libraries); calls are marked (low_depth) and a last column is added")
    ap.add_argument("files", nargs="+")
    a = ap.parse_args()
    P = Panel(a.panel)
    cl = [k for k, _, _ in LINEAGES] + ["BM", "A_K", "A_L"] + P.lines
    if not a.long:
        print("\t".join(["sample", "verdict", "A_branch", "traces", "not_evaluable", "mean_alt_fraction_x2"] + [k for k in cl] +
                        ["Ptpn11_G503V", "Kras_G13R", "Kras_G12C", "Kras_G12D", "Kras_G12D+V8M", "strain", "strain_concordance", "sex", "housekeeping_depth"] + EXPR))
    for f in a.files:
        s = os.path.basename(f).split(".")[0]
        n = read_sites(f) if a.sites else P.sites_from_counts(f)
        r = classify(P, n); ld = ""
        if a.low_depth:
            v, ld = low_depth(P, n)
            if v and r["verdict"] in ("insufficient_coverage", "none_detected"): r["verdict"] = v
        d = lambda x: "%d/%d" % r["drv"][x]
        pur = ";".join("%s:%.2f" % kv for kv in r["purity"].items())
        if a.long:
            print("== %s\n  verdict: %s%s" % (s, r["verdict"], ("  (A branch: %s)" % r["branch"]) if r["branch"] else ""))
            for k, lab, desc in LINEAGES:
                x = r["st"][k]; print("  %-8s %5d/%-5d sites detected  %s" % (lab, x[1], x[0], desc))
            x = r["st"]["BM"]; print("  %-8s %5d/%-5d sites detected  set shared by MC38-B and MCA205 cultures" % ("B/MCA205", x[1], x[0]))
            for k in P.lines:
                x = r["st"][k]
                if x[1] >= TRACE_SITES: print("  %-8s %5d/%-5d sites detected  other mouse line" % (line_label(k), x[1], x[0]))
            print("  traces: %s" % (", ".join(r["traces"]) or "none"))
            if r["not_eval"]: print("  not evaluable (fewer than %d covered sites): %s" % (MIN_SITES, ", ".join(r["not_eval"])))
            print("  drivers (alt/total reads): " + ", ".join("%s %s" % (x, d(x)) for x in r["drv"]))
            print("  strain: %s (concordance %.3f)   sex: %s" % (r["strain"], r["conc"], r["sex"]))
            if a.low_depth: print("  low-depth tests (detected/covered sites, p): " + ld.replace(";", ", "))
            if r["hk"] >= 20: print("  expression relative to housekeeping: " + ", ".join("%s %.3f" % (x, r["ex"][x]) for x in EXPR))
        else:
            print("\t".join([s, r["verdict"], r["branch"], ";".join(r["traces"]), ";".join(r["not_eval"]), pur] + ["%d/%d" % (r["st"][k][1], r["st"][k][0]) for k in cl] +
                            [d(x) for x in ("Ptpn11_G503V", "Kras_G13R", "Kras_G12C", "Kras_G12D", "Kras_G12D+V8M")] +
                            [r["strain"], "%.3f" % r["conc"], r["sex"], "%.0f" % r["hk"]] + ["%.3f" % r["ex"][x] if r["ex"][x] is not None else "-" for x in EXPR] + ([ld] if a.low_depth else [])))


if __name__ == "__main__":
    main()
