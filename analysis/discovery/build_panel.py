#!/usr/bin/env python3
"""Exploratory: builds the k-mer panel (31 nt): somatic sites of each group, published functional sites, private
catalogues of known C57BL/6 cell lines, strain sites (Mouse Genomes Project) and expression k-mers of marker genes.

Usage: build_panel.py <inputs_dir> <panel_dir>
Output in <panel_dir>: sites.tsv (chrom pos ref alt name class), kmers.tsv (kmer name allele), kmers.txt,
strains.tsv (genotype of each MGP strain at each strain site), aliases.tsv (names dropped because the same
site was already in the panel under another name).

Environment:
  MC38_REF       reference FASTA with .fai index (required; GRCm39 primary assembly)
  MC38_GTF       gene annotation, gzip-compressed GTF (required; GENCODE vM36 primary assembly)
  MC38_SAMTOOLS  samtools executable (default: samtools on PATH)

Layout expected in <inputs_dir> (site lists are whitespace-separated: chrom pos ref alt [name]):
  lineage_A_sites.txt                      sites of lineage A (trunk, stock-specific and marker sites)
  round1/own_C.tsv, round1/own_Q.tsv       sets of lineages C and D (class Q) from discovery round 1
  round1/sample_SRR27286602.tsv            further mutations of one lineage-B reference sample (class B1)
  round1/sample_SRR11602092.tsv            one CT26 sample (class X092)
  round2/sample_SRR32418650.tsv, round2/sample_SRR40841910.tsv, round2/sample_SRR20089844.tsv
                                           sample sets of discovery round 2 (classes X650, X910, X844)
  round3/class_BM.tsv, class_Bp.tsv, class_Mp.tsv, class_CT26.tsv     output of b_mca205_sets.py
  functional/functional_sites.txt          published driver / neoantigen sites
  catalogues/private_<LINE>.tsv            published private mutations of B16F10 EL4 ID8 LL2 MCA205 PAN02 TC1 TRAMPC2
  round1/s092.strains, round1/s092.mgp.tsv strain names (one per line) and MGP genotypes (chrom pos alt, then one
                                           genotype per strain) at sites expressed/evaluable in a reference sample
The round-1 and round-2 lists, the lineage-A list, the functional list and the catalogues were produced by
earlier exploratory steps that are not part of this release; round 3 is reproduced by the scripts in this
directory. The random choices (600 catalogue sites per line, strain sites) use a fixed seed (38)."""
import os, subprocess, random, gzip, re, sys
from collections import defaultdict, OrderedDict
D, O = sys.argv[1], sys.argv[2]; REF = os.environ["MC38_REF"]; GTF = os.environ["MC38_GTF"]
SAM = os.environ.get("MC38_SAMTOOLS", "samtools"); K = 15
random.seed(38)
comp = str.maketrans("ACGT", "TGCA"); rc = lambda s: s.translate(comp)[::-1]
def fetch(regs):
    """regs: list of (chrom, start1, end1) -> dict of sequences"""
    regs = sorted(set(regs)); out = {}
    for i in range(0, len(regs), 5000):
        blk = regs[i:i + 5000]
        open(O + "/.reg", "w").write("".join("%s:%d-%d\n" % r for r in blk))
        txt = subprocess.run([SAM, "faidx", REF, "-r", O + "/.reg"], capture_output=True, text=True, check=True).stdout
        for rec in txt.split(">")[1:]:
            h, s = rec.split("\n", 1); c, r = h.rsplit(":", 1); a, b = r.split("-")
            out[(c, int(a), int(b))] = s.replace("\n", "").upper()
    return out
sites = OrderedDict(); alias = []
def add(ch, pos, ref, alt, name, klass):
    k = (ch, int(pos), ref, alt)
    if len(ref) != 1 or len(alt) != 1: return
    if k in sites: alias.append((name, sites[k][0])); return
    sites[k] = (name, klass)
def load_list(path, klass, pref=None):
    for l in open(path):
        c = l.split()
        if len(c) < 4: continue
        name = c[4] if len(c) > 4 and pref is None else "%s:%s:%s:%s>%s" % (pref, c[0], c[1], c[2], c[3])
        add(c[0], c[1], c[2], c[3], name, klass)
load_list(D + "/lineage_A_sites.txt", "A")
load_list(D + "/round1/own_C.tsv", "C")
load_list(D + "/round1/own_Q.tsv", "Q")
for k in ("BM", "Bp", "Mp", "CT26"): load_list(D + "/round3/class_%s.tsv" % k, k)
load_list(D + "/round1/sample_SRR27286602.tsv", "B1")
load_list(D + "/round1/sample_SRR11602092.tsv", "X092")
load_list(D + "/round2/sample_SRR32418650.tsv", "X650")
load_list(D + "/round2/sample_SRR40841910.tsv", "X910")
load_list(D + "/round2/sample_SRR20089844.tsv", "X844")
load_list(D + "/functional/functional_sites.txt", "func")
for pos, alt, n in ((145192497, "T", "G12D"), (145192497, "A", "G12V"), (145192498, "A", "G12C"), (145192497, "G", "G12A"), (145192498, "T", "G12S"), (145192498, "G", "G12R")):
    add("chr6", pos, "C", alt, "f:Kras_%s:driver" % n, "func")
for ln in "B16F10 EL4 ID8 LL2 MCA205 PAN02 TC1 TRAMPC2".split():
    rows = [l.split() for l in open("%s/catalogues/private_%s.tsv" % (D, ln))]
    rows = [r for r in rows if len(r) >= 4 and r[0].startswith("chr")]
    if len(rows) > 600: rows = random.sample(rows, 600)
    for r in rows: add(r[0], r[1], r[2], r[3], "l:%s:%s:%s:%s>%s" % (ln, r[0], r[1], r[2], r[3]), "line_" + ln)
# strains: MGP sites expressed/evaluable (s092.mgp.tsv), biallelic; up to 250 hom-alt sites per strain; all those of C57BL_6NJ
st = [l.strip() for l in open(D + "/round1/s092.strains")]
rows = []
for l in open(D + "/round1/s092.mgp.tsv"):
    c = l.rstrip("\n").split("\t")
    if len(c[2]) != 1: continue
    g = [x.replace("|", "/") for x in c[3:]]
    if any(x not in ("0/0", "1/1") for x in g): continue
    rows.append((c[0], int(c[1]), c[2], g))
random.shuffle(rows); cnt = defaultdict(int); pick = []
i6n = st.index("C57BL_6NJ")
for r in rows:
    hom = [i for i, x in enumerate(r[3]) if x == "1/1"]
    if not hom: continue
    if r[3][i6n] == "1/1" or any(cnt[i] < 250 for i in hom):
        pick.append(r)
        for i in hom: cnt[i] += 1
refb = fetch([(r[0], r[1], r[1]) for r in pick])
with open(O + "/strains.tsv", "w") as f:
    f.write("name\t" + "\t".join(st) + "\n")
    for r in pick:
        ref = refb[(r[0], r[1], r[1])]
        if ref not in "ACGT" or ref == r[2]: continue
        name = "g:%s:%d:%s>%s" % (r[0], r[1], ref, r[2]); n0 = len(sites)
        add(r[0], r[1], ref, r[2], name, "strain")
        if len(sites) > n0: f.write(name + "\t" + "\t".join("1" if x == "1/1" else "0" for x in r[3]) + "\n")
# k-mers of the sites
seqs = fetch([(k[0], k[1] - K, k[1] + K) for k in sites])
km = defaultdict(list)
for k, (name, klass) in sites.items():
    s = seqs[(k[0], k[1] - K, k[1] + K)]
    assert s[K] == k[2], (name, s[K], k[2])
    if "N" in s: continue
    a = s[:K] + k[3] + s[K + 1:]
    for x, al in ((s, "ref"), (a, "alt"), (rc(s), "ref"), (rc(a), "alt")): km[x].append((name, al))
# expression: 30 k-mers per gene, from coding exons (or exons, if the gene is non-coding)
GENES = "Epcam Krt8 Krt18 Krt19 Cdh1 Elf3 Cdx1 Cdx2 Vil1 Krt20 Lgals4 Vim Col1a1 Col1a2 Col3a1 Twist1 Prrx1 Ptprc Xist Ddx3y Eif2s3y Uty Kdm5d Actb Gapdh Tbp Hprt Rpl13a Ppia".split()
ex = defaultdict(set); cds = defaultdict(set)
for l in gzip.open(GTF, "rt"):
    if l[0] == "#": continue
    c = l.split("\t")
    if c[2] not in ("exon", "CDS"): continue
    g = re.search(r'gene_name "([^"]+)"', c[8]).group(1)
    if g in GENES: (cds if c[2] == "CDS" else ex)[g].add((c[0], int(c[3]), int(c[4])))
nexp = 0
for g in GENES:
    iv = sorted(x for x in (cds[g] or ex[g]) if x[2] - x[1] + 1 >= 60)
    pos = [(c, p) for c, a, b in iv for p in range(a, b - 30, 7)]
    pos = sorted(set(pos)); step = max(1, len(pos) // 30); pos = pos[::step][:30]
    sq = fetch([(c, p, p + 30) for c, p in pos])
    for j, (c, p) in enumerate(pos):
        s = sq[(c, p, p + 30)]
        if "N" in s: continue
        for x in (s, rc(s)): km[x].append(("e:%s:%02d" % (g, j), "ref"))
        nexp += 1
name2pos = {name: (k[0], k[1]) for k, (name, klass) in sites.items()}
def same_pos(v): return len(set(name2pos.get(n) for n, al in v)) == 1 and name2pos.get(v[0][0]) is not None
with open(O + "/kmers.tsv", "w") as f, open(O + "/kmers.txt", "w") as h:
    for x, v in km.items():
        # unique k-mer, or reference k-mer shared by alternate alleles of the SAME position (e.g. Kras G12D/G12V)
        if len(v) == 1 or (all(al == "ref" for n, al in v) and len(set(n for n, al in v)) == len(v) and same_pos(v)):
            for n, al in v: f.write("%s\t%s\t%s\n" % (x, n, al))
            h.write(x + "\n")
with open(O + "/sites.tsv", "w") as f:
    for k, (name, klass) in sites.items(): f.write("%s\t%d\t%s\t%s\t%s\t%s\n" % (k[0], k[1], k[2], k[3], name, klass))
open(O + "/aliases.tsv", "w").write("".join("%s\t%s\n" % a for a in alias))
cl = defaultdict(int)
for name, klass in sites.values(): cl[klass] += 1
print("sites per class:", dict(cl)); print("expression k-mers:", nexp, " aliases:", len(alias), " unique k-mers:", sum(1 for v in km.values() if len(v) == 1), "with more than one name:", sum(1 for v in km.values() if len(v) > 1))
print("strain sites per strain (min/max):", min(cnt.values()), max(cnt.values()), " B6NJ:", cnt[i6n])
