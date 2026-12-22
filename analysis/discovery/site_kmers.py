#!/usr/bin/env python3
"""Writes the k-mers (31 nt, site in the centre) of the reference and of the alternate allele, on both strands,
for a list of sites.

Usage: site_kmers.py <sites.tsv> <output_prefix>
  <sites.tsv>      whitespace-separated: chrom pos ref alt name (GRCm39, 1-based)
  <output_prefix>  writes <prefix>.tsv (kmer <TAB> name <TAB> allele, ref|alt) and <prefix>.txt (k-mers only)
A k-mer that is not unique within the set is dropped (with it, that allele/strand of the sites that share it).

Environment: MC38_REF = reference FASTA with .fai index (required).
Tools that must be on PATH: samtools."""
import os, subprocess, sys
REF = os.environ["MC38_REF"]; K = 15
comp = str.maketrans("ACGT", "TGCA")
rc = lambda s: s.translate(comp)[::-1]
rows = [l.split() for l in open(sys.argv[1]) if l.strip()]
out = {}
for ch, pos, ref, alt, name in rows:
    pos = int(pos)
    seq = subprocess.run(["samtools", "faidx", REF, "%s:%d-%d" % (ch, pos - K, pos + K)], capture_output=True, text=True).stdout.split("\n", 1)[1].replace("\n", "").upper()
    assert seq[K] == ref, (name, seq[K], ref)
    if "N" in seq:
        continue
    r, a = seq, seq[:K] + alt + seq[K + 1:]
    for s, al in ((r, "ref"), (a, "alt"), (rc(r), "ref"), (rc(a), "alt")):
        out.setdefault(s, []).append((name, al))
with open(sys.argv[2] + ".tsv", "w") as f, open(sys.argv[2] + ".txt", "w") as g:
    for s, v in out.items():
        if len(v) == 1:
            f.write("%s\t%s\t%s\n" % (s, v[0][0], v[0][1])); g.write(s + "\n")
