# mc38id

**Which tumor is this "MC38" sample?**

Public sequencing data labelled as the mouse cell line MC38 come from several unrelated tumors, and
some are other cell lines altogether. `mc38id` assigns a sequencing library (RNA-seq, exome, WGS,
ATAC/ChIP with enough coverage) to one of these lineages without alignment, by counting
lineage-specific 31-mers in the reads. A typical RNA-seq library is classified in seconds to minutes.

> **Status: preliminary.** Panel v3 and the decision rule were built in an exploratory analysis of
> public data and are being written up. Lineage names (MC38-A … MC38-F) are provisional.

## What it reports

| Label | Meaning | Marker |
|---|---|---|
| `MC38-A` | MC38 lineage A; branch reported as Kerafast-like / Leiden-like | Ptpn11 G503V |
| `MC38-B` | MC38 lineage B; shares a mutational trunk with the fibrosarcoma line MCA205 | Kras G12C |
| `MC38-C` | MC38 lineage C | Kras G13R |
| `MC38-D` | MC38 lineage D (epithelial expression profile, C>T-dominated spectrum) | – |
| `MC38-E` | lineage seen in one study (PRJNA1226250), C57BL/6 | – |
| `MC38-F` | lineage seen in one study (PRJNA1534888), BALB/c | – |
| `MCA205` | MCA205 branch (not MC38-B) | Kras G12C |
| `CT26` | CT26 (BALB/c) | Kras G12D + V8M in cis |
| `B16F10`, `LL2`, `EL4`, `PAN02`, … | other mouse lines (private-mutation catalogues) | – |
| `mixture:X+Y` | two lineages present in the same library | – |
| `none_detected` | enough coverage, no lineage found (e.g. host tissue, immune cells) | – |
| `insufficient_coverage` | fewer than 10 evaluable sites for every lineage | – |

It also reports read support for the driver sites, the best-matching mouse strain (from Mouse
Genomes Project sites), and, for RNA-seq, expression of epithelial/mesenchymal/immune marker genes
relative to housekeeping genes.

## Install

```
make          # builds kcount (C, needs only a C compiler with pthreads)
make test     # classifies six bundled examples and checks the result
```

`mc38id.py` needs Python 3 (standard library only).

## Use

```
# 1. count the panel k-mers in the reads (FASTQ, FASTA or one sequence per line; files or stdin)
./kcount -t 8 panel/kmers.txt sample_R1.fastq sample_R2.fastq > sample.counts.tsv
pigz -dc sample_R*.fastq.gz | ./kcount -t 8 panel/kmers.txt > sample.counts.tsv

# 2. classify (one line per sample, or a readable report with --long)
./mc38id.py --panel panel sample.counts.tsv
./mc38id.py --panel panel --long sample.counts.tsv
```

Straight from an SRA run, without keeping the reads:

```
prefetch SRRxxxxxxx && vdb-dump -f tab -C READ SRRxxxxxxx | ./kcount -t 4 -f lines panel/kmers.txt > SRRxxxxxxx.counts.tsv
```

## Decision rule

For each lineage, over its private somatic sites (each site = one 31-mer centred on the reference
allele and one on the alternate allele, both strands):

- evaluable site: reference + alternate count ≥ 8
- detected site: alternate count ≥ 2
- **present**: ≥ 10 evaluable sites and ≥ 30 % of them detected
- trace (reported, not called): ≥ 8 detected sites and ≥ 8 % of evaluable sites

In pure cultures of one lineage, sites of the other lineages are detected at about 1–2 %
(sequencing noise), so the 30 % threshold leaves a wide margin and still calls tumors diluted by
host tissue. Counting sites rather than reads keeps highly expressed genes from dominating.

## kcount

`kcount` counts a fixed list of k-mers (k ≤ 32) in reads. Unlike `grep -oF` it counts overlapping
matches; unlike a general k-mer counter it stores only the listed k-mers, so the table is a few MB
and stays in the CPU cache. On 10.4 million reads (6.4 GB FASTQ in RAM) with the 52k-k-mer panel it
took 18.7 s on one thread and 2.3 s on eight, against 250.9 s and 36.8 s for `jellyfish count --if`
(2.3.1) on the same machine, with identical counts.

## Panel

`panel/` (GRCm39 coordinates): `sites.tsv` (chrom, pos, ref, alt, name, class), `kmers.tsv`
(k-mer, site name, allele), `kmers.txt` (the k-mers alone), `strains.tsv` (strain genotypes at
Mouse Genomes Project sites). See `panel/VERSION`.

## Limitations

- Lineage definitions come from public data; a stock that diverged long ago may match only part of
  a lineage's sites.
- Sex is not inferred (the Xist/Y k-mers are not validated).
- Low-coverage libraries (sorted cells, shallow ATAC/ChIP) are often `insufficient_coverage`.
- In FASTA input with sequences wrapped over several lines, k-mers spanning a line break are missed.

## License

MIT (code and panel). See `LICENSE`.
