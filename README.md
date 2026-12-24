# mc38id

**Which tumor is this "MC38" sample?** Cell line authentication for the mouse tumor model MC38
(also written MC-38, MCA-38, Colon 38, murine colon adenocarcinoma 38) from sequencing reads.

Public sequencing data labelled MC38 come from several unrelated tumors, and some datasets are other cell
lines altogether (CT26, B16F10, mixtures). The standard marker tests cannot separate tumors of the same
inbred mouse strain. `mc38id` assigns a sequencing library (RNA-seq, exome, WGS, or ATAC/ChIP with enough
coverage) to a lineage without alignment, by counting lineage-specific 31-mers in the reads. A typical
RNA-seq library is classified in seconds to minutes on one computer.

Use it to check your own MC38 stock, to find out which lineage a published dataset used before comparing
results across laboratories, or to screen for cross-contamination with CT26, MCA205 or B16F10.

**Paper.** The analysis behind this tool is written up in [`paper/`](paper/README.md): a replication and extension of
an AI-generated conjecture, on public sequencing data from 128 studies labelled MC38. It is a working paper, not peer
reviewed. A [PDF](paper/MC38_four_tumors_working_paper.pdf) is in the same folder. The supplementary tables (accessions of every study and run, with the lineage assigned) are printed in [`paper/supplementary_tables.md`](paper/supplementary_tables.md). The lineage of every study is in [`tables/supplementary_table_1_studies.tsv`](tables/supplementary_table_1_studies.tsv).

Keywords: MC38, MC-38, cell line authentication, misidentified cell lines, syngeneic mouse models,
immuno-oncology, k-mer genotyping, Kras G12C, Kras G13R, Ptpn11 G503V, MCA205, CT26.

> **Status.** Panel v3 and the decision rule were built in an exploratory analysis of public data.
> Lineage names (MC38-A … MC38-D) are provisional. A lineage is counted only when it is seen in data
> from at least two independent institutions.

## What it reports

| Label | Meaning | Marker |
|---|---|---|
| `MC38-A` | MC38 lineage A; branch reported as Kerafast-like / Leiden-like | Ptpn11 G503V |
| `MC38-B` | MC38 lineage B; shares about 500 mutations with public data of the fibrosarcoma line MCA205 | Kras G12C |
| `MC38-C` | MC38 lineage C | Kras G13R |
| `MC38-D` | MC38 lineage D (epithelial expression profile, C>T-dominated spectrum) | – |
| `unconfirmed-E` | mutation set seen in a single study (PRJNA1226250); not counted as a lineage | – |
| `4T1` | 4T1 mammary carcinoma (BALB/c); set carried by 4T1 data of six studies | – |
| `MCA205` | data labelled MCA205 (mutation set absent from MC38-B; MCA205 data also carry the set shared with MC38-B) | Kras G12C |
| `CT26` | CT26 (BALB/c) | Kras G12D + V8M in cis |
| `B16F10`, `LL2`, `EL4`, `PAN02`, … | other mouse lines (private-mutation catalogues) | – |
| `mixture:X+Y` | two lineages present in the same library | – |
| `none_detected` | enough coverage, no lineage found (e.g. host tissue, immune cells) | – |
| `insufficient_coverage` | fewer than 10 evaluable sites for every lineage | – |

It also reports read support for the driver sites, the best-matching mouse strain (from Mouse
Genomes Project sites), and, for RNA-seq, expression of epithelial/mesenchymal/immune marker genes
relative to housekeeping genes.

## Quick start (no compiler needed)

```
git clone <this repository> && cd mc38id
reproduce/example.sh          # downloads one public run (~1 GB), checks it, classifies it; expected verdict: MC38-A
reproduce/classify_sra_run.sh SRRxxxxxxx   # any other public run, by accession
```

`bin/kcount-linux-x86_64` is a prebuilt counter for 64-bit Linux (needs only glibc 2.14 or newer; checksum
in `bin/SHA256SUMS`). The scripts use it when `kcount` has not been built. They need `curl`, `gzip` and
Python 3 (standard library only).

## Build and test from source

```
make          # builds kcount (C, needs only a C compiler with pthreads)
make test     # classifier on six bundled examples; low-depth mode on subsampled examples; counter against a brute-force reference on synthetic reads
```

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
- `(low_fraction)` is appended to a call whose mean alternate-allele fraction (×2) is below 10 %: the
  lineage is a small part of the sample (tumor in host tissue, contamination, or index hopping)
- `none_detected` is stated only when lineages A, B, C and D each had ≥ 10 evaluable sites; otherwise the
  verdict is `insufficient_coverage`, and the column `not_evaluable` lists what could not be assessed

In pure cultures of one lineage, sites of the other lineages are detected at about 1–2 %
(mostly sequencing errors at deeply covered sites), so the 30 % threshold leaves a wide margin for
cultures. A tumor heavily diluted by host tissue can fall below it and is then reported as not detected;
look at the per-set fractions before concluding that a lineage is absent. Counting sites rather than reads keeps highly expressed genes from dominating.

### Low-depth mode (optional)

```
./mc38id.py --panel panel --low-depth sample.counts.tsv
```

For libraries in which few sites reach 8 reads, such as 10x 3' single-cell RNA-seq or sorted immune cells from a
tumor. The mode was suggested by Lucas Farias Rodrigues ([issue 1](https://github.com/gustavolac/mc38id/issues/1)),
who reported that the standard rule returns `insufficient_coverage` on most 10x 3' libraries. It is applied only when
the standard rule ends in `insufficient_coverage` or `none_detected`; a call made by the standard rule is never changed,
and without the option the output is the same as before.

- covered site: reference + alternate count ≥ 1; detected site: alternate count ≥ 1
- the set of each lineage (A trunk, B and MCA205 together, C, D, CT26) is compared with the sets of the other lineages
  by a one-sided Fisher exact test
- **called** when ≥ 5 sites are detected, the detected fraction is ≥ 5 times that of the other sets, and p < 1e-6
- MC38-B and MCA205 data share about 500 mutations, so they are tested together; the call is `MC38-B` or `MCA205` only
  when one private set has ≥ 3 detected sites and at least twice the detected fraction of the other, otherwise
  `B/MCA205-shared`
- calls are written as `MC38-A(low_depth)`, and a last column, `low_depth_tests`, gives detected/covered sites and p for
  each test

The thresholds are stricter than those proposed in the issue (p < 1e-4, no minimum ratio), which on deeply sequenced
libraries without tumor gave marginal calls. What was checked here: the per-site counts of the 562 runs of the paper,
whole and randomly subsampled to 10 %, 2 %, 0.5 % and 0.1 % of the reads. No library that has a call at full depth received a
different lineage in low-depth mode. At 0.1 % of the reads the standard rule called none of the 387 single-lineage MC38 and
CT26 libraries and the low-depth mode called 281 (A 94 of 174, B 79 of 85, C 59 of 77, D 9 of 9, CT26 40 of 42).
Subsampling imitates fewer reads, not the 3' bias of 10x data; the mode has not been validated by us on 10x libraries
of known lineage. Treat a low-depth call as a lead to confirm, and remember that it says a lineage is present in the
library, not that it is the only one. The census and the tables of the paper use the standard rule only.

## kcount

`kcount` counts a fixed list of k-mers (k ≤ 32) in reads. Unlike `grep -oF` it counts overlapping
matches; unlike a general k-mer counter it stores only the listed k-mers, so the table is a few MB
and stays in the CPU cache. On 10.4 million reads (6.4 GB FASTQ in RAM) with the 52k-k-mer panel it
took 18.7 s on one thread and 2.3 s on eight, against 250.9 s and 36.8 s for `jellyfish count --if`
(2.3.1) on the same machine, with identical counts.

It prints `kcount: N sequences, M bases` on stderr. Compare M with the size of the run at the archive: a
stream cut short by a network error gives a smaller number, and its result should not be trusted. Gzip
input given as a file and malformed FASTQ are refused with a non-zero exit status.

## Tables of the paper

`tables/` holds the tables behind the article, generated by script from the per-run site counts:

| File | Content |
|---|---|
| `supplementary_table_1_studies.tsv` | the 128 studies: category, verdict, runs analysed, marker mutations, source as declared in the publication (not verified), release year, publication |
| `supplementary_table_2_runs.tsv` | the 562 runs: verdict, sites detected / evaluable per mutation set, marker mutations, strain, marker-gene expression |
| `supplementary_table_3_mutation_sets.tsv` | the mutations of each set (GRCm39), with gene, codon and protein change |
| `supplementary_table_4_B_MCA205_alignment.tsv` | alignment-based check, run by run, of the sets shared by, and private to, MC38-B and MCA205 data |
| `supplementary_table_5_pairwise_sharing_before_filter.tsv` | candidate somatic mutations of each lineage reference found in the references of the others, with no filter between lineages |
| `supplementary_table_6_runs_outside_census.tsv` | control cell lines (CT26, 4T1, MCA205, MCA101, RAW264.7) and the second study of lineage D |
| `supp_figure1_mutation_types.tsv`, `supp_figure2_studies_by_year.tsv`, `supp_figure3_expression.tsv` | the numbers plotted in Supplementary Figures 1 to 3 |

Any row of Supplementary Table 2 can be reproduced from the public archive with `reproduce/classify_sra_run.sh <run>`.

The scripts that built the panel and these tables are in `analysis/`, with their own README. They are a record of
what was run for the paper, not a packaged pipeline.

## Panel

`panel/` (GRCm39 coordinates; classes explained in `panel/CLASSES.md`): `sites.tsv` (chrom, pos, ref, alt, name, class), `kmers.tsv`
(k-mer, site name, allele), `kmers.txt` (the k-mers alone), `strains.tsv` (strain genotypes at
Mouse Genomes Project sites). See `panel/VERSION`.

## Limitations

- Lineage definitions come from public data; a stock that diverged long ago may match only part of
  a lineage's sites.
- Sex is not inferred (the Xist/Y k-mers are not validated).
- Low-coverage libraries (sorted cells, shallow ATAC/ChIP, 10x 3' scRNA-seq) are often `insufficient_coverage` under the
  standard rule; see the optional low-depth mode.
- In FASTA input with sequences wrapped over several lines, k-mers spanning a line break are missed.

## How to cite

Costa GGL. Public sequencing data labelled MC38 come from at least four unrelated mouse tumors. Working paper, 2026.
https://github.com/gustavolac/mc38id (see `CITATION.cff`).

## License

MIT (code and panel). See `LICENSE`.
