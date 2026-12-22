# Analysis scripts

These are the scripts behind the panel in `panel/` and the tables in `tables/`. They are released **as run
for the paper**, with three kinds of change only: comments, usage texts and printed messages were translated
to English; absolute paths became command-line arguments or environment variables; and some output file
names, column headers and text labels were translated (every one is listed under
[Renamed files, headers and labels](#renamed-files-headers-and-labels)). Thresholds, filters and sample lists
were not touched.

They were **not re-run end to end after translation**. What was and was not checked is stated under
[What was verified](#what-was-verified). The analysis was exploratory: the scripts are a record of what was
done, not a packaged pipeline, and some inputs come from earlier steps that are not part of this release
(see `discovery/build_panel.py`).

To classify a sample you do not need anything in this directory: use `mc38id.py` and `kcount` at the top of
the repository.

## Software

| Tool | Used by | Version used for the paper |
|---|---|---|
| Python 3.8 or newer, standard library only | all `.py` | 3.15 |
| STAR | `discovery/align_rna.sh` | 2.7.11b |
| samtools | `align_rna.sh`, `site_kmers.py`, `build_panel.py`, `annotate_panel.py` | 1.21 |
| bcftools | `discovery/pileup_matrix.sh` | 1.21 |
| SRA Toolkit (`prefetch`, `vdb-dump`, `fasterq-dump`) | `align_rna.sh`, `counting/*.sh` | 3.1.1 |
| `kcount` (this repository, `make`) | `counting/*.sh` | – |
| bash 4, awk, GNU coreutils and findutils (`split -n l/N`, `xargs -P`, `sort`) | all `.sh` | – |

Reference data: GRCm39 primary assembly (FASTA with `.fai`), GENCODE vM36 primary-assembly annotation (GTF,
gzip), a STAR index built from both (`--sjdbOverhang 100`), a BED file of the coding universe, and a BED file
of Mouse Genomes Project variant sites of any strain.

## Environment variables

| Variable | Meaning | Read by |
|---|---|---|
| `MC38_REF` | reference FASTA (indexed) | `pileup_matrix.sh`, `site_kmers.py`, `build_panel.py`, `annotate_panel.py` |
| `MC38_GTF` | gene annotation, gzip-compressed GTF | `build_panel.py`, `annotate_panel.py` |
| `MC38_STAR_INDEX` | STAR genome directory | `align_rna.sh` |
| `MC38_CDS_BED` | BED of the coding universe (sorted, non-overlapping) | `pileup_matrix.sh` |
| `MC38_MGP_SITES` | gzip BED of Mouse Genomes Project sites (optional) | `pileup_matrix.sh` |
| `MC38_PANEL` | panel directory (`kmers.txt`, `kmers.tsv`) | `counting/*.sh` |
| `MC38_KCOUNT` | `kcount` executable (default: the one in this repository) | `counting/*.sh` |
| `MC38_SAMTOOLS` | samtools executable (default: `samtools` on `PATH`) | `build_panel.py`, `annotate_panel.py` |
| `MC38_WORK` | scratch directory (default: `$TMPDIR`, else `/tmp`) | `align_rna.sh`, `counting/*.sh` |

## Scripts

### `discovery/` – from alignments to the panel

| Script | What it does | Inputs | Outputs |
|---|---|---|---|
| `align_rna.sh <run> <run.sra> <out_dir>` | STAR two-pass alignment of one run from a local `.sra` file | `.sra` file, STAR index | `<run>.bam`, `.bam.bai`, `<run>.Log.final.out` |
| `pileup_matrix.sh <bams.txt> <out_dir> [jobs] [max_depth]` | `bcftools mpileup` over the coding universe for a list of BAMs, in parallel over chunks of the BED file | list of BAMs, reference, BED, MGP sites | `matrix.tsv` (chrom, pos, ref, alt, allele depths per BAM), `columns.txt`, `mgp.pos`, `matrix.done` |
| `private_mutations.py <dir> [vmin]` | mutations of each sample (absent from three normal C57BL/6 samples, not MGP sites) and how many of them each other sample carries | `matrix.tsv`, `columns.txt`, `mgp.pos` in `<dir>` | pairwise table on stdout; `<dir>/sample_<sample>.tsv` |
| `b_mca205_sets.py <dir>` | splits the mutations of MC38-B and MCA205 reference samples into the shared set (`BM`), B only (`Bp`) and MCA205 only (`Mp`); CT26 set common to two CT26 samples | `matrix.tsv`, `columns.txt`, `sample_*.tsv` in `<dir>` | `<dir>/class_BM.tsv`, `class_Bp.tsv`, `class_Mp.tsv`, `class_CT26.tsv`; sizes on stdout |
| `site_kmers.py <sites.tsv> <prefix>` | reference and alternate 31-mers, both strands, for a list of sites (used for the early panels; `build_panel.py` has the same step built in) | site list, reference | `<prefix>.tsv`, `<prefix>.txt` |
| `build_panel.py <inputs_dir> <panel_dir>` | assembles the panel: somatic sets, functional sites, catalogues of other lines, strain sites, expression k-mers | see the layout in the script header | `sites.tsv`, `kmers.tsv`, `kmers.txt`, `strains.tsv`, `aliases.tsv` |
| `annotate_panel.py <sites.tsv> <out.tsv>` | gene, canonical transcript, codon and protein change of every somatic site of the panel | panel `sites.tsv`, reference, GTF | annotated table (input of supplementary table 3); summary on stdout |

`pileup_matrix.sh` keeps the options of the original run (`-a FORMAT/AD -q 20 -Q 20 -B -I`) but differs in two
documented ways. The original was parallelised by chromosome and used a maximum depth of 100000
(`-d 100000`); with that value pileup did not finish at the end of chr1, so the remainder of chr1 was computed
with `-d 2000`, and one 0.4 Mb window (chr1:170,879,380-171,290,659; 0.074 % of the coding universe, 2 sites
of the B/MCA205 sets) was excluded because pileup did not complete there. The released script cuts the BED
file into as many chunks as there are jobs, takes the maximum depth as a parameter (default 2000) and does not
exclude the window. A matrix made with it is therefore not expected to be identical, row for row, to the one
used for the paper.

The panel in `panel/` holds the same sites and k-mers as the direct output of the original `build_panel.py`
run. Two things differ: the class names `strain` and `line_<NAME>` (see the rename table), and the two marker
sites `MARC:Ptpn11_G503V` and `MARC:Kras_G13R`, which the script writes with class `A` and the published
`panel/sites.tsv` lists under `func`.

### `counting/` – k-mer counts of the census runs

| Script | What it does | Outputs |
|---|---|---|
| `count_local_sra.sh <run> <source_dir> <out_dir>` | counts the panel k-mers in a run downloaded with `prefetch`; fails on any `vdb-dump` error and records the bases read | `<run>.sites.tsv`, `<run>.bases`, `<run>.err` |
| `count_wgs_parallel.sh <run> <out_dir> [n_parallel]` | the same for very large runs, extracting row ranges of the `.sra` file in parallel | `<run>.sites.tsv`, `<run>.prefetch.log` |

`<run>.sites.tsv` (site name, reference count, alternate count) is the input of `mc38id.py --sites`.

### `tables/` – numbers and tables of the paper

| Script | What it does | Inputs | Outputs |
|---|---|---|---|
| `b_mca205_vaf.py <matrix.tsv> <columns.txt> <mgp.pos> <class_dir> <prefix>` | per sample and set (BM, Bp, Mp, CT26): sites covered, detected, variant fraction; candidate somatic sites over all samples | pileup matrix, `class_*.tsv` | `<prefix>.classes.tsv`, `.sites.tsv`, `.sharing.tsv`, `.candidates.tsv` |
| `pairwise_sharing.py <candidates.tsv> [out.tsv]` | sharing of candidate mutations between groups of reference samples before any filter between lineages | `<prefix>.candidates.tsv` | supplementary table 5 |
| `three_group_sharing.py <candidates.tsv>` | candidate sites by presence in three groups of samples (Osaka MCA205, other MCA205, MC38-B) | `<prefix>.candidates.tsv` | table on stdout |
| `study_table.py <mc38id.tsv> <manifest> <provenance> <prefix>` | joins run verdicts with the manifest and the provenance table; one verdict per study | `mc38id.py` output, manifest, provenance table | `<prefix>.runs.tsv`, `<prefix>.studies.tsv` |
| `paper_numbers.py` (nine arguments, see header) | merges the two counting passes, calls `study_table.py`, and prints every number quoted in the paper | `mc38id.py` outputs of both passes, `<run>.bases` files, manifest, provenance, controls, release dates, `<prefix>.classes.tsv` | `mc38id.final.tsv`, `final.runs.tsv`, `final.studies.tsv`, `final.reciprocal.tsv`, `numbers.txt` |
| `supplementary_tables.py` (eight arguments, see header) | supplementary tables 1–4 and 6, and the data of figures 2–4 | output directory of `paper_numbers.py`, panel sites, annotated panel, release dates, `<prefix>.classes.tsv`, controls, run list of PRJNA1378553 | `supplementary_table_*.tsv`, `figure*.tsv` |
| `review_checks.py <sharing.tsv> <final.runs.tsv> <final.studies.tsv>` | additional calculations requested in review (stdout only) | `<prefix>.sharing.tsv`, outputs of `paper_numbers.py` | text on stdout |

The figure data are written as `supp_figure1_mutation_types.tsv`, `supp_figure2_studies_by_year.tsv` and
`supp_figure3_expression.tsv`, the numbers of the supplementary figures of the paper.

Section D of `review_checks.py` (country by lineage) lists the eight countries with most studies; countries
tied in number of studies are ordered by Python's set iteration order, so which tied countries appear can
change from one execution to the next unless `PYTHONHASHSEED` is fixed. This is how the original behaved and
it was left as is.

## Order in which the steps were run

1. **Discovery.** Reference runs of each candidate group and three normal C57BL/6 samples were aligned, a
   pileup matrix was made (`pileup_matrix.sh`), and per-sample mutations and their pairwise sharing were
   computed (`private_mutations.py`). This was done in three rounds as new groups appeared; round 3 ended
   with `b_mca205_sets.py`. `align_rna.sh` is the alignment script of step 4; the alignment scripts of the
   discovery rounds are not part of this release.
2. **Panel.** `build_panel.py`, then `annotate_panel.py`.
3. **Census.** Every run was counted against the panel (`count_local_sra.sh`; `count_wgs_parallel.sh` for
   the largest runs) and classified with `mc38id.py --sites`. Runs were counted in passes; the last pass
   (called "recount" here) records the number of bases read.
4. **B / MCA205 check by alignment.** 24 public MCA205 runs were aligned (`align_rna.sh`), a pileup matrix
   was made together with the BAMs of the discovery rounds (`pileup_matrix.sh`, 44 BAMs), and
   `b_mca205_vaf.py` was run with the `class_*.tsv` files of round 3.
5. **Tables.** `paper_numbers.py` (which runs `study_table.py`), `supplementary_tables.py`,
   `pairwise_sharing.py`, `three_group_sharing.py`, `review_checks.py`.

## Which steps need a large machine

| Step | What it needs |
|---|---|
| `align_rna.sh` | about 32 GB of RAM for the mouse STAR index plus 30 GB for BAM sorting as configured; 24 threads as configured; scratch space for the uncompressed FASTQ of one run |
| `pileup_matrix.sh` | CPU time: for the paper it ran with 30 to 120 `bcftools` processes; the matrix for 44 BAMs is 4.6 GB |
| `count_wgs_parallel.sh` | 100 parallel pipelines and up to 100 GB of fast scratch for one whole-genome run |
| `b_mca205_vaf.py` | no special hardware, but it reads the whole matrix in a single thread |
| `build_panel.py`, `annotate_panel.py` | no special hardware expected (they read the GTF and fetch sequences with samtools); not timed |
| `count_local_sra.sh` | any computer; 2 threads |
| all other `tables/*.py`, `private_mutations.py`, `b_mca205_sets.py`, `site_kmers.py` | any computer (the two discovery scripts read one pileup matrix) |

## Renamed files, headers and labels

Result files produced before this release use the names on the left. `paper_numbers.py`,
`supplementary_tables.py` and `review_checks.py` accept both the earlier and the current column names of the
`b_mca205_vaf.py` tables; `pairwise_sharing.py` and `three_group_sharing.py` use column positions only.
`supplementary_tables.py` also accepts the earlier file names of its first argument's directory. The other
scripts read the current names only.

### Scripts

| Earlier name | Current name |
|---|---|
| `alinha_rna_local.sh` | `discovery/align_rna.sh` |
| `descobre_grupos3.sh` (and the pileup part of the B/MCA205 job script) | `discovery/pileup_matrix.sh` |
| `analisa_pares.py` | `discovery/private_mutations.py` |
| `classes_r3.py` | `discovery/b_mca205_sets.py` |
| `kmers_sitios.py` | `discovery/site_kmers.py` |
| `monta_painel_v3.py` | `discovery/build_panel.py` |
| `anota_painel.py` | `discovery/annotate_panel.py` |
| `conta_kmers_local.sh` | `counting/count_local_sra.sh` |
| `conta_kmers_wgs_paralelo.sh` | `counting/count_wgs_parallel.sh` |
| `bmca_vaf.py` | `tables/b_mca205_vaf.py` |
| `bmca_triplo.py` | `tables/three_group_sharing.py` |
| `partilha_prefiltro.py` | `tables/pairwise_sharing.py` |
| `tabela_estudos.py` | `tables/study_table.py` |
| `numeros_artigo.py` | `tables/paper_numbers.py` |
| `suplementares.py` | `tables/supplementary_tables.py` |
| `revisao1.py` | `tables/review_checks.py` |

### Output files

| Written by | Earlier name | Current name |
|---|---|---|
| `pileup_matrix.sh` | `matriz.tsv` | `matrix.tsv` |
| `pileup_matrix.sh` | `colunas.txt` | `columns.txt` |
| `pileup_matrix.sh` | `matriz.pronto` | `matrix.done` |
| `pileup_matrix.sh` | `cromos.txt`, `u.<chrom>.bed`, `m.<chrom>.tsv` (temporary) | `chunks/` (temporary) |
| `private_mutations.py` | `amostra_<sample>.tsv` | `sample_<sample>.tsv` |
| `b_mca205_sets.py` | `classe_<set>.tsv` | `class_<set>.tsv` |
| `build_panel.py` | `sitios.tsv` | `sites.tsv` |
| `build_panel.py` | `cepas.tsv` | `strains.tsv` |
| `count_local_sra.sh`, `count_wgs_parallel.sh` | `<run>.sitios.tsv` | `<run>.sites.tsv` |
| `count_wgs_parallel.sh` | `<run>.partes/`, `faixas`, `FALHAS` (temporary) | `<run>.parts/`, `ranges`, `FAILED` (temporary) |
| `b_mca205_vaf.py` | `<prefix>.sitios.tsv` | `<prefix>.sites.tsv` |
| `b_mca205_vaf.py` | `<prefix>.partilha.tsv` | `<prefix>.sharing.tsv` |
| `b_mca205_vaf.py` | `<prefix>.novos.tsv` | `<prefix>.candidates.tsv` |
| `study_table.py` | `<prefix>.corridas.tsv` | `<prefix>.runs.tsv` |
| `study_table.py` | `<prefix>.estudos.tsv` | `<prefix>.studies.tsv` |
| `paper_numbers.py` | `final.corridas.tsv`, `final.estudos.tsv` | `final.runs.tsv`, `final.studies.tsv` |
| `paper_numbers.py` | `final.reciproca.tsv` | `final.reciprocal.tsv` |
| `paper_numbers.py` | `numeros.txt` | `numbers.txt` |
| `paper_numbers.py` | `tabela_estudos.log` | `study_table.log` |
| (input of `supplementary_tables.py`) | `mc38id.fecho.tsv` | `mc38id.recount.tsv` |

### Input layout of `build_panel.py`

| Earlier path | Current path under `<inputs_dir>` |
|---|---|
| `sitios.txt` | `lineage_A_sites.txt` |
| `descoberta/proprios_C.tsv`, `descoberta/proprios_Q.tsv` | `round1/own_C.tsv`, `round1/own_Q.tsv` |
| `descoberta/amostra_<sample>.tsv`, `descoberta2/amostra_<sample>.tsv` | `round1/sample_<sample>.tsv`, `round2/sample_<sample>.tsv` |
| `descoberta3/classe_<set>.tsv` | `round3/class_<set>.tsv` |
| `descoberta/s092.strains`, `descoberta/s092.mgp.tsv` | `round1/s092.strains`, `round1/s092.mgp.tsv` |
| `funcional/sitios_funcionais.txt` | `functional/functional_sites.txt` |
| `admissao.privados_<LINE>.tsv` | `catalogues/private_<LINE>.tsv` |

### Column headers

| File | Earlier header | Current header |
|---|---|---|
| stdout of `private_mutations.py` | `amostra` | `sample` |
| `strains.tsv` | `nome` | `name` |
| `<prefix>.classes.tsv` | `amostra`, `classe`, `avaliaveis`, `detectados`, `fracao`, `vaf_mediana_todos`, `vaf_q1_det`, `vaf_mediana_det`, `vaf_q3_det` | `sample`, `class`, `evaluable`, `detected`, `fraction`, `vaf_median_all`, `vaf_q1_det`, `vaf_median_det`, `vaf_q3_det` |
| `<prefix>.sites.tsv` | `classe`, `sitio` | `class`, `site` |
| `<prefix>.candidates.tsv` | `sitio`, `n_mut`, `n_aval`, `n_zero`, `amostras_mut` | `site`, `n_mut`, `n_eval`, `n_zero`, `samples_mut` |
| `<prefix>.sharing.tsv` | `A_mutada`, `B`, `sitios_A_avaliaveis_em_B`, `B_com_alt`, `fracao` | `A_mutated`, `B`, `A_sites_evaluable_in_B`, `B_with_alt`, `fraction` |
| stdout of `three_group_sharing.py` | `MCA205padrao`, `n_sitios` | `MCA205standard`, `n_sites` |

### Values and labels

| Where | Earlier value | Current value |
|---|---|---|
| class column of the panel `sites.tsv` (`build_panel.py`; read by `annotate_panel.py`) | `cepa` | `strain` |
| class column of the panel `sites.tsv` | `linha_<NAME>` | `line_<NAME>` |
| states printed by `three_group_sharing.py` | `tem`, `nao`, `parcial`, `sem_cob` | `present`, `absent`, `partial`, `low_cov` |
| source of each run in `numbers.txt` | `terceira_passada`, `fecho` | `third_pass`, `recount` |
| branch of A in `numbers.txt` when none is reported | `indeterminado` | `undetermined` |
| status words printed by the shell scripts | `PRONTO`, `FALHA`, `ja feito`, `PARALELO` | `DONE`, `FAILED`, `already done`, `PARALLEL` |
| environment variable of the counting scripts | `PAINEL` | `MC38_PANEL` |

The run tables used for the paper were classified with a panel whose catalogue classes were still called
`linha_<NAME>`; `supplementary_tables.py` renames those column headers to `line_<NAME>` when it writes
supplementary tables 2 and 6, and leaves headers that already say `line_` unchanged.

Other changes of interface (no change in what is computed):

- `align_rna.sh` takes the path of the `.sra` file as its second argument (it used to look the run up in two
  fixed download directories and to require a completion marker there).
- `build_panel.py` takes the input directory and the panel directory as two required arguments.
- `review_checks.py` takes its three input files as arguments (it used to take one directory).
- `count_wgs_parallel.sh` requires `MC38_PANEL` (it used to fall back to a fixed directory).
- `pileup_matrix.sh` stops with an error if any chunk fails; the original did not check.

## What was verified

After translation, on the real inputs of the paper (outputs written to a scratch directory and compared with
the existing result files):

| Check | Result |
|---|---|
| every `.py` parses; `bash -n` on every `.sh`; no undefined names in any `.py` | passed |
| `pairwise_sharing.py` on the candidate-site table of the paper, against supplementary table 5 | byte-identical |
| `three_group_sharing.py` against the original script on the same input | identical once the four state labels and two header words are mapped |
| `paper_numbers.py` with the nine inputs of the paper | `final.runs.tsv`, `final.studies.tsv`, `final.reciprocal.tsv`, `mc38id.final.tsv` byte-identical to the existing files; `numbers.txt` has the same 120 lines with the same numbers, words translated |
| `supplementary_tables.py`, fed with the files written by the translated `paper_numbers.py` | supplementary tables 1, 2, 3, 4, 6 and the three figure files byte-identical to the existing files |
| `review_checks.py` against the original script (same hash seed) | same 74 lines with the same numbers, words translated |

Checked on synthetic data only (a random 6000-row matrix with 36 samples; original and translated scripts
run side by side): `private_mutations.py`, `b_mca205_sets.py` and `b_mca205_vaf.py` give outputs identical to
the originals except for the translated headers, and the files they write with the new names and headers are
read correctly by `pairwise_sharing.py` and `three_group_sharing.py`.

Not run after translation:

- `align_rna.sh`, `pileup_matrix.sh`, `count_local_sra.sh`, `count_wgs_parallel.sh` (syntax check only).
  `pileup_matrix.sh` was reorganised (chunks of the BED file, one maximum depth) and in this form has never
  been executed.
- `site_kmers.py`, `build_panel.py`, `annotate_panel.py` (parse and name check only). In `build_panel.py`
  the input paths, the class names `strain` / `line_<NAME>` and the output file names changed.
- `b_mca205_vaf.py` on the real 4.6 GB matrix. The new column headers of its `classes` and `sharing` tables
  were therefore tested against the real data only through copies of the existing files with the header line
  replaced; `paper_numbers.py`, `supplementary_tables.py` and `review_checks.py` gave the same results with
  either header.
