# Public sequencing data labelled MC38 come from at least four unrelated mouse tumors

*Working paper, not peer reviewed. Version of 22 December 2026. Posted with the code and tables in this repository.*

[PDF version](MC38_four_tumors_working_paper.pdf) · [Supplementary tables](supplementary_tables.md) ([PDF](MC38_four_tumors_supplementary_tables.pdf))

**Gustavo Gilson Lacerda Costa**

Centro Nacional de Processamento de Alto Desempenho em São Paulo (CENAPAD-SP), Universidade Estadual de Campinas (UNICAMP), Campinas, Brazil

Correspondence: glacerda@unicamp.br

## Abstract

MC38 is a widely used mouse tumor model in cancer immunotherapy research, and every comparison between laboratories assumes that the name denotes one tumor. We tested this in public sequencing data from 128 studies whose samples are labelled MC38, using the mutations each sample carries as a fingerprint. The data fall into four groups. Between groups, a few percent of mutations are shared (0.1 to 4.3%), the level seen against a tumor of a different mouse strain (0.2 to 2.1%); within a group, 57 to 95%. Each group recurs in data from at least two institutions. Two groups account for 91 of the 97 classified studies: lineage A (64 studies, Ptpn11 G503V) and lineage B (27 studies, Kras G12C, a drug target). Lineage B also shares about 500 mutations with data deposited as the fibrosarcoma line MCA205 by four institutions. In nine further studies the deposited data contain another cell line. The declared cell supplier does not predict the lineage. We give the lineage of every study and a tool that classifies any RNA-seq or exome dataset in minutes. This is a replication and extension of an AI-generated conjecture, built separately in its choice of studies, code, reference samples and controls. The hypothesis is the conjecture’s; both it and this test were produced by AI systems of the same developer, the test under human direction.

## Introduction

A cell line is useful only if its name identifies one biological object. Human cell lines are routinely authenticated with a standard DNA test, and registers of misidentified human lines exist (8). Mouse lines are harder: laboratory mice of one strain are almost genetically identical, so tests based on strain markers have little power to tell two tumors of the same strain apart (9). In practice a mouse cell line is identified by the label on the vial.

The original report is specific. Colon Tumor 38 arose in a female C57BL/6 mouse given weekly injections of 1,2-dimethylhydrazine (DMH) for seven months, and was an adenocarcinoma (a cancer of gland-forming lining cells), grade II at origin and grade III after transplantation, one of four tumors out of 82 that survived transplantation (1). MC38 is catalogued accordingly as a colon adenocarcinoma of the C57BL/6 strain (2). The literature already holds three warnings. One genome study names dimethylhydrazine in its introduction and methylcholanthrene in its methods (3). Two genome studies note that MC38 is dominated by C-to-A changes (3, 4), while azoxymethane, the intermediate through which DMH acts (1), gives about 90% C-to-T changes in mouse colon tumors (5) and methylcholanthrene-induced sarcomas give the C-to-A pattern (6). And stocks from two sources share only about 35% of their protein-changing variants, which the authors read as divergence of one line (7).

An AI-generated conjecture went further (19): public MC38 samples may derive from at least four unrelated tumors, three of them with a mutation pattern unlike that of DMH, and the rare fourth a candidate for the original. Unrelated is a strong and testable claim. If two samples descend from one tumor they must share the mutations that tumor had when it was first put in culture, however long they have been apart. If they share none, they are different tumors.

We set out to replicate this on 128 public sequencing studies whose sample titles say MC38. About as many further studies name MC38 only in other metadata fields or spell it MC-38; they are not included.

## Samples labelled MC38 fall into tumors with no shared history

We first defined, for each candidate group, the mutations found in its samples and absent from normal mouse tissue and from known strain differences. We then asked of every dataset: of this group’s mutations that the data can see, what fraction is present?

The groups separate cleanly. Pooled over the runs assigned to a lineage, 63 to 97% of that lineage’s mutations are detected, against 0.4 to 7.5% of any other set (Supplementary Note). Run by run, the fraction of the own set has a median of 89% in A (range 40 to 100%), 96% in B (66 to 99%), 63% in C (41 to 75%) and 97% in D (95 to 97%). The largest fraction of any other set in a run has a median of 2 to 8% and never exceeds 20%. This background comes mostly from sequencing errors at deeply covered sites, which a rule of two variant reads lets through. The low values of the own set come from tumors diluted by host tissue and, in C, from a small set of which about a quarter of the sites are not general to the lineage.

A comparison of this kind cannot by itself exclude a common origin. Each set was defined as absent from the reference samples of the other lineages, so a trunk shared by two lineages would have been removed from both. The conjecture names this as its own limitation (19). We therefore repeated the comparison with no filter between lineages. For each reference sample we took every candidate somatic mutation, and asked how many are present in the reference samples of each group:

| Mutations called in | Sites | Present in A | in B | in C | in D | in CT26 | in normal tissue |
|---|---|---|---|---|---|---|---|
| Lineage A | 4,579 | 82.9% | 0.5% | 0.1% | 0.3% | 0.2% | 0.3% |
| Lineage B | 3,374 | 0.5% | 78.8% | 1.1% | 3.0% | 1.2% | 0.1% |
| Lineage C | 315 | 0.2% | 1.7% | 94.6% | 4.3% | 0.8% | 0.1% |
| Lineage D | 4,343 | 0.3% | 1.5% | 0.9% | 57.4% | 0.6% | 0.1% |
| CT26 | 1,430 | 0.4% | 2.1% | 0.9% | 1.8% | 90.7% | 0.0% |

Between lineages, 0.1 to 4.3% of the mutations of one are found in another. That is the level found between any MC38 lineage and CT26 (0.2 to 2.1%), a tumor of a different mouse strain, and far from the 57 to 95% found between samples of the same lineage. The comparison does find a common origin where there is one: about half of the mutations of B are present in MCA205 data (next section). No pair of the four lineages shares a detectable mutational trunk. The lowest value within a lineage, 57% in D, comes from two tumors grown in mice that each carry further calls of their own; all 1,075 mutations of the D set covered in both are present in both.

The lineages also differ in the kind of mutation that dominates. C-to-A changes are the largest class in A (51%), B (54%) and C (33%); in D, 91% are C-to-T (Supplementary Figure 1; each change is counted together with its mirror image on the opposite DNA strand). Different mutagens leave different mixtures of this kind. The pattern of D is of the type reported for azoxymethane-induced colon tumors (5), and that of A and B of the type reported for methylcholanthrene-induced sarcomas (6). A pattern points to a class of cause at most: C-to-T changes are common to methylating agents and to defective DNA mismatch repair, C-to-A changes have several known causes, and the set of C holds only 95 mutations.

Per study, the split is 64 for A, 27 for B, 5 for C and 1 for D. A second study of D, named in the conjecture and outside our title-based census, was classified separately: all four of its tumors that we sampled are D. The conjecture, on a different set of 126 mostly recent studies with one run each, reported 54, 46, 4 and 2. The order agrees. The share of B differs (27 of 97 here, 46 of 106 there). B is concentrated in recent deposits: among studies released up to 2023 we find 30 A and 4 B, and among those released in 2024 to 2026, 34 A and 23 B (Supplementary Figure 2). Restricted to the recent studies, our share of B (38%) is close to the conjecture’s (43%). B is also concentrated in one country: 18 of the 27 B studies were deposited from China, where B is 18 of 23 classified studies, against 3 of 36 from the United States. These data cannot separate period from place.

![figure1 studies by mutation set](figures/figure1_studies_by_mutation_set.png)

**Figure 1.** Every study of the census, grouped by the lineage assigned to it. Each row is one mutation set; a dark cell means that most of the set was detected in the study. The lower rows mark the studies in which each marker mutation was seen.

![figure2 overview](figures/figure2_overview.png)

**Figure 2.** Each box is a set of datasets that share a mutational history. Only lineage B shares mutations with data of another line, MCA205. One of the two lineage D studies is outside the 128. One study with a mutation set seen nowhere else is not shown.

## Lineage B shares about 500 mutations with data labelled MCA205

The conjecture notes, as a limitation, that another cell line carried some of B’s markers. We followed this up. First, 82 of the 84 B datasets with coverage of the site carry Kras G12C, a mutation that switches on a growth signal and for which specific inhibitors exist.

We then compared B with public data of other mouse cell lines used as controls. Data labelled MCA205 from nine studies, deposited by four institutions in four countries, carry Kras G12C and about two thirds of B’s mutations. MCA205 is catalogued as a mouse fibrosarcoma, a tumor of connective tissue, of the same mouse strain (10).

Aligning the public reads of four B samples from four laboratories and of two MCA205 samples side by side separates three sets of mutations. We then measured the three sets in 16 further MCA205 runs that played no part in defining them:

| Set | Mutations | Present in B samples (4 studies) | Present in MCA205 samples (8 studies, 3 institutions) |
|---|---|---|---|
| Shared by B and MCA205 | 502 | 99 to 100% | 96 to 100% |
| B only | 280 | 98 to 100% | 0 to 6% |
| MCA205 only | 605 | 0% | 93 to 100% |

The ninth study, from the fourth institution, covers few of the sites and shows the same pattern. A shared set of about 500 mutations cannot arise twice: lineage B and these MCA205 data contain genetic material of common origin. The data do not establish how. In these MCA205 runs all three sets sit at about half the read fraction that the shared set has in B (0.27 to 0.32 against 0.45 to 0.50). One further MCA205 study carries half of the MCA205-only set and none of the shared set, and another carries part of the B-only set. A simple tree with two branches does not account for these observations, and we do not propose one.

All 27 B studies carry the B-only set; none carries the MCA205-only set. The data therefore show a stock that is called MC38 in 27 studies and shares about 500 mutations with what these laboratories deposit as MCA205. They cannot show which of the two names, if either, is historically correct for that material.

Expression of epithelial marker genes sets lineage D apart but does not separate A, B and C from an accepted carcinoma line (Supplementary Note).

## Some MC38 datasets contain other cell lines or mixtures

Beyond the lineages above, the deposited data of several studies match a different, well-known cell line. We state only what the deposited reads contain. An audit of the original records confirmed that the submitters describe every one of these runs as MC38. In several of these studies the same project also holds samples labelled CT26, with consecutive sample numbers or shared sequencing lanes, so a swap of samples or labels before deposition is a sufficient explanation; the data cannot tell where the swap happened.

The data contain CT26, a colon tumor line of another mouse strain, in three studies; the mammary tumor line 4T1 in one; the melanoma line B16F10 in one; and two lines side by side in four (Figure 1; table in the Supplementary Note). Control data of CT26, 4T1 and the macrophage line RAW264.7 behave as expected.

Twenty-one further studies show no tumor lineage: in 13 no set passes the threshold, and in 8 the coverage is too low to tell. One of the 13 has the A set at 19% and 30% in its two runs, just under the threshold. These include host tissue and sorted immune cells from tumor-bearing mice, where no tumor mutation is expected.

## What differs between lineages that matters to an experiment

|  | Lineage A | Lineage B | Lineage C | Lineage D |
|---|---|---|---|---|
| Studies | 64 | 27 | 5 | 2 |
| Marker mutation (runs with coverage) | Ptpn11 G503V (159 of 163) | Kras G12C (82 of 84) | Kras G13R (70 of 70) | none of the three |
| Dominant mutation type | C to A | C to A | C to A | C to T |
| Epithelial marker genes | not expressed | not expressed | not expressed | expressed |
| Related line in data of two or more groups | none found | MCA205 | none found | none found |

**Drug response.** Inhibitors of KRAS G12C act on the G12C protein only. A study of such a drug in MC38 tests a model that carries the target if the stock is B, and one that lacks it if the stock is A, C or D. The published record already shows the split. One study uses MC38 as its KRAS wild-type control for G12C inhibitors (11). Another describes its MC38 cells as KRAS G13R (12). A third chooses MC38 because it carries the SHP2 mutation G503V, SHP2 being the protein encoded by Ptpn11 (13). The second statement cannot describe the same tumor as the other two: the first would fit any lineage without a Kras mutation, the second would fit C, the third would fit A, and none would fit B.

**Immune targets.** Immunotherapy studies in MC38 often follow immune cells that recognise specific mutated proteins of the tumor. Lineages with no shared mutations share none of the targets that mutations create; targets that do not depend on the tumor’s own mutations, such as engineered antigens, are not affected. A reagent built for a mutation of lineage A is not expected to find its target in B. We did not compare responses to treatment. The conjecture did, from published growth curves, and found similar responses to PD-1 or PD-L1 antibodies in A and B (19).

**Supplier.** Among studies that state where their cells came from, the same declared supplier appears in several lineages: one name in A (7 studies), B (2) and D (1), another in A (5) and B (1). A declaration may be wrong or may refer to a parent stock, and it says nothing about what a supplier ships. Naming the supplier in a paper does not identify the tumor.

## A tool that identifies the lineage in seconds to minutes

We release mc38id, which assigns a sequencing dataset to a lineage without aligning reads to a genome. It looks for short DNA words of 31 letters that exist only in reads carrying a given mutation, 52,360 words in total, and reports which lineage’s words are present.

A lineage is called when at least 10 of its sites are covered and at least 30% of them show the mutation. Cultures and most tumors score well above it on their own lineage (run medians of 63 to 97%) and below 20% on every other set. A tumor heavily diluted by host tissue can fall under the threshold and is then reported as not detected.

The tool also reports the marker mutations, the mouse strain, and, for RNA data, whether epithelial or connective-tissue marker genes are expressed. A laboratory with any sequencing data of its own MC38 stock can run it; it needs a C compiler, Python and a few megabytes of memory.

## Discussion

The name MC38 does not identify one tumor. In public data it identifies at least four unrelated ones, and the two largest account for nine in ten of the studies we could classify. They are four different tumors whether they were distinct from the start or entered the name MC38 later; the data cannot tell these apart, and for anyone comparing experiments the consequence is the same.

Three consequences follow.

**Results obtained with different lineages are not about the same object.** A finding made in lineage A is a finding about lineage A. Disagreements between laboratories that used MC38 should be re-read with the lineage in hand. Because the raw data are public, this can be done today for every study in our table without new experiments.

**Lineage B shares mutations with data labelled MCA205.** B is 27 of the 97 classified studies. How the two came to share about 500 mutations, and which label is historically right, are questions for the laboratories that hold the old records and stocks; the sequence data cannot answer them. The practical point does not depend on the answer: B carries Kras G12C, and A does not.

**Identity can be checked from data that laboratories already have.** Any RNA-seq or exome dataset of a stock is enough. We suggest that papers using MC38 report the lineage, and that repositories of cell lines list the lineages as distinct entries.

The study has limits. It uses only deposited data, so it describes what was sequenced, not what is in any freezer; proof in the strong sense would need sequencing of vials from repositories and early stocks. We sampled three runs per study in most cases. Lineage D rests on two studies. Three observations rest on one study or one group each and support no conclusion here: a further mutation set seen in one MC38 study; one MCA205 study whose data carry part of the MCA205-only set and none of the mutations shared with B; and data labelled MCA101, from one project, that match lineage C. Which lineage, if any, is the tumor first described as Colon Tumor 38 cannot be settled from these data. Lineage D is the only one whose mutation type (that of methylating agents, the class DMH belongs to) and expression (epithelial) are both compatible with the 1975 description. Compatibility is not identification: D carries changes in DNA mismatch-repair genes, which can give the same mutation type; it was not compared with every epithelial line of the strain; and A, B and C are not excluded by their expression. D is also the rarest, and rests on two studies. Lineage C has the thinnest support of the other three: 95 mutations, five studies and four institutions. Cultures and tumors were not analysed separately, the mouse substrain was not examined, and no vial from a repository was sequenced. The proportions describe a census built from sample titles, not the MC38 literature.

The conjecture that prompted this work was produced by an AI system from a broad screen of public data. The idea that MC38 covers four unrelated tumors is the conjecture’s, not ours. Our test agrees with it on every qualitative point we examined: four groups without shared mutations, Ptpn11 G503V in A and Kras G13R in C, the C-to-A pattern in A, B and C, the C-to-T pattern and epithelial profile of the fourth group. What this work adds is a separately built analysis, an answer to the limitation the conjecture states for itself (that filtering might have removed a shared trunk), and three extensions: the 500 mutations that B shares with MCA205 data from four institutions, the datasets that match other cell lines altogether, and a tool that lets any laboratory check its own stock. A conjecture supported by a second, separately built analysis stands on firmer ground. Here both the hypothesis and its test were produced by AI systems working on public data, with humans setting the question and judging the answer.

## Methods

**Data.** Public sequencing runs of mouse samples whose sample title contains MC38 (list frozen on 18 December 2026): 128 studies. Three runs per study were analysed first; further runs of the studies that came out discordant were then added, 562 runs in total. Reference stocks and control cell lines were analysed separately. For the 258 runs counted in the second round, the amount read was checked against the archive record: bases within 1% for 253 runs, and the exact number of reads for 5 single-cell runs whose barcode reads the archive does not count.

**Discovery of lineage mutations.** For reference samples of each candidate lineage, reads were aligned to the mouse genome (GRCm39) and base counts were collected at every coding position. A mutation was assigned to a sample when at least 15 reads covered the site, at least 5 carried the variant and the variant fraction was at least 20%, and when it was absent from three normal mouse tissues and from a catalogue of inherited differences between mouse strains (Mouse Genomes Project, ref. 18). Lineage sets are the mutations shared by the reference samples of a lineage and absent from the others. The pairwise comparison between lineages uses the calls before this last step, restricted to sites where at least three of the aligned samples have no variant read; a mutation counts as present in another sample with at least 15 reads, 3 variant reads and a variant fraction of 5%.

**Comparison of lineage B and MCA205.** Reads of 24 runs labelled MCA205, from 12 studies, were aligned and base counts collected at the coding positions together with the reference samples. A site counted as covered with at least 15 reads and as carrying the mutation with at least 3 variant reads and a variant fraction of at least 5%. A window of 0.4 million bases (chr1:170,879,380-171,290,659; 0.07% of the coding positions) was left out because the read pileup did not complete there. One study had too few covered sites to assess.

**Genotyping without alignment.** For each mutation we took the 31-letter DNA words centred on the reference base and on the variant base, on both strands. Reads were taken from the public archive and the words counted with kcount. Each archive record was read as one sequence, with read mates and any barcode reads joined end to end; a word that spans such a junction can match a panel word only by chance. A site is evaluable with 8 or more counts in total and detected with 2 or more variant counts.

**Assignment.** A lineage is present when at least 10 of its sites are evaluable and at least 30% are detected. Lineage A is called on the 370 sites common to its two reference stocks. A call whose mean variant fraction, doubled, is below 10% is flagged as low fraction. A study is assigned to a lineage when its runs give that lineage and no other; studies with more than one signal are listed separately. A marker mutation counts as carried with at least 8 reads at the site, 3 variant reads and a variant fraction of 10%.

**Other measurements.** Mouse strain from inherited variants; marker mutations by read counts at the site; expression of marker genes from counts of 30 words per gene, relative to four housekeeping genes; control cell lines from public data of CT26, MCA205, 4T1, CMT93, LLC and RAW264.7.

**Annotation.** Protein-level names were recomputed from the genome sequence and gene models (GENCODE vM36).

**Statistics.** The comparisons reported are between fractions of 57 to 97% and fractions of a few percent, each over tens to thousands of sites; no significance test is needed to separate them, and none is reported.

**Code and data.** Tool, panel and tables: https://github.com/gustavolac/mc38id.

**What counts as a finding.** A lineage, or a relationship between lines, is stated in the main text only if it recurs in datasets deposited by at least two independent institutions. A deposit that matches another cell line is by nature an observation about one study and is reported as such. Support is counted by study and by submitting institution, not by sequencing run, and studies from the same group count once. Observations that rest on a single study or a single group are reported in Supplementary Table 1 and noted as limitations. No lineage, relationship between lines or mechanism is inferred from them.

## How this work was done

The hypothesis came from a public list of AI-generated conjectures (conjectures.claude.com, genome-gazing item 290). The test reported here was planned, coded, executed and written by an AI system (Claude, Anthropic) over about three days, with a human author who set the goal, supplied the computing resources, redirected the work towards practical outputs and takes responsibility for the result.

The conjecture and this test were produced by AI systems of the same developer. What is separate is the selection of studies, the code, the reference samples and the controls. The mutation sets were built knowing the headline claim of the conjecture; its full text was read on 21 December 2026, before the control analyses and the final recount. We did not re-test its germline comparison of A and B, its dating of lineage D or its comparison of treatment responses.

The analysis was exploratory. Thresholds and mutation sets were adjusted while results were being read; no analysis plan was registered in advance. The central result does not rest on those choices: with no filter between lineages, 0.1 to 4.3% of the mutations of one lineage are found in another, where a common origin would require most of them.

Safeguards used: independent AI reviewers with no knowledge of the expected result re-derived the protein annotations, audited the original sample records of every study named as discordant, and reviewed the code. Their findings, including defects that were then corrected, and the errors made and corrected along the way, are recorded in the project notebook.

## Statements

**Author contributions.** G.G.L.C. is the sole author. He chose the question, supplied the computing resources, directed the work, reviewed the results and takes responsibility for the article. The analysis, the code and the text were produced by an AI system under his direction, as described above.

**Data availability.** All sequencing data are public and are identified by their archive accessions. Supplementary Table 1 lists every study with its lineage, marker mutations, declared supplier and publication; Supplementary Table 2 lists every run; Supplementary Table 3 lists the mutations of each set with gene and protein change; Table 4 the alignment-based comparison of B and MCA205, run by run; Table 5 the pairwise comparison between lineages; Table 6 the control runs and the second study of lineage D. The tables are in the repository under `tables/`.

**Code availability.** The tool, the panel and the tables are at https://github.com/gustavolac/mc38id under the MIT license.

**Ethics.** This study is computational only. It analysed sequencing data already deposited in public archives by other groups. No animals were used, and no cells or tissues were obtained, handled or cultured for it.

**Competing interests.** The author declares no competing interests.

**Funding.** This work received no specific funding.

## Supplementary Note

Detection of each mutation set in the runs assigned to each lineage, pooled over runs. The sets were defined as absent from the reference samples of the other lineages, so this table shows how well the sets classify, not whether the lineages share an origin.

| Datasets assigned to | Runs | Own mutations detected | Other lineages’ mutations detected |
|---|---|---|---|
| Lineage A | 170 | 87.6% | 0.8 to 4.1% |
| Lineage B | 85 | 95.0% | 0.8 to 4.6% (MCA205-only set: 1.2%) |
| Lineage C | 77 | 62.9% | 0.6 to 3.0% |
| Lineage D | 9 | 96.5% | 0.4 to 7.5% |

Within lineage A we also recover the two known branches, named here after the stocks in which they were first sequenced: 29 studies match the Leiden stock, 20 the Kerafast stock, one holds both, and the rest are intermediate or undetermined. The two stocks share a trunk of 370 mutations in our panel, the set used to call lineage A, and each has hundreds of its own: the same tumor after a long separation.

![supp figure1 mutation types](figures/supp_figure1_mutation_types.png)

**Supplementary Figure 1.** Types of single-base change in the mutation set of each lineage (for A, the 370 mutations common to its two stocks). Each change is counted together with its mirror image on the opposite strand. Different mutagens leave different mixtures of these types.

![supp figure2 studies by year](figures/supp_figure2_studies_by_year.png)

**Supplementary Figure 2.** Studies per lineage by year of public release of the data. Numbers above the bars are totals; numbers inside are lineage B.

A and B express none of five epithelial marker genes and high levels of vimentin, a marker of mesenchymal cells that most cultured cells express. C is the same except for keratin 8, which is detected in some of its studies (Supplementary Figure 3). This says little about the tissue of origin: the CT26 data, from an accepted colon carcinoma, show the same profile as A and B. Lineage D does express the epithelial genes, in both studies where it appears. Both sequenced tumors grown in mice, but the runs carry the lineage mutations at close to the read fraction expected of pure tumor, so the signal is not host tissue.

![supp figure3 expression](figures/supp_figure3_expression.png)

**Supplementary Figure 3.** Expression of marker genes by lineage, from counts of gene-specific DNA words in RNA-seq runs. Runs with enough housekeeping signal only. CT26, a colon carcinoma line, is shown for comparison. The second study of lineage D, outside the census, shows the same profile in its four tumors.

Deposited data labelled MC38 that contain another cell line:

| What the data contain | Studies | Evidence |
|---|---|---|
| CT26, a colon tumor line of a different mouse strain (BALB/c) | 3 | 94% of CT26 mutations; BALB/c strain markers; Kras G12D with V8M on the same DNA molecule, as published for CT26 (17) |
| 4T1, a mammary tumor line of the BALB/c strain | 1 | the mutation set carried by all 12 runs of six 4T1 studies; BALB/c strain markers |
| B16F10, a melanoma line | 1 | B16F10 private mutations in all six runs |
| A mixture of lineage B and CT26 | 1 | both mutation sets and both Kras variants in every run |
| Lineage B in all six control libraries and CT26 in all six gene-edited libraries of the same study | 1 | per-sample verdicts differ by condition; labels may have been exchanged before deposition |

The control lines behave as expected. Four CT26 datasets from four independent studies carry the CT26 set. Twelve 4T1 datasets from six studies carry one 4T1 set and none of the MC38 or CT26 sets. Two datasets of the macrophage line RAW264.7 carry none. In these controls the sets did not respond to the strain background.

Historical notes. In 1987 a tumor written MCA-38, described there as an adenocarcinoma, was used in the same experiments as four newly induced sarcomas named MCA-101, -102, -105 and -106 (14). A 1991 abstract lists MC-38 among methylcholanthrene-induced sarcoma cells (15), which may be loose wording. The earliest abstract we found that names MCA 205 is also from 1991 (16). MCA-38 is still a registered synonym of MC38 (2). We found no published record of an exchange, and we do not claim one.

**Residue numbering.** Ptpn11 G503V follows the numbering used in the literature; in the reference mouse transcript the same change is G507V.

## Supplementary tables

The tables are printed in condensed form in [supplementary_tables.md](supplementary_tables.md) ([PDF](MC38_four_tumors_supplementary_tables.pdf)); the full files are in the `tables/` folder of the repository.

| Table | Content | File |
|---|---|---|
| 1 | the 128 studies (BioProject accessions): category, verdict, runs analysed, marker mutations, declared source, release year, publication | `tables/supplementary_table_1_studies.tsv` |
| 2 | the 562 runs (run accessions): verdict, sites detected and evaluable per mutation set, markers, strain, marker-gene expression | `tables/supplementary_table_2_runs.tsv` |
| 3 | the mutations of each set, with gene and protein change | `tables/supplementary_table_3_mutation_sets.tsv` |
| 4 | alignment-based comparison of lineage B and MCA205, run by run | `tables/supplementary_table_4_B_MCA205_alignment.tsv` |
| 5 | pairwise sharing between lineage references with no filter between lineages | `tables/supplementary_table_5_pairwise_sharing_before_filter.tsv` |
| 6 | control cell lines and the second study of lineage D | `tables/supplementary_table_6_runs_outside_census.tsv` |

## References

Each reference was opened and the statement it supports was checked against its text or abstract.

1. Corbett TH, Griswold DP, Roberts BJ, Peckham JC, Schabel FM. Tumor induction relationships in development of transplantable cancers of the colon in mice for chemotherapy assays, with a note on carcinogen structure. Cancer Res. 1975;35(9):2434-2439. PMID 1149045.
2. Cellosaurus, entry CVCL_B288 (MC-38). Accessed 21 December 2026.
3. Efremova M, et al. Targeting immune checkpoints potentiates immunoediting and changes the dynamics of tumor evolution. Nat Commun. 2018;9(1):32. doi:10.1038/s41467-017-02424-0.
4. Zhong W, et al. Comparison of the molecular and cellular phenotypes of common mouse syngeneic models with human tumors. BMC Genomics. 2020;21(1):2. doi:10.1186/s12864-019-6344-3.
5. Pan Q, et al. Genomic variants in mouse model induced by azoxymethane and dextran sodium sulfate improperly mimic human colorectal cancer. Sci Rep. 2017;7(1):25. doi:10.1038/s41598-017-00057-3.
6. Matsushita H, et al. Cancer exome analysis reveals a T-cell-dependent mechanism of cancer immunoediting. Nature. 2012;482(7385):400-404. doi:10.1038/nature10755.
7. Schrörs B, et al. MC38 colorectal tumor cell lines from two different sources display substantial differences in transcriptome, mutanome and neoantigen expression. Front Immunol. 2023;14:1102282. doi:10.3389/fimmu.2023.1102282.
8. Capes-Davis A, et al. Check your cultures! A list of cross-contaminated or misidentified cell lines. Int J Cancer. 2010;127(1):1-8. doi:10.1002/ijc.25242.
9. Almeida JL, Hill CR, Cole KD. Mouse cell line authentication. Cytotechnology. 2014;66(1):133-147. doi:10.1007/s10616-013-9545-7.
10. Cellosaurus, entry CVCL_VR90 (MCA-205). Accessed 21 December 2026.
11. Zhu Z, et al. Specific inhibitor to KRAS G12C induces tumor-specific immunity and synergizes with oncolytic virus for enhanced cancer immunotherapy. J Immunother Cancer. 2025;13(7):e010514. doi:10.1136/jitc-2024-010514.
12. Yan H, et al. Discovery of decreased ferroptosis in male colorectal cancer patients with KRAS mutations. Redox Biol. 2023;62:102699. doi:10.1016/j.redox.2023.102699.
13. Hoffman M, Krum D, Wittrup KD. Bivalent target-binding bioPROTACs induce potent degradation of oncogenic SHP2. J Biol Chem. 2024;300(9):107616. doi:10.1016/j.jbc.2024.107616.
14. Asher A, Mulé JJ, Reichert CM, Shiloni E, Rosenberg SA. Studies on the anti-tumor efficacy of systemically administered recombinant tumor necrosis factor against several murine tumors in vivo. J Immunol. 1987;138(3):963-974. PMID 3805720.
15. Puri RK, et al. Expression of high-affinity interleukin 4 receptors on murine sarcoma cells and receptor-mediated cytotoxicity of tumor cells to chimeric protein between interleukin 4 and Pseudomonas exotoxin. Cancer Res. 1991;51(11):3011-3017. PMID 2032239.
16. Yoshizawa H, Chang AE, Shu S. Specific adoptive immunotherapy mediated by tumor-draining lymph node cells sequentially activated with anti-CD3 and IL-2. J Immunol. 1991;147(2):729-737. PMID 1830072.
17. Castle JC, et al. Immunomic, genomic and transcriptomic characterization of CT26 colorectal carcinoma. BMC Genomics. 2014;15:190. doi:10.1186/1471-2164-15-190.
18. Keane TM, et al. Mouse genomic variation and its effect on phenotypes and gene regulation. Nature. 2011;477(7364):289-294. doi:10.1038/nature10413.
19. Claude Conjectures, genome-gazing item 290: Public samples of the mouse cancer line MC38 may derive from at least four unrelated tumors. https://conjectures.claude.com/genome-gazing/290. Read in full on 21 December 2026.
