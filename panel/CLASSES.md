# Panel classes

`sites.tsv` columns: chromosome, position (GRCm39, 1-based), reference base, alternate base, site name, class.

| Class | Sites | What it is | Reported by mc38id as |
|---|---|---|---|
| `A` | 3,440 | Somatic mutations of MC38 lineage A. Names starting `T:` are the trunk shared by the Kerafast and Leiden stocks; `x:K1L0M0` are private to the Kerafast stock, `x:K0L1M0` to the Leiden stock (K, L, M = three reference stocks; 1 = present). | MC38-A (trunk), A branch |
| `BM` | 502 | Mutations shared by MC38 lineage B and by public MCA205 cultures. | B/MCA205 shared set |
| `Bp` | 280 | Mutations of lineage B absent from MCA205 cultures. | MC38-B |
| `Mp` | 605 | Mutations of MCA205 cultures absent from lineage B. | MCA205 |
| `B1` | 551 | Further mutations of one lineage-B reference sample (not used for the call). | – |
| `C` | 95 | Somatic mutations of MC38 lineage C. | MC38-C |
| `Q` | 1,103 | Somatic mutations of MC38 lineage D. | MC38-D |
| `X650` | 95 | Mutation set seen in a single study (PRJNA1226250). | unconfirmed-E |
| `X910` | 111 | Mutation set first seen in study PRJNA1534888 and carried by 4T1 data of six studies. | 4T1 |
| `CT26` | 741 | Mutations shared by two CT26 samples from independent studies. | CT26 |
| `X092`, `X844` | 170 each | Sample-specific sets kept as controls (a CT26 sample; a host-tissue sample). | – |
| `line_<NAME>` | up to 600 each | Published private mutations of other mouse lines (B16F10, EL4, ID8, LL2, MCA205, PAN02, TC1, TRAMPC2). | the line's name |
| `func` | 49 | Driver and functional sites: Ptpn11 G503V, Kras codons 12/13 (and the CT26 haplotype G12D+V8M), published neoantigens. | driver columns |
| `strain` | 1,829 | Inherited variants that distinguish mouse strains (Mouse Genomes Project); genotypes in `strains.tsv`. | strain |

`kmers.tsv` columns: 31-mer, site name, allele (`ref` or `alt`). Expression probes are named `e:<Gene>:<n>`
(allele `ref`) and are not in `sites.tsv`.

Lineage names A to D are provisional. Sets `C` and `X910` are small and were derived from RNA data only.
