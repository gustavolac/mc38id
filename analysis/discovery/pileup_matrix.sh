#!/bin/bash
# Exploratory: allele-depth matrix over the coding universe for a list of BAM files.
# One row per position with a non-reference allele in at least one BAM:
#   chrom <TAB> pos <TAB> ref <TAB> alt[,alt...] <TAB> AD of BAM 1 <TAB> AD of BAM 2 ...
# (AD = comma-separated read counts: reference allele first, then each alternate allele).
#
# Usage: pileup_matrix.sh <bams.txt> <out_dir> [jobs] [max_depth]
#   <bams.txt>   one BAM path per line (coordinate-sorted, indexed); column order of the matrix
#   <out_dir>    receives matrix.tsv, columns.txt (sample name of each AD column), mgp.pos
#                (matrix positions that are Mouse Genomes Project sites), bams.txt (copy of the list)
#                and matrix.done (one-line summary)
#   [jobs]       number of bcftools processes run in parallel (default 8). The BED file is cut into
#                this many contiguous chunks of whole lines; chunk outputs are concatenated in order.
#   [max_depth]  bcftools mpileup -d, maximum reads per BAM at a position (default 2000)
#
# Environment:
#   MC38_REF        reference FASTA with .fai index (required; the paper used GRCm39 primary assembly)
#   MC38_CDS_BED    BED file of the coding universe (required). It must be sorted, with each chromosome
#                   contiguous and no overlapping intervals; otherwise positions at chunk borders would
#                   be reported twice.
#   MC38_MGP_SITES  bgzip/gzip BED of Mouse Genomes Project variant sites of any strain
#                   (chrom, start0, end1); optional. Without it mgp.pos is not written and has to be
#                   provided by other means before private_mutations.py / b_mca205_vaf.py are run.
#
# Tools that must be on PATH: bcftools, awk, split, xargs (GNU coreutils/findutils), zcat.
#
# Differences from the run made for the paper (the bcftools options -a FORMAT/AD -q 20 -Q 20 -B -I are
# the same):
#   * The original run was parallelised by chromosome (30 processes), not by BED chunks.
#   * The original run used -d 100000. With that value pileup did not finish at the end of chr1; the
#     remainder of chr1 was computed with -d 2000 in 120 chunks, and one 0.4 Mb window,
#     chr1:170,879,380-171,290,659 (0.074 % of the coding universe; 2 sites of the B/MCA205 sets), was
#     excluded from the matrix because pileup did not complete there even with -d 2000.
#     The matrix of the paper therefore mixes -d 100000 (everything except the end of chr1) and
#     -d 2000 (chr1 after the excluded window; those rows were appended at the end of the matrix
#     file, which does not affect the downstream scripts). This script uses one value throughout
#     (default 2000) and does not exclude the window; to reproduce the exclusion, remove that interval
#     from the BED file before running.
set -uo pipefail
[[ $# -ge 2 ]] || { echo "usage: pileup_matrix.sh <bams.txt> <out_dir> [jobs] [max_depth]" >&2; exit 2; }
bams=$1; D=$2; JOBS=${3:-8}; MAXD=${4:-2000}
REF="${MC38_REF:?set MC38_REF to the reference FASTA}"
U="${MC38_CDS_BED:?set MC38_CDS_BED to the BED file of the coding universe}"
MGP="${MC38_MGP_SITES:-}"
[[ -s $bams ]] || { echo "FAILED: empty or missing BAM list $bams" >&2; exit 1; }
abspath() { echo "$(cd "$(dirname "$1")" && pwd)/$(basename "$1")"; }
REF=$(abspath "$REF"); U=$(abspath "$U"); [[ -n $MGP ]] && MGP=$(abspath "$MGP")
[[ -s $U ]] || { echo "FAILED: empty or missing BED $U" >&2; exit 1; }
# BAM paths in the list are used as written: give absolute paths (duplicated lines are dropped)
mkdir -p "$D"; awk '!v[$0]++' "$bams" > "$D/bams.txt.tmp" && mv "$D/bams.txt.tmp" "$D/bams.txt"
cd "$D"
# contiguous chunks of the BED in parallel (one mpileup per chunk), joined in order
rm -rf chunks; mkdir chunks; split -n l/$JOBS -d -a 4 "$U" chunks/u.; find chunks -type f -size 0 -delete
gen() { set -uo pipefail; bcftools mpileup -f "$REF" -R "$1" -b bams.txt -a FORMAT/AD -q 20 -Q 20 -B -I -d "$MAXD" -Ou 2> "$1.err" \
  | bcftools view -i 'ALT!="<*>"' -Ou | bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%AD]\n' > "$1.tsv" || echo "FAILED chunk $1"; }
export -f gen; export REF MAXD
ls chunks/u.???? | xargs -P "$JOBS" -I{} bash -c 'gen {}' > chunks.log 2>&1
grep -q FAILED chunks.log && { echo "FAILED: $(grep -c FAILED chunks.log) chunks (see $D/chunks.log and $D/chunks/*.err)" >&2; exit 1; }
for f in $(ls chunks/u.???? | sort); do cat "$f.tsv"; done > matrix.tsv
rm -rf chunks chunks.log
bcftools mpileup -f "$REF" -r chr19:3000000-3000001 -b bams.txt -Ou 2>/dev/null | bcftools query -l > columns.txt
if [[ -n $MGP ]]; then
  awk 'NR==FNR{k[$1":"$2]=1;next} ($1":"$3) in k {print $1"\t"$3}' matrix.tsv <(zcat "$MGP") | sort -u > mgp.pos
  nmgp=$(wc -l < mgp.pos)
else
  nmgp="not computed (MC38_MGP_SITES not set)"
fi
echo "matrix: $(wc -l < matrix.tsv) positions; columns: $(tr '\n' ' ' < columns.txt); in MGP: $nmgp  $(date +%T)" | tee matrix.done
