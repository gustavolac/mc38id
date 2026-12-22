#!/bin/bash
# Exploratory: align one RNA-seq run with STAR (two-pass mode) starting from a local .sra file
# (as downloaded by `prefetch`).
#
# Usage: align_rna.sh <run> <run.sra> <out_dir>
#   <run>      run accession; used as read group / sample name and as output prefix
#   <run.sra>  local .sra file of that run
#   <out_dir>  receives <run>.bam, <run>.bam.bai and <run>.Log.final.out
#
# Environment:
#   MC38_STAR_INDEX  STAR genome directory (required). The paper used GRCm39 primary assembly with
#                    GENCODE vM36 annotation, built with --sjdbOverhang 100.
#   MC38_WORK        scratch directory for FASTQ and STAR temporary files (default: ${TMPDIR:-/tmp});
#                    needs room for the uncompressed FASTQ of one run.
#
# Tools that must be on PATH: fasterq-dump (sra-tools), STAR, samtools.
# Thread counts (16 for fasterq-dump, 24 for STAR, 8 for samtools index) and the 30 GB BAM sorting
# limit are the values used for the paper; lower them on a smaller machine.
set -uo pipefail
[[ $# -eq 3 ]] || { echo "usage: align_rna.sh <run> <run.sra> <out_dir>" >&2; exit 2; }
r=$1; sra=$2; out=$3
IDX="${MC38_STAR_INDEX:?set MC38_STAR_INDEX to the STAR genome directory}"
T="${MC38_WORK:-${TMPDIR:-/tmp}}/aln_tmp/$r"
[[ -s $out/$r.bam.bai ]] && { echo "$r already done"; exit 0; }
[[ -s $sra ]] || { echo "$r FAILED no local .sra"; exit 1; }
sra=$(cd "$(dirname "$sra")" && pwd)/$(basename "$sra")
mkdir -p "$out"; out=$(cd "$out" && pwd)
rm -rf "$T"; mkdir -p "$T"; cd "$T"
fasterq-dump --split-3 -e 16 -O . -t . "$sra" > fq.log 2>&1 || { echo "$r FAILED fasterq-dump"; exit 1; }
# fasterq-dump names its output after the input file; the file is expected to be called <run>.sra
if [[ -s ${r}_1.fastq && -s ${r}_2.fastq ]]; then IN="${r}_1.fastq ${r}_2.fastq"; else IN="$r.fastq"; fi
STAR --runThreadN 24 --genomeDir "$IDX" --readFilesIn $IN --twopassMode Basic \
  --outSAMtype BAM SortedByCoordinate --limitBAMsortRAM 30000000000 --outSAMattrRGline ID:$r SM:$r PL:ILLUMINA --outFileNamePrefix ./ > star.out 2>&1 || { echo "$r FAILED STAR"; exit 1; }
mv Aligned.sortedByCoord.out.bam "$out/$r.bam" && samtools index -@ 8 "$out/$r.bam" && cp Log.final.out "$out/$r.Log.final.out"
cd /; rm -rf "$T"; echo "$r DONE $(grep 'Uniquely mapped reads %' "$out/$r.Log.final.out" | tr -s ' \t' ' ') $(date +%T)"
