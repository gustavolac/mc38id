#!/bin/bash
# Classify one public sequencing run from its accession.
#   reproduce/classify_sra_run.sh ERR3331244 [threads]
# Needs: curl, gzip, python3 and kcount (built with `make`, or the bundled bin/kcount-linux-x86_64).
# The FASTQ files are downloaded from the European Nucleotide Archive into a temporary directory, checked
# (gzip integrity, then number of bases read against the number the archive reports) and deleted afterwards.
# A mismatch in the number of bases stops the script: a cut or corrupted download must not be classified.
# With SRA Toolkit installed you can instead use
#   prefetch RUN && vdb-dump -f tab -C READ RUN | kcount -f lines panel/kmers.txt > RUN.counts.tsv
set -euo pipefail
run=$1; thr=${2:-4}; here=$(cd "$(dirname "$0")/.." && pwd)
kc=$here/kcount; [ -x "$kc" ] || kc=$here/bin/kcount-linux-x86_64
tmp=$(mktemp -d "${TMPDIR:-/tmp}/mc38id.XXXXXX"); trap 'rm -rf "$tmp"' EXIT
meta=$(curl -sS "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=$run&result=read_run&fields=fastq_ftp,base_count" | awk -F'\t' 'NR==2')
urls=$(echo "$meta" | cut -f2 | tr ';' ' '); expected=$(echo "$meta" | cut -f3)
[ -n "$urls" ] || { echo "no FASTQ listed for $run at ENA" >&2; exit 1; }
files=()
for u in $urls; do
  f=$tmp/$(basename "$u"); ok=0
  for try in 1 2 3 4 5 6; do
    if curl -sS --fail -o "$f" "https://$u" && gzip -t "$f" 2>/dev/null; then ok=1; break; fi
    echo "download of $(basename "$u") failed or is corrupted (try $try); retrying" >&2; sleep 5
  done
  [ $ok = 1 ] || { echo "could not download $u intact" >&2; exit 1; }
  files+=("$f")
done
gzip -dc "${files[@]}" | "$kc" -t "$thr" -f fastq "$here/panel/kmers.txt" > "$run.counts.tsv" 2> "$tmp/stats"
cat "$tmp/stats" >&2
got=$(sed -n 's/^kcount: .* sequences, \([0-9]*\) bases$/\1/p' "$tmp/stats")
if [ -n "$expected" ] && [ "$got" != "$expected" ]; then echo "bases read ($got) differ from the archive's count ($expected): not classifying" >&2; exit 1; fi
echo "bases read: $got (archive: ${expected:-unknown})" >&2
python3 "$here/mc38id.py" --panel "$here/panel" --long "$run.counts.tsv"
