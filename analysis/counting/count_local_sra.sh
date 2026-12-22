#!/bin/bash
# Count the panel k-mers in a run already downloaded with `prefetch` (directory <source_dir>/<run>), with checks:
# it fails if vdb-dump fails or writes anything to stderr, and it keeps the "sequences, bases" line printed by
# kcount in <run>.bases, so that the number of bases read can be compared with the archive's base count.
#
# Usage: count_local_sra.sh <run> <source_dir> <out_dir>
#   <source_dir>  holds <run>/ (as written by `prefetch -O <source_dir> <run>`) and an empty marker file
#                 <run>.ok, created by the caller once the download finished and was verified
#   <out_dir>     receives <run>.sites.tsv (site name <TAB> ref count <TAB> alt count; input of
#                 `mc38id.py --sites`), <run>.bases and <run>.err (stderr of vdb-dump; empty on success)
#
# Environment:
#   MC38_PANEL   panel directory with kmers.txt and kmers.tsv (required)
#   MC38_KCOUNT  kcount executable (default: the one built at the top of this repository, else the bundled binary)
#   MC38_WORK    scratch directory for the temporary k-mer counts (default: ${TMPDIR:-/tmp}); small files
#
# Tools that must be on PATH: vdb-dump (sra-tools), awk, sort.
set -uo pipefail
[[ $# -eq 3 ]] || { echo "usage: count_local_sra.sh <run> <source_dir> <out_dir>" >&2; exit 2; }
here=$(cd "$(dirname "$0")/../.." && pwd)
r=$1; src=$(cd "$2" && pwd) || exit 1; out=$3; mkdir -p "$out"; out=$(cd "$out" && pwd)
T="${MC38_WORK:-${TMPDIR:-/tmp}}/mc38_count_local"; mkdir -p "$T"
P="${MC38_PANEL:?set MC38_PANEL to the panel directory}"; P=$(cd "$P" && pwd) || exit 1
K="${MC38_KCOUNT:-$here/kcount}"; [[ -x $K ]] || K=$here/bin/kcount-linux-x86_64
cd "$src"
[[ -s $out/$r.sites.tsv ]] && { echo "$r already done"; exit 0; }
[[ -e $src/$r.ok ]] || { echo "$r download not complete"; exit 1; }
if ! vdb-dump -f tab -C READ "$src/$r" 2> "$out/$r.err" | "$K" -t 2 -f lines "$P/kmers.txt" > "$T/$r.k" 2> "$out/$r.bases"; then echo "$r FAILED in extraction/counting"; rm -f "$T/$r.k"; exit 1; fi
[[ -s "$out/$r.err" ]] && { echo "$r FAILED vdb-dump: $(tail -1 "$out/$r.err" | cut -c1-100)"; rm -f "$T/$r.k"; exit 1; }
grep -q "^kcount: [1-9][0-9]* sequences" "$out/$r.bases" || { echo "$r FAILED: no sequence read"; rm -f "$T/$r.k"; exit 1; }
awk -F'\t' 'NR==FNR{c[$1]=$2; next} {n[$2"\t"$3]+=c[$1]+0} END{for(k in n) print k"\t"n[k]}' "$T/$r.k" "$P/kmers.tsv" \
  | awk -F'\t' '{a[$1]; v[$1,$2]=$3} END{for(s in a) print s"\t"v[s,"ref"]+0"\t"v[s,"alt"]+0}' | sort > "$out/$r.sites.tsv.tmp" && mv "$out/$r.sites.tsv.tmp" "$out/$r.sites.tsv"
rm -f "$T/$r.k"; echo "$r LOCAL $(cat "$out/$r.bases") $(date +%T)"
