#!/bin/bash
# Large runs (e.g. whole-genome sequencing): extract row ranges of the .sra file in parallel (vdb-dump -R) and add
# up the kcount counts of the ranges.
# The run is fetched with `prefetch` into the scratch directory; if <scratch>/<run>/<run>.sra is already there,
# prefetch only completes the reference sequences the .sra file depends on.
#
# Usage: count_wgs_parallel.sh <run> <out_dir> [n_parallel]
#   <out_dir>      receives <run>.sites.tsv (site name <TAB> ref count <TAB> alt count; input of
#                  `mc38id.py --sites`), <run>.prefetch.log and an empty <run>.err
#   [n_parallel]   number of vdb-dump | kcount pipelines run at the same time (default 100, the value used for
#                  the paper); the run is cut into 4 x n_parallel row ranges
#
# Environment:
#   MC38_PANEL   panel directory with kmers.txt and kmers.tsv (required)
#   MC38_KCOUNT  kcount executable (default: the one built at the top of this repository, else the bundled binary)
#   MC38_WORK    scratch directory that receives the .sra file (up to 100 GB) and the per-range counts
#                (default: ${TMPDIR:-/tmp}). The run's files there
#                are deleted on success.
#
# Unlike count_local_sra.sh, this script does not record the number of bases read; a failed range is detected
# through the stderr of vdb-dump only.
# Tools that must be on PATH: prefetch and vdb-dump (sra-tools), awk, sort, xargs.
set -uo pipefail
[[ $# -ge 2 ]] || { echo "usage: count_wgs_parallel.sh <run> <out_dir> [n_parallel]" >&2; exit 2; }
here=$(cd "$(dirname "$0")/../.." && pwd)
r=$1; out=$2; NP=${3:-100}; mkdir -p "$out"; out=$(cd "$out" && pwd)
T="${MC38_WORK:-${TMPDIR:-/tmp}}/mc38_count_wgs"; mkdir -p "$T"; T=$(cd "$T" && pwd)
P="${MC38_PANEL:?set MC38_PANEL to the panel directory}"; P=$(cd "$P" && pwd) || exit 1
K="${MC38_KCOUNT:-$here/kcount}"; [[ -x $K ]] || K=$here/bin/kcount-linux-x86_64
cd "$T"
prefetch --max-size 100G -O "$T" $r > "$out/$r.prefetch.log" 2>&1 || { echo "$r FAILED prefetch"; exit 1; }
N=$(vdb-dump --id_range "$T/$r" | sed 's/.*row-count = //; s/,//g'); [[ "$N" =~ ^[0-9]+$ ]] || { echo "$r no row count"; exit 1; }
W=$T/$r.parts; rm -rf "$W"; mkdir -p "$W"; C=$(( (N + 4*NP - 1) / (4*NP) ))
for ((a=1; a<=N; a+=C)); do b=$((a+C-1)); ((b>N)) && b=$N; echo "$a-$b"; done > "$W/ranges"
one() { vdb-dump -R "$1" -f tab -C READ "$T/$r" 2> "$W/$1.err" | "$K" -f lines "$P/kmers.txt" > "$W/$1.k"; [[ -s "$W/$1.err" ]] && echo "$1" >> "$W/FAILED"; :; }
export -f one; export T r K P W
xargs -a "$W/ranges" -P $NP -I{} bash -c 'one {}'
[[ -s $W/FAILED ]] && { echo "$r FAILED in $(wc -l < "$W/FAILED") ranges: $(head -1 "$W"/*.err | grep -v '^$' | head -2 | tr '\n' ' ' | cut -c1-150)"; exit 1; }
cat "$W"/*.k | awk -F'\t' '{c[$1]+=$2} END{for(k in c) print k"\t"c[k]}' > "$T/$r.k"
awk -F'\t' 'NR==FNR{c[$1]=$2; next} {n[$2"\t"$3]+=c[$1]+0} END{for(k in n) print k"\t"n[k]}' "$T/$r.k" "$P/kmers.tsv" \
  | awk -F'\t' '{a[$1]; v[$1,$2]=$3} END{for(s in a) print s"\t"v[s,"ref"]+0"\t"v[s,"alt"]+0}' | sort > "$out/$r.sites.tsv.tmp" && mv "$out/$r.sites.tsv.tmp" "$out/$r.sites.tsv"
: > "$out/$r.err"; rm -rf "$W" "$T/$r" "$T/$r.k"
echo "$r PARALLEL rows=$N ranges=$(( (N+C-1)/C )) $(grep MARC "$out/$r.sites.tsv" | tr '\t' ' ' | tr '\n' ';') $(date +%T)"
