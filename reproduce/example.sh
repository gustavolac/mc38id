#!/bin/bash
# End-to-end example: a public RNA-seq run labelled MC38 (ERR3331244, study PRJEB32653; about 1 GB to download).
# Expected: verdict MC38-A (A branch: Leiden-like); MC38-A 68/74 sites detected; Ptpn11_G503V 18/32 reads;
# MC38-B, -C and -D at noise level; strain C57BL/6; "bases read: 1511608390 (archive: 1511608390)".
set -euo pipefail
"$(dirname "$0")/classify_sra_run.sh" ERR3331244 "${1:-4}"
