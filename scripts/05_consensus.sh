#!/usr/bin/env bash
# Stage 05: MAFFT --auto per component, then a majority-base consensus.
set -euo pipefail
if [[ "${1:-}" == '--help' || "${1:-}" == '-h' ]]; then
  printf '%s\n' 'Usage: VIROME_WORKDIR=/analysis bash scripts/05_consensus.sh' \
    'Requires 01_grouping/consensus_inputs/*.fasta and selection_preconsensus.tsv.' \
    'Tools: MAFFT and Python on PATH; optional VIROME_BIN and VIROME_PYTHON.'
  exit 0
fi
source "$(dirname -- "${BASH_SOURCE[0]}")/workflow_paths.sh"
virome_init
virome_require_tools mafft
virome_require_files "$W/01_grouping/selection_preconsensus.tsv"
shopt -s nullglob
inputs=("$W"/01_grouping/consensus_inputs/*.fasta)
(( ${#inputs[@]} > 0 )) || virome_fail "No consensus input FASTAs in $W/01_grouping/consensus_inputs"
mkdir -p "$W/02_alignments" "$W/03_consensus" "$W/logs/mafft"
for f in "${inputs[@]}"; do
  b=$(basename "$f" .fasta)
  n=$(grep -c '^>' "$f")
  if [ "$n" -eq 1 ]; then
    cp "$f" "$W/02_alignments/$b.aligned.fasta"
  else
    mafft --auto "$f" > "$W/02_alignments/$b.aligned.fasta" 2> "$W/logs/mafft/$b.log"
  fi
done
"$PY" -I "$SCRIPT_DIR/build_alignment_consensus.py" \
  "$W/02_alignments" "$W/01_grouping/selection_preconsensus.tsv" \
  "$W/03_consensus/initial_consensus.fasta" "$W/03_consensus/consensus_construction_summary.tsv"
