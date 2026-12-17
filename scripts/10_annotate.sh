#!/usr/bin/env bash
# Annotation and acceptance check of the final set, one blastn for every record.
set -euo pipefail
if [[ "${1:-}" == '--help' || "${1:-}" == '-h' ]]; then
  printf '%s\n' 'Usage: VIROME_WORKDIR=/analysis VIROME_NT_DB=/db/nt_viruses VIROME_ANNOTATION_FASTA=final.fasta bash scripts/10_annotate.sh' \
    'Name the final FASTA explicitly. Requires BLAST+ and its taxonomy database.' \
    'Output defaults to WORKDIR/05_final; override with VIROME_ANNOTATION_OUTDIR.' \
    'Writes 12-column taxonomy hits, the 10-column derivative and a checked all-versus-all result.'
  exit 0
fi
source "$(dirname -- "${BASH_SOURCE[0]}")/workflow_paths.sh"
virome_init
[[ -n "${VIROME_NT_DB:-}" ]] || virome_fail 'Set VIROME_NT_DB to the BLAST viral nucleotide database prefix.'
[[ -n "${VIROME_ANNOTATION_FASTA:-}" ]] || virome_fail 'Set VIROME_ANNOTATION_FASTA to the sequence set to annotate; see docs/REPRODUCTION.md.'
NT=$VIROME_NT_DB
F=$VIROME_ANNOTATION_FASTA
O=${VIROME_ANNOTATION_OUTDIR:-$W/05_final}
virome_require_files "$F"
virome_require_tools blastn makeblastdb blastdbcmd cut
mkdir -p "$O" "$W/logs"
blastdbcmd -db "$NT" -info > "$O/nucleotide_database_info.txt"

# best hits per sequence against the viral nucleotide database
blastn -query "$F" -db "$NT" -num_threads 8 -max_target_seqs 20 \
  -outfmt '6 qseqid qlen saccver sscinames staxids stitle pident length qcovs evalue bitscore slen' \
  > "$O/final_vs_nt_viruses_tax.tsv" 2> "$W/logs/08_blastn_nt.err"
# Ten-column view for consumers that do not read taxonomy.
cut -f1-3,6-12 "$O/final_vs_nt_viruses_tax.tsv" > "$O/final_vs_nt_viruses.tsv"

# Operational 85/95 acceptance check, using the same directional qcovs / HSP
# identity calculation as grouping. This is not a whole-overlap ANI estimate.
makeblastdb -in "$F" -dbtype nucl -parse_seqids -out "$O/final_set" > "$O/makeblastdb.log" 2>&1
blastn -query "$F" -db "$O/final_set" -task blastn -word_size 7 -dust no \
  -evalue 1e-10 -num_threads 8 \
  -outfmt '6 qseqid sseqid pident qlen slen length qstart qend sstart send bitscore qcovs' \
  > "$O/all_vs_all_final.tsv" 2>> "$W/logs/08_blastn_nt.err"
"$PY" -I "$SCRIPT_DIR/check_final_dereplication.py" "$F" "$O/all_vs_all_final.tsv" \
  --report "$O/final_dereplication_violations.tsv"
echo annotate_complete
