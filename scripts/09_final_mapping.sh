#!/usr/bin/env bash
# Stage 09: the single competitive mapping of the filtered read pairs against
# the 41 final sequences. Every coverage, pairing and read-count value in
# data/results/final_metrics.tsv comes from this one mapping.
set -euo pipefail
if [[ "${1:-}" == '--help' || "${1:-}" == '-h' ]]; then
  printf '%s\n' \
    'Usage: VIROME_WORKDIR=/analysis VIROME_R1=R1.clean.fastq.gz VIROME_R2=R2.clean.fastq.gz \' \
    '       bash scripts/09_final_mapping.sh' \
    'Reference defaults to data/results/deposited_sequences.fasta; override with' \
    'VIROME_FINAL_FASTA.' \
    'Output: $VIROME_WORKDIR/09_final_mapping' \
    'Requires Bowtie2 2.5.5 and SAMtools 1.23.1.'
  exit 0
fi
source "$(dirname -- "${BASH_SOURCE[0]}")/workflow_paths.sh"
virome_init
virome_reads
virome_require_tools bowtie2-build bowtie2 samtools

THREADS=${VIROME_THREADS:-12}
REF=${VIROME_FINAL_FASTA:-$SCRIPT_DIR/../data/results/deposited_sequences.fasta}
virome_require_files "$REF"
O=$W/09_final_mapping
mkdir -p "$O" "$W/logs"

bowtie2-build --threads 8 "$REF" "$O/final41" > "$W/logs/03_bowtie2_build.log" 2>&1

# Competitive: all 41 sequences in one index, so each read pair is placed once.
bowtie2 --very-sensitive --no-unal --threads "$THREADS" \
    -x "$O/final41" -1 "$R1" -2 "$R2" 2> "$W/logs/03_bowtie2.err" |
  samtools view -@ 4 -b - |
  samtools sort -@ 4 -m 2G -o "$O/final.sorted.bam" -
samtools index "$O/final.sorted.bam"

# MAPQ >= 20 primary alignments only: -F 2308 drops unmapped, secondary and
# supplementary records.
samtools view -@ 4 -b -q 20 -F 2308 "$O/final.sorted.bam" -o "$O/final.mapq20.primary.bam"
samtools index "$O/final.mapq20.primary.bam"

# -aa keeps zero-coverage positions, which the mean depth includes.
samtools depth -aa "$O/final.mapq20.primary.bam" > "$O/final.mapq20.depth.tsv"
samtools idxstats "$O/final.mapq20.primary.bam" > "$O/final.mapq20.idxstats.tsv"
samtools flagstat "$O/final.mapq20.primary.bam" > "$O/final.mapq20.flagstat.txt"

# Per-reference totals and properly paired counts, for the pairing percentage.
printf 'reference\tprimary_mapq20_reads\tproperly_paired_reads\n' \
  > "$O/final.mapq20.proper_pairs.tsv"
while IFS= read -r ref; do
  [[ "$ref" == '*' ]] && continue
  printf '%s\t%s\t%s\n' "$ref" \
    "$(samtools view -@ 2 -c "$O/final.mapq20.primary.bam" "$ref")" \
    "$(samtools view -@ 2 -c -f 2 "$O/final.mapq20.primary.bam" "$ref")" \
    >> "$O/final.mapq20.proper_pairs.tsv"
done < <(cut -f1 "$O/final.mapq20.idxstats.tsv")

"$PY" -I "$SCRIPT_DIR/final_metrics.py" --mapping-dir "$O" \
  --output "$O/final_metrics.tsv" --check
echo final_mapping_complete
