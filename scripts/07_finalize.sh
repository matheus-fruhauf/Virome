#!/usr/bin/env bash
# Stage 07: terminal correction and the inclusion criterion, applied
# identically to every sequence.
#
#   1. the amplification tag is removed from both termini;
#   2. termini below 5x per-base depth (MIN_DEPTH in terminal_trim.py) are
#      removed, under a single threshold for every sequence;
#   3. all read pairs are mapped competitively against the dereplicated set,
#      keeping primary alignments at MAPQ >= 20;
#   4. sequences below 10x mean depth are removed and step 3 is repeated until
#      every retained sequence passes.
set -euo pipefail
if [[ "${1:-}" == '--help' || "${1:-}" == '-h' ]]; then
  printf '%s\n' 'Usage: VIROME_WORKDIR=/analysis VIROME_R1=R1.fastq.gz VIROME_R2=R2.fastq.gz bash scripts/07_finalize.sh' \
    'Terminal trimming and the iterative competitive-mapping depth filter.' \
    'Requires 04_polish/consensus_polished.fasta and final.mapq20.depth.tsv.'
  exit 0
fi
source "$(dirname -- "${BASH_SOURCE[0]}")/workflow_paths.sh"
virome_init
virome_reads
virome_require_tools bowtie2-build bowtie2 samtools awk
virome_require_files "$W/04_polish/consensus_polished.fasta" "$W/04_polish/final.mapq20.depth.tsv"
MIN_MEAN_DEPTH=10

mkdir -p "$W/05_final" "$W/logs"

"$PY" -I "$SCRIPT_DIR/terminal_trim.py" \
  "$W/04_polish/consensus_polished.fasta" \
  "$W/04_polish/final.mapq20.depth.tsv" \
  "$W/05_final/trimmed.fasta" \
  "$W/05_final/terminal_correction_decisions.tsv" \
  > "$W/logs/05_terminal_trim.log" 2>&1

cp "$W/05_final/trimmed.fasta" "$W/05_final/iter00.fasta"

for it in 01 02 03 04 05; do
  prev=$(printf '%s/05_final/iter%02d.fasta' "$W" $((10#$it - 1)))
  RUN="$W/06_remap/iter$it"
  mkdir -p "$RUN"
  bowtie2-build --threads 8 "$prev" "$RUN/idx" > "$RUN/build.out" 2> "$RUN/build.err"
  bowtie2 --very-sensitive --no-unal --threads 12 -x "$RUN/idx" -1 "$R1" -2 "$R2" \
    2> "$RUN/mapping.stderr.log" |
    samtools view -@ 4 -b - |
    samtools sort -@ 4 -m 2G -o "$RUN/all.sorted.bam" -
  samtools index "$RUN/all.sorted.bam"
  samtools view -@ 4 -b -q 20 -F 2308 "$RUN/all.sorted.bam" -o "$RUN/mapq20.primary.bam"
  samtools index "$RUN/mapq20.primary.bam"
  samtools depth -aa "$RUN/mapq20.primary.bam" > "$RUN/mapq20.depth.tsv"
  samtools flagstat "$RUN/all.sorted.bam" > "$RUN/flagstat.txt"
  samtools view -@ 4 -q 20 -F 2308 "$RUN/all.sorted.bam" \
    | awk '{n[$3]++; if (int($2 / 2) % 2) p[$3]++} END {for (r in n) printf "%s\t%d\t%d\n", r, n[r], p[r]}' \
    > "$RUN/proper_pairs_by_ref.tsv"

  keep=$("$PY" -I "$SCRIPT_DIR/metrics.py" "$prev" "$RUN" "$MIN_MEAN_DEPTH" \
         "$RUN/metrics.tsv" "$RUN/keep.txt")
  echo "iter$it: $keep"
  n_in=$(grep -c '^>' "$prev")
  n_keep=$(wc -l < "$RUN/keep.txt")
  (( n_keep > 0 )) || virome_fail 'No sequence met the mean-depth threshold; no final set written.'
  if [ "$n_in" -eq "$n_keep" ]; then
    cp "$prev" "$W/05_final/final_set.fasta"
    cp "$RUN/metrics.tsv" "$W/05_final/final_metrics.tsv"
    mkdir -p "$W/06_remap/final"
    cp "$RUN"/* "$W/06_remap/final/"
    echo "converged at iter$it with $n_keep sequences"
    exit 0
  fi
  "$PY" -I - "$prev" "$RUN/keep.txt" "$W/05_final/iter$it.fasta" <<'PYEOF'
import sys
src, keep, out = sys.argv[1:4]
want = {l.strip() for l in open(keep) if l.strip()}
w = False
with open(out, 'w') as fh:
    for line in open(src):
        if line.startswith('>'):
            w = line[1:].split()[0] in want
        if w:
            fh.write(line)
PYEOF
done
echo "did not converge in 5 iterations" >&2
exit 1
