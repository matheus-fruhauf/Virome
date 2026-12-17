#!/usr/bin/env bash
# Stage 00: filtering of the raw reads of BioProject PRJNA1507280 (SRR39998430).
# Command and parameters as recorded in 02_qc/clean/fastp_clean.json
# (fastp 1.3.5, 2026-07-26).
set -euo pipefail
if [[ "${1:-}" == '--help' || "${1:-}" == '-h' ]]; then
  printf '%s\n' \
    'Usage: VIROME_WORKDIR=/analysis VIROME_RAW_R1=SRR39998430_1.fastq.gz VIROME_RAW_R2=SRR39998430_2.fastq.gz bash scripts/00_reads.sh' \
    'Output: $VIROME_WORKDIR/00_reads/R1.clean.fastq.gz and R2.clean.fastq.gz' \
    'Requires fastp 1.3.5. Another version can change the filtered reads and' \
    'therefore the assemblies; the version is checked and reported on stderr.'
  exit 0
fi
source "$(dirname -- "${BASH_SOURCE[0]}")/workflow_paths.sh"
virome_init
[[ -n "${VIROME_RAW_R1:-}" ]] || virome_fail 'Set VIROME_RAW_R1 to the raw first-read FASTQ from the SRA.'
[[ -n "${VIROME_RAW_R2:-}" ]] || virome_fail 'Set VIROME_RAW_R2 to the raw second-read FASTQ from the SRA.'
virome_require_files "$VIROME_RAW_R1" "$VIROME_RAW_R2"
virome_require_tools fastp

O=$W/00_reads
mkdir -p "$O" "$W/logs"

FASTP_VERSION=$(fastp --version 2>&1 | head -1)
printf '%s\n' "$FASTP_VERSION" > "$O/fastp_version.txt"
case "$FASTP_VERSION" in
  *1.3.5*) : ;;
  *) printf 'NOTE: the analysis used fastp 1.3.5; this environment provides: %s\n' "$FASTP_VERSION" >&2 ;;
esac

fastp \
  --in1 "$VIROME_RAW_R1" --in2 "$VIROME_RAW_R2" \
  --out1 "$O/R1.clean.fastq.gz" --out2 "$O/R2.clean.fastq.gz" \
  --unpaired1 "$O/R1.unpaired.fastq.gz" --unpaired2 "$O/R2.unpaired.fastq.gz" \
  --failed_out "$O/failed.fastq.gz" \
  --detect_adapter_for_pe \
  --trim_poly_g --poly_g_min_len 10 \
  --cut_tail --cut_tail_window_size 4 --cut_tail_mean_quality 20 \
  --qualified_quality_phred 20 --unqualified_percent_limit 40 \
  --n_base_limit 5 --length_required 50 \
  --correction \
  --thread 16 \
  --html "$O/fastp_clean.html" --json "$O/fastp_clean.json" \
  2> "$W/logs/00_fastp.err"

# Filtering retains 5,416,552 of the 7,273,091 raw pairs. A different count
# means that the input reads or the fastp version differ, and the assemblies
# will not yield the catalogue contigs.
PAIRS=$("$PY" -I -c '
import json,sys
d=json.load(open(sys.argv[1]))
print(d["summary"]["after_filtering"]["total_reads"]//2)
' "$O/fastp_clean.json")
printf 'retained_pairs\t%s\nexpected_pairs\t5416552\n' "$PAIRS" > "$O/read_pairs.tsv"
if [[ "$PAIRS" != 5416552 ]]; then
  printf 'NOTE: %s pairs retained; the analysis retained 5416552.\n' "$PAIRS" >&2
fi
echo reads_complete
