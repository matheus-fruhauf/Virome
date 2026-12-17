#!/usr/bin/env bash
# Stage 01: the two assemblies that produced the catalogue contigs.
#   a) BayesHammer error correction of the filtered reads
#   b) standard DNA assembly, SPAdes --only-assembler on the corrected reads
#   c) RNA assembly, rnaviralSPAdes on the filtered reads
# Commands as recorded in spades.log of each run (SPAdes 4.3.0).
# A metaSPAdes assembly produces a different contig set.
set -euo pipefail
if [[ "${1:-}" == '--help' || "${1:-}" == '-h' ]]; then
  printf '%s\n' \
    'Usage: VIROME_WORKDIR=/analysis VIROME_R1=.../R1.clean.fastq.gz VIROME_R2=.../R2.clean.fastq.gz bash scripts/01_assembly.sh' \
    'Outputs: $VIROME_WORKDIR/01_assembly/{error_correction,dna_primary,rna_viral}' \
    'Requires SPAdes 4.3.0 (spades.py, metaviralspades.py, rnaviralspades.py).' \
    'VIROME_THREADS and VIROME_MEM_GB set resources only, not the result.'
  exit 0
fi
source "$(dirname -- "${BASH_SOURCE[0]}")/workflow_paths.sh"
virome_init
virome_reads
virome_require_tools spades.py metaviralspades.py rnaviralspades.py

THREADS=${VIROME_THREADS:-20}
MEM=${VIROME_MEM_GB:-31}
O=$W/01_assembly
mkdir -p "$O" "$W/logs"

SPADES_VERSION=$(spades.py --version 2>&1 | head -1)
printf '%s\n' "$SPADES_VERSION" > "$O/spades_version.txt"
case "$SPADES_VERSION" in
  *4.3.0*) : ;;
  *) printf 'NOTE: the analysis used SPAdes 4.3.0; this environment provides: %s\n' "$SPADES_VERSION" >&2 ;;
esac

# (a) BayesHammer error correction, invoked through metaviralspades.py.
if [[ ! -f "$O/error_correction/corrected/corrected.yaml" ]]; then
  metaviralspades.py --only-error-correction \
    -1 "$R1" -2 "$R2" \
    -o "$O/error_correction" \
    -t "$THREADS" -m "$MEM" \
    > "$W/logs/01a_bayeshammer.log" 2>&1
fi
CORRECTED=$O/error_correction/corrected/corrected.yaml
virome_require_files "$CORRECTED"

# (b) Standard DNA assembly, minimum coverage 5. Source of the 60 catalogue
# contigs with strategy DNA_primary_SPAdes_cov5.
if [[ ! -f "$O/dna_primary/contigs.fasta" ]]; then
  spades.py --only-assembler \
    --dataset "$CORRECTED" \
    -k 21,33,55,77,99,127 \
    --cov-cutoff 5 \
    -t "$THREADS" -m "$MEM" \
    --checkpoints last \
    -o "$O/dna_primary" \
    > "$W/logs/01b_dna_primary.log" 2>&1
fi

# (c) RNA assembly. Source of the 28 catalogue contigs with strategy
# RNA_oriented_rnaviralSPAdes. Runs on the filtered reads, not the corrected ones.
if [[ ! -f "$O/rna_viral/contigs.fasta" ]]; then
  rnaviralspades.py \
    -1 "$R1" -2 "$R2" \
    -o "$O/rna_viral" \
    -t "$THREADS" -m "$MEM" \
    --checkpoints last \
    > "$W/logs/01c_rna_viral.log" 2>&1
fi

virome_require_files "$O/dna_primary/contigs.fasta" "$O/rna_viral/contigs.fasta"

# Reproduction check: every catalogue contig must be present, under the same
# SPAdes identifier, in the assembly of its strategy, and every selected
# sequence must be identical base by base.
"$PY" -I "$SCRIPT_DIR/01_check_assembly_contigs.py" \
  --catalogue "$SCRIPT_DIR/../data/checkpoint/contig_catalogue.tsv" \
  --dna "$O/dna_primary/contigs.fasta" \
  --rna "$O/rna_viral/contigs.fasta" \
  --report "$O/catalogue_contig_check.tsv"
echo assembly_complete
