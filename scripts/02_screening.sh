#!/usr/bin/env bash
# Stage 02: viral screening of the assembled contigs, which produces the
# candidates that form the 88-contig catalogue.
#
# The two branches were run independently, each with its own parameters:
#
#   DNA branch  standard-assembly contigs >= 500 nt
#               blastn -task megablast against nt_viruses, -evalue 1e-10, -max_hsps 5
#   RNA branch  rnaviralSPAdes contigs >= 500 nt, dereplicated
#               blastn -task megablast against nt_viruses, -evalue 1e-5, -max_hsps 10
#               diamond blastx against RefSeq viral proteins, --sensitive --evalue 1e-5
#
# Databases, which must be supplied:
#   nt_viruses                  BLAST DB v5, "Viruses nt", 2026-07-06,
#                               12,140,557 sequences, 256,124,447,109 bases
#   refseq_viral_proteins.dmnd  RefSeq viral protein, 2026-05-19
# Another database build changes the best hits and the candidate list.
set -euo pipefail
if [[ "${1:-}" == '--help' || "${1:-}" == '-h' ]]; then
  printf '%s\n' \
    'Usage: VIROME_WORKDIR=/analysis VIROME_NT_DB=/db/nt_viruses/nt_viruses \' \
    '     VIROME_DIAMOND_DB=/db/refseq_viral_proteins.dmnd bash scripts/02_screening.sh' \
    'Input: $VIROME_WORKDIR/01_assembly, produced by scripts/01_assembly.sh' \
    'Output: $VIROME_WORKDIR/02_screening' \
    'Requires blastn 2.17.0+, diamond 2.2.2 and seqkit 2.13.0.'
  exit 0
fi
source "$(dirname -- "${BASH_SOURCE[0]}")/workflow_paths.sh"
virome_init
[[ -n "${VIROME_NT_DB:-}" ]] || virome_fail \
  'Set VIROME_NT_DB to the BLAST viral nucleotide database prefix.'
[[ -n "${VIROME_DIAMOND_DB:-}" ]] || virome_fail \
  'Set VIROME_DIAMOND_DB to the RefSeq viral protein .dmnd file.'
virome_require_files "$VIROME_DIAMOND_DB"
virome_require_tools blastn blastdbcmd diamond seqkit

THREADS=${VIROME_THREADS:-20}
A=$W/01_assembly
O=$W/02_screening
virome_require_files "$A/dna_primary/contigs.fasta" "$A/rna_viral/contigs.fasta"
mkdir -p "$O" "$W/logs"

# Database provenance, recorded with the run.
blastdbcmd -db "$VIROME_NT_DB" -info > "$O/nt_viruses_info.txt"
diamond --version > "$O/diamond_version.txt" 2>&1
blastn -version > "$O/blastn_version.txt" 2>&1
seqkit version > "$O/seqkit_version.txt" 2>&1

# ---- DNA branch ----
# A minimum length of 500 nt leaves 9,298 contigs of the standard assembly.
seqkit seq --min-len 500 "$A/dna_primary/contigs.fasta" \
  > "$O/dna_contigs_min500.fasta" 2> "$W/logs/02a_seqkit_dna.err"
DNA_N=$(grep -c '^>' "$O/dna_contigs_min500.fasta" || true)
printf 'contigs_dna_min500\t%s\nexpected\t9298\n' "$DNA_N" > "$O/dna_contig_counts.tsv"
[[ "$DNA_N" == 9298 ]] || printf \
  'NOTE: %s DNA contigs >= 500 nt; the analysis had 9298.\n' "$DNA_N" >&2

blastn -task megablast \
  -query "$O/dna_contigs_min500.fasta" \
  -db "$VIROME_NT_DB" \
  -out "$O/dna_contigs_vs_nt_viruses.megablast.tsv" \
  -outfmt '6 qseqid qlen saccver staxids sscinames stitle pident length qcovs qstart qend sstart send evalue bitscore slen' \
  -evalue 1e-10 \
  -max_target_seqs 10 \
  -max_hsps 5 \
  -num_threads "$THREADS" \
  2> "$W/logs/02b_blastn_dna.err"

# ---- RNA branch ----
# Minimum length 500 nt and dereplication by exact sequence. Dereplication
# removed no record, leaving 19,115 contigs.
seqkit seq --min-len 500 "$A/rna_viral/contigs.fasta" \
  > "$O/rna_contigs_ge500.fasta" 2> "$W/logs/02c_seqkit_rna.err"
seqkit rmdup --by-seq "$O/rna_contigs_ge500.fasta" \
  > "$O/rna_contigs_ge500.dedup.fasta" 2> "$W/logs/02c_seqkit_rmdup.err"
RNA_N=$(grep -c '^>' "$O/rna_contigs_ge500.dedup.fasta" || true)
printf 'contigs_rna_ge500_dedup\t%s\nexpected\t19115\n' "$RNA_N" > "$O/rna_contig_counts.tsv"
[[ "$RNA_N" == 19115 ]] || printf \
  'NOTE: %s RNA contigs >= 500 nt after dereplication; the analysis had 19115.\n' "$RNA_N" >&2

# RNA-branch identifiers carry the RNA_rnaviral_ prefix, as in the catalogue.
seqkit replace --pattern '^' --replacement 'RNA_rnaviral_' \
  "$O/rna_contigs_ge500.dedup.fasta" > "$O/rna_contigs_ge500.prefixed.fasta" \
  2> "$W/logs/02c_seqkit_prefix.err"

blastn -task megablast \
  -query "$O/rna_contigs_ge500.prefixed.fasta" \
  -db "$VIROME_NT_DB" \
  -out "$O/rna_contigs_vs_nt_viruses.megablast.tsv" \
  -outfmt '6 qseqid qlen saccver staxids sscinames stitle pident length qcovs qstart qend sstart send evalue bitscore slen' \
  -evalue 1e-5 \
  -max_target_seqs 10 \
  -max_hsps 10 \
  -num_threads "$THREADS" \
  2> "$W/logs/02d_blastn_rna.err"

diamond blastx \
  --db "$VIROME_DIAMOND_DB" \
  --query "$O/rna_contigs_ge500.prefixed.fasta" \
  --out "$O/rna_contigs_vs_refseq_viral.diamond.tsv" \
  --outfmt 6 qseqid qlen sseqid stitle pident length qcovhsp qstart qend sstart send evalue bitscore \
  --sensitive \
  --evalue 1e-5 \
  --max-target-seqs 10 \
  --threads "$THREADS" \
  > "$W/logs/02e_diamond_rna.log" 2>&1

# ---- protein-level screen: ORFs and DIAMOND blastp ----
# Protein search described in Supplementary Methods S2.2: ORFs predicted with
# EMBOSS getorf and compared with the RefSeq viral proteins by DIAMOND blastp.
# The blastx search above is the broader screen over whole contigs.
# VIROME_PROTEIN_FASTA selects the set to annotate; by default the screened
# contigs of both branches.
if command -v getorf >/dev/null 2>&1; then
  PROT_IN=${VIROME_PROTEIN_FASTA:-$O/screened_contigs_both_branches.fasta}
  if [[ "$PROT_IN" == "$O/screened_contigs_both_branches.fasta" ]]; then
    cat "$O/dna_contigs_min500.fasta" "$O/rna_contigs_ge500.prefixed.fasta" > "$PROT_IN"
  fi
  virome_require_files "$PROT_IN"

  # -minsize is in nucleotides: ORFs of at least 240 nt.
  GETORF_MINSIZE=${VIROME_GETORF_MINSIZE:-240}
  getorf -sequence "$PROT_IN" \
    -outseq "$O/screened_contigs.getorf_min${GETORF_MINSIZE}nt.faa" \
    -find 1 -minsize "$GETORF_MINSIZE" \
    > "$W/logs/02f_getorf.log" 2> "$W/logs/02f_getorf.err"
  seqkit stats -T "$O/screened_contigs.getorf_min${GETORF_MINSIZE}nt.faa" \
    > "$O/getorf_stats.tsv"

  diamond blastp \
    --query "$O/screened_contigs.getorf_min${GETORF_MINSIZE}nt.faa" \
    --db "$VIROME_DIAMOND_DB" \
    --out "$O/screened_orfs_vs_refseq_viral.blastp.tsv" \
    --sensitive --evalue 1e-5 --max-target-seqs 10 --max-hsps 3 \
    --threads "$THREADS" --block-size 1 --index-chunks 4 \
    --outfmt 6 qseqid qlen sseqid stitle pident length mismatch gapopen \
      qstart qend sstart send evalue bitscore qcovhsp \
    > "$W/logs/02g_diamond_blastp.log" 2>&1
else
  printf 'NOTE: the protein-level screen of Supplementary Methods S2.2\n' >&2
  printf 'requires EMBOSS getorf 6.6.0.0 on PATH.\n' >&2
fi

echo screening_complete
