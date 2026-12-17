#!/usr/bin/env bash
# Stage 06: polishing of the 46 consensus sequences with Bowtie2, BCFtools
# variant calling and bcftools consensus.
set -euo pipefail
if [[ "${1:-}" == '--help' || "${1:-}" == '-h' ]]; then
  printf '%s\n' 'Usage: VIROME_WORKDIR=/analysis VIROME_R1=R1.fastq.gz VIROME_R2=R2.fastq.gz bash scripts/06_polish.sh' \
    'Requires 03_consensus/initial_consensus.fasta and Bowtie2, SAMtools, BCFtools on PATH.'
  exit 0
fi
source "$(dirname -- "${BASH_SOURCE[0]}")/workflow_paths.sh"
virome_init
virome_reads
virome_require_tools bowtie2-build bowtie2 samtools bcftools
IN="$W/03_consensus/initial_consensus.fasta"
virome_require_files "$IN"
RUN="$W/04_polish"; mkdir -p "$RUN/logs"

bowtie2-build --threads 8 "$IN" "$RUN/initial" \
  > "$RUN/logs/bt2build_initial.out" 2> "$RUN/logs/bt2build_initial.err"
bowtie2 --very-sensitive --no-unal --threads 12 -x "$RUN/initial" -1 "$R1" -2 "$R2" \
  2> "$RUN/logs/initial_mapping.stderr.log" |
  samtools view -@ 4 -b - |
  samtools sort -@ 4 -m 2G -o "$RUN/initial_mapping.sorted.bam" -
samtools index "$RUN/initial_mapping.sorted.bam"

bcftools mpileup -Ou -f "$IN" -q 20 -Q 20 -a FORMAT/DP,FORMAT/AD "$RUN/initial_mapping.sorted.bam" |
  bcftools call --ploidy 1 -mv -Oz -o "$RUN/variants.raw.vcf.gz"
bcftools index "$RUN/variants.raw.vcf.gz"
bcftools filter -i 'QUAL>=30 && FORMAT/DP>=10' -Oz -o "$RUN/variants.filtered.vcf.gz" "$RUN/variants.raw.vcf.gz"
bcftools index "$RUN/variants.filtered.vcf.gz"
bcftools consensus -f "$IN" -o "$RUN/consensus_polished.fasta" "$RUN/variants.filtered.vcf.gz" \
  > "$RUN/logs/bcftools_consensus.out" 2> "$RUN/logs/bcftools_consensus.err"

bowtie2-build --threads 8 "$RUN/consensus_polished.fasta" "$RUN/final" \
  > "$RUN/logs/bt2build_final.out" 2> "$RUN/logs/bt2build_final.err"
bowtie2 --very-sensitive --no-unal --threads 12 -x "$RUN/final" -1 "$R1" -2 "$R2" \
  2> "$RUN/logs/final_mapping.stderr.log" |
  samtools view -@ 4 -b - |
  samtools sort -@ 4 -m 2G -o "$RUN/final_mapping.sorted.bam" -
samtools index "$RUN/final_mapping.sorted.bam"
samtools view -@ 4 -b -q 20 -F 2308 "$RUN/final_mapping.sorted.bam" -o "$RUN/final.mapq20.primary.bam"
samtools index "$RUN/final.mapq20.primary.bam"
samtools depth -aa "$RUN/final.mapq20.primary.bam" > "$RUN/final.mapq20.depth.tsv"
samtools flagstat "$RUN/final_mapping.sorted.bam" > "$RUN/final_mapping.flagstat.txt"
echo polish_complete
