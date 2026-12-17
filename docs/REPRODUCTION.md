# Reproduction: from the raw reads to the 41 deposited sequences

This document describes the analysis chain stage by stage, with the commands as
executed. Each stage states its required inputs, its outputs and the check
applied to its result.

Raw data: BioProject **PRJNA1507280**, BioSample **SAMN62159753**, SRA run
**SRR39998430**.

## Chain summary

| Stage | Script | Tool and version | Output |
| --- | --- | --- | --- |
| 00 Read filtering | `scripts/00_reads.sh` | fastp 1.3.5 | 5,416,552 filtered pairs |
| 01a Error correction | `scripts/01_assembly.sh` | SPAdes 4.3.0, BayesHammer | corrected reads |
| 01b Standard assembly | `scripts/01_assembly.sh` | SPAdes 4.3.0 | 43,143 contigs |
| 01c RNA assembly | `scripts/01_assembly.sh` | rnaviralSPAdes 4.3.0 | 401,809 contigs |
| 02 Viral screening | `scripts/02_screening.sh` | blastn 2.17.0+, DIAMOND 2.2.2, SeqKit 2.13.0, EMBOSS getorf 6.6.0.0 | best hits per contig |
| 03 Catalogue and eligibility | `data/checkpoint/` tables | — | 88 contigs, 79 eligible |
| 04 Overlap consolidation | `scripts/04_group_contigs.py` | Python, BLAST+ 2.17.0+ | 46 components |
| 05 Consensus | `scripts/05_consensus.sh` | MAFFT | initial consensus |
| 06 Polishing | `scripts/06_polish.sh` | Bowtie2 2.5.5, SAMtools 1.23.1, BCFtools 1.23.1 | polished consensus |
| 07 Finalization | `scripts/07_finalize.sh` | Bowtie2 2.5.5, SAMtools 1.23.1 | depth-filtered set |
| 08 Post-mapping corrections | `scripts/08a_corrections.py` | Python | **41 deposited sequences** |
| 09 Final competitive mapping | `scripts/09_final_mapping.sh` | Bowtie2 2.5.5, SAMtools 1.23.1 | `final_metrics.tsv` |
| 10 Annotation and dereplication | `scripts/10_annotate.sh` | blastn 2.17.0+ | taxonomy hits, dereplication report |

## External databases

The databases are not distributed with the repository and must be supplied.
The build determines the best hits and therefore the candidate list.

| Database | Build used |
| --- | --- |
| `nt_viruses` (BLAST DB v5, "Viruses nt") | 2026-07-06, 12,140,557 sequences, 256,124,447,109 bases |
| RefSeq viral protein (DIAMOND `.dmnd`) | 2026-05-19 |
| Pfam, for domain annotation | 2026-01-22 |

## Stage 00, read filtering

```bash
export VIROME_WORKDIR=/path/to/analysis
mkdir -p "$VIROME_WORKDIR"
VIROME_RAW_R1=SRR39998430_1.fastq.gz \
VIROME_RAW_R2=SRR39998430_2.fastq.gz \
bash scripts/00_reads.sh
```

Parameters: `--detect_adapter_for_pe --trim_poly_g --poly_g_min_len 10
--cut_tail --cut_tail_window_size 4 --cut_tail_mean_quality 20
--qualified_quality_phred 20 --unqualified_percent_limit 40 --n_base_limit 5
--length_required 50 --correction`.

**Check:** 5,416,552 of the 7,273,091 raw pairs are retained. The script writes
the observed count to `00_reads/read_pairs.tsv` and reports a different value on
standard error. The read count propagates to every later stage.

Read identifiers obtained with `fasterq-dump` may differ from the identifiers of
the original FASTQ files. The assembled contigs depend on the read sequences,
not on the identifiers.

## Stage 01, assemblies

```bash
VIROME_R1="$VIROME_WORKDIR/00_reads/R1.clean.fastq.gz" \
VIROME_R2="$VIROME_WORKDIR/00_reads/R2.clean.fastq.gz" \
bash scripts/01_assembly.sh
```

Two independent assemblies are required:

- **Standard SPAdes.** BayesHammer error correction
  (`metaviralspades.py --only-error-correction`), followed by
  `spades.py --only-assembler --dataset corrected.yaml -k 21,33,55,77,99,127
  --cov-cutoff 5`. This assembly yields 43,143 contigs, 9,298 of them at least
  500 nt, and is the source of the **60 contigs** with strategy
  `DNA_primary_SPAdes_cov5` in the catalogue.
- **rnaviralSPAdes.** `rnaviralspades.py` on the filtered reads, not on the
  corrected reads. This assembly yields 401,809 contigs, 19,115 of them at
  least 500 nt, and is the source of the **28 contigs** with strategy
  `RNA_oriented_rnaviralSPAdes`.

A metaSPAdes assembly (`spades.py --meta`) produces a different contig set and
does not yield the catalogue contigs.

**Check:** the script calls `scripts/01_check_assembly_contigs.py`, which exits
with a nonzero status unless

1. the 88 catalogue contigs are present, under the same SPAdes identifier, in
   the assembly of their strategy, and
2. the 79 selected sequences are **identical base by base** to
   `data/checkpoint/selected_contigs.fasta`.

The second condition is decisive: an identical identifier carrying a different
sequence is not a reproduction. The per-contig result is written to
`01_assembly/catalogue_contig_check.tsv`.

## Stage 02, viral screening

```bash
VIROME_NT_DB=/db/nt_viruses/nt_viruses \
VIROME_DIAMOND_DB=/db/refseq_viral_proteins.dmnd \
bash scripts/02_screening.sh
```

The two branches were run independently, with the parameters below.

| | DNA branch | RNA branch |
| --- | --- | --- |
| Input | standard-assembly contigs >= 500 nt (9,298) | rnaviralSPAdes contigs >= 500 nt, dereplicated (19,115) |
| `blastn -task megablast` | `-evalue 1e-10 -max_target_seqs 10 -max_hsps 5` | `-evalue 1e-5 -max_target_seqs 10 -max_hsps 10` |
| `diamond blastx` | not used | `--sensitive --evalue 1e-5 --max-target-seqs 10` |

The protein-level screen predicts ORFs of at least 240 nt with EMBOSS getorf
(`-find 1 -minsize 240`) over the contigs of both branches and compares them
with the RefSeq viral proteins using `diamond blastp --sensitive --evalue 1e-5
--max-target-seqs 10 --max-hsps 3`.

**Check:** the script compares the contig counts against 9,298 and 19,115 and
reports a different value on standard error.

## Stage 03, catalogue and eligibility

The step from the screening output to the 88-contig catalogue applies curated
decisions in addition to automatic thresholds:

- exclusion of a complete contig when its best hit is a phage or phage-like
  sequence;
- the one-contig-per-virus assignment rule, with several contigs allowed per
  virus;
- assignment of evidence levels and resolution of ambiguous cases.

These decisions are recorded in `data/checkpoint/` (`dna_best_hits.tsv`,
`rna_best_hits.tsv`, `contig_catalogue.tsv`) and the criteria in
`data/parameters_used.yaml`.

Eligibility is automatic: a mean MAPQ 20 depth above **10x** takes the
catalogue from 88 contigs to the **79** of
`data/checkpoint/selected_contigs.tsv`. The depths come from mapping the
candidates with `bowtie2 --very-sensitive --no-unal`, filtering with
`samtools view -q 20 -F 2308` and summarising with `samtools depth -aa`, the
same settings used in `scripts/06_polish.sh`.

## Stages 04 to 08, from 79 contigs to 41 sequences

```bash
python3 -I scripts/04_group_contigs.py \
  data/checkpoint/contig_catalogue.tsv \
  data/checkpoint/dna_best_hits.tsv \
  data/checkpoint/rna_best_hits.tsv \
  data/checkpoint/selected_contigs.tsv \
  data/checkpoint/selected_contigs.fasta \
  data/checkpoint/all_vs_all.blastn.tsv \
  "$VIROME_WORKDIR/01_grouping"

bash scripts/05_consensus.sh
VIROME_R1=... VIROME_R2=... bash scripts/06_polish.sh
VIROME_R1=... VIROME_R2=... bash scripts/07_finalize.sh
```

The criteria are recorded in `data/parameters_used.yaml`:

- **Consolidation:** connected components over pairwise overlap, with identity
  >= 95% and coverage of the shorter sequence >= 85% (BLAST integer `qcovs`).
  This yields 46 components.
- **Terminal tiling:** minimum overlap of 128 nt (above the largest assembly
  k-mer, 127 nt), identity >= 99%, terminal slack of 30 nt, global coverage of
  the shorter sequence <= 50%, mismatch tolerance of 1%. Applied only between
  component representatives.
- **Consensus:** MAFFT for files holding more than one record; single-record
  files are copied.
- **Polishing:** Bowtie2, `bcftools mpileup -q 20 -Q 20`, haploid calling,
  filter `QUAL>=30 && FORMAT/DP>=10`.
- **Finalization:** terminal trimming of the 25-nt amplification tag and of
  termini below 5x per-base depth, followed by iterative competitive mapping
  with removal of sequences below 10x mean depth.
- **Post-mapping corrections:** 5 zero-coverage terminal trims removing 226 nt,
  and one curated junction group
  (`Contig_consensus_grp_12_PX613663_1`, retained interval 307-1522).

```bash
python3 -I scripts/08a_corrections.py \
  data/results/final_set.fasta \
  data/results/final_mapping.mapq20.depth.tsv \
  data/accessions.tsv \
  "$VIROME_WORKDIR/08_corrected/corrected.fasta"

python3 -I scripts/08b_deposited_sequences.py \
  --output "$VIROME_WORKDIR/08_corrected/deposited_sequences.fasta" --check
```

The result is the **41 sequences** of
`data/results/deposited_sequences.fasta`, 73,361 nt in total.

## Stage 09, final competitive mapping

```bash
VIROME_R1=... VIROME_R2=... bash scripts/09_final_mapping.sh
```

All 41 sequences are indexed together, so each read pair is placed once. Depth,
breadth, read counts and pairing percentages in
`data/results/final_metrics.tsv` are measured on this single mapping, which
classifies 23 sequences as Strong and 18 as Moderate.

## Verification of the distributed data

```bash
bash scripts/verify.sh
```

The check uses only the Python standard library of version 3.10 or newer. It
validates the file checksums, the grouping of the 79 eligible contigs into 46
components, the regeneration of the 41 final sequences, the final depth
metrics, the focal coding regions and the agreement of the Sanger outputs with
the reported S8 and S9 values. Any failure exits with a nonzero status.
