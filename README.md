# Oklahoma mosquito virome — analysis code and protocol

This repository contains the analysis code and the parameters required to
reproduce the 41 deposited virus-related sequences from the raw reads of
BioProject **PRJNA1507280** (BioSample SAMN62159753, SRA run SRR39998430).

`docs/REPRODUCTION.md` documents the complete chain stage by stage, with the
commands as executed, the tool versions, the database versions and the check
applied at each stage.

## Analysis chain

```
raw reads (SRA SRR39998430)
  └─ 00_reads.sh        fastp 1.3.5                      5,416,552 pairs
      ├─ 01_assembly.sh  BayesHammer + SPAdes 4.3.0       standard DNA assembly
      └─ 01_assembly.sh  rnaviralSPAdes 4.3.0             RNA assembly
          └─ 02_screening.sh  blastn megablast + DIAMOND  best hits per contig
              └─ curated catalogue                        88 contigs
                  └─ mean depth above 10x                 79 contigs
                      └─ 04_group_contigs.py              46 components
                          └─ 05_consensus.sh  MAFFT
                              └─ 06_polish.sh     Bowtie2 + BCFtools
                                  └─ 07_finalize.sh
                                      └─ 08a_corrections.py
                                          └─ 08b_deposited_sequences.py
                                              └─ 09_final_mapping.sh
                                                  └─ 41 deposited sequences
```

Stage 03g is the single competitive mapping of the filtered read pairs against
the 41 sequences; every coverage, pairing and read-count value in
`data/results/final_metrics.tsv` is measured on it.

## Verification of the distributed data

With Python 3.10 or newer, from the repository root:

```bash
bash scripts/verify.sh
```

The check uses only the Python standard library. It validates the file
checksums, the grouping of the 79 eligible contigs into 46 components, the
regeneration of the 41 final sequences, the final depth metrics, the focal
coding regions and the agreement of the Sanger outputs with the reported S8
and S9 values. Any failure exits with a nonzero status.

```bash
VIROME_PYTHON=/path/to/python3 bash scripts/verify.sh --report ../verification.json
```

The scope of this check is the distributed checkpoint and final data. Stages
00 to 02 require the raw reads and the reference databases and are described in
`docs/REPRODUCTION.md`.

## Assembly check

After running `scripts/01_assembly.sh`:

```bash
python3 -I scripts/01_check_assembly_contigs.py \
  --catalogue data/checkpoint/contig_catalogue.tsv \
  --dna  "$VIROME_WORKDIR/01_assembly/dna_primary/contigs.fasta" \
  --rna  "$VIROME_WORKDIR/01_assembly/rna_viral/contigs.fasta" \
  --report catalogue_contig_check.tsv
```

The check requires that the 88 catalogue contigs are present in the assemblies
and that the 79 selected sequences are identical base by base to
`data/checkpoint/selected_contigs.fasta`.

## Assembly and database requirements

The catalogue contigs come from a standard SPAdes assembly with
`--cov-cutoff 5` and from an rnaviralSPAdes assembly. A metaSPAdes assembly
(`spades.py --meta`) produces a different contig set.

Screening used the `nt_viruses` BLAST database dated 2026-07-06 and the RefSeq
viral protein DIAMOND database dated 2026-05-19. A different database build
changes the best hits and the resulting candidate list.

## Repository contents

| Content | Path |
| --- | --- |
| Reproduction protocol | `docs/REPRODUCTION.md` |
| The 41 deposited sequences | `data/results/deposited_sequences.fasta` |
| Accession map | `data/accessions.tsv` |
| Final metrics | `data/results/final_metrics.tsv` |
| Parameters and thresholds of each stage | `data/parameters_used.yaml` |
| Screening best hits and contig catalogue | `data/checkpoint/` |
| Grouping inputs and expected outputs | `data/grouping/` |
| Retained intervals and orientations | `data/provenance/` |
| Capsid proteins and comparisons | `data/capsid/` |
| Sanger reads, consensuses and S8/S9 exports | `data/sanger/` |
| Figures 1 and 2 | `figures/` |
| Phylogeny protocol | `docs/phylogeny_workflow.md` |

`data/results/final_set.fasta` and
`data/results/final_mapping.mapq20.depth.tsv` are the inputs of the
post-mapping correction stage; `scripts/08b_deposited_sequences.py`
reads them to rebuild the deposited FASTA. The final sequences are
`data/results/deposited_sequences.fasta`.

## Curated stage

The step from the screening best-hit tables to the 88-contig catalogue applies
curated decisions in addition to automatic thresholds: exclusion of contigs
whose best hit is a phage, the one-contig-per-virus assignment rule and the
resolution of ambiguous cases. These decisions are recorded in the tables under
`data/checkpoint/` and the criteria in `data/parameters_used.yaml`. All other
stages run from the raw reads and the database builds stated above.

## Data availability

The raw reads are available in the Sequence Read Archive under run
**SRR39998430** (BioProject PRJNA1507280, BioSample SAMN62159753).

The 41 virus-related sequences have been submitted to GenBank and will be
available after publication under accessions PZ818088-PZ818089,
PZ822701-PZ822702, PZ822705-PZ822707, PZ822709-PZ822711, PZ822714, PZ822716,
PZ822718-PZ822724, PZ822726-PZ822729, PZ822731-PZ822732, PZ822734,
PZ822736-PZ822738, PZ822741-PZ822742 and QB375964-QB375973. The accession of
each sequence, with its organism name, molecule type and isolate, is listed in
`data/accessions.tsv`.

## Environment

`environment-checkpoint.yml` describes the minimal environment for
`scripts/verify.sh`. `environment.yml` lists the analysis tools and the Python
dependencies. The stage scripts take explicit input and working paths through
environment variables.

## Citation and licence

Select a code licence and cite a stable commit or release of this repository.
