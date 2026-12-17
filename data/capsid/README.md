# Capsid proteins and homology comparisons

The four FASTA, CSV and text files in this directory are the capsid materials
of the paper package. The alignment text file is dated 11 December 2026.
SHA256 hashes are recorded in `supplied_file_hashes.json`.

`scripts/check_capsid_comparisons.py` reproduces the predicted capsid protein
and the global alignment comparisons. It requires Biopython; the comparisons
were run with Biopython 1.88.

```bash
python3 scripts/check_capsid_comparisons.py
# Write the recomputed table to a separate file:
python3 scripts/check_capsid_comparisons.py --output /tmp/capsid_recomputed.csv
```

The checker translates PZ818089 nucleotide positions 2282–3355 from
`data/results/deposited_sequences.fasta` with the standard genetic code and
`cds=True`. It requires an ATG start, a terminal TAA, no internal stop codon
and an exact match to the 357-aa capsid in `PZ818089_predicted_capsid.faa`.
The terminal stop is excluded from the protein alignments.

The 11 reference proteins are compared with a global `PairwiseAligner`,
BLOSUM62, gap opening −10 and extension −0.5, with terminal penalties applied.
Identity is computed over all alignment columns, including gaps, and paired
query coverage is the fraction of the 357 query residues aligned to a reference
residue. Reference length, identical residues, alignment columns, identity and
paired query coverage must agree with
`Capsid_homology_comparisons.csv`. No file in this directory is overwritten.

## Comparator annotations

- Eight GenBank comparators are intact annotated ATG-to-stop capsid coding
  sequences.
- `NP_694829.3` is a diagnostic comparator with a fuzzy N-terminal annotation
  and is excluded from the intact-ORF benchmark.
- The `OZ333555.1` comparator is an independent 357-aa translation of genomic
  positions 2437–3510. Its deposited capsid feature is partial and `/pseudo`.
  Its label in the CSV maps to the FASTA identifier
  `OZ333555.1_capsid_independent_translation`.
- `Q90187` is the reviewed UniProt comparator.

The comparison establishes protein-level similarity. It does not retrieve live
reference records, re-evaluate reference-genome CDS annotations, assign
taxonomy, or address protein expression or infectivity.
