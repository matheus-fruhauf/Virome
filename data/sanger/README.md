# Sanger results

The FASTA files are the Sanger outputs of the paper package dated
14 December 2026. The TSV files export the values reported in Supplementary
Tables S8 and S9. Source filenames and SHA256 hashes are recorded in
`../provenance/paper_supporting_files.tsv`.

The primer pairs are CpDV3-384F/CpDV3-1007R and CpDV3-517F/CpDV3-845R. There
are 24 trimmed reads, eight per sequenced pool, and three 544-nt combined
consensuses. Read sequences are stored in reference-forward orientation; the
`strand` header field records the sequencing direction, so a value of `-` does
not mean that the stored sequence is reverse-complemented. Reference span and
read length can differ because of alignment gaps.

Consensus letter case and `n` characters are significant: an uppercase call
denotes a nucleotide supported on both sequencing strands and `n` denotes no
call.

Run the following from the repository root to cross-check identifiers, primer
names, lengths, reported intervals, reported quality and identity values and
called-base and case counts against S8 and S9:

```bash
python3 scripts/check_sanger_files.py
```

Reproducing basecalling, quality trimming and the quality-weighted consensus
requires the chromatograms and per-base quality scores; the mean Q values in
the FASTA headers are per-read summaries.
