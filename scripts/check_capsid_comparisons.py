#!/usr/bin/env python3
"""Check the capsid comparison outputs.

Requires Biopython; the comparisons were run with 1.88. The checker translates
the capsid CDS of the study sequence, compares it with the predicted protein
and repeats all 11 global protein alignments against the reference proteins.
It does not retrieve live reference records and overwrites no file.
"""
import argparse
import csv
import math
from pathlib import Path
import sys


def read_sequences(path, SeqIO):
    records = list(SeqIO.parse(path, "fasta"))
    if not records or len({record.id for record in records}) != len(records):
        raise ValueError(f"empty or duplicate FASTA identifiers in {path}")
    return {record.id: str(record.seq).upper() for record in records}


def compare(query, reference, aligner):
    alignment = aligner.align(query, reference)[0]
    aligned_query, aligned_reference = str(alignment[0]), str(alignment[1])
    columns = len(aligned_query)
    if len(aligned_reference) != columns:
        raise ValueError("alignment rows differ in length")
    paired = sum(q != "-" and r != "-" for q, r in zip(aligned_query, aligned_reference))
    identical = sum(q == r and q != "-" for q, r in zip(aligned_query, aligned_reference))
    return {"length_aa": len(reference), "identical_residues": identical,
            "alignment_columns": columns, "identity_percent": 100.0 * identical / columns,
            "query_paired_coverage_percent": 100.0 * paired / len(query)}


def main():
    root = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fasta", type=Path, default=root / "data/results/deposited_sequences.fasta")
    parser.add_argument("--query", type=Path, default=root / "data/capsid/PZ818089_predicted_capsid.faa")
    parser.add_argument("--references", type=Path, default=root / "data/capsid/Capsid_reference_proteins.faa")
    parser.add_argument("--expected", type=Path, default=root / "data/capsid/Capsid_homology_comparisons.csv")
    parser.add_argument("--output", type=Path, help="optional separate CSV of recomputed comparisons")
    args = parser.parse_args()
    try:
        import Bio
        from Bio import Align, SeqIO
        from Bio.Align import substitution_matrices
        from Bio.Seq import Seq
    except ImportError:
        raise SystemExit("Optional capsid verification requires Biopython; install the environment.yml dependencies.")
    nucleotide = read_sequences(args.fasta, SeqIO)["PZ818089"]
    cds = nucleotide[2281:3355]  # Nucleotide positions 2282-3355 inclusive.
    if len(cds) != 1074 or cds[:3] != "ATG" or cds[-3:] != "TAA":
        raise ValueError("study capsid CDS length or start/stop differs from the reported region")
    query = str(Seq(cds).translate(table=1, cds=True))
    supplied_query = read_sequences(args.query, SeqIO)
    if len(query) != 357 or supplied_query != {"PZ818089_predicted_capsid": query}:
        raise ValueError("study nucleotide translation does not equal the supplied 357-aa capsid")
    references = read_sequences(args.references, SeqIO)
    with args.expected.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        columns = reader.fieldnames
        expected = list(reader)
    if len(expected) != 11 or len({row["protein_accession"] for row in expected}) != 11:
        raise ValueError("expected 11 distinct supplied capsid comparisons")
    aliases = {"OZ333555.1 independently translated": "OZ333555.1_capsid_independent_translation"}
    expected_ids = {aliases.get(row["protein_accession"], row["protein_accession"]) for row in expected}
    if expected_ids != set(references):
        raise ValueError("CSV comparator set does not equal the reference protein FASTA")
    aligner = Align.PairwiseAligner()
    aligner.mode = "global"
    aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
    # Generic gap attributes set internal and both terminal gaps in both rows.
    aligner.open_gap_score = -10.0
    aligner.extend_gap_score = -0.5
    observed = []
    for row in expected:
        identifier = aliases.get(row["protein_accession"], row["protein_accession"])
        result = compare(query, references[identifier], aligner)
        for field in ("length_aa", "identical_residues", "alignment_columns"):
            if result[field] != int(row[field]):
                raise ValueError(f"{identifier}: {field} differs ({result[field]} versus {row[field]})")
        for field in ("identity_percent", "query_paired_coverage_percent"):
            if not math.isclose(result[field], float(row[field]), abs_tol=0.0000006, rel_tol=0):
                raise ValueError(f"{identifier}: {field} differs ({result[field]} versus {row[field]})")
        output_row = dict(row)
        for field, value in result.items():
            output_row[field] = f"{value:.6f}" if isinstance(value, float) else value
        observed.append(output_row)
    if args.output:
        inputs = {p.resolve() for p in (args.fasta, args.query, args.references, args.expected)}
        if args.output.resolve() in inputs:
            raise ValueError("output must not overwrite an input or supplied result")
        args.output.parent.mkdir(parents=True, exist_ok=True)
        with args.output.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=columns, lineterminator="\n")
            writer.writeheader()
            writer.writerows(observed)
    print(f"PASS: PZ818089 nt2282-3355 translate to the supplied 357-aa ATG-to-stop capsid (Biopython {Bio.__version__})")
    print("PASS: all 11 global alignments reproduce reference lengths, identical residues, alignment columns, identity and paired-query coverage")
    print("Scope: protein-level similarity to the reference proteins in data/capsid/")


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError, KeyError) as exc:
        raise SystemExit(str(exc))
