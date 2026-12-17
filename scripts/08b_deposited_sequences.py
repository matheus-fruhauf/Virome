#!/usr/bin/env python3
"""Apply the recorded corrections and reproduce the 41 deposited sequences.

The correction algorithm determines the retained intervals independently of the
manifest. The manifest supplies the final strand, accession and header, and the
intervals and sequence hashes are checked against it. With --check, every final
sequence is also compared with the deposited FASTA by accession.
"""
import argparse
import importlib.util
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))


def _load(stem):
    """Import a stage script whose file name begins with a digit."""
    path = Path(__file__).resolve().parent / (stem + ".py")
    spec = importlib.util.spec_from_file_location(stem.replace("-", "_"), path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


correct_sequences = _load("08a_corrections").correct_sequences
from final_data_io import (read_depth, read_fasta, read_tsv, reverse_complement,
                           sequence_sha256, validate_manifest)


def regenerate(fasta, depth_path, accession_path, manifest_path):
    source = read_fasta(fasta)
    depths = read_depth(depth_path, {key: len(value) for key, value in source.items()})
    accessions = read_tsv(accession_path, "group_id")
    manifest = read_tsv(manifest_path)
    validate_manifest(manifest, source, accessions)
    corrected, intervals, _ = correct_sequences(source, depths, accessions)
    records = []
    for row in manifest:
        group, accession = row["group_id"], row["genbank_accession"]
        if intervals[group] != (int(row["retained_start_1based"]),
                                 int(row["retained_end_1based"]), row["correction"]):
            raise ValueError(f"correction algorithm and recorded interval differ for {accession}")
        sequence = corrected[group]
        if row["strand"] == "-":
            sequence = reverse_complement(sequence)
        if len(sequence) != int(accessions[group]["deposited_length_nt"]):
            raise ValueError(f"accession-map length differs for {accession}")
        if sequence_sha256(sequence) != row["final_sequence_sha256"]:
            raise ValueError(f"final nucleotide sequence differs for {accession}")
        if row["deposited_header"].split()[0] != accession:
            raise ValueError(f"manifest header/accession mismatch for {accession}")
        records.append((accession, row["deposited_header"], sequence))
    if len(records) != 41 or sum(len(r[2]) for r in records) != 73361:
        raise ValueError("regenerated record count or nucleotide total is incorrect")
    return records


def main():
    root = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fasta", default=root / "data/results/final_set.fasta")
    parser.add_argument("--depth", default=root / "data/results/final_mapping.mapq20.depth.tsv")
    parser.add_argument("--accessions", default=root / "data/accessions.tsv")
    parser.add_argument("--manifest", default=root / "data/provenance/final_sequence_manifest.tsv")
    parser.add_argument("--output", required=True)
    parser.add_argument("--expected", default=root / "data/results/deposited_sequences.fasta",
                        help="deposited FASTA to compare accession by accession with --check")
    parser.add_argument("--check", action="store_true", help="fail if any final sequence differs from --expected")
    args = parser.parse_args()
    output = Path(args.output).resolve()
    for input_path in (args.fasta, args.depth, args.accessions, args.manifest, args.expected):
        if input_path and output == Path(input_path).resolve():
            raise ValueError("output must not overwrite an input or the expected FASTA")
    records = regenerate(args.fasta, args.depth, args.accessions, args.manifest)
    if args.check:
        expected = read_fasta(args.expected)
        actual = {accession: sequence for accession, _, sequence in records}
        if actual.keys() != expected.keys():
            raise ValueError("regenerated and expected accession sets differ")
        differences = [accession for accession in actual if actual[accession] != expected[accession]]
        if differences:
            raise ValueError("regenerated nucleotide mismatch: " + ", ".join(differences))
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w", encoding="utf-8", newline="\n") as handle:
        for _, header, sequence in records:
            handle.write(f">{header}\n")
            for start in range(0, len(sequence), 70):
                handle.write(sequence[start:start + 70] + "\n")
    print("PASS: 41 accession-linked sequences, 73361 nt; all final sequence hashes agree")
    if args.check:
        print("PASS: every regenerated nucleotide sequence equals the deposited FASTA")


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError, KeyError) as exc:
        raise SystemExit(str(exc))
