#!/usr/bin/env python3
"""Validate an unaligned protein FASTA without generating or changing records."""
import argparse
import hashlib
from pathlib import Path


def validate(path, expected_taxa, sample_id=None):
    records = {}
    name = None
    for number, raw in enumerate(path.read_text(encoding="utf-8-sig").splitlines(), 1):
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            words = line[1:].split()
            if not words:
                raise ValueError(f"Empty FASTA header on line {number}")
            name = words[0]
            if name in records:
                raise ValueError(f"Duplicate FASTA identifier: {name}")
            records[name] = []
        elif name is None:
            raise ValueError("Sequence data precede the first FASTA header")
        else:
            records[name].append(line.upper())
    sequences = {name: "".join(parts) for name, parts in records.items()}
    if len(sequences) != expected_taxa:
        raise ValueError(f"Expected {expected_taxa} unique protein sequences, found {len(sequences)}")
    for name, sequence in sequences.items():
        if not sequence:
            raise ValueError(f"Empty protein sequence: {name}")
        invalid = set(sequence) - set("ACDEFGHIKLMNPQRSTVWYBXZ")
        if invalid:
            raise ValueError(f"Invalid or gapped unaligned protein {name}: {sorted(invalid)}")
    if sample_id is not None and sample_id not in sequences:
        raise ValueError(f"Sample identifier not found: {sample_id}")
    return sequences


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fasta", type=Path)
    parser.add_argument("--expected-taxa", type=int, required=True)
    parser.add_argument("--sample-id")
    args = parser.parse_args()
    try:
        sequences = validate(args.fasta, args.expected_taxa, args.sample_id)
        print(f"sequence_count\t{len(sequences)}")
        print(f"sample_id\t{args.sample_id or 'not specified'}")
        print(f"input_sha256\t{hashlib.sha256(args.fasta.read_bytes()).hexdigest()}")
    except (OSError, ValueError) as error:
        parser.exit(2, f"ERROR: {error}\n")


if __name__ == "__main__":
    main()
