#!/usr/bin/env python3
"""Strict standard-library readers shared by the final-data checks.

Each reader validates structure, identifiers, alphabet and coordinates, and
raises ValueError on the first inconsistency.
"""
import csv
import hashlib
from pathlib import Path


def sha256_bytes(value):
    return hashlib.sha256(value).hexdigest()


def file_sha256(path):
    return sha256_bytes(Path(path).read_bytes())


def sequence_sha256(sequence):
    return sha256_bytes(sequence.encode("ascii"))


def reverse_complement(sequence):
    return sequence.translate(str.maketrans("ACGTRYSWKMBDHVN", "TGCAYRSWMKVHDBN"))[::-1]


def read_fasta_records(path):
    """Return ordered id -> {header, sequence}, rejecting duplicate/empty IDs."""
    records, identifier = {}, None
    with open(path, encoding="utf-8") as handle:
        for number, line in enumerate(handle, 1):
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                header = line[1:]
                if not header.strip():
                    raise ValueError(f"{path}:{number}: empty FASTA header")
                identifier = header.split()[0]
                if identifier in records:
                    raise ValueError(f"{path}:{number}: duplicate FASTA ID {identifier}")
                records[identifier] = {"header": header, "parts": []}
            elif identifier is None:
                raise ValueError(f"{path}:{number}: sequence before FASTA header")
            else:
                sequence = line.upper()
                if set(sequence) - set("ACGTRYSWKMBDHVN"):
                    raise ValueError(f"{path}:{number}: invalid nucleotide alphabet")
                records[identifier]["parts"].append(sequence)
    if not records:
        raise ValueError(f"{path}: empty FASTA")
    for identifier, record in records.items():
        record["sequence"] = "".join(record.pop("parts"))
        if not record["sequence"]:
            raise ValueError(f"{path}: empty sequence {identifier}")
    return records


def read_fasta(path):
    return {key: value["sequence"] for key, value in read_fasta_records(path).items()}


def read_tsv(path, key=None):
    with open(path, encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames or len(set(reader.fieldnames)) != len(reader.fieldnames):
            raise ValueError(f"{path}: missing or duplicate column names")
        rows = list(reader)
    if not rows or any(None in row or any(v is None for v in row.values()) for row in rows):
        raise ValueError(f"{path}: empty table or inconsistent column count")
    if key is None:
        return rows
    if key not in rows[0]:
        raise ValueError(f"{path}: missing key column {key}")
    result = {}
    for row in rows:
        if not row[key] or row[key] in result:
            raise ValueError(f"{path}: empty or duplicate key {row[key]!r}")
        result[row[key]] = row
    return result


def write_tsv(path, rows, fieldnames=None):
    if not rows:
        raise ValueError("refusing to write an empty table")
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames or list(rows[0]),
                                delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def read_depth(path, expected_lengths):
    """Require one nonnegative integer depth for every 1-based input position."""
    depths = {key: [] for key in expected_lengths}
    with open(path, encoding="utf-8") as handle:
        for number, line in enumerate(handle, 1):
            parts = line.rstrip("\n").split("\t")
            if len(parts) != 3:
                raise ValueError(f"{path}:{number}: expected three depth columns")
            identifier, position, value = parts
            if identifier not in depths:
                raise ValueError(f"{path}:{number}: unexpected sequence {identifier}")
            position, value = int(position), int(value)
            if value < 0 or position != len(depths[identifier]) + 1:
                raise ValueError(f"{path}:{number}: negative depth or nonconsecutive position")
            depths[identifier].append(value)
    for identifier, expected in expected_lengths.items():
        if len(depths[identifier]) != expected:
            raise ValueError(f"{path}: {identifier} has {len(depths[identifier])} depth rows; expected {expected}")
    return depths


def validate_manifest(manifest, source_sequences, accessions):
    """Check the manifest against the input FASTA and the accession map."""
    by_group = {r["group_id"]: r for r in manifest}
    if len(by_group) != len(manifest) or set(by_group) != set(source_sequences):
        raise ValueError("manifest groups do not equal the input sequence IDs")
    if len({r["genbank_accession"] for r in manifest}) != len(manifest):
        raise ValueError("duplicate accession in manifest")
    if set(accessions) != set(by_group):
        raise ValueError("accession-map groups do not equal manifest groups")
    for group, row in by_group.items():
        sequence = source_sequences[group]
        start, end = int(row["retained_start_1based"]), int(row["retained_end_1based"])
        if not (1 <= start <= end <= len(sequence)):
            raise ValueError(f"invalid retained interval for {group}")
        if int(row["input_length_nt"]) != len(sequence) or row["input_sequence_sha256"] != sequence_sha256(sequence):
            raise ValueError(f"input sequence differs from manifest for {group}")
        if row["strand"] not in ("+", "-"):
            raise ValueError(f"invalid orientation for {group}")
        if row["genbank_accession"] != accessions[group]["genbank_accession"]:
            raise ValueError(f"accession differs from manifest for {group}")
        if row["submission_seqid"] != accessions[group]["submission_seqid"]:
            raise ValueError(f"submission ID differs from manifest for {group}")
        if row["record_status"] != accessions[group]["record_status"]:
            raise ValueError(f"record status differs from manifest for {group}")
        if int(row["final_length_nt"]) != end - start + 1:
            raise ValueError(f"manifest length differs from interval for {group}")
        final = sequence[start - 1:end]
        if row["strand"] == "-":
            final = reverse_complement(final)
        if sequence_sha256(final) != row["final_sequence_sha256"]:
            raise ValueError(f"retained sequence differs from manifest for {group}")
    return by_group
