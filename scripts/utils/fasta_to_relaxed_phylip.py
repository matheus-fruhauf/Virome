#!/usr/bin/env python3
"""Convert an aligned FASTA file to relaxed sequential PHYLIP."""

from __future__ import annotations

import sys
from pathlib import Path


def read_fasta(path: Path) -> list[tuple[str, str]]:
    records = []
    name = None
    chunks: list[str] = []
    for raw in path.read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            if name is not None:
                records.append((name, "".join(chunks).upper()))
            name = line[1:].split()[0]
            chunks = []
        else:
            chunks.append(line)
    if name is not None:
        records.append((name, "".join(chunks).upper()))
    return records


def main() -> None:
    if len(sys.argv) != 3:
        raise SystemExit("Usage: fasta_to_relaxed_phylip.py INPUT OUTPUT")
    records = read_fasta(Path(sys.argv[1]))
    if not records:
        raise SystemExit("No FASTA records found")
    lengths = {len(sequence) for _, sequence in records}
    if len(lengths) != 1:
        raise SystemExit(f"Inconsistent aligned lengths: {sorted(lengths)}")
    if len({name for name, _ in records}) != len(records):
        raise SystemExit("Duplicate identifiers")

    alignment_length = lengths.pop()
    with Path(sys.argv[2]).open("w", encoding="utf-8", newline="\n") as handle:
        handle.write(f"{len(records)} {alignment_length}\n")
        for name, sequence in records:
            handle.write(f"{name} {sequence}\n")


if __name__ == "__main__":
    main()

