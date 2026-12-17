#!/usr/bin/env python3
"""Crop an alignment to the first and last occupied sample positions."""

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
            if not line[1:].split():
                raise ValueError("Empty FASTA identifier")
            name = line[1:].split()[0]
            chunks = []
        else:
            if name is None:
                raise ValueError("Sequence text precedes the first FASTA header")
            chunks.append(line)
    if name is not None:
        records.append((name, "".join(chunks).upper()))
    return records


def main() -> None:
    if len(sys.argv) != 4:
        raise SystemExit(
            "Usage: crop_alignment_to_sample.py INPUT SAMPLE_ID OUTPUT"
        )
    records = read_fasta(Path(sys.argv[1]))
    if not records or any(not sequence for _, sequence in records):
        raise SystemExit("No sequences or an empty sequence in alignment")
    if len({name for name, _ in records}) != len(records):
        raise SystemExit("Duplicate alignment identifiers")
    if len({len(sequence) for _, sequence in records}) != 1:
        raise SystemExit("Ragged alignment")
    if Path(sys.argv[1]).resolve() == Path(sys.argv[3]).resolve():
        raise SystemExit("Input and cropped-output paths must differ")
    sample_id = sys.argv[2]
    by_name = dict(records)
    if sample_id not in by_name:
        raise SystemExit(f"Sample not found: {sample_id}")
    sample = by_name[sample_id]
    occupied = [i for i, aa in enumerate(sample) if aa not in "-.?"]
    if not occupied:
        raise SystemExit("Sample contains no amino acids")
    start, end = occupied[0], occupied[-1] + 1

    lines = []
    for name, sequence in records:
        cropped = sequence[start:end]
        lines.append(f">{name}")
        lines.extend(
            cropped[i:i + 80] for i in range(0, len(cropped), 80)
        )
    Path(sys.argv[3]).parent.mkdir(parents=True, exist_ok=True)
    Path(sys.argv[3]).write_text(
        "\n".join(lines) + "\n", encoding="utf-8", newline="\n"
    )
    print(f"sample_span_columns_1based\t{start + 1}-{end}")
    print(f"cropped_alignment_length\t{end - start}")


if __name__ == "__main__":
    main()

