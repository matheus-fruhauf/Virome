#!/usr/bin/env python3
import csv
import re
import sys
import argparse
from collections import Counter
from pathlib import Path


parser = argparse.ArgumentParser(description='Build majority-base consensus sequences from component alignments.')
parser.add_argument('alignments', type=Path)
parser.add_argument('selection', type=Path)
parser.add_argument('output_fasta', type=Path)
parser.add_argument('output_summary', type=Path)
args = parser.parse_args()
ALIGNMENTS, SELECTION = args.alignments, args.selection
OUTPUT_FASTA, OUTPUT_SUMMARY = args.output_fasta, args.output_summary
if not ALIGNMENTS.is_dir() or not SELECTION.is_file():
    parser.error('Alignment directory and selection TSV must exist')


def read_tsv(path):
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def read_fasta(path):
    records = []
    name = None
    chunks = []
    with path.open(encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()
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


selection_rows = read_tsv(SELECTION)
if not selection_rows:
    parser.error('Selection TSV contains no records')
OUTPUT_FASTA.parent.mkdir(parents=True, exist_ok=True)
OUTPUT_SUMMARY.parent.mkdir(parents=True, exist_ok=True)
summary_rows = []
with OUTPUT_FASTA.open("w", encoding="utf-8") as fasta_handle:
    for selected in selection_rows:
        alignment_path = ALIGNMENTS / f"{selected['virus_id']}.aligned.fasta"
        records = read_fasta(alignment_path)
        if not records:
            raise SystemExit(f"empty alignment {alignment_path}")
        lengths = {len(sequence) for _, sequence in records}
        if len(lengths) != 1:
            raise SystemExit(f"unequal alignment lengths in {alignment_path}")
        base = next((sequence for name, sequence in records if re.sub(r"^_R_", "", name).startswith("BASE__")), None)
        if base is None:
            raise SystemExit(f"base sequence absent in {alignment_path}")

        consensus = []
        conflicting_columns = 0
        ambiguous_columns = 0
        for column_index in range(len(base)):
            values = [sequence[column_index] for _, sequence in records]
            bases = [value for value in values if value in "ACGT"]
            if not bases:
                continue
            counts = Counter(bases)
            most_common_count = max(counts.values())
            winners = sorted(base_value for base_value, count in counts.items() if count == most_common_count)
            base_value = base[column_index] if base[column_index] in "ACGT" else None
            if len(counts) > 1:
                conflicting_columns += 1
            if len(winners) == 1:
                chosen = winners[0]
            elif base_value in winners:
                chosen = base_value
            else:
                chosen = "N"
                ambiguous_columns += 1
            consensus.append(chosen)

        consensus_sequence = "".join(consensus)
        fasta_handle.write(f">{selected['consensus_id']}\n")
        for start in range(0, len(consensus_sequence), 80):
            fasta_handle.write(consensus_sequence[start:start + 80] + "\n")
        summary_rows.append({
            "virus_id": selected["virus_id"],
            "consensus_id": selected["consensus_id"],
            "entity": selected["entity"],
            "source_contigs_n": selected["source_contigs_n"],
            "alignment_length": len(base),
            "initial_consensus_length_nt": len(consensus_sequence),
            "conflicting_alignment_columns": conflicting_columns,
            "ambiguous_consensus_bases": ambiguous_columns,
        })

with OUTPUT_SUMMARY.open("w", encoding="utf-8", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=summary_rows[0].keys(), delimiter="\t")
    writer.writeheader()
    writer.writerows(summary_rows)

print(f"consensus_sequences={len(summary_rows)}")
print(f"ambiguous_bases={sum(int(row['ambiguous_consensus_bases']) for row in summary_rows)}")
