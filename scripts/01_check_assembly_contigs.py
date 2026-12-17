#!/usr/bin/env python3
"""Check that newly generated assemblies reproduce the catalogue contigs.

Two checks, in this order:

1. Every contig listed in the catalogue is present, under the same SPAdes
   identifier, in the assembly of its strategy.
2. For every selected contig, the sequence extracted from the new assembly is
   identical, base by base, to data/checkpoint/selected_contigs.fasta.

The second check is decisive: an identical identifier carrying a different
sequence is not a reproduction. Any difference exits with a nonzero status.
"""
import argparse
import csv
import sys
from pathlib import Path

RNA_PREFIX = "RNA_rnaviral_"
STRATEGY_SOURCE = {
    "DNA_primary_SPAdes_cov5": "dna",
    "RNA_oriented_rnaviralSPAdes": "rna",
}
ASSEMBLY_SOURCE = {"standard_spades": "dna", "rnaviralspades": "rna"}


def read_fasta(path):
    """Return {id: sequence}. The id is the first field of the header."""
    records = {}
    seq_id = None
    chunks = []
    with open(path, "r", encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if seq_id is not None:
                    records[seq_id] = "".join(chunks)
                seq_id = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line.upper())
    if seq_id is not None:
        records[seq_id] = "".join(chunks)
    return records


def catalogue_ids(path):
    """Return {(source, spades_id)} from the contig catalogue."""
    wanted = set()
    with open(path, newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            strategy = row["assembly_strategy"]
            source = STRATEGY_SOURCE.get(strategy)
            if source is None:
                raise SystemExit(f"unknown assembly strategy in the catalogue: {strategy}")
            contig = row["contig_id"]
            if source == "rna" and contig.startswith(RNA_PREFIX):
                contig = contig[len(RNA_PREFIX):]
            wanted.add((source, contig))
    return wanted


def selected_rows(path):
    with open(path, newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            source = ASSEMBLY_SOURCE.get(row["source_assembly"])
            if source is None:
                raise SystemExit(
                    f"unknown source assembly: {row['source_assembly']}"
                )
            yield row["submission_seqid"], source, row["source_seqid"]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--catalogue", required=True)
    parser.add_argument("--dna", required=True, help="contigs.fasta of the DNA assembly")
    parser.add_argument("--rna", required=True, help="contigs.fasta of the RNA assembly")
    parser.add_argument(
        "--selected",
        help="selected_contigs.tsv (default: beside the catalogue)",
    )
    parser.add_argument(
        "--selected-fasta",
        help="selected_contigs.fasta (default: beside the catalogue)",
    )
    parser.add_argument("--report", help="TSV holding the per-contig result")
    args = parser.parse_args()

    base = Path(args.catalogue).parent
    selected_tsv = Path(args.selected or base / "selected_contigs.tsv")
    selected_fasta = Path(args.selected_fasta or base / "selected_contigs.fasta")

    assemblies = {"dna": read_fasta(args.dna), "rna": read_fasta(args.rna)}
    expected = read_fasta(selected_fasta)

    results = []
    missing = []
    for source, contig in sorted(catalogue_ids(args.catalogue)):
        present = contig in assemblies[source]
        results.append((contig, source, "present" if present else "ABSENT", ""))
        if not present:
            missing.append(f"{source}:{contig}")

    mismatched = []
    for seqid, source, contig in selected_rows(selected_tsv):
        if contig not in assemblies[source]:
            mismatched.append(f"{seqid} ({source}:{contig}) absent from the assembly")
            results.append((contig, source, "ABSENT", seqid))
            continue
        if seqid not in expected:
            raise SystemExit(f"{seqid} is not present in {selected_fasta}")
        built = assemblies[source][contig]
        want = expected[seqid]
        if built == want:
            results.append((contig, source, "sequence_identical", seqid))
        else:
            results.append((contig, source, "SEQUENCE_DIFFERS", seqid))
            mismatched.append(
                f"{seqid} ({source}:{contig}): {len(built)} nt assembled "
                f"against {len(want)} nt expected"
            )

    if args.report:
        with open(args.report, "w", newline="", encoding="utf-8") as handle:
            writer = csv.writer(handle, delimiter="\t")
            writer.writerow(["contig_id", "assembly", "result", "submission_seqid"])
            writer.writerows(results)

    if missing or mismatched:
        for item in missing:
            print(f"catalogue contig absent: {item}", file=sys.stderr)
        for item in mismatched:
            print(f"sequence differs: {item}", file=sys.stderr)
        print(
            f"FAILED: {len(missing)} contig(s) absent, "
            f"{len(mismatched)} sequence difference(s).",
            file=sys.stderr,
        )
        return 1

    print(
        f"OK: every catalogue contig is present and the "
        f"{len(list(selected_rows(selected_tsv)))} selected sequences are "
        f"identical to the reference set."
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
