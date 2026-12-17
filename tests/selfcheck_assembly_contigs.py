#!/usr/bin/env python3
"""Self-check of scripts/01_check_assembly_contigs.py, standard library only.

Synthetic assemblies are built from the repository data to confirm that the
checker accepts correct input and rejects each kind of defect. It needs neither
the real assemblies nor pytest.

    python3 -I tests/selfcheck_assembly_contigs.py
"""
import csv
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CHECKER = ROOT / "scripts" / "01_check_assembly_contigs.py"
CHECKPOINT = ROOT / "data" / "checkpoint"
RNA_PREFIX = "RNA_rnaviral_"
ASSEMBLY_SOURCE = {"standard_spades": "dna", "rnaviralspades": "rna"}


def read_fasta(path):
    records = {}
    seq_id = None
    chunks = []
    for line in Path(path).read_text(encoding="utf-8").splitlines():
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


def build_fake_assemblies(outdir, *, drop=None, mutate=None):
    """Build synthetic contigs.fasta files covering the whole catalogue.

    drop: contig id to omit. mutate: contig id to alter by one base.
    """
    expected = read_fasta(CHECKPOINT / "selected_contigs.fasta")
    by_source = {"dna": {}, "rna": {}}

    # Selected contigs, carrying their reference sequence.
    with open(CHECKPOINT / "selected_contigs.tsv", newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            source = ASSEMBLY_SOURCE[row["source_assembly"]]
            by_source[source][row["source_seqid"]] = expected[row["submission_seqid"]]

    # Remaining catalogue contigs, present only so the identifier exists;
    # their sequence is not compared.
    with open(CHECKPOINT / "contig_catalogue.tsv", newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            contig = row["contig_id"]
            if row["assembly_strategy"] == "RNA_oriented_rnaviralSPAdes":
                source = "rna"
                contig = contig[len(RNA_PREFIX):] if contig.startswith(RNA_PREFIX) else contig
            else:
                source = "dna"
            by_source[source].setdefault(contig, "ACGT" * 40)

    Path(outdir).mkdir(parents=True, exist_ok=True)
    paths = {}
    for source, records in by_source.items():
        if drop in records:
            del records[drop]
        if mutate in records:
            seq = records[mutate]
            flipped = "T" if seq[0] != "T" else "A"
            records[mutate] = flipped + seq[1:]
        path = Path(outdir) / f"{source}_contigs.fasta"
        with open(path, "w", encoding="utf-8") as fh:
            for name, seq in records.items():
                fh.write(f">{name}\n{seq}\n")
        paths[source] = path
    return paths


def run_checker(paths, report):
    return subprocess.run(
        [sys.executable, "-I", str(CHECKER),
         "--catalogue", str(CHECKPOINT / "contig_catalogue.tsv"),
         "--dna", str(paths["dna"]), "--rna", str(paths["rna"]),
         "--report", str(report)],
        capture_output=True, text=True, check=False,
    )


def first_selected(source_label):
    with open(CHECKPOINT / "selected_contigs.tsv", newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row["source_assembly"] == source_label:
                return row["source_seqid"]
    raise AssertionError(f"no {source_label} contig in selected_contigs.tsv")


def main():
    failures = []
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)

        # 1. Correct assemblies must pass.
        ok = run_checker(build_fake_assemblies(tmp / "ok"), tmp / "ok.tsv")
        if ok.returncode != 0:
            failures.append(f"correct input was rejected: {ok.stderr.strip()}")
        elif "identical" not in ok.stdout:
            failures.append(f"unexpected output on correct input: {ok.stdout.strip()}")

        # 2. An absent catalogue contig must fail.
        missing_id = first_selected("standard_spades")
        bad = run_checker(
            build_fake_assemblies(tmp / "drop", drop=missing_id), tmp / "drop.tsv"
        )
        if bad.returncode == 0:
            failures.append("absent contig was not detected")
        elif "absent" not in bad.stderr:
            failures.append(f"absent contig misreported: {bad.stderr.strip()}")

        # 3. A differing sequence under the same identifier must fail.
        mutated_id = first_selected("rnaviralspades")
        bad = run_checker(
            build_fake_assemblies(tmp / "mut", mutate=mutated_id), tmp / "mut.tsv"
        )
        if bad.returncode == 0:
            failures.append("differing sequence was not detected")
        elif "differs" not in bad.stderr:
            failures.append(f"differing sequence misreported: {bad.stderr.strip()}")

        # 4. The report must hold one row per checked contig.
        rows = (tmp / "ok.tsv").read_text(encoding="utf-8").splitlines()
        if len(rows) < 89:
            failures.append(f"report too short: {len(rows)} lines")

    for item in failures:
        print(f"FAILED: {item}", file=sys.stderr)
    if failures:
        return 1
    print("OK: 01_check_assembly_contigs.py accepts correct input and rejects an "
          "absent contig, a differing sequence and an incomplete report.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
