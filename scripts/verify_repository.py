#!/usr/bin/env python3
"""Check the distributed checkpoint tables and final data.

Uses only the Python standard library. Validates the file checksums, the
overlap grouping, the regenerated final sequences, the final metrics, the focal
coding regions and the Sanger outputs, and exits nonzero on any failure.
"""
import argparse
from collections import Counter
import csv
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys
import tempfile

DEPTH_TOLERANCE = 0.8
ROOT = Path(__file__).resolve().parents[1]


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_tsv(path):
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def read_fasta(path):
    records, name = {}, None
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            require(bool(line[1:].strip()), "Empty FASTA identifier")
            name = line[1:].split()[0]
            require(name not in records, "Duplicate FASTA identifier: " + name)
            records[name] = ""
        else:
            require(name is not None, "FASTA sequence before first header")
            records[name] += line.upper()
    require(bool(records), "Empty FASTA file")
    for name, seq in records.items():
        require(bool(seq) and set(seq) <= set("ACGTRYSWKMBDHVN"), "Invalid DNA sequence: " + name)
    return records


def run(script, *args):
    result = subprocess.run([sys.executable, "-I", str(ROOT / "scripts" / script), *map(str, args)],
                            cwd=ROOT, capture_output=True, text=True)
    require(result.returncode == 0, f"{script} failed:\n{result.stdout}{result.stderr}")
    if result.stdout.strip():
        print(result.stdout.strip(), flush=True)
    return result.stdout


def checksums():
    seen = set()
    for line in (ROOT / "SHA256SUMS.txt").read_text().splitlines():
        if not line.strip():
            continue
        match = re.fullmatch(r"([0-9a-f]{64}) [ *](.+)", line)
        require(match is not None, "Malformed checksum entry")
        expected, name = match.groups()
        path = (ROOT / name).resolve()
        require(path.is_relative_to(ROOT) and name not in seen, "Invalid/duplicate checksum path: " + name)
        require(path.is_file(), "Missing checksum file: " + name)
        require(hashlib.sha256(path.read_bytes()).hexdigest() == expected, "Checksum mismatch: " + name)
        seen.add(name)
    require(bool(seen), "Empty checksum manifest")
    return {"files_checked": len(seen)}


def grouping(temp):
    inputs = ["contig_catalogue.tsv", "dna_best_hits.tsv", "rna_best_hits.tsv",
              "selected_contigs.tsv", "selected_contigs.fasta", "all_vs_all.blastn.tsv"]
    out = temp / "grouping"
    log = run("04_group_contigs.py", *(ROOT / "data/checkpoint" / p for p in inputs), out)
    members = read_tsv(out / "component_members.tsv")
    require(members == read_tsv(ROOT / "data/grouping/component_members.tsv"),
            "Grouping mismatch: component_members.tsv")
    selected = read_tsv(out / "selection_preconsensus.tsv")
    expected = read_tsv(ROOT / "data/grouping/selection_preconsensus.tsv")
    for rows in [selected, expected]:
        for row in rows:
            row["input_fasta"] = Path(row["input_fasta"]).name
    require(selected == expected, "Grouping mismatch: selection_preconsensus.tsv")
    roles = Counter(r["role"] for r in members)
    require(len(members) == len({r['contig_id'] for r in members}) == 79, "Expected 79 distinct eligible contigs")
    require(len(selected) == 46, "Expected 46 components")
    require(roles["dropped_contained"] == 29 and roles["merged_extends"] == 4, "Unexpected member roles")
    require(sum(r['reverse_complemented'] == 'yes' for r in members) == 18, "Unexpected orientation count")
    require("tiling_edges_between_representatives=1" in log, "Expected one terminal-tiling edge")
    require("edges_kept=36 (inverted=18)" in log, "Unexpected overlap-edge counts")
    return {"eligible_contigs": 79, "components": 46, "contained_members": 29,
            "extending_members": 4, "reverse_complemented_members": 18, "terminal_tiling_edges": 1}


def sequences(temp):
    out = temp / "deposited_sequences.fasta"
    run("08b_deposited_sequences.py", "--output", out, "--check")
    actual = read_fasta(out)
    require(actual == read_fasta(ROOT / "data/results/deposited_sequences.fasta"), "Final FASTA sequence mismatch")
    require(len(actual) == 41 and sum(map(len, actual.values())) == 73361, "Expected 41 sequences and 73361 nt")
    rows = read_tsv(ROOT / "data/accessions.tsv")
    require(len(rows) == len({r['group_id'] for r in rows}) == 41, "Invalid accession-map row count or duplicate group")
    require({r['genbank_accession'] for r in rows} == set(actual), "Accession map/FASTA identifiers differ")
    for row in rows:
        require(int(row['deposited_length_nt']) == len(actual[row['genbank_accession']]),
                "Accession-map length mismatch: " + row['genbank_accession'])
    return {"exact_sequence_matches": 41, "total_nt": 73361}


def metrics(temp):
    rows = read_tsv(ROOT / "data/results/final_metrics.tsv")
    counts = Counter(r['support_class'] for r in rows)
    require(len(rows) == 41 and counts == Counter({'Strong': 23, 'Moderate': 18}), "Unexpected final support classes")
    require(all(float(r['mean_depth_mapq20']) >= 10 for r in rows), "Final sequence below 10x mean depth")

    sequences = read_fasta(ROOT / "data/results/deposited_sequences.fasta")
    accessions = {r['genbank_accession'] for r in read_tsv(ROOT / "data/accessions.tsv")}
    require({r['sequence_id'] for r in rows} == accessions == set(sequences),
            "Metrics, accession map and FASTA identifiers differ")

    # Recompute the depth statistics from the distributed per-base depth, sliced
    # to each retained interval, and require agreement with the committed table.
    manifest = {r['genbank_accession']: r for r in read_tsv(ROOT / "data/provenance/final_sequence_manifest.tsv")}
    by_group = {r['group_id']: accession for accession, r in manifest.items()}
    depth = {}
    with (ROOT / "data/results/final_mapping.mapq20.depth.tsv").open(encoding="utf-8") as handle:
        for line in handle:
            reference, _, value = line.rstrip("\n").split("\t")
            if reference in by_group:
                depth.setdefault(reference, []).append(int(value))
    require(len(depth) == 41, "Per-base depth is missing records")

    recomputed = {}
    for group_id, values in depth.items():
        record = manifest[by_group[group_id]]
        start = int(record['retained_start_1based'])
        end = int(record['retained_end_1based'])
        retained = values[start - 1:end]
        if record['strand'] == '-':
            retained.reverse()
        n = len(retained)
        recomputed[by_group[group_id]] = {
            'length_nt': n,
            'mean_depth_mapq20': sum(retained) / n,
            'breadth_1x_percent': 100.0 * sum(1 for v in retained if v >= 1) / n,
            'breadth_10x_percent': 100.0 * sum(1 for v in retained if v >= 10) / n,
        }

    for row in rows:
        expected = recomputed[row['sequence_id']]
        require(int(row['length_nt']) == expected['length_nt'] == len(sequences[row['sequence_id']]),
                "Length differs from the sequence and retained interval: " + row['sequence_id'])
        for field in ('mean_depth_mapq20', 'breadth_1x_percent', 'breadth_10x_percent'):
            require(abs(float(row[field]) - expected[field]) <= DEPTH_TOLERANCE,
                    f"{field} differs from the per-base depth: " + row['sequence_id'])
        paired = int(row['properly_paired_reads'])
        total = int(row['primary_mapq20_reads'])
        require(0 <= paired <= total, "Invalid pairing counts: " + row['sequence_id'])
        pairing = (100.0 * paired / total) if total else 0.0
        require(abs(float(row['proper_pairs_percent']) - pairing) <= 0.001,
                "Pairing percentage does not match its counts: " + row['sequence_id'])
        require(float(row['breadth_1x_percent']) >= float(row['breadth_5x_percent'])
                >= float(row['breadth_10x_percent']) >= float(row['breadth_20x_percent']),
                "Breadth values are not monotonic: " + row['sequence_id'])
        require(int(row['min_depth_mapq20']) <= float(row['median_depth_mapq20']) <= int(row['max_depth_mapq20']),
                "Median depth outside the observed range: " + row['sequence_id'])
        require(int(row['min_depth_mapq20']) <= float(row['mean_depth_mapq20']) <= int(row['max_depth_mapq20']),
                "Mean depth outside the observed range: " + row['sequence_id'])
    return {"records": 41, "support_counts": dict(counts),
            "source": "the competitive mapping of the filtered read pairs against the 41 sequences",
            "depth_agreement": f"within {DEPTH_TOLERANCE} of the per-base depth over each retained interval"}


def focal_cds():
    records = read_fasta(ROOT / "data/results/deposited_sequences.fasta")
    features = [("PZ818089", "NS1", 15, 2396, 793, "TAA"),
                ("PZ818089", "NS2", 91, 1185, 364, "TAA"),
                ("PZ818089", "capsid", 2282, 3355, 357, "TAA"),
                ("PZ822702", "polyprotein", 36, 8771, 2911, "TAG")]
    for acc, name, start, end, aa, stop in features:
        seq = records[acc][start - 1:end]
        label = acc + " " + name
        require(len(seq) == (aa + 1) * 3, "CDS length mismatch: " + label)
        require(seq.startswith("ATG") and seq.endswith(stop), "CDS start/stop mismatch: " + label)
        require(set(seq) <= set("ACGT"), "Ambiguous focal CDS: " + label)
        require(not any(seq[i:i + 3] in {"TAA", "TAG", "TGA"} for i in range(0, len(seq) - 3, 3)),
                "Internal stop codon: " + label)
    return {"predicted_CDS_checked": 4, "internal_stops": 0,
            "scope": "coding potential, not expression or infectivity"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--report", type=Path, help="Optional JSON report outside the checksum-covered repository")
    args = parser.parse_args()
    if args.report and args.report.resolve().is_relative_to(ROOT):
        parser.error("Write --report outside the repository")
    report = {"status": "running", "checks": {},
              "scope": "distributed checkpoint tables, final sequences and final metrics"}
    try:
        print("1. Checking checksums", flush=True)
        report['checks']['checksums'] = checksums()
        with tempfile.TemporaryDirectory(prefix="virome_verify_") as d:
            temp = Path(d)
            for title, function in [('grouping', grouping), ('sequences', sequences), ('metrics', metrics)]:
                print("Checking " + title, flush=True)
                report['checks'][title] = function(temp)
        report['checks']['focal_CDS'] = focal_cds()
        run('check_sanger_files.py')
        report['checks']['Sanger_files'] = {'reads': 24, 'consensuses': 3,
            'scope': 'agreement with the reported S8/S9 values'}
        report['status'] = 'passed'
        print("ALL CHECKS PASSED", flush=True)
        print("Scope: the distributed checkpoint tables, final sequences and final metrics.")
        return 0
    except (OSError, ValueError, KeyError) as error:
        report['status'], report['error'] = 'failed', str(error)
        print("VERIFICATION FAILED: " + str(error), file=sys.stderr)
        return 1
    finally:
        if args.report:
            args.report.parent.mkdir(parents=True, exist_ok=True)
            args.report.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")


if __name__ == '__main__':
    sys.exit(main())
