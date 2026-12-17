#!/usr/bin/env python3
"""Build final_metrics.tsv from the stage 09 competitive mapping.

Every value is measured on that single mapping: depth statistics from
``samtools depth -aa``, read counts from ``samtools idxstats`` and pairing
percentages from the per-reference properly paired counts. Nothing is carried
over from an earlier mapping and nothing is read back from a published table.

    python3 -I scripts/final_metrics.py --mapping-dir WORKDIR/09_final_mapping \\
        --output WORKDIR/09_final_mapping/final_metrics.tsv

With ``--check`` the result is compared against the committed
``data/results/final_metrics.tsv``. Sequence identifiers, lengths and read
counts must match exactly; depth and pairing values must agree within
``--tolerance`` (default 1.0), which absorbs the run-to-run variation Bowtie2
shows when it places reads that align equally well to more than one of the 41
sequences.
"""
import argparse
import csv
import statistics
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
COMMITTED = ROOT / "data/results/final_metrics.tsv"
MIN_MEAN_DEPTH = 10.0

COLUMNS = [
    "sequence_id", "length_nt", "mean_depth_mapq20", "median_depth_mapq20",
    "min_depth_mapq20", "max_depth_mapq20", "breadth_1x_percent",
    "breadth_5x_percent", "breadth_10x_percent", "breadth_20x_percent",
    "primary_mapq20_reads", "properly_paired_reads", "proper_pairs_percent",
    "support_class", "passes_min_mean_depth", "genbank_accession",
]
EXACT_FIELDS = ("length_nt", "primary_mapq20_reads", "properly_paired_reads")
APPROX_FIELDS = ("mean_depth_mapq20", "breadth_1x_percent",
                 "breadth_10x_percent", "proper_pairs_percent")


def support_class(mean_depth, breadth_1x, breadth_5x, breadth_10x, proper_pairs):
    """Classify read support using the thresholds in data/parameters_used.yaml."""
    if (breadth_1x >= 95 and breadth_10x >= 80
            and mean_depth >= 10 and proper_pairs >= 50):
        return "Strong"
    if breadth_1x >= 80 and breadth_5x >= 50 and mean_depth >= 5:
        return "Moderate"
    return "Below threshold"


def read_depth(path):
    """Return {reference: [depth per position]} from samtools depth -aa."""
    depths = {}
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 3:
                continue
            depths.setdefault(fields[0], []).append(int(fields[2]))
    if not depths:
        raise SystemExit(f"no depth records in {path}")
    return depths


def read_pairs(path):
    """Return {reference: (primary reads, properly paired reads)}."""
    counts = {}
    with open(path, newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            counts[row["reference"]] = (int(row["primary_mapq20_reads"]),
                                        int(row["properly_paired_reads"]))
    if not counts:
        raise SystemExit(f"no per-reference counts in {path}")
    return counts


def build(mapping_dir):
    mapping_dir = Path(mapping_dir)
    depths = read_depth(mapping_dir / "final.mapq20.depth.tsv")
    pairs = read_pairs(mapping_dir / "final.mapq20.proper_pairs.tsv")

    missing = sorted(set(depths) - set(pairs))
    if missing:
        raise SystemExit("references without pairing counts: " + ", ".join(missing))

    rows = []
    for reference in sorted(depths):
        values = depths[reference]
        n = len(values)
        primary, proper = pairs[reference]
        breadth = {k: 100.0 * sum(1 for v in values if v >= k) / n
                   for k in (1, 5, 10, 20)}
        mean_depth = sum(values) / n
        proper_pct = (100.0 * proper / primary) if primary else 0.0
        rows.append({
            "sequence_id": reference,
            "length_nt": n,
            "mean_depth_mapq20": f"{mean_depth:.3f}",
            "median_depth_mapq20": f"{statistics.median(values):.0f}",
            "min_depth_mapq20": min(values),
            "max_depth_mapq20": max(values),
            "breadth_1x_percent": f"{breadth[1]:.3f}",
            "breadth_5x_percent": f"{breadth[5]:.3f}",
            "breadth_10x_percent": f"{breadth[10]:.3f}",
            "breadth_20x_percent": f"{breadth[20]:.3f}",
            "primary_mapq20_reads": primary,
            "properly_paired_reads": proper,
            "proper_pairs_percent": f"{proper_pct:.3f}",
            "support_class": support_class(mean_depth, breadth[1], breadth[5],
                                           breadth[10], proper_pct),
            "passes_min_mean_depth": "yes" if mean_depth >= MIN_MEAN_DEPTH else "no",
            "genbank_accession": reference,
        })
    return rows


def write(rows, path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=COLUMNS, delimiter="\t",
                                lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def check(rows, tolerance):
    if not COMMITTED.exists():
        raise SystemExit(f"committed table not found: {COMMITTED}")
    with open(COMMITTED, newline="", encoding="utf-8") as handle:
        committed = {r["sequence_id"]: r for r in csv.DictReader(handle, delimiter="\t")}
    built = {r["sequence_id"]: r for r in rows}

    problems = []
    only_built = sorted(set(built) - set(committed))
    only_committed = sorted(set(committed) - set(built))
    problems += [f"not in the committed table: {s}" for s in only_built]
    problems += [f"missing from this mapping: {s}" for s in only_committed]

    for sequence_id in sorted(set(built) & set(committed)):
        a, b = built[sequence_id], committed[sequence_id]
        for field in EXACT_FIELDS:
            if str(a[field]) != str(b[field]):
                problems.append(f"{sequence_id} {field}: {a[field]} vs {b[field]}")
        for field in APPROX_FIELDS:
            if abs(float(a[field]) - float(b[field])) > tolerance:
                problems.append(
                    f"{sequence_id} {field}: {float(a[field]):.3f} vs "
                    f"{float(b[field]):.3f} (tolerance {tolerance})")
        if a["support_class"] != b["support_class"]:
            problems.append(f"{sequence_id} support_class: "
                            f"{a['support_class']} vs {b['support_class']}")
    return problems


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mapping-dir", required=True,
                        help="stage 09 output directory")
    parser.add_argument("--output", help="where to write the table")
    parser.add_argument("--check", action="store_true",
                        help="compare against data/results/final_metrics.tsv")
    parser.add_argument("--tolerance", type=float, default=1.0)
    args = parser.parse_args()

    rows = build(args.mapping_dir)
    if len(rows) != 41:
        print(f"expected 41 sequences, measured {len(rows)}", file=sys.stderr)
        return 1
    below = [r["sequence_id"] for r in rows
             if float(r["mean_depth_mapq20"]) < MIN_MEAN_DEPTH]
    if below:
        print("below the 10x mean-depth threshold: " + ", ".join(below),
              file=sys.stderr)
        return 1

    if args.output:
        write(rows, args.output)

    if args.check:
        problems = check(rows, args.tolerance)
        if problems:
            for item in problems:
                print(item, file=sys.stderr)
            print(f"{len(problems)} value(s) outside the accepted range",
                  file=sys.stderr)
            return 1
        print(f"{len(rows)} sequences measured on this mapping agree with "
              f"data/results/final_metrics.tsv")
    else:
        print(f"{len(rows)} sequences measured")
    return 0


if __name__ == "__main__":
    sys.exit(main())
