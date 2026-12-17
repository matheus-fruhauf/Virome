#!/usr/bin/env python3
"""Stage 08: the two corrections applied after the final competitive mapping.

Applies the retained intervals to the 41 input-group sequences. The output
keeps the input orientation and the group identifiers;
08b_deposited_sequences.py applies the final accession naming and
orientation. The corrections apply to the ten newly reported records, and the
other 31 records are outside their scope.

  1. Zero-coverage termini. Terminal bases with zero depth are removed and
     internal zero-depth positions are retained. This affects five sequences
     and removes 226 nt in total.

  2. One curated junction correction. The record built from grp_12 carried a
     31-nt deletion against its closest reference, which is not a multiple of
     three, and no read spanned the junction. Input positions 307-1522 are
     retained; positions 1-306 are removed before final strand normalization.

usage: 08a_corrections.py <final_set.fasta> <depth.tsv> \
           <accessions.tsv> <out.fasta>

The scope is read from accessions.tsv: only records whose record_status is
"newly reported" are corrected. Applying the zero-coverage rule to all 41 would
shorten 29 of them by 1,197 nt, which is not what was deposited.
"""
import sys

# Curated truncation: group -> 1-based inclusive retained interval in the
# INPUT orientation of final_set.fasta, before final strand normalization.
JUNCTION_INTERVALS = {"Contig_consensus_grp_12_PX613663_1": (307, 1522)}

# Terminal exception, declared so that this script reproduces the deposited
# records. MOSQPOOL02_RNA_034 (QB375972) carries a single zero-depth base at its
# 5' end that the rule above would remove, and it was deposited at its full
# 564 nt. The exception is one nucleotide at one terminus and does not touch
# the coding sequence.
KNOWN_UNTRIMMED = {"Contig_consensus_grp_40_PQ220305_1"}
def covered_span(depths):
    """Longest prefix/suffix trim that removes only zero-depth bases."""
    lo, hi = 0, len(depths)
    while lo < hi and depths[lo] == 0:
        lo += 1
    while hi > lo and depths[hi - 1] == 0:
        hi -= 1
    if lo == hi:
        raise ValueError("no covered position in sequence")
    return lo, hi
def correct_sequences(seqs, depth, accession_rows):
    if set(seqs) != set(depth) or set(seqs) != set(accession_rows):
        raise ValueError("input sequence, depth and accession group sets differ")
    seqs = dict(seqs)
    intervals = {name: (1, len(seq), "recorded_terminal_exception" if name in KNOWN_UNTRIMMED else "none") for name, seq in seqs.items()}
    scope = {name for name, row in accession_rows.items() if row["record_status"] == "newly reported"}
    if len(scope) != 10:
        raise SystemExit("expected 10 newly reported records, found %d" % len(scope))
    report, total_removed = [], 0

    for name, seq in seqs.items():
        if name not in scope or name in KNOWN_UNTRIMMED:
            continue
        d = depth.get(name)
        if d is None:
            raise SystemExit("no depth for %s" % name)
        if len(d) != len(seq):
            raise SystemExit("depth length %d != sequence length %d for %s"
                             % (len(d), len(seq), name))

        lo, hi = covered_span(d)
        cut5, cut3 = lo, len(seq) - hi
        kept = seq[lo:hi]

        interval = JUNCTION_INTERVALS.get(name)
        if interval is not None:
            if cut5 or cut3:
                raise SystemExit("unexpected zero-depth trim on %s" % name)
            if len(seq) != 1522:
                raise ValueError("curated junction input length changed")
            start, end = interval
            lo, hi = start - 1, end
            cut5, cut3 = lo, len(seq) - hi
            kept = seq[lo:hi]

        if cut5 or cut3:
            total_removed += cut5 + cut3
            report.append((name, len(seq), len(kept), cut5, cut3,
                           "curated_junction" if interval else "zero_coverage"))
        reason = "curated_junction" if interval else ("zero_coverage" if cut5 or cut3 else "none")
        intervals[name] = (lo + 1, hi, reason)
        seqs[name] = kept

    if len(seqs) != 41 or len(report) != 6 or total_removed != 532 or sum(map(len, seqs.values())) != 73361:
        raise ValueError("correction totals differ from 41 records / six corrected / 532 removed / 73361 nt")
    return seqs, intervals, report


def main(fasta_in, depth_in, accessions_in, fasta_out):
    from pathlib import Path
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from final_data_io import read_fasta as strict_fasta, read_depth as strict_depth, read_tsv
    if Path(fasta_out).resolve() in {Path(x).resolve() for x in (fasta_in, depth_in, accessions_in)}:
        raise ValueError("output must not overwrite an input")
    source = strict_fasta(fasta_in)
    depths = strict_depth(depth_in, {k: len(v) for k, v in source.items()})
    accessions = read_tsv(accessions_in, "group_id")
    seqs, _, report = correct_sequences(source, depths, accessions)
    total_removed = sum(r[3] + r[4] for r in report)
    with open(fasta_out, "w") as fh:
        for name in sorted(seqs):
            fh.write(">%s\n" % name)
            for i in range(0, len(seqs[name]), 70):
                fh.write(seqs[name][i:i + 70] + "\n")

    for row in sorted(report, key=lambda r: -(r[3] + r[4])):
        print("%-40s %5d -> %5d nt  5':%-4d 3':%-4d  %s" % row)
    print("%d sequences corrected, %d nt removed, %d nt in total"
          % (len(report), total_removed, sum(len(s) for s in seqs.values())))


if __name__ == "__main__":
    if len(sys.argv) != 5:
        raise SystemExit(__doc__)
    try:
        main(*sys.argv[1:5])
    except (ValueError, OSError, KeyError) as exc:
        raise SystemExit(str(exc))
