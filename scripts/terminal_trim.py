#!/usr/bin/env python3
"""Terminal trimming of the consolidated set, in two passes.

1) The common 25-nt tag, matched approximately (up to MAX_MM substitutions) and
   iteratively, because terminal copies of the tag differ by 1 nt and escape an
   exact search.
2) Terminal extensions below MIN_DEPTH (5x per base). This threshold is
   distinct from the 10x mean-depth inclusion criterion.

Usage: terminal_trim.py <polished.fasta> <depth.tsv> <out.fasta> <decisions.tsv>
"""
import csv, collections, hashlib, sys, argparse
from pathlib import Path

FORWARD = "TGGTGTGTTGGGTGTGTTTCTGAAG"
REVERSE = "CTTCAGAAACACACCCAACACACCA"
MAX_MM = 3          # substitutions tolerated in the terminal copy of the tag
WINDOW = 10         # terminal slack within which the tag may start
MIN_DEPTH = 5       # single terminal depth threshold, identical for all records
INTERNAL_SCAN = 300

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('polished_fasta', type=Path)
parser.add_argument('depth_tsv', type=Path)
parser.add_argument('output_fasta', type=Path)
parser.add_argument('decisions_tsv', type=Path)
args = parser.parse_args()
src, depth_tsv, out, dec = args.polished_fasta, args.depth_tsv, args.output_fasta, args.decisions_tsv
if not src.is_file() or not depth_tsv.is_file():
    parser.error('Polished FASTA and per-base depth input must exist')

def read_fasta(p):
    rec, n, buf = [], None, []
    for line in p.open(encoding="utf-8"):
        line = line.strip()
        if not line: continue
        if line.startswith(">"):
            if n: rec.append((n, "".join(buf).upper()))
            n, buf = line[1:].split()[0], []
        else: buf.append(line)
    if n: rec.append((n, "".join(buf).upper()))
    return rec

def mism(a, b):
    return sum(1 for x, y in zip(a, b) if x != y) if len(a) == len(b) else 10**6

def approx_positions(seq, motif):
    """0-based starts of occurrences with <=MAX_MM substitutions."""
    n = len(motif)
    return [i for i in range(len(seq) - n + 1) if mism(seq[i:i+n], motif) <= MAX_MM]

depth = collections.defaultdict(list)
for line in depth_tsv.open(encoding="utf-8"):
    c, p, d = line.rstrip("\n").split("\t")
    depth[c].append(int(d))

rows, kept = [], []
for cid, seq in read_fasta(src):
    d = depth.get(cid, [])
    if d and len(d) != len(seq):
        raise SystemExit("depth length mismatch for %s: %d vs %d" % (cid, len(d), len(seq)))
    lo, hi = 0, len(seq)   # retained window, half-open

    # The two passes alternate until stable: removing an uncovered terminus can
    # make a previously internal tag terminal, and the reverse.
    tag5 = tag3 = dep5 = dep3 = 0
    for _ in range(20):
        moved = False
        # pass 1: terminal tag at both ends
        for i in approx_positions(seq[lo:min(lo + WINDOW + len(FORWARD), hi)], FORWARD):
            if i <= WINDOW:
                cut = i + len(FORWARD); lo += cut; tag5 += cut; moved = True; break
        tailstart = max(lo, hi - WINDOW - len(REVERSE))
        for i in approx_positions(seq[tailstart:hi], REVERSE):
            start = tailstart + i
            if start + len(REVERSE) >= hi - WINDOW:
                cut = hi - start; hi -= cut; tag3 += cut; moved = True; break
        # pass 2: terminal extension below MIN_DEPTH
        if d:
            while lo < hi and d[lo] < MIN_DEPTH: lo += 1; dep5 += 1; moved = True
            while hi > lo and d[hi - 1] < MIN_DEPTH: hi -= 1; dep3 += 1; moved = True
        if not moved: break

    corrected = seq[lo:hi]
    # safeguard: no copy of the tag remains at either terminus, not even approximate
    for side, seg, motif in (("5p", corrected[:len(FORWARD) + WINDOW], FORWARD),
                             ("3p", corrected[-(len(REVERSE) + WINDOW):], REVERSE)):
        if any(mism(seg[i:i+len(motif)], motif) <= MAX_MM for i in range(max(1, len(seg) - len(motif) + 1))):
            raise SystemExit("terminal motif remains in %s (%s)" % (cid, side))

    flags = []
    f_int = [p for p in approx_positions(corrected, FORWARD) if p < INTERNAL_SCAN or p > len(corrected) - INTERNAL_SCAN]
    r_int = [p for p in approx_positions(corrected, REVERSE) if p < INTERNAL_SCAN or p > len(corrected) - INTERNAL_SCAN]
    if f_int: flags.append("internal_forward_motif")
    if r_int: flags.append("internal_reverse_motif")
    dsub = d[lo:hi] if d else []
    # An internal coverage drop is recorded in the min_depth_retained column.

    kept.append((cid, corrected))
    rows.append(dict(consensus_id=cid, polished_length_nt=len(seq),
        trim_5prime_tag_nt=tag5, trim_3prime_tag_nt=tag3,
        trim_5prime_lowdepth_nt=dep5, trim_3prime_lowdepth_nt=dep3,
        trim_5prime_total_nt=lo, trim_3prime_total_nt=len(seq) - hi,
        corrected_length_nt=len(corrected),
        min_depth_retained=min(dsub) if dsub else "",
        mean_depth_retained="%.3f" % (sum(dsub) / len(dsub)) if dsub else "",
        internal_forward_1based=",".join(str(p + 1) for p in f_int),
        internal_reverse_1based=",".join(str(p + 1) for p in r_int),
        manual_review="|".join(flags),
        corrected_sha256=hashlib.sha256(corrected.encode()).hexdigest()))

with out.open("w", encoding="utf-8") as h:
    for cid, s in kept:
        h.write(">%s\n" % cid)
        for i in range(0, len(s), 80): h.write(s[i:i+80] + "\n")
with dec.open("w", encoding="utf-8", newline="") as h:
    w = csv.DictWriter(h, fieldnames=rows[0].keys(), delimiter="\t", lineterminator="\n")
    w.writeheader(); w.writerows(rows)

print("sequences=%d" % len(rows))
print("tag_removed_5p=%d  tag_removed_3p=%d" % (sum(1 for r in rows if r["trim_5prime_tag_nt"]), sum(1 for r in rows if r["trim_3prime_tag_nt"])))
print("low_depth_removed_5p=%d (%d nt)  3p=%d (%d nt)" % (
    sum(1 for r in rows if r["trim_5prime_lowdepth_nt"]), sum(r["trim_5prime_lowdepth_nt"] for r in rows),
    sum(1 for r in rows if r["trim_3prime_lowdepth_nt"]), sum(r["trim_3prime_lowdepth_nt"] for r in rows)))
print("total_nt_removed=%d" % sum(r["trim_5prime_total_nt"] + r["trim_3prime_total_nt"] for r in rows))
print("flagged_for_review=%d" % sum(1 for r in rows if r["manual_review"]))
for r in rows:
    if r["manual_review"]:
        print("  %-42s %s  fw=%s rv=%s minDP=%s" % (r["consensus_id"][20:], r["manual_review"],
              r["internal_forward_1based"] or "-", r["internal_reverse_1based"] or "-", r["min_depth_retained"]))
