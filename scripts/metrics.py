#!/usr/bin/env python3
"""Per-sequence coverage metrics from one competitive mapping, plus the
inclusion test.

Usage: metrics.py <fasta> <remap_dir> <min_mean_depth> <out.tsv> <keep.txt>

Reports, for every sequence: length, mean and median depth, breadth at
>=1x, >=5x, >=10x and >=20x, the number of primary MAPQ>=20 alignments and
the fraction of them that are proper pairs -- the fields MIUViG asks to be
declared alongside the mapper, its mode and the thresholds.

Support class uses the thresholds stated in the Supplementary Methods and is
applied identically to every sequence.
"""
import csv, sys, argparse
from collections import defaultdict

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('fasta')
parser.add_argument('remap_dir')
parser.add_argument('min_mean_depth', type=float)
parser.add_argument('output_tsv')
parser.add_argument('keep_txt')
args = parser.parse_args()
FASTA, RUN, MIN_MEAN, OUT, KEEP = args.fasta, args.remap_dir, args.min_mean_depth, args.output_tsv, args.keep_txt
if MIN_MEAN < 0:
    parser.error('Minimum mean depth must be nonnegative')

lengths, name = {}, None
for line in open(FASTA):
    line = line.strip()
    if line.startswith('>'):
        name = line[1:].split()[0]
        lengths[name] = 0
    elif name:
        lengths[name] += len(line)

depth = defaultdict(list)
for line in open(RUN + '/mapq20.depth.tsv'):
    ref, _, val = line.split('\t')
    depth[ref].append(int(val))

pairs = {}
for line in open(RUN + '/proper_pairs_by_ref.tsv'):
    ref, n, p = line.rstrip('\n').split('\t')
    pairs[ref] = (int(n), int(p or 0))

rows, keep = [], []
for ref in sorted(lengths, key=lambda r: -lengths[r]):
    d = sorted(depth.get(ref) or [0] * lengths[ref])
    n = len(d)
    assert n == lengths[ref], '%s: %d depth rows for %d nt' % (ref, n, lengths[ref])
    mean = sum(d) / n
    median = d[n // 2] if n % 2 else (d[n // 2 - 1] + d[n // 2]) / 2
    b = lambda t: 100.0 * sum(1 for x in d if x >= t) / n
    tot, prop = pairs.get(ref, (0, 0))
    pp = 100.0 * prop / tot if tot else 0.0
    if b(1) >= 95 and b(10) >= 80 and mean >= 10 and pp >= 50:
        cls = 'Strong'
    elif b(1) >= 80 and b(5) >= 50 and mean >= 5:
        cls = 'Moderate'
    else:
        cls = 'Below threshold'
    rows.append(dict(sequence_id=ref, length_nt=n,
                     mean_depth_mapq20='%.3f' % mean,
                     median_depth_mapq20='%.1f' % median,
                     min_depth_mapq20=d[0],
                     breadth_1x_percent='%.2f' % b(1),
                     breadth_5x_percent='%.2f' % b(5),
                     breadth_10x_percent='%.2f' % b(10),
                     breadth_20x_percent='%.2f' % b(20),
                     primary_mapq20_reads=tot,
                     proper_pairs_percent='%.2f' % pp,
                     support_class=cls,
                     passes_min_mean_depth='yes' if mean >= MIN_MEAN else 'no'))
    if mean >= MIN_MEAN:
        keep.append(ref)

with open(OUT, 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter='\t', lineterminator='\n')
    w.writeheader()
    w.writerows(rows)
open(KEEP, 'w').write(''.join(name + '\n' for name in keep))

dropped = [r['sequence_id'] for r in rows if r['passes_min_mean_depth'] == 'no']
print('%d in, %d kept, %d below %.0fx%s' % (
    len(rows), len(keep), len(dropped), MIN_MEAN,
    (': ' + ', '.join(d.split('consensus_')[-1] for d in dropped)) if dropped else ''))
