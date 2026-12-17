#!/usr/bin/env python3
"""Check the Sanger outputs against the reported S8 and S9 values."""
import csv
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1] / "data/sanger"


def check(ok, message):
    if not ok:
        raise SystemExit(message)


def fasta(name):
    records = {}
    for line in (ROOT / name).read_text().splitlines():
        if not line.strip():
            continue
        if line.startswith('>'):
            key, *parts = line[1:].split()
            check(key not in records, 'Duplicate FASTA ID: ' + key)
            records[key] = [dict(p.split('=', 1) for p in parts), '']
        else:
            records[key][1] += line.strip()
    return records


def table(name):
    with (ROOT / name).open(newline='') as handle:
        return list(csv.DictReader(handle, delimiter='\t'))


def main():
    reads = fasta('Sanger_trimmed_reads_both_primer_pairs.fasta')
    rows = {r['Read']: r for r in table('S9_reads_reported.tsv')}
    check(len(reads) == len(rows) == 24 and set(reads) == set(rows), 'S9/FASTA IDs differ')
    counts = Counter()
    primers = {'CpDV3-384F', 'CpDV3-1007R', 'CpDV3-517F', 'CpDV3-845R'}
    for key, (m, seq) in reads.items():
        r = rows[key]
        check(set(seq.upper()) <= set('ACGTN'), 'Invalid nucleotide: ' + key)
        check(m['primer'] in primers and m['primer'] == r['Sequencing primer'], 'Primer mismatch: ' + key)
        check(int(m['pool']) == int(r['Pool']) and m['strand'] == r['Strand'], 'Pool/strand mismatch: ' + key)
        check(m['sequence_orientation'] == 'reference_forward', 'Unexpected orientation: ' + key)
        check(len(seq) == int(m['len']) == int(r['After target trim (nt)']), 'Length mismatch: ' + key)
        check(m['ref'] == r['Region (OZ333555.1)'], 'Interval mismatch: ' + key)
        check(abs(float(m['meanQ']) - float(r['Mean Q'])) < 1e-5, 'Reported quality mismatch: ' + key)
        check(abs(float(m['id'].rstrip('%')) - float(r['Identity (%)'])) < 1e-5, 'Reported identity mismatch: ' + key)
        counts[(int(m['pool']), m['primer'])] += 1
    check(counts == Counter({(p, q): 2 for p in [23, 26, 27] for q in primers}), 'Unexpected primer/pool counts')
    consensuses = fasta('Sanger_combined_consensuses_both_primer_pairs.fasta')
    rows = {int(r['Pool']): r for r in table('S8_consensus_reported.tsv')}
    check(len(consensuses) == 3 and set(rows) == {23, 26, 27}, 'Unexpected consensus count')
    observed = set()
    for key, (m, seq) in consensuses.items():
        pool = int(m['pool']); r = rows[pool]
        check(pool not in observed, 'Duplicate consensus pool'); observed.add(pool)
        check(len(seq) == int(m['len']) == int(r['Length (nt)']) == 544, 'Consensus length mismatch')
        check(sum(c.upper() in 'ACGT' for c in seq) == int(m['called_nt']) == int(r['Called (nt)']), 'Called-base mismatch')
        check(sum(c in 'ACGT' for c in seq) == int(m['both_strand'].removesuffix('bp')) == int(r['Concordant both-strand (nt)'].split()[0]), 'Case/support count mismatch')
        check(m['primer_pairs'] == 'CpDV3-384F/CpDV3-1007R,CpDV3-517F/CpDV3-845R', 'Consensus primer mismatch')
        check(m['region'] == 'OZ333555.1:424-967', 'Consensus interval mismatch')
    print('PASS: 24 Sanger reads and three 544-nt consensuses agree with reported S8/S9 values')
    print('Scope: identifiers, primers, pools, strands, intervals, lengths and reported values')


if __name__ == '__main__':
    main()
