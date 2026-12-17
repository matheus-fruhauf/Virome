#!/usr/bin/env python3
"""Validate final all-versus-all BLASTN output under the operational 85/95 rule.

Expected headerless columns, in order:
qseqid sseqid pident qlen slen length qstart qend sstart send bitscore qcovs

The identity is the maximum of the highest-bitscore HSP identities in the two
directions. Coverage is BLAST's integer qcovs for the shorter sequence. This is
the operational grouping rule rather than average nucleotide identity.
Equal-length pairs use the lexicographically smaller ID as query, making the
tie deterministic. The check requires a full self-hit for every input sequence,
so an empty or incomplete search cannot pass. A failure names the redundant
pairs and modifies no data.
"""
import argparse
import csv
import math
from pathlib import Path


def fasta_lengths(path):
    lengths = {}
    current = None
    with Path(path).open(encoding='utf-8') as handle:
        for number, line in enumerate(handle, 1):
            line = line.strip()
            if not line:
                continue
            if line.startswith('>'):
                current = line[1:].split()[0] if line[1:].strip() else ''
                if not current or current in lengths:
                    raise ValueError(f'Invalid or duplicate FASTA identifier at line {number}')
                lengths[current] = 0
            elif current is None:
                raise ValueError(f'Sequence before FASTA identifier at line {number}')
            else:
                lengths[current] += len(line)
    if not lengths or any(n == 0 for n in lengths.values()):
        raise ValueError('FASTA must contain at least one nonempty sequence')
    return lengths


def check(fasta, blast_table):
    lengths = fasta_lengths(fasta)
    directional, self_hits = {}, set()
    with Path(blast_table).open(encoding='utf-8', newline='') as handle:
        for line_no, row in enumerate(csv.reader(handle, delimiter='\t'), 1):
            if not row:
                continue
            if len(row) != 12:
                raise ValueError(f'BLAST row {line_no}: expected 12 columns, found {len(row)}')
            q, s = row[:2]
            if q not in lengths or s not in lengths:
                raise ValueError(f'BLAST row {line_no}: unknown FASTA identifier {q!r} or {s!r}')
            pid, bits, cov = float(row[2]), float(row[10]), float(row[11])
            qlen, slen, aln, qs, qe, ss, se = map(int, row[3:10])
            if (qlen != lengths[q] or slen != lengths[s] or aln <= 0
                    or not all(math.isfinite(x) for x in (pid, bits, cov))
                    or not 0 <= pid <= 100 or not 0 <= cov <= 100
                    or not cov.is_integer() or bits < 0
                    or not all(1 <= x <= qlen for x in (qs, qe))
                    or not all(1 <= x <= slen for x in (ss, se))):
                raise ValueError(f'BLAST row {line_no}: invalid numeric fields or length mismatch')
            if q == s:
                if pid == 100 and cov == 100 and aln == qlen:
                    self_hits.add(q)
                continue
            previous = directional.get((q, s))
            if previous is None or bits > previous[1]:
                directional[(q, s)] = (pid, bits, cov)
    missing = sorted(set(lengths) - self_hits)
    if missing:
        raise ValueError('Missing full self-hits; search cannot be validated: ' + ', '.join(missing))
    violations = []
    for a, b in sorted({tuple(sorted(pair)) for pair in directional}):
        shorter, longer = sorted((a, b), key=lambda name: (lengths[name], name))
        sh = directional.get((shorter, longer))
        coverage = sh[2] if sh is not None else 0
        identity = max(directional[pair][0] for pair in ((a, b), (b, a)) if pair in directional)
        if coverage >= 85 and identity >= 95:
            violations.append(dict(shorter=shorter, longer=longer,
                                   shorter_length_nt=lengths[shorter],
                                   shorter_qcovs_percent=f'{coverage:.0f}',
                                   best_directional_hsp_identity_percent=f'{identity:.3f}'))
    return len(lengths), violations


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('fasta', type=Path)
    parser.add_argument('blast_table', type=Path)
    parser.add_argument('--report', type=Path, help='TSV of qualifying duplicate pairs (header only if none)')
    args = parser.parse_args()
    try:
        count, violations = check(args.fasta, args.blast_table)
    except (OSError, ValueError) as exc:
        parser.exit(2, f'ERROR: {exc}\n')
    if args.report:
        fields = ['shorter', 'longer', 'shorter_length_nt', 'shorter_qcovs_percent',
                  'best_directional_hsp_identity_percent']
        with args.report.open('w', encoding='utf-8', newline='') as handle:
            writer = csv.DictWriter(handle, fieldnames=fields, delimiter='\t', lineterminator='\n')
            writer.writeheader()
            writer.writerows(violations)
    if violations:
        for row in violations:
            print(f"FAIL {row['shorter']} / {row['longer']}: "
                  f"qcovs={row['shorter_qcovs_percent']}%, "
                  f"identity={row['best_directional_hsp_identity_percent']}%")
        parser.exit(1, f'{len(violations)} pair(s) satisfy the operational 85/95 rule.\n')
    print(f'Final dereplication check passed for {count} sequences with complete self-hits.')


if __name__ == '__main__':
    main()
