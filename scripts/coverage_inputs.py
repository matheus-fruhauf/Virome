#!/usr/bin/env python3
"""Read final-coordinate depth using the retained-span manifest.

Depth is sliced to the retained interval first and then reversed for
negative-strand final records.
"""
import csv
from pathlib import Path


def load_depth_by_group(depth_path, manifest_path, group_keys):
    with Path(manifest_path).open(encoding='utf-8', newline='') as handle:
        rows = list(csv.DictReader(handle, delimiter='\t'))
    matches = {}
    for key in group_keys:
        matching = [row for row in rows if '_' + key + '_' in row['group_id']]
        if len(matching) != 1:
            raise ValueError(f'Expected one retained-span manifest record for {key}; found {len(matching)}')
        matches[key] = matching[0]
    by_id = {row['group_id']: key for key, row in matches.items()}
    depths = {key: [] for key in group_keys}
    with Path(depth_path).open(encoding='utf-8') as handle:
        for line_no, line in enumerate(handle, 1):
            fields = line.rstrip('\n').split('\t')
            if len(fields) != 3:
                raise ValueError(f'Depth row {line_no}: expected three columns')
            reference, position, value = fields
            if reference not in by_id:
                continue
            key = by_id[reference]
            position, value = int(position), int(value)
            if position != len(depths[key]) + 1 or value < 0:
                raise ValueError(f'Depth row {line_no}: out-of-order position or negative depth')
            depths[key].append(value)
    for key, row in matches.items():
        values = depths[key]
        start, end = int(row['retained_start_1based']), int(row['retained_end_1based'])
        if len(values) != int(row['input_length_nt']) or not 1 <= start <= end <= len(values):
            raise ValueError(f'Depth length or retained span differs from manifest for {key}')
        values = values[start - 1:end]
        if len(values) != int(row['final_length_nt']):
            raise ValueError(f'Final depth length differs from manifest for {key}')
        if row['strand'] == '-':
            values.reverse()
        elif row['strand'] != '+':
            raise ValueError(f'Invalid strand in manifest for {key}')
        depths[key] = values
    return depths
