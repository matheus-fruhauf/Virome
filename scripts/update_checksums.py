#!/usr/bin/env python3
"""Refresh the SHA256SUMS.txt file-integrity hashes.

Generated work and output folders, Git internals and Python caches are
excluded. Run scripts/verify.sh afterwards.
"""
import hashlib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
EXCLUDED_DIRS = {'.git', '__pycache__', '.pytest_cache', 'work', 'output', 'outputs'}
EXCLUDED_NAMES = {'SHA256SUMS.txt', '.DS_Store'}


def main():
    lines = []
    for path in sorted(ROOT.rglob('*')):
        rel = path.relative_to(ROOT)
        if (not path.is_file() or path.is_symlink() or
                any(p in EXCLUDED_DIRS for p in rel.parts) or
                path.name in EXCLUDED_NAMES or path.suffix in {'.pyc', '.pyo'}):
            continue
        lines.append(hashlib.sha256(path.read_bytes()).hexdigest() + '  ' + rel.as_posix())
    (ROOT / 'SHA256SUMS.txt').write_text('\n'.join(lines) + '\n', encoding='utf-8')
    print(f'Updated {len(lines)} file-integrity hashes. Run scripts/verify.sh to validate the repository.')


if __name__ == '__main__':
    main()
