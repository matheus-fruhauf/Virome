#!/usr/bin/env python3
"""Supplementary Figure S2: per-base depth of the two focal genomes.

Per-base MAPQ >= 20 depth, flipped to the deposited orientation, for the two
sequences the manuscript discusses. Internal group identifiers are omitted, the
figure is set in Arial and the caption is left to the legend text.

Run with -I: coverage_maps_supplementary.py --output-dir /path/to/plots
Uses the distributed depth file and retained-span manifest unless overridden.
"""
import os, argparse, runpy
from pathlib import Path

_repo = Path(__file__).resolve().parent.parent
_parser = argparse.ArgumentParser(description=__doc__)
_parser.add_argument('--depth', type=Path, default=_repo / 'data/results/final_mapping.mapq20.depth.tsv')
_parser.add_argument('--manifest', type=Path, default=_repo / 'data/provenance/final_sequence_manifest.tsv')
_parser.add_argument('--output-dir', type=Path, required=True)
_parser.add_argument('--font-dir', type=Path, help='Optional directory containing arial.ttf / arialbd.ttf')
_args = _parser.parse_args()
DEPTH, MANIFEST, OUT = str(_args.depth), str(_args.manifest), str(_args.output_dir)
_coverage = runpy.run_path(str(Path(__file__).with_name('coverage_inputs.py')))
import matplotlib
matplotlib.use('Agg')
from matplotlib import font_manager
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

if _args.font_dir:
    if not _args.font_dir.is_dir():
        _parser.error('--font-dir does not exist')
    for f in ('arial.ttf', 'arialbd.ttf'):
        p = _args.font_dir / f
        if p.is_file():
            font_manager.fontManager.addfont(str(p))
try:
    font_manager.findfont(font_manager.FontProperties(family='Arial'), fallback_to_default=False)
    _font = 'Arial'
except ValueError:
    _font = 'DejaVu Sans'
plt.rcParams.update({'font.family': _font, 'svg.fonttype': 'none', 'pdf.fonttype': 42})

FILL, EDGE, ACCENT, WARN = '#9ec5e8', '#2b6ca3', '#b3261e', '#e8a33d'

# coordinates from 11_ncbi_submission/features.tbl, deposited orientation
PANELS = [
    ('grp_06', 'A', 'Densovirus genome related to Culex pipiens densovirus 3 (REF NCBI, 3,378 nt)',
     [(15, 2396, 'NS1 (793 aa)', '#2b6ca3'),
      (91, 1185, 'NS2 (364 aa)', '#5a9bd4'),
      (2282, 3355, 'Capsid (357 aa)', '#7fb069'),
      # 759-aa tree marker SAMPLE_CpDV3_NODE_976_NS1 = NS1 aa 35-793 (exact match)
      (117, 2393, 'NS1 region used in the phylogeny (759 aa)', ACCENT)]),
    ('grp_02', 'B', 'Picorna-like virus genome related to Hubei picorna-like virus 62 (REF NCBI, 9,008 nt)',
     [(36, 8771, 'Polyprotein (2,911 aa)', '#2b6ca3'),
      (4482, 5465, 'RdRP region used in the phylogeny (328 aa)', ACCENT)]),
]

keys = [k for k, *_ in PANELS]
depth = _coverage['load_depth_by_group'](DEPTH, MANIFEST, keys)

fig, grid = plt.subplots(5, 1, figsize=(7.5, 9.6),
                         gridspec_kw={'height_ratios': [3, 0.9, 1.25, 3, 0.65], 'hspace': 0.12})
grid[2].axis('off')  # spacer between panels A and B
for n, (key, letter, title, feats) in enumerate(PANELS):
    ax, tr = grid[3 * n], grid[3 * n + 1]
    d = depth[key]
    xs = range(1, len(d) + 1)
    ys = [v if v > 0 else 0.7 for v in d]  # zero cannot sit on a log axis
    ax.fill_between(xs, 0.7, ys, color=FILL, linewidth=0)
    ax.plot(xs, ys, color=EDGE, lw=0.4)
    ax.axhline(10, color=ACCENT, lw=0.8, ls='--')
    ax.axhline(5, color=WARN, lw=0.8, ls=':')
    ax.set_yscale('log')
    ax.set_ylim(0.6, max(d) * 2.4)
    ax.set_ylabel('Read depth (×)', fontsize=8)
    low = sum(v < 10 for v in d)
    ax.set_title('%s\nMean %s×, minimum %d×, %d bases below 10×'
                 % (title, format(round(sum(d) / len(d), 1), ',.1f'), min(d), low),
                 fontsize=8.2, loc='left', pad=5, linespacing=1.5)
    ax.text(-0.1, 1.2, letter, transform=ax.transAxes, fontsize=11, fontweight='bold')
    ax.grid(axis='y', color='#d8d8d8', lw=0.5)
    ax.set_axisbelow(True)
    ax.tick_params(labelsize=7)
    for s_ in ('top', 'right'):
        ax.spines[s_].set_visible(False)
    # gene track on its own axes, sharing the depth x range
    for a_ in (ax, tr):
        a_.set_xlim(0, len(d))
    for i, (a, b, label, col) in enumerate(feats):
        y = len(feats) - 1 - i
        tr.add_patch(Rectangle((a, y + 0.2), b - a, 0.6, facecolor=col, lw=0))
        wide = (b - a) / len(d) > 0.5
        tr.text((a + b) / 2 if wide else (b + len(d) * 0.008 if b < len(d) * 0.72 else a - len(d) * 0.008),
                y + 0.5, label, ha='center' if wide else ('left' if b < len(d) * 0.72 else 'right'),
                va='center', fontsize=6.6, color='white' if wide else col,
                fontweight='bold' if wide else 'normal')
    tr.set_ylim(0, len(feats))
    tr.set_yticks([])
    for s_ in ('top', 'right', 'left'):
        tr.spines[s_].set_visible(False)
    tr.tick_params(labelsize=7)
    tr.set_xlabel('Position (nt)', fontsize=8)
    ax.set_xticklabels([])
fig.subplots_adjust(left=0.1, right=0.98, top=0.955, bottom=0.27)

LEGEND = (
    'Per-base read depth of the two focal genomes. Read pairs trimmed and quality-filtered with '
    'fastp v1.3.5 were mapped competitively against the 41 consolidated sequences with Bowtie2 v2.5.5 '
    'in end-to-end mode (--very-sensitive). Primary alignments with MAPQ ≥ 20 were selected with '
    'SAMtools v1.23.1 (view -q 20 -F 2308), and per-base depth was read from that alignment with '
    'samtools depth -aa, so positions with no coverage are included. '
    '(A) Densovirus genome related to Culex pipiens densovirus 3. (B) Picorna-like virus '
    'genome related to Hubei picorna-like virus 62. Depth is shown on a logarithmic scale. The dashed '
    'red line marks the 10× mean-depth inclusion threshold. The dotted amber line marks the 5× per-base '
    'threshold used to trim the termini. Coding regions are drawn below each panel in the orientation '
    'of the deposited sequence. The red bars mark the regions used in the phylogenies, NS1 amino acids '
    '35 to 793 in A and the 328-aa RdRP region in B. A depth of zero is drawn at 0.7× so that it '
    'remains visible on the logarithmic axis.')
import textwrap
fig.text(0.02, 0.20, 'Supplementary Figure S2.', fontsize=8.5, fontweight='bold', va='top')
fig.text(0.02, 0.178, textwrap.fill(LEGEND, 128), fontsize=8, va='top', linespacing=1.45)

os.makedirs(OUT, exist_ok=True)
for ext in ('png', 'pdf', 'svg'):
    p = os.path.join(OUT, 'Supplementary_Figure_S2_coverage.' + ext)
    fig.savefig(p, dpi=600, bbox_inches='tight', facecolor='white')
    print('wrote', p)
for key, letter, title, feats in PANELS:
    d = depth[key]
    print(letter, len(d), 'mean %.3f' % (sum(d) / len(d)), 'min', min(d), 'max', max(d))
