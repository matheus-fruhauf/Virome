# Phylogeny workflow

The final RdRP and NS1 figures are `figures/Figure_2_RdRP.png` and
`figures/Figure_1_NS1.png`. This document describes the 21-taxon Bayesian RdRP
route implemented in the repository, its inference settings and the input files
it takes.

## RdRP, 21 taxa

```bash
bash scripts/hubei62_mrbayes_21taxa.sh \
  data/phylogeny/RdRP/raw21.faa \
  output/phylogeny/RdRP \
  SAMPLE_Hubei62_NODE_281_RdRP

python3 scripts/render_hubei62_21taxa_article_layout.py \
  output/phylogeny/RdRP/Hubei62_RdRP_21taxa_MrBayes.midpoint_rooted.treefile \
  data/phylogeny/RdRP/labels.tsv \
  output/phylogeny/RdRP/Figure_2_RdRP \
  --support-tree output/phylogeny/RdRP/Hubei62_RdRP_21taxa_MrBayes.con.tre
```

The renderer takes a tab-separated table of tip labels, with the columns
`sequence_id`, `label` and `role` and one row per tip. `sequence_id` matches the
tip name in the tree, `label` is the text drawn beside the tip, and `role` is
`other`, `study` or `reference`, which the renderer draws in black, red and
blue. This table is supplied by the user and is not distributed here.

The first argument is the combined unaligned 21-protein input, including both
study sequences. The runner validates the unique tip count and the sample
identifier before creating any output and requires a new or empty output
directory. The third argument names the study RdRP identifier in the input
file; the default is `SAMPLE_Hubei62_NODE_281_RdRP`.

The runner writes the resolved executables, thread count and Biopython version
to `RUN_SETTINGS.txt`, the alignment crop report to `ALIGNMENT_CROP.txt`, the
NEXUS validation to `NEXUS_VALIDATION.txt`, the rooting validation to
`MIDPOINT_ROOT_VALIDATION.txt` and the average standard deviation of split
frequencies to `SPLIT_FREQUENCY_DIAGNOSTICS.txt`. Convergence is assessed from
the split frequencies, ESS and PSRF values in the MrBayes output; the
configured generation count alone does not establish it.

### Inference settings

- MAFFT L-INS-i, `--localpair --maxiterate 1000`.
- Cropping to the first and last occupied positions of the study RdRP sequence,
  without automated alignment trimming.
- Mixed amino-acid matrix prior, invariant sites and gamma rate variation.
- Two runs of four chains, 1,000,000 generations, sample frequency 100, heating
  parameter 0.2 and 25% relative burn-in, stated identically in `sump` and
  `sumt`.
- Seed and swap seed 20260731, saved branch lengths, an all-compatible
  consensus and eight MPI processes.
- Midpoint rooting applied to a separate display copy only.

`PYTHON_BIN`, `MAFFT_BIN`, `MPIEXEC_BIN` and `MRBAYES_BIN` override executable
locations. `TREE_THREADS` sets the MAFFT thread count, default eight; MrBayes
uses eight MPI processes. `MPI_OVERSUBSCRIBE=0` removes the OpenMPI
`--oversubscribe` launcher flag where it is unsupported.
`scripts/build_rdrp_nexus_ntax.py` rejects empty, ragged or duplicate-identifier
alignments and unsupported symbols.

### Midpoint rooting

`scripts/utils/root_mrbayes_midpoint.py` stores posterior support by unrooted
split before rerooting and reattaches it by the same split afterwards. It
verifies tip names, nontrivial unrooted splits, support values, every pairwise
patristic distance and the total branch length, including after writing and
re-reading the Newick file, and imposes no relationship between PZ822702,
OR871318.1 and the Hubei reference. Midpoint rooting requires finite,
nonnegative branch lengths and a positive tip-to-tip distance. The source
consensus is left unchanged; the display copy carries posterior support and
omits the other MrBayes annotations, which remain in the source file. The
helper takes an optional expected tip count, and the runner requests 21.

### Renderer

`scripts/render_hubei62_21taxa_article_layout.py` retains the input traversal
order and the relative branch lengths. It does not reroot, ladderize or infer
the tree. A support-source tree passed with `--support-tree` must carry the
same tips and the same unrooted topology. Branches and ordinary text are drawn
black, study labels red and the highlighted reference label blue; titles, model
subtitles and explanatory footers are omitted, and the scale bar is explicit.

Defaults are 180 mm width, 9.5 pt label and scale text and 8 pt support text.
PNG output is 300 dpi, with SVG and PDF copies. Label widths determine a single
linear branch-length scale. The split crossed by the display root is labelled
once. A JSON sidecar records the input hashes and the display settings.
Existing outputs are kept unless `--overwrite` is passed.

The label TSV holds one row per tree tip and the columns `sequence_id`, `label`
and `role`. Use role `study` for the two study sequences, `reference` for the
highlighted Hubei picorna-like virus 62 reference and `other` for the remaining
references. The `label` column carries the full display text. Extra or missing
rows stop the renderer.

## NS1, 16 taxa

Supplementary Methods S3.1 specifies RAxML v8.2.12, outgroup MF094135.1,
parsimony and bootstrap seeds 20260730, rapid bootstrap with best-tree search,
automatic amino-acid matrix selection, and the selected JTT+F+GAMMA model with
alpha 0.513.

## Tests

In an environment providing Biopython, Matplotlib and Pillow:

```bash
python3 -m unittest discover -s tests -p 'test_phylogeny.py' -v
```

The tests use synthetic trees and short proteins to check support-preserving
rerooting, split mapping, the NEXUS settings, input validation failures and
figure styling.
