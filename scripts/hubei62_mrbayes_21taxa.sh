#!/usr/bin/env bash
# 21-taxon Bayesian RdRP route: MAFFT L-INS-i, cropping to the study sequence,
# MrBayes under the recorded settings, and a midpoint-rooted display copy.
# The combined 21-protein input is passed as the first argument.
set -euo pipefail

usage() {
  cat <<'USAGE'
Usage: bash scripts/hubei62_mrbayes_21taxa.sh RAW21.faa OUTPUT_DIR [SAMPLE_ID]

RAW21.faa must contain the 21 unaligned proteins of the RdRP analysis.
OUTPUT_DIR must be new or empty. The default sample identifier is
SAMPLE_Hubei62_NODE_281_RdRP; pass a third argument to use another one.

Required software on PATH: python3 with Biopython, mafft, mpirun, mb-mpi.
Optional executable overrides: PYTHON_BIN, MAFFT_BIN, MPIEXEC_BIN, MRBAYES_BIN.
TREE_THREADS sets MAFFT threads (default 8); the final MrBayes route uses
eight MPI processes. Set MPI_OVERSUBSCRIBE=0 for launchers without that flag.

See docs/phylogeny_workflow.md for the inference settings and the input files.
USAGE
}

if [[ $# -eq 1 && ( "$1" == "--help" || "$1" == "-h" ) ]]; then
  usage
  exit 0
fi
if [[ $# -lt 2 || $# -gt 3 ]]; then
  usage >&2
  exit 2
fi

ROOT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
PYTHON_BIN="${PYTHON_BIN:-python3}"
MAFFT_BIN="${MAFFT_BIN:-mafft}"
MPIEXEC_BIN="${MPIEXEC_BIN:-mpirun}"
MRBAYES_BIN="${MRBAYES_BIN:-mb-mpi}"
SAMPLE_ID="${3:-SAMPLE_Hubei62_NODE_281_RdRP}"
THREADS="${TREE_THREADS:-8}"
PREFIX="Hubei62_RdRP_21taxa_MrBayes"
if [[ ! "$THREADS" =~ ^[1-9][0-9]*$ ]]; then
  printf 'ERROR: TREE_THREADS must be a positive integer.\n' >&2
  exit 2
fi
if ! command -v "$PYTHON_BIN" >/dev/null 2>&1; then
  printf 'ERROR: Python executable not found: %s\n' "$PYTHON_BIN" >&2
  exit 127
fi

# Validate the input before probing optional software or creating output files.
"$PYTHON_BIN" "$ROOT_DIR/scripts/utils/check_phylogeny_input.py" \
  "$1" --expected-taxa 21 --sample-id "$SAMPLE_ID" >/dev/null
RAW="$("$PYTHON_BIN" -c 'import pathlib,sys; print(pathlib.Path(sys.argv[1]).resolve())' "$1")"
W="$("$PYTHON_BIN" -c 'import pathlib,sys; print(pathlib.Path(sys.argv[1]).resolve())' "$2")"
"$PYTHON_BIN" - "$W" <<'PY'
from pathlib import Path
import sys
target = Path(sys.argv[1])
if target.exists() and (not target.is_dir() or any(target.iterdir())):
    raise SystemExit("ERROR: OUTPUT_DIR must be new or empty; previous results will not be overwritten.")
PY

for program in "$MAFFT_BIN" "$MPIEXEC_BIN" "$MRBAYES_BIN"; do
  if ! command -v "$program" >/dev/null 2>&1; then
    printf 'ERROR: Required executable not found: %s\n' "$program" >&2
    exit 127
  fi
done
# Resolve executable overrides before entering the run directory.
MAFFT_BIN="$("$PYTHON_BIN" -c 'import pathlib,shutil,sys; print(pathlib.Path(shutil.which(sys.argv[1])).resolve())' "$MAFFT_BIN")"
MPIEXEC_BIN="$("$PYTHON_BIN" -c 'import pathlib,shutil,sys; print(pathlib.Path(shutil.which(sys.argv[1])).resolve())' "$MPIEXEC_BIN")"
MRBAYES_BIN="$("$PYTHON_BIN" -c 'import pathlib,shutil,sys; print(pathlib.Path(shutil.which(sys.argv[1])).resolve())' "$MRBAYES_BIN")"
"$PYTHON_BIN" -c 'from Bio import Phylo'

mkdir -p "$W"
cp -- "$RAW" "$W/raw21.faa"
"$PYTHON_BIN" "$ROOT_DIR/scripts/utils/check_phylogeny_input.py" \
  "$W/raw21.faa" --expected-taxa 21 --sample-id "$SAMPLE_ID" > "$W/INPUT_VALIDATION.txt"
{
  printf 'mafft_threads\t%s\nmrbayes_mpi_processes\t8\nsample_id\t%s\n' "$THREADS" "$SAMPLE_ID"
  printf 'mafft_executable\t%s\n' "$(command -v "$MAFFT_BIN")"
  printf 'mrbayes_executable\t%s\n' "$(command -v "$MRBAYES_BIN")"
  printf 'mpiexec_executable\t%s\n' "$(command -v "$MPIEXEC_BIN")"
  "$PYTHON_BIN" -c 'import platform,Bio; print("python_version\t"+platform.python_version()); print("biopython_version\t"+Bio.__version__)'
} > "$W/RUN_SETTINGS.txt"

"$MAFFT_BIN" --localpair --maxiterate 1000 --thread "$THREADS" \
  "$W/raw21.faa" > "$W/mafft.full.faa" 2> "$W/MAFFT.log"
"$PYTHON_BIN" "$ROOT_DIR/scripts/utils/crop_alignment_to_sample.py" \
  "$W/mafft.full.faa" "$SAMPLE_ID" "$W/alignment21.faa" > "$W/ALIGNMENT_CROP.txt"
"$PYTHON_BIN" "$ROOT_DIR/scripts/build_rdrp_nexus_ntax.py" \
  "$W/alignment21.faa" "$W/$PREFIX.nex" "$W/NEXUS_VALIDATION.txt" --expected-taxa 21

MPI_OPTIONS=(-np 8)
if [[ "${MPI_OVERSUBSCRIBE:-1}" == 1 ]]; then
  MPI_OPTIONS+=(--oversubscribe)
fi
(
  cd "$W"
  export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
  "$MPIEXEC_BIN" "${MPI_OPTIONS[@]}" "$MRBAYES_BIN" "$PREFIX.nex" \
    > MrBayes.stdout.log 2> MrBayes.stderr.log
)
"$PYTHON_BIN" "$ROOT_DIR/scripts/utils/root_mrbayes_midpoint.py" \
  "$W/$PREFIX.con.tre" "$W/$PREFIX.midpoint_rooted.treefile" \
  "$W/MIDPOINT_ROOT_VALIDATION.txt" --expected-taxa 21

if grep -E 'Average standard deviation of split frequencies' "$W/MrBayes.stdout.log" \
    > "$W/SPLIT_FREQUENCY_DIAGNOSTICS.txt"; then
  tail -1 "$W/SPLIT_FREQUENCY_DIAGNOSTICS.txt"
else
  printf 'No split-frequency summary was found; inspect the complete MrBayes logs.\n' >&2
fi
printf 'Rooted display copy: %s\n' "$W/$PREFIX.midpoint_rooted.treefile"
printf 'Assess convergence from the split frequencies, ESS and PSRF values in the run outputs.\n'
