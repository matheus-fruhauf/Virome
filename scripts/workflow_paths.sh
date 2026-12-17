#!/usr/bin/env bash
# Shared path and tool checks for the stage scripts. Sourced, not executed.

virome_fail() { printf 'ERROR: %s\n' "$*" >&2; exit 2; }

virome_init() {
  [[ -n "${VIROME_WORKDIR:-}" ]] || virome_fail \
    'Set VIROME_WORKDIR to the analysis working directory; see docs/REPRODUCTION.md.'
  [[ -d "$VIROME_WORKDIR" ]] || virome_fail "Working directory does not exist: $VIROME_WORKDIR"
  W=$(cd -- "$VIROME_WORKDIR" && pwd)
  SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
  if [[ -n "${VIROME_BIN:-}" ]]; then
    [[ -d "$VIROME_BIN" ]] || virome_fail "VIROME_BIN is not a directory: $VIROME_BIN"
    export PATH="$VIROME_BIN:$PATH"
  fi
  PY="${VIROME_PYTHON:-python3}"
  virome_require_tools "$PY"
}

virome_require_tools() {
  local executable
  for executable in "$@"; do
    command -v "$executable" >/dev/null 2>&1 || virome_fail "Required executable not found: $executable"
  done
}

virome_require_files() {
  local input
  for input in "$@"; do
    [[ -f "$input" && -r "$input" ]] || virome_fail "Required input is missing or unreadable: $input"
  done
}

virome_reads() {
  [[ -n "${VIROME_R1:-}" ]] || virome_fail 'Set VIROME_R1 to the filtered first-read FASTQ file.'
  [[ -n "${VIROME_R2:-}" ]] || virome_fail 'Set VIROME_R2 to the filtered second-read FASTQ file.'
  R1=$VIROME_R1
  R2=$VIROME_R2
  virome_require_files "$R1" "$R2"
}
