#!/usr/bin/env bash
# Check the distributed checkpoint tables and final data.
set -euo pipefail
repo_root=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
exec "${VIROME_PYTHON:-python3}" -I "$repo_root/scripts/verify_repository.py" "$@"
