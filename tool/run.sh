#!/usr/bin/env bash
set -euo pipefail
HERE=$(cd -- "$(dirname -- "$0")" && pwd)
if [[ $# -lt 2 ]]; then
  echo "usage: run.sh <in.fasta> <out.afa> <threads>" >&2
  exit 1
fi
mkdir -p -- "$(dirname -- "$2")"
if [[ ! -x "$HERE/aligner" ]]; then
  "$HERE/build.sh"
fi
export OMP_THREAD_LIMIT="${3:-1}"
if "$HERE/aligner" "$1" "$2" "${3:-1}"; then
  exit 0
fi
exec python3 "$HERE/fallback.py" "$1" "$2"
