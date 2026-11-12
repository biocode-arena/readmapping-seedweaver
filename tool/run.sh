#!/usr/bin/env bash
set -euo pipefail
HERE=$(cd -- "$(dirname -- "$0")" && pwd)
if [[ $# -ne 4 ]]; then
    echo "Usage: $0 reference.fa manifest.tsv output.sam threads" >&2
    exit 2
fi
if [[ ! -x "$HERE/map" ]]; then
    "$HERE/build.sh"
fi
exec python3 "$HERE/launch.py" "$@"
