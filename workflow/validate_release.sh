#!/usr/bin/env bash
set -euo pipefail

repo_root=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
cd "$repo_root"
export PYTHONDONTWRITEBYTECODE=1

python3 tests/test_core.py -v

for table in results/tables/*.tsv; do
    awk -F '\t' '
        NR == 1 { expected = NF; next }
        NF != expected {
            printf "ERROR: %s line %d has %d fields; expected %d\n", FILENAME, NR, NF, expected > "/dev/stderr"
            exit 1
        }
    ' "$table"
done

if find . -type f \( -name '*.pyc' -o -name '*.pyo' -o -name '.DS_Store' \) | grep -q .; then
    echo "ERROR: generated cache files are present" >&2
    exit 1
fi

echo "release validation passed"
