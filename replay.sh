#!/usr/bin/env bash
# Verify the stored files and rerun the three finite checks into a new temporary directory.
set -euo pipefail
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
sha256sum --quiet -c MANIFEST.sha256
printf 'PASS  SHA-256 manifest\n'
out=$(mktemp -d)
printf 'New output is in %s\n' "$out"
# Byte comparisons ignore CR line ends, which Windows Python writes.
for check in check_projection chart_check count_examples; do
    python3 -I -B "code/$check.py" > "$out/$check.log"
    if cmp -s <(tr -d '\r' < "$out/$check.log") <(tr -d '\r' < "results/$check.log"); then
        printf 'PASS  %s\n' "$check"
    else
        printf 'FAIL  %s\n' "$check"
        diff <(tr -d '\r' < "results/$check.log") <(tr -d '\r' < "$out/$check.log") | head -20
        exit 1
    fi
done
printf 'All three outputs match the saved outputs in results/.\n'
