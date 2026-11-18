#!/usr/bin/env bash
# Reproduce all computational batteries reported in the paper.
# Usage: code/experiments/run_all.sh [parallel jobs]
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
JOBS="${1:-6}"

for battery in primary_experiments extended_experiments svi seed2; do
    bash "$ROOT/code/experiments/run.sh" "$ROOT/code/experiments/runlists/${battery}.txt" "$JOBS"
    python3 "$ROOT/code/experiments/merge.py" "$battery"
done

python3 "$ROOT/code/generate_paper_outputs.py" \
    --results "$ROOT/results" --output "$ROOT/results/paper_outputs"
