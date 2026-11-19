#!/usr/bin/env bash
# Run a run list with JOBS runs in parallel (default 6) and, optionally, a time
# limit in seconds that replaces the one of the run list. Each run writes its own
# CSV in results/<name>/runs/ and its logs in results/<name>/logs/. The script can
# be stopped and restarted: runs whose CSV already exists are skipped.
#   code/experiments/run.sh code/experiments/runlists/primary_experiments.txt 6       (time limit of the list)
#   code/experiments/run.sh code/experiments/runlists/primary_experiments.txt 6 1200  (1200 s per run)
# Optional environment variables:
#   OUT_DIR   results directory (default results/<name of the run list>)
#   MEM_GB, MEM_MAX, NODEFILE_DIR, MEM_SLICE: memory limits of every run (see run_one.sh)
#   SLICE_MAX global cap of all runs together (MemoryMax of the systemd slice MEM_SLICE,
#             no swap): the per-run scopes are created in that slice
set -euo pipefail
cd "$(dirname "$0")/../.."
RUNLIST=$1
JOBS=${2:-6}
export TIME_LIMIT=${3:-}
NAME=$(basename "$RUNLIST" .txt)
OUT=${OUT_DIR:-results/$NAME}
mkdir -p "$OUT/runs" "$OUT/logs"
[ -x code/build/apsp_solve ] || { echo "Build first: code/experiments/build.sh"; exit 1; }
# Pin the code version of every row to the commit at launch (later commits of
# results or of the paper must not change it); refuse uncommitted code changes.
if [ -z "${APSP_CODE_VERSION:-}" ] && git rev-parse --git-dir > /dev/null 2>&1; then
    APSP_CODE_VERSION=$(git rev-parse --short HEAD)
    [ -n "$(git status --porcelain -- code/src code/tests code/CMakeLists.txt)" ] && APSP_CODE_VERSION+=-dirty
fi
export APSP_CODE_VERSION=${APSP_CODE_VERSION:-}
export MEM_GB=${MEM_GB:-} MEM_MAX=${MEM_MAX:-} NODEFILE_DIR=${NODEFILE_DIR:-} MEM_SLICE=${MEM_SLICE:-}
if [ -n "$NODEFILE_DIR" ]; then mkdir -p "$NODEFILE_DIR"; fi
if [ -n "$MEM_SLICE" ] && [ -n "${SLICE_MAX:-}" ]; then
    systemctl --user set-property --runtime "$MEM_SLICE.slice" "MemoryMax=$SLICE_MAX" MemorySwapMax=0
fi
{ date; hostname; uname -a; lscpu | grep -E 'Model name|^CPU\(s\)|Thread|Core'; free -g | head -2;
  echo "jobs: $JOBS"; echo "time limit: ${TIME_LIMIT:-as in the run list}";
  echo "memory: Gurobi SoftMemLimit ${MEM_GB:-none} GB, per-run cap ${MEM_MAX:-none}, global cap ${SLICE_MAX:-none} (slice ${MEM_SLICE:-none})"; echo "code version: ${APSP_CODE_VERSION:-unknown}"; } \
  >> "$OUT/machine.txt"
echo "$(wc -l < "$RUNLIST") runs, $JOBS in parallel, time limit ${TIME_LIMIT:-as in the run list}, results in $OUT/runs"
xargs -P "$JOBS" -L 1 bash code/experiments/run_one.sh "$OUT" < "$RUNLIST" | tee -a "$OUT/progress.log"
echo "All runs finished. Next: python3 code/experiments/merge.py $NAME"
