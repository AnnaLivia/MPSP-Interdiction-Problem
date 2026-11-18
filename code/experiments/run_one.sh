#!/usr/bin/env bash
# One run of a run list: run_one.sh OUT_DIR RUN_ID [apsp_solve|mpsp_solve] ARGS...  (called by run.sh)
# The binary token is optional (default apsp_solve), so older run lists work unchanged.
# The token @OUT@ in ARGS is replaced by OUT_DIR (e.g. --dump-big-m @OUT@/dump/ID.csv).
#
# Memory (environment variables, all optional):
#   MEM_GB    Gurobi SoftMemLimit in GB (graceful stop, status MEM_LIMIT) and NodefileStart
#             = 0.6 MEM_GB (node files written to NODEFILE_DIR); empty = no Gurobi limit.
#   MEM_MAX   cgroup cap of the run (systemd-run --user --scope, MemoryMax, no swap), a
#             safety net above MEM_GB; empty = no cgroup. A run killed by the cap is
#             recorded as FAILED (memory cap) in progress.log and in OUT/failed/ID.txt.
#   MEM_SLICE systemd slice of the per-run scopes (global cap set on the slice by run.sh).
OUT=$1; ID=$2; shift 2
BIN=apsp_solve
if [ "${1:-}" = apsp_solve ] || [ "${1:-}" = mpsp_solve ]; then BIN=$1; shift; fi
CSV="$OUT/runs/$ID.csv"
[ -s "$CSV" ] && exit 0                                   # already done: skip
mkdir -p "$OUT/failed" "$OUT/dump"
rm -f "$CSV.tmp" "$OUT/failed/$ID.txt"
ARGS=()
for a in "$@"; do ARGS+=("${a//@OUT@/$OUT}"); done
EXTRA=()                                                  # the last occurrence of an option wins
if [ "$BIN" = apsp_solve ]; then
    [ -n "${TIME_LIMIT:-}" ] && EXTRA+=(--time-limit "$TIME_LIMIT" --big-m-time-limit "$TIME_LIMIT")
    EXTRA+=(--log-dir "$OUT/logs")
    if [ -n "${MEM_GB:-}" ]; then
        EXTRA+=(--gurobi "SoftMemLimit=$MEM_GB" "NodefileStart=$(python3 -c "print(round(0.6*$MEM_GB,3))")")
        [ -n "${NODEFILE_DIR:-}" ] && EXTRA+=("NodefileDir=$NODEFILE_DIR")
    fi
else
    [ -n "${TIME_LIMIT:-}" ] && EXTRA+=(--time-limit "$TIME_LIMIT")
    [ -n "${MEM_GB:-}" ] && EXTRA+=(--mem-limit "$MEM_GB")
    [ -n "${NODEFILE_DIR:-}" ] && EXTRA+=(--nodefile-dir "$NODEFILE_DIR")
fi
WRAP=()
if [ -n "${MEM_MAX:-}" ]; then
    WRAP=(systemd-run --user --scope --quiet -p "MemoryMax=$MEM_MAX" -p MemorySwapMax=0)
    [ -n "${MEM_SLICE:-}" ] && WRAP+=(--slice="$MEM_SLICE")
fi
LOG="$OUT/logs/$ID.out"
"${WRAP[@]}" env OMP_NUM_THREADS=1 nice -n "${NICE:-10}" "code/build/$BIN" "${ARGS[@]}" "${EXTRA[@]}" \
    --summary "$CSV.tmp" > "$LOG" 2>&1
RC=$?
ROWS=0
[ -f "$CSV.tmp" ] && ROWS=$(tail -n +2 "$CSV.tmp" | grep -c . || true)
# Exit codes: apsp_solve 1 = a row with an error (kept); mpsp_solve 2 = not certified
# (TIME_LIMIT / MEM_LIMIT, kept), 1 = ERROR row (kept). 137 = SIGKILL (memory cap).
if [ "$RC" -eq 137 ] || [ "$RC" -eq 9 ]; then
    REASON="killed (exit $RC): memory cap MEM_MAX=${MEM_MAX:-none} (cgroup OOM)"
elif [ "$RC" -ne 0 ] && [ "$ROWS" -eq 0 ]; then
    REASON="exit $RC without a result row"
else
    REASON=""
fi
if [ -z "$REASON" ] && [ "$ROWS" -gt 0 ]; then
    mv "$CSV.tmp" "$CSV"
    echo "$(date '+%F %T') done   $ID"
else
    [ -z "$REASON" ] && REASON="exit $RC, no result row"
    echo "FAILED: $REASON" >> "$LOG"
    echo "$REASON" > "$OUT/failed/$ID.txt"
    [ -f "$CSV.tmp" ] && mv "$CSV.tmp" "$OUT/failed/$ID.partial.csv"
    echo "$(date '+%F %T') FAILED $ID ($REASON; see $LOG)"
fi
exit 0
