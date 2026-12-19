# investigations/nsd_check/run.sh
# Run from the workspace root with bash research/investigations/nsd_check/run.sh
set -euo pipefail
source research/code/activate.sh
export TMPDIR="$WORK/scratch/nsd_check" POLARS_MAX_THREADS=2
export XDG_CACHE_HOME="$TMPDIR" PIP_CACHE_DIR="$TMPDIR" MPLCONFIGDIR="$TMPDIR"
cd "$RESEARCH/investigations/nsd_check"
mkdir -p logs results "$TMPDIR" "$WORK/retained/nsd_check"
for stage in "$@"; do
    test -f "$stage.py"
    log="logs/$stage.log"
    if test -e "$log"; then
        i=1
        while test -e "logs/${stage}_$i.log"; do i=$((i+1)); done
        mv "$log" "logs/${stage}_$i.log"
    fi
    {
      date -u
      printf '%q ' "$PY" -u "$stage.py"
      echo
      sha256sum "$stage.py"
      status=0
      "$PY" -u "$stage.py" || status=$?
      echo "exit $status"
      date -u
      exit "$status"
    } 2>&1 | tee "$log"
done
