# investigations/architecture/code/stage.sh
# Execute stages sequentially and preserve status for each. Run in a fresh tree.
set -euo pipefail
source research/investigations/architecture/code/start.sh
for stage in "$@"; do
    path="$A/logs/${stage// /_}.log"
    # Stages are provided explicitly as "scriptname arg1 arg2".
    read -ra parts <<<"$stage"
    echo "start $(date -u) $stage" > "$path"
    "$PY" -u "$A/code/${parts[0]}.py" "${parts[@]:1}" >> "$path" 2>&1 || {
        status=$?
        echo "stop $(date -u) status $status" >> "$path"
        exit "$status"
    }
    echo "stop $(date -u) status 0" >> "$path"
done
