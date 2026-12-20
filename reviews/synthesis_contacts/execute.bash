# reviews/synthesis_contacts/execute.bash
# Usage from the project root after sourcing research/code/activate.sh
set -euo pipefail
: "${PY:?Please source research/code/activate.sh first}"
export TMPDIR="$WORK/scratch/synthesis_contacts"
export MPLCONFIGDIR="$TMPDIR/mpl"
export XDG_CACHE_HOME="$TMPDIR/cache"
export ARROW_DEFAULT_MEMORY_POOL=system
mkdir -p "$TMPDIR" "$MPLCONFIGDIR"
cd "$RESEARCH/reviews/synthesis_contacts"
mkdir -p data checks logs results figures
step=${1:?Give a stage log name}
shift
log="logs/$step.log"
if [[ -e "$log" ]]; then echo "$log exists. Use a different run name." >&2; exit 1; fi
{
  printf 'Start UTC %s\n' "$(date -u --iso-8601=seconds)"
  printf 'prefix %s\n' "$PY"
  printf 'command '; printf '%q ' "$@"; echo
  sha256sum code/*.py
  trap 'rc=$?; printf "End UTC %s exit %s\n" "$(date -u --iso-8601=seconds)" "$rc" >> "$log"' EXIT
  "$@"
} > "$log" 2>&1
