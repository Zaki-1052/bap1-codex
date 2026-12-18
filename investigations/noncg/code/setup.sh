# investigations/noncg/code/setup.sh
# Shell functions used for recorded runs, with per-investigation cache and scratch.
source "$(dirname "${BASH_SOURCE[0]}")/../../../code/activate.sh"
export DEST="$RESEARCH/investigations/noncg" RAW="$WORK/retained/noncg" EM="$REPOS/emseq-repo"
export TMPDIR="$WORK/scratch/noncg" MPLCONFIGDIR="$WORK/scratch/noncg/mpl" XDG_CACHE_HOME="$WORK/scratch/noncg/cache"
export PATH="$WORK/environments/astra/bin:$MARINER/bin:$PATH"
export REFFA="${REFFA:-$WORK/reference_data/mm10.fa}"
mkdir -p "$DEST"/{results,figures,logs,records} "$RAW"/pilot "$TMPDIR"/{cache,mpl}
noncg_run () {
    local id="$1" outfile i x s
    shift
    outfile="$DEST/logs/$id.log"
    i=1
    while [[ -e "$outfile" ]]; do
        i=$((i+1))
        outfile="$DEST/logs/${id}_$i.log"
    done
    printf 'Log %s\n' "$outfile"
    (
        date -u
        printf 'Call '
        printf '%q ' "$@"
        printf '\n'
        for x in "$@"; do
            if [[ -f "$x" && "$x" == "$DEST"/code/* ]]; then
                sha256sum "$x"
            fi
        done
        if "$@"; then s=0; else s="$?"; fi
        date -u
        printf 'Exit %s\n' "$s"
        exit "$s"
    ) > "$outfile" 2>&1
}
