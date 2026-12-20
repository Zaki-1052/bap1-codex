#!/usr/bin/env bash
# investigations/discordance/code/recover_trees.sh
# One fold per command, deterministic, independent jobs. Do not start a second run on the same tree.
set -euo pipefail
export JOBLIB_MULTIPROCESSING=0
k="$1"
tag="${2:-tree}"
cd "$(dirname "$0")"/..
if [ "$k" = join ]; then
    bash code/run.sh "${tag}_join" code/tree_recovery.py join
else
    printf '%s\n' all local | while read -r set_name; do
        for outcome in adult_T adult_share all_CAC_diff; do
            printf '%s %s %s %s\n' "$set_name" "$outcome" "$k" "$tag"
        done
    done | xargs -P 6 -n 4 bash -c 'bash code/run.sh "${4}_${1}_${2}_${3}" code/tree_recovery.py "$1" "$2" "$3"' _
fi
