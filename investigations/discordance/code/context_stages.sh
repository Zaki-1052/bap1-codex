#!/usr/bin/env bash
# investigations/discordance/code/context_stages.sh
set -euo pipefail
export JOBLIB_MULTIPROCESSING=0
cd "$(dirname "$0")"/..
tag="${2:-context}"
for screen in 0 1; do
  for train_sex in F M; do
    for outcome in core shape; do
      printf '%s %s %s %s %s\n' "$screen" "$train_sex" "$outcome" "$1" "$tag"
    done
  done
done | xargs -P 8 -n 5 bash -c 'bash code/run.sh "${5}_${1}_${2}_${3}_${4}" code/context_model.py "$1" "$2" "$3" "$4"' _
