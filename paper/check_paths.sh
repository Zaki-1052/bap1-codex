#!/usr/bin/env bash
# paper/check_paths.sh
# Test migrations in a disposable copy. Include only files needed by these checks.
set -euo pipefail
source research/code/activate.sh
root="$RESEARCH"
stage=$(mktemp -d "$WORK/scratch/paper_paths_XXXXXXXX")
trap 'rm -r -- "$stage"' EXIT
export RESEARCH="$stage"
export LAB_RS=/data2/rs_256
export JOBLIB_MULTIPROCESSING=0
cd "$root"
for name in investigations/contacts/code investigations/nuclear/panels.py investigations/nuclear/sources.py \
   investigations/nuclear/results/{nature_files,supplements_files,panel_overlap}.tsv \
   investigations/contacts/results/{direction_files,direction_summary,direction_checks,loop_reproduction_source}.tsv \
   reviews/audit_contacts/{test_replay.sh,replay.patch,snapshot.py,category_audit.py,anchors.py,classes.R,overlap.py,refit.R,candidates.py,compare_replay.py} \
   reviews/audit_contacts/{archive/direction_summary.tsv,archive/direction_files.tsv,live/verified.tsv} reviews/final/{panel_recount.R,source_integrity.py} \
   reviews/paper_versions/sources.py code/activate.sh code/core
do
    cp -r --parents "$name" "$stage"
done
cd "$stage"
patch --batch --fuzz=0 -p1 < "$root/paper/current_paths.patch"
"$PY" -Bu reviews/paper_versions/sources.py
cmp reviews/paper_versions/structural_inputs.tsv "$root/reviews/paper_versions/structural_inputs.tsv"
cmp reviews/paper_versions/shared_beds.tsv "$root/reviews/paper_versions/shared_beds.tsv"
echo 'Same structural inputs after rename.'
bash reviews/audit_contacts/test_replay.sh
