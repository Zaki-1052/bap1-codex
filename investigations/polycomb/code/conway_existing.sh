#!/usr/bin/env bash
# investigations/polycomb/code/conway_existing.sh
# Local search for earlier use of the tables, excluding protocols and this new investigation.
set -euo pipefail
cd "$ASTRA_ROOT"
pattern='GSE162739|GSM5315855|GSM5315896|GSM4958832|SRP296576|PRJNA682824|Bap1KO[-_]C91S|Bap1KO[-_]EV[-_]H3K36me2'
projects=(repos/astra-sources repos/mariner_hi-c repos/lab_notes repos/early-modality repos/early-tp repos/sdsc repos/bigwig research)
printf 'Scope %s\n' "${projects[@]}"
printf 'Pattern %s\n' "$pattern"
set +e
rg -il --glob '!**/bioinfo-resources/**' --glob '!**/node_modules/**' --glob '!**/investigations/polycomb/**' --glob '*.{md,txt,py,R,sh,tsv,csv,xml}' --max-filesize 2M --threads 1 "$pattern" "${projects[@]}"
code=$?
set -e
echo "rg exit status $code (1 means no hits)"
[[ $code == 0 || $code == 1 ]]
