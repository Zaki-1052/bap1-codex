#!/usr/bin/env bash
# environments/segmentation.sh
# Use the private Bioconductor 3.20 installation with a separate writable library for this analysis.
set -euo pipefail
source "$(dirname "$0")/../code/activate.sh"
new="$WORK/environments/segmentation-R"
downloads="$WORK/downloads/segmentation-R"
mkdir -p "$new" "$downloads" "$WORK/scratch/segmentation-R"
export R_LIBS_USER="$new:$R_LIBS_USER" PATH="$MARINER/bin:$PATH"
export TMPDIR="$WORK/scratch/segmentation-R" MAKEFLAGS=-j2
cd "$TMPDIR"
while IFS=$'\t' read -r name version md5 source_url; do
    if [[ $name == name ]]; then continue; fi
    file="$downloads/$name"_"$version".tar.gz
    if [[ ! -e $file ]]; then
        curl --fail --silent --show-error --location --retry 3 --max-time 300 \
            --output "$file.new" "$source_url/$name"_"$version".tar.gz
        mv "$file.new" "$file"
    fi
    echo "$md5  $file" | md5sum --check
    sha256sum "$file"
    if [[ ! -e "$new/$name/DESCRIPTION" ]]; then
        "$MARINER/bin/R" CMD INSTALL --library="$new" "$file"
    fi
    "$MARINER/bin/Rscript" --vanilla -e "stopifnot(packageVersion('$name')=='$version')"
done < "$RESEARCH/environments/segmentation.tsv"
"$MARINER/bin/Rscript" --vanilla -e 'library(MethylSeekR); print(find.package("MethylSeekR"));print(segmentUMRsLMRs);print(sessionInfo())'
