#!/usr/bin/env bash
# environments/current.sh
# Capture visible package names, builds, and locations without channels or credentials.
set -euo pipefail
source "$(dirname "$0")/../code/activate.sh"
out="${1:-$RESEARCH/environments/verified}"
mkdir -p "$out"
date -u
uname -sm
for program in "$PY" "$WORK/environments/evoc_strands/bin/python" "$MARINER/bin/python"
do
  name=$(basename "$(dirname "$(dirname "$program")")")
  "$program" --version
  "$program" -m pip list --format=freeze --disable-pip-version-check > "$out/$name.txt"
  if [[ $name != mariner_env ]]; then "$program" -m pip check; fi
done
"$PY" - "$out" <<'PY'
import json,sys,os
from pathlib import Path
for prefix in ['astra','mariner_env']:
    d=Path(os.environ['WORK'])/'environments'/prefix/'conda-meta'
    assert d.is_dir()
    packages=[json.loads(f.read_text()) for f in sorted(d.glob('*.json'))]
    assert len(packages) and len({p['name'] for p in packages})==len(packages)
    (Path(sys.argv[1])/(prefix+'_conda.tsv')).write_text('name\tversion\tbuild\tsubdir\n'+''.join(
       '\t'.join(str(v[k]) for k in ('name','version','build','subdir'))+'\n' for v in packages))
    print(prefix,len(packages),'conda packages')
PY
"$MARINER/bin/Rscript" --vanilla - "$out" <<'RS'
out <- commandArgs(trailingOnly=TRUE)[1]
print(.libPaths())
print(sessionInfo())
p <- as.data.frame(installed.packages(noCache=TRUE)[,c("Package","Version","LibPath","Built")])
write.table(p,file.path(out,"active_R.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
for(pkg in c("mariner","edgeR","GenomicRanges","BSgenome.Mmusculus.UCSC.mm10")) {
    cat(pkg,as.character(packageVersion(pkg)),find.package(pkg),"\n")
}
stopifnot(startsWith(find.package("mariner"),Sys.getenv("MARINER")),packageVersion("mariner")=="1.9.1")
RS
R_LIBS_USER="$WORK/environments/segmentation-R:$R_LIBS_USER" "$MARINER/bin/Rscript" --vanilla - "$out" <<'RS'
out <- commandArgs(trailingOnly=TRUE)[1]
lib <- file.path(Sys.getenv("WORK"),"environments/segmentation-R")
p <- as.data.frame(installed.packages(lib.loc=lib,noCache=TRUE)[,c("Package","Version","LibPath","Built")])
write.table(p,file.path(out,"segmentation_R.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
cat("MethylSeekR",as.character(packageVersion("MethylSeekR")),find.package("MethylSeekR"),"\n")
RS
mkdir -p "$WORK/scratch/version_empty_user"
sha256sum "$RESEARCH/environments/other_R.R"
for env_name in cleave diffHiC R_env R_pg
do
  R_LIBS_USER="$WORK/scratch/version_empty_user" env -u R_LIBS_SITE conda run --prefix "${LAB_ENVS:-/home/ubuntu/miniconda3/envs}/$env_name" \
    Rscript --vanilla "$RESEARCH/environments/other_R.R" "$out" "$env_name"
done
wc -l "$out"/*
date -u
