#!/usr/bin/env python
# research/investigations/perturbation_rna/raw_prefetch.py
"""Validate and checkpoint one public normalized SRA sample ahead of alignment."""
from pathlib import Path
import argparse
import os
import shutil
import pandas as pd
from align import DATA,LOGS,SCRATCH,sra_pair,report


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--accession",required=True)
    args=parser.parse_args()
    manifest=pd.read_table(DATA/"sample_manifest.tsv")
    extra=DATA/"sample_manifest_background.tsv"
    if extra.is_file():
        manifest=pd.concat([manifest,pd.read_table(extra)],ignore_index=True)
    group=manifest.loc[manifest.run_accession.eq(args.accession)]
    assert len(group)==1
    row=next(group.itertuples(index=False))
    folder=SCRATCH/args.accession
    if (folder/"alignment_body_ready.json").is_file():
        report(args.accession,"verified STAR body checkpoint already available")
        return
    if (DATA/"body_counts"/args.accession/"complete.json").is_file() or (
        row.assay!="FANS" and (DATA/"star"/args.accession/"complete.json").is_file()):
        report(args.accession,"completed count checkpoint already available")
        return
    folder.mkdir(parents=True,exist_ok=True)
    if not (folder/"verified_decode.json").is_file():
        reserve=50*1024**3
        decode_peak=row.archive_size+3*row.fastq_size
        if shutil.disk_usage(folder).free<reserve+decode_peak:
            raise RuntimeError(f"Insufficient shared disk reserve for prefetch of {args.accession}")
    os.environ["TMPDIR"]=str(folder)
    os.environ["XDG_CACHE_HOME"]=str(folder/"cache")
    os.environ["NCBI_SETTINGS"]=str(folder/"ncbi_settings")
    with (LOGS/f"{args.accession}_prefetch.log").open("a") as log:
        paths,qc=sra_pair(row,folder,log)
        assert len(paths)==2 and qc["pairs"]==row.spots
        assert (folder/"verified_decode.json").is_file()
    report(args.accession,"prefetch complete",qc["pairs"],"pairs")


if __name__=="__main__":
    main()
