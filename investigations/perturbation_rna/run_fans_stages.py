#!/usr/bin/env python
# research/investigations/perturbation_rna/run_fans_stages.py
"""Resume FANS processing in bounded batches and fit provisional/final contrasts."""
from pathlib import Path
from datetime import datetime,timezone
import argparse
import hashlib
import json
import os
import shutil
import subprocess

import pandas as pd
from snapshot_stage import capture
from raw_pipeline import configure_affinity,run_batch

HERE=Path(__file__).resolve().parent
OUT=HERE/"results"
LOGS=HERE/"logs"
PY=Path(os.environ["PY"])
MARINER=Path(os.environ["MARINER"])
CONDA=Path("/home/ubuntu/miniconda3/bin/conda")


def log(message):
    print(datetime.now(timezone.utc).isoformat(),message,flush=True)


def command(argv,name):
    argv=[str(v) for v in argv]
    logfile=LOGS/(name+".log")
    with logfile.open("a") as handle:
        print(datetime.now(timezone.utc).isoformat(),repr(argv),file=handle,flush=True)
        process=subprocess.run(argv,stdout=handle,stderr=handle)
        print(datetime.now(timezone.utc).isoformat(),"exit",process.returncode,file=handle,flush=True)
    if process.returncode:
        raise RuntimeError(f"{name} failed with status {process.returncode}. See {logfile}")


def run_py(script,logname,*args,profile=False):
    prefix=["/usr/bin/time","-v"] if profile else []
    command([*prefix,PY,HERE/script,*args],logname)


def completed(manifest):
    return set(row.run_accession for row in manifest.itertuples(index=False)
               if (OUT/"body_counts"/row.run_accession/"complete.json").is_file())


def analyze(label,complete):
    log(f"{label} RNA analysis on {len(complete)} completed FANS libraries")
    run_py("assemble_body.py",f"assemble_body_{label}")
    run_py("assemble_counts.py",f"assemble_counts_{label}")
    args=["--confirm","etv1"]
    if label=="provisional":
        args.append("--allow-provisional")
    else:
        args.append("top1_2b")
        run_py("control_panel_identification.py",f"control_panel_identification_{label}")
    run_py("build_contrasts.py",f"contrast_membership_{label}",*args)
    membership=OUT/"public_contrast_membership.tsv"
    shutil.copy2(membership,OUT/f"public_contrast_membership_{label}.tsv")
    for measure in ("exon","body","introns"):
        command([CONDA,"run","--no-capture-output","--prefix",MARINER,
                 "Rscript",HERE/"fit_public.R",HERE,"all",measure],
                f"public_fit_{measure}_{label}")
        run_py("full_effects.py",f"full_effects_{measure}_{label}","--measure",measure)
        run_py("full_enrichment.py",f"full_enrichment_{measure}_{label}","--measure",measure)
    for variant in ("sense","noclip"):
        run_py("body_gradients.py",f"raw_fans_gradients_{label}_{variant}","--variant",variant)
    run_py("raw_gradient_bap1_compare.py",f"raw_gradient_bap1_compare_{label}")
    run_py("target_qc.py",f"target_qc_{label}")
    run_py("nominal_pair_qc.py",f"nominal_pair_qc_{label}")
    if label=="provisional":
        for name in ("raw_fans_gene_gradients.tsv.gz","raw_fans_gene_gradients_noclip.tsv.gz",
                     "raw_fans_library_gradients.tsv","raw_fans_library_gradients_noclip.tsv"):
            p=OUT/name
            if p.is_file():
                suffix=".tsv.gz" if name.endswith(".tsv.gz") else ".tsv"
                shutil.copy2(p,OUT/(name.removesuffix(suffix)+"_provisional"+suffix))
    with membership.open("rb") as handle:
        digest=hashlib.file_digest(handle,"sha256").hexdigest()
    marker=OUT/f"fans_{label}_analysis_complete.json"
    required=[OUT/f"full_{measure}_bap1_correlations.tsv" for measure in ("exon","body","introns")]
    required.extend([OUT/"raw_fans_gene_gradients.tsv.gz",OUT/"raw_fans_bap1_gradient_correlations.tsv",
                     OUT/"public_candidate_contrasts.tsv"])
    checks={}
    for path in required:
        assert path.is_file() and path.stat().st_size>0
        with path.open("rb") as handle:
            checks[path.name]=hashlib.file_digest(handle,"sha256").hexdigest()
    partial=marker.with_suffix(".partial")
    snapshot=capture("fans_"+label,checks|{"public_contrast_membership.tsv":digest})
    partial.write_text(json.dumps(dict(libraries=sorted(complete),membership_sha256=digest,
        result_sha256=checks,snapshot=snapshot,completed_utc=datetime.now(timezone.utc).isoformat()),indent=2))
    partial.replace(marker)
    log(f"{label} FANS analysis complete")


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--threads",type=int,default=5)
    parser.add_argument("--batch-size",type=int,default=6)
    parser.add_argument("--max-batches",type=int,default=None,
                        help="Return after this many bounded processing batches and any reached analysis stage")
    parser.add_argument("--pipeline-cores",type=int,default=None,
                        help="Prefetch one accession while aligning another under this total CPU affinity cap")
    parser.add_argument("--no-provisional",action="store_true")
    args=parser.parse_args()
    if args.max_batches is not None and args.max_batches<1:
        parser.error("--max-batches must be positive")
    if args.pipeline_cores is not None:
        if args.threads>=args.pipeline_cores:
            parser.error("The pipeline needs capacity for decoding alongside alignment")
        log(f"Pipeline CPU affinity {configure_affinity(args.pipeline_cores)}")
    manifest=pd.read_table(OUT/"sample_manifest.tsv")
    manifest=manifest.loc[manifest.assay.eq("FANS")]
    assert len(manifest)==26
    first=set(manifest.loc[manifest.condition.eq("etv1")|
                  (manifest.condition.eq("ctrl")&manifest.rep.le(6)),"run_accession"])
    assert len(first)==12
    batches=0
    while True:
        done=completed(manifest)
        log(f"{len(done)}/26 complete")
        if first.issubset(done) and not (OUT/"fans_provisional_analysis_complete.json").is_file() and not args.no_provisional:
            # If all control candidates are already available, final fitting
            # is preferable to generating a misleading provisional label.
            if len(done)<24:
                analyze("provisional",done)
        if len(done)==26:
            if not (OUT/"fans_confirmed_analysis_complete.json").is_file():
                analyze("confirmed",done)
            break
        if args.max_batches is not None and batches>=args.max_batches:
            log("Bounded invocation complete; restart for the remaining FANS libraries")
            break
        n=min(args.batch_size,26-len(done))
        if not first.issubset(done):
            n=min(n,len(first-done))
        if args.pipeline_cores is None:
            run_py("align_body.py","body_batches","--threads",args.threads,"--max-new",n)
        else:
            run_batch(manifest,done,n,args.threads,run_py,log)
        if len(completed(manifest))!=len(done)+n:
            raise RuntimeError("A body batch returned without the expected checkpoint count")
        batches+=1


if __name__=="__main__":
    main()
