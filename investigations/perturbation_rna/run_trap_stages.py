#!/usr/bin/env python
# research/investigations/perturbation_rna/run_trap_stages.py
"""Resume separate ribosome-associated public RNA cohorts and explicit fits."""
from pathlib import Path
import argparse
import datetime
import hashlib
import json
import shutil
import pandas as pd
from run_fans_stages import OUT,HERE,CONDA,MARINER,run_py,command,log
from snapshot_stage import capture
from raw_pipeline import configure_affinity,run_batch


def complete(rows):
    return {row.run_accession for row in rows.itertuples(index=False)
            if (OUT/"star"/row.run_accession/"complete.json").is_file()}


def analyze(label,confirmed):
    run_py("assemble_counts.py",f"assemble_counts_{label}")
    run_py("build_contrasts.py",f"contrast_membership_{label}","--confirm","etv1","top1_2b","brd4")
    membership=OUT/"public_contrast_membership.tsv"
    shutil.copy2(membership,OUT/f"public_contrast_membership_{label}.tsv")
    command([CONDA,"run","--no-capture-output","--prefix",MARINER,
             "Rscript",HERE/"fit_public.R",HERE,"all","exon"],f"public_fit_exon_{label}")
    run_py("full_effects.py",f"full_effects_exon_{label}","--measure","exon")
    run_py("full_enrichment.py",f"full_enrichment_exon_{label}","--measure","exon")
    run_py("raw_joint_robustness.py",f"raw_exon_robust_{label}","--measure","exon")
    if label=="TRAP_KD":
        run_py("power_sensitivity.py",f"equal_depth_{label}")
        run_py("core_pooled_normal.py","core_pooled_normal")
    if label!="TRAP_KD":
        run_py("full_effects.py",f"full_exon_with_trap_development_{label}",
               "--measure","exon","--include-trap-development")
        run_py("raw_joint_robustness.py",f"raw_exon_robust_with_trap_development_{label}",
               "--measure","exon","--include-trap-development")
    if label=="TRAP_background":
        run_py("trap_background_checks.py","trap_background_checks")
    run_py("target_qc.py",f"target_qc_{label}")
    with membership.open("rb") as handle:
        digest=hashlib.file_digest(handle,"sha256").hexdigest()
    marker=OUT/f"{label}_analysis_complete.json"
    required=[OUT/"full_exon_bap1_correlations.tsv",OUT/"full_exon_bap1_library_signatures.tsv",
              OUT/"full_exon_external_direct_signatures.tsv",OUT/"public_candidate_contrasts.tsv"]
    if label=="TRAP_background":
        required.append(OUT/"raw_trap_IP_enriched_sensitivity.tsv")
    checks={}
    for path in required:
        assert path.is_file() and path.stat().st_size>0
        with path.open("rb") as handle:
            checks[path.name]=hashlib.file_digest(handle,"sha256").hexdigest()
    partial=marker.with_suffix(".partial")
    snapshot=capture(label,checks|{"public_contrast_membership.tsv":digest})
    partial.write_text(json.dumps(dict(completed_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
       libraries=sorted(confirmed),membership_sha256=digest,result_sha256=checks,snapshot=snapshot),indent=2))
    partial.replace(marker)
    log(f"{label} RNA analysis complete")


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--threads",type=int,default=5)
    parser.add_argument("--batch-size",type=int,default=6)
    parser.add_argument("--max-batches",type=int,default=None,
                        help="Return after this many processing batches and any reached analysis stage")
    parser.add_argument("--pipeline-cores",type=int,default=None,
                        help="Prefetch one accession while aligning another under this total CPU affinity cap")
    args=parser.parse_args()
    if args.max_batches is not None and args.max_batches<1:
        parser.error("--max-batches must be positive")
    if args.pipeline_cores is not None:
        if args.threads>=args.pipeline_cores:
            parser.error("The pipeline needs capacity for decoding alongside alignment")
        log(f"Pipeline CPU affinity {configure_affinity(args.pipeline_cores)}")
    if not (OUT/"fans_confirmed_analysis_complete.json").is_file():
        raise RuntimeError("Finish and review FANS matched contrasts first")
    primary=pd.read_table(OUT/"sample_manifest.tsv")
    extra=pd.read_table(OUT/"sample_manifest_background.tsv")
    manifest=pd.concat([primary,extra],ignore_index=True)
    assert manifest.run_accession.is_unique
    batches=0
    for label,count in (("TRAP_KD",18),("TRAP_CD1",13),("TRAP_background",14)):
        rows=manifest.loc[manifest.assay.eq(label)]
        assert len(rows)==count
        while len(complete(rows))<count:
            if args.max_batches is not None and batches>=args.max_batches:
                log("Bounded invocation complete; restart for the remaining TRAP libraries")
                return
            done=complete(rows)
            n=min(args.batch_size,count-len(done))
            log(f"{label} {len(done)}/{count}")
            if args.pipeline_cores is None:
                run_py("align.py",f"alignment_batches_{label}","--threads",args.threads,
                       "--route","sra","--assay",label,"--max-new",n)
            else:
                run_batch(rows,done,n,args.threads,run_py,log)
            if len(complete(rows))!=len(done)+n:
                raise RuntimeError(f"{label} incomplete batch despite successful wrapper")
            batches+=1
        if not (OUT/f"{label}_analysis_complete.json").is_file():
            analyze(label,complete(rows))


if __name__=="__main__":
    main()
