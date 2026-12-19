#!/usr/bin/env python
# research/investigations/perturbation_rna/align_body.py
"""Count independent FANS exon RNA, whole gene bodies, and intronic ranges per library."""
from pathlib import Path
import argparse
import json
import os
import shutil
import subprocess
import numpy as np
import pandas as pd
import shlex
from scipy.stats import pearsonr

from align import (DATA, LOGS, SCRATCH, INDEX, ENV, CONDA, report, sra_pair,
                   first_pairs, parse_star_log, verify_counts, sha256_file, order,check_disk_reserve)

COUNTER = Path("/home/ubuntu/miniconda3/envs/cleave")
FC = [CONDA, "run", "--no-capture-output", "--prefix", COUNTER, "featureCounts"]
ANNOTATION = DATA / "body_annotation"
PARENT_INTRON = Path(os.environ["WORK"])/"retained/long_genes/intron_pairs"
PARENT_SAF = PARENT_INTRON.parent/"intron.saf"
PARENT_COUNT_HASH="9d03fac3141c5a2a228fe6066c33ce83fdc4fd1d1c23123f9046423221a4eaee"
PARENT_SAF_HASH="43aee58a2e427b47203ebeb7272d2cd473582957e6ca954f542f552a237bf6e8"
STAR_FILES = ["Log.out", "Log.final.out", "Log.progress.out", "ReadsPerGene.out.tab", "SJ.out.tab"]


def atomic_json(path, data):
    partial = path.with_suffix(".partial")
    partial.write_text(json.dumps(data, indent=2))
    partial.replace(path)


def verify_star_checkpoint(output, checkpoint):
    for filename, digest in checkpoint["sha256"].items():
        if sha256_file(output / filename) != digest:
            raise RuntimeError(f"STAR output failed its recorded digest: {output / filename}")


def run_star(row, folder, output, threads, log):
    paths, full_qc = sra_pair(row, folder, log)
    sample_qc = first_pairs(paths, log)
    report(row.run_accession, "verified decode; STAR with BAM")
    star_tmp = folder / "STAR_tmp"
    star_output=folder/"star_output"
    command = [*ENV, "STAR", "--runThreadN", str(threads),
               "--genomeDir", INDEX, "--genomeLoad", "NoSharedMemory",
               "--readFilesIn", *paths, "--readFilesCommand", "zcat",
               "--outFileNamePrefix", str(star_output)+"/", "--outTmpDir", star_tmp,
               "--clip5pNbases", "0", "0",
               "--outSAMtype", "BAM", "Unsorted", "--outSAMunmapped", "None",
               "--outSAMattributes", "NH", "HI", "AS", "nM",
               "--outBAMcompression", "1", "--quantMode", "GeneCounts"]
    command = [str(value) for value in command]
    scratch_bam=folder/"Aligned.out.bam"
    bam=star_output/"Aligned.out.bam"
    # A tool-session interruption can occur after STAR success but before
    # writing the integrity checkpoint. Recover only an exact matching command,
    # finished logs and all required output files from the verified FASTQs.
    recover=all((star_output/name).is_file() for name in STAR_FILES) and (bam.is_file() or scratch_bam.is_file())
    if recover:
        star_log=(star_output/"Log.out").read_text()
        progress=(star_output/"Log.progress.out").read_text()
        recover=star_log.rstrip().endswith("ALL DONE!") and progress.rstrip().endswith("ALL DONE!")
        if recover:
            command_line=next(line for line in star_log.splitlines() if line.startswith("STAR --runThreadN"))
            recover=shlex.split(command_line)==command[command.index("STAR"):]
    if recover:
        print("Recovering complete STAR output with matching command and finished logs",file=log,flush=True)
        if not bam.is_file():
            bam=scratch_bam
    else:
        if star_tmp.is_dir():
            shutil.rmtree(star_tmp)
        if star_output.exists():
            shutil.rmtree(star_output)
        star_output.mkdir()
        print(" ".join(command), file=log, flush=True)
        subprocess.run(command, cwd=folder, stdout=log, stderr=log, check=True)
    stats = parse_star_log(star_output / "Log.final.out")
    assigned = verify_counts(star_output / "ReadsPerGene.out.tab", stats, row)
    # GeneCounts are exon-compatible and independently identify reverse strand.
    if assigned["assigned_R2sense"] < 3*assigned["assigned_R1sense"]:
        raise RuntimeError("FANS library lacks expected reverse-strand preference")
    subprocess.run([*ENV,"samtools","quickcheck","-v",bam],cwd=folder,check=True,
                   stdout=log,stderr=log)
    # Large BAM remains within scratch during feature counting, not the research tree.
    if bam!=scratch_bam:
        if scratch_bam.exists():
            scratch_bam.unlink()
        bam.rename(scratch_bam)
    for filename in STAR_FILES:
        shutil.copy2(star_output/filename,output/filename)
    hashes = {name:sha256_file(output/name) for name in STAR_FILES}
    state = dict(accession=row.run_accession,route="normalized SRA",sample_qc=sample_qc,
                 full_qc=full_qc,star_stats=stats,**assigned,sha256=hashes,
                 bam=dict(size=scratch_bam.stat().st_size,sha256=sha256_file(scratch_bam)),
                 star_output_path=str(output.relative_to(DATA)))
    atomic_json(folder/"alignment_body_ready.json",state)
    return state


def feature_count(bam, annotation, dest, folder, threads, log, strict=False):
    command = [*FC,"-F","SAF","-a",annotation,"-o",dest,
               "-p","--countReadPairs","-B","--primary",
               "-s","2","-Q","10","-T",str(threads),"--tmpDir",folder]
    if strict:
        command.extend(["--fracOverlap","1"])
    command.append(bam)
    command = [str(value) for value in command]
    print(" ".join(command),file=log,flush=True)
    subprocess.run(command,cwd=folder,stdout=log,stderr=log,check=True)
    counts = pd.read_table(dest,comment="#")
    summary = pd.read_table(str(dest)+".summary",index_col=0)
    assert counts.shape[1] == 7 and counts.Geneid.is_unique and summary.shape[1]==1
    values = counts.iloc[:,-1]
    assert values.notna().all() and (values>=0).all() and (values==values.astype(np.int64)).all()
    assigned = int(summary.loc["Assigned"].iloc[0])
    assert assigned == int(values.sum()) and assigned>0
    return values.rename_axis("row").set_axis(counts.Geneid), assigned


def parent_intronic_deciles(bam,count_dir,folder,threads,log):
    """Count exactly the reference-defined intronic deciles used in Bap1."""
    assert sha256_file(PARENT_INTRON)==PARENT_COUNT_HASH
    assert sha256_file(PARENT_SAF)==PARENT_SAF_HASH
    sorted_bam=folder/"coordinate.bam"
    command=[*ENV,"samtools","sort","-@",str(max(1,threads-1)),
             "-m","1536M","-l","1","-T",folder/"sort_tmp","-o",sorted_bam,bam]
    command=[str(value) for value in command]
    print(" ".join(command),file=log,flush=True)
    subprocess.run(command,cwd=folder,stdout=log,stderr=log,check=True)
    subprocess.run([*ENV,"samtools","quickcheck","-v",sorted_bam],cwd=folder,
                   stdout=log,stderr=log,check=True)
    dest=count_dir/"intron_deciles.tsv"
    print(" ".join(map(str,[PARENT_INTRON,PARENT_SAF,sorted_bam])),file=log,flush=True)
    with dest.open("w") as handle:
        subprocess.run([PARENT_INTRON,PARENT_SAF,sorted_bam],cwd=folder,
                       stdout=handle,stderr=log,check=True)
    data=pd.read_table(dest)
    assert list(data.columns)==["GeneID","sense","opposite","soft_clipped","insertion","overlap","no_clip_or_insertion"]
    assert data.GeneID.is_unique and (data.iloc[:,1:]>=0).all().all()
    source_ids=pd.read_table(PARENT_SAF,usecols=["GeneID"]).GeneID.unique()
    assert set(source_ids)==set(data.GeneID)
    for key in ("soft_clipped","insertion","overlap","no_clip_or_insertion"):
        assert (data[key]<=data.sense).all()
    assert (data.soft_clipped+data.no_clip_or_insertion<=data.sense).all()
    result={key:int(data[key].sum()) for key in data.columns[1:]}
    return data,result


def body_validation(star_output,count_dir,counts,deciles,log):
    body=counts["body"]
    stable=body.index.to_series().str.split(".").str[0]
    body.index=stable
    intronic=deciles.assign(gid=deciles.GeneID.str.rsplit("_",n=1).str[0]).groupby("gid").sense.sum()
    joined=pd.concat([body.rename("body"),intronic.rename("introns")],axis=1).dropna()
    assert (joined.introns<=joined.body).all(), "Filtered intronic subset exceeds body count"
    result=dict(n_intronic_body_subset_check=len(joined))
    if "exons" in counts:
        star=pd.read_table(star_output/"ReadsPerGene.out.tab",header=None).iloc[4:].set_index(0)
        table=pd.DataFrame({"star_reverse":star[3],"featureCounts_reverse":counts["exons"]}).dropna()
        result["exon_log_count_pearson"]=pearsonr(np.log1p(table.star_reverse),np.log1p(table.featureCounts_reverse)).statistic
        result["exon_total_ratio"]=table.featureCounts_reverse.sum()/table.star_reverse.sum()
        print("Independent exon count comparison",result,file=log,flush=True)
    return result


def align_one(row,threads):
    run=row.run_accession
    folder=SCRATCH/run
    original=DATA/"star"/run
    count_dir=DATA/"body_counts"/run
    marker=folder/"alignment_body_ready.json"
    if marker.is_file():
        state=json.loads(marker.read_text())
        output=DATA/state["star_output_path"] if "star_output_path" in state else (DATA/"star_body_repeat"/run if (original/"complete.json").is_file() else original)
        repeat=(output!=original)
    else:
        repeat=(original/"complete.json").is_file()
        output=DATA/"star_body_repeat"/run if repeat else original
    count_dir.mkdir(parents=True,exist_ok=True)
    output.mkdir(parents=True,exist_ok=True)
    if (count_dir/"complete.json").is_file():
        state=json.loads((count_dir/"complete.json").read_text())
        for name,digest in state["count_sha256"].items():
            assert sha256_file(count_dir/name)==digest
        return
    folder.mkdir(parents=True,exist_ok=True)
    check_disk_reserve(row,folder,body=True)
    os.environ["TMPDIR"]=str(folder)
    os.environ["XDG_CACHE_HOME"]=str(folder/"cache")
    os.environ["NCBI_SETTINGS"]=str(folder/"ncbi_settings")
    with (LOGS/f"{run}_body.log").open("a") as log:
        if marker.is_file():
            state=json.loads(marker.read_text())
            verify_star_checkpoint(output,state)
            bam=folder/"Aligned.out.bam"
            assert bam.stat().st_size==state["bam"]["size"]
            assert sha256_file(bam)==state["bam"]["sha256"]
            print("Reused verified STAR BAM",file=log,flush=True)
        else:
            state=run_star(row,folder,output,threads,log)
        if repeat:
            previous=json.loads((original/"complete.json").read_text())
            verify_star_checkpoint(original,previous)
            assert state["sha256"]["ReadsPerGene.out.tab"]==previous["sha256"]["ReadsPerGene.out.tab"]
            print("STAR GeneCounts exactly reproduced in BAM rerun",file=log,flush=True)
        bam=folder/"Aligned.out.bam"
        counts={}
        totals={}
        specs=[("body","gene_body.saf",False)]
        if run in ("SRR39685817","SRR39685811"):
            specs.append(("exons","exon_union.saf",False))
        for label,saf,strict in specs:
            report(run,"count",label)
            count,assigned=feature_count(bam,ANNOTATION/saf,count_dir/(label+".tsv"),folder,threads,log,strict)
            assert assigned<=int(state["star_stats"]["Uniquely mapped reads number"])
            counts[label]=count
            totals[label]=assigned
        report(run,"count matched reference intronic deciles")
        deciles,decile_stats=parent_intronic_deciles(bam,count_dir,folder,threads,log)
        assert decile_stats["sense"]+decile_stats["opposite"]<=int(state["star_stats"]["Uniquely mapped reads number"])
        totals["intronic_deciles_sense"]=decile_stats["sense"]
        totals["intronic_deciles_opposite"]=decile_stats["opposite"]
        validation=body_validation(output,count_dir,counts,deciles,log)
        validation.update({"intronic_decile_"+key:value for key,value in decile_stats.items()})
    # STAR output for a first-time library enters the same normal sample inventory.
    state["repeat_of_original_star"] = repeat
    atomic_json(output/"complete.json",state)
    count_files=[path for path in count_dir.glob("*.tsv")]+[path for path in count_dir.glob("*.summary")]
    final=dict(accession=run,star_path=str(output.relative_to(DATA)),assigned=totals,
               validation=validation,count_sha256={path.name:sha256_file(path) for path in count_files})
    atomic_json(count_dir/"complete.json",final)
    shutil.rmtree(folder)
    report(run,"gene body and matched intronic deciles complete",totals,validation)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--threads",type=int,default=4)
    parser.add_argument("--max-new",type=int)
    parser.add_argument("--accession")
    args=parser.parse_args()
    manifest=pd.read_table(DATA/"sample_manifest.tsv")
    fans=manifest.loc[manifest.assay.eq("FANS")]
    done=0
    for row in sorted(fans.itertuples(index=False),key=order):
        run=row.run_accession
        if args.accession and run!=args.accession:
            continue
        if (DATA/"body_counts"/run/"complete.json").is_file():
            continue
        align_one(row,args.threads)
        done+=1
        if args.max_new and done>=args.max_new:
            break


if __name__=="__main__":
    main()
