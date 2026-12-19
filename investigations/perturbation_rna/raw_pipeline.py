#!/usr/bin/env python
# research/investigations/perturbation_rna/raw_pipeline.py
"""Decode at most one future library while one private STAR index is in use."""
from concurrent.futures import ThreadPoolExecutor
import os
import shutil
from align import SCRATCH,order

GIB=1024**3


def configure_affinity(cores):
    available=sorted(os.sched_getaffinity(0))
    if cores<2 or cores>len(available):
        raise ValueError("Invalid total pipeline core allocation")
    # Subprocesses, STAR helpers and compressors inherit this hard total cap.
    selected=available[-cores:]
    os.sched_setaffinity(0,selected)
    assert sorted(os.sched_getaffinity(0))==selected
    return selected


def overlap_allowed(current,next_row):
    # Estimate conservative combined scratch peaks from the deposited archive
    # and mate FASTQ sizes, including two copies during gzip-member joining
    # and transient FANS alignment BAMs. Allow for other small study files.
    current_peak=current.archive_size+(4 if current.assay=="FANS" else 3)*current.fastq_size
    decode_peak=next_row.archive_size+3*next_row.fastq_size
    total=current_peak+decode_peak+GIB
    free=shutil.disk_usage(SCRATCH).free
    return total<=18*GIB and free>=50*GIB+total


def run_batch(rows,done,n,threads,run_py,log):
    remaining=[r for r in sorted(rows.itertuples(index=False),key=order) if r.run_accession not in done]
    pending=remaining[:n]
    assert len(pending)==n and len({r.run_accession for r in pending})==n
    def prefetch(row):
        run_py("raw_prefetch.py","raw_prefetch_"+row.run_accession,"--accession",row.run_accession,profile=True)
    def align(row):
        arguments=["--threads",threads,"--accession",row.run_accession]
        if row.assay=="FANS":
            run_py("align_body.py","body_alignment_"+row.run_accession,*arguments,profile=True)
        else:
            run_py("align.py","exon_alignment_"+row.run_accession,*arguments,"--assay",row.assay,"--route","sra",profile=True)
    with ThreadPoolExecutor(max_workers=1) as pool:
        future=None
        for i,row in enumerate(pending):
            if future is None:
                prefetch(row)
            else:
                future.result()
                future=None
            # A single accession beyond the bounded batch can be decoded in
            # advance. It remains checkpointed for the next invocation.
            if i+1<len(remaining):
                following=remaining[i+1]
                if overlap_allowed(row,following):
                    log(f"Align {row.run_accession} concurrently with prefetch {following.run_accession}")
                    future=pool.submit(prefetch,following)
                else:
                    log(f"Scratch reserve requires sequential prefetch after {row.run_accession}")
            align(row)
            log(f"Aligned {row.run_accession}")
        if future is not None:
            future.result()
