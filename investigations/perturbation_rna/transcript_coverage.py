#!/usr/bin/env python
# research/investigations/perturbation_rna/transcript_coverage.py
"""Check publisher RNA effects using precise M11 transcript spans and exon unions."""
from pathlib import Path
import gzip
import json
import re
import hashlib
import os
import pandas as pd
import numpy as np
from scipy.stats import pearsonr,spearmanr
from coverage_intervals import merge_intervals,complements
from coverage_tracks import quantify,retrieve
from verify_crosswalk import M11,EXPECTED_SHA256

HERE=Path(__file__).resolve().parent
OUT=HERE/"results"
SOURCE=HERE.parent/"nuclear/results"
DOWNLOAD=Path(os.environ["WORK"])/"downloads/perturbation_rna"
DEST=OUT/"coverage_transcript"
PAIRS={
    "etv1":("GSE339044_RNAseq_FANS_IVEd8_etv1-sg1-2","GSE339044_RNAseq_FANS_IVEd8_ctrl_1"),
    "top1_2b":("GSE339044_RNAseq_FANS_IVEd8_top1_2b-sg1-2","GSE339044_RNAseq_FANS_IVEd8_ctrl_2"),
    "brd4":("GSE339044_RNAseq_TRAP_IVEd8_brd4-sg1-2","GSE339044_RNAseq_TRAP_IVEd8_ctrl"),
    "normal":("GSE339044_RNAseq_TRAP_CD1-IVEd8_ctrl","GSE339044_RNAseq_TRAP_CD1-IVEd4_ctrl")
}


def annotation():
    with M11.open("rb") as handle:
        assert hashlib.file_digest(handle,"sha256").hexdigest()==EXPECTED_SHA256
    sig=pd.read_table(SOURCE/"perturbed_transcripts.tsv.gz")
    normal=pd.read_table(OUT/"zhao_published_normal_transcripts.tsv.gz")
    required=set(sig.tx)|set(normal.tx)
    spans={}
    exons={}
    duplicates=set()
    pattern=re.compile(r'transcript_id "([^"]+)"')
    with gzip.open(M11,"rt") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            cols=line.rstrip("\n").split("\t")
            if cols[2] not in ("transcript","exon"):
                continue
            match=pattern.search(cols[8])
            if match is None:
                continue
            tx=match.group(1).split(".")[0]
            if tx not in required:
                continue
            start,end=int(cols[3])-1,int(cols[4])
            if cols[2]=="transcript":
                if tx in spans:
                    duplicates.add(tx)
                spans[tx]=(cols[0],start,end)
            else:
                exons.setdefault(tx,[]).append((start,end))
    rows=[]
    for tx,(chrom,start,end) in spans.items():
        if tx in duplicates or not chrom.startswith("chr"):
            continue
        union=merge_intervals(exons[tx])
        intron=complements(start,end,union)
        for feature,intervals in [("transcript_span",[(start,end)]),("transcript_exons",union),
                                  ("transcript_introns",intron)]:
            rows.extend((tx,chrom,a,b,feature) for a,b in intervals)
    data=pd.DataFrame(rows,columns=["gene_id","chrom","start","end","feature"])
    data.to_csv(OUT/"m11_selected_transcript_intervals.tsv.gz",sep="\t",index=False)
    print("Requested transcripts",len(required),"mapped",data.gene_id.nunique(),"duplicated",len(duplicates),flush=True)
    return data


def track_data(regions):
    source=pd.read_table(SOURCE/"series_sources.tsv").set_index("name")
    DEST.mkdir(exist_ok=True)
    names=sorted(set(value for pair in PAIRS.values() for value in pair))
    matrices={}
    for name in names:
        marker=DEST/(name+".json")
        output=DEST/(name+".tsv.gz")
        filename=name+".bigwig"
        if marker.is_file():
            state=json.loads(marker.read_text())
            with output.open("rb") as handle:
                assert hashlib.file_digest(handle,"sha256").hexdigest()==state["result_sha256"]
        else:
            url=source.loc[filename,"source"]
            path=DOWNLOAD/filename
            size,digest=retrieve(url,path)
            counts,header=quantify(path,regions)
            counts.to_csv(output,sep="\t",index=False)
            with output.open("rb") as handle:
                result_hash=hashlib.file_digest(handle,"sha256").hexdigest()
            marker.write_text(json.dumps(dict(source=url,sha256=digest,size=size,header=header,
                                               result_sha256=result_hash),indent=2))
            path.unlink()
        data=pd.read_table(output)
        matrices[name]=data.pivot(index="gene_id",columns="feature",values="mean_signal")
    return matrices


def main():
    regions=annotation()
    tracks=track_data(regions)
    sig=pd.read_table(SOURCE/"perturbed_transcripts.tsv.gz").rename(columns={"perturbation":"panel","logFC":"published"})
    norm=pd.read_table(OUT/"zhao_published_normal_transcripts.tsv.gz").rename(columns={"normal_d8_minus_d4":"published"})
    norm["panel"]="normal"
    pub=pd.concat([sig[["tx","panel","published"]],norm[["tx","panel","published"]]],ignore_index=True)
    records=[]
    per_tx=[]
    for panel,(kd,ctrl) in PAIRS.items():
        values=tracks[kd].rename(columns=lambda x:"kd_"+x).merge(
            tracks[ctrl].rename(columns=lambda x:"ctrl_"+x),left_index=True,right_index=True,validate="one_to_one")
        data=pub.loc[pub.panel.eq(panel)].merge(values,left_on="tx",right_index=True,validate="one_to_one")
        for feature in ("transcript_span","transcript_exons","transcript_introns"):
            x=data["ctrl_"+feature];y=data["kd_"+feature]
            for prior in (0.,1.):
                for threshold in (0.,1.):
                    keep=x.ge(threshold)&(y+prior>0)&(x+prior>0)
                    sub=data.loc[keep,["tx","panel","published"]].copy()
                    sub["predicted"]=np.log2((y[keep]+prior)/(x[keep]+prior))
                    sub["feature"]=feature
                    sub["prior"]=prior
                    sub["threshold"]=threshold
                    if len(sub)<5:
                        continue
                    records.append(dict(panel=panel,feature=feature,prior=prior,threshold=threshold,
                        n=len(sub),pearson=pearsonr(sub.published,sub.predicted).statistic,
                        spearman=spearmanr(sub.published,sub.predicted).statistic,
                        sign_agreement=float((np.sign(sub.published)==np.sign(sub.predicted)).mean()),
                        median_abs_deviation=float(np.median(np.abs(sub.published-sub.predicted))),
                        median_signed_error=float(np.median(sub.predicted-sub.published))))
                    per_tx.append(sub)
    pd.DataFrame(records).to_csv(OUT/"m11_transcript_coverage_agreement.tsv",sep="\t",index=False)
    pd.concat(per_tx,ignore_index=True).to_csv(OUT/"m11_transcript_coverage_effects.tsv.gz",sep="\t",index=False)


if __name__=="__main__":
    main()
