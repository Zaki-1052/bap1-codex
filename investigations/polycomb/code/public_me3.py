# investigations/polycomb/code/public_me3.py
"""Requantify deposited H3K27me3 libraries from raw pairs without retaining sequence or BAM files.

Use verified public NCBI original FASTQs. Capture one row per proper pair,
with both mates' aligned bounds and minimum MAPQ. An independent fragment
midpoint calculation can then filter on size or drop repeated genomic endpoints.
This tests robustness of the signal to processing choices.
"""
import argparse
from datetime import datetime, timezone
import gzip
import hashlib
import json
from pathlib import Path
import shlex
import shutil
import subprocess
from xml.etree import ElementTree
import pyarrow as pa
import pyarrow.parquet as pq
import pysam
from common import *

HERE=Path(os.environ["PC"])
TAB=HERE/"results"
LOG=HERE/"logs"
SCR=Path(os.environ["TMPDIR"])/"me3"
WORK=Path(os.environ["PCWORK"])/"fragments"
BIN=Path(os.environ["MARINER"])/"bin"
INDEX=Path(os.environ.get("MM10_INDEX","/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10"))
AUTONUM={c:int(c[3:]) for c in AUTO}

def log(*args):
    print(datetime.now(timezone.utc).isoformat(),*args,flush=True)

def inputs():
    x=read(TAB/"ena_read_run.tsv")
    x=x.loc[x.experiment_title.str.contains("H3K27me3_late")].copy()
    assert len(x)==x.run_accession.nunique()==x.sample_accession.nunique()==8
    runs={r.attrib["accession"]:r for r in ElementTree.parse(TAB/"sra_me3.xml").iter("RUN")}
    bio={b.attrib["accession"]:b for b in ElementTree.parse(TAB/"biosample_me3.xml").iter("BioSample")}
    out=[]
    for r in x.itertuples():
        b=bio[r.sample_accession]
        assert b.attrib["access"]=="public"
        attrs={el.attrib["attribute_name"]:el.text for el in b.iter("Attribute")}
        run=runs[r.run_accession]
        label=b.find('./Ids/Id[@db_label="Sample name"]').text
        files=sorted([f.attrib for f in run.iter("SRAFile") if f.attrib.get("supertype")=="Original"],key=lambda z:z["filename"])
        assert len(files)==2
        c="ctrl" if r.experiment_title.endswith("control") else "mut"
        assert label==f"H3K27me3Late{c.capitalize()}{label[-1]}"
        assert int(run.attrib["total_spots"])==r.read_count and int(run.attrib["total_bases"])==r.base_count
        row=dict(accession=r.run_accession,biosample=r.sample_accession,label=label,condition=c,
                 rep=int(label[-1]),reads=r.read_count,bases=r.base_count,
                 **{k:attrs[k] for k in ["tissue","age","sex","collection_date","birth_date","strain"]})
        for i,z in enumerate(files,1):
            assert z["filename"]==label+f"R{i}.fastq.gz"
            assert z["url"].startswith(f'https://sra-pub-src-1.s3.amazonaws.com/{r.run_accession}/')
            for k in ["url","size","md5"]:
                row[k+str(i)]=z[k]
        out.append(row)
    d=pd.DataFrame(out).sort_values(["rep","condition"])
    assert d.groupby("rep").condition.nunique().eq(2).all() and d.groupby("rep").collection_date.nunique().eq(1).all()
    assert d.tissue.eq("cerebellum").all() and d.sex.eq("male").all()
    write(d,TAB/"public_me3.tsv")
    return d

def metadata():
    log("pysam",pysam.__version__,"numpy",np.__version__,"pandas",pd.__version__,"pyarrow",pa.__version__)
    for cmd in [[BIN/"fastp","--version"],[BIN/"bowtie2","--version"]]:
        subprocess.run(cmd,check=True)
    for f in sorted(INDEX.parent.glob(INDEX.name+".*.bt2")):
        log(f,hash_file(f))

def download(r):
    files=[]
    for i in (1,2):
        f=SCR/(r.accession+f".R{i}.fastq.gz")
        size=int(getattr(r,"size"+str(i)))
        md5=getattr(r,"md5"+str(i))
        if not f.exists() or f.stat().st_size!=size:
            assert shutil.disk_usage(SCR).free>68*1024**3
            cmd=["curl","--fail","--location","--silent","--show-error","--retry","4","--retry-connrefused",
                 "--continue-at","-","--connect-timeout","30","--max-time","3600",
                 "--output",str(f),getattr(r,"url"+str(i))]
            log(shlex.join(cmd))
            subprocess.run(cmd,check=True)
        assert f.stat().st_size==size
        with f.open("rb") as h:
            got=hashlib.file_digest(h,"md5").hexdigest()
        log(f.name,f.stat().st_size,got)
        if got!=md5:raise ValueError(f"MD5 mismatch {f.name}")
        files.append(f)
    with gzip.open(files[0],"rt") as h1,gzip.open(files[1],"rt") as h2:
        assert h1.readline().strip().split()[0].removesuffix("/1")==h2.readline().strip().split()[0].removesuffix("/2")
    return files

def trim(r,x):
    f=[SCR/(r.accession+f".trim.R{i}.fastq.gz") for i in (1,2)]
    info=SCR/(r.accession+".fastp.json")
    cmd=[BIN/"fastp","-i",x[0],"-I",x[1],"-o",f[0],"-O",f[1],"--thread","2",
         "--length_required","20","--detect_adapter_for_pe","--trim_poly_g","--compression","1",
         "--json",info,"--html",SCR/(r.accession+".html")]
    log(shlex.join(list(map(str,cmd))))
    subprocess.run(cmd,check=True)
    qc=json.loads(info.read_text())["summary"]
    before=qc["before_filtering"]
    after=qc["after_filtering"]
    assert before["total_reads"]==2*r.reads and before["total_bases"]==r.bases
    assert after["total_reads"]%2==0
    return f,qc

def collect(handle,n):
    """Read two consecutive primary SAM records per template, including unmapped reads."""
    dt=np.dtype([("ch","u1"),("left","<u4"),("span","<u2"),("mapq","u1"),("fwd_r1","u1")])
    fragments=np.empty(n,dtype=dt)
    counts=dict(all_pairs=0,proper=0,autosomes=0,sex_x=0,sex_y=0)
    k=0
    with pysam.AlignmentFile(handle,"r") as f:
        seq=dict(zip(f.references,f.lengths))
        for c in AUTO: assert seq[c]==LENGTHS[c]
        chroms=[AUTONUM.get(ch,0) for ch in f.references]
        it=f.fetch(until_eof=True)
        sizes=f.lengths
        for a in it:
            b=next(it)
            counts["all_pairs"]+=1
            if a.is_read2:
                a,b=b,a
            assert a.query_name==b.query_name and a.is_read1 and b.is_read2
            assert not(a.is_secondary or b.is_secondary or a.is_supplementary or b.is_supplementary)
            if not (a.is_proper_pair and b.is_proper_pair): continue
            counts["proper"]+=1
            assert a.reference_id==b.reference_id>=0 and a.reference_start==b.next_reference_start
            c=chroms[a.reference_id]
            if not c:
                if a.reference_name=="chrX":counts["sex_x"]+=1
                if a.reference_name=="chrY":counts["sex_y"]+=1
                continue
            left=min(a.reference_start,b.reference_start)
            bound=max(a.reference_end,b.reference_end)
            span=bound-left
            assert left>=0 and 0<span<65536 and bound<=sizes[a.reference_id]
            fragments[k]=(c,left,span,min(a.mapping_quality,b.mapping_quality),int(not a.is_reverse))
            k+=1
    counts["autosomes"]=k
    if counts["all_pairs"]!=n or k==0:raise ValueError((counts,n))
    fragments=fragments[:k]
    # Total ordering makes the result independent of Bowtie's multithreaded output order.
    order=np.lexsort((fragments["fwd_r1"],fragments["mapq"],fragments["span"],fragments["left"],fragments["ch"]))
    frag=fragments[order]
    counts["mapq30"]=int((frag["mapq"]>=30).sum())
    counts["median_span"]=float(np.median(frag["span"]))
    assert 0<counts["mapq30"]<=k
    return frag,counts

def align(r,f,qc):
    n=qc["after_filtering"]["total_reads"]//2
    cmd=[BIN/"bowtie2","-p","3","--dovetail","--phred33","--seed","1","-x",INDEX,"-1",f[0],"-2",f[1]]
    log(shlex.join(list(map(str,cmd))))
    process=subprocess.Popen(cmd,stdout=subprocess.PIPE,cwd=SCR)
    try:
        frag,counts=collect(process.stdout,n)
    finally:
        process.stdout.close()
        status=process.wait()
        log(r.accession,"alignment exit",status)
    if status:raise RuntimeError("bowtie2 failed")
    dest=WORK/(r.accession+".parquet")
    pq.write_table(pa.table({k:frag[k] for k in frag.dtype.names}),dest,compression="zstd",use_dictionary=["ch","span","mapq","fwd_r1"])
    assert pq.ParquetFile(dest).metadata.num_rows==counts["autosomes"]
    return dict(hash=hash_file(dest),bytes=dest.stat().st_size,**counts)

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--filter",nargs="*",help="Selected run accession(s) for staged operation")
    a=p.parse_args()
    WORK.mkdir(exist_ok=True,parents=True);SCR.mkdir(exist_ok=True,parents=True)
    d=inputs()
    if a.filter:
        assert set(a.filter)<=set(d.accession)
        d=d[d.accession.isin(a.filter)]
    metadata()
    stats=[]
    for r in d.itertuples(index=False):
        info=TAB/(r.accession+"_aligned.json")
        if info.exists():
            saved=json.loads(info.read_text())
            assert saved["hash"]==hash_file(WORK/(r.accession+".parquet"))
            log("checked",r.accession)
            stats.append(saved)
            continue
        if shutil.disk_usage(SCR).free<68*1024**3:raise RuntimeError("disk space")
        log("start",r.label,r.accession,r.reads)
        src=download(r)
        f,qc=trim(r,src)
        record=dict(accession=r.accession,label=r.label,input_pairs=r.reads,**align(r,f,qc))
        log(record)
        stats.append(record)
        (TAB/(r.accession+"_fastp.json")).write_text(json.dumps(qc,indent=2))
        info.write_text(json.dumps(record,indent=2))
        for x in src+f+[SCR/(r.accession+".html"),SCR/(r.accession+".fastp.json")]:
            x.unlink()
        log(r.accession,"removed verified disposable reads and working reports")
    if len(stats)==8:
        write(pd.DataFrame(stats),TAB/"raw_me3_summary.tsv")
if __name__=="__main__":
    main()
