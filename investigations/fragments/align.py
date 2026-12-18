# investigations/fragments/align.py
"""Requantify individual public Bap1 CUT&RUN libraries on mm10 with restartable, audited stages."""
from metadata import *
import argparse,subprocess,shlex,shutil,json,sys,gzip
from datetime import datetime,timezone
from concurrent.futures import ThreadPoolExecutor
import pyarrow.parquet as pq
import pyarrow as pa

BIN=Path(os.environ["MARINER"])/'bin'
os.environ["PATH"]=str(BIN)+":"+os.environ["PATH"]
INDEX=Path(os.environ.get("MM10_INDEX","/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10"))
LAB=Path(os.environ.get("TE_ANALYSIS","/home/ubuntu/miniconda3/envs/te_analysis"))
CONDA=Path(os.environ.get("CONDA_EXE","/home/ubuntu/miniconda3/bin/conda"))
SRA=[str(CONDA),"run","--no-capture-output","--prefix",str(LAB)]
COLUMNS_FRAG=['left','span','ch','mapq','fwd_r1']
FRAG=np.dtype(dict(names=COLUMNS_FRAG,formats=['<u4','<u2','u1','u1','u1'],offsets=[0,4,6,7,8],itemsize=12))
METRICS=['all_pairs','proper','autosomes','mapq30','sex_x','sex_y','disagree_tlen']
pa.set_cpu_count(1)
pa.set_io_thread_count(1)

def log(*args):
    print(datetime.now(timezone.utc).isoformat(),*args,flush=True)
def command(cmd):
    log(shlex.join(list(map(str,cmd))))
    return list(map(str,cmd))
def save(path,data):
    tmp=path.with_suffix(".partial")
    tmp.write_text(json.dumps(data,indent=2))
    tmp.replace(path)
def resolve(run):
    dest=TEMP/run
    dest.mkdir(exist_ok=True)
    os.environ["TMPDIR"]=str(dest)
    os.environ["NCBI_SETTINGS"]=str(dest/"ncbi_settings")
    return dest
def free():
    gb=shutil.disk_usage(TEMP).free/1024**3
    if gb<72:raise RuntimeError(f"disk space {gb:.2f} GiB")
    return gb

def fetch(dest,url,size,md5):
    assert url.startswith(("https://sra-pub-src-1.s3.amazonaws.com/","https://sra-pub-src-2.s3.amazonaws.com/",
                           "https://sra-pub-run-odp.s3.amazonaws.com/"))
    if not dest.exists() or dest.stat().st_size!=size:
        free()
        subprocess.run(command(["curl","--fail","--location","--silent","--show-error","--retry","5",
                  "--retry-connrefused","--continue-at","-","--connect-timeout","30","--max-time","3600",
                  "--output",dest,url]),check=True)
    with dest.open("rb") as h:got=hashlib.file_digest(h,'md5').hexdigest()
    assert dest.stat().st_size==size and md5==got,(dest,dest.stat().st_size,size,md5,got)
    log(dest.name,"verified",size,got)
    return dest

def download(r,folder):
    run=r.run_accession
    fq=[folder/f"in{i}.fq.gz" for i in [1,2]]
    if pd.notna(r.url1) and pd.notna(r.url2):
        with ThreadPoolExecutor(2) as t:
            jobs=[t.submit(fetch,fq[i-1],getattr(r,f"url{i}"),int(getattr(r,f"size{i}")),
                           getattr(r,f"md5{i}")) for i in (1,2)]
            for job in jobs:job.result()
        route="original"
    else:
        # Use only NCBI's public, normalized SRA archive where the original file links are unavailable.
        records=[s.attrib for x in sorted(RAW.glob("sra_part*.xml")) for el in ET.parse(x).iter("RUN")
            if el.attrib["accession"]==run for s in el.iter("SRAFile") if s.attrib.get("semantic_name")=="SRA Normalized"]
        assert len(records)==1
        s=records[0]
        f=folder/(run+".sra")
        fetch(f,s["url"],int(s["size"]),s["md5"])
        subprocess.run(command([*SRA,"vdb-validate",f]),cwd=folder,check=True)
        # The same conversion checks both mate identities and spot count as in the RNA reanalysis.
        sys.path.insert(0,str(R/'investigations/rna'))
        from quantify_public_rna import split_spots_to_fastq
        split_spots_to_fastq(f,fq,folder,SRA,int(r.spots),sys.stdout)
        route="normalized_sra"
    with gzip.open(fq[0],"rt") as a,gzip.open(fq[1],"rt") as b:
        assert a.readline().split()[0].removesuffix("/1")==b.readline().split()[0].removesuffix("/2")
    return fq,route

def trim(r,folder,threads):
    qfile=DATA/(r.run_accession+"_trim.json")
    # Within an incomplete run a successful trim stage may be reused only with hashes verified.
    if qfile.exists():
        data=json.loads(qfile.read_text())
        for f,v in data['hashes'].items():assert hash_file(folder/f)==v
        return data
    src,route=download(r,folder)
    for f in folder.glob("*.trim[12].fq.gz"):f.unlink()
    info=folder/"fastp.json"
    cmd=[BIN/"fastp","-i",src[0],"-I",src[1],"-o",folder/"trim1.fq.gz","-O",folder/"trim2.fq.gz",
         "--thread",str(min(threads,4)),"--length_required","20","--detect_adapter_for_pe","--trim_poly_g",
         "--compression","1","--split_by_lines","12000000","--json",info,"--html",folder/"fastp.html"]
    subprocess.run(command(cmd),check=True,cwd=folder)
    qc=json.loads(info.read_text())
    before=qc['summary']['before_filtering']
    assert before["total_reads"]==2*r.spots and before["total_bases"]==r.bases
    n=qc['summary']['after_filtering']['total_reads']//2
    assert 2*n==qc['summary']['after_filtering']['total_reads'] and n>0
    pairs=sorted(f.name.split('.')[0] for f in folder.glob("*.trim1.fq.gz"))
    assert len(pairs)>0 and set(pairs)==set(f.name.split('.')[0] for f in folder.glob("*.trim2.fq.gz"))
    files=[f'{j}.trim{i}.fq.gz' for j in pairs for i in [1,2]]
    data=dict(run=r.run_accession,route=route,total_pairs=int(r.spots),filtered_pairs=n,
              summary=qc["summary"],filtering=qc["filtering_result"],duplication=qc["duplication"],
              pairs=pairs,hashes={f:hash_file(folder/f) for f in files})
    save(qfile,data)
    log("trimmed",r.run_accession,"chunks",pairs,"pairs",n)
    for f in [*src,folder/(r.run_accession+".sra")]:
        if f.exists():f.unlink()
    return data

def align_chunk(r,tag,folder,threads):
    info=folder/(tag+".json")
    packed=folder/(tag+".bin")
    if info.is_file():
        d=json.loads(info.read_text())
        assert hash_file(packed)==d['sha256']
        return d
    cmd=[BIN/"bowtie2","-p",str(threads),"--dovetail","--phred33","--seed","1","-x",INDEX,
               "-1",folder/(tag+".trim1.fq.gz"),"-2",folder/(tag+".trim2.fq.gz")]
    # Empty files can be created by fastp's multicore split. Validate that both mates are empty.
    with gzip.open(cmd[-3],"rb") as a,gzip.open(cmd[-1],"rb") as b:
        has=bool(a.read(1))
        assert has==bool(b.read(1))
    if not has:
        log("empty chunk",r.run_accession,tag)
        packed.write_bytes(b"")
        values=[0]*len(METRICS)
    else:
        p=subprocess.Popen(command(cmd),stdout=subprocess.PIPE,cwd=folder)
        try:
            q=subprocess.run(command([RET/"pairs","-",packed]),stdin=p.stdout,stdout=subprocess.PIPE,cwd=folder,text=True)
        finally:
            p.stdout.close()
            code=p.wait()
        log("status",code,q.returncode,tag)
        if code!=0 or q.returncode!=0:raise RuntimeError(("Alignment failed",r.run_accession,tag))
        values=list(map(int,q.stdout.split()))
    assert len(values)==len(METRICS)
    counts=dict(zip(METRICS,values))
    assert packed.stat().st_size==counts['autosomes']*FRAG.itemsize
    data=dict(chunk=tag,sha256=hash_file(packed),**counts)
    save(info,data)
    log("done",r.run_accession,data)
    return data

def collect(r,threads):
    run=r.run_accession
    assert r.filename1==r.public_name+"R1.fastq.gz" and r.filename2==r.public_name+"R2.fastq.gz"
    assert r.tissue=="cerebellum" and r.library_layout=="PAIRED" and "CUT&RUN" in r.comment
    log("processing",run,r.public_name,"pairs",r.spots)
    dest=RET/(run+".parquet")
    success=DATA/(run+"_complete.json")
    if success.is_file():
        prior=json.loads(success.read_text())
        assert prior['sha256']==hash_file(dest) and prior['label']==r.public_name
        log("verified previous output",run)
        return
    log("space",free())
    folder=resolve(run)
    data=trim(r,folder,threads)
    records=[align_chunk(r,k,folder,threads) for k in data['pairs']]
    counts={k:sum(rec[k] for rec in records) for k in METRICS}
    assert counts['all_pairs']==data['filtered_pairs']
    assert 0<counts['mapq30']<=counts['autosomes']<=counts['proper']<=counts['all_pairs']
    frag=np.concatenate([np.fromfile(folder/(k+".bin"),FRAG) for k in data['pairs']])
    assert len(frag)==counts['autosomes']
    assert (frag['mapq']>=30).sum()==counts['mapq30']
    assert (frag['ch']>=1).all() and (frag['ch']<=19).all()
    assert np.all(frag['left']+frag['span']<=np.array([0]+[LENGTHS[c] for c in AUTO])[frag['ch']])
    order=np.lexsort(tuple(frag[k] for k in ['fwd_r1','mapq','span','left','ch']))
    frag=frag[order]
    pq.write_table(pa.table({k:frag[k] for k in ['ch','left','span','mapq','fwd_r1']}),dest,compression='zstd',
               use_dictionary=['ch','span','mapq','fwd_r1'])
    assert pq.ParquetFile(dest).metadata.num_rows==len(frag)
    median=float(np.median(frag['span']))
    stats=dict(accession=run,label=r.public_name,source=data["route"],raw_pairs=int(r.spots),**counts,median_length=median,
               bytes=dest.stat().st_size,sha256=hash_file(dest),chunks=records)
    save(success,stats)
    log("complete",run,counts)
    # Only local disposable FASTQ, chunks and transient fastp reports remain in this scratch folder.
    for path in list(folder.glob("*.trim[12].fq.gz"))+list(folder.glob("*.bin"))+[folder/"fastp.html",folder/"fastp.json"]:
        path.unlink()
    log("removed disposable files",run)

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--threads",type=int,required=True)
    p.add_argument("--marks",nargs="+",required=True,choices=["H3K27ac","H3K27me1","H3K4me3","H2AK119ub"])
    p.add_argument("--stage",default="late",choices=["early","late"])
    p.add_argument("--accessions",nargs="+")
    args=p.parse_args()
    assert 1<=args.threads<=18 and sys.byteorder=="little"
    log("library",pa.__version__,np.__version__,"pairs",hash_file(RET/"pairs"),"reference",INDEX)
    for cmd in [[BIN/"bowtie2","--version"],[BIN/"fastp","--version"]]:
        subprocess.run(command(cmd),check=True)
    refs=read(DATA/"public_metadata.tsv")
    wanted=refs[refs.xml_title.str.contains('_'+args.stage+'_')].copy()
    wanted['rep']=wanted.public_name.str[-1].astype(int)
    wanted['gt']=wanted.xml_title.str.endswith("_mutant").astype(int)
    wanted['archive']=wanted.url1.isna().astype(int)
    wanted=wanted.sort_values(['archive','rep','gt'])
    if args.accessions:
        wanted=wanted[wanted.run_accession.isin(args.accessions)]
        assert set(wanted.run_accession)==set(args.accessions)
    for mark in args.marks:
        rows=wanted[wanted.xml_title.str.startswith(mark+"_")]
        assert len(rows)>0
        for r in rows.itertuples():collect(r,args.threads)

if __name__=="__main__":main()
