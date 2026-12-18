# investigations/fragments/local.py
"""Measure public-ID-labelled P12 CUT&RUN and original ATAC alignments without modifying source BAMs."""
from align import *
import pysam

ATYPE=Path(os.environ.get("ATAC_BAM_DIR","/data/rs_256/atac_workdir/aligned.aug10"))
YTYPE=L/"workdir/aligned.aug10/sorted/P12"
LIB=RET/"original"
LIB.mkdir(exist_ok=True)
TAGS=["ATAC","H3K27ac","H3K27me3"]

def original_bams():
    official=read(DATA/"public_metadata.tsv")
    rows=[]
    for r in official.itertuples():
        tag,stage,gt=r.xml_title.split('_')
        if tag=='ATAC':
            p=one(ATYPE,'251126_ATAC_adult*/'+r.public_name+'_aligned_reads.bam')
            assert stage=="late"
            link="assay and original label"
        elif tag in ['H3K27ac','H3K27me3'] and stage=='early':
            p=one(YTYPE,'sorted_'+r.public_name+'_'+r.run_accession+'_aligned_reads.bam')
            link="label and SRA ID"
        else:continue
        assert p.is_file()
        with pysam.AlignmentFile(str(p),'rb') as bam:
            order=bam.header['HD']['SO']
            assert order==("unsorted" if tag=="ATAC" else "coordinate")
            groups=bam.header['PG']
            assert len([g for g in groups if g['PN']=='bowtie2'])==1
            prog=next(g for g in groups if g['PN']=='bowtie2')
            assert '--dovetail' in prog['CL'] and '--phred33' in prog['CL'] and 'mm10' in prog['CL']
            assert all(bam.get_reference_length(c)==LENGTHS[c] for c in AUTO)
            first=next(bam.fetch(until_eof=True))
            if tag!='ATAC':assert first.query_name.startswith(r.run_accession+'.')
        rows.append(dict(assay=tag,accession=r.run_accession,name=r.public_name,genotype=gt,
                    size=p.stat().st_size,mtime_ns=p.stat().st_mtime_ns,bam=str(p),match=link,order=order,
                    bowtie=prog['VN'],public_pairs=r.spots,age=r.age,sex=r.sex,collection=r.collection_date))
    d=pd.DataFrame(rows)
    assert len(d)==28 and d.name.is_unique
    return d.sort_values(['assay','name'])

def one_library(r):
    k=r.name
    dest=LIB/(k+".parquet")
    info=DATA/(k+"_bam.json")
    log("local",k,r.bam)
    if info.exists():
        s=json.loads(info.read_text())
        assert s['sha256']==hash_file(dest) and s['size']==r.size and s['mtime_ns']==r.mtime_ns
        log("verified",k,s['autosomes'])
        return s
    free()
    holder=TEMP/k
    holder.mkdir(exist_ok=True)
    output=holder/"pairs.bin"
    if r.order=="unsorted":
        ret=subprocess.run(command([RET/"pairs",r.bam,output]),capture_output=True,cwd=holder,text=True)
        print(ret.stderr,flush=True)
        ret.check_returncode()
    else:
        # Coordinate-ordered alignments must first be collated by read name.
        a=subprocess.Popen(command([BIN/"samtools","collate","-u","-O","-f","-r","100000",
                  "-T",holder/"collating",r.bam]),stdout=subprocess.PIPE,cwd=holder)
        try:
            ret=subprocess.run(command([RET/"pairs","-",output]),stdin=a.stdout,stdout=subprocess.PIPE,cwd=holder,text=True)
        finally:
            a.stdout.close()
            status=a.wait()
        if status or ret.returncode:raise RuntimeError(("read pairs",status,ret.returncode))
    counts=dict(zip(METRICS,map(int,ret.stdout.split()),strict=True))
    frag=np.fromfile(output,FRAG)
    if hasattr(r,'aligned_records'):
        # The H2A.Z family is represented by lab BAMs with no associated SRA run in this release.
        # Require every indexed BAM record to contribute to one pair before filtering.
        assert 2*counts['all_pairs']==r.aligned_records, (r,counts)
    else:
        assert counts['all_pairs']<=r.public_pairs and counts['all_pairs']>=.4*r.public_pairs,(r,counts)
    assert 0<counts["mapq30"]<=len(frag)==counts["autosomes"]<=counts["proper"]<=counts["all_pairs"]
    assert counts["mapq30"]==np.sum(frag["mapq"]>=30)
    assert np.all((frag['ch']>=1)&(frag['ch']<=19))
    assert np.all(frag['left']+frag['span']<=np.array([0]+[LENGTHS[c] for c in AUTO])[frag['ch']])
    assert np.all(frag['span']>0)
    if r.name.endswith('1'):
        check=int(subprocess.check_output(command([BIN/"samtools","view","-c","-f","67","-F","2316",r.bam]),text=True))
        assert counts['proper']==check
        log("independent samtools count",k,check)
    # Use the same public fragment schema to allow identical filtering at the two stages.
    order=np.lexsort(tuple(frag[v] for v in ['fwd_r1','mapq','span','left','ch']))
    frag=frag[order]
    pq.write_table(pa.table({v:frag[v] for v in ['ch','left','span','mapq','fwd_r1']}),dest,compression='zstd',
                 use_dictionary=['ch','span','mapq','fwd_r1'])
    assert pq.ParquetFile(dest).metadata.num_rows==len(frag)
    stats=dict(name=k,accession=r.accession,**counts,median_length=float(np.median(frag["span"])),bytes=dest.stat().st_size,
               sha256=hash_file(dest),size=r.size,mtime_ns=r.mtime_ns)
    save(info,stats);output.unlink()
    log("completed",k,counts)
    return stats

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--assay",choices=TAGS,required=True)
    p.add_argument("--single")
    args=p.parse_args()
    m=original_bams()
    x=m.loc[m.assay.eq(args.assay)].copy()
    if args.single:x=x[x.name==args.single]
    assert len(x)>0
    # Files are independent and the default is serial to control concurrent I/O.
    if not args.single:write(x,DATA/f"{args.assay}_sources.tsv")
    rows=[one_library(r) for r in x.itertuples()]
    if not args.single:write(pd.DataFrame(rows),DATA/f"{args.assay}_bam.tsv")
