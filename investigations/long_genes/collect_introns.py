# investigations/long_genes/collect_introns.py
"""Count all reference-aligned bases with HTSlib, validate with the separate pysam records."""
from introns import *
from concurrent.futures import ThreadPoolExecutor
import json
from datetime import datetime,timezone

PROGRAM=STORE/'intron_pairs'
DEST=STORE/'counts'
DEST.mkdir(exist_ok=True)
DIRECT=read(TAB/'intron_check.tsv.gz')
REF=read(TAB/'intron_regions.tsv.gz').set_index('GeneID')
PROG_HASH=hash_file(PROGRAM)
MASK_HASH=hash_file(SAF)


def collect(row):
    name=row.public_name
    path=Path(row.bam)
    record=DEST/(name+'.json')
    out=DEST/(name+'.tsv')
    tmp=out.with_suffix('.partial')
    info=dict(sample=name,program_sha=PROG_HASH,saf_sha=MASK_HASH,bam=str(path),
               bytes=path.stat().st_size,mtime_ns=path.stat().st_mtime_ns)
    if record.exists():
        meta=json.loads(record.read_text())
        assert all(meta[k]==v for k,v in info.items()) and hash_file(out)==meta['sha256']
    else:
        cmd=[str(PROGRAM),str(SAF),str(path)]
        print(datetime.now(timezone.utc).isoformat(),shlex.join(cmd),flush=True)
        with tmp.open('wb') as handle:
            done=subprocess.run(cmd,stdout=handle,stderr=subprocess.PIPE,text=True)
        if done.returncode:
            print(done.stderr,flush=True)
            done.check_returncode()
        n,mapped,eligible,assigned=map(int,done.stderr.strip().split())
        tmp.replace(out)
        meta=dict(**info,n=n,mapped=mapped,eligible=eligible,assigned=assigned,sha256=hash_file(out))
    with pysam.AlignmentFile(path,'rb') as h:
        assert h.mapped==meta['mapped'] and h.mapped+h.unmapped==meta['n']
    d=read(out).set_index('GeneID')
    assert d.index.is_unique and set(d.index)==set(REF.index)
    d=d.loc[REF.index]
    assert (d.to_numpy()>=0).all() and (d.opposite+d.sense).sum()==meta['assigned']
    assert d.soft_clipped.le(d.sense).all()
    keep=DIRECT.loc[DIRECT['sample'].eq(name)].copy()
    if len(keep):
        key=keep.gid+'_'+keep.decile.astype(str)
        g=d.reindex(key,fill_value=0)
        hts=np.where(keep.direction.eq('sense'),g.sense,g.opposite)
        keep['htslib']=hts
        ix=keep.direct.ne(hts)
        if ix.any():print('differences',keep[ix].head(12).to_string(index=False),flush=True)
        assert not ix.any()
    meta.update(ntests=len(keep),sense=int(d.sense.sum()),opposite=int(d.opposite.sum()),
                  soft_clipped=int(d.soft_clipped.sum()),plain=int(d.no_clip_or_insertion.sum()))
    print(datetime.now(timezone.utc).isoformat(),'complete',meta,flush=True)
    if not record.exists():
        partial=record.with_suffix('.new')
        partial.write_text(json.dumps(meta,indent=2)+'\n')
        partial.replace(record)
    return meta,d,keep


def main(threads):
    samples=bam_list()
    order=samples.public_name.to_list()
    jobs=samples.assign(priority=~samples.public_name.isin(DIRECT['sample'])).sort_values('priority',kind='stable')
    with ThreadPoolExecutor(threads) as pool:
        sets=list(pool.map(collect,jobs.itertuples()))
    checks=pd.concat([q for _,_,q in sets if len(q)],ignore_index=True)
    assert len(checks)==len(DIRECT)
    write(checks,TAB/'intron_pairs_check.tsv.gz')
    audit=pd.DataFrame([r for r,_,_ in sets]).set_index('sample').loc[order]
    print(audit[['n','mapped','eligible','sense','opposite','soft_clipped','plain']].to_string(),flush=True)
    write(audit.reset_index(),TAB/'intron_pairs_depth.tsv')
    paired={r['sample']:d for r,d,_ in sets}
    for category in ['sense','opposite','no_clip_or_insertion','overlap']:
        y=REF.assign(**{k:paired[k][category] for k in order})
        write(y.reset_index(),TAB/f'intron_pairs_{category}.tsv.gz')
    a=read(TAB/'intron_sense.tsv.gz').set_index('GeneID').loc[REF.index,order]
    b=pd.DataFrame({k:paired[k].sense for k in order})
    assert (a<=b).all().all()
    print('paired/integral check',checks.htslib.sum(),checks.direct.sum(),(checks.htslib==checks.direct).sum())
    print('prior overlap requirement retained',int(a.values.sum()),int(b.values.sum()),a.values.sum()/b.values.sum())

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--threads',type=int,default=2)
    main(p.parse_args().threads)
