# investigations/direction/li_strand.py
"""Re-read strand data from the same published allC records of Li et al.

Verify the exact downloaded files and all 16-byte autosomal oriented
record hashes against the already completed dyad study before extracting
strand counts. Keep only CpG measurements on the shared coordinate grid.
"""
from strands import *
import shutil
sys.path.insert(0,str(R/'investigations/ring_dna'))
import li_cg as li

TEMP=W/'scratch/direction/li'
ORIGINAL=RD/'li_counts.tsv'
DNA=KEEP/'Li'


def keep(r,meta,encoded):
    records=np.memmap(encoded,dtype='<u4',mode='r',shape=(meta['strand_calls'],4))
    chrom=records[:,0]%32
    first=np.r_[0,np.flatnonzero(chrom[1:]!=chrom[:-1])+1,len(chrom)]
    order=chrom[first[:-1]].astype(int)
    assert sorted(order)==list(range(1,20))
    prior=GR/'li'/f'{r.gsm}.npz'
    saved=read(ORIGINAL).set_index('gsm').loc[r.gsm]
    assert hash_file(prior)==saved.sha256 and hash_file(li.EXE)==saved.executable
    arrays={};checks=[]
    with np.load(prior) as ref:
        for h,c in enumerate(AUTO,1):
            seg=int(np.flatnonzero(order==h).item())
            obs=records[first[seg]:first[seg+1]]
            strand=(obs[:,0]>32).astype('i4')
            where=obs[:,1].astype('i8')
            assert np.all(np.diff(where+strand)>0)
            pos=get(c)[0]
            ix=pos.searchsorted(where)
            ok=(ix<len(pos))&(pos[np.minimum(ix,len(pos)-1)]==where)
            counts=np.zeros((len(pos),2,2),dtype='<u4')
            counts[ix[ok],strand[ok]]=obs[ok,2:]
            assert (counts[:,:,0]<=counts[:,:,1]).all()
            with np.load(C/(c+'.npz')) as a:allpos=a['pos']
            idx=allpos.searchsorted(pos)
            np.testing.assert_array_equal(allpos[idx],pos)
            np.testing.assert_array_equal(ref[c][idx],counts.sum(1,dtype='u8'))
            n=counts[:,:,1]
            checks.append(dict(chrom=c,sample=r.gsm,sites=len(pos),plus=int((n[:,0]>0).sum()),
                  minus=int((n[:,1]>0).sum()),both=int((n.min(1)>0).sum()),both3=int((n.min(1)>=3).sum()),
                  covered=int(n.sum()),modified=int(counts[:,:,0].sum())))
            arrays[c]=counts
    return arrays,checks


def run_one(r):
    info=read(ORIGINAL).set_index('gsm').loc[r.gsm]
    assert r.assembly=='mm10' and r.title==info['sample'] and r.url==info.allc
    assert info.source_bytes==r.size
    signature=dict(gsm=r.gsm,expected=info.source,table=info.temporary,implementation=hash_file(Path(__file__)),
        extract=hash_file(li.PROGRAM),parser=hash_file(Path(li.__file__)),grid=hash_file(pub.TAB/'grid.tsv'),
        original=hash_file(ORIGINAL))
    dest=DNA/(r.gsm+'.npz')
    rec=dest.with_suffix('.json')
    src=TEMP/r.file
    encoded=TEMP/(r.gsm+'.bin')
    if rec.exists():
        st=json.loads(rec.read_text())
        assert st['signature']==signature and st['sha256']==hash_file(dest)
    else:
        gib=1024**3
        space=shutil.disk_usage(W).free/gib
        need=max(0.,r.size-(src.stat().st_size if src.exists() else 0))/gib+.8
        li.log('GiB available and expected',space,need)
        if space<53+need:raise RuntimeError(('review staging capacity',space,need))
        li.download(r,src)
        assert hash_file(src)==info.source and src.stat().st_size==r.size
        meta=li.parse(r,src,encoded)
        for k in ['source','temporary','executable','cpp','parser','lines','minus','strand_calls','m_tot','coverage_tot']:
            if meta[k]!=info[k]:raise ValueError(('check parser revision and rerun dyads first',r.gsm,k))
        li.log(r.gsm,'verified all strand records, same source as dyad study')
        arrays,check=keep(r,meta,encoded)
        np.savez_compressed(dest,**arrays)
        with np.load(dest) as f:
            for c in AUTO:np.testing.assert_array_equal(f[c],arrays[c])
        st=dict(signature=signature,sha256=hash_file(dest),bytes=dest.stat().st_size,counts=check)
        tmp=rec.with_suffix('.new');tmp.write_text(json.dumps(st,indent=2));tmp.replace(rec)
    for item in [src,encoded,encoded.with_suffix('.json')]:
        assert item.resolve()==item and item.parent==TEMP
        if item.exists():item.unlink()
    li.log('checked and cleaned own scratch',r.gsm,st['bytes'],st['sha256'])
    return dict(**signature,bytes=st['bytes'],sha256=st['sha256']),st['counts']


def run(stage):
    TEMP.mkdir(exist_ok=True,parents=True);DNA.mkdir(exist_ok=True)
    t=read(li.SOURCE).query('published')
    assert list(t.gsm)==pub.LI
    if stage=='P39':t=t.iloc[:4]
    elif stage=='P0':t=t.iloc[4:]
    else:raise ValueError(stage)
    files=[];checks=[]
    for r in t.itertuples():
        entry,rows=run_one(r)
        files.append(entry);checks.extend(rows)
    write(pd.DataFrame(files),TAB/f'files_li_{stage}.tsv')
    write(pd.DataFrame(checks),TAB/f'counts_li_{stage}.tsv')


if __name__=='__main__':
    p=ArgumentParser()
    p.add_argument('stage',choices=['P39','P0'])
    run(p.parse_args().stage)
