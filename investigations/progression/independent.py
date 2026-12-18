# investigations/progression/independent.py
"""Validate normal-body acetylation ranking with exact coverage and a second study."""
from data import *
import pyBigWig
from regions import clean

PUBLIC=HERE.parent/'polycomb/results/laas_original_files.tsv'
ZHAO=HERE.parent/'nuclear/results/external_marks.tsv'
DEST=W/'retained/progression'


def queries():
    g=read(OUT/'genes.tsv.gz')
    g['id']=g.gene_id
    base=COLUMNS+['id']
    r=[g[base].assign(panel='genes')]
    q=g[base].copy()
    v=(q.end-q.start)//5
    r.append(q.assign(panel='inner',start=q.start+v,end=q.end-v))
    r.append(q.assign(panel='tss',start=g.tss-1000,end=g.tss+1001))
    r.append(q.assign(panel='left',start=q.start-35000,end=q.start-10000))
    r.append(q.assign(panel='right',start=q.end+10000,end=q.end+35000))
    for p in ['ring','atac','ac','ub','me3']:
        x=fetch(p,'near',columns=COLUMNS+['source_row'])
        r.append(x[COLUMNS].assign(id=p+'_'+x.source_row.astype(str),panel=p))
    q=pd.read_parquet(W/'retained/contacts/multi25.parquet',columns=COLUMNS,use_threads=False)
    r.append(q.assign(panel='grid',id=q.chrom+'_'+q.start.astype(str)))
    for p,folder in [('lineage','lineage/loci'),('frank','development/frank')]:
        x=pd.read_parquet(W/f'retained/{folder}/anchors.parquet',columns=['chrom','center'],use_threads=False)
        assert x.index.equals(pd.RangeIndex(len(x)))
        r.append(x[['chrom']].assign(panel=p,id=p+'_'+x.index.astype(str),start=x.center-500,end=x.center+501))
    t=pd.concat(r,ignore_index=True)
    assert not t.duplicated(['panel','id']).any()
    ok=(t.start>=0)&(t.end<=t.chrom.map(LENGTHS))&(t.end>t.start)
    assert (~t.loc[~ok,'panel'].isin(['left','right'])).sum()==0
    return clean(t[ok].reset_index(drop=True))


def integral(bw,c,start,end,seed):
    iv=np.asarray(bw.intervals(c))
    a=iv[:,0].astype(int)
    b=iv[:,1].astype(int)
    y=iv[:,2]
    assert np.all(a[1:]>=b[:-1]) and np.all(b>a) and np.all(np.isfinite(y)) and y.min()>=0
    assert a[0]>=0 and b[-1]<=LENGTHS[c] and bw.chroms(c)==LENGTHS[c]
    def total(values):
        s=np.r_[0.,np.cumsum((b-a)*values,dtype=np.float64)]
        def at(u):
            j=np.searchsorted(b,u)
            k=np.minimum(j,len(a)-1)
            return s[j]+np.where(j==len(a),0.,np.maximum(0,u-a[k])*values[k])
        return at(end)-at(start)
    widths=total(np.ones_like(y))
    sums=total(y)
    ok=widths==(end-start)
    values=np.divide(sums,widths,where=ok,out=np.full(len(start),np.nan))
    # Use only fully covered intervals. Verify a separate query on the original file.
    sample=np.random.default_rng(seed).choice(np.flatnonzero(ok),12,replace=False)
    for j in sample:
        score=bw.stats(c,int(start[j]),int(end[j]),type='mean',exact=True)[0]
        assert np.isclose(values[j],score,atol=1.e-7,rtol=1.e-6)
    return np.maximum(values,0),dict(chrom=c,segments=len(a),query=len(start),complete=int(ok.sum()),
                       genomic_coverage=int((b-a).sum()),tested=len(sample))


def files():
    for r in read(PUBLIC).itertuples():
        yield r.age+'_'+r.role,W/'retained/polycomb/laas_bw'/(r.gsm+'.bw'),r.sha256
    for r in read(ZHAO).itertuples():
        if 'IVEd14_ctrl' in r.file:yield 'P20_IP',W/'downloads/nuclear'/r.file,r.sha256


def main():
    t=queries()
    print(t.groupby('panel').size(),flush=True)
    labels=[]
    rows=[]
    for name,path,h in files():
        assert hash_file(path)==h
        print(name,path,flush=True)
        out=DEST/f'control_{name}.parquet'
        chk=DEST/f'control_{name}.tsv'
        labels.append(name)
        q=t[COLUMNS+['id','panel']].copy()
        if out.exists() and chk.exists():
            z=pd.read_parquet(out, use_threads=False)
            audit=read(chk)
            assert q.equals(z[q.columns]) and audit.input_sha.eq(h).all() and audit.out_sha.eq(hash_file(out)).all()
            print('reused',name,flush=True)
        else:
            log=[]
            y=np.full(len(t),np.nan)
            with pyBigWig.open(str(path)) as bw:
                for c,ix in t.groupby('chrom').indices.items():
                    y[ix],a=integral(bw,c,t.start.to_numpy()[ix],t.end.to_numpy()[ix],int(c[3:])+4213)
                    log.append(a)
                    print(name,c,a['complete'],a['query'],flush=True)
            z=q.assign(**{name:y})
            temp=out.with_suffix('.partial')
            z.to_parquet(temp,index=False,compression='zstd')
            temp.replace(out)
            audit=pd.DataFrame(log).assign(mark=name,path=str(path),input_sha=h,out_sha=hash_file(out))
            write(audit,chk)
        rows.append(audit)
        t[name]=z[name]
    assert set(labels)=={'P20_IP','P21_IP','P7_IP','P21_input','P7_input'}
    r=read(TAB/'reference_signal.tsv.gz')
    a=t.merge(r[['id','panel',*COLUMNS,'d14']],on=['id','panel',*COLUMNS],how='inner',validate='one_to_one')
    print(len(a),len(r),'shared mean error',np.max(np.abs(a.P20_IP-a.d14)))
    assert len(a)==len(r) and np.allclose(a.P20_IP,a.d14,rtol=1.e-6,atol=1.e-7)
    print(t[labels].isna().sum().to_string(),flush=True)
    write(pd.concat(rows),TAB/'independent_qc.tsv')
    write(t,TAB/'independent_measurements.tsv.gz',float_format='%.10g')
if __name__=='__main__':main()
