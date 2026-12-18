# investigations/acquisition/covariates.py
"""Chromatin and neighborhood measurements at normal-gain or normal-loss DNA windows."""
from tiles import *
from measure import get_signal,binned_average,tracks,pc_at
from bin_tracks import grid
import h5py,pyBigWig,pyarrow as pa,json
from argparse import ArgumentParser

NUCLEAR=R/'investigations/nuclear/results'
FRANK=W/'retained/nuclear/single'
EXT=W/'downloads/nuclear'
EXTERNAL={'d4':'H3K27ac_IVEd4_ctrl','d8':'H3K27ac_IVEd8_ctrl','d14':'H3K27ac_IVEd14_ctrl',
          'etv':'H3K27ac_IVEd8_etv1-sg1-2','brd':'H3K27ac_IVEd8_brd4-sg1-2','wt_brd':'P22_Brd4_WT'}
OLDER=['ub','k36me2','k36me3','z','zub','zac','gst','ac','me3','atac']
pa.set_io_thread_count(1);pa.set_cpu_count(1)


def panel():
    m=read(TAB/'panel_files.tsv').set_index('file')
    p=KEEP/'panel.parquet'
    assert hash_file(p)==m.loc[p.name,'sha256']
    x=pd.read_parquet(p,columns=['chrom','start','end','center'],use_threads=False)
    assert x.index.equals(pd.RangeIndex(len(x))) and (x.center==x.start+250).all()
    assert x.center.ge(2000).all() and x.center.le(x.chrom.map(LENGTHS)-2000).all()
    return x


def score(b,loc):
    # Exact 500, 1000 and 3000 bp (both flanks) measurements with the same interval as the fragment data.
    assert (loc%50==0).all()
    i=loc//50
    pref=np.r_[0.,np.cumsum(b,dtype=float)]
    a=pref[i+5]-pref[i-5]
    m=pref[i+10]-pref[i-10]
    f=pref[i+40]-pref[i-40]-m
    raw=np.column_stack([a/10.,m/20.,f/60.])
    simple=binned_average(b,loc[:5]-500,loc[:5]+500,50)
    np.testing.assert_allclose(raw[:5,1],simple,atol=2.e-5,rtol=1.e-5)
    j=i[len(i)//2]
    verify=[b[j-5:j+5].mean(dtype=float),b[j-10:j+10].mean(dtype=float),
            np.r_[b[j-40:j-10],b[j+10:j+40]].mean(dtype=float)]
    np.testing.assert_allclose(verify,raw[len(i)//2],atol=2.e-5,rtol=1.e-5)
    assert np.isfinite(raw).all() and np.min(raw)>-1.e-5
    return raw


def lab(x):
    m=tracks()
    use=(m.role.eq('primary')&((m.stage.eq('adult')&m.mark.isin(OLDER))|
         (m.stage.eq('P12')&m.mark.isin(['ub','ac','me3']))))|m.mark.eq('k4')
    m=m[use].reset_index(drop=True)
    print(m.groupby(['stage','mark','role','condition']).size().unstack(),flush=True)
    assert m.track.is_unique
    records=read(OUT/'tracks_qc.tsv')
    print('N',len(m),flush=True)
    blocks=[]
    for r in m.itertuples():
        p=S/(r.track+'.h5')
        dest=KEEP/'covariates'/(r.track+'.npy')
        stamp=dest.with_suffix('.json')
        original=records[records.track==r.track].sha256.dropna().unique().item()
        proof=dict(path=p.name,track=r.track,src=original,code=hash_file(Path(__file__)),
                   panel=read(TAB/'panel_files.tsv').set_index('file').loc['panel.parquet','sha256'])
        if stamp.exists():
            done=json.loads(stamp.read_text())
            assert all(proof[k]==done[k] for k in proof) and hash_file(dest)==done['output']
            blocks.append(np.load(dest))
            continue
        values=np.zeros((len(x),3),dtype='f4')
        with h5py.File(p,'r') as f:
            assert f.attrs['sha256']==original
            for c,i in x.groupby('chrom').indices.items():values[i]=score(f[c][:],x.center.values[i])
        np.save(dest,values)
        stamp.write_text(json.dumps(dict(**proof,output=hash_file(dest)),indent=2))
        print(r.track,np.round(values.mean(axis=0),3),flush=True)
        blocks.append(values)
    write(m,TAB/'covariate_sources.tsv')
    data=np.stack(blocks,axis=-1)
    results={}
    for (stage,mark),sub in m.groupby(['stage','mark']):
        name='lab_'+stage+'_'+mark
        for j,band in enumerate(['tile','near','flank']):
            for k,g in sub.groupby('condition'):
                y=data[:,j,g.index].astype(float)
                results[name+'_'+band+'_'+k]=np.log2(y+1).mean(1)
            pre=name+'_'+band+'_'
            if pre+'mut' in results:results[pre+'d']=results[pre+'mut']-results[pre+'ctrl']
    return pd.DataFrame(results)


def zhao(x):
    manifest=read(NUCLEAR/'external_marks.tsv').set_index('file')
    data={}
    for key,label in EXTERNAL.items():
        path=EXT/('GSE339012_'+label+'.bigwig')
        assert hash_file(path)==manifest.loc[path.name,'sha256']
        with pyBigWig.open(str(path)) as bw:
            y=np.empty((len(x),3),dtype='f4')
            for c,i in x.groupby('chrom').indices.items():
                v,_,_=grid(bw,c)
                y[i]=score(v,x.center.values[i])
                j=i[len(i)//3]
                p=int(x.center.iat[j])
                u=bw.stats(c,p-500,p+500,type='mean',exact=True)[0]
                np.testing.assert_allclose(u,y[j,1],atol=2.e-5,rtol=1.e-5)
        for j,band in enumerate(['tile','near','flank']):data['normal_'+key+'_'+band]=y[:,j]
        print(key,y.mean(0),flush=True)
    return pd.DataFrame(data)


def frank(x):
    files=read(NUCLEAR/'frank_valid_reads.tsv').merge(read(NUCLEAR/'frank_realignments.tsv'),
                                                     on='accession',validate='1:1')
    assert len(files)==4
    out={}
    for r in files.itertuples():
        f=FRANK/(r.accession+'.parquet')
        assert hash_file(f)==r.source==r.sha256
        d=pd.read_parquet(f,use_threads=False)
        sel=d[d.mapq.ge(30)].copy()
        rev=sel.reverse.to_numpy(dtype=bool)
        sel['site']=sel.start.to_numpy(dtype='i8')+np.where(rev,sel.span.to_numpy(dtype='i8')-1,0)
        dup=sel.duplicated(['ch','site','reverse'])
        sel=sel[~dup]
        values=np.zeros((len(x),3))
        n=0
        for c,i in x.groupby('chrom').indices.items():
            g=sel[sel.ch.eq(int(c[3:]))]
            pos=g.site.to_numpy()+np.where(g.reverse.astype(bool),-75,75)
            pos=np.sort(pos[(pos>=0)&(pos<LENGTHS[c])])
            n+=len(pos)
            center=x.center.to_numpy()[i]
            sums=np.stack([pos.searchsorted(center+w)-pos.searchsorted(center-w) for w in [250,500,2000]],axis=1)
            sums[:,2]-=sums[:,1]
            values[i]=sums
        assert n==r.dedup75 and values.min()>=0
        for j,band in enumerate(['tile','near','flank']):
            out[f'Frank_{r.age}_{r.rep}_{band}']=1.e6*values[:,j]/n
        print(r.accession,n,r.age,r.rep,values.sum(0),flush=True)
    return pd.DataFrame(out)


def regional(x):
    rna=pd.read_parquet(W/'retained/contacts/rna25.parquet',use_threads=False,
          columns=['chrom','start','cov_log','cov_change','near_100_change','near_500_change']).set_index(['chrom','start'])
    i=pd.MultiIndex.from_arrays([x.chrom,x.start//25000*25000])
    out=rna.reindex(i).reset_index(drop=True)
    for label in ['adult','P13']:
        z=pc_at(x,label)
        out[label+'_pc']=z.wt.where(z.clean.eq(True))
        out[label+'_pc_d']=z.delta.where(z.clean.eq(True))
    print(out.notna().sum(),flush=True)
    return out


def main():
    p=ArgumentParser()
    p.add_argument('source',choices=['lab','zhao','frank','regional'])
    tag=p.parse_args().source
    (KEEP/'covariates').mkdir(exist_ok=True)
    x=panel()
    y={'lab':lab,'zhao':zhao,'frank':frank,'regional':regional}[tag](x)
    assert len(y)==len(x) and x.index.equals(y.index)
    out=pd.concat([x,y],axis=1)
    target=KEEP/f'{tag}_covariates.parquet'
    out.to_parquet(target,index=False,compression='zstd')
    print(target,len(out),out.shape,hash_file(target),flush=True)


if __name__=='__main__':main()
