# investigations/dyads/radial.py
"""Profiles of the odds of classified modification and the relative abundance of its forms."""
from contrasts import *
from regions import clean
import json
from time import monotonic

BOUNDARIES=[-1,100,200,300,400,500,750,1000,1500,2000,3000,5000,10000,20000]
BANDS=[('core',0,200),('flank',501,2000)]+[(str(lo+1)+'_'+str(hi),lo+1,hi)
                                            for lo,hi in zip(BOUNDARIES[:-1],BOUNDARIES[1:])]
FOLDS={'all':list(range(4)),'batch1':[0,2],'batch2':[1,3],'F1':[0],'F2':[1],'M1':[2],'M2':[3]}
LABELS=['m0','h0','m1','h1','mm','mh','hm','hh']
FOLDER=TMP/'radial'
FOLDER.mkdir(exist_ok=True,parents=True)


def anchors():
    keep=['atac_gain','atac_loss','atac_other','ac_gain','ac_loss','ub_gain','ub_loss','ring_gain',
          'ring_loss','me3_gain','me3_loss','frank_Early','frank_Late','frank_Both']
    d=[]
    for name,t in panels():
        if name not in keep:continue
        z=t[['chrom','center']].copy()
        assert not z.duplicated().any()
        z['panel']=name
        z['start']=z.center-20000
        z['end']=z.center+20001
        z['wide']=clean(z).clean & (z.start>=0) & (z.end<=z.chrom.map(LENGTHS))
        d.append(z[['chrom','center','panel','wide']])
    return pd.concat(d,ignore_index=True)


def prefix(y,groups):
    v=y[:,16:].reshape(-1,8,2)*.01
    out=np.zeros((1+len(v),len(groups),8),float)
    for j,g in enumerate(groups):
        a=v[:,g].mean(axis=1)
        b=v[:,np.array(g)+4].mean(axis=1)
        d=out[1:,j]
        d[:,:2]=a
        d[:,2:4]=b
        d[:,4:]=(a[:,:,None]*b[:,None,:]).reshape(-1,4)
    # Group continuous columns for cache locality while taking sums along dyad positions.
    np.cumsum(out,axis=0,out=out)
    return out


def region(cum,pos,u,lo,hi):
    a=np.searchsorted(pos,u-hi)
    b=np.searchsorted(pos,u+hi+1)
    v=cum[b]-cum[a]
    n=b-a
    if lo>0:
        i=np.searchsorted(pos,u-lo+1)
        j=np.searchsorted(pos,u+lo)
        v-=cum[j]-cum[i]
        n-=j-i
    assert (n>=0).all()
    return n,v


def chromosome(chrom,groups,resume):
    start=monotonic()
    f=FOLDER/(chrom+'.parquet')
    check=FOLDER/(chrom+'.json')
    if resume and f.exists() and check.is_file():
        info=json.loads(check.read_text())
        assert hash_file(f)==info['hash'] and info['source']==hash_file(Path(__file__))
        print('reused',chrom)
        return info
    pos,y=grid(chrom,'fractions')
    cum=prefix(y,list(FOLDS.values()))
    z=groups[groups.chrom.eq(chrom)].reset_index(drop=True)
    save=[z[['panel','chrom','center','wide']].copy()]
    rows=[]
    for band,lo,hi in BANDS:
        n,v=region(cum,pos,z.center.to_numpy(),lo,hi)
        if band in ['core','flank']:
            labels=[band+'_'+fold+'_'+name for fold in FOLDS for name in LABELS]
            data=np.divide(v,n[:,None,None],out=np.full_like(v,np.nan),where=n[:,None,None]>0)
            save.append(pd.DataFrame(data.reshape(len(z),-1),columns=labels).assign(**{band+'_n':n}))
        # Include the primary support. Remove additional wide-window artifacts in secondary curves.
        for panel,idx in z.groupby('panel').indices.items():
            k=idx[n[idx]>0]
            for mask in ['original','wide'] if band in ['core','flank'] else ['wide']:
                ok=k if mask=='original' else k[z.wide.to_numpy()[k]]
                if len(ok)==0:continue
                for mode in ['locus','site']:
                    weights=np.ones(len(ok)) if mode=='site' else 1./n[ok]
                    total=weights@v[ok].reshape(len(ok),-1)
                    for j,fold in enumerate(FOLDS):
                        rec=dict(panel=panel,chrom=chrom,band=band,lo=lo,hi=hi,fold=fold,mask=mask,
                                 mode=mode,n=len(ok),n_sites=n[ok].sum(),denom=n[ok].sum() if mode=='site' else len(ok))
                        rec.update(dict(zip(LABELS,total[j*8:(j+1)*8])))
                        rows.append(rec)
    x=pd.concat(save,axis=1)
    x.to_parquet(f,index=False,compression='zstd')
    g=f.with_suffix('.tsv.gz')
    write(pd.DataFrame(rows),g,float_format='%.13g')
    info=dict(chrom=chrom,n=len(x),summaries=len(rows),source=hash_file(Path(__file__)),hash=hash_file(f),sums=hash_file(g))
    check.write_text(json.dumps(info,indent=2)+'\n')
    print(chrom,len(x),'seconds',round(monotonic()-start,1),flush=True)
    return info


def score(x):
    """Convert empirical moments into percentage-point contrasts and log2 ratios."""
    a,b,c,d,mm,mh,hm,hh=np.moveaxis(x,-1,0)
    s0=a+b
    s1=c+d
    ss=mm+mh+hm+hh
    assert np.min([s0,s1,ss,mh,hm,s1-ss,s0-ss])>0
    return dict(ctrl_S=100*s0,mut_S=100*s1,ctrl_M=a*100,ctrl_H=b*100,mut_M=c*100,mut_H=d*100,
                M=(c-a)*100,H=(d-b)*100,S=(s1-s0)*100,share=100*(mh-hm)/ss,
                HU=100*(d-b+hm-mh),HM=100*(mh-hm),
                log_HM=np.log2(mh/hm),log_SU=np.log2((s1-ss)/(s0-ss)),
                cycle=np.log2((d-mh-hh)/(b-hm-hh))-np.log2((c-mm-hm)/(a-mm-mh))-np.log2(mh/hm))


def summary(index):
    parts=[]
    for it in index.itertuples():
        f=FOLDER/(it.chrom+'.tsv.gz')
        assert hash_file(f)==it.sums
        parts.append(read(f))
    d=pd.concat(parts,ignore_index=True)
    keys=['panel','band','lo','hi','mode','mask','fold']
    by=d.groupby(keys)[['n','n_sites','denom']+LABELS].sum().reset_index()
    values=score(by[LABELS].to_numpy()/by.denom.to_numpy()[:,None])
    result=by.assign(**values)
    # Matched pool t intervals and ranges. The chromosome and sample questions differ.
    pair=result[result.fold.isin(['F1','F2','M1','M2'])]
    p=pair.groupby(keys[:-1])[list(values)]
    assert p.size().eq(4).all()
    observed=p.mean()
    h=p.std()*student.ppf(.975,3)/2
    pair_summary=pd.concat([observed.add_suffix('_paired'),(observed-h).add_suffix('_lo'),
                            (observed+h).add_suffix('_hi'),p.min().add_suffix('_min'),p.max().add_suffix('_max')],axis=1)
    with_ci=result[result.fold.eq('all')].merge(pair_summary.reset_index(),on=keys[:-1],validate='one_to_one')
    check=read(TAB/'state_ratios.tsv').query("stage=='adult' and position!='gap'").rename(columns={'position':'band'})
    old=with_ci.query("mask=='original' and mode=='locus'").merge(check,on=['panel','band'],validate='one_to_one')
    assert len(old)==2*by.panel.nunique()
    for var,src in [('log_HM','H_M'),('log_SU','S_U'),('HM','from_H_M'),('HU','from_H_U')]:
        np.testing.assert_allclose(old[var],old[src],atol=1.e-6)
    write(result,TAB/'distance_libraries.tsv.gz',float_format='%.10g')
    write(with_ci,TAB/'distance_summary.tsv.gz',float_format='%.10g')
    print('independent measurement check',len(old),flush=True)
    print(with_ci.query("panel=='atac_loss' and mode=='locus' and mask=='wide'").sort_values(['lo','hi'])[
        ['band','n','n_sites','M','H','S','log_HM','log_HM_lo','log_HM_hi','log_SU','cycle']].round(3).to_string(index=False))


if __name__=='__main__':
    p=ArgumentParser()
    p.add_argument('--resume',action='store_true')
    p.add_argument('--summary',action='store_true')
    q=p.parse_args()
    manifest=TAB/'radial_inputs.tsv'
    if not q.summary:
        a=anchors()
        jobs=[chromosome(c,a,q.resume) for c in AUTO]
        write(pd.DataFrame(jobs),manifest)
    summary(read(manifest))
