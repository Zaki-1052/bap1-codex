# investigations/architecture/code/regions.py
"""Where within a region do the two modification trajectories diverge?"""
from omics import *
import bioframe as bf
key=['chrom','start','end']
def masks():
    source=RESEARCH/'results/core'
    g=pd.read_csv(source/'genes.tsv.gz',sep='\t')
    coding=g[g.gene_type=='protein_coding']
    reg=pd.concat([pd.read_csv(source/k,sep='\t',usecols=key) for k in ('ac.tsv.gz','atac.tsv.gz','islands.tsv.gz')])
    reg=reg.assign(start=(reg.start-2000).clip(lower=0),end=reg.end+2000)
    m={'reg':bf.merge(reg[key]),'gene':bf.merge(coding[key]),
       'long':bf.merge(coding[(coding.end-coding.start)>=100000][key]),
       'any50':bf.merge(g.assign(start=(g.start-50000).clip(lower=0),end=g.end+50000)[key])}
    return m
def included(intervals,pos):
    assert (intervals.start.to_numpy()[1:]>intervals.end.to_numpy()[:-1]).all()
    n=np.searchsorted(intervals.start,pos,side='right')
    return n>np.searchsorted(intervals.end,pos,side='right')
def run():
    d,b=load()
    matched=read('matched.tsv.gz').query("form=='mid'")
    idx=np.r_[matched.gain_idx,matched.loss_idx]
    assert len(set(idx))==426
    u=pd.read_parquet(WORK/'retained/contacts/pc1_bins.parquet',use_threads=False)
    u=u[u.clean].copy()
    u['idx']=centered(u,u.start)
    u=u[u.idx.isin(idx)].copy()
    direction=np.where(u.idx.isin(matched.gain_idx),1,-1)
    u['follow']=((u.adult_ctrl-u.P13_ctrl)*direction>0)&((u.adult_mut-u.P13_mut)*direction>0)
    u['small']=(u.P13_change.abs()<.10)&(u.adult_change.abs()<.10)
    m=masks()
    n=read('site_counts.tsv').set_index('idx').n_common
    z=read('omics_values.tsv.gz').set_index('idx')
    cells=read('omics_tracks.tsv').query("mark=='hmc'").sample_id.to_numpy()
    rows=[]
    for c in AUTOS:
        with np.load(WORK/'retained/cg'/f'{c}.npz') as file:
            x=file['rates'];p=file['pos']
            assert np.array_equal(cells,file['sample_id'])
        sub=u[u.chrom==c]
        valid=np.isin(p//25000,sub.start//25000)&np.all(x>=0,axis=(1,2))
        p=p[valid];x=x[valid].astype('d')/10
        if not len(p):continue
        indices=(p+500000)//SIZE+IX[c,0]
        assert set(indices)<=set(idx)
        near={k:included(v[v.chrom==c].sort_values('start'),p) for k,v in m.items()}
        bins=np.isin(p//25000,sub.loc[sub.follow,'start']//25000)
        small=np.isin(p//25000,sub.loc[sub.small,'start']//25000)
        assays={'all':np.ones(len(p),bool),'reg':near['reg'],'outside':~near['reg'],'coding':near['gene'],'long':near['long'],
                'intergenic':~(near['reg']|near['gene']),'remote':~(near['reg']|near['any50']),
                'follow':bins,'small':small,'follow_small':bins&small}
        for label,keep in assays.items():
            if not keep.any():continue
            keys,iv,freq=np.unique(indices[keep],return_inverse=True,return_counts=True)
            val=x[keep].reshape(-1,32)
            means=np.stack([np.bincount(iv,v)/freq for v in val.T],axis=1)
            if label=='all':
                np.testing.assert_array_equal(freq,n.loc[keys])
                np.testing.assert_allclose(means,z.loc[keys,[s+'_'+v for s in cells for v in ('mc','hmc')]],atol=1.e-6)
            rows.append(pd.DataFrame(means,columns=[s+'_'+v for s in cells for v in ('mc','hmc')]).assign(idx=keys,sites=freq,mask=label))
        print(c,len(x))
    detail=pd.concat(rows)
    write(detail,'sites.tsv.gz')
    out=[]
    for label,subset in detail.groupby('mask'):
        area=subset.set_index('idx').reindex(idx)
        ok=np.vstack(np.split(area.sites.fillna(0).to_numpy(),2)).min(axis=0)>=100
        g=matched[ok]
        print(label,len(g))
        if len(g)<10:continue
        m,h=[area[[s+'_'+v for s in cells]].to_numpy() for v in ('mc','hmc')]
        for name,val in {'mc':m,'hmc':h,'total':m+h,'share':100*h/(m+h)}.items():
            gain,loss=np.split(val,2)
            gain=gain[ok]; loss=loss[ok]
            y=gain-loss
            mat=np.column_stack([v.mean(1) for v in np.split(y,4,axis=1)])
            ch=pd.get_dummies(g.chrom).to_numpy(float)
            nn=ch.shape[1]
            draws=np.random.default_rng(566).multinomial(nn,np.repeat(1/nn,nn),3000)
            spatial=draws@(ch.T@mat)/(draws@ch.sum(0))[:,None]
            for k,contrast in CON.items():
                ci=np.quantile(spatial@contrast,[.025,.975])
                sub=lambda v:np.array([a.mean() for a in np.split(v,4,axis=1)])@contrast
                out.append(dict(mask=label,pairs=len(g),n_chr=nn,sites=int(area.sites.to_numpy()[np.tile(ok,2)].sum()),
                     measure=name,contrast=k,gain=sub(gain),loss=sub(loss),chr_lo=ci[0],chr_hi=ci[1],
                     pos=(mat@contrast>0).sum(),**welch(np.split(y.mean(axis=0),4),contrast)))
    write(pd.DataFrame(out),'within_regions.tsv')
if __name__=='__main__':run()
