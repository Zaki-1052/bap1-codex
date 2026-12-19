# investigations/nanopore/endpoints.py
"""Balance the tissue-specific total endpoint using disjoint control sets, then compare external H slopes."""
import argparse
from time import monotonic
from data import np,pd,read,write,TAB,AUTO,profiles,LABELS,ACQ,W
from design import Design,read_chrom,sites,safe_ratio,predictor
from cortex import verify_li,capture
from ace_counts import load as ace_load
from summarize import interval
from regions import SPLITS,held,source

ARMS=['stable','gain','loss']
NCORE=6
MEASURES=['ACE_H','nanopore_H','CBM2_H','CBM3_H','nanopore_T']
FEATURE=['A','B','TM','D1','gc','extra_cg']
STATE=['s_early','s_late','h_early','h_late']
P=NCORE
BINS=20


def tile_moments(prof,d,eligible,ace):
    """De-mean per eligible tile once. Later comparisons only alter the weights of whole tiles."""
    idx=np.flatnonzero(eligible)
    groups=d['region'][idx]
    raw=d['mouse'][idx]
    depth=raw[:,:,:,:3].sum(axis=3,dtype='i4')
    total=raw[:,:,:,:2].sum(axis=3,dtype='i4')/depth
    h=raw[:,:,:,0]/depth
    y=100*np.stack([ace[idx,:,0]/ace[idx,:,1],h.mean(1),h[:,0],h[:,1],total.mean(1)],axis=-1)
    assert y.shape==(len(idx),2,len(MEASURES)) and np.isfinite(y).all()
    values=[]
    for kind in ['dyad','strand']:
        x=predictor(prof,d['words'][idx],kind)[:,[LABELS.index(k) for k in FEATURE]]
        z=Design(kind,x,groups)
        response=y.mean(1) if kind=='dyad' else y[:,0]-y[:,1]
        xy=np.column_stack([x,response])
        gram=np.stack([z.reduce(xy*col[:,None]) for col in z.weighted_x.T],axis=1)
        np.testing.assert_allclose(gram.sum(0)[:,:P],z.cov,atol=1.e-7)
        np.testing.assert_allclose(gram.sum(0)[:,P:],z.weighted_x.T@response,atol=1.e-7)
        avg=z.reduce(response)/z.n[:,None]
        values.append(np.column_stack([avg,gram.reshape(len(avg),-1)]))
    return groups[z.start],z.n,np.column_stack(values)


def measurements(c,d,li,ok,tiles):
    region=d['region']
    nt=len(d['start'])
    denom=np.bincount(region[ok],minlength=nt)
    means=np.column_stack([safe_ratio(np.bincount(region[ok],weights=v[ok],minlength=nt),denom) for v in li.T])
    tab=source.tiles.load(c,['start','clean','n','wide',*[f'total{i}' for i in [0,1,2,3,8,9,10,11]]],True)
    tab=tab[tab.clean&tab.n.ge(5)]
    np.testing.assert_array_equal(tab.start.values,d['start'])
    assert tab.wide.values[tiles].all() and np.min(denom[tiles])>=5
    for key in SPLITS:
        a,b=map(int,key)
        i0=np.arange(a+1,8,2)
        j0=np.arange(4-a,8,2)
        li_design=np.column_stack([means[:,i0].mean(1),means[:,b-1],means[:,j0].mean(1),means[:,2-b]])
        discovery,out=source.age_indices(a,b)
        pools=[discovery[:2],discovery[2:],out[0],out[2]]
        cb_design=np.column_stack([tab[[f'total{k}' for k in ids]].to_numpy(float).mean(1) for ids in pools])
        for tissue,states in [('cortex',li_design[tiles]),('cerebellum',cb_design[tiles])]:
            age=states[:,1]-states[:,0]
            masks=[np.abs(age)<=5,age>=20,age<=-20]
            if tissue=='cerebellum':
                for name,mask in zip(ARMS,masks):
                    np.testing.assert_array_equal(d['groups'][name,key][tiles],mask)
            bins=np.minimum(19,np.floor(np.round(states[:,1]/5.,9)).astype('i4'))
            assert (bins>=0).all() and (bins<20).all()
            yield tissue,key,masks,states,bins


def collect():
    verify_li()
    profile=profiles()
    rows=[]
    sums=[]
    for c in AUTO:
        start=monotonic()
        d=read_chrom(c)
        ok,good,means,li=capture(c,d)
        ace=ace_load(c,'WT.Neuron')[d['index']]
        elig=sites(d,ok&good[d['region']]&(d['minimum']>=5)&(ace[:,:,1].min(axis=1)>=5))
        tiles,n,agg=tile_moments(profile,d,elig,ace)
        for tissue,key,masks,states,bins in measurements(c,d,li,ok,tiles):
            labels=np.full(len(tiles),-1,dtype='i4')
            for i,mask in enumerate(masks):labels[mask]=i*BINS+bins[mask]
            keep=labels>=0
            packed=np.column_stack([np.ones(len(tiles)),n,states,agg])[keep]
            values=np.column_stack([np.bincount(labels[keep],weights=x,minlength=len(ARMS)*BINS)
                                    for x in packed.T]).reshape(len(ARMS),BINS,-1)
            sums.append(values)
            rows.append(dict(chrom=c,tissue=tissue,split=key,tiles=len(tiles),dyads=n.sum()))
        print(c,round(monotonic()-start,2),'seconds',flush=True)
    write(pd.DataFrame(rows),TAB/'endpoint_index.tsv')
    np.savez_compressed(TAB/'endpoint_moments.npz',values=np.stack(sums),arms=ARMS,features=FEATURE,
                        measures=MEASURES,states=STATE)


def final_stat(totals,kind):
    counts=totals[...,0]
    assert np.all(counts>0)
    state=totals[...,2:6]/counts[...,None]
    y=totals[...,6:].reshape(*totals.shape[:-1],2,-1)[...,(kind=='strand')*1,:]
    mean=y[...,:len(MEASURES)]/counts[...,None]
    gram=y[...,len(MEASURES):].reshape(*totals.shape[:-1],P,-1)
    n=4 if kind=='strand' else 6
    cov=gram[...,:n,:n]
    cross=gram[...,:n,P:]
    assert np.max(np.linalg.cond(cov))<1.e4
    beta=np.linalg.solve(cov,cross)
    columns=[*STATE,*['mean_'+v for v in MEASURES],*['TM_'+v for v in MEASURES],*['A_'+v for v in MEASURES]]
    return columns,np.concatenate([state,mean,beta[...,2,:],beta[...,0,:]],axis=-1)


def summarize():
    index=read(TAB/'endpoint_index.tsv',dtype={'split':str})
    with np.load(TAB/'endpoint_moments.npz') as f:
        assert f['features'].tolist()==FEATURE and f['measures'].tolist()==MEASURES
        values=f['values']
    out=[]
    support=[]
    grid=[]
    for tissue,subset in index.groupby('tissue'):
        sort=subset.set_index(['split','chrom']).index.get_indexer(pd.MultiIndex.from_product([SPLITS,AUTO]))
        assert (sort>=0).all()
        per=values[subset.index.to_numpy()[sort]].reshape(4,19,len(ARMS),BINS,-1)
        full=per.sum(1,keepdims=True)
        stats=np.concatenate([full,full-per],axis=1)
        for width in [5,10,100]:
            binned=stats.reshape(4,20,len(ARMS),100//width,width//5,-1).sum(axis=4)
            freq=binned[...,0]
            for other in ['gain','stable']:
                left=ARMS.index('loss')
                right=ARMS.index(other)
                common=np.minimum(freq[:,:,left],freq[:,:,right])
                weight=safe_ratio(common[:,:,None,:],freq[:,:,[left,right],:])
                paired=(binned[:,:,[left,right]]*weight[...,None]).sum(axis=3)
                np.testing.assert_allclose(paired[:,:,0,0],paired[:,:,1,0])
                for j,key in enumerate(SPLITS):
                    for k,arm in enumerate(['loss',other]):
                        v=freq[j,0,ARMS.index(arm)]
                        w=weight[j,0,k]
                        present=w>0
                        support.append(dict(tissue=tissue,width=width,split=key,reference=other,arm=arm,
                                             base_tiles=v.sum(),overlap_tiles=v[present].sum(),match=(v*w).sum(),
                                             dyads=binned[j,0,ARMS.index(arm),present,1].sum(),
                                             effective=(v@w)**2/(v@(w*w))))
                for kind in ['dyad','strand']:
                    cols,raw=final_stat(paired,kind)
                    for j,arm in enumerate(['loss',other,'loss_minus_reference']):
                        x=raw[:,:,j] if j<2 else raw[:,:,0]-raw[:,:,1]
                        q=interval(x)
                        for k,metric in enumerate(cols):
                            if kind=='strand' and metric in STATE:continue
                            out.append(dict(tissue=tissue,width=width,kind=kind,reference=other,arm=arm,metric=metric,
                                            **{p:a[k] for p,a in q.items()}))
            if width!=10:continue
            for i,arm in enumerate(ARMS):
                for j in range(10):
                    z=binned[:,:,i,j,:]
                    counts=z[:,0,0]
                    for kind in ['dyad','strand']:
                        # Some bins are structurally empty, e.g. gain below 20%. Report their counts.
                        info=dict(tissue=tissue,arm=arm,kind=kind,lower=10*j,n_min=counts.min(),n_max=counts.max())
                        if np.min(z[...,0])<50:
                            grid.append(dict(**info,metric='too_sparse'))
                            continue
                        cols,raw=final_stat(z,kind)
                        q=interval(raw)
                        for k,metric in enumerate(cols):
                            grid.append(dict(**info,metric=metric,**{p:a[k] for p,a in q.items()}))
    frame=pd.DataFrame(out)
    write(frame,TAB/'endpoint_matches.tsv.gz',float_format='%.10g')
    write(pd.DataFrame(grid),TAB/'endpoint_bins.tsv.gz',float_format='%.10g')
    write(pd.DataFrame(support),TAB/'endpoint_support.tsv',float_format='%.10g')
    cols=['TM_ACE_H','TM_nanopore_H','s_late','h_late','h_early']
    print(frame[frame.metric.isin(cols)].pivot(index=['tissue','kind','reference','width','arm'],columns='metric',values='value').round(3).to_string())
    # The unmatched analysis must numerically reproduce the independently accumulated tissue split results.
    prior=read(TAB/'cortex.tsv.gz')
    for row in frame[(frame.width==100)&frame.arm.eq('loss')&frame.metric.isin(['TM_ACE_H','TM_nanopore_H'])].itertuples():
        group='Li_split_loss' if row.tissue=='cortex' else 'Cb_loss'
        ref=prior[(prior.group==group)&(prior.version=='neuron')&(prior.kind==row.kind)&
                  (prior.estimate=='common_TM')&(prior.measure==row.metric[3:])]
        np.testing.assert_allclose(row.value,ref.value.item(),atol=1.e-8)
    print('unmatched H slopes agree with the independent cortical calculation')


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('mode',choices=['all','summary'])
    if p.parse_args().mode=='all':collect()
    summarize()
