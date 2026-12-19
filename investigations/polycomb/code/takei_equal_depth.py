# investigations/polycomb/code/takei_equal_depth.py
"""Compare granule and non-granule reference predictivity at a matched number of cells and spots."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from helpers import AUTO,TAB,read,write,hash_file
from takei_rebuild import metadata,SPOTS,CELLS
from takei_reference import CROSSWALK,STUDY
from takei_predict import regional,TARGETS_COMMON,fit
from takei_association import MAIN

PAIRS=['Bergmann','Purkinje']
NREP=12
SEED=781652
OUTPUT=STUDY/'equal_depth.npz'
STAT=TAB/'takei_depth_inputs.tsv'


def check_rule():
    controls=read(TAB/'takei_assigned_markers.tsv')
    x=controls[controls.marker.isin(MAIN)&controls.cell.isin(['Granule',*PAIRS])]
    assert len(x)==len(MAIN)*(len(PAIRS)+1)
    if x.strict.sum()==x.n.sum():
        return False
    if x.inclusive.sum()==x.n.sum():
        return True
    raise ValueError('The archive threshold rule did not reproduce all selected marker fractions')


def prepare(data,cell,rep,fov,rule):
    # Match the number of contributors exactly within each field of view, then pair
    # cells by observed spot count to avoid unnecessarily discarding usable spots.
    opts=data[data.cell_type.isin(['Granule',cell])].reset_index(drop=True)
    grouped=opts.groupby('cellID').indices
    annot=opts.groupby('cellID').cell_type.first()
    counts=opts.groupby('cellID').size()
    lookup={name:annot.index[annot.eq(name)].to_numpy() for name in ['Granule',cell]}
    size=min(len(v) for v in lookup.values())
    if not size:
        raise ValueError((cell,rep,fov,'no common field support'))
    positions=opts.bin_number.to_numpy(dtype='i4')
    score=opts[MAIN].to_numpy(dtype='f4')
    masks=score>=1.5 if rule else score>1.5
    return opts,grouped,counts,lookup,size,positions,masks


def select_cells(prepared,cell,draw,rep,fov):
    opts,grouped,counts,lookup,size,positions,masks=prepared
    rng=np.random.default_rng([SEED,rep,fov,draw,PAIRS.index(cell)])
    paired=[]
    for key in ['Granule',cell]:
        labels=rng.choice(lookup[key],size=size,replace=False)
        paired.append(labels[np.argsort(counts.loc[labels].to_numpy(),kind='stable')])
    ids=[[],[]]
    trace=[]
    for first,second in zip(*paired,strict=True):
        k=min(len(grouped[first]),len(grouped[second]))
        assert k>0
        trace.append(dict(contrast=cell,repeat=draw,rep=rep,fov=fov,
                          granule_cell=first,matched_cell=second,spots=k,
                          granule_available=len(grouped[first]),matched_available=len(grouped[second])))
        for i,v in enumerate([first,second]):
            idx=grouped[v]
            take=idx if len(idx)==k else rng.choice(idx,size=k,replace=False)
            ids[i].append(take)
    return [np.concatenate(q) for q in ids],trace


def samples():
    rule=check_rule()
    sources,rows=metadata('both')
    nbin=rows.bin_id.nunique()
    shape=(len(PAIRS),NREP,2,nbin,len(MAIN)+1)
    sums=np.zeros(shape,dtype='i4')
    ledger=[]
    for rep,fov,path in sources:
        print('field',rep,fov,flush=True)
        x=pd.read_parquet(path,columns=['cellID','leiden','bin_number','dbscan_ldp_nbr_allele',*MAIN],use_threads=False)
        x['cell_type']=x.leiden.map(CELLS)
        # The archived fractions exclude DNA spots left unclustered in this allele column.
        x=x[x.bin_number.ge(0)&x.cell_type.isin(['Granule',*PAIRS])&x.dbscan_ldp_nbr_allele.gt(0)].copy()
        assert x[MAIN].notna().all().all()
        for j,cell in enumerate(PAIRS):
            prepared=prepare(x,cell,rep,fov,rule)
            opts,_,_,_,_,positions,masks=prepared
            for draw in range(NREP):
                obs,info=select_cells(prepared,cell,draw,rep,fov)
                ledger.extend(info)
                assert len(obs[0])==len(obs[1])
                for i,index in enumerate(obs):
                    z=positions[index]
                    count=np.bincount(z,minlength=nbin)
                    assert count.sum()==len(index)
                    sums[j,draw,i,:,0]+=count.astype('i4')
                    if draw==0:
                        sample=opts.iloc[index]
                        assert sample.cell_type.eq('Granule' if i==0 else cell).all()
                        np.testing.assert_array_equal(sample.bin_number,z)
                    for k,mark in enumerate(MAIN,1):
                        keep=masks[index,k-1]
                        n=np.bincount(z[keep],minlength=nbin)
                        if draw==0:
                            direct=sample[mark].ge(1.5) if rule else sample[mark].gt(1.5)
                            np.testing.assert_array_equal(n,np.bincount(sample.bin_number[direct],minlength=nbin))
                        sums[j,draw,i,:,k]+=n.astype('i4')
            del prepared,opts,positions,masks,sample
    assert np.array_equal(sums[:,:,0,:,0].sum(axis=2),sums[:,:,1,:,0].sum(axis=2))
    assert (sums[:,:,:,:,0,None]>=sums[:,:,:,:,1:]).all()
    np.savez_compressed(OUTPUT,sums=sums)
    selection=pd.DataFrame(ledger)
    for key in ['granule_cell','matched_cell']:
        assert not selection.duplicated(['contrast','repeat','rep','fov',key]).any()
    write(selection,TAB/'takei_depth_sampled_cells.tsv.gz')
    write(pd.DataFrame([dict(path=OUTPUT,sha=hash_file(OUTPUT),bytes=OUTPUT.stat().st_size,seed=SEED,
                      threshold_inclusive=rule,draws=NREP)]),STAT)
    print(selection.groupby(['contrast','repeat']).spots.agg(['size','sum']).to_string())


def predict_result(x,y,names):
    fitted=np.empty_like(y)
    for c in AUTO:
        test=names==c
        fitted[test]=fit(x,y,~test,test)
    loss=(y-fitted)**2
    return np.stack([loss[names==c].sum(axis=0) for c in AUTO])


def model():
    manifest=read(STAT)
    assert hash_file(OUTPUT)==manifest.sha.item() and manifest.draws.item()==NREP
    with np.load(OUTPUT) as payload:
        counts=payload['sums']
    targets,controls=regional('fraction')
    index=pd.read_parquet(CROSSWALK,use_threads=False)
    ids=pd.Index(index.bin_id).get_indexer(targets.bin_id)
    assert ids.min()>=0
    report=[]
    errors=[]
    for j,cell in enumerate(PAIRS):
        x=counts[j][:,:,ids,:]
        assert x.shape==(NREP,2,len(ids),len(MAIN)+1)
        keep=x[:,:,:,0].min(axis=(0,1))>=10
        # Compare full profiles and all repeated matched profiles on identical genomic locations.
        d=targets[keep].reset_index(drop=True)
        p=x[:,:,keep].astype('f8')
        values=p[:,:,:,1:]/p[:,:,:,0,None]
        assert np.isfinite(values).all()
        y=d[TARGETS_COMMON].to_numpy()
        chrom=d.chrom.to_numpy()
        sums=np.stack([((y-y.mean(axis=0))**2)[chrom==c].sum(axis=0) for c in AUTO])
        assert set(chrom)==set(AUTO) and sums.sum(axis=0).min()>0
        for description,names in controls.items():
            cov=d[names].to_numpy()
            baseline=predict_result(cov,y,chrom)
            for iteration in range(-1,NREP):
                scores=[]
                for i,key in enumerate(['Granule',cell]):
                    probes=d[[key+'_'+z for z in MAIN]].to_numpy() if iteration<0 else values[iteration,i]
                    scores.append(predict_result(np.column_stack([cov,probes]),y,chrom))
                first,other=scores
                for t,target in enumerate(TARGETS_COMMON):
                    denom=sums[:,t].sum()
                    v=dict(other=cell,target=target,adjust=description,repeat=iteration,n=len(d))
                    report.append(dict(**v,gain=(baseline[:,t]-first[:,t]).sum()/denom,
                                 other_gain=(baseline[:,t]-other[:,t]).sum()/denom,
                                 advantage=(other[:,t]-first[:,t]).sum()/denom))
                    for i,c in enumerate(AUTO):
                        errors.append(dict(**v,chrom=c,difference=other[i,t]-first[i,t],denominator=sums[i,t]))
            print(cell,description,len(d),flush=True)
    all_results=pd.DataFrame(report)
    obs=pd.DataFrame(errors)
    write(all_results,TAB/'takei_depth_per_draw.tsv')
    write(obs,TAB/'takei_depth_per_chrom.tsv.gz')
    summary=[]
    rng=np.random.default_rng(SEED)
    draws=rng.multinomial(19,np.full(19,1/19),4000)
    for key,d in all_results.groupby(['other','target','adjust']):
        other,target,model=key
        m=obs[(obs.other==other)&(obs.target==target)&(obs.adjust==model)]
        full=m[m.repeat<0].set_index('chrom').loc[AUTO]
        balanced=m[m.repeat>=0].groupby('chrom')[['difference','denominator']].mean().loc[AUTO]
        q=d[d.repeat>=0]
        denom=draws@balanced.denominator.to_numpy()
        assert denom.min()>0
        boot=draws@balanced.difference.to_numpy()/denom
        raw=draws@full.difference.to_numpy()/denom
        v=balanced.difference.sum()/balanced.denominator.sum()
        np.testing.assert_allclose(v,q.advantage.mean(),atol=1.e-9)
        summary.append(dict(other=other,target=target,adjust=model,n=q.n.iat[0],
             full=d.loc[d.repeat<0,'advantage'].item(),balanced=v,low=np.quantile(boot,.025),high=np.quantile(boot,.975),
             difference=v-d.loc[d.repeat<0,'advantage'].item(),diff_low=np.quantile(boot-raw,.025),
             diff_high=np.quantile(boot-raw,.975),min_draw=q.advantage.min(),max_draw=q.advantage.max(),
             granule_gain=q.gain.mean(),other_gain=q.other_gain.mean()))
    table=pd.DataFrame(summary)
    write(table,TAB/'takei_depth_summary.tsv')
    print(table[table.target.isin(['me3_d','k36me2_d'])].round(4).to_string(index=False))


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('stage',choices=['sample','fit'])
    o=parser.parse_args()
    samples() if o.stage=='sample' else model()
