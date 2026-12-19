# reviews/mixture_critique/heldout.py
"""Physical bounds on total variation and substitution, using independent adult screens."""
import numpy as np
import pandas as pd

from measurements import (site_data,pools_by_type,per_window,read,save,ids,
                          SEVEN,SCREENS,SEXES,PRIOR,RANDOM,DRAWS)

CUTS=(100,50,20,10,5)
NAMES=['ctrl','mut','early','early_mut']
BOOT=np.vstack([np.ones((1,19)),np.random.default_rng(RANDOM).multinomial(19,[1/19]*19,size=DRAWS)])


def rank_windows(q,libs,lab,screen,arm):
    choices=np.flatnonzero((q.arm==arm)&q['gain'+screen])
    c,m=[ids(libs,'adult',int(screen[1]),gt) for gt in ('control','mutant')]
    delta=lab[:,m].mean(1)-lab[:,c].mean(1)
    signed=delta if arm=='B' else -delta
    order=choices[np.argsort(-signed[choices],kind='stable')]
    return order,delta[order]


def rows(q,libs,index,y,pilot,lab,atlas):
    pilots={}
    for batch in (1,2):
        z=pilot[:,2*(batch-1):2*batch]
        pilots[batch]=per_window(index,np.column_stack([y,z]),np.isfinite(z).all(1))
    q7=np.column_stack([y,atlas[:,:len(SEVEN)]])
    seven=per_window(index,q7,np.isfinite(q7).all(1))
    lab_dyads=q.n.to_numpy()
    table=[]
    for s in SCREENS:
        batch=3-int(s[1])
        c,m=[ids(libs,'adult',batch,gt) for gt in ['control','mutant']]
        e,f=[ids(libs,'P12',3-int(s[0]),gt) for gt in ['control','mutant']]
        ranks={arm:rank_windows(q,libs,lab,s,arm) for arm in ['A','B']}
        for a,(order,scores) in ranks.items():
            for rank,(i,d) in enumerate(zip(order,scores),1):
                table.append(dict(screen=s,arm=a,chrom=q.at[i,'chrom'],start=q.at[i,'start'],
                                  training_delta=d,rank=rank,total=len(order)))
        for spec,n,x in [('all',lab_dyads,lab),('shared7',*seven),('pilot',*pilots[batch])]:
            ref=SEVEN if spec=='shared7' else []
            for label,cc,mm,ee,ff in [('mean',c,m,e,f),('female',c[:1],m[:1],e[:1],f[:1]),
                                     ('male',c[1:],m[1:],e[1:],f[1:])]:
                if spec=='pilot' and label!='male': continue
                values=np.column_stack([x[:,ix].mean(1) for ix in [cc,mm,ee,ff]])
                assay='evoC' if spec!='pilot' else 'evoC_pilot_sites'
                if ref:values=np.column_stack([values,x[:,16:]])
                tag=dict(spec=spec,assay=assay,batch=batch,unit=label,screen=s)
                yield tag,ranks,n,values,NAMES+ref
                if spec=='pilot':
                    yield {**tag,'assay':'WGBS'},ranks,n,x[:,16:],NAMES[:2]
    save(table,'ranks.tsv.gz')


def summarize(v,names):
    # Input is B - A oriented when evaluating magnitude. Keep signed genotype effects.
    a,b=v[:,0],v[:,1]
    d_a=a[:,1]-a[:,0]
    d_b=b[:,1]-b[:,0]
    excess=d_b-d_a
    ans={'delta_A':d_a,'delta_B':d_b,'contrast':excess,
         'TV':np.maximum(np.abs(d_a),np.abs(d_b)),'TV_allow_offset':np.abs(excess)/2}
    def replacement(c,d):
        assert np.all((0<c)&(c<100))
        return np.maximum(-d/c,d/(100-c))
    if np.all((v[:,:,:2]>0)&(v[:,:,:2]<100)):
        ans['replace_control']=100*np.maximum(replacement(a[:,0],d_a),replacement(b[:,0],d_b))
        ans['needed_A_at_half']=a[:,0]+d_a*2
        ans['needed_B_at_half']=b[:,0]+d_b*2
    for j,field in enumerate(names):
        ans[field+'_A']=a[:,j]
        ans[field+'_B']=b[:,j]
        ans[field+'_D']=a[:,j]-b[:,j]
    if 'early' in names:
        ans['delta_early_A']=a[:,3]-a[:,2]
        ans['delta_early_B']=b[:,3]-b[:,2]
        ans['delay_contrast']=(b[:,2]-a[:,2])-(b[:,0]-a[:,0])
    if 'Granule' in names:
        r=names.index('Granule')
        ans['span']=np.ptp(a[:,r:]-b[:,r:],axis=1)
        ans['gap']=excess-ans['span']
        ans['replace_granule']=100*np.maximum(replacement(a[:,r],d_a),replacement(b[:,r],d_b))
    return ans


def measure(q,libs,index,y,depth,pilot,lab,atlas):
    summ=[]; bychrom=[]; splitrows=[]; grouped={}
    chrom=q.chrom.to_numpy()-1
    for tag,order,n,values,names in rows(q,libs,index,y,pilot,lab,atlas):
        for pct in CUTS:
            arms=[]; support={}
            for panel,(inds,scores) in order.items():
                k=int(np.ceil(len(inds)*pct/100))
                chosen=inds[:k]
                valid=chosen[n[chosen]>0]
                assert np.isfinite(values[valid]).all()
                support[panel+'_selected']=k
                support[panel+'_supported']=len(valid)
                support[panel+'_dyads']=n[valid].sum()
                info=np.column_stack([np.ones(len(valid)),values[valid]])
                stats=np.vstack([np.bincount(chrom[valid],weights=col,minlength=19) for col in info.T]).T
                for j,data in enumerate(stats):
                    bychrom.append(dict(**tag,pct=pct,panel=panel,chrom=j+1,
                                       windows=int(data[0]),**dict(zip(names,data[1:]))))
                sample=BOOT@stats
                if np.any(sample[:,0]==0):
                    raise ValueError(f'Empty chromosome draw {tag} {pct} {panel}')
                means=sample[:,1:]/sample[:,:1]
                np.testing.assert_allclose(means[0],values[valid].mean(0),atol=1e-10)
                arms.append(means)
            data=np.stack(arms,axis=1)
            metrics=summarize(data,names)
            splitrows.append(dict(**tag,pct=pct,**support,**{k:x[0] for k,x in metrics.items()}))
            key=(tag['spec'],tag['assay'],tag['unit'],pct)
            grouped.setdefault((*key,tag['batch']),[]).append((data,names))
            if tag['spec']!='pilot':
                grouped.setdefault((*key,'both'),[]).append((data,names))
    save(bychrom,'chromosome_sums.tsv.gz')
    splits=save(splitrows,'split_results.tsv')
    for (spec,assay,unit,pct,batch),items in grouped.items():
        assert len(items)==(4 if batch=='both' else 2)
        assert all(z[1]==items[0][1] for z in items)
        both=np.mean(np.stack([v for v,nms in items]),axis=0)
        for field,x in summarize(both,items[0][1]).items():
            lo,hi=np.quantile(x[1:],[.025,.975])
            summ.append(dict(spec=spec,assay=assay,unit=unit,pct=pct,batch=batch,term=field,
                             value=x[0],lower=lo,upper=hi))
    report=save(summ,'bounds.tsv')
    # Independently reproduce the two pilot results and four all_lab means.
    baseline=read(PRIOR/'mature_pilot.tsv')
    for pair in (1,2):
        b=baseline[(baseline['mode']=='shared_pilot')&(baseline.term=='WGBS')&(baseline.pair==pair)]
        check=report[(report.assay=='WGBS')&(report.batch==pair)&(report.pct==100)]
        for name,target in [('K4_RING','delta_A'),('ac_loss','delta_B')]:
            np.testing.assert_allclose(b[b.group==name].estimate.item(),check[check.term==target].value.item(),atol=1e-7)
    print('Verified WGBS pilot against original',flush=True)
    print(report[(report.unit=='mean')&(report.batch=='both')&report.term.isin(
        ['delta_A','delta_B','TV','TV_allow_offset','replace_control','replace_granule','gap'])].round(3).to_string(index=False))
    print(report[(report.spec=='pilot')&(report.pct.isin([100,10]))&report.term.isin(
        ['delta_A','delta_B','TV','contrast','replace_control'])].round(3).to_string(index=False))
    print(splits[(splits.spec=='all')&(splits.pct==10)][[
        'batch','screen','unit','A_supported','B_supported','delta_A','delta_B','TV','replace_control']])


if __name__=='__main__':
    data=site_data()
    atlas,_=pools_by_type(data[2])
    measure(*data,atlas)
