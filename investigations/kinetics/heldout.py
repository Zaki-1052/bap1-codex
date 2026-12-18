# investigations/kinetics/heldout.py
"""Evaluate time fractions learned on other chromosomes and a separate sex's pools."""
from groups import *
from flows import compare,fit
from evaluate import observed,correct
from collections import defaultdict

STRATA=['at_least_20','at_least_10','at_least_30','no_ub_ring','ac_down','ac_up','ac_middle','atac_call_down',
        'k4_and_ring','k4_without_ring','ring_without_k4','neither','distal','h_up','h_down','h_stable',
        'band_20','band_25','band_30','band_35','band_40']


def array(block):
    lookup=[]
    for e,a in FOLDS:
        x=block[(block.early==e)&(block.late==a)]
        _,held=age_indices(e,a)
        keys=pd.MultiIndex.from_product([AUTO,held.ravel()],names=['chrom','offset'])
        t=x.set_index(['chrom','offset']).reindex(keys,fill_value=0)
        arr=t[['n','mc','hmc']].to_numpy().reshape(19,4,2,3)
        assert np.all(arr[:,0,0,0,None,None]==arr[:,:,:,0])
        lookup.append(arr)
    return np.stack(lookup)


def mean(d,include,sex):
    x=d[include,:,sex,:].sum(0)
    n=x[0,0]
    assert np.all(x[:,0]==n)
    if not n:return 0,None
    v=x[:,1:]/n
    return int(n),np.column_stack([100.-v.sum(1),v])


def main():
    obs=read(OUTPUT/'composition_chrom.tsv.gz')
    data={(kind,subset):array(d) for (kind,subset),d in obs.groupby(['direction','selection']) if subset in STRATA}
    pred=[];cal=[];skips=[]
    for j,(e,a) in enumerate(FOLDS):
        for sex,f in product(range(2),range(5)):
            target=(np.arange(19)%5)==f
            head=dict(early=e,late=a,test=['F','M'][sex],fold=f)
            verify={}
            for kind in ['gain','loss']:
                n,x=mean(data[kind,'at_least_20'][j],~target,1-sex)
                cs,ms,ce,me=x
                est=compare(cs,ce,ms,me,kind)
                assert est['status']=='fitted'
                verify[kind]=(est['progress'],est['progress_linear'])
                cal.append({**head,'direction':kind,'n':n,**est})
            for (kind,subset),source in data.items():
                n,x=mean(source[j],target,sex)
                info=dict(**head,direction=kind,selection=subset,n=n)
                if n<50:
                    skips.append(dict(**info,reason='too few'))
                    continue
                cs,ms,ce,me=x
                model,reason=fit(cs,ce,kind)
                if model is None:
                    skips.append(dict(**info,reason=reason))
                    continue
                for trained,(t,frac) in verify.items():
                    projected=model.predict(ms,t)
                    linear=ms+frac*(ce-cs)
                    result=dict(**info,trained=trained,t=t,frac=frac)
                    for metric,w in [('t',np.array([0.,1.,1.])),('h',np.array([0.,0.,1.])),('m',np.array([0.,1.,0.]))]:
                        result[metric+'_observed']=me@w
                        result[metric+'_stage']=ms@w
                        result[metric+'_wt_change']=(ce-cs)@w
                        result[metric+'_predicted']=projected@w
                        result[metric+'_linear']=linear@w
                        result[metric+'_error']=(me-projected)@w
                        result[metric+'_linear_error']=(me-linear)@w
                    pred.append(result)
    print('target sets',len(pred),'ineligible',len(skips))
    write(pd.DataFrame(cal),OUTPUT/'training.tsv',float_format='%.12g')
    write(pd.DataFrame(skips,columns=['early','late','test','fold','direction','selection','n','reason']),
          OUTPUT/'ineligible.tsv')
    p=pd.DataFrame(pred)
    write(p,OUTPUT/'heldout_predictions.tsv.gz',float_format='%.12g')
    stats=[]
    for key,q in p.groupby(['direction','selection','trained']):
        # Within one disjoint test sex and DNA screening definition, combine held-out chromosome
        # groups in proportion to their measured window counts. Give each split equal weight.
        for metric in ['t','h','m']:
            by=[]
            for labels,z in q.groupby(['early','late','test']):
                if len(z)!=5:continue
                vals={}
                for suffix in ['observed','stage','linear','wt_change','predicted','error','linear_error']:
                    y=z[metric+'_'+suffix].values
                    vals[suffix]=np.average(y,weights=z.n)
                    if suffix in ['error','linear_error']:
                        vals[suffix+'_mae']=np.average(abs(y),weights=z.n)
                by.append(vals)
            if not by:continue
            averages=pd.DataFrame(by)
            record=dict(zip(['direction','selection','trained'],key))
            stats.append(dict(**record,metric=metric,complete=len(by),**averages.mean().to_dict(),
                      err_min=averages.error.min(),err_max=averages.error.max()))
    summary=pd.DataFrame(stats)
    write(summary,OUTPUT/'heldout.tsv',float_format='%.10g')
    assert summary.query("selection=='at_least_20'").complete.eq(8).all()
    show=summary.query("selection in ['at_least_20','k4_and_ring','ac_up','ac_down'] and metric!='m' and (trained==direction or selection=='at_least_20')")
    print(show[['direction','selection','trained','metric','complete','observed','predicted','linear',
                'error','linear_error','error_mae','linear_error_mae','err_min','err_max']].round(3).to_string(index=False))


if __name__=='__main__':main()
