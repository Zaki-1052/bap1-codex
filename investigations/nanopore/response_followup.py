# investigations/nanopore/response_followup.py
"""Post-result checks of whether the sign or the size of external strand differences matters."""
import argparse
from time import monotonic
from data import np,pd,TAB,write,read,profiles,AUTO
from design import measurements,predictor,MICE
from regions import SPLITS
from phenotype import (score_external,matrix,centered,ALL,OUTCOME,SETS,POLARITY,save)
from response_summary import fit,predict,baseline,MAIN,flatten,YLAB
import tails

MAGNITUDE=['abs_dT','abs_dH','across_dT','across_dH','abs_A_align','abs_TET_align','abs_A_H','abs_TET_H']
ALTERNATIVE=['B_align','D1_align','E1_align','TH_align']
ADDED=MAGNITUDE+ALTERNATIVE
FIELDS=ALL+ADDED


def extra(d,idx,profile):
    orientations=predictor(profile,np.arange(4096),'strand')[:,:7]
    orientations/=np.sqrt(np.mean(orientations**2,axis=0))
    x=orientations[d['words'][idx]]
    values=[measurements(d['mouse'][idx,j]) for j in range(2)]
    delta=np.stack([v[:,0,[0,2]]-v[:,1,[0,2]] for v in values],axis=1)*10.
    avg=delta.mean(1)
    size=np.column_stack([np.abs(avg),delta[:,0]*delta[:,1],
                          np.abs(avg[:,0,None]*x[:,[0,2]]),np.abs(avg[:,1,None]*x[:,[0,2]])])
    alt=avg[:,0,None]*x[:,[1,6,4,3]]
    assert size.shape==(len(idx),len(MAGNITUDE)) and alt.shape==(len(idx),len(ALTERNATIVE))
    return np.column_stack([size,alt])


def collect():
    d=tails.get()
    profile=profiles()
    rows=[]
    stats=[]
    for i,chrom in enumerate(AUTO,1):
        t=monotonic()
        idx=np.flatnonzero(d['chrom']==i)
        ext=score_external(d,idx,profile)
        additional=extra(d,idx,profile)
        for key in SPLITS:
            z=np.column_stack([matrix(d,idx,key,ext),additional])
            np.testing.assert_allclose(np.abs(z[:,[ALL.index(v) for v in MAIN]]),
                                       additional[:,4:6],atol=1.e-10)
            for group in SETS:
                sel=d['groups'][group,key][idx]
                x,w,n=centered(z[sel],d['region'][idx[sel]])
                gram=(x.T*w)@x
                rows.append(dict(chrom=chrom,group=group,split=key,tiles=len(n),dyads=sel.sum()))
                stats.append((gram+gram.T)/2)
        print(chrom,len(rows),round(monotonic()-t,2),flush=True)
    save('additional',stats,rows,FIELDS)


def summarize():
    index=read(TAB/'additional_index.tsv',dtype={'split':str})
    with np.load(TAB/'additional_moments.npz') as f:
        assert f['fields'].tolist()==FIELDS
        array=f['values']
    a,b=np.triu_indices(len(FIELDS))
    slopes=[]
    predictability=[]
    conditions=[]
    for group in SETS:
        sub=index[index.group==group]
        order=sub.set_index(['split','chrom']).index.get_indexer(pd.MultiIndex.from_product([SPLITS,AUTO]))
        assert (order>=0).all()
        cov=np.zeros((4,19,len(FIELDS),len(FIELDS)))
        cov[:,:,a,b]=array[sub.index.to_numpy()[order]].reshape(4,19,-1)
        cov[:,:,b,a]=cov[:,:,a,b]
        full=cov.sum(axis=1,keepdims=True)
        omit=np.concatenate([full,full-cov],axis=1)
        base=baseline('primary','quality')
        for model,extra_terms in [('replicate',[]),('magnitude',MAGNITUDE),('specificity',ADDED)]:
            vars=MAIN+extra_terms
            beta,condition=fit(omit,FIELDS,base,vars)
            info=dict(group=group,model=model)
            conditions.append(dict(**info,max_condition=condition))
            flatten(slopes,beta.mean(-1),[vars,YLAB],['variable','outcome'],info,False)
            cv=predict(cov,FIELDS,base+extra_terms,MAIN)
            flatten(predictability,cv,[YLAB,['base','plus_strand','increment']],
                    ['outcome','model_score'],info,False)
    d=pd.concat(slopes,ignore_index=True)
    p=pd.concat(predictability,ignore_index=True)
    # The primary coefficients and cross-validated scores must reappear when added terms are omitted.
    for calc,file,indexcols in [(d,'phenotype_effects.tsv.gz',['variable','outcome']),
                                (p,'phenotype_predict.tsv.gz',['model_score','outcome'])]:
        idx=['group',*indexcols]
        a=calc[calc.model.eq('replicate')].set_index(idx).sort_index()
        orig=read(TAB/file)
        b=orig[(orig.model=='quality')&orig['sample'].eq('mean')&(orig.version=='primary')].set_index(idx).sort_index()
        assert a.index.equals(b.index)
        np.testing.assert_allclose(a.value,b.value,atol=1.e-8)
    write(d,TAB/'additional_effects.tsv.gz',float_format='%.10g')
    write(p,TAB/'additional_predict.tsv.gz',float_format='%.10g')
    write(pd.DataFrame(conditions),TAB/'additional_condition.tsv')
    print(d[d.outcome.eq('total_adult')&d.variable.isin([*MAIN,'abs_A_align','B_align'])].pivot(
        index=['group','variable'],columns='model',values='value').round(4).to_string())
    print(p[p.outcome.eq('total_adult')&p.model_score.eq('increment')].pivot(
        index='group',columns='model',values='value').round(4).to_string())


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('mode',choices=['all','summary'])
    if ap.parse_args().mode=='all':collect()
    summarize()
