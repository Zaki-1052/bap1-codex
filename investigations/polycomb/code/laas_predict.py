# investigations/polycomb/code/laas_predict.py
"""What does the normal P7-to-P21 reference add to adult H3K27me3 response estimates?"""
from joint import *
from specificity_panel import FOLDER

ASSAYS=['H3K36me2','H3K36me3','H3K9me3','H3K27ac','H3K27me3']
def align():
    q=test_frame('all')
    v=read(TAB/'laas_all_regions.tsv.gz')
    z=pd.read_parquet(FOLDER/'public_windows.parquet',columns=['landmark','part','clean'],use_threads=False)
    assert v.landmark.equals(z.landmark) and v.part.equals(z.part)
    v['clean']=z.clean
    study=v[v.landmark.str.startswith('ub_')].set_index('landmark',verify_integrity=True).loc[q.landmark]
    assert study.chrom.to_list()==q.chrom.to_list() and np.max(abs((study.start+2000).to_numpy()-q.center.to_numpy()))<=500
    rows={}
    # Compare ranks within the same panel. Single public tracks cannot support quantitative age differences.
    for mark in ASSAYS:
        for version in ['IP','adj']:
            names=[]
            for age in ['P7','P21']:
                name=f'{mark}_{version}_{age}'
                x=study[f'{age}_{mark}_{version}'].to_numpy()
                assert np.isfinite(x).all()
                ranks=st.rankdata(x[study.clean])/study.clean.sum()
                scores=np.full(len(study),np.nan)
                scores[study.clean]=ranks
                rows[name]=scores
                names.append(name)
            rows[f'{mark}_{version}_shift']=rows[names[1]]-rows[names[0]]
    d=pd.concat([q,pd.DataFrame(rows)],axis=1)
    print('retained after rounded common mask',study.clean.sum(),'of',len(d))
    return d[study.clean.to_numpy()].reset_index(drop=True),list(rows)

def correlations(d,scores):
    table=[]
    for label,sub in [('all',d),('training',d[~d.held]),('holdout',d[d.held])]:
        markers=['me3_d','me3_c','e_me3_d','k36me2_c','k36me2_d','k36me3_c','k36me3_d','ac_d','atac_d','ring_d']
        data=sub[scores+markers]
        rank=data.rank().to_numpy()
        valid=np.isfinite(rank).all(axis=1)
        assert valid.all()
        def corr(v):
            return np.corrcoef(v,rowvar=False)[:len(scores),len(scores):]
        main=corr(rank)
        other=np.stack([corr(rank[sub.chrom.to_numpy()!=chrom]) for chrom in sorted(sub.chrom.unique())])
        assert np.isfinite(other).all()
        n=len(other)
        spread=st.t.ppf(.975,n-1)*np.sqrt(((other-other.mean(axis=0))**2).sum(axis=0)*(n-1)/n)
        for i,key in enumerate(scores):
            for j,mark in enumerate(markers):
                r=main[i,j];u=spread[i,j]
                table.append([label,key,mark,len(sub),n,r,r-u,r+u,other[:,i,j].min(),other[:,i,j].max()])
    q=pd.DataFrame(table,columns=['scope','reference','mark','n','n_chrom','rho','low','high','minimum','maximum'])
    write(q,TAB/'laas_correlations.tsv')
    print(q[q.scope.eq('all')&q.reference.str.contains('adj')].pivot(index='reference',columns='mark',values='rho').round(3).to_string())

def predict_reference(d):
    # Compare with the initial exploratory models at the same sites. All laboratory labels have been seen.
    additions={k:[f'{k}_adj_P7',f'{k}_adj_P21'] for k in ASSAYS}
    additions['all_public']=sum(additions.values(),[])
    base=sets()['begin']
    pair=base+['e_me3_d','k36me2_d']
    features={'begin':base,'begin_two':pair,'all':sets()['all']}
    for tag,cols in additions.items():
        features[tag]=cols
        features['base_'+tag]=base+cols
        features['pair_'+tag]=pair+cols
    features['all_but_K36me3']=[v for v in features['all'] if 'k36me3' not in v]
    features['all_plus_public']=features['all']+additions['all_public']
    target=['me3_d','focal_d']
    counts=[]
    for name in ['training','holdout','all']:
        if name=='training':a,b=d[~d.held],None
        elif name=='holdout':a,b=d[~d.held],d[d.held]
        else:a,b=d,None
        fit,detail,trace=grouped_analysis(a,features,target,test=b)
        assert len(trace)==(len(b) if b is not None else len(a))
        counts.append(fit.assign(cohort=name))
        write(detail,TAB/f'laas_model_blocks_{name}.tsv.gz')
    out=pd.concat(counts,ignore_index=True)
    write(out,TAB/'laas_models.tsv')
    print(out[out.outcome.eq('me3_d')].pivot(index='model',columns='cohort',values='q2').round(4).to_string())
if __name__=='__main__':
    sites,features=align()
    correlations(sites,features)
    predict_reference(sites)
