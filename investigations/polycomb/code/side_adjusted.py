# investigations/polycomb/code/side_adjusted.py
"""Sensitivity to additional covariates and shared sample identity in the K36 side assignments."""
from side_response import *
from side_dna import from_sites
from window_rna_test import counts as rna_counts

def join_data(d):
    dna=from_sites(read(TAB/'side_dna_values.tsv.gz'),d)
    qc=qc_samples()
    _,_,q,rna=rna_counts()
    assert d.landmark.equals(q.landmark)
    ok={}
    for r in REGIONS:
        n=dna[r]['ncg'].min(axis=1)
        ok[r]=n>=1
        signal=dna[r]['signal']
        for k in (1,2):
            match=qc.stage.eq('adult')&qc.condition.eq('control')&qc.batch.eq(k)
            assert match.sum()==2
            a=signal[:,:,match,:].mean(axis=2)
            for j,mark in enumerate(('mc','hmc')):
                val=a[:,:,j]
                d[f'{r}_side_{mark}_b{k}']=val[:,1]-val[:,0]
                d[f'{r}_side_{mark}_b{k}_sq']=val[:,1]**2-val[:,0]**2
        for prefix,v,pc in [('rna',rna[r],.25),('z',dna[r]['z'],1.)]:
            x=np.log2(pc+v)
            b,c=np.split(x,2,axis=2)
            d[f'{r}_side_{prefix}_c2']=(b[:,1]-b[:,0]).mean(axis=1)
            d[f'{r}_side_{prefix}_d2']=((c[:,1]-c[:,0])-(b[:,1]-b[:,0])).mean(axis=1)
    return ok

def test(d,raw,k36):
    ok=join_data(d)
    samples=read(TAB/'k36_metadata.tsv')
    overlap=samples[samples.tag.isin([3200,3201])]
    assert len(overlap)==4 and (overlap.rep==1).all()
    no_pair1={step for step,(choose,baseline,held) in enumerate(pairs('balanced')) if 0 in held}
    assert len(no_pair1)==12
    groups=[];markers=[];ledgers=[]
    # Separate the variables entering the original local balance.
    alternatives={'k36_only':[], 'baseline':['ub_c','ac_c','atac_c','gc','cg'],
        'with_ub':['ub_c','ac_c','atac_c','gc','cg','ub_d'],
        'with_ac':['ub_c','ac_c','atac_c','gc','cg','ac_d'],'without_k36':BASE}
    methyl={k:[f'{mark}_b{k}{mode}' for mark in ['mc','hmc'] for mode in ['','_sq']] for k in (1,2)}
    z=['z_c2','z_d2']
    rna=['rna_c2','rna_d2']
    context=z+['atac_d','P7','P21','P21_k36','P21_ac','P7_ac']
    plans={'no_pair1':[],'z':z,'b1':methyl[1],'b2':methyl[2],
           'rna':rna,'full_no_rna':context+methyl[1],'full':context+methyl[1]+rna,
           'full_K27':context+methyl[1]+rna+['me3_c','me3_d'],'full_B2':context+methyl[2]+rna}
    plans.update({x:[] for x in alternatives})
    for r in REGIONS:
        for label,extra in plans.items():
            mask=ok[r] if any(k.startswith(('mc_b','hmc_b')) for k in extra) else np.ones(len(d),bool)
            sub=d[mask]
            s=split_di(k36[r][mask])
            if label=='no_pair1':s=(q for q in s if q[0] in no_pair1)
            if label=='without_k36':s=((j,score,None,verify) for j,score,b,verify in s)
            terms=alternatives.get(label,BASE)
            w,info=assign(sub,r,'k36me2',s,'local',.25,extra,terms=terms)
            ledgers.extend([{**a,'scope':label} for a in info])
            if w is None:continue
            print(r,label,len(sub),sum(a['supported'] for a in info),flush=True)
            groups.append(pd.DataFrame(dict(scope=label,region=r,landmark=sub.landmark,left=w[:,0],right=w[:,1])))
            for k in [*BASE,'z_c2','z_d2','rna_c2','rna_d2','atac_d','P7','P21','P21_k36','P21_ac','P7_ac','me3_c','me3_d','e_me3_d',
                       *methyl[1],*methyl[2]]:
                a=sub[f'{r}_side_{k}'].to_numpy()
                use=np.isfinite(a)
                b=w[use];b=b/b.sum()
                q=b[:,1]-b[:,0]
                v=q@a[use]
                if k in [*terms,*extra]:assert abs(v)<1e-6,(k,v)
                markers.append(dict(scope=label,region=r,field=k,balanced=k in [*terms,*extra],n=use.sum(),difference=v))
    return pd.concat(groups,ignore_index=True),pd.DataFrame(markers),pd.DataFrame(ledgers)

def main():
    x=matched('primary')
    d,raw,k36=prepare(x)
    groups,indicators,info=test(d,raw,k36)
    write(groups,TAB/'side_adjusted_weights.tsv.gz')
    write(indicators,TAB/'side_adjusted_variables.tsv')
    write(info,TAB/'side_adjusted_support.tsv.gz')
    summary=info.groupby(['scope','region']).agg(selected=('used','first'),n_sites=('n_sites','first'),
              supported=('supported','sum'),tried=('supported','size'),ess_l=('ess_left','mean'),ess_r=('ess_right','mean'),
              k36_pick=('score','mean'),k36_held=('holdout','mean'),me3_adult=('adult','mean'),me3_p12=('early','mean')).reset_index()
    write(summary,TAB/'side_adjusted_groups.tsv')
    print(summary.round(4).to_string(index=False))
if __name__=='__main__':main()
