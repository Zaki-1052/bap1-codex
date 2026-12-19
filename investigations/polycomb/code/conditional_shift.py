# investigations/polycomb/code/conditional_shift.py
"""Compare the same H3K36me2 side effects before and after matching other assays."""
from side_evidence import *
from side_dna import from_sites
from side_inference import signals
from window_rna_test import counts as read_rna
import argparse

def assays(d,method):
    if method=='additional':
        dna=from_sites(read(TAB/'side_dna_values.tsv.gz'),d)
        _,_,sites,transcript=read_rna()
        assert sites.landmark.equals(d.landmark)
        meta=qc_samples()
        for r in ['inner','near','outer']:
            yield r,'RNA','adult',np.log2(transcript[r]+.25),np.ones(len(d),bool),'difference'
            y=dna[r]
            eligible=y['ncg'].min(axis=1)>=10
            for name,ix in [('batch1',meta.stage.eq('adult')&meta.batch.eq(1)),('batch2',meta.stage.eq('adult')&meta.batch.eq(2)),
                    ('pooled',meta.stage.eq('adult')),('early',meta.stage.eq('P12'))]:
                v=100*y['signal'][:,:,ix,:]
                for kind,x in [('5mCG',v[:,:,:,0]),('5hmCG',v[:,:,:,1]),('sum',v.sum(axis=-1))]:
                    yield r,kind,name,x,eligible,'difference'
    else:
        for mode,ids,values,pseudo in signals(method,d):
            if mode not in ('plot','map30','unique','mono'):continue
            for r in ['inner','near','outer']:
                x=np.stack([values[r,'left'],values[r,'right']],axis=1)
                for age,ix in [('P12',slice(0,8)),('adult',slice(8,16))]:
                    yield r,'H3K27me3_'+mode,age,x[:,:,ix],np.ones(len(d),bool),'ratio'
                    yield r,'H3K27me3log_'+mode,age,np.log2(x[:,:,ix]+pseudo),np.ones(len(d),bool),'difference'

def evaluate(all_w,mode,d):
    rows=[];audit=[];libraries=[]
    comparisons=['complete','z','rna','b1','b2','full_no_rna','full','full_K27','full_B2','raw','without_k36','k36_only','no_pair1','with_ac','with_ub','baseline']
    for region,measure,cohort,y,eligible,scale in assays(d,mode):
        boot=chromosome_draws(d.chrom.to_numpy())
        base=None
        for g in comparisons:
            w=all_w[g,region]
            mask,b,report=paired_weights(d.landmark,w,eligible)
            tests=np.zeros((len(d),2))
            tests[mask]=b
            clean=np.where(mask[:,None,None],y,0.)
            assert np.isfinite(clean).all()
            upper,lower=oriented(tests,clean)
            mass=boot(tests.sum(axis=1,keepdims=True))
            if scale=='ratio':
                value=np.log2(upper.sum(axis=0)/lower.sum(axis=0))
                draws=np.log2(boot(upper)/boot(lower))
            else:
                value=(upper-lower).sum(axis=0)
                draws=boot(upper-lower)/mass
            if g=='complete':base=(value,draws)
            # The two estimates are paired over libraries and over identical chromosome resamples.
            record=dict(region=region,assay=measure,cohort=cohort,scheme=g,**report)
            z=effect(value,draws)
            diff=effect(value-base[0],draws-base[1])
            rows.append(dict(**record,**z,**{'minus_original_'+k:v for k,v in diff.items()}))
            for j,v in enumerate(value):
                n=len(value)//2
                libraries.append(dict(**record,genotype='ctrl' if j<n else 'mut',sample=j%n+1,
                   value=v,original=base[0][j],difference=v-base[0][j]))
    tab=pd.DataFrame(rows)
    if mode=='additional':
        prior=read(TAB/'side_dna_resampled_adjusted.tsv.gz')
        for base,measure in [('mc','5mCG'),('hmc','5hmCG'),('sum','sum')]:
            old=prior[(prior.base==base)&(prior.cohort=='adult')&(prior.min_cg==10)&(prior['where']==prior['assign'])]
            check=tab[(tab.assay==measure)&(tab.cohort=='pooled')]
            merged=check.merge(old,left_on=['region','scheme'],right_on=['where','group'],validate='1:1')
            assert len(merged)==len(check)
            np.testing.assert_allclose(merged.estimate_x,merged.estimate_y,atol=1.e-7)
        old=read(TAB/'window_rna_adjusted.tsv').query("assignment==region and measure=='meanlog' and libraries=='all'")
        checked=tab[tab.assay.eq('RNA')].merge(old,left_on=['region','scheme'],right_on=['region','scope'],validate='1:1')
        assert len(checked)==len(tab[tab.assay.eq('RNA')])
        np.testing.assert_allclose(checked.estimate_x,checked.estimate_y,atol=1.e-7)
        print('Verified earlier adult CG and RNA differences')
    else:
        prev=read(TAB/f'side_{mode}_inference.tsv.gz')
        v=prev.query("mode in ['plot','map30','unique','mono'] and scope=='complete' and driver=='k36me2' and model=='local' and frac==.25 and where==region and measure=='ratio'")
        ref=tab.query("scheme=='complete' and cohort=='adult'").copy()
        v=v.assign(assay='H3K27me3_'+v['mode'])
        match=v.merge(ref,on=['region','assay'],validate='1:1')
        assert len(match)==len(v)
        np.testing.assert_allclose(match.adult,match.estimate,atol=1.e-7)
        print('Verified earlier H3K27me3 ratios')
    write(tab,TAB/f'conditional_{mode}.tsv.gz')
    write(pd.DataFrame(libraries),TAB/f'conditional_{mode}_samples.tsv.gz')
    print(tab.query("region=='outer' and cohort in ['adult','pooled']").pivot(index='scheme',columns='assay',values='estimate').round(3).to_string())

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('mode',choices=['plot','raw','additional'])
    sites=read(TAB/'side_measures.tsv.gz')
    evaluate(fixed_weights(True),ap.parse_args().mode,sites)
