# investigations/long_genes/baseline.py
"""Separate a scaling of existing 5hmCG from associations with healthy chromatin."""
import os
os.environ['JOBLIB_MULTIPROCESSING']='0'
from forecast import *
from scipy.optimize import linear_sum_assignment
from scipy.stats import pearsonr
from sklearn.linear_model import LinearRegression
from sklearn.preprocessing import PolynomialFeatures


def build(tag):
    t=read(TAB/f'{tag}_genes.tsv.gz')
    use=read(TAB/f'{tag}_forecast_mean_ridge_prediction.tsv.gz')['gid']
    assert use.is_unique and t.gid.is_unique
    t=t[t.gid.isin(use)].reset_index(drop=True)
    assert t.main.all() and t.panel.eq('other').all() and len(t)==len(use)
    r=read(TAB/'mellen_matched.tsv.gz')
    q=t.merge(r[['gid','refseq','m_ref','h_ref','sum_ref','frac_ref','binding_ref','rna_ref','jaccard','MeCP2_effect',
                 'MeCP2_wt','MeCP2_null']],on='gid',how='left',validate='one_to_one')
    assert (q.gid==t.gid).all()
    x=read(TAB/'intervals.tsv.gz').set_index('gid').loc[q.gid]
    meta=qc_samples().query("stage=='adult'")
    for b in [1,2]:
        s=meta.loc[meta.batch.eq(b)]
        assert (s.groupby(['sex','condition']).size()==1).all()
        for sign,lab in [('control','wt'),('mutant','mut')]:
            h=x[s.loc[s.condition.eq(sign),'sample_id']+'_hmc'].to_numpy()*100
            m=x[s.loc[s.condition.eq(sign),'sample_id']+'_mc'].to_numpy()*100
            panel={'mc':m,'hmc':h,'total':m+h,'share':100*h/(m+h)}
            for name,vals in panel.items():
                assert np.isfinite(vals).all() and vals.shape[1]==2
                q[f'b{b}_{lab}_{name}']=vals.mean(axis=1)
        for k in OUTCOMES:
            q[f'b{b}_response_{k}']=q[f'b{b}_mut_{k}']-q[f'b{b}_wt_{k}']
    for k in OUTCOMES:
        np.testing.assert_allclose(q[f'adult_{k}_diff'],(q[f'b1_response_{k}']+q[f'b2_response_{k}'])/2,atol=1.e-7)
    return q


def correlations(q):
    chrom=q.chrom.to_numpy()
    size=len(q)
    labels=['log_length','density','common_fraction','normal_ex','P14_ex','P7_ex','adult_GC_defined_specificity',
              'd8_enh','d14_enh','d8_gene','d14_gene','d4_signal','d8_signal','d14_signal','wt_brd_signal','enh_touch',
              'normal_ac','normal_hic','early_exons_diff','early_exons_mean','early_hmc_diff','early_total_diff',
              'early_share_diff','early_PC1_diff','early_ub_diff','early_me3_diff','early_ac_diff','h_ref','sum_ref',
              'frac_ref','binding_ref','rna_ref','adult_exons_diff','adult_ub_diff','adult_PC1_diff','adult_ac_diff']
    outcomes=[f'adult_{key}_diff' for key in OUTCOMES]+['adult_exons_diff','adult_ub_diff','adult_PC1_diff','adult_ac_diff',
                         'adult_enh_diff','adult_hmc_base','adult_total_base','adult_share_base','adult_exons_base']
    c=[]
    for y in outcomes:
        for x in labels:
            if x==y:continue
            sub=q[[x,y,'chrom']].dropna()
            xv,yv=sub[x].to_numpy(float),sub[y].to_numpy(float)
            val=spearmanr(xv,yv).statistic
            c.append(dict(outcome=y,feature=x,n=len(sub),rho=val,r=pearsonr(xv,yv).statistic))
    print(pd.DataFrame(c).query("feature in ['d14_signal','h_ref','frac_ref','binding_ref','normal_ex','d14_enh']").pivot(
                   index='outcome',columns='feature',values='rho').round(3).to_string())
    return pd.DataFrame(c)


def split(q,b):
    y=q[[f'b{b}_response_{v}' for v in OUTCOMES]].to_numpy()
    base=q[[f'b{3-b}_wt_{v}' for v in ['mc','hmc']]].to_numpy()
    check=q[[f'b{b}_wt_{v}' for v in ['mc','hmc']]].to_numpy()
    return y,base,check


def pair_match(q,b,cut,caliper,matched):
    """Maximum count of disjoint comparable pairs, then smallest total squared distance."""
    y,base,check=split(q,b)
    cov=q.d14_signal.to_numpy()
    i=np.flatnonzero(cov<=np.quantile(cov,cut))
    j=np.flatnonzero(cov>np.quantile(cov,1-cut))
    # i is the lower P20 activity set and j the higher.
    distance=np.abs(base[i,None,:]-base[None,j,:])
    cost=((distance/caliper)**2).sum(axis=-1)
    ok=(distance<=caliper).all(axis=-1)
    if matched:
        extra=q[['log_length','density']].to_numpy()
        d=np.abs(extra[i,None,:]-extra[None,j,:])/np.array([1.,2.5])
        ok&=(d<=1).all(axis=2)
        cost+=(d**2).sum(axis=2)
    assert not np.intersect1d(i,j).size
    # One lost pair costs more than rearranging every feasible pair.
    cost[~ok]=10*len(q)
    a,c=linear_sum_assignment(cost)
    keep=ok[a,c]
    low=i[a[keep]]
    high=j[c[keep]]
    assert np.unique(np.r_[low,high]).size==2*len(low)
    print('match support',b,cut,caliper,matched,len(low),flush=True)
    out=pd.DataFrame(dict(batch=b,tail=cut,caliper=caliper,sequence=matched,low=q.gid.to_numpy()[low],high=q.gid.to_numpy()[high],
                          delta_ac=cov[high]-cov[low],delta_cg_density=q.density.to_numpy()[high]-q.density.to_numpy()[low],
                          delta_length=q.log_length.to_numpy()[high]-q.log_length.to_numpy()[low]))
    for role,z in [('select',base),('check',check),('effect',y)]:
        for k,v in enumerate(OUTCOMES if role=='effect' else ['mc','hmc']):
            out[role+'_'+v]=z[high,k]-z[low,k]
    assert np.all(abs(out[['select_mc','select_hmc']].to_numpy())<=caliper)
    return out


def strata(q):
    pairs=[]
    for b in [1,2]:
        for cut,caliper,match in [(.25,.75,False),(.25,1.5,False),(.25,1.5,True),(.4,.75,False),(.4,.75,True),(.5,.75,False),(.5,.75,True)]:
            x=pair_match(q,b,cut,caliper,match)
            pairs.append(x)
    x=pd.concat(pairs,ignore_index=True)
    g=x.groupby(['batch','tail','caliper','sequence'])
    d=g.mean(numeric_only=True).assign(n=g.size(),prop_hmc_negative=g.effect_hmc.apply(lambda x:x.lt(0).mean())).reset_index()
    d["poor_support"]=d.n.le(10)
    print(d.round(3).to_string(index=False),flush=True)
    return d,x


def estimate(q,tag,label):
    # An identical, genome-wide linear mixing of unmethylated, mCG and hmCG
    # fractions gives an affine expectation for their differences if control
    # class proportions span both dimensions. Also test nonlinear baseline effects.
    reference=['log_length','density','common_fraction','d4_signal','d8_signal','d14_signal','wt_brd_signal',
               'normal_ex','P14_ex','P7_ex','adult_GC_defined_specificity','d8_enh','d14_enh','d14_gene','d8_gene','enh_touch']
    if label=='independent_CG':
        q=q.dropna(subset=['h_ref','m_ref']).reset_index(drop=True)
        reference+=['h_ref','m_ref']
    assert q[reference].notna().all().all() and q.panel.eq('other').all()
    chrom=q.chrom.to_numpy()
    scores=[];changes=[];outputs=[]
    for b in [1,2]:
        y,base,check=split(q,b)
        relation=PolynomialFeatures(degree=2,include_bias=False).fit_transform(base)
        ref=q[reference].to_numpy(float)
        ac=q[['d14_signal']].to_numpy()
        cov=q[['log_length','density','common_fraction']].to_numpy()
        rt=q[['adult_exons_diff','adult_ac_diff','adult_PC1_diff','adult_ub_diff']].to_numpy()
        terms={'normal':ref,'affine':base,'quadratic':relation,'levels_ac':np.column_stack([relation,ac]),
               'levels_seq':np.column_stack([relation,cov]),'levels_seq_ac':np.column_stack([relation,cov,ac]),
               'levels_reference':np.column_stack([relation,ref]),
               'levels_plus_response':np.column_stack([relation,ref,rt])}
        if label=='independent_CG':
            terms['ref_DNA']=q[['h_ref','m_ref']].to_numpy()
            terms['levels_ref_DNA']=np.column_stack([relation,terms['ref_DNA']])
        pred={'linear':{},'nonlinear':{}}
        data=q[['gid','chrom']].copy()
        data['batch']=b
        # Standard least squares after explicitly including interactions of both levels.
        for name,x in terms.items():
            v=np.zeros_like(y)
            for c in AUTO:
                test=chrom==c
                lm=LinearRegression().fit(x[~test],y[~test])
                v[test]=lm.predict(x[test])
            pred['linear'][name]=v
            if label=='complete' and name in ['affine','levels_seq','levels_seq_ac','levels_reference','levels_plus_response']:
                pred['nonlinear'][name]=evaluate(x,y,chrom,'trees')
        for key,models in pred.items():
            for name,p in models.items():
                for j,v in enumerate(OUTCOMES):
                    fields=dict(label=label,batch=b,method=key,model=name,metric=v,n=len(q))
                    data[f'{key}_{name}_{v}']=p[:,j]
                    residual=y[:,j]-p[:,j]
                    scores.append(dict(**fields,q2=1-np.mean(residual**2)/y[:,j].var(),rho=spearmanr(y[:,j],p[:,j]).statistic,
                                   remaining_ac=spearmanr(residual,ac.ravel()).statistic,
                                   remaining_RNA=spearmanr(residual,q.adult_exons_diff).statistic))
            for left,right in [('affine','quadratic'),('quadratic','levels_ac'),('levels_seq','levels_seq_ac'),
                       ('levels_seq','levels_reference'),('levels_reference','levels_plus_response'),
                       ('ref_DNA','normal'),('levels_ref_DNA','levels_reference')]:
                if left not in models or right not in models:continue
                val,each,drop,width=summarize_difference(models[left],models[right],y,chrom)
                for j,v in enumerate(OUTCOMES):
                    changes.append(dict(label=label,batch=b,method=key,base=left,full=right,metric=v,n=len(q),gain=val[j],
                          lo=val[j]-width[j],hi=val[j]+width[j],positive=(each[:,j]>0).sum()))
        for j,v in enumerate(OUTCOMES):data['measured_'+v]=y[:,j]
        outputs.append(data)
        print('done',label,b,len(q),flush=True)
    summary=pd.DataFrame(scores)
    print(summary.groupby(['method','model','metric']).q2.mean().unstack().round(3).to_string())
    write(summary,TAB/f'{tag}_{label}_baseline.tsv')
    write(pd.DataFrame(changes),TAB/f'{tag}_{label}_baseline_gain.tsv')
    write(pd.concat(outputs),TAB/f'{tag}_{label}_baseline_prediction.tsv.gz',float_format='%.9g')


def main(tag):
    q=build(tag)
    cols=['gid','refseq','d14_signal','h_ref','m_ref','sum_ref','frac_ref']+[k for k in q if k.startswith(('b1_','b2_'))]
    write(q[cols],TAB/f'{tag}_reference_genes.tsv.gz',float_format='%.10g')
    write(correlations(q),TAB/f'{tag}_reference_correlations.tsv')
    d,p=strata(q)
    write(d,TAB/f'{tag}_baseline_pairs.tsv')
    write(p,TAB/f'{tag}_baseline_pair_ids.tsv.gz')
    for name in ['independent_CG','complete']:estimate(q,tag,name)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('tag',choices=['lab100','lab25'])
    main(p.parse_args().tag)
