# investigations/specificity/overlap.py
"""Overlap-weighted differences in genotype effects among accessible regions with shared support."""
from prepare import *
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from scipy.stats import t
import argparse

STRUCT=['gc_core','gc_flank','coverage_core','coverage_flank','cpg_core','cpg_flank','sites_core','sites_flank',
        'log_width','log_distance','cgi','protein_body','ctcf_motif','ctcf_peak']
ATAC=['adult_core_atac_control','adult_local_atac_control','Conc_ctrl']
AGE=['young_core_m','young_core_h','young_flank_m','young_flank_h']
HIST=[f'{age}_{zone}_{m}_control' for age,marks in [('P12',['ac','me3','ub']),('adult',['ac','me3','ub','k36me2','k36me3','ring','z','zac','zub'])] for zone in ['core','local'] for m in marks]
RESPONSE=[f'adult_{zone}_{mark}_effect' for zone in ['core','local'] for mark in ['ac','me3','ub']]
OUTCOMES=['core_m','core_h','core_sum','flank_m','flank_h','flank_sum','spatial_m','spatial_h','spatial_sum']
DRAW=np.random.default_rng(992012).multinomial(19,np.full(19,1/19),4000)
EXPECTED=(["female"]*2+["male"]*2)*2
assert META.sex.tolist()[8:]==EXPECTED and META.batch.tolist()[8:]==[1,2]*4 and META.condition.tolist()[8:]==["control"]*4+["mutant"]*4

def load():
    df=pd.read_parquet(STORAGE/'features.parquet')
    with np.load(STORAGE/'dna.npz') as v:
        assert np.array_equal(v['row'],df.row)
        a=v['value'].astype(float)
    assert np.allclose(a[:,0,[8,10],0].mean(1),df.control1_core_m)
    assert np.allclose(a[:,1,[9,11],1].mean(1),df.control2_flank_h)
    a=np.concatenate([a,a.sum(axis=3,keepdims=True)],axis=3)
    a=np.concatenate([a,a[:,[0]]-a[:,[1]]],axis=1)
    # Dimensions are locus, library and outcome.
    y=a.transpose(0,2,1,3).reshape(len(a),16,9)
    assert np.allclose(y[:,:,7],y[:,:,1]-y[:,:,4])
    return df,y

def eligible(x,case,comp):
    exposed=x.direction.eq(case)
    baseline=x.direction.eq('other')
    if comp=="small":baseline &= x.Fold.abs().le(.1)
    elif comp=="other":pass
    elif comp=="gain":
        assert case=='loss'
        baseline=x.direction.eq('gain')
    else:raise ValueError(comp)
    assert not (exposed&baseline).any()
    return (exposed|baseline).to_numpy()

def model_sets(d):
    kmer=[k for k in d if k.startswith('kmer_') and not k.endswith(('_NX','_TT'))]
    chemistry=STRUCT+kmer+ATAC
    chromatin=chemistry+AGE+HIST
    # No post-genotype variables in the first series beyond the defining ATAC contrast.
    yield 'sequence_ATAC',chemistry,0
    yield 'preexisting',chromatin,0
    for tr in [1,2]:
        opposite=[f'control{tr}_{reg}_{m}' for reg in ['core','flank'] for m in ['m','h']]
        yield 'other_batch_CG',chromatin+opposite,tr
    yield 'also_match_ub',chromatin+['adult_core_ub_effect','adult_local_ub_effect'],0
    yield 'also_match_ac',chromatin+['adult_core_ac_effect','adult_local_ac_effect'],0
    yield 'also_match_response',chromatin+RESPONSE,0

def design(d,keys):
    b=d[keys].astype(float)
    terms={}
    for v in keys:
        a=b[v].values
        if not np.all(np.isfinite(a)):raise ValueError(v)
        if np.std(a)<1.e-9:continue
        terms[v]=a
        if v.startswith('kmer_') or np.unique(a).size<=2:continue
        if v not in ['Conc_ctrl'] and not v.startswith('coverage_'):terms[v+'^2']=a*a
        for q in ([.25,.5,.75] if v in ATAC+AGE or v.startswith('control') else []):
            terms[v+'_q'+str(int(q*100))]=(a<=np.quantile(a,q)).astype(float)
    for a,b in [('gc_core','cpg_core'),('gc_flank','cpg_flank'),('cpg_core',ATAC[0]),('gc_core',ATAC[0]),
                ('adult_core_ac_control',ATAC[0]),('adult_core_ub_control',ATAC[0]),
                ('adult_core_ac_control','adult_core_ub_control')]:
        if a in keys and b in keys:terms[a+'*'+b]=d[a].to_numpy()*d[b].to_numpy()
    t=pd.DataFrame(terms)
    t=t.loc[:,t.std()>1e-9]
    arr=StandardScaler().fit_transform(t)
    return np.ascontiguousarray(arr),t.columns

def fit(x,y,desc):
    a,labels=design(x,desc)
    model=LogisticRegression(alpha=.005,solver='newton-cholesky',max_iter=80,tol=1.e-9,random_state=0)
    model.fit(a,y)
    assert int(model.n_iter_.max())<model.max_iter
    p=model.predict_proba(a)[:,1]
    w=np.where(y,1-p,p)
    assert np.isfinite(w).all() and w.min()>=0
    balance=[]
    sides=[]
    scales={}
    for side,mask in [('case',y),('reference',~y)]:
        weights=w*mask
        weights/=weights.sum()
        sides.append(weights)
        scales['n_'+side]=mask.sum()
        scales['ess_'+side]=1./(weights@weights)
        scales['max_'+side]=weights.max()
    raw=a[y].mean(axis=0)-a[~y].mean(axis=0)
    after=(sides[0]-sides[1])@a
    scales['max_imbalance']=np.max(abs(after))
    scales['p10_overlap']=np.quantile(w,.1)
    scales['mean_case_overlap']=np.mean(w[y])
    scales['n_covariates']=a.shape[1]
    assert scales['max_imbalance']<.005,(scales,labels[np.argmax(abs(after))])
    return np.array(sides),scales,p,pd.DataFrame(dict(feature=labels,before=raw,after=after))

def weighted_chrom(w,v,chrom):
    denom=np.bincount(chrom,weights=w,minlength=19)
    numer=np.array([np.bincount(chrom,weights=w*q,minlength=19) for q in v.T]).T
    draws=DRAW@denom
    assert draws.min()>0
    return DRAW@numer/draws[:,None]

def outcomes(d,y,w,tr):
    # Different populations per training split. Each split evaluated only in libraries not used to match.
    assert w.shape==(2,len(d))
    contrast=w[0]-w[1]
    levels=np.einsum('hn,nlk->hlk',w,y)
    z=levels[0]-levels[1]
    q=[0,1,2,3] if not tr else ([1,3] if tr==1 else [0,2])
    paired=z[12:]-z[8:12]
    differences=paired[q]
    early=z[4:8]-z[:4]
    delta=differences.mean(axis=0)
    actual=y[:,12:][:,q].mean(axis=1)-y[:,8:12][:,q].mean(axis=1)
    np.testing.assert_allclose(contrast@actual,delta,atol=1.e-7)
    ch=d.chrom.str[3:].astype('i4').values-1
    g=weighted_chrom(w[0],actual,ch)-weighted_chrom(w[1],actual,ch)
    low,high=np.quantile(g,[.025,.975],axis=0)
    # A two-library-pair split is a diagnostic. Do not give it a precise Gaussian interval.
    margin=t.ppf(.975,3)*differences.std(axis=0,ddof=1)/2 if not tr else np.full(len(delta),np.nan)
    base=dict(atac_lfc_case=w[0]@d.Fold,atac_lfc_reference=w[1]@d.Fold)
    for key in ['adult_core_ub_effect','adult_core_ac_effect','adult_core_me3_effect',
                'adult_core_atac_effect','adult_local_ub_effect','adult_local_ac_effect']:
        base['contrast_'+key]=contrast@d[key]
    estimates=pd.DataFrame(dict(outcome=OUTCOMES,case_delta=w[0]@actual,reference_delta=w[1]@actual,difference=delta,
          lo=delta-margin,hi=delta+margin,chr025=low,chr975=high,early=early.mean(axis=0),pairs=len(q),
          min_pair=np.min(differences,axis=0),max_pair=np.max(differences,axis=0),**base))
    lib=[]
    for k in q:
        lib.append(pd.DataFrame(dict(outcome=OUTCOMES,pair=k,ctrl=META.sample_id.iloc[k+8],mut=META.sample_id.iloc[k+12],
            case_ctrl=levels[0,k+8],case_mut=levels[0,k+12],ref_ctrl=levels[1,k+8],ref_mut=levels[1,k+12],contrast=paired[k])))
    return estimates,pd.concat(lib)

def run():
    x,y=load()
    diagnostics=[];summary=[];balances=[];libraries=[];weight_columns={}
    for case,comp in [('loss','small'),('gain','small'),('loss','other'),('gain','other'),('loss','gain')]:
        include=eligible(x,case,comp)
        d=x[include].reset_index(drop=True)
        t=y[include]
        iscase=d.direction.eq(case).to_numpy()
        for name,features,tr in model_sets(d):
            tag=dict(case=case,reference=comp,model=name,train_batch=tr)
            w,quality,ps,b=fit(d,iscase,features)
            estimates,lib=outcomes(d,t,w,tr)
            key=f'{case}_{comp}_{name}_{tr}'
            ww=np.zeros(len(x));ww[include]=w[0]-w[1]
            weight_columns[key]=ww
            diagnostics.append(dict(**tag,**quality))
            balances.append(b.assign(**tag))
            summary.append(estimates.assign(**tag))
            libraries.append(lib.assign(**tag))
            print(key,"effective",round(quality['ess_case']),round(quality['ess_reference']),"max imbalance",
                  round(quality['max_imbalance'],6),"spatial h contrast",round(estimates.difference.iloc[7],3),flush=True)
    e=pd.concat(summary,ignore_index=True)
    write(e,TAB/'overlap_effects.tsv')
    write(pd.concat(balances,ignore_index=True),TAB/'overlap_balance.tsv.gz')
    write(pd.concat(libraries,ignore_index=True),TAB/'overlap_libraries.tsv.gz')
    write(pd.DataFrame(diagnostics),TAB/'overlap_support.tsv')
    w=pd.DataFrame(dict(row=x.row,chrom=x.chrom,center=x.center,**weight_columns))
    w.to_parquet(TAB/'overlap_weights.parquet',compression='zstd',index=False)
    print(e.query("reference=='small'").pivot(index=['case','model','train_batch'],columns='outcome',values='difference').round(3).to_string())
if __name__=="__main__":run()
