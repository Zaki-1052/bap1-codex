# investigations/ring_dna/continuous.py
"""Assess H2AK119ub versus RING1B effects without conditioning on peak significance."""
from features import *
from scipy.stats import t as student
from sklearn.ensemble import HistGradientBoostingRegressor
from sklearn.linear_model import Ridge
import sklearn
from argparse import ArgumentParser

SEED=17425
STAGES=['early','baseline','post','extended']
SOURCES=['all','earlier','split0','split1','unique','track']
YCOLS=['total','mc','hmc','flank_total','flank_mc','flank_hmc','young_total']
MAIN=['ub','ring']


def neighbors(x):
    """Local transcription is measured over a fixed 25 kb bin. Gene proximity is a separate sensitivity."""
    keep=['chrom','start','cov_log','cov_change','near_100_change','near_500_change']
    rna=pd.read_parquet(W/'retained/contacts/rna25.parquet',columns=keep,use_threads=False)
    rna=rna.set_index(['chrom','start'])
    assert rna.index.is_unique
    key=pd.MultiIndex.from_arrays([x.chrom,x.center//25000*25000])
    cells=rna.reindex(key).reset_index(drop=True)
    gene=read(R/'investigations/rna/tables/salmon_adult_adjusted_genes.tsv').set_index('gene_id_unversioned')
    assert gene.index.is_unique
    g=gene.reindex(x.nearest_ensembl).reset_index(drop=True)
    valid=(g.chrom.eq(x.chrom)&g.strand.eq(x.nearest_strand)&x.nearest_clean)
    cells['gene_base']=np.log2(g.baseMean.where(valid)+1)
    cells['gene_rna']=g.log2FoldChange.where(valid)
    cells['gene_se']=g.lfcSE.where(valid)
    n=read(TAB/'normal_features.tsv.gz')
    np.testing.assert_array_equal(n.center,x.center)
    out=pd.concat([x,n[['P20','P21','P7','P10','P14']],cells],axis=1)
    out['log_cpg']=np.log1p(x.cpg)
    out['log_tss']=np.log1p(x.tss_dist)
    out['log_cgi']=np.log1p(x.distance_island)
    out['log_coding']=np.log1p(x.tss_dist_coding)
    return out


def sets(x):
    a=x.panel.eq('ub')
    b=x.panel.eq('ring')
    tested=x.ring_direction.ne('none')
    gain=x.ub_direction.eq('gain')
    return {'RING':b,'H2A':a,'H2A_gain':a&gain,'H2A_gain_tested':a&gain&tested,
            'H2A_gain_other':a&gain&x.ring_direction.eq('other'),
            'H2A_gain_inactive':a&gain&tested&~x.ctrl_ac,'H2A_gain_active':a&gain&tested&x.ctrl_ac,
            'RING_other':b&x.ub_direction.eq('other')&x.ring_direction.eq('other'),
            'RING_gene':b&x.gene_rna.notna()&x.tss_dist_coding.le(20000),'H2A_gene':a&x.gene_rna.notna()&x.tss_dist_coding.le(20000)}


def variables(stage,source,split,near_gene):
    dna=[f'{w}_{age}_{k}_B{split+1}_c' for age in ['P12','adult'] for w in ('core','flank') for k in ('total','hmc')]
    lab0=['near_P12_'+k+'_c' for k in ['ac','me3','ub']]
    lab1=['near_adult_'+k+'_c' for k in ['ac','atac','me3','k36me2','z']]
    early=['log_tss','log_coding','log_cgi','log_cpg','gc','visible_200','visible_500','visible_2000',
            'P20','P21','P7','P14','P10',*lab0,*dna]
    # All sources use the same target y; the primary comparison has no control Ub or RING covariate
    # taken from the replicates used to measure a change in that mark.
    protein={'all':['near_adult_ub_d','q30_near_primary_d'],
        'track':['near_adult_ub_d','near_adult_ring_d'],
        'unique':['near_adult_ub_d','unique_near_primary_d'],
        'earlier':['near_adult_ub_d','q30_near_earlier_batch_d'],
        'split0':['near_adult_ub_0_d','q30_near_primary_d'],
        'split1':['near_adult_ub_1_d','q30_near_earlier_batch_d']}[source]
    initial=early+lab1
    if source.startswith('split'):
        # split 0 is H2AK119ub reps 1..4 with RING1B from the main 3+3, split 1 uses reps
        # 5..6 plus the previous RING1B pair. Use the opposite group to assess basal levels.
        initial+=['near_adult_ub_1_c','q30_near_earlier_batch_c'] if source=='split0' else [
                   'near_adult_ub_0_c','q30_near_primary_c']
    other=['near_adult_'+k+'_d' for k in ['ac','atac','me3','k36me2','z','zac']]
    broad=['pc_adult_c','pc_adult_d','cov_log','cov_change','near_100_change','near_500_change']
    if near_gene:broad+=['gene_base','gene_rna','gene_se']
    post=initial+other
    cov={'early':early,'baseline':initial,'post':post,'extended':post+broad}[stage]
    b=2-split
    target=[f'core_adult_{s}_B{b}_d' for s in ['total','mc','hmc']]+[
            f'flank_adult_{s}_B{b}_d' for s in ['total','mc','hmc']]+[f'core_P12_total_B{b}_d']
    assert not set(protein+target)&set(cov)
    return cov,protein,target


def tree():
    return HistGradientBoostingRegressor(max_iter=110,learning_rate=.08,max_depth=3,max_leaf_nodes=8,
             min_samples_leaf=50,l2_regularization=1.,early_stopping=False,random_state=SEED)


def ridge(x,y,train,test):
    # Add marginal quadratic terms only. Regularisation and scaling depend only on the fitting fold.
    a=x[train]
    scale=a.std(0)
    mask=scale>1.e-8
    z=np.clip((x[:,mask]-a[:,mask].mean(0))/scale[mask],-5,5)
    z=np.column_stack([z,z**2])
    m=Ridge(alpha=5.,solver='cholesky')
    return m.fit(z[train],y[train]).predict(z[test]).reshape(test.sum(),y.shape[1])


def predict(x,y,group,kind):
    result=np.full(y.shape,np.nan)
    assert np.isfinite(x).all() and np.isfinite(y).all()
    for j in range(5):
        take=group==j
        train=~take
        assert min(train.sum(),take.sum())>50
        if kind=='linear':
            result[take]=ridge(x,y,train,take)
        else:
            for k in range(y.shape[1]):
                result[take,k]=tree().fit(x[train],y[train,k]).predict(x[take])
    if not np.isfinite(result).all():raise ValueError('out-of-fold prediction missing')
    return result


def partial(y,x,c):
    # These intervals condition on cross-fitted nuisance predictions, and do not estimate library variation.
    a=np.column_stack([x,np.ones(len(x))])
    coef=np.linalg.lstsq(a,y,rcond=None)[0][:2]
    jack=[]
    for chrom in AUTO:
        ok=c!=chrom
        jack.append(np.linalg.lstsq(a[ok],y[ok],rcond=None)[0][:2])
    j=np.stack(jack)
    m=student.ppf(.975,18)*np.sqrt((18/19)*np.sum((j-j.mean(0))**2,axis=0))
    return coef,coef-m,coef+m


def accuracy(y,f):
    return 1.-np.sum((y-f)**2,axis=0)/np.sum((y-y.mean(axis=0))**2,axis=0)


def analyze(frame,label,stage,source,split,kind,omit):
    cov,proteins,target=variables(stage,source,split,label.endswith('_gene'))
    select=frame[cov+proteins+target].notna().all(1)
    t=frame[select]
    chrom=t.chrom.to_numpy()
    folds=t.chrom.str.slice(3).astype(int).mod(5).to_numpy()
    x=t[cov].to_numpy(float)
    p=t[proteins].to_numpy(float)
    y=t[target].to_numpy(float)
    head=dict(panel=label,stage=stage,source=source,select=split+1,evaluate=2-split,model=kind,
              n=len(t),source_n=len(frame),U=proteins[0],R=proteins[1],predictors=len(cov))
    pred=predict(x,np.column_stack([p,y]),folds,kind)
    y0=y-pred[:,2:];p0=p-pred[:,:2]
    b,lo,hi=partial(y0,p0,chrom)
    pred_base=accuracy(y,pred[:,2:])
    record=[]
    for a,name in enumerate(MAIN):
        sigma=np.std(p0[:,a])
        assert sigma>0
        for j,mark in enumerate(YCOLS):
            record.append(dict(**head,outcome=mark,covariate=name,b=b[a,j],lo=lo[a,j],hi=hi[a,j],
                               sd_input=sigma,b_perSD=b[a,j]*sigma,score=pred_base[j],
                               residual_corr=np.corrcoef(p0[:,a],y0[:,j])[0,1],
                               partial_corr=np.corrcoef(p0.T)[0,1]))
    more={}
    if omit:
        # Direct prediction of the adult total, not in-sample residual accuracy.
        scores={'state':pred_base[0]}
        for name,idx in [('state_U',[0]),('state_R',[1]),('state_UR',[0,1])]:
            z=np.column_stack([x,p[:,idx]])
            fit=predict(z,y[:,[0]],folds,kind)
            scores[name]=accuracy(y[:,[0]],fit)[0]
        more=dict(**head,**scores,gain_R=scores['state_UR']-scores['state_U'],gain_U=scores['state_UR']-scores['state_R'])
    pack=None
    if source in ['all','earlier'] and label in ['RING','H2A'] and stage in ['baseline','extended'] and kind=='tree':
        pack=t[['chrom','row','center']].copy()
        pack=pack.assign(**{k:head[k] for k in ['panel','stage','source','select','evaluate']})
        pack['fold']=folds
        pack['predicted_T']=pred[:,2]
        for j,name in enumerate(MAIN+YCOLS):
            pack[name]=p0[:,j] if j<2 else y0[:,j-2]
    return record,more,pack


def specs(groups,kind):
    if kind=='linear':
        for label in groups:
            for stage in STAGES:
                if label.endswith('_gene') and stage!='extended':continue
                for source in SOURCES:
                    if source in ['track','unique'] and stage in ['early','post']:continue
                    yield label,stage,source
    if kind=='tree':
        for label in ['RING','H2A','H2A_gain_tested']:
            for source in ['all','earlier']:
                for stage in ['baseline','extended']:yield label,stage,source


def main():
    p=ArgumentParser()
    p.add_argument('mode',choices=['linear','tree'])
    kind=p.parse_args().mode
    x=neighbors(properties())
    print('versions',sklearn.__version__,np.__version__,pd.__version__,flush=True)
    samples=sets(x)
    slopes=[];scores=[];res=[]
    print('cohort sizes',{k:int(m.sum()) for k,m in samples.items()},flush=True)
    for name,stage,source in specs(samples,kind):
        for split in range(2):
            d=x[samples[name]]
            omit=source in ['all','earlier','split0','split1']
            a,b,c=analyze(d,name,stage,source,split,kind,omit)
            slopes.extend(a)
            if b:scores.append(b)
            if c is not None:res.append(c)
        print(kind,name,stage,source,'bU / bR',round(a[0]['b'],3),round(a[len(YCOLS)]['b'],3),flush=True)
    s=pd.DataFrame(slopes)
    write(s,TAB/f'continuous_{kind}_slopes.tsv.gz',float_format='%.10g')
    q=pd.DataFrame(scores)
    write(q,TAB/f'continuous_{kind}_scores.tsv.gz',float_format='%.10g')
    if res:pd.concat(res,ignore_index=True).to_parquet(KEEP/f'{kind}_residual.parquet',compression='zstd',index=False)
    print(q[q.source=='all'].groupby(['panel','stage'])[['state','state_UR','gain_R','gain_U']].mean().round(4).to_string())


if __name__=='__main__':main()
