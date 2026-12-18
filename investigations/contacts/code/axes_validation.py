# investigations/contacts/code/axes_validation.py
"""Stress-test the relation between relative H2AK119ub, PC1 and CG modifications."""
from common import *
from axes import *
from multi25 import metadata, library_model
from trans_contacts import OUTPUT
from sklearn.metrics import roc_auc_score
import pyarrow as pa

pa.set_cpu_count(1);pa.set_io_thread_count(1)
VARS=[UK,PC,K3,'adult_mc_response','adult_hmc_response','adult_total_response','adult_fraction_response']
SHORT=['U','P','K','mc','hmc','total','fraction']

def coarsen(d,k):
    """Average 25 kb values in fixed genomic blocks with at least 75% representation."""
    ix=[d.chrom,(d.start//(k*25000))]
    f=d[VARS].groupby(ix).mean()
    counts=d.groupby(ix).size()
    return f.loc[counts>=k*.75].reset_index()

def rowtab(x,label,bp):
    z=x[VARS].copy();z.columns=SHORT
    corr=z.corr(method='spearman')
    return [[label,bp,len(z),pred,*corr.loc[pred].to_list()] for pred in ['U','P','K']]

def scl(d):
    rows=[]
    for k in [1,2,4,10,20,40,80,200]:
        q=coarsen(d,k)
        rows.extend(rowtab(q,'block_mean',k*25000))
        if k>1:
            dif=d[VARS]-d[VARS].groupby([d.chrom,d.start//(25000*k)]).transform('mean')
            valid=d.ncg.groupby([d.chrom,d.start//(25000*k)]).transform('size')>=k*.75
            rows.extend(rowtab(dif.loc[valid],'demeaned',k*25000))
    out=pd.DataFrame(rows,columns=['reference','block_bp','bins','predictor',*SHORT])
    print(out.round(3).to_string(index=False))
    tsv(out,'axis_scale.tsv')
    # Symmetric correlation on the same set of sampled anchors, with gaps kept as gaps.
    offsets=[0,1,2,3,4,5,6,8,10,12,16,20,30,40,60,80,120,200,400,800]
    vals=d[VARS].to_numpy()
    keys=pd.MultiIndex.from_frame(d[['chrom','start']])
    info=[]
    for offset in offsets:
        target=pd.MultiIndex.from_arrays([d.chrom,d.start+offset*25000])
        match=keys.get_indexer(target)
        valid=match>=0
        a=vals[valid];b=vals[match[valid]]
        # Both directions counted in the covariance, each physical edge counted once in n.
        x=np.vstack([a,b]);y=np.vstack([b,a])
        ranks=pd.DataFrame(np.column_stack([x,y])).rank().to_numpy()
        c=np.corrcoef(ranks.T)[:len(VARS),len(VARS):]
        for i,name in enumerate(SHORT): info.append([offset*25000,valid.sum(),name,*c[i,:]])
    tsv(pd.DataFrame(info,columns=['bp','n','anchor',*SHORT]),'axis_lags.tsv')

def grouped_trans(d):
    y=coarsen(d,4)
    y['b100']=y.start
    z=pd.read_parquet(OUTPUT/'replicates.parquet',use_threads=False)
    y=y.merge(z,on=['chrom','b100'],validate='one_to_one')
    rows=[]
    for label in ['balanced_A','balanced_AoverB','raw_AoverB','balanced_activeoverdepleted','raw_activeoverdepleted']:
        for age in AGES:
            c=y[[f'{age}_{s}_{label}' for s in CONTROLS]].mean(axis=1)
            m=y[[f'{age}_{s}_{label}' for s in MUTANTS]].mean(axis=1)
            shift=m-c
            values=[spearmanr(shift,y[v]).statistic for v in VARS]
            rows.append([age,label,len(y),*values])
    trans=pd.DataFrame(rows,columns=['age','method','n_bins',*SHORT])
    print(trans.round(3).to_string(index=False))
    tsv(trans,'axis_trans.tsv')

def split_checks(d):
    # Test whether the two associations survive split sample definitions,
    # adding methylation baselines from the *other* batch only.
    results=[];rank=[]
    for batch in [1,2]:
        other=3-batch
        target={k:f'adult_{k}_batch{batch}' for k in PANEL}
        terms=ADJUST+[f'adult_{k}_control{other}' for k in ['total','fraction']]+[
            'P12_fraction_baseline','P12_total_baseline']
        for h in [0,1]:
            u=f'adult_ub_half{h}'
            for j in range(3):
                p=f'adult_lib{j}'
                cols=terms+[f'adult_k36me2_half{h}']
                models={'common':cols, 'U':cols+[u], 'P':cols+[p],'both':cols+[u,p]}
                prot=[('P','both'),('U','both')]
                _,q=benchmark(d,target,models,prot)
                q=q.assign(batch=batch,u_half=h,pc_pair=j+1)
                results.append(q)
                for k in [u,p]:
                    rank.append([batch,h,j+1,'U' if k==u else 'P',len(d),
                                *[spearmanr(d[k],d[y]).statistic for y in target.values()]])
    out=pd.concat(results)
    print('Disjoint baseline models')
    print(out.groupby(['model1','outcome']).delta_q2.agg(['mean','min','max']).round(5))
    tsv(out,'axis_split_models.tsv')
    z=pd.DataFrame(rank,columns=['batch','u_half','pc_pair','measurement','bins',*PANEL])
    print(z.groupby('measurement')[PANEL].agg(['mean','min','max']).round(4))
    tsv(z,'axis_split_ranks.tsv')

def sample_stats(d):
    tracks,ev,md=metadata()
    y=pd.read_parquet(CACHE/'multi25.parquet',use_threads=False).query('clean and ncg>=10').reset_index(drop=True)
    assert y[['chrom','start']].equals(d[['chrom','start']])
    groups=grid(d)
    rows=[];tests=[]
    for (u,p),g in groups.groupby(['uq','pq']):
        v=y.iloc[g.index]
        for mark in PANEL:
            sim=md[md.stage.eq('adult')&md.mark.eq(mark)]
            stat=v[sim.track].mean().to_numpy()*100
            res=library_model(sim,stat)
            np.testing.assert_allclose(res[0],g[mark].mean(),rtol=1.e-8)
            tests.append([u,p,mark,len(g),*res])
            rows.extend([u,p,mark,len(g),m.track,m.batch,m.sex,m.condition,reading] for m,reading in zip(sim.itertuples(),stat,strict=True))
    tsv(pd.DataFrame(rows,columns=['U','P','measurement','n','sample','batch','sex','condition','mean']),'axis_grid_samples.tsv')
    tsv(pd.DataFrame(tests,columns=['U','P','measurement','n','mean_shift','se','lo','hi','p','df']),'axis_grid_models.tsv')
    # Alternative age and phenotype correlations with no repeated relation to controls.
    metrics=[]
    for age,p in [('adult','adult_change'),('P12','P13_change')]:
        for t,a in [(p,'PC1'),(age+'_ub_response','H2AK119ub'),('P13_change','early PC1'),('adult_change','adult PC1')]:
            metrics.append([age,a,len(d),*[spearmanr(d[t],d[f'{age}_{q}_response']).statistic for q in PANEL]])
    tab=pd.DataFrame(metrics,columns=['outcome_stage','predictor','bins',*PANEL])
    print(tab.round(4).to_string(index=False));tsv(tab,'axis_stage.tsv')

def main():
    info()
    d=cohort()
    sample_stats(d)
    scl(d)
    grouped_trans(d)
    split_checks(d)
if __name__=='__main__': main()
