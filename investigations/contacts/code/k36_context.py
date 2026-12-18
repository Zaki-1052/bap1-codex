# investigations/contacts/code/k36_context.py
"""Crossed H2AK119ub shifts and H3K36me2 context, with DNA and RNA controls."""
from common import *
from axes import benchmark,forecast_cv,UK,K3,PC,ADJUST
from rna_adjust import inputs,sets,HISTORY
from joint_marks import K0,U0,OUTCOMES
from multi25 import metadata,library_model,CG_M
from orthogonal import PAIRLIST
from scipy.stats import spearmanr
import pyarrow as pa
pa.set_cpu_count(1);pa.set_io_thread_count(1)
DEEP=['CAC','CC','CTC','other_CA','other_CT']
KCTRL='adult_k36me2_baseline'
DNA=['adult_total_response','adult_hmc_response','adult_mc_response','adult_fraction_response']
CORE=['gc_frac','cac_number','cac_coverage','ca_number','cc_number','ctc_number']
REF=ROOT.parent/'noncg/results'
def attached():
    d=inputs()
    p=pd.read_parquet(CACHE/'pilot_tests.parquet',use_threads=False)
    assert p[['chrom','start']].equals(d[['chrom','start']])
    for y in OUTCOMES[2:]+['emseq_CC','wgbs_CC','emseq_CTC','wgbs_CTC','emseq_CA','wgbs_CA']:
        d[y]=p[y]
    deep=pd.concat([pd.read_parquet(CACHE/'deep'/f'{c}.parquet',use_threads=False) for c in AUTOS])
    deep=d[['chrom','start']].merge(deep,on=['chrom','start'],validate='one_to_one',how='left')
    assert deep.notna().all().all()
    for mode in ['all','far']:
        for t in DEEP:
            prefix=mode+'_'+t+'_'
            n=deep[prefix+'n']
            c=deep[prefix+'ctrl']
            m=deep[prefix+'mut']
            np.testing.assert_array_less(n.to_numpy(),deep[prefix+'coord_n'].to_numpy()+.5)
            d[prefix+'n']=n
            d[prefix+'diff']=(100*(m-c)/n).where(n>=50)
            d[prefix+'base']=(100*c/n).where(n>=50)
            d[prefix+'mean']=(50*(c+m)/n).where(n>=50)
    d['gc_frac']=deep.gc_bp/25000
    d['cac_number']=np.log1p(deep.all_CAC_coord_n)
    d['cac_coverage']=deep.all_CAC_n/deep.all_CAC_coord_n
    d['ca_number']=np.log1p(deep.all_CAC_coord_n+deep.all_other_CA_coord_n)
    d['cc_number']=np.log1p(deep.all_CC_coord_n)
    d['ctc_number']=np.log1p(deep.all_CTC_coord_n)
    assert np.isfinite(d[CORE].to_numpy()).all()
    print('common deep group sites', {t:int(d['all_'+t+'_n'].sum()) for t in DEEP})
    print('eligible per context',d[['all_'+t+'_diff' for t in DEEP]].count().to_dict())
    return d.copy()

def corners(d):
    masks=[
        ('pooled',UK,K0),
        ('control',UK,KCTRL),
        ('logs','adult_ub_logdiff','adult_k36me2_logmean'),
        ('masked','ub_outside',K0),
        ('shift',UK,K3),
        ('half_1','adult_ub_half0',K0),
        ('half_2','adult_ub_half1',K0)]
    outcomes=DNA+['full_total','adult_gst_response','P12_total_response','P12_fraction_response','adult_ub_response',
        K0,KCTRL,K3,PC,'adult_total_baseline','P12_total_baseline','adult_fraction_baseline','cov_mean','cov_change']+[
        k for k in d if k.endswith(('_diff','_base')) and k.startswith(('all_','far_'))]+[
        f'{k}_{c}' for k in ['emseq','wgbs'] for c in ['CAC','CA','CC','CTC']]+['wgc_delta_pool']
    assert len(set(outcomes))==len(outcomes)
    details=[]; effects=[]; bychrom=[]
    for spec,u,k in masks:
        q=d if spec!='masked' else d[(d.full_n>=10)&(d.kept_bp>=12500)]
        uq=pd.qcut(q[u],5,labels=False)+1
        kq=pd.qcut(q[k],5,labels=False)+1
        out=q[outcomes].copy()
        out.loc[q.full_n<10,'full_total']=np.nan
        chrom=q.chrom.str[3:].astype(int).to_numpy()-1
        rng=np.random.default_rng(337)
        boot=rng.multinomial(19,np.ones(19)/19,size=3000)
        for (ki,ui),g in out.groupby([kq,uq]):
            b=g.agg(['count','mean','median']).T
            summaries=b.join(pd.DataFrame({'n_pos':(g>0).sum(),'n_gain_1':(g>1).sum(),'n_loss_1':(g< -1).sum()}))
            details.append(summaries.rename_axis('outcome').reset_index().assign(spec=spec,k=ki,u=ui))
        for target in outcomes:
            score=out[target].to_numpy()
            if not np.any(np.isfinite(score)): raise ValueError(target)
            records=[]
            for i,j in [(5,5),(5,1),(1,5),(1,1)]:
                applied=(kq.to_numpy()==i)&(uq.to_numpy()==j)&np.isfinite(score)
                n=np.bincount(chrom[applied],minlength=19)
                y=np.bincount(chrom[applied],weights=score[applied],minlength=19)
                if target in DNA+['all_CAC_diff','all_CC_diff','emseq_CAC','wgbs_CAC','wgc_delta_pool']:
                    bychrom.extend([[spec,target,i,j,c,ns,ys] for c,ns,ys in zip(AUTOS,n,y,strict=True)])
                assert np.all(boot@n>0)
                records.append(np.r_[y.sum()/n.sum(),(boot@y)/(boot@n)])
            high=records[0]-records[1]; low=records[2]-records[3]
            change=high-low
            effects.append([spec,target,len(q),high[0],low[0],change[0],
                            *np.quantile(change[1:],[.025,.975])])
    x=pd.concat(details)
    tsv(x,'k36_grid.tsv')
    cols=['spec','outcome','n_bins','U_shift_high_K','U_shift_low_K','difference','chrom_low','chrom_high']
    effect=pd.DataFrame(effects,columns=cols)
    tsv(effect,'k36_effects.tsv')
    tsv(pd.DataFrame(bychrom,columns=['spec','outcome','k','u','chrom','n','sum']),'k36_grid_chrom.tsv.gz')
    print(effect[effect.spec.eq('pooled')].round(4).to_string(index=False))
    check=pd.read_csv(OUT/'joint_marks_grid.tsv',sep='\t')
    check=check.query('K_feature==@K0')
    z=x[x.spec.eq('pooled')].merge(check,left_on=['k','u','outcome'],right_on=['K_quintile','U_quintile','outcome'])
    assert len(z)==len(check)
    np.testing.assert_allclose(z.mean_x,z.mean_y,atol=1.e-8)

def sample_grid(d):
    # These groups use separate assays from the DNA measurements.
    tr,ev,md=metadata()
    entire=pd.read_parquet(CACHE/'multi25.parquet',use_threads=False).query('clean').reset_index(drop=True)
    raw=entire.loc[entire.ncg.ge(10)].reset_index(drop=True)
    assert raw[['chrom','start']].equals(d[['chrom','start']])
    x=[];tests=[]
    for spec,k in [('pooled',K0),('control',KCTRL)]:
        uq=pd.qcut(d[UK],5,labels=False)+1
        kq=pd.qcut(d[k],5,labels=False)+1
        for stage in ['P12','adult']:
            for mark in CG_M+['gst']:
                sub=md.loc[(md.stage==stage)&(md.mark==mark)]
                score=raw[sub.track].copy()
                if mark=='gst': score=entire[sub.track].rank(pct=True).loc[entire.ncg.ge(10)].reset_index(drop=True)*100.
                else: score*=100
                q=score.groupby([kq,uq]).mean()
                high=(q.loc[(5,5)]-q.loc[(5,1)]).to_numpy()
                low=(q.loc[(1,5)]-q.loc[(1,1)]).to_numpy()
                for h,l,w in zip(high,low,sub.itertuples(),strict=True):
                    x.append([spec,stage,mark,w.track,w.condition,w.batch,w.sex,h,l,h-l])
                estimate=library_model(sub,high-low)
                means=d[f'{stage}_{mark}_response'].groupby([kq,uq]).mean()
                delta=means.loc[5,5]-means.loc[5,1]-means.loc[1,5]+means.loc[1,1]
                np.testing.assert_allclose(estimate[0],delta,atol=1.e-7)
                tests.append([spec,stage,mark,*estimate])
    values=pd.DataFrame(x,columns=['spec','stage','mark','sample','group','batch','sex','high_K_U_difference','low_K_U_difference','interaction'])
    fit=pd.DataFrame(tests,columns=['spec','stage','mark','difference','se','lo','hi','p','df'])
    tsv(values,'k36_grid_samples.tsv');tsv(fit,'k36_grid_models.tsv')
    print(fit.round(4).to_string(index=False))

def competing(d,measures,extra,tag):
    # Main effects and quadratics for context. Interactions with H2AK119ub
    # change are added separately and jointly. Form products after centering
    # at the same grand means. Ridge scales and fits each training fold alone.
    rna=sets(d)[0]['RNA_all']
    mods=[k for k in HISTORY if k!=UK]+[PC]+CORE+extra
    modRNA=['cov_log','cov_mean','cov_logfold','cov_change','near_100_change','near_500_change',
            'wb_exp','wb_delta','te_exp','te_delta','p12_delta','dev_delta']
    mods+=modRNA
    assert len(mods)==len(set(mods))
    allcov=list(dict.fromkeys(mods+rna+[UK]))
    x=d[allcov].copy()
    u=d[UK]-d[UK].mean()
    products={};standard=[]
    for k in mods+[UK]:
        y=d[k]-d[k].mean()
        products[k+'__quadratic']=y*y
        if k!=UK: products[k+'_by_U']=u*y
    x=pd.concat([d[['chrom','start']],x,pd.DataFrame(products,index=x.index)],axis=1)
    main=allcov+[k+'__quadratic' for k in mods+[UK]]
    cross=[k+'_by_U' for k in mods]
    terms={'main':main,'all':main+cross}
    tests=[]
    for name in [K0,K3,'adult_k36me3_meanrank','adult_ac_meanrank','adult_atac_meanrank',U0,
                 'cov_mean','P12_total_pooled','adult_meanpc','gc_frac','adult_me3_meanrank']+extra:
        f=name+'_by_U'
        if f not in cross: raise ValueError(name)
        terms['add_'+name]=main+[f]
        terms['drop_'+name]=main+[k for k in cross if k!=f]
        tests.extend([('main','add_'+name),('drop_'+name,'all')])
    tests.append(('main','all'))
    match=d[measures].notna().all(axis=1)
    z=pd.concat([x,d[measures]],axis=1)
    assert not z.columns.duplicated().any()
    scores,gains=benchmark(z.loc[match],{k:k for k in measures},terms,tests)
    print(tag,'fit',int(match.sum()),'bins',gains[gains.model1.eq('drop_'+K0)][['outcome','delta_q2','p025','p975']].round(5).to_dict('records'))
    return scores.assign(source=tag),gains.assign(source=tag)

def main():
    info()
    if sys.argv[1:]==['samples']:
        sample_grid(pd.read_parquet(CACHE/'context25.parquet',use_threads=False))
        return
    assert len(sys.argv)==1
    d=attached()
    d.to_parquet(CACHE/'context25.parquet',index=False)
    tsv(d[['chrom','start','all_CAC_n','all_CAC_base','all_CAC_diff','far_CAC_n','far_CAC_diff','all_CC_diff',
       'all_CTC_diff','all_other_CA_diff','all_other_CT_diff',PC,UK,K3,K0,KCTRL,'adult_total_response','adult_fraction_response']],
       'k36_minimal.tsv.gz')
    corners(d)
    sample_grid(d)
    designs=[('main',DNA+['all_CAC_diff','all_CC_diff','all_CTC_diff','all_other_CA_diff','adult_gst_response'],[]),
          ('masked',['full_total','far_CAC_diff','far_CC_diff'],[])]
    for i in [1,2]:
        designs.append(('batch'+str(i),['adult_total_batch'+str(i),'adult_fraction_batch'+str(i)],
                         ['adult_total_control'+str(3-i),'adult_fraction_control'+str(3-i)]))
    samples=[];gains=[]
    for tag,y,level in designs:
        q=d if tag!='masked' else d[d.full_n.ge(10)&d.kept_bp.ge(12500)].copy()
        if tag=='masked': q[UK]=q.ub_outside
        a,b=competing(q,y,level,tag)
        samples.append(a);gains.append(b)
    tsv(pd.concat(samples),'k36_interaction_models.tsv')
    tsv(pd.concat(gains),'k36_interaction_tests.tsv')
if __name__=='__main__': main()
