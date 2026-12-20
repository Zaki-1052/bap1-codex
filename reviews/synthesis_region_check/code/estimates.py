# reviews/synthesis_region_check/code/estimates.py
"""Verify eligibility, raw signal construction, map correlations and model summaries."""
import itertools
import numpy as np
import pandas as pd
import bioframe as bf
from scipy.stats import spearmanr
from shared import R, I, D, C, U, N, ALL, KEY, FULL, table, digest, emit, panel, calculate, donors

CHECK=[]
def test(name,value,expected,tol=1e-10):
    a,b=np.asarray(value,dtype=float),np.asarray(expected,dtype=float)
    assert a.shape==b.shape
    np.testing.assert_allclose(a,b,atol=tol,rtol=0,equal_nan=True,err_msg=name)
    CHECK.append([name,a.size,int(np.isnan(a).sum()),np.nanmax(abs(a-b)),tol])

def check_measures(x):
    mask=table(D/'mask.tsv.gz')
    overlaps=bf.count_overlaps(x[FULL],mask)['count'].to_numpy()
    test('eligible bins',(overlaps==0)&x.exact_n.ge(10)&x.all_CAC_n.ge(50),x.valid,0)
    # Construct each within-collection contrast with the same total weight per date.
    marks=table(D/'marks.tsv')
    info=marks[marks.main&marks.kind.eq('count')].merge(table(D/'marks_qc.tsv'),on='name',validate='1:1')
    assert not {'ATACmut1','ATACctrl1'}&set(info.name)
    grid=x[KEY].merge(pd.read_parquet(D/'grid_counts.parquet'),on=KEY,how='left',validate='1:1')
    counts=grid[info.name].to_numpy(dtype=float)
    assert np.isfinite(counts).all() and (counts>=0).all() and (info.readable>0).all()
    log_signal=np.log2(counts+.5)+np.log2(1e6/info.readable.to_numpy())
    for (stage,mark),g in info.groupby(['stage','mark']):
        lab=stage+'_'+mark
        weights=np.zeros((len(info),2))
        for (gt,_),obs in g.groupby(['gt','collection']):
            j=['ctrl','mut'].index(gt)
            weights[obs.index,j]=1/len(obs)/g.collection.nunique()
        test(lab+' weights',weights.sum(0),[1.,1.])
        control,mutant=(log_signal@weights).T
        test(lab+' response',mutant-control,x[lab+'_raw'])
        test(lab+' level',(mutant+control)/2,x[lab+'_level'])
    rna=table(C/'rna_bin_logcpm.tsv.gz')
    rna=x[FULL].merge(rna,on=FULL,how='left',validate='1:1')
    ctrl=rna.filter(regex='^RNAseqLateCtrl').to_numpy()
    mut=rna.filter(regex='^RNAseqLateMut').to_numpy()
    assert mut.shape==ctrl.shape==(len(x),7)
    test('nuclear RNA change',mut.mean(1)-ctrl.mean(1),x.cov_change)
    test('nuclear RNA average',(mut.mean(1)+ctrl.mean(1))/2,x.cov_mean)
    assert (x.ncg-x.exact_n).sum()==19
    y=table(D/'release_check.tsv').set_index('field')
    for stage,field in itertools.product(['adult','P12'],['T','M','H','share']):
        old={'T':'total','M':'mc','H':'hmc','share':'fraction'}[field]
        v=x[f'{stage}_{field}']
        w=x[f'{stage}_{old}_response']
        test(stage+' '+field+' release',v.corr(w),y.loc[stage+'_'+field,'r'])
    return x.loc[x.valid].reset_index(drop=True)

def check_map(x):
    mb=['chrom','mb']
    metric=['adult_T','adult_share','adult_M','adult_H','all_CAC_diff','adult_gst_response',
            'adult_k36me2_baseline','cov_change','adult_ub_raw','adult_ub_response','adult_ac_raw',
            'P12_ub_raw','P13_change','adult_change','emseq_CAC','wgbs_CAC','all_CC_diff','all_other_CA_diff']
    m=table(U/'specific/results/regional_maps_1mb_by_date.tsv.gz')
    m=m.loc[m.mark.eq('H2AK119ubLate')&m.quiet_bp.ge(200000)]
    pivot=m.pivot(index=mb,columns='date',values='lr')
    assert pivot.shape[1]==4 and pivot.notna().all(axis=None)
    ub=pivot.mean(axis=1).rename('ub_check')
    gr=x.drop(columns='mb').assign(mb=x.start//1_000_000).join(ub,on=mb)
    ok=~((gr.chrom=='chr6')&(gr.mb==64))&~((gr.chrom=='chr8')&gr.mb.between(30,71))&gr.ub_check.notna()
    test('map availability',ok,gr.map_ok,0)
    test('Opus mean by date',gr.ub_check,gr.ub_map)
    common=gr.loc[ok&(gr.groupby(mb).start.transform('size')>=20)].copy()
    broad=common.groupby(mb)[metric+['ub_map']].mean().reset_index()
    assert len(common)==84410 and len(broad)==2270
    within=common[metric]-common.groupby(mb)[metric].transform('mean')
    rho=table(D/'map_rho.tsv').set_index(['unit','predictor','outcome'])
    records=[]
    for unit,mat in [('25kb',x),('within_1Mb',within),('1Mb',broad)]:
        for a,b in itertools.permutations(metric+['ub_map'],2):
            key=(unit,a,b)
            if key not in rho.index: continue
            complete=mat[[a,b]].dropna()
            n=len(complete)
            value=spearmanr(complete[a],complete[b]).statistic
            row=rho.loc[key]
            assert n==row.n
            records.append([unit,a,b,n,value,row.rho])
    rec=pd.DataFrame(records,columns=['unit','predictor','outcome','n','rho','reference'])
    test('map and bin rho',rec.rho,rec.reference)
    assert broad.ub_map.nunique()==len(broad)
    broad=broad.sort_values('ub_map').reset_index(drop=True)
    q=table(D/'map_fifths.tsv').query("predictor=='ub_map'").set_index(['fifth','field'])
    for i in range(5):
        v=broad.iloc[i*454:(i+1)*454][metric]
        for col in v:
            row=q.loc[(i+1,col)]
            z=v[col].dropna()
            test(f'fifth {i+1} {col}',[len(z),z.mean(),(z<0).sum(),(z>0).sum()],
                 [row.n_units,row.avg,row.negative,row.positive])
    print('1 Mb ΔT lowest/highest',broad.head(454).adult_T.mean(),broad.tail(454).adult_T.mean())
    return rec

def check_hubs(x):
    f=table(R/'reviews/synthesis_contacts/data/grid.tsv.gz')
    g=f[f.valid&f.hub][FULL]
    h=x.merge(g,on=FULL,validate='1:1')
    assert len(g)==430 and len(h)==427
    refs=table(D/'contact_dna.tsv').query("panel=='hub'").set_index('field')
    for key in ['adult_T','adult_share','adult_M','adult_H','all_CAC_diff']:
        target=h[key]
        a=len(target)
        total=target.sum()
        by=h.groupby('chrom')[key].agg(['size','sum']).reindex(ALL,fill_value=0)
        omit=(total-by['sum'])/(a-by['size'])
        half=2.100922*np.sqrt(18)*omit.std(ddof=0)
        test(key+' strong regions',[a,target.mean(),target.mean()-half,target.mean()+half,(target>0).sum()],
             refs.loc[key,['n','mean','genome_lo','genome_hi','positive']])

def check_blocks():
    for kind in ['tree','linear','disjoint']:
        if kind=='disjoint':
            ref=table(D/'disjoint_predictions.tsv')
            blk=table(D/'disjoint_blocks.tsv.gz')
            keys=['comparison','outcome','cohort','setting']
        else:
            ref=table(D/f'{kind}_results.tsv')
            blk=pd.read_parquet(D/f'{kind}_blocks.parquet')
            keys=['comparison','outcome','cohort','mode','method']
        assert not blk.duplicated(keys+['chrom']).any()
        assert blk.groupby(keys).size().eq(19).all()
        group=blk.groupby(keys)
        total=group[['without_sse','with_sse','sst']].sum()
        est=pd.DataFrame({'before':1-total.without_sse/total.sst,'after':1-total.with_sse/total.sst})
        est['delta']=est.after-est.before
        est['better']=blk.without_sse.gt(blk.with_sse).groupby([blk[k] for k in keys]).sum()
        lost=group[['without_sse','with_sse','sst']].transform('sum')-blk[['without_sse','with_sse','sst']]
        omit=(lost.without_sse-lost.with_sse)/lost.sst
        half=omit.groupby([blk[k] for k in keys]).std(ddof=0)*np.sqrt(18)*2.100922
        est['genome_lo']=est.delta-half
        est['genome_hi']=est.delta+half
        expected=ref.set_index(keys)
        assert set(est.index)==set(expected.index)
        test(kind+' 19-chromosome summaries',est,expected.loc[est.index,est.columns])
        print(kind,'groups reaggregated',len(est))
        
if __name__=='__main__':
    x=calculate(panel())
    y=check_measures(x)
    print('assay and mask checks',len(CHECK))
    rho=check_map(y)
    check_hubs(y)
    check_blocks()
    files=[D/f for f in ['regional.parquet','mask.tsv.gz','marks.tsv','marks_qc.tsv','grid_counts.parquet',
                         'release_check.tsv','map_fifths.tsv','map_rho.tsv','contact_dna.tsv',
                         'model_terms.tsv','linear_blocks.parquet','linear_results.tsv','tree_blocks.parquet',
                         'tree_results.tsv','disjoint_blocks.tsv.gz','disjoint_predictions.tsv']]
    files+=[C/'rna_bin_logcpm.tsv.gz',U/'specific/results/regional_maps_1mb_by_date.tsv.gz',
            R/'reviews/synthesis_contacts/data/grid.tsv.gz',R/'manifests/evoc_samples.tsv',
            I/'acquisition/results/libraries.tsv',I/'cohorts/results/deep_EM_evoC.tsv',N/'sex_and_overlap.tsv']
    src=pd.DataFrame([(f.relative_to(R),f.stat().st_size,digest(f)) for f in files],columns=['research_path','bytes','sha256'])
    emit(src,'portable_files.tsv')
    emit(rho,'correlations.tsv')
    emit(pd.DataFrame(CHECK,columns=['quantity','values','missing','max_abs_error','tolerance']),'portable_checks.tsv')
