# investigations/polycomb/code/models.py
"""Compare information in local and flanking chromatin through chromosome-blocked prediction."""
from neighborhood import *
from screen import common
from sklearn.linear_model import Ridge
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import r2_score
from sklearn.ensemble import HistGradientBoostingRegressor
import argparse

# Predictors exclude all adult H3K27me3 measurements. K27me1 and K4 are exploratory proxies.
def multi(stems,terms=('c','d'),scales=('','f_')):
    return [s+k+'_'+v for s in scales for k in stems for v in terms]

CLUSTERS={
 'H2Aub':['Fold','Conc_ctrl','lnwidth']+multi(['ub'],scales=('','n_')),
 'context':['lnref','gc','lntss','lntss_coding','protein_body','cgi','ctcf_peak','wt_active_enh','wt_active_prom',
            'e_pc_c','pc_c','e_me3_c','f_e_me3_c','n_e_me3_c','f_lnref'],
 'H3K27ac':multi(['ac'],scales=('','n_')),
 'access':multi(['atac'],scales=('','n_')),
 'proximal':multi(['ub','ac','atac'],scales=('f_',)),
 'history':multi(['e_ac','e_ub','e_z','e_zac','e_zub'],scales=('','f_'))+['e_k4_c','e_me3_d','n_e_me3_d','f_e_me3_d'],
 'H2AZ':multi(['z','zac','zub']),
 'K36':multi(['k36me2','k36me3']),
 'ring':multi(['ring']),
 'K4':multi(['k4']),
 'K27me1':multi(['k27me1']),
 'PC1':['pc_d','e_pc_d'],
 'RNA':['rna_cov_mean','rna_cov_change','rna_near_100_mean','rna_near_100_change','rna_near_500_mean','rna_near_500_change'],
 'DNA':multi(['sum','hmc','e_sum','e_hmc']),
 'GST':multi(['gst']),
}
def inputs(use='training',assay='ub',subset='active',window='local'):
    d=read_panel(assay,window,use)
    if subset=='active':
        d=d[common(d)].copy().reset_index(drop=True)
    elif subset=='ub_any':
        d=d[d.direction=='gain'].copy().reset_index(drop=True)
    elif subset=='ac_any':
        d=d[d.epi_ac].copy().reset_index(drop=True)
    elif subset=='ub_in_ac_loss':
        d=d[common(d)&d.ac_loss].copy().reset_index(drop=True)
    elif subset!='all':raise ValueError(subset)
    n=read_panel(assay,'near' if assay!='genes' else 'tss',use)
    nr=n.set_index('landmark').loc[d.landmark].reset_index()
    near=[c for c in nr if c.endswith(('_c','_m','_d'))]
    d=pd.concat([d,nr[near].add_prefix('n_')],axis=1)
    d['gc']=nr.gc
    d['lnref']=np.log1p(nr.nref)
    if assay!='genes':
        d['lntss']=np.log1p(d.tss_dist)
        d['lntss_coding']=np.log1p(d.tss_dist_coding)
        d['lnwidth']=np.log1p(d.width)
    basefields=['nref','ncg']+[c for c in nr if c.endswith(('_c','_m','_d')) and not c.startswith(('pc_','e_pc_','rna_'))]
    d=plus_ring(d,use=use,fields=basefields)
    d['f_lnref']=np.log1p(d.f_nref)
    d['focal_d']=d.me3_d-d.f_me3_d
    d['z_minus_ac']=d.z_c-d.ac_c
    d['z_minus_zac']=d.z_c-d.zac_c
    d['early_z_minus_ac']=d.e_z_c-d.e_ac_c
    d['early_z_minus_zac']=d.e_z_c-d.e_zac_c
    d['depth']=d.ncg/d.nref.clip(lower=1)
    return d[d.f_adequate].reset_index(drop=True)

def sets():
    all_names=sum(CLUSTERS.values(),[])
    core_names=['H2Aub','context','H3K27ac','access','proximal']
    core=sum([CLUSTERS[k] for k in core_names],[])
    assert len(set(all_names))==len(all_names)
    p12=sum([CLUSTERS[k] for k in ['H2Aub','context','H3K27ac','access','proximal','history']],[])
    reduced=core+CLUSTERS['RNA']+CLUSTERS['K36']+CLUSTERS['PC1']+CLUSTERS['ring']+CLUSTERS['history']+CLUSTERS['DNA']
    out={'all':all_names,'H2Aub':CLUSTERS['H2Aub'],'H2Aub_ac':CLUSTERS['H2Aub']+CLUSTERS['H3K27ac'],
         'core':core,'history':p12,'reduced':reduced,'reduced_Z':reduced+CLUSTERS['H2AZ'],
         'H2AZ_control':multi(['z','zac'],terms=('c',),scales=('',)),'H2AZ_early':multi(['e_z','e_zac'],terms=('c',),scales=('',)),
         'Z_vs_ac':['z_minus_ac'],'Z_vs_Zac':['z_minus_zac'],'Z':['z_c'],'ac':['ac_c'],'remaining_ac':['ac_m'],
         'K27me1_proxy':['k27me1_m'],'P12_me3_shift':['e_me3_d'],'P12_me3_ctrl':['e_me3_c'],
         'begin':CLUSTERS['H2Aub']+['ac_c','ac_m','atac_c','atac_d','gc','lnref','lntss','protein_body','e_me3_c'],
         'early_Z_ratios':['early_z_minus_ac','early_z_minus_zac']}
    for nm,cols in CLUSTERS.items():
        if nm not in core_names:out['core_add_'+nm]=core+cols
        out['all_minus_'+nm]=[k for k in all_names if k not in cols]
    select={
       'ctrl_Z':['z_c'],'ctrl_Zac':['zac_c'],'ctrl_Zub':['zub_c'],'ctrl_combo':['z_c','zac_c','zub_c'],
       'early_Z':['e_z_c'],'early_Zac':['e_zac_c'],'early_combo':['e_z_c','e_zac_c','e_zub_c'],
       'P12_me3':['e_me3_d'],'P12_me3_region':['e_me3_d','f_e_me3_d'],'K27me1ctrl':['k27me1_c'],
       'K27me1mut':['k27me1_m'],'K27me1change':['k27me1_d'],'K36me2ctrl':['k36me2_c'],'K36me2change':['k36me2_d'],
       'ctrl_together':['z_c','zac_c','zub_c','k27me1_c','ring_c','k36me2_c','k36me3_c','k4_c'],
       'DNA_base':['sum_c','hmc_c'],'DNA_shift':['sum_d','hmc_d'],'DNA_early':['e_sum_c','e_hmc_c'],
       'early_combo_shift':['e_me3_d','e_z_c','e_zac_c','e_ub_c','e_ub_d','e_ac_c','e_ac_d'],
       'overall_combo':['e_me3_d','e_z_c','z_c','zac_c','ring_c','k27me1_c','k27me1_m','k36me2_c','k36me2_d','pc_d']}
    for nm,cols in select.items():
        out['begin_add_'+nm]=out['begin']+cols
        # A removal contrast is defined only for columns actually in the full model.
        if set(cols)<=set(all_names):
            out['all_minus_'+nm]=[k for k in all_names if k not in cols]
    for x in out.values():
        assert len(x)==len(set(x)),x
    assert not any(x.startswith(('me3','f_me3','n_me3')) for x in sum(out.values(),[]))
    return out

def predict(train,test,names,targets,nonlinear=False):
    X=train[names].to_numpy(dtype='f8')
    T=test[names].to_numpy(dtype='f8')
    y=train[targets].to_numpy(dtype='f8')
    assert np.isfinite(X).all() and np.isfinite(T).all() and np.isfinite(y).all()
    if nonlinear:
        cols=[]
        for j in range(y.shape[1]):
            model=HistGradientBoostingRegressor(random_state=1408,early_stopping=False,max_leaf_nodes=10,
                   min_samples_leaf=45,learning_rate=.08,max_iter=110,l2_regularization=2.0).fit(X,y[:,j])
            cols.append(model.predict(T))
        return np.column_stack(cols)
    tr=StandardScaler().fit(X)
    model=Ridge(alpha=.03*len(X),solver='cholesky').fit(tr.transform(X),y)
    return model.predict(tr.transform(T)).reshape(len(test),len(targets))

def grouped_analysis(d,features,targets,nonlinear=False,test=None):
    # All groups use identical rows. Differences in assigned model importance are conditional.
    cols=list(dict.fromkeys(sum(features.values(),[])+targets))
    d=d.dropna(subset=cols).copy().reset_index(drop=True)
    print('complete features',len(d),flush=True)
    if test is not None:
        test=test.dropna(subset=cols).copy().reset_index(drop=True)
        assert not set(d.chrom)&set(test.chrom)
        output=test
        masks=[(np.ones(len(d),bool),np.ones(len(test),bool))]
    else:
        output=d
        if nonlinear:
            chrom=np.array(sorted(set(d.chrom),key=lambda c:int(c[3:])))
            blocks=[d.chrom.isin(chrom[i::4]).to_numpy() for i in range(4)]
        else:
            blocks=[d.chrom.eq(c).to_numpy() for c in sorted(set(d.chrom))]
        masks=[(~x,x) for x in blocks]
    out=[];by_chr=[];traces=[]
    y=output[targets].to_numpy()
    for nm,fs in features.items():
        pred=np.full(y.shape,np.nan)
        for tr,te in masks:
            pred[te]=predict(d[tr],output[te],fs,targets,nonlinear)
        assert np.isfinite(pred).all()
        for j,name in enumerate(targets):
            base=dict(model=nm,outcome=name,n=len(output),nf=len(fs))
            yy=y[:,j];pr=pred[:,j]
            out.append(dict(**base,q2=r2_score(yy,pr),rho=st.spearmanr(yy,pr).statistic,mae=np.abs(yy-pr).mean()))
            for c,ix in output.groupby('chrom').indices.items():
                by_chr.append(dict(model=nm,outcome=name,chrom=c,n=len(ix),sse=np.square(yy[ix]-pr[ix]).sum(),
                                      sst=np.square(yy[ix]-yy.mean()).sum(),sum=yy[ix].sum(),ss=np.square(yy[ix]).sum()))
            traces.append(pd.DataFrame({nm+'__'+name:pr}))
    return pd.DataFrame(out),pd.DataFrame(by_chr),pd.concat([output[['landmark','chrom',*targets]],*traces],axis=1)

TREES=['H2Aub','H2Aub_ac','begin','core','history','all','reduced','reduced_Z',
       'all_minus_H2AZ','all_minus_K27me1','all_minus_history','all_minus_K36','all_minus_DNA','all_minus_H3K27ac',
       'all_minus_PC1','all_minus_ring','all_minus_RNA','all_minus_ctrl_Z','all_minus_P12_me3','begin_add_ctrl_Z',
       'begin_add_early_Z','begin_add_K27me1mut','begin_add_P12_me3','begin_add_overall_combo']
def run(subset,kind,mode):
    fs=sets()
    tree=kind=='tree'
    targets=['me3_d','focal_d'] if tree else ['me3_d','focal_d','me3_a_d','me3_b_d','me3_ld']
    if tree:fs={k:fs[k] for k in TREES}
    if subset!='active':fs={k:fs[k] for k in TREES}
    d=inputs(subset=subset)
    name=f'{mode}_{subset}_{kind}'
    assert not d.held.any()
    test=inputs(use='holdout',subset=subset) if mode=='holdout' else None
    write(pd.DataFrame([(k,f) for k,v in fs.items() for f in v],columns=['model','feature']),TAB/(name+'_variables.tsv'))
    model,chrom,trace=grouped_analysis(d,fs,targets,tree,test)
    write(model,TAB/(name+'.tsv'));write(chrom,TAB/(name+'_chrom.tsv'))
    write(trace,TAB/(name+'_traces.tsv.gz'),float_format='%.7g')
    for label in targets[:2]:
        x=model[model.outcome.eq(label)].sort_values('q2')
        print(label,x[~x.model.str.startswith('all_minus_')][['model','nf','q2','rho','mae']].round(4).to_string(index=False))
        print(x[x.model.str.startswith('all_minus_')].head(12)[['model','nf','q2','rho','mae']].round(4).to_string(index=False))
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('mode',choices=['training','holdout'])
    parser.add_argument('kind',choices=['ridge','tree'])
    parser.add_argument('--subset',choices=['active','ub_any','ub_in_ac_loss'],default='active')
    args=parser.parse_args()
    run(args.subset,args.kind,args.mode)
