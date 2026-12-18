# investigations/progression/switching.py
"""Follow the same vM25 intervals into adulthood without selecting adult calls."""
import os
os.environ['JOBLIB_MULTIPROCESSING']='0'
from reversals import *
from sklearn.metrics import roc_auc_score,r2_score
from sklearn.linear_model import Ridge
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
from scipy.special import expit

MODELS=HERE.parent/'assay_model/results'
RNA=HERE.parent/'rna/tables'
MARKS=['ac','ub','me3','atac','k36me2','k36me3','ring']
EXT=['d4','d8','d14','wt_brd','etv','brd']
SUMMARY=['P12_mc_common','P12_hmc_common','adult_mc_common','adult_hmc_common','adult_total_common',
         'P12_mc_delta','P12_hmc_delta','adult_mc_delta','adult_hmc_delta','log_length','density',
         'P12_mc_mean','P12_hmc_mean','development_mc','development_hmc',
         'adult_ac','adult_atac','adult_me3','adult_ub','adult_ring','P12_ac','P12_ub','P12_me3',
         'P12_RNA','adult_RNA','normal','gc_specificity','d4','d8','d14','wt_brd','ac_timing']


def build():
    a=read(TAB/'release_comparison.tsv.gz')
    t,raw=inputs('genes')
    t['density']=1000*t.nref/t.length
    t['log_length']=np.log2(t.length)
    r=t[['id','ensembl','density','log_length','overlapping_gene']].copy()
    for v in ['mc','hmc']:
        d=read(TAB/f'genes_{v}.tsv.gz').set_index('id').reindex(t.id)
        r[f'P12_{v}_mean']=(d.yc.values+d.ym.values)/2
        r[f'P12_{v}_base']=d.yc.values
        r[f'adult_{v}_base']=d.ac.values
        r[f'development_{v}']=d.D.values
    # Signals have different sample scales. Each library is ranked among the
    # clean ≥20-site coding bodies, then genotype averages are compared.
    m=read(R/'manifests/chromatin_tracks.tsv')
    m=m[m.mark.isin(MARKS)&m.role.eq('primary')]
    q=fetch('genes',columns=['gene_id']+m.track.tolist())
    assert q.gene_id.equals(t.id)
    keep=t.clean&t.ncg.ge(20)
    rank=q.loc[keep,m.track].rank(method='average',pct=True,axis=0)*100
    for (mark,age),v in m.groupby(['mark','stage']):
        r.loc[keep,age+'_'+mark]=rank[v[v.condition.eq('mut')].track].mean(axis=1)-rank[v[v.condition.eq('ctrl')].track].mean(axis=1)
    c=read(TAB/'reference_signal.tsv.gz').query("panel=='genes'")
    assert np.array_equal(c.id.values,t.id)
    for label in EXT:r[label]=np.log2(c[label].to_numpy()+.01)
    r['ac_timing']=r.d14-r.d4
    for age,label in [('P12','p12'),('adult','adult')]:
        s=read(RNA/f'salmon_{label}_adjusted_genes.tsv')
        assert s.gene_id_unversioned.is_unique
        x=s.set_index('gene_id_unversioned').reindex(t.ensembl).reset_index(drop=True)
        overlap=np.maximum(np.minimum(t.end,x.end)-np.maximum(t.start,x.start),0)
        eligible=t.chrom.eq(x.chrom)&t.strand.eq(x.strand)&(overlap/np.maximum(t.length,x.end-x.start)>=.5)&x.baseMean.ge(10)
        r[age+'_RNA']=x.log2FoldChange.where(eligible)
        r[age+'_RNAq']=x.padj.where(eligible)
        r[age+'_mean']=x.baseMean.where(eligible)
    expr=read(HERE.parent/'perturbation_rna/results/sepp_gene_reference.tsv.gz').set_index('gid').reindex(r.ensembl)
    r['normal']=np.log2(.5+expr.adult_GC_defined_mean_gc_cpm.to_numpy())
    r['gc_specificity']=expr.adult_GC_defined_specificity.to_numpy()
    g=a.loc[a.analysis&a.id.notna()].merge(r,on='id',validate='one_to_one')
    for age in AGE:
        g[age+'_total_common']=g[age+'_mc_common']+g[age+'_hmc_common']
        for k in ['mc','hmc']:g[age+'_'+k+'_delta']*=100
    source=read(LEGACY/'P12_genes.tsv.gz').reset_index(names='source_idx')
    g=g.merge(source[['source_idx',*KEY]],on=KEY,validate='one_to_one')
    fits=read(MODELS/'P12_genes_exact_models.tsv.gz')
    x=fits.pivot(index='source_idx',columns=['method','mark'],values='q')
    x.columns=['early_'+m+'_'+k for m,k in x.columns]
    g=g.merge(x.reset_index(),on='source_idx',validate='one_to_one')
    g['early']=state(g.P12_mc_delta,g.P12_hmc_delta)
    g['late']=state(g.adult_mc_delta,g.adult_hmc_delta)
    g['early_raw']=state(g.P12_mc_common,g.P12_hmc_common)
    g['late_raw']=state(g.adult_mc_common,g.adult_hmc_common)
    g['early_class']=g.early.eq('M-H+')&g.P12_both
    g['adult_switch']=g.late.eq('M+H-')&g.adult_both
    g['adult_persist']=g.late.eq('M-H+')&g.adult_both
    g['secondary_class']=g.early.eq('M-H+')&g.early_arcsine_mc.lt(.05)&g.early_arcsine_hmc.lt(.05)
    g['panel']=np.select([g.early_class&g.adult_switch,g.early_class&g.adult_persist,g.early_class],
                         ['switch','persist','other_early'],default='remaining')
    assert g.id.is_unique
    write(g,TAB/'switch_genes.tsv.gz',float_format='%.10g')
    return g


def populations(g):
    yield 'P12_both',g.early_class
    yield 'P12_both_pool',g.secondary_class
    yield 'P12_sign',g.early_raw.eq('M-H+')
    yield 'other_signs',~g.early_raw.eq('M-H+')
    yield 'not_selected',~g.P12_both
    yield 'all',g.id.notna()
    yield 'nonoverlap',g.early_class&~g.overlapping_gene
    yield 'P12_common_large',g.P12_mc_common.lt(-.5)&g.P12_hmc_common.gt(.5)


def describe(g):
    rows=[]
    counts=[]
    for label,t in g.groupby('panel'):
        for k in SUMMARY:
            v=t[k].dropna()
            rows.append(dict(panel=label,n=len(t),feature=k,known=len(v),median=v.median(),mean=v.mean(),
                 q25=v.quantile(.25),q75=v.quantile(.75),negative=v.lt(0).sum(),positive=v.gt(0).sum()))
        for stage in ['P12','adult']:
            z=t[stage+'_RNA']
            for band,r in [('all',z.notna()),('RNA_q05',t[stage+'_RNAq'].lt(.05)),('RNA_abs025',z.abs().ge(.25))]:
                counts.append(dict(panel=label,n=len(t),tested=z.notna().sum(),stage=stage,specification=band,
                         eligible=r.sum(),lower=(r&z.lt(0)).sum(),higher=(r&z.gt(0)).sum()))
    out=pd.DataFrame(rows)
    write(out,TAB/'switch_characteristics.tsv')
    write(pd.DataFrame(counts),TAB/'switch_rna.tsv')
    print(out.pivot(index='feature',columns='panel',values='median').round(3).to_string(),flush=True)
    print(pd.DataFrame(counts).query("stage=='adult'").to_string(index=False),flush=True)


def grouped_effects(g):
    rows=[]
    contrasts=[]
    ids=[]
    for pop,mask in populations(g):
        for marker in ['d14','normal','gc_specificity','d4','wt_brd','ac_timing']:
            q=g.loc[mask&g[marker].notna()].copy()
            if len(q)<25:continue
            q['group']=pd.qcut(q[marker],5,labels=False,duplicates='drop')+1
            if marker=='d14':ids.append(q[['id','group']].assign(population=pop))
            fields=dict(population=pop,marker=marker)
            for group,t in q.groupby('group'):
                rec=dict(**fields,group=group,n=len(t),minimum=t[marker].min(),maximum=t[marker].max(),
                         switch=t.adult_switch.sum(),persist=t.adult_persist.sum(),
                         any_switch=t.late.eq('M+H-').sum(),any_persist=t.late.eq('M-H+').sum(),
                         raw_switch=t.late_raw.eq('M+H-').sum(),raw_persist=t.late_raw.eq('M-H+').sum())
                for k in SUMMARY:rec[k+'_mean']=t[k].mean()
                rows.append(rec)
            for name in ['adult_switch','adult_persist','adult_mc_common','adult_hmc_common','adult_total_common','adult_ac','adult_ub','adult_RNA']:
                a=q.loc[(q.group==5)&q[name].notna()]
                b=q.loc[(q.group==1)&q[name].notna()]
                if min(len(a),len(b))<5:continue
                h=a[name].mean();l=b[name].mean()
                # Remove all genes on the chromosome, fixing the externally defined membership.
                alt=np.array([a.loc[a.chrom.ne(c),name].mean()-b.loc[b.chrom.ne(c),name].mean() for c in AUTO])
                ci=student.ppf(.975,18)*np.sqrt(18/19*np.sum((alt-alt.mean())**2))
                contrasts.append(dict(**fields,outcome=name,n_high=len(a),n_low=len(b),high=h,low=l,
                                     delta=h-l,lo=h-l-ci,hi=h-l+ci,drop_min=alt.min(),drop_max=alt.max()))
    values=pd.DataFrame(rows)
    compare=pd.DataFrame(contrasts)
    write(values,TAB/'switch_quintiles.tsv.gz',float_format='%.9g')
    write(compare,TAB/'switch_extremes.tsv',float_format='%.9g')
    write(pd.concat(ids,ignore_index=True),TAB/'switch_quintile_ids.tsv.gz')
    print(values.query("population in ['P12_both','P12_both_pool','not_selected'] and marker=='d14'")[
          ['population','group','n','switch','persist','raw_switch','raw_persist','P12_mc_common_mean','P12_hmc_common_mean',
           'adult_mc_common_mean','adult_hmc_common_mean','adult_RNA_mean']].round(3).to_string(index=False),flush=True)


def backup(g):
    # Predict outcomes without adult Bap1 measurements. Young genotype differences
    # and levels enter separately. External features are summaries of other cohorts.
    early=['P12_mc_mean','P12_hmc_mean','P12_mc_common','P12_hmc_common']
    seq=['log_length','density','P12_mean_coverage']
    full=seq+early
    ext=['d4','d8','d14','wt_brd']
    features={'start':seq,'start_ac':seq+['d14'],'early':full,'early_ac':full+['d14'],'early_normal':full+ext,
              'early_normal_histones':full+ext+['P12_ub','P12_me3','P12_ac']}
    outcomes=['adult_mc_common','adult_hmc_common','adult_total_common','adult_switch','adult_persist']
    rows=[]
    for label,mask in populations(g):
        q=g.loc[mask].reset_index(drop=True)
        if len(q)<100:continue
        for name,cols in features.items():
            y=q[outcomes].to_numpy(float)
            x=q[cols].to_numpy(float)
            assert np.isfinite(x).all() and np.isfinite(y).all()
            pred=np.full_like(y,np.nan)
            for c in AUTO:
                train=q.chrom.ne(c)
                if train.all():continue
                model=make_pipeline(StandardScaler(),Ridge(alpha=.02*train.sum()))
                model.fit(x[train],y[train])
                pred[~train]=model.predict(x[~train])
            assert np.isfinite(pred).all()
            for j,k in enumerate(outcomes):
                auc=np.nan
                if k in ['adult_switch','adult_persist'] and 0<y[:,j].mean()<1:
                    auc=roc_auc_score(y[:,j],pred[:,j])
                rows.append(dict(population=label,model=name,columns=','.join(cols),n=len(q),outcome=k,
                                 q2=r2_score(y[:,j],pred[:,j]),rho=spearmanr(y[:,j],pred[:,j]).statistic,auc=auc))
    d=pd.DataFrame(rows)
    write(d,TAB/'switch_forecast.tsv')
    print(d.query("population=='P12_both'").pivot(index='model',columns='outcome',values='q2').round(3).to_string(),flush=True)

if __name__=='__main__':
    g=build()
    print('study size',len(g),g.panel.value_counts())
    describe(g)
    grouped_effects(g)
    backup(g)
