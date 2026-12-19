# reviews/audit_contacts/selection.py
"""Compare classification changes by archived candidate component; rerun the adult 2E association table."""
from replacement import *
from scipy.stats import spearmanr
import scipy

def load_fits(out,age):
    d=pd.read_table(source(out/f'{age}_refits.tsv.gz'))
    z=pd.read_table(source(out/f'{age}_cluster.tsv.gz'))
    assert z.cluster.is_unique
    allx=d[d.rule.eq('all')].copy()
    assert len(z)==allx.cluster.nunique()
    check=allx.groupby('cluster').PValue.agg(['size','min']).sort_index()
    b=z.set_index('cluster').sort_index()
    np.testing.assert_allclose((check['size']*check['min']).clip(upper=1),b.cluster_p,atol=1e-12)
    np.testing.assert_allclose(multipletests(b.cluster_p,method='fdr_bh')[1],b.cluster_q,atol=1e-12)
    z['direction']=z.cluster_direction
    z['rule']='cluster'
    frames={k:g.copy() for k,g in d.groupby('rule') if k!='all'}
    frames['cluster']=z
    return frames,allx

def assess(age,frames,allx,out):
    # The source and alternative tests need not select the same coordinates.
    # Use stable component IDs; the source's loop_id changes upon resorting.
    old=frames['historical']
    print('historical',age,len(old),'selected among >1 candidates',old.n.gt(1).sum())
    summary=[];transition=[]
    for k,g in frames.items():
        assert g.cluster.is_unique
        s=old.merge(g,on='cluster',validate='1:1',suffixes=['_source','_new'])
        same=(s.resolution_source==s.resolution_new)&(s.start1_source==s.start1_new)&(s.start2_source==s.start2_new)
        for subset,use in [('all',np.ones(len(s),dtype=bool)),('same_position',same),('changed_position',~same)]:
            v=s[use]
            if len(v)==0:continue
            for (a,b),j in v.groupby(['direction_source','direction_new']):
                transition.append(dict(age=age,rule=k,subset=subset,original=a,retest=b,n=len(j)))
        summary.append(dict(age=age,rule=k,n=len(g),up=g.direction.eq('up_in_mutant').sum(),down=g.direction.eq('down_in_mutant').sum(),
                     common=len(s),common_moves=sum(~same),common_rho=spearmanr(s.logFC_source,s.logFC_new).statistic,
                     common_both=sum((s.direction_source!='non_significant')&(s.direction_new!='non_significant')),
                     source_only=sum((s.direction_source!='non_significant')&(s.direction_new=='non_significant')),
                     new_only=sum((s.direction_source=='non_significant')&(s.direction_new!='non_significant')),
                     both_opposite=sum((s.direction_source!='non_significant')&(s.direction_new!='non_significant')&(s.direction_source!=s.direction_new))))
    # Compare test strength within components containing exactly one candidate at each represented resolution.
    # Fixed resolution-composition groups keep the competing opportunities comparable.
    t=allx.copy()
    shape=t.sort_values('resolution').groupby('cluster').resolution.agg(lambda x:','.join(str(y//1000) for y in x))
    t['shape']=t.cluster.map(shape)
    t=t[t['shape'].isin(['5,10','10,25','5,25','5,10,25']) & t.n.eq(t.groupby('cluster').cluster.transform('size'))]
    table=t.groupby(['age','shape','resolution','historical']).agg(n=('cluster','size'),p_median=('PValue','median'),
             q_hits=('FDR',lambda q:sum(q<.05)),logfc_abs=('logFC',lambda fc:fc.abs().median())).reset_index()
    table.to_csv(out/f'{age}_ranking.tsv',sep='\t',index=False)
    return pd.DataFrame(summary),pd.DataFrame(transition)

def classify(out,frames):
    marks=pd.read_table(source(out/'anchor_labels.tsv.gz'))
    assert not marks.duplicated(cols).any()
    cachefile=Path(os.environ['WORK'])/'retained/contacts/peaks_adult_H3K27ac.parquet'
    peaks=pd.read_parquet(source(cachefile),use_threads=False)
    matches=bf.overlap(marks[cols],peaks[cols+['FDR','Fold']],how='inner',return_index=True)
    winner=matches.sort_values(['index','FDR_','index_']).drop_duplicates('index').set_index('index')
    marks['Fold']=marks.index.map(winner.Fold_)
    summary=[];corr=[]
    for k,d in frames.items():
        legacy='legacy_' if k=='historical' else ''
        index=marks.set_index(cols)
        arms=[]
        for j in ['1','2']:
            keys=d[['chr'+j,'start'+j,'end'+j]].set_axis(cols,axis=1)
            target=index.loc[pd.MultiIndex.from_frame(keys)]
            assert len(target)==len(d)
            arms.append(target.reset_index().assign(cluster=d.cluster.to_numpy(),logFC=d.logFC.to_numpy()))
        a,b=arms
        x=a[legacy+'type']
        y=b[legacy+'type']
        ap='Active_Promoter'; ae='Active_Enhancer';pc='Polycomb'
        labels={'enh_enh':x.eq(ae)&y.eq(ae),'pro_enh':(x.eq(ap)&y.eq(ae))|(x.eq(ae)&y.eq(ap)),
                'pro_pro':x.eq(ap)&y.eq(ap),'polycomb_polycomb':x.eq(pc)&y.eq(pc),
                'ctcf_ctcf':a[legacy+'ctcf']&b[legacy+'ctcf']}
        for name,z in labels.items():
            for direction,code in [('up','up_in_mutant'),('down','down_in_mutant')]:
                s=d.direction.eq(code).to_numpy()
                t=d[['chr1']].rename(columns={'chr1':'chrom'}).assign(start=d.start1,end=d.end1).reset_index(drop=True)
                val=summarize(t,z.to_numpy(),s,np.ones(len(t),dtype=bool),match_width=False)
                summary.append(dict(rule=k,category=name,direction=direction,**{q:v for q,v in val.items() if not q.startswith('matched_')}))
        u=pd.concat(arms,ignore_index=True)
        v=u[u[legacy+'ac']&u.Fold.notna()]
        for level,j in [('occurrence',v),('anchor',v.groupby(cols)[['logFC','Fold']].mean()),('loop',v.groupby('cluster')[['logFC','Fold']].mean())]:
            corr.append(dict(rule=k,unit=level,n=len(j),rho=spearmanr(j.logFC,j.Fold).statistic))
    tab=pd.DataFrame(summary)
    staged=pd.read_csv(source(f2/'F2F_loop_fate_by_class.csv'))
    for s,name in [('down','pct_lost'),('up','pct_gained')]:
        sel=tab[tab.rule.eq('historical')&tab.direction.eq(s)]
        np.testing.assert_array_equal(sel.n,staged.n)
        np.testing.assert_allclose(sel.pct,staged[name],atol=1.e-8)
    tab.to_csv(out/'classes.tsv',sep='\t',index=False)
    pd.DataFrame(corr).to_csv(out/'correlations.tsv',sep='\t',index=False)

def rebuild(out,frames):
    source_table=pd.read_table(source(Path('replacement/estimates.tsv')))
    membership=pd.read_table(source(Path('replacement/membership.tsv.gz')),dtype={'invariant':'boolean'})
    query=membership[~membership.assay.isin(['loops','TAD'])].copy()
    original=source_table[source_table.panel.eq('2E')].copy()
    B,_=domains()
    matrix=[]
    signs={'up':'up_in_mutant','down':'down_in_mutant','invariant':'non_significant'}
    for k,d in frames.items():
        arms=pd.concat([d[['chr'+j,'start'+j,'end'+j,'direction']].set_axis(cols+['direction'],axis=1) for j in ['1','2']],ignore_index=True)
        arms=arms[~hit(arms,mask)]
        x=arms.assign(**{s:arms.direction.eq(v) for s,v in signs.items()}).groupby(cols,as_index=False)[list(signs)].max()
        targets={'loops_'+s:merged(x[x[s]]) for s in signs}
        markhits={name:hit(query,b) for name,b in targets.items()}
        domhits={name:hit(x,b) for name,b in B.items()}
        for r in original.itertuples(index=False):
            mk,sgn=r.query.split('_')
            if mk=='loops':
                u=x
                y=domhits[r.target]
            else:
                ix=query.assay.eq(mk)
                u=query[ix]
                y=markhits[r.target][ix.to_numpy()]
            result=summarize(u,u[sgn].to_numpy(bool),y,np.ones(len(u),dtype=bool))
            if k=='historical':
                for field,val in result.items(): np.testing.assert_allclose(val,getattr(r,field),atol=1e-8)
            matrix.append(dict(rule=k,query=r.query,target=r.target,archived_log2OR=r.archived_log2OR,**result))
    tab=pd.DataFrame(matrix)
    tab.to_csv(out/'associations.tsv',sep='\t',index=False)
    print(tab.pivot(index=['query','target'],columns='rule',values='log2OR').round(3).to_string())

def main(out):
    print(sys.version,pd.__version__,np.__version__,scipy.__version__)
    answers=[];changes=[]
    for age in ['P13','adult']:
        frames,allx=load_fits(out,age)
        a,b=assess(age,frames,allx,out)
        answers.append(a);changes.append(b)
    print(pd.concat(answers).round(4).to_string(index=False))
    pd.concat(answers).to_csv(out/'calls.tsv',sep='\t',index=False)
    pd.concat(changes).to_csv(out/'transitions.tsv',sep='\t',index=False)
    classify(out,frames)
    rebuild(out,frames)
    pd.DataFrame(manifest.items(),columns=['path','sha256']).to_csv(out/'comparison_inputs.tsv',sep='\t',index=False)
    print('PASS')
if __name__=='__main__':main(Path(sys.argv[1]))
