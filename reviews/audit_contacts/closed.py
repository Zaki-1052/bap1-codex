# reviews/audit_contacts/closed.py
"""Use one tested interval per row in panels 1C and 2E. Preserve the lab's target beds and mask."""
from overlap import *
from scipy.stats import fisher_exact
from statsmodels.stats.multitest import multipletests

def measure(name,t,geometry,u,label,y):
    # Indexed inputs are already matched to their universe. A gene bed may overlap other genes.
    z=summary(name,t,geometry,u,y,label)
    j=hit(u,y)
    # Within-chromosome length strata. Keep the nonquery group as the reference.
    ref=u[['chrom']].copy()
    ref['width']=u.end-u.start
    ref['stratum']=ref.groupby('chrom').width.transform(lambda w:pd.qcut(w,10,labels=False,duplicates='drop'))
    ref['case']=label.astype(int)
    ref['other']=(~label).astype(int)
    ref['casehit']=(label&j).astype(int)
    ref['otherhit']=(~label&j).astype(int)
    b=ref.groupby(['chrom','stratum'],as_index=False)[['case','other','casehit','otherhit']].sum()
    b=b[(b.case>0)&(b.other>0)].copy()
    # Estimate the comparison fraction using the same distribution of chromosome x width as the positives.
    b['exp']=b.case*b.otherhit/b.other
    tab=interval(b[['chrom','case','casehit','exp']])
    n,a,e=tab.sum(axis=0)
    low,high=np.quantile(np.log2((boot@tab[:,1])/(boot@tab[:,2])),[.025,.975])
    z.update(matched_n=int(n),matched_hits=int(a),matched_expected=e,matched_log2_ratio=np.log2(a/e),
             matched_low=low,matched_high=high)
    # Exact label-permutation reference, explicitly conditional on random labels among all tested units.
    # Treat these p-values as a diagnostic comparison with the source, not as evidence from independent animals.
    v,p=fisher_exact([[z['hits'],z['n']-z['hits']],[z['others'],z['n_other']-z['others']]])
    z['label_p']=p
    return z

def tested(mk):
    f=Path(os.environ['REPOS'])/'mariner_hi-c/peaks/diffbind'/('ATAC_allATAC' if mk=='ATAC' else mk)
    p=pd.read_table(source(Path(str(f)+'_diffbind_results_summit_appended_ap.txt')))
    p=p[p.Peak_Chr.isin(chroms)].rename(columns={'Peak_Chr':'chrom','Peak_Start':'start','Peak_End':'end'}).reset_index(drop=True)
    assert not p.duplicated(cols).any() and (p.end-p.start+1==p.width).all()
    assert p.FDR.notna().all() and (p.loc[p.FDR.lt(.05)].eval('(Conc_mut-Conc_ctrl)*Fold')>0).all()
    return p

def geometry(p,kind):
    # Preserve lab coordinate arithmetic for historical reproduction. Convert 1-based inclusive to BED for new estimates.
    u=p.copy()
    if kind!='archive_cap':
        u.start-=1
    if kind in ['cap','archive_cap']:
        broad=(u.end-u.start)>10000
        ok=(p.Summit_Chr==p.chrom)&(p.Summit_Start>=p.start)&(p.Summit_End<=p.end)
        mid=np.where(ok,(p.Summit_Start+p.Summit_End)//2-int(kind=='cap'),(u.start+u.end)//2)
        u.loc[broad,'start']=mid[broad]-5000
        u.loc[broad,'end']=mid[broad]+5000
    assert u.end.gt(u.start).all()
    return u.loc[~hit(u,mask)].reset_index(drop=True)

def main(out):
    out.mkdir(exist_ok=False)
    print(sys.version,pd.__version__,np.__version__,bf.__version__)
    marks={'ATAC':'ATAC','K27ac':'H3K27ac','K27me3':'H3K27me3','K119ub':'H2AK119ub'}
    rows=[];verify=[]
    for mk in [*marks,'DEG']:
        if mk=='DEG':
            u=load('2E','DEG_all')
            views={'gene_body':u}
        else:
            p=tested(mk)
            views={kind:geometry(p,kind) for kind in ['archive_cap','cap','full']}
        for sign in ['up','down']:
            name=mk+'_'+sign
            x=load('2E',name)
            if mk!='DEG':
                pre=workdir/'Func_annotation_v2/subtracted_bedfiles/consensus/adult_DPA/fullpeak_summits'/('adult_'+marks[mk]+'_fullpeak_'+sign+'.bed')
                uncapped=bed(pre)
                assert keyset(uncapped)<=keyset(p[p.FDR.lt(.05)&p.Fold.gt(0).eq(sign=='up')])
            for kind,u in views.items():
                if mk=='DEG':
                    keys=keyset(x)
                    label=np.array([v in keys for v in u[cols].itertuples(index=False,name=None)])
                    assert sum(label)==len(x)==len(keys)
                else:
                    label=(u.FDR.lt(.05)&u.Fold.gt(0).eq(sign=='up')).to_numpy()
                v=u.loc[label]
                q=v if kind in ['archive_cap','gene_body'] else v.assign(start=v.start+1)
                print(name,kind,len(u),len(v),len(x),'exact staged matches (legacy coordinates)',len(keyset(q)&keyset(x)))
                verify.append(dict(query=name,unit=kind,universe=len(u),selected=len(v),staged=len(x),same_interval=len(keyset(q)&keyset(x))))
                for t in ['loops_up','loops_down','loops_invariant','PC1_up','PC1_down','A_cmpt','B_cmpt','TAD_up','TAD_down']:
                    panel='2E' if t.startswith('loops') else '1C'
                    rows.append(dict(panel=panel,**measure(name,t,kind,u,label,load(panel,t))))
    z=pd.DataFrame(rows)
    z['label_q']=z.groupby('unit').label_p.transform(lambda p:multipletests(p,method='fdr_bh')[1])
    z.to_csv(out/'effects.tsv',sep='\t',index=False)
    pd.DataFrame(verify).to_csv(out/'criteria.tsv',sep='\t',index=False)
    for src in ['stage_fig2_data.py','k27ac_contact_scatter.py']:
        source(f2.parent/'scripts'/src)
    for path in [runs/'261206_TAD_chr1chr2_fix/run_261206.R',runs.parent/'label_shuffle.R',
                 runs.parent/'regioneReloaded.R',runs/'261101_inputs_capped/prep_capped_inputs.py',
                 runs/'261101_HM_in_loops/run_261101_HM_in_loops.R',runs/'261101_HM_crosswise/run_261101_HM_crosswise.R',
                 runs/'261101_H2Aub_crossage/run_261101_H2Aub_crossage_spatial.R']:
        source(path)
    pd.DataFrame(manifest.items(),columns=['path','sha256']).to_csv(out/'inputs.tsv',sep='\t',index=False)
if __name__=='__main__':main(Path(sys.argv[1]))
