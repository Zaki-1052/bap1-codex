# reviews/audit_contacts/replacement.py
"""Rebuild Fig 1C and Fig 2E as descriptive effects on fixed tested sets, verified by BEDTools."""
from closed import *
from domains import domains
import subprocess, tempfile

binary=Path(os.environ['MARINER'])/'bin/bedtools'
rng=np.random.default_rng(8322)
weights=rng.multinomial(19,np.ones(19)/19,10000)
assert np.array_equal(weights,boot)

def overlap_flags(x,targets):
    # Use separate BEDTools counts for each target. Check row order and cross-check every call.
    flags={}
    with tempfile.TemporaryDirectory() as tmp:
        a=Path(tmp)/'tested.bed'
        x[cols].assign(idx=np.arange(len(x))).to_csv(a,sep='\t',header=False,index=False)
        for name,b in targets.items():
            f=Path(tmp)/'target.bed'
            path=Path(tmp)/'hits.bed'
            b[cols].to_csv(f,sep='\t',header=False,index=False)
            with path.open('w') as stream:
                subprocess.run([binary,'intersect','-a',a,'-b',f,'-c'],stdout=stream,check=True)
            d=pd.read_table(path,header=None,usecols=[3,4],names=['idx','count'])
            assert len(d)==len(x) and np.array_equal(d.idx,np.arange(len(x)))
            flags[name]=d['count'].to_numpy()>0
            assert np.array_equal(flags[name],hit(x,b)),name
            print(name,len(b),'intervals',int(flags[name].sum()),'overlapping tested rows')
    return pd.DataFrame(flags)

def summarize(u,q,y,available,match_width=True):
    base=u[['chrom','start','end']].loc[available].copy()
    base['case']=q[available].astype(int)
    base['hit']=y[available].astype(int)
    base['other']=1-base.case
    base['yes']=base.case*base['hit']
    base['no']=base.other*base['hit']
    cols=['yes','case','no','other']
    tab=base.groupby('chrom')[cols].sum().reindex(chroms,fill_value=0).to_numpy()
    def logor(a,b,c,d):
        return np.log2(((a+.5)/(b-a+.5))/((c+.5)/(d-c+.5)))
    raw=tab.sum(axis=0)
    a,n,c,d=raw
    low,high=np.quantile(logor(*(weights@tab).T),[.025,.975])
    if not match_width:
        return dict(hits=a,n=n,comparison_hits=c,comparison_n=d,pct=100*a/n,comparison_pct=100*c/d,
                    log2OR=logor(*raw),lo=low,hi=high)
    # Match the width distribution of the tested units within autosome.
    base['width']=base.end-base.start
    base['stratum']=base.groupby('chrom').width.transform(lambda w:pd.qcut(w,10,labels=False,duplicates='drop'))
    s=base.groupby(['chrom','stratum'],as_index=False)[cols].sum()
    s=s[(s.case>0)&(s.other>0)].copy()
    s['expected']=s.case*s.no/s.other
    v=s.groupby('chrom')[['yes','case','expected']].sum().reindex(chroms,fill_value=0).to_numpy()
    h,k,e=v.sum(axis=0)
    lo,hi=np.quantile(np.log2((weights@v[:,0])/(weights@v[:,2])),[.025,.975])
    return dict(hits=a,n=n,comparison_hits=c,comparison_n=d,pct=100*a/n,comparison_pct=100*c/d,
                log2OR=logor(*raw),lo=low,hi=high,matched_hits=int(h),matched_n=int(k),matched_expected=e,
                matched_log2_ratio=np.log2(h/e),matched_lo=lo,matched_hi=hi)

def main(out):
    out.mkdir(exist_ok=False)
    print(sys.version,pd.__version__,np.__version__,bf.__version__)
    print(subprocess.check_output([binary,'--version'],text=True))
    units=[];names={}
    def register(name,x,flags):
        assert not x.duplicated(cols).any() and all(len(flag)==len(x) for flag in flags.values())
        units.append(x[cols].assign(assay=name,**flags))
        for k in flags:names[name+'_'+k]=(name,k)
    for mk in ['ATAC','K27ac','K27me3','K119ub']:
        z=geometry(tested(mk),'cap')
        register(mk,z,dict(up=(z.Fold>0)&(z.FDR<.05),down=(z.Fold<0)&(z.FDR<.05)))
    for mk in ['TAD','DEG']:
        u=load('1C',mk+'_all')
        flags={}
        for s in ['up','down']:
            q=keyset(load('1C',mk+'_'+s))
            assert q<=keyset(u)
            flags[s]=[r in q for r in u[cols].itertuples(index=False,name=None)]
        register(mk,u,flags)
    a=pd.read_table(source(loop))
    arms=pd.concat([a[['chr'+k,'start'+k,'end'+k,'direction']].set_axis(cols+['direction'],axis=1) for k in ['1','2']],ignore_index=True)
    arms=arms[~hit(arms,mask)].copy()
    groups={'up':'up_in_mutant','down':'down_in_mutant','invariant':'non_significant'}
    raw=arms.assign(**{k:arms.direction.eq(v) for k,v in groups.items()})
    distinct=raw.groupby(cols,as_index=False)[list(groups)].max()
    register('loops',distinct,{k:distinct[k] for k in groups})
    allrows=pd.concat(units,ignore_index=True)
    targets,_=domains()
    pcs=list(targets)
    pcref=pd.read_table(source(lab/'hic/Homer_ref/adult_compartments.txt'),usecols=[1,2,3,19,20,21,22,23,24]).rename(columns={'seqnames':'chrom'})
    pcref=pcref[pcref.chrom.isin(chroms)].dropna().reset_index(drop=True)
    targets['measured']=merged(pcref[~hit(pcref,mask)])
    for s in groups:
        name='loops_'+s
        targets[name]=merged(raw.loc[raw[s]])
        targets['prior_'+name]=load('2E',name)
    for s in ['up','down']:
        targets['TAD_'+s]=load('1C','TAD_'+s)
    flags=overlap_flags(allrows,targets)
    archived=pd.concat([pd.read_csv(source(folder/f'F{panel}_overlap_enrichment.csv')).assign(panel=panel)
               for folder,panel in [(f1,'1C'),(f2,'2E')]],ignore_index=True)
    rows=[]
    for val in archived.itertuples(index=False):
        mk,sgn=names[val.query]
        sub=allrows.assay.eq(mk)
        u=allrows[sub]
        q=u[sgn].to_numpy(dtype=bool)
        B=flags[sub]
        cases=[('all_tested',val.target,np.ones(len(u),dtype=bool))]
        if val.target in pcs:
            cases.append(('measured_only',val.target,B.measured.to_numpy()))
        if val.target.startswith('loops_'):
            cases.append(('merge_first','prior_'+val.target,np.ones(len(u),dtype=bool)))
        for tag,target,available in cases:
            vals=summarize(u,q,B[target].to_numpy(),available)
            rows.append(dict(panel=val.panel,query=val.query,target=val.target,spec=tag,
                        archived_log2OR=val.log2OR,archived_hits=val.observed,archived_n=val.n_query,**vals))
    r=pd.DataFrame(rows)
    assert np.isfinite(r.select_dtypes('number')).all().all()
    d=r[r.spec.eq('all_tested')].copy()
    assert len(d)==110 and not d.duplicated(['query','target']).any()
    # Verify each estimate against an independently aggregated first pass on the corresponding targets.
    for source_path,category in [(Path('domain_checks/domains.tsv'),'pc'),(Path('tested/effects.tsv'),'other')]:
        if not source_path.exists():raise FileNotFoundError(source_path)
        z=pd.read_table(source_path)
        if category=='pc':
            g=z[z.method.eq('bin_mask')]
            h=d[d.target.isin(pcs)]
        else:
            g=z[z.unit.isin(['gene_body','cap'])&~z.target.isin(pcs)]
            h=pd.concat([d[d.target.str.startswith('TAD_')],r[r.spec.eq('merge_first')]])
        assert len(g)==len(h)
        both=h.merge(g,on=['query','target'],suffixes=['','_ref'],validate='1:1')
        assert len(both)==len(h)
        for x,y in [('log2OR','log2OR_ref'),('hits','hits_ref'),('n','n_ref'),('comparison_hits','others'),('comparison_n','n_other'),('lo','low'),('hi','high')]:
            np.testing.assert_allclose(both[x],both[y],rtol=0,atol=1e-8)
        print(category,'validated',len(h))
    allrows.join(flags.add_prefix('hit_')).to_csv(out/'membership.tsv.gz',sep='\t',index=False,compression={'method':'gzip','mtime':0})
    r.to_csv(out/'alternatives.tsv',sep='\t',index=False)
    d.to_csv(out/'estimates.tsv',sep='\t',index=False)
    for panel,g in d.groupby('panel'):
        print(panel,'archived signs changed',int((np.sign(g.archived_log2OR)!=np.sign(g.log2OR)).sum()),'of',len(g))
    pd.DataFrame(manifest.items(),columns=['path','sha256']).to_csv(out/'inputs.tsv',sep='\t',index=False)

if __name__=='__main__':main(Path(sys.argv[1]))
