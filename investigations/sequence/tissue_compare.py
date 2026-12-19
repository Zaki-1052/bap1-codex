# investigations/sequence/tissue_compare.py
"""Compare Gu cortex, Gu sorted neuronal nuclei and Li controls on identical, reference-matched CpGs."""
from published import *
CORTEX=[f'GSM{k}' for k in range(5005415,5005423)]
REGIONS=['low','mid','high','all','consistent','constitutive']
TISSUE=KEEP/'gu_cortex'
DEST=KEEP/'tissue'


def matching():
    q=read(TAB/'gu_cortex_grid.tsv')
    assert q.gsm.tolist()==CORTEX
    for r in q.itertuples():assert hash_file(TISSUE/(r.gsm+'.npz'))==r.sha256
    w=read(TAB/'gu_cortex_by_chr.tsv')
    s=read(RD/'gu_dyads_by_chr.tsv')
    assert set(s.gsm)==set(GU) and set(w.gsm)==set(CORTEX)
    v=pd.concat([w,s]).groupby('gsm').sum(numeric_only=True).reset_index()
    v['mean_published']=100*v.source_sum/v.total
    v['common_evo_grid']=100*v.kept_sum/v.kept
    meta=read(TAB/'gu_sequencing.tsv')[['gsm','title','genotype','rep','material']]
    out=meta.merge(v,on='gsm',validate='1:1')
    print(out[['title','total','mean_published','common_evo_grid']].to_string(index=False),flush=True)
    write(out,TAB/'gu_autosomes.tsv')
    return out


def cortex(c,idx):
    t=[]
    for label in CORTEX:
        with np.load(TISSUE/(label+'.npz')) as z:a=z[c][idx].astype(float)/10.
        a[a<0]=np.nan
        t.append(a)
    t=np.stack(t,axis=1)
    return t,np.isfinite(t).all(1)


def profiles(mu,a,n):
    # Define controls with no Gu measurements and avoid genotype selection except
    # in the strictly marked sensitivity using consistently high Li KO levels.
    valid=(n[:,:4].min(1)>=5)&(n[:,4:].min(1)>=2)
    birth=a[:,4:10].mean(1)
    late=a[:,:2].mean(1)
    maximum=np.maximum(birth,late)
    minimum=np.minimum(birth,late)
    yield 'all',mu
    yield 'high',mu&valid&(minimum>=90.)
    yield 'mid',mu&valid&(minimum>=40.)&(maximum<80.)
    yield 'low',mu&valid&(maximum<10.)
    yield 'consistent',mu&valid&(a[:,[0,1,4,5,6,7,8,9]].min(1)>=85.)
    yield 'constitutive',mu&valid&(a.min(1)>=85.)


def by_context(c,code,samples,li_data,selected):
    # Keep all corresponding positions even in windows with only one eligible
    # site. Weight each CpG dyad equally for these context-specific comparisons.
    size=4096
    table=[]
    for key,mask in selected:
        counts=np.bincount(code[mask],minlength=size)
        ok=counts>0
        assert np.sum(counts)==mask.sum()
        temp=pd.DataFrame(dict(chrom=c,panel=key,n=counts[ok],context_id=np.flatnonzero(ok)))
        for k,v in zip(CORTEX+GU,samples.T):
            assert np.isfinite(v[mask]).all()
            temp[k]=np.bincount(code[mask],weights=v[mask],minlength=size)[ok]
        if key!='all':
            for k,v in zip(LI,li_data.T):
                assert np.isfinite(v[mask]).all()
                temp[k]=np.bincount(code[mask],weights=v[mask],minlength=size)[ok]
        table.append(temp)
    return pd.concat(table,ignore_index=True)


def refs(c,pos):
    full=np.load(C/f'{c}.npz')['pos']
    paired=np.fromfile(GR/f'{c}_target.bin',dtype='<i4')
    li_idx=full.searchsorted(pos)
    ix=paired.searchsorted(pos)
    np.testing.assert_array_equal(full[li_idx],pos)
    np.testing.assert_array_equal(paired[ix],pos)
    a,n=li(c,li_idx)
    v,ok=gu(c,paired,ix)
    w,valid=cortex(c,ix)
    return a,n,v,ok,w,valid


def compute(c,frames,profile):
    x,sets,pos,sub,region,code,shift,extra=prepare(c,frames)
    a,n,sorted_cells,ok,whole,valid=refs(c,pos[sub])
    good=matches(c)[sub]
    all_set=good&ok&valid
    writer=Save(DEST,c)
    # Each session emits specifications denoted by the 8-library ordering of Gu.
    items=[('whole',whole,good&valid),('sorted',sorted_cells,good&ok),('whole_joint',whole,all_set),
           ('sorted_joint',sorted_cells,all_set),('difference',sorted_cells-whole,all_set)]
    for label,v,mask in items:
        groups(x,sets,region,code,shift,v,False,profile,'primary','gu',label,writer,base_ok=mask)
    panels=list(profiles(all_set,a,n))
    for name,mask in panels:
        if name=='all':continue
        for label,v in [('whole',whole),('sorted',sorted_cells),('difference',sorted_cells-whole)]:
            groups(x,{('all','00'):sets['all','00']},region,code,shift,v,False,profile,'primary','gu',
                   label+'_'+name,writer,base_ok=mask)
    out=by_context(c,code,np.column_stack([whole,sorted_cells]),a,panels)
    h=writer.complete()
    return h,out


def main():
    DEST.mkdir(exist_ok=True)
    frames=regions()
    profile=pref.load()
    matching()
    inputs=[Path(__file__),Path(__file__).parent/'published.py',Path(__file__).parent/'populations.py',
            TAB/'profile_hash.tsv',TAB/'cross_assembly.tsv',TAB/'gu_cortex_grid.tsv',
            RD/'gu_joint.tsv',R/'investigations/valleys/results/li_all_sources.tsv']
    code={p.name:hash_file(p) for p in inputs}
    records=[];summaries=[]
    for c in AUTO:
        start=monotonic()
        stamp=DEST/f'{c}.json'
        context=DEST/f'{c}_by_context.parquet'
        if stamp.exists():
            r=json.loads(stamp.read_text())
            assert r['code']==code and hash_file(context)==r['results']['grouped']
            assert hash_file(DEST/f'{c}.npz')==r['results']['sha256']
            assert hash_file(DEST/f'{c}.parquet')==r['results']['index_sha256']
            d=pd.read_parquet(context,use_threads=False)
            checks=r['results']
        else:
            checks,d=compute(c,frames,profile)
            d.to_parquet(context,index=False,compression='zstd')
            checks['grouped']=hash_file(context)
            tmp=stamp.with_suffix('.part')
            tmp.write_text(json.dumps(dict(code=code,results=checks),indent=2)+'\n')
            tmp.replace(stamp)
        print(c,checks['n'],d.groupby('panel').n.sum().to_dict(),round(monotonic()-start,1),flush=True)
        records.append(checks);summaries.append(d)
    v=pd.concat(summaries,ignore_index=True)
    w=v.drop(columns='chrom').groupby(['panel','context_id']).sum(min_count=1)
    assert w[CORTEX+GU].min().min()>=0
    w=w.reset_index()
    w['sequence']=profile[0][w.context_id]
    write(w,TAB/'gu_genomic_contexts.tsv.gz',float_format='%.10g')
    write(pd.DataFrame(records),TAB/'tissue_files.tsv')


if __name__=='__main__':main()
