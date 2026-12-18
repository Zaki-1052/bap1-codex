# investigations/composition/code/panel.py
"""Compare laboratory CG measurements to reference pseudobulks at identical positions."""
from aggregate import *
from scipy.sparse import csr_matrix, vstack
from scipy.stats import t

DEV=R/"investigations/development/results"
SPAT=R/"investigations/spatial/results"
AX=R/"investigations/contacts/results"
SAMPLES=qc_samples().query("stage=='adult'").reset_index(drop=True)
POST=DEST/'adult_lab'
KEYS=[c+str(k) for c in ['ctrl','mut'] for k in range(1,5)]
assert SAMPLES.condition.tolist()==["control"]*4+["mutant"]*4
assert SAMPLES.sex.tolist()==["female","female","male","male"]*2
assert SAMPLES.batch.tolist()==[1,2]*4

def build_lab(mode):
    # Align to the common 16-library dyad support even here in the adult-only comparison.
    ref=get_grid()
    data=np.zeros((len(ref),8),np.float32)
    for i,c in enumerate(AUTO):
        with np.load(C/f"{c}.npz") as f:
            assert np.array_equal(f["sample_id"][8:],SAMPLES.sample_id.to_numpy())
            a=f["rates"]
            use=(a>=0).all(axis=(1,2))
            b,e=np.searchsorted(ref,np.array([i+1,i+2])*SHIFT)
            assert np.array_equal(ref[b:e]-(i+1)*SHIFT,f['pos'][use])
        if mode=="sum":
            data[b:e]=a[use,8:].sum(axis=2)*.1
        elif mode=="mod":
            with np.load(W/f"retained/quant/adult/{c}.npz") as u:
                assert u['fields'].tolist()==['num_mC','num_hmC','num_modC','num_C','num_total']
                assert np.array_equal(u["sample_id"],SAMPLES.sample_id.to_numpy())
                x=u['raw'][use]
                den=x[:,:,2]+x[:,:,3]
                available=(den>0).all(axis=1)
                data[b:e]=np.divide(100.*x[:,:,2],den,where=available[:,None],
                                    out=np.full((len(x),8),np.nan))
        else:raise ValueError(mode)
    if mode=='mod':
        assert np.array_equal(np.isfinite(data).all(axis=1),np.load(DEST/'late_export_available.npy'))
        assert np.all(np.isfinite(data).sum(axis=1)%8==0)
    else:assert np.isfinite(data).all()
    assert np.nanmin(data)==0 and np.nanmax(data)<=100.101
    np.save(str(POST)+'_'+mode+'.npy',data)
    print(mode, "mean",np.nanmean(data,axis=0,dtype=float),flush=True)
    return data

def lab(mode):
    return np.load(str(POST)+'_'+mode+'.npy',mmap_mode="r")

def assay_sets():
    # The first two inputs were defined independently of all reference methylomes.
    for measure in ["atac","ub","ac","me3"]:
        s=pd.read_parquet(W/f"retained/spatial/{measure}.parquet")
        for label,g in s[s.selected].groupby('direction'):
            yield measure+'_'+label,g[['chrom','center','n_core','n_flank']].copy()
    f=W/'retained/development/frank'
    q=pd.read_parquet(f/'anchors.parquet')
    for region in ['core','near','local']:
        u=pd.read_parquet(f/(region+'.parquet'),columns=['ncg','index_anchor'])
        assert np.array_equal(u.index_anchor,q.index)
        q['n_'+region]=u.ncg.values
    q['n_flank']=q.n_local-q.n_near
    q=q[q.distal&q.clean&q.n_core.gt(0)&q.n_flank.gt(0)]
    for tag in ['Early','Late','Both','Neither']:
        g=q[q.ac_class==tag]
        yield 'frank_'+tag,g[['chrom','center','n_core','n_flank']]

def key(chrom,pos):
    return chrom.map({c:i+1 for i,c in enumerate(AUTO)}).to_numpy()*SHIFT+pos.to_numpy()

def windows(ref,starts,ends,group=None,expected=None):
    """Matrix W with per-dyad weights for each interval. Grouped rows combine the two flanks."""
    a,b=np.searchsorted(ref,starts),np.searchsorted(ref,ends)
    n=b-a
    assert (n>=0).all() and (starts<ends).all()
    if group is None:group=np.arange(len(n))
    size=np.bincount(group,weights=n)
    assert size.min()>0
    if expected is not None:np.testing.assert_array_equal(size,expected)
    # Each interval contributes consecutive indices of the common panel.
    k=np.repeat(group,n)
    col=np.repeat(a-np.r_[0,np.cumsum(n)[:-1]],n)+np.arange(n.sum())
    return csr_matrix((1/size[k],(k,col)),shape=(len(size),len(ref)))

def focal(ref,center):
    c=key(center.chrom,center.center)
    w=windows(ref,c-200,c+201,expected=center.n_core.to_numpy())
    r=np.arange(len(center))
    flank=windows(ref,np.r_[c-2000,c+501],np.r_[c-500,c+2001],np.r_[r,r],center.n_flank.to_numpy())
    return w,flank

def pool(name,w):
    assert np.max(abs(np.asarray(w.sum(axis=1))-1))<1e-8
    counts=np.array(w.getnnz(axis=1))
    # Preserve equal geographic units here. Shared sites in overlapping windows can have extra weight.
    v=w.tocoo()
    indices,inv=np.unique(v.col,return_inverse=True)
    value=np.bincount(inv,weights=v.data)/len(counts)
    return dict(panel=name,n_loci=len(counts),n_sites=int(counts.sum()),distinct=len(indices),
                median_CGs=float(np.median(counts))),csr_matrix((value,(np.zeros(len(indices),int),indices)),shape=(1,w.shape[1]))

def focal_sets(ref):
    for name,s in assay_sets():
        w,f=focal(ref,s)
        yield pool(name+"_core",w)
        yield pool(name+"_flank",f)
    panel=read(AX/"axis25_minimal.tsv.gz")
    for (u,p),g in panel.groupby(['uq','pq']):
        a=key(g.chrom,g.start)
        assert (g.end-g.start).eq(25000).all()
        yield pool(f"U{u}_P{p}",windows(ref,a,a+25000,expected=g.ncg.to_numpy()))

def first_stage():
    ref=get_grid()
    meta,mat=zip(*focal_sets(ref))
    df=pd.DataFrame(meta)
    w=vstack(mat,format="csr")
    assert df.panel.is_unique and np.max(abs(np.asarray(w.sum(axis=1))-1))<1e-8
    from scipy.sparse import save_npz
    save_npz(DEST/"weights.npz",w)
    write(df,TAB/"target_sets.tsv")
    return df,w

def loading(mode="sum"):
    from scipy.sparse import load_npz
    t,w=read(TAB/"target_sets.tsv"),load_npz(DEST/"weights.npz")
    if mode=="mod":
        # New export omits 27 of the original common dyads. Recompute every
        # affected average on shared positions, retaining equal locus weights.
        from common_sites import condition
        support=np.load(DEST/'late_export_available.npy')
        ref=get_grid()
        values=[]
        for name,s in assay_sets():
            a,b=focal(ref,s)
            core,na=condition(a,support)
            flank,nb=condition(b,support)
            retain=(na>0)&(nb>0)
            values.extend([pool(name+'_core',core[retain]),pool(name+'_flank',flank[retain])])
        for (u,p),g in read(AX/'axis25_minimal.tsv.gz').groupby(['uq','pq']):
            a=key(g.chrom,g.start)
            raw=windows(ref,a,a+25000,expected=g.ncg.to_numpy())
            v,n=condition(raw,support)
            values.append(pool(f"U{u}_P{p}",v[n>0]))
        old=t.copy()
        t=pd.DataFrame([x[0] for x in values])
        w=vstack([x[1] for x in values],format='csr')
        assert t.panel.equals(old.panel) and (old.n_loci>=t.n_loci).all()
        assert np.max(np.abs(w@(~support).astype(float)))==0
        write(t,TAB/'target_sets_mod.tsv')
    return t,w

def genotype_summary(df,y):
    # The sex-by-processing-batch strata are balanced adult pairs of libraries.
    assert y.shape==(len(df),8) and np.isfinite(y).all()
    out=df.copy().reset_index(drop=True)
    out[KEYS]=y
    out["control"]=y[:,:4].mean(axis=1)
    out["mutant"]=y[:,4:].mean(axis=1)
    diff=y[:,4:]-y[:,:4]
    out["delta"]=diff.mean(axis=1)
    out["se"]=diff.std(axis=1,ddof=1)/2
    out["lo"]=out.delta-t.ppf(.975,3)*out.se
    out["hi"]=out.delta+t.ppf(.975,3)*out.se
    out['min_pair']=diff.min(axis=1)
    out['max_pair']=diff.max(axis=1)
    return out

def validate_lab(df):
    nums=df.set_index('panel')
    tests=[]
    s=read(SPAT/"paired_estimates.tsv").query("effect=='adult' and subset=='primary' and mark=='sum' and region!='core_minus_flank'")
    for r in s.itertuples():
        tests.append((r.assay+'_'+r.group+'_'+r.region,r.n,r.delta))
    s=read(DEV/"frank_CG.tsv.gz").query("subset=='AC' and stage=='adult' and mark=='sum' and region.isin(['core_matched','flank_matched'])")
    for _,r in s[s['class'].isin(["early","late"])].iterrows():
        tests.append(('frank_'+r['class'].title()+'_'+r.region.split('_')[0],r.n,r.delta))
    for r in read(AX/'axis25_grid.tsv').itertuples():
        tests.append((f"U{r.U_quintile}_P{r.PC_quintile}",r.bins,r.total))
    out=[]
    for name,n,prev in tests:
        if name.startswith("ring_"):continue
        row=nums.loc[name]
        assert row.n_loci==n
        assert abs(row.delta-prev)<1e-5,(name,row.delta,prev)
        out.append(dict(panel=name,n=int(n),old_pp=prev,independent_pp=row.delta,error=row.delta-prev))
    print("validated",len(out),max(abs(r['error']) for r in out))
    write(pd.DataFrame(out),TAB/"lab_check.tsv")

def evaluate(df,w,y,name,h,mask=None):
    arr=get_counts(name,h)
    m,n=arr.T
    if mask is not None:
        n=np.where(mask,n,0)
    has=n>0
    f=np.divide(m*100.,n,out=np.zeros(len(n),float),where=has)
    support=np.asarray(w@has)
    assert support.min()>0
    d=df.copy()
    d["type"]=name
    d["half"]="pooled" if h is None else str(h)
    d["support"]=support
    d["raw"]=(w@f)/support
    d["ref_reads"]=(w@n)
    # Neutral template for missing sites. Estimate the difference from mean lab modification
    # on measured sites, then add it to the complete-set mean. Raw estimates are kept too.
    d["template_observed"]=(w@(np.where(has,y,0.)))/support
    d["template_all"]=w@y
    d["calibrated"]=d.raw+d.template_all-d.template_observed
    return d

def lab_targets(mode):
    df,w=loading(mode)
    data=lab(mode)
    sy=genotype_summary(df,w@data)
    if mode=="sum":validate_lab(sy)
    print(sy.loc[sy.panel.str.contains('atac_|frank_|U[15]_P[15]'),['panel','n_loci','control','mutant','delta','lo','hi']].round(3).to_string(index=False))
    write(sy,TAB/f"lab_targets_{mode}.tsv")

def ref_targets(mode):
    df,w=loading(mode)
    data=lab(mode)
    y=data.mean(axis=1,dtype=np.float64)
    observed=[]
    for name in CATEGORIES:
        halves=[evaluate(df,w,y,name,h) for h in [None,0,1]]
        observed.extend(halves)
    out=pd.concat(observed,ignore_index=True)
    write(out,TAB/f"reference_targets_{mode}.tsv")
    print(out[out.half.eq('pooled')&out.type.isin(NAMES)&out.panel.str.contains("atac_|frank_|U[15]_P[15]")].pivot(index='panel',columns='type',values='calibrated').round(2).to_string())

if __name__=="__main__":
    p=ArgumentParser()
    p.add_argument("--stage",required=True,choices=["panels","lab","reference"])
    p.add_argument("--mode",default="sum",choices=["sum","mod"])
    args=p.parse_args()
    if args.stage=="panels":first_stage()
    elif args.stage=="lab":
        build_lab(args.mode)
        lab_targets(args.mode)
    else:ref_targets(args.mode)
