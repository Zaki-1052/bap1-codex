# investigations/discordance/code/mark_ratios.py
"""Does a marker actually become less concentrated where DNA accumulation fails?"""
from estimate import *
from check_pilots import averaged
from itertools import combinations

def get_interval(t,control,mut):
    nc=len(control)
    nm=len(mut)
    m=t[mut].mean()
    c=t[control].mean()
    base=m-c
    v1=t[mut].var(ddof=1)/nm
    v2=t[control].var(ddof=1)/nc
    se=np.sqrt(v1+v2)
    df=(v1+v2)**2/(v1**2/(nm-1)+v2**2/(nc-1))
    half=se*stats.t.ppf(.975,df)
    lo=min(t[mut])-max(t[control])
    hi=max(t[mut])-min(t[control])
    # Unrestricted label comparison is descriptive, not a randomization claim.
    v=t[np.r_[control,mut]]
    ix=np.array(list(combinations(np.arange(nc+nm),nm)))
    assign=(nc+nm)/nc*(v[ix].mean(axis=1)-v.mean())
    count=np.sum(np.abs(assign)>=abs(base)-1.e-10)
    return dict(ctrl=c,mut=m,delta=base,lo=base-half,hi=base+half,smallest=lo,largest=hi,
                total=len(assign),extreme=count,n_ctrl=nc,n_mut=nm)

def main():
    r,d,w=read_designs()
    meta=assay_meta()
    labs,weights=averaged(r,d,w)
    x={}
    for z in ['core','center1k','mid','outer','full']:
        y=get_marks(z).loc[r.index,meta.index]
        # Use mean within-zone density. Width matters for the full peak only.
        widths=dna_table(z).width
        assert np.array_equal(widths.index,r.index)
        for a in ['k36me2','k36me3','k4','ub','k27','atac','ring','ac','gst','z']:
            m=meta[meta.arm.eq('adult_'+a)]
            yy=y[m.index].to_numpy('f8')
            if m.kind.iloc[0]=='count':yy=yy/widths.to_numpy()[:,None]*1000
            x[z,a]=yy
    observations=[]
    summaries=[]
    for a in ['k36me2','k36me3','k4','ub','k27','atac','ring','ac','gst','z']:
        m=meta[meta.arm.eq('adult_'+a)]
        for z,ref in [('core','mid'),('core','outer'),('center1k','mid'),('center1k','outer'),('mid','outer'),('full','outer')]:
            core=x[z,a]
            flank=x[ref,a]
            # Ranks depend on a fixed reference set, per library.
            for name,v in [('ratio',np.log2((weights@core)/(weights@flank))),
                           ('log',weights@np.log2((core+0.5)/(flank+0.5)))]:
                assert np.isfinite(v).all()
                # For K36 the reported tube is a normalized track, log offset=0.5 track units.
                for j,l in enumerate(labs.itertuples()):
                    if l.model not in ['control','frozen']:continue
                    if l.spec=='rank':continue
                    if l.mask=='distal' and a!='k36me2':continue
                    info=dict(mask=l.mask,spec=l.spec,model=l.model,group=l.group,anchor=z,reference=ref,mark=a,scale=name)
                    observations.append({**info,**dict(zip(m.index,v[j],strict=True))})
                    for which,keep in [('primary',m.main),('all',m.main.notna())]:
                        if which=='all' and keep.sum()==m.main.sum():continue
                        valid=m.index[keep]
                        v1=v[j,keep]
                        # Fit the same centered age/collection contrast for all multi-date panels.
                        dd=m.loc[valid]
                        g=dd['gt'].eq('mut').to_numpy()
                        sets=pd.get_dummies(dd.collection,dtype=float).to_numpy()
                        design=np.column_stack([sets,g])
                        b=np.linalg.lstsq(design,v1,rcond=None)[0]
                        assert np.linalg.matrix_rank(design)==design.shape[1]
                        dev=v1-design@b
                        df=len(v1)-len(b)
                        err=np.sqrt(np.linalg.inv(design.T@design)[-1,-1]*sum(dev**2)/df)
                        ci=err*stats.t.ppf(.975,df)
                        sums=dict(adjusted=b[-1],adjusted_lo=b[-1]-ci,adjusted_hi=b[-1]+ci)
                        subs={}
                        if a=='k36me2':
                            subs=get_interval(v1,np.flatnonzero(~g),np.flatnonzero(g))
                            assert abs(b[-1]-subs['delta'])<1e-9
                        summaries.append({**info,'selection':which,**sums,**subs})
    u=pd.DataFrame(summaries)
    write(u,TAB/'mark_ratios.tsv.gz',float_format='%.9g')
    pd.DataFrame(observations).to_parquet(TAB/'mark_by_library.parquet',index=False)
    t=u.query("selection=='primary' and anchor=='core' and scale=='ratio'")
    print(t.pivot(index=['mask','spec','group','reference'],columns='mark',values='adjusted').round(3).to_string())
    print(u.query("mask=='windows' and group in ('KR','R_gain') and mark=='k36me2' and anchor in ('core','center1k') and scale=='ratio'").round(4).to_string(index=False))
if __name__=='__main__':main()
